# Light：子集和（Subset Sum）精确求解器

Light 是一个子集和问题的精确求解器：给定 n 个正整数和目标值 T，**列出全部**和为 T 的子集；如果没有解，就**给出无解的结论**。

它的核心想法是"后缀余数可达表"：深度优先搜索时，先只看剩余目标的低 B 位（余数），判断剩下的数在余数意义上还能不能凑出目标，凑不出就直接剪掉整条分支。大部分节点只做小整数加减，只有走到叶子时才用完整的大数核对。

## 当前版本的改进

算法本身没有变：后缀余数表、剪枝 DFS 和全部剪枝规则都和之前一样。这一版改进的是表的存法和查表方式：

1. **混合余数表**：每一行在"平位图"和"树"之间选更小的一种。靠近叶子的稀疏行只存非空的部分，近满的行只存缺口，中间的稠密行直接存平位图；相邻两行相同的块共享。这沿用了 V3.5（Python 版）"稀疏行分桶、稠密行用平位图"的设计。
2. **批量查表**：DFS 遇到需要查表的节点时先按层排队，攒成一批后同一层一起查，并提前预取，让多次内存访问同时进行。访问的节点、查表次数、命中次数和逐个查完全相同。
3. **light_auto**：使用混合表；表的一行大于 L2 缓存时自动批量查表。

## 文件

| 文件 | 内容 |
|---|---|
| `Light V3 5 Bucket Demo.pdf` | Light V3.5 原版（Python），带 40 个七位数的演示实例 |
| `ssbench.c` | C 基准程序：Light 各版本，以及指纹 MITM、指纹 Schroeppel–Shamir 等对照算法 |
| `light_batch.h` | 批量查表 |
| `residue_hybrid.h` | 混合余数表 |
| `residue_tree.h` | 树状余数表 |
| `fingerprints.h`、`ss_mod_fp.h`、`dp_count.h` | 对照算法：指纹 MITM、指纹 Schroeppel–Shamir、计数动态规划 |
| `check_residue_hybrid.c`、`check_residue_tree.c` | 逐个余数校验两种表 |
| `compare_batch.py` | 一键复测：7 个 Light 入口 × 8 个实例，逐解核对 |
| `benchmark.py`、`compare_tree.py` | 辅助脚本 |
| `inputs/` | 测试实例 |
| `results/` | 8 线程测试的原始数据和机器信息 |

Light 的入口：

| 入口 | 表 | 查表方式 |
|---|---|---|
| `light_auto` | 混合表 | 表行大于 L2 时批量 |
| `light_t_batch` | 平表 | 批量 |
| `light_hybrid_batch` | 混合表 | 批量 |
| `light_tree_batch` | 树表 | 批量 |
| `light_t`、`light_tree`、`light_hybrid` | 平表、树表、混合表 | 逐个查（原方式） |

## 运行

需要 Linux、gcc（支持 `-fopenmp`）和 Python 3：

```
gcc -O2 -march=native -fopenmp -DWORDS=8 -o bench ssbench.c -lm
OMP_NUM_THREADS=8 ./bench light_auto inputs/n52_d120_s52120_planted.txt 26
```

实例文件格式：第一行 `n T`，第二行 n 个正整数。`WORDS` 是大数宽度（64 位字数），最后一个参数是余数位数 B。

对照算法：

```
OMP_NUM_THREADS=8 ./bench mitm_asym 实例文件 24    # 不对称指纹 MITM，右侧 24 项
OMP_NUM_THREADS=8 ./bench ss_mod_fp 实例文件       # 指纹 Schroeppel–Shamir
```

完整复测（需要 8 个逻辑 CPU，所有入口逐个比较解掩码和计数）：

```
python3 compare_batch.py inputs results_batch
```

## 结果

### 52 组件 · 120 位整数 · 8 线程 · 6 个种子，每个种子 3 次

耗时先取每个种子 3 次的中位数，再取 6 个种子的中位数。

| 算法 | 耗时 | 峰值内存 |
|---|---:|---:|
| 指纹 Schroeppel–Shamir | 0.487 秒 | 2.53 MiB |
| **Light 平表 + 批量** | **3.930 秒** | 250.0 MiB |
| **Light 混合表 + 批量** | **4.896 秒** | **99.1 MiB** |
| 不对称指纹 MITM（28+24） | 5.186 秒 | 225.0 MiB |
| Light 原平表 | 6.521 秒 | 249.2 MiB |
| Light 原树表 | 9.635 秒 | 100.6 MiB |

- 和 MITM 逐个种子比较：平表批量 6 胜 0 负，混合表批量 4 胜 2 负。
- MITM 的内存上限按 Light 平表的内存设定，所以是左 28 项、右 24 项。
- 和原版相比：平表批量快 1.66 倍；混合表批量比原树表快 1.97 倍，比原平表快 1.33 倍。
- 机器：Intel Xeon Platinum 8573C，8 个逻辑 CPU，L2 2 MiB，L3 260 MiB；gcc 14.2，`-O2 -march=native`。Light 各行的原始数据在 `results/`；SS 和 MITM 两行在同样设置下测得，原始日志没有收进本包。

### 另外两个实例（8 线程，3 次中位数）

| 实例 | light_t | light_t_batch | light_hybrid_batch | light_auto |
|---|---:|---:|---:|---:|
| 48 组件，无解（目标加 1），B=26 | 0.583 秒 | 0.364 秒 | 0.481 秒 | 0.454 秒 |
| 44 组件，公因子 240，B=23 | 1.282 秒 | 0.930 秒 | 1.328 秒 | 1.317 秒 |

B=23 时表的一行只有 1 MiB，light_auto 不批量。不过 8 线程下，平表批量在这个实例上同样更快，light_auto 的选择规则还有改进余地。

### 并行扩展（48 组件，之前的一组测试，Light 为原版）

| 算法 | 1 线程 | 8 线程 | 加速比 |
|---|---:|---:|---:|
| Light | 3.510 秒 | 0.573 秒 | 6.1× |
| 指纹 Schroeppel–Shamir | 0.777 秒 | 0.124 秒 | 6.3× |
| 指纹 MITM | 1.844 秒 | 0.696 秒 | 2.7× |

这一版 MITM 的建表是单线程的，所以加速比低；这是实现上的问题，不是算法的上限。Light 的余数表由所有线程共用、只读，线程数增加时内存不变。

### 正确性

- 8 线程下 168 次运行（7 个入口 × 8 个实例 × 3 次）：同一实例的所有入口解掩码完全相同，节点、查表、命中、候选数也完全相同，并且与之前的 8 线程基准一致。
- 逐余数校验：树表 2500 组实例、4584 万次判断；混合表 2500 组实例、1.37 亿次判断，全部一致。

## 结论（诚实地说）

**实力**

- 同等内存、8 线程下，平表批量在 6 个种子上全部快于不对称指纹 MITM，约快 1.3 倍。
- 混合表批量只用不到一半的内存（99 对 225 MiB），速度与 MITM 相当。原因是 Light 每个余数只占 1 bit、不存子集编号，需要时靠搜索还原；MITM 每一项都要存指纹和编号。
- 8 核接近线性加速（6.1 倍），内存不随线程数增长。
- 列出全部解，也能证明无解；在测过的 48 组件实例上，证明无解不比找解慢。

**局限**

- 速度排第二：n=52 时 Schroeppel–Shamir 快约 8 倍，n 每增加 4，差距再扩大约 4 倍。
- 固定内存时，时间约为 2^(n−B)，指数没有降低。Light 没有改变子集和问题在最坏情况下的指数复杂度。
- 以上结论只在 n ≤ 52、120 位随机实例上验证过。MITM 改成并行建表后的复测、更大内存（约 1 GB）下的对比还没有做；如果 MITM 每项压缩到 8 字节，内存优势会缩小。
- 数字很短时，动态规划更合适。

**一句话定位**：Light 是一个省内存、并行好、能列全部解的精确求解器，在中等规模、同等内存下稳压不对称指纹 MITM，但比不过 Schroeppel–Shamir。

## English summary

Light is an exact subset-sum solver that enumerates all solutions (or certifies that none exist) using depth-first search pruned by a suffix residue-reachability table. This version keeps the algorithm unchanged and improves how the table is stored and queried: a hybrid residue table (each row stored as a plain bitmap or a compressed tree, whichever is smaller) and batched, prefetched table lookups. On 52-item, 120-digit random instances with 8 threads, Light with a flat table and batching takes 3.93 s and beats an asymmetric fingerprint meet-in-the-middle solver (5.19 s) on all 6 seeds at comparable memory; with the hybrid table it uses 99 MiB, less than half of the MITM solver's 225 MiB, at similar speed. Schroeppel–Shamir with fingerprints remains about 8× faster and pulls further ahead as n grows. Light scales nearly linearly to 8 cores and does not change the exponential worst-case complexity of subset sum. Run `python3 compare_batch.py inputs results_batch` to reproduce; all entries are cross-checked solution by solution.

## 相关论文

理论背景见作者的预印本（Zenodo，链接待补）。
