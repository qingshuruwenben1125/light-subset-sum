"""Compare the original Light tables with the batched search and the hybrid table.

Runs light_t, light_tree, light_hybrid, light_t_batch, light_tree_batch,
light_hybrid_batch and light_auto on the same inputs as compare_tree.py, three
rounds each in rotating order.
Every run writes its solution masks; all variants must give the same sorted
masks and the same node, lookup, hit and candidate counts.

    python3 compare_batch.py inputs results_batch            # 8 threads
    python3 compare_batch.py inputs results_batch --threads 2
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from benchmark import compile_bench, get_machine, run_solver, summarize

ALGOS = ["light_t", "light_tree", "light_hybrid", "light_t_batch", "light_tree_batch",
         "light_hybrid_batch", "light_auto"]


def run_cases(output, inputs, threads, repeats, n52_count):
    flat_files = sorted(inputs.glob("n52_d120_*planted.txt"))
    assert len(flat_files) == 6, "expected the six original n=52 inputs"
    flat_files = flat_files[:n52_count]
    paths = [(p, 26) for p in flat_files] + [
        (inputs / "n48_d120_s48120_plus1.txt", 26), (inputs / "n44_gcd240.txt", 23),
    ]
    cpus = sorted(os.sched_getaffinity(0))[:threads]
    if len(cpus) != threads:
        raise RuntimeError(f"need {threads} available cores, found {len(cpus)}")
    (output / "machine.json").write_text(json.dumps(get_machine(cpus), indent=2) + "\n")

    binary = compile_bench(output, 8)
    source = Path(__file__).resolve().parent
    checks = {}
    for name in ("check_residue_tree", "check_residue_hybrid"):
        checker = output / name
        subprocess.run(["gcc", "-O2", "-march=native", "-fopenmp", "-DWORDS=8", "-Wall", "-Wextra",
                        "-o", str(checker), str(source / f"{name}.c"), "-lm"], check=True)
        checks[name] = json.loads(subprocess.check_output([checker], text=True))
        print(name, json.dumps(checks[name]), flush=True)
    (output / "validation.json").write_text(json.dumps(checks, indent=2) + "\n")

    collected = []
    with TemporaryDirectory() as temp, (output / "runs.jsonl").open("w", buffering=1) as log:
        mask_path = Path(temp) / "masks"
        for original, B in paths:
            start = len(collected)
            path = output / original.name
            if original != path:
                shutil.copyfile(original, path)
            masks_seen = None
            for repeat in range(repeats):
                order = ALGOS[repeat % len(ALGOS):] + ALGOS[:repeat % len(ALGOS)]
                for algo in order:
                    row, masks = run_solver(binary, algo, path, B, cpus, mask_path)
                    if masks_seen is None:
                        masks_seen = masks
                    assert masks == masks_seen, (path, algo)
                    collected.append(row)
                    log.write(json.dumps(row) + "\n")
            mine = collected[start:]
            for key in ("solutions", "masks_sha256", "nodes", "lookups", "hits", "candidates"):
                assert len({row[key] for row in mine}) == 1, (path, key)
            for row in summarize(mine):
                print(json.dumps(row), flush=True)
            (output / "summary.json").write_text(json.dumps(summarize(collected), indent=2) + "\n")
    assert len(collected) == len(paths) * repeats * len(ALGOS)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--n52", type=int, default=6, help="how many of the six n=52 inputs to run")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    run_cases(output, args.inputs.resolve(), args.threads, args.repeats, args.n52)


if __name__ == "__main__":
    main()
