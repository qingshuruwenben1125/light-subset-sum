/* Compile separately from the benchmark. Test every residue in every row. */
#define main benchmark_main
#include "ssbench.c"
#undef main

static uint64_t seed = UINT64_C(0xb7e0296ac488e415);

static uint64_t next_random(void) {
    seed = splitmix(seed);
    return seed;
}

int main(void) {
    const unsigned cases = 2500;
    uint64_t checked = 0, reused = 0;
    size_t branches = 0, empty = 0, full = 0, sparse = 0, dense = 0;
    for (unsigned trial = 0; trial < cases; ++trial) {
        residue_tree tree = {0};
        unsigned B = 6 + trial % 7;
        unsigned limit = 1U << B, mask = limit - 1;
        uint64_t residues[64];
        n = 1 + (int)(next_random() % 28);
        for (int i = 0; i < n; ++i) {
            uint64_t value = next_random();
            switch (trial % 8) {
                case 0: value = 0; break;
                case 1: value = 1 + (unsigned)i % 3; break;
                case 2: value = (uint64_t)1 << (i % B); break;
                case 3: value = (value & 3) * 64 + 63; break;
                case 4: value = -(value & 3); break;
                case 5: value = (value & 127) * 16; break;
                default: break;
            }
            residues[i] = value & mask;
        }
        unsigned char *expected = checked_alloc(limit, 1, 1);
        unsigned char *next = checked_alloc(limit, 1, 0);
        expected[0] = 1;
        table_bytes = 0;
        build_residue_tree(&tree, residues, (int)B);
        for (int i = n; i >= 0; --i) {
            const uintptr_t *root = tree.roots[i].branches;
            for (unsigned r = 0; r < limit; ++r) {
                int seen = root ? residue_tree_contains(root, r) : 1;
                if (seen != expected[r]) {
                    fprintf(stderr, "mismatch: trial=%u width=%u suffix=%d residue=%u\n",
                            trial, B, i, r);
                    return 1;
                }
            }
            checked += limit;
            if (i == 0) break;
            unsigned shift = (unsigned)residues[i - 1];
            for (unsigned r = 0; r < limit; ++r)
                next[r] = expected[r] | expected[(r - shift) & mask];
            unsigned char *swap = expected;
            expected = next;
            next = swap;
        }
        reused += tree.shared;
        branches += tree.branches;
        empty += tree.empty;
        full += tree.full;
        sparse += tree.sparse;
        dense += tree.dense;
        free_residue_tree(&tree);
        free(expected);
        free(next);
    }
    if (!reused || !empty || !full || !sparse || !dense || branches != reused + empty + full + sparse + dense)
        return 2;
    printf("{\"cases\":%u,\"residue_checks\":%llu,\"shared_branches\":%llu}\n",
           cases, (unsigned long long)checked, (unsigned long long)reused);
}
