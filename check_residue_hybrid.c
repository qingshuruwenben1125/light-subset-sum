/* Compile separately from the benchmark. Test every residue in every row of
   the hybrid table (bitmap rows and tree rows) against a byte-per-residue
   reference, on the same random and structured cases as check_residue_tree. */
#define main benchmark_main
#include "ssbench.c"
#undef main

static uint64_t seed = UINT64_C(0x5be0cd19137e2179);

static uint64_t next_random(void) {
    seed = splitmix(seed);
    return seed;
}

int main(void) {
    const unsigned cases = 2500;
    uint64_t checked = 0;
    size_t flat_rows = 0, tree_rows = 0, shared = 0, shared_from_flat = 0;
    for (unsigned trial = 0; trial < cases; ++trial) {
        residue_hybrid h = {0};
        unsigned B = 6 + trial % 9;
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
        build_residue_hybrid(&h, residues, (int)B);
        for (int i = n; i >= 0; --i) {
            const void *row = h.rows[i];
            for (unsigned r = 0; r < limit; ++r) {
                int seen = row ? light_row_contains(h.is_tree[i], row, r) : 1;
                if (seen != expected[r]) {
                    fprintf(stderr, "mismatch: trial=%u width=%u suffix=%d tree=%d residue=%u\n",
                            trial, B, i, h.is_tree[i], r);
                    return 1;
                }
            }
            checked += limit;
            if (row && h.is_tree[i] && i < n && !h.is_tree[i + 1] && h.rows[i + 1]) {
                /* count leaves that point into the bitmap of row i+1 */
                size_t words = (size_t)1 << (B - 6), width = words < LEAF_WORDS ? words : LEAF_WORDS;
                const uint64_t *flat = h.rows[i + 1];
                for (size_t k = 0; k < words / width; ++k) {
                    uintptr_t e = ((const uintptr_t *)row)[k];
                    if (e > LEAF_FULL && (const uint64_t *)e >= flat && (const uint64_t *)e < flat + words)
                        shared_from_flat++;
                }
            }
            if (i == 0) break;
            unsigned shift = (unsigned)residues[i - 1];
            for (unsigned r = 0; r < limit; ++r)
                next[r] = expected[r] | expected[(r - shift) & mask];
            unsigned char *swap = expected;
            expected = next;
            next = swap;
        }
        flat_rows += h.flat_rows;
        tree_rows += h.tree_rows;
        shared += h.shared;
        free_residue_hybrid(&h);
        free(expected);
        free(next);
    }
    if (!flat_rows || !tree_rows || !shared || !shared_from_flat) {
        fprintf(stderr, "coverage gap: flat=%zu tree=%zu shared=%zu shared_from_flat=%zu\n",
                flat_rows, tree_rows, shared, shared_from_flat);
        return 2;
    }
    printf("{\"cases\":%u,\"residue_checks\":%llu,\"flat_rows\":%zu,\"tree_rows\":%zu,"
           "\"shared_leaves\":%zu,\"shared_from_bitmap_rows\":%zu}\n",
           cases, (unsigned long long)checked, flat_rows, tree_rows, shared, shared_from_flat);
}
