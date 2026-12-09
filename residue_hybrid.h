/* Hybrid suffix residue table.
 *
 * Each suffix row is stored in whichever form is smaller:
 *   - a plain bitmap (one load per lookup), chosen for the dense middle rows,
 *     where the tree form cannot compress anything and only adds a root;
 *   - a tree root with packed / complemented / shared leaves (residue_tree.h),
 *     chosen for sparse rows near the leaves and nearly full rows near the top.
 * A tree leaf identical to the same leaf of the next shorter suffix row is
 * shared, whether that row is a tree (its leaf pointer is copied) or a bitmap
 * (the pointer goes straight into that bitmap).
 */
typedef struct {
    void *rows[65];               /* uint64_t bitmap, or uintptr_t tree root */
    unsigned char is_tree[65];
    unsigned char *arenas[65];    /* leaf storage of tree rows */
    size_t flat_rows, tree_rows, shared, empty, full, sparse, dense, scratch_bytes;
} residue_hybrid;

/* Store row i (bitmap `words`); `previous` is the bitmap of row i+1 or NULL.
   Returns 0 when the row is saturated (every residue reachable). */
static int hybrid_store_row(residue_hybrid *h, int i, const uint64_t *words, const uint64_t *previous,
                            size_t width, size_t leaves, leaf_plan *plans) {
    size_t leaf_bytes = width * sizeof(uint64_t), bytes = 0;
    int saturated = 1;
    for (size_t k = 0; k < leaves; ++k) {
        const uint64_t *leaf = words + k * width;
        plans[k] = classify_leaf(leaf, width);
        saturated &= plans[k].kind == LEAF_FULL;
        if (plans[k].bytes && previous && !memcmp(leaf, previous + k * width, leaf_bytes))
            plans[k] = (leaf_plan){.kind = LEAF_REUSE};
        plans[k].offset = bytes;
        bytes += plans[k].bytes;
    }
    if (saturated) return 0;

    size_t flat_bytes = leaves * leaf_bytes, tree_bytes = leaves * sizeof(uintptr_t) + bytes;
    if (tree_bytes >= flat_bytes) {
        uint64_t *copy = checked_alloc(leaves * width, sizeof(uint64_t), 0);
        memcpy(copy, words, flat_bytes);
        h->rows[i] = copy;
        h->is_tree[i] = 0;
        h->flat_rows++;
        table_bytes += flat_bytes;
        return 1;
    }

    uintptr_t *root = checked_alloc(leaves, sizeof(uintptr_t), 0);
    unsigned char *arena = bytes ? checked_alloc(bytes, 1, 0) : NULL;
    for (size_t k = 0; k < leaves; ++k) {
        leaf_plan p = plans[k];
        if (!p.bytes) {
            if (p.kind == LEAF_FULL) { root[k] = LEAF_FULL; h->full++; }
            else if (p.kind == LEAF_REUSE) {
                /* row i+1 holds the identical leaf */
                root[k] = h->is_tree[i + 1] ? ((const uintptr_t *)h->rows[i + 1])[k]
                                            : (uintptr_t)((const uint64_t *)h->rows[i + 1] + k * width);
                h->shared++;
            } else { root[k] = 0; h->empty++; }
            continue;
        }
        const uint64_t *leaf = words + k * width;
        unsigned char *block = arena + p.offset;
        root[k] = (uintptr_t)block | p.kind;
        if (!p.kind) { memcpy(block, leaf, leaf_bytes); h->dense++; continue; }
        uint64_t *packed = (uint64_t *)block;
        *packed++ = p.occupied;
        uint64_t flip = p.kind == LEAF_COMPLEMENT ? UINT64_MAX : 0;
        for (uint32_t m = p.occupied; m; m &= m - 1)
            *packed++ = leaf[__builtin_ctz(m)] ^ flip;
        h->sparse++;
    }
    h->rows[i] = root;
    h->arenas[i] = arena;
    h->is_tree[i] = 1;
    h->tree_rows++;
    table_bytes += tree_bytes;
    return 1;
}

static void build_residue_hybrid(residue_hybrid *h, const uint64_t *residues, int B) {
    size_t words = (size_t)1 << (B - 6);
    size_t width = words < LEAF_WORDS ? words : LEAF_WORDS;
    size_t leaves = words / width;
    leaf_plan *plans = checked_alloc(leaves, sizeof(*plans), 0);
    uint64_t *current = checked_alloc(words, sizeof(uint64_t), 1);
    uint64_t *next = checked_alloc(words, sizeof(uint64_t), 0);
    h->scratch_bytes = 2 * words * sizeof(uint64_t) + leaves * sizeof(*plans);
    current[0] = 1;
    hybrid_store_row(h, n, current, NULL, width, leaves, plans);
    for (int i = n - 1; i >= 0; --i) {
        size_t whole = residues[i] >> 6;
        unsigned bits = residues[i] & 63;
        #pragma omp parallel for schedule(static) if (words >= 4096)
        for (size_t k = 0; k < words; ++k) {
            size_t src = (k - whole) & (words - 1);
            size_t before = (src - 1) & (words - 1);
            uint64_t shifted = bits ? (current[src] << bits) | (current[before] >> (64 - bits))
                                    : current[src];
            next[k] = current[k] | shifted;
        }
        if (!hybrid_store_row(h, i, next, current, width, leaves, plans)) break;
        uint64_t *swap = current;
        current = next;
        next = swap;
    }
    free(current);
    free(next);
    free(plans);
}

static void free_residue_hybrid(residue_hybrid *h) {
    for (int i = 0; i <= n; ++i) {
        free(h->rows[i]);
        free(h->arenas[i]);
    }
}
