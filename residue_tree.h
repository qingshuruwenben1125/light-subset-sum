/* Each suffix owns a root and a packed arena. Root entries may refer to an
   older arena, so all arenas remain alive until DFS finishes. */
enum {
    LEAF_BITS = 11,
    LEAF_WORDS = 1 << (LEAF_BITS - 6),
    LEAF_FULL = 1,
    LEAF_PACKED = 2,
    LEAF_COMPLEMENT = 3,
    LEAF_TAG_MASK = 3,
    LEAF_REUSE = 4
};

typedef struct {
    uintptr_t *branches;
    unsigned char *arena;
} residue_root;

typedef struct {
    residue_root roots[65];
    size_t branches, shared, empty, full, sparse, dense, scratch_bytes;
} residue_tree;

typedef struct {
    size_t offset;
    size_t bytes;
    uint32_t occupied;
    unsigned kind;
} leaf_plan;

static inline int residue_tree_contains(const uintptr_t *branches, uint64_t residue) {
    uintptr_t entry = branches[residue >> LEAF_BITS];
    if (entry <= LEAF_FULL) return entry == LEAF_FULL;
    unsigned bit = residue & ((1U << LEAF_BITS) - 1);
    unsigned kind = entry & LEAF_TAG_MASK;
    if (!kind) {
        const uint64_t *words = (const uint64_t *)entry;
        return (words[bit >> 6] >> (bit & 63)) & 1;
    }
    const uint64_t *words = (const uint64_t *)(entry & ~(uintptr_t)LEAF_TAG_MASK);
    uint32_t occupied = (uint32_t)words[0];
    uint32_t flag = UINT32_C(1) << (bit >> 6);
    int present = 0;
    if (occupied & flag) {
        unsigned index = 1 + __builtin_popcount(occupied & (flag - 1));
        present = (words[index] >> (bit & 63)) & 1;
    }
    return present ^ (kind == LEAF_COMPLEMENT);
}

static leaf_plan classify_leaf(const uint64_t *words, size_t width) {
    uint32_t occupied = 0, missing = 0;
    for (size_t j = 0; j < width; ++j) {
        occupied |= (uint32_t)(words[j] != 0) << j;
        missing |= (uint32_t)(words[j] != UINT64_MAX) << j;
    }
    if (!occupied) return (leaf_plan){0};
    if (!missing) return (leaf_plan){.kind = LEAF_FULL};
    unsigned nz = __builtin_popcount(occupied), nf = __builtin_popcount(missing);
    int complement = nf < nz;
    size_t packed_words = 1 + (complement ? nf : nz);
    if (packed_words < width) {
        return (leaf_plan){.kind = complement ? LEAF_COMPLEMENT : LEAF_PACKED,
                           .bytes = packed_words * sizeof(uint64_t),
                           .occupied = complement ? missing : occupied};
    }
    return (leaf_plan){.bytes = width * sizeof(uint64_t)};
}

static residue_root pack_residue_root(residue_tree *tree, const uint64_t *words,
                                      const uint64_t *previous, const residue_root *prior,
                                      size_t width, size_t leaves, leaf_plan *plans) {
    size_t leaf_bytes = width * sizeof(uint64_t);
    size_t bytes = 0;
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
    if (saturated) return (residue_root){0};

    residue_root root = {
        .branches = checked_alloc(leaves, sizeof(uintptr_t), 0),
        .arena = bytes ? checked_alloc(bytes, 1, 0) : NULL
    };
    for (size_t k = 0; k < leaves; ++k) {
        leaf_plan p = plans[k];
        if (!p.bytes) {
            if (p.kind == LEAF_FULL) {
                root.branches[k] = LEAF_FULL;
                tree->full++;
            } else if (p.kind == LEAF_REUSE) {
                root.branches[k] = prior->branches[k];
                tree->shared++;
            } else {
                root.branches[k] = 0;
                tree->empty++;
            }
            continue;
        }

        const uint64_t *leaf = words + k * width;
        unsigned char *block = root.arena + p.offset;
        root.branches[k] = (uintptr_t)block | p.kind;
        if (!p.kind) {
            memcpy(block, leaf, leaf_bytes);
            tree->dense++;
            continue;
        }

        uint64_t *packed = (uint64_t *)block;
        *packed++ = p.occupied;
        uint64_t flip = p.kind == LEAF_COMPLEMENT ? UINT64_MAX : 0;
        for (uint32_t mask = p.occupied; mask; mask &= mask - 1)
            *packed++ = leaf[__builtin_ctz(mask)] ^ flip;
        tree->sparse++;
    }
    tree->branches += leaves;
    table_bytes += leaves * sizeof(uintptr_t) + bytes;
    return root;
}

static void build_residue_tree(residue_tree *tree, const uint64_t *residues, int B) {
    size_t words = (size_t)1 << (B - 6);
    size_t width = words < LEAF_WORDS ? words : LEAF_WORDS;
    size_t leaves = words / width;
    leaf_plan *plans = checked_alloc(leaves, sizeof(*plans), 0);
    uint64_t *current = checked_alloc(words, sizeof(uint64_t), 1);
    uint64_t *next = checked_alloc(words, sizeof(uint64_t), 0);
    tree->scratch_bytes = 2 * words * sizeof(uint64_t) + leaves * sizeof(*plans);
    current[0] = 1;
    tree->roots[n] = pack_residue_root(tree, current, NULL, NULL, width, leaves, plans);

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
        tree->roots[i] = pack_residue_root(tree, next, current, &tree->roots[i + 1],
                                          width, leaves, plans);
        if (!tree->roots[i].branches) break;
        uint64_t *swap = current;
        current = next;
        next = swap;
    }
    free(current);
    free(next);
    free(plans);
}

static void free_residue_tree(residue_tree *tree) {
    for (int i = 0; i <= n; ++i) {
        free(tree->roots[i].branches);
        free(tree->roots[i].arena);
    }
}

/* Prefetch the word residue_tree_contains will read (root entry must be cached). */
static inline void residue_tree_prefetch(const uintptr_t *branches, uint64_t residue) {
    uintptr_t entry = branches[residue >> LEAF_BITS];
    if (entry <= LEAF_FULL) return;
    unsigned bit = residue & ((1U << LEAF_BITS) - 1);
    const uint64_t *words = (const uint64_t *)(entry & ~(uintptr_t)LEAF_TAG_MASK);
    if (!(entry & LEAF_TAG_MASK)) __builtin_prefetch(&words[bit >> 6], 0, LIGHT_PF_LOCALITY);
    else __builtin_prefetch(words, 0, LIGHT_PF_LOCALITY);
}
