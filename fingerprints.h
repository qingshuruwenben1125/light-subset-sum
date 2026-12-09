/* Each entry occupies 12 bytes. In MITM the entry index is the right mask.
 * The bucket array and link arrays store one-based indices, with zero as null.
 */
typedef struct {
    uint64_t *key;
    uint32_t *link, *head;
    size_t buckets;
} fp_table;

static void *checked_alloc(size_t count, size_t width, int zero) {
    void *p = zero ? calloc(count, width) : malloc(count * width);
    if (!p) { perror("allocate"); exit(3); }
    return p;
}

static fp_table fp_make(size_t entries, size_t buckets) {
    return (fp_table){
        checked_alloc(entries, sizeof(uint64_t), 0),
        checked_alloc(entries, sizeof(uint32_t), 0),
        checked_alloc(buckets, sizeof(uint32_t), 1),
        buckets
    };
}

static void fp_free(fp_table *tab) {
    free(tab->key);
    free(tab->link);
    free(tab->head);
}

static size_t fp_bucket(const fp_table *tab, uint64_t key) {
    return splitmix(key) & (tab->buckets - 1);
}

static void fp_insert(fp_table *tab, uint32_t id, uint64_t key) {
    size_t bucket = fp_bucket(tab, key);
    tab->key[id] = key;
    tab->link[id] = tab->head[bucket];
    tab->head[bucket] = id + 1;
}

static int exact_match(uint64_t mask) {
    big remaining = T;
    const big zero = {0};
    while (mask) {
        unsigned i = __builtin_ctzll(mask);
        if (big_sub(&remaining, &remaining, &A[i])) return 0;
        mask &= mask - 1;
    }
    return big_eq(&remaining, &zero);
}

static void mitm_fp(int right_bits) {
    if (right_bits < 1 || right_bits > 30 || right_bits >= n) {
        fprintf(stderr, "right side must have 1..30 items and leave at least one left item\n");
        exit(2);
    }
    int left_bits = n - right_bits;
    size_t count = (size_t)1 << right_bits;
    double build_start = now();
    size_t buckets = count >> 1;
    const char *bucket_option = getenv("MITM_BUCKET_BITS");
    if (bucket_option) {
        char *end = NULL;
        long bits = strtol(bucket_option, &end, 10);
        if (!*bucket_option || *end || bits < 0 || bits > right_bits) {
            fprintf(stderr, "MITM_BUCKET_BITS must be between 0 and the right-side size\n");
            exit(2);
        }
        buckets = (size_t)1 << bits;
    }
    fp_table tab = fp_make(count, buckets);
    table_bytes = count * 12 + buckets * 4;
    fp_insert(&tab, 0, 0);
    uint64_t sum = 0;
    for (uint32_t i = 1; i < count; ++i) {
        unsigned bit = __builtin_ctz(i);
        uint32_t mask = i ^ (i >> 1);
        uint64_t value = A[left_bits + bit].w[0];
        sum += mask & (1U << bit) ? value : -value;
        fp_insert(&tab, mask, sum);
    }

    build_seconds = now() - build_start;
    uint64_t limit = UINT64_C(1) << left_bits;
    #pragma omp parallel
    {
        acc_t acc = {0};
        unsigned threads = omp_get_num_threads(), rank = omp_get_thread_num();
        uint64_t first = limit / threads * rank + (rank < limit % threads ? rank : limit % threads);
        uint64_t end = first + limit / threads + (rank < limit % threads);
        uint64_t mask = first ^ (first >> 1), left_sum = 0;
        for (uint64_t bits = mask; bits; bits &= bits - 1)
            left_sum += A[__builtin_ctzll(bits)].w[0];

        for (uint64_t i = first; i < end; ++i) {
            uint64_t key = T.w[0] - left_sum;
            int hit = 0;
            for (uint32_t entry = tab.head[fp_bucket(&tab, key)]; entry; entry = tab.link[entry - 1]) {
                uint32_t id = entry - 1;
                if (tab.key[id] != key) continue;
                hit = 1;
                acc.candidates++;
                uint64_t full_mask = mask | ((uint64_t)id << left_bits);
                if (exact_match(full_mask)) acc_rec(&acc, full_mask);
            }
            acc.hits += hit;
            if (i + 1 == end) break;
            unsigned bit = __builtin_ctzll(i + 1);
            mask ^= UINT64_C(1) << bit;
            uint64_t value = A[bit].w[0];
            left_sum += mask & (UINT64_C(1) << bit) ? value : -value;
        }
        acc.lookups = acc.nodes = end - first;
        acc_merge(&acc);
    }
    fp_free(&tab);
}
