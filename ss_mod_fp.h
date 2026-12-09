typedef struct {
    uint64_t *sum;
    size_t *start;
    uint32_t *ids;
    size_t count;
} fp_quarter;

static fp_quarter make_quarter(int from, int width, size_t classes, int partition) {
    size_t count = (size_t)1 << width;
    fp_quarter q = {checked_alloc(count, sizeof(uint64_t), 0), NULL, NULL, count};
    q.sum[0] = 0;
    for (size_t i = 1; i < count; ++i) {
        unsigned bit = __builtin_ctzll(i);
        q.sum[i] = q.sum[i & (i - 1)] + A[from + bit].w[0];
    }
    if (!partition) return q;

    q.start = checked_alloc(classes + 1, sizeof(size_t), 1);
    q.ids = checked_alloc(count, sizeof(uint32_t), 0);
    for (size_t i = 0; i < count; ++i)
        q.start[(q.sum[i] & (classes - 1)) + 1]++;
    for (size_t i = 0; i < classes; ++i)
        q.start[i + 1] += q.start[i];

    size_t *next = checked_alloc(classes, sizeof(size_t), 0);
    memcpy(next, q.start, classes * sizeof(size_t));
    for (size_t i = 0; i < count; ++i)
        q.ids[next[q.sum[i] & (classes - 1)]++] = (uint32_t)i;
    free(next);
    return q;
}

static void ss_mod_fp(void) {
    double build_start = now();
    int b0 = n / 4, b1 = n / 2 - b0, b2 = (n - n / 2) / 2;
    int b3 = n - n / 2 - b2;
    int o2 = b0 + b1, o3 = o2 + b2;
    int bits = b1 < b3 ? b1 : b3;
    size_t classes = (size_t)1 << (bits > 0 ? bits : 1);
    uint64_t mask = classes - 1;
    fp_quarter q0 = make_quarter(0, b0, classes, 0), q1 = make_quarter(b0, b1, classes, 1);
    fp_quarter q2 = make_quarter(o2, b2, classes, 0), q3 = make_quarter(o3, b3, classes, 1);
    size_t quarter_bytes = (q0.count + q1.count + q2.count + q3.count) * 8
                         + (q1.count + q3.count) * 4 + 2 * (classes + 1) * sizeof(size_t);
    size_t total_group_bytes = 0;
    build_seconds = now() - build_start;

    #pragma omp parallel reduction(+:total_group_bytes)
    {
        acc_t acc = {0};
        size_t capacity = 0;
        fp_table tab = {0};
        uint32_t *pair_masks = NULL;
        #pragma omp for schedule(dynamic, 16)
        for (size_t residue = 0; residue < classes; ++residue) {
            uint64_t right_class = (T.w[0] - residue) & mask;
            size_t right_count = 0;
            for (size_t c = 0; c < q2.count; ++c) {
                size_t d_residue = (right_class - q2.sum[c]) & mask;
                right_count += q3.start[d_residue + 1] - q3.start[d_residue];
            }
            if (!right_count) continue;
            if (right_count > UINT32_MAX) {
                fprintf(stderr, "too many pairs in a fingerprint group\n");
                exit(3);
            }
            size_t needed = 1;
            while (needed < right_count) needed <<= 1;
            size_t buckets = needed > 1 ? needed / 2 : 1;
            if (right_count > capacity) {
                fp_free(&tab);
                free(pair_masks);
                capacity = needed;
                tab = fp_make(capacity, buckets);
                pair_masks = checked_alloc(capacity, sizeof(uint32_t), 0);
            } else {
                tab.buckets = buckets;
                memset(tab.head, 0, buckets * sizeof(uint32_t));
            }

            uint32_t id = 0;
            for (size_t c = 0; c < q2.count; ++c) {
                size_t d_residue = (right_class - q2.sum[c]) & mask;
                for (size_t k = q3.start[d_residue]; k < q3.start[d_residue + 1]; ++k) {
                    uint32_t d = q3.ids[k];
                    fp_insert(&tab, id, q2.sum[c] + q3.sum[d]);
                    pair_masks[id++] = (uint32_t)c | (d << b2);
                }
            }

            for (size_t a = 0; a < q0.count; ++a) {
                size_t b_residue = (residue - q0.sum[a]) & mask;
                for (size_t k = q1.start[b_residue]; k < q1.start[b_residue + 1]; ++k) {
                    uint32_t b = q1.ids[k];
                    uint64_t key = T.w[0] - (q0.sum[a] + q1.sum[b]);
                    uint64_t left = (uint64_t)a | ((uint64_t)b << b0);
                    int hit = 0;
                    for (uint32_t el = tab.head[fp_bucket(&tab, key)]; el; el = tab.link[el - 1]) {
                        if (tab.key[el - 1] != key) continue;
                        hit = 1;
                        acc.candidates++;
                        uint64_t full = left | ((uint64_t)pair_masks[el - 1] << o2);
                        if (exact_match(full)) acc_rec(&acc, full);
                    }
                    acc.lookups++;
                    acc.hits += hit;
                }
            }
        }
        acc.nodes = acc.lookups;
        acc_merge(&acc);
        total_group_bytes += capacity * 16 + (capacity > 1 ? capacity / 2 : capacity) * sizeof(uint32_t);
        fp_free(&tab);
        free(pair_masks);
    }
    table_bytes = quarter_bytes + total_group_bytes;
    free(q0.sum); free(q1.sum); free(q2.sum); free(q3.sum);
    free(q1.start); free(q1.ids); free(q3.start); free(q3.ids);
}
