/* Level-batched Light search.
 *
 * The DFS runs as usual until a node needs a table lookup.  Such nodes are
 * parked in per-level queues instead of being looked up one by one, and the
 * queues are drained in chunks of one level each: all lookups of a chunk sit
 * in the same row and are issued in a tight loop that prefetches the lookup
 * LIGHT_PF_DIST entries ahead, so many cache misses are in flight at once
 * instead of one.
 *
 * Every node is still visited exactly once and every pruning rule is the
 * same; each rule only looks at the node itself, so the order of visits does
 * not change which nodes are visited.  Node, lookup, hit and candidate counts
 * therefore match light_dfs exactly.
 *
 * Draining always works on the deepest level holding at least
 * LIGHT_MIN_CHUNK nodes (a DFS whose steps are chunks), so the queues stay
 * bounded however wide the tree below the parked nodes is.  Each job is
 * drained completely before the next job is taken, so threads stay balanced
 * as in the plain DFS.
 */
#ifndef LIGHT_PF_DIST
#define LIGHT_PF_DIST 16
#endif
#ifndef LIGHT_CHUNK
#define LIGHT_CHUNK 1024
#endif
#ifndef LIGHT_MIN_CHUNK
#define LIGHT_MIN_CHUNK 256
#endif

/* Queue entry: 24 bytes instead of 40 (n <= 64 and B <= 28 fit easily). */
typedef struct { double rem; uint64_t mask; uint32_t r; uint8_t i, picked; } qst;

static inline qst q_pack(st s) { return (qst){s.rem, s.mask, (uint32_t)s.r, (uint8_t)s.i, (uint8_t)s.picked}; }
static inline st q_unpack(qst q) { return (st){q.i, q.rem, q.r, q.picked, q.mask}; }

typedef struct { qst *a; size_t len, cap; } st_vec;

typedef struct {
    st_vec ready[65];   /* checked nodes waiting for their lookup in rows[level] */
    size_t parked;      /* nodes parked by the DFS since the last drain */
} light_batch;

static inline void st_vec_push(st_vec *v, st s) {
    if (v->len == v->cap) {
        size_t cap = v->cap ? 2 * v->cap : 256;
        qst *a = realloc(v->a, cap * sizeof(qst));
        if (!a) { perror("allocate"); exit(3); }
        v->a = a;
        v->cap = cap;
    }
    v->a[v->len++] = q_pack(s);
}

/* Cheap checks before the lookup: count bound, item-size jump, suffix sum.
   Returns 0 when the node is cut.  May advance s->i (the jump). */
static inline int light_prepare(const lctx *restrict c, st *restrict s) {
    double rem = s->rem, tl = slack(rem, c->Td);
    int i = s->i;
    if (c->cr >= 0) {
        int need = c->cr - s->picked;
        if (need < 0 || need > n - i || c->asc[need] > rem + tl ||
            rem > prefix_window_upper(c, i, need) + tl) return 0;
    }
    if (i < n && c->vd[i] > rem + tl) {
        int a = i, b = n;
        while (a < b) { int m = (a + b) / 2; if (c->vd[m] > rem + tl) a = m + 1; else b = m; }
        s->i = a;
        if (rem > c->suf[a] + tl) return 0;
    }
    return 1;
}

/* Visit a child: count it, run the cheap checks, park it for its lookup. */
static inline void light_visit_child(const lctx *restrict c, st s, light_batch *restrict b,
                                     uint64_t *restrict nodes) {
    ++*nodes;
    if (light_prepare(c, &s)) st_vec_push(&b->ready[s.i], s);
}

/* Everything after a successful lookup: the leaf check, or the children. */
static inline void light_expand_into(const lctx *restrict c, const st *restrict s, acc_t *restrict acc,
                                     light_batch *restrict b, uint64_t *restrict nodes) {
    int i = s->i, picked = s->picked;
    double rem = s->rem, tl = slack(rem, c->Td);
    uint64_t r = s->r, mask = s->mask;
    if (i == n) {
        if (r == 0 && fabs(rem) <= tl && (c->cr < 0 || picked == c->cr)) {
            acc->candidates++;
            if (exact_match(mask)) acc_rec(acc, mask);
        }
        return;
    }
    int ni = i + 1;
    int can_skip = rem <= c->suf[ni] + tl;
    int can_take = c->vd[i] <= rem + tl;
    if (c->cr >= 0) {
        int need = c->cr - picked;
        double rt = rem - c->vd[i];
        can_skip = can_skip && need <= n - ni && c->asc[need] <= rem + tl &&
                   rem <= prefix_window_upper(c, ni, need) + tl;
        can_take = can_take && need - 1 >= 0 && need - 1 <= n - ni && c->asc[need - 1] <= rt + tl &&
                   rt <= prefix_window_upper(c, ni, need - 1) + tl;
    }
    if (can_take)
        light_visit_child(c, (st){ni, rem - c->vd[i], (r - c->res[i]) & c->mmask, picked + 1,
                                  mask | c->bit[i]}, b, nodes);
    if (can_skip)
        light_visit_child(c, (st){ni, rem, r, picked, mask}, b, nodes);
}

static inline int light_row_contains(int tree, const void *row, uint64_t r);
static inline void light_row_prefetch_root(const void *row, uint64_t r);
static inline void light_row_prefetch_leaf(int tree, const void *row, uint64_t r);

/* One chunk: the last `len` parked nodes of `level`. */
static void light_batch_chunk(const lctx *restrict c, light_batch *restrict b, acc_t *restrict acc,
                              int level, uint64_t *restrict nodes) {
    st_vec *p = &b->ready[level];
    size_t end = p->len, start = end > LIGHT_CHUNK ? end - LIGHT_CHUNK : 0, len = end - start;
    const qst *q = p->a + start;    /* children go to deeper levels, never into p */
    p->len = start;
    const void *row = c->rows[level];
    if (!row) {                     /* no table row at this level: nothing to look up */
        for (size_t j = 0; j < len; ++j) {
            st s = q_unpack(q[j]);
            light_expand_into(c, &s, acc, b, nodes);
        }
        return;
    }
    const int tree = c->row_tree[level];
    uint64_t hits = 0;
    if (tree) {
        /* two dependent loads: root entry far ahead, leaf word nearer */
        for (size_t j = 0; j < len && j < 2 * LIGHT_PF_DIST; ++j) light_row_prefetch_root(row, q[j].r);
        for (size_t j = 0; j < len && j < LIGHT_PF_DIST; ++j) light_row_prefetch_leaf(1, row, q[j].r);
    } else {
        for (size_t j = 0; j < len && j < LIGHT_PF_DIST; ++j) light_row_prefetch_leaf(0, row, q[j].r);
    }
    for (size_t j = 0; j < len; ++j) {
        if (tree) {
            if (j + 2 * LIGHT_PF_DIST < len) light_row_prefetch_root(row, q[j + 2 * LIGHT_PF_DIST].r);
            if (j + LIGHT_PF_DIST < len) light_row_prefetch_leaf(1, row, q[j + LIGHT_PF_DIST].r);
        } else if (j + LIGHT_PF_DIST < len) {
            light_row_prefetch_leaf(0, row, q[j + LIGHT_PF_DIST].r);
        }
        if (light_row_contains(tree, row, q[j].r)) {
            hits++;
            st s = q_unpack(q[j]);
            light_expand_into(c, &s, acc, b, nodes);
        }
    }
    acc->lookups += len;
    acc->hits += hits;
}

/* Work on the deepest level holding at least LIGHT_MIN_CHUNK nodes.  Smaller
   levels wait for more nodes, which keeps chunks large; the final drain of a
   job empties them too, shallowest level first. */
static void light_batch_drain(const lctx *restrict c, light_batch *restrict b, acc_t *restrict acc,
                              int final) {
    uint64_t nodes = 0;
    for (;;) {
        int level = n;
        while (level >= 0 && b->ready[level].len < LIGHT_MIN_CHUNK) level--;
        if (level < 0) {
            if (!final) break;
            level = 0;
            while (level <= n && !b->ready[level].len) level++;
            if (level > n) break;
        }
        light_batch_chunk(c, b, acc, level, &nodes);
    }
    b->parked = 0;
    acc->nodes += nodes;
}

/* light_dfs, except that a node needing a lookup is parked instead. */
static void light_dfs_batched(const lctx *restrict c, st start, acc_t *restrict acc,
                              light_batch *restrict b) {
    st stack[130]; int sp = 0;
    uint64_t local_nodes = 0;
    stack[sp++] = start;
    while (sp) {
        st s = stack[--sp];
        for (;;) {
            local_nodes++;
            if (!light_prepare(c, &s)) break;
            if (c->rows[s.i] || s.i == n) {
                st_vec_push(&b->ready[s.i], s);
                if (++b->parked >= LIGHT_MIN_CHUNK) light_batch_drain(c, b, acc, 0);
                break;
            }
            /* no table row here (upper levels): same expansion as light_dfs */
            int i = s.i, ni = i + 1;
            double rem = s.rem, tl = slack(rem, c->Td);
            int can_skip = rem <= c->suf[ni] + tl;
            int can_take = c->vd[i] <= rem + tl;
            if (c->cr >= 0) {
                int need = c->cr - s.picked;
                double rt = rem - c->vd[i];
                can_skip = can_skip && need <= n - ni && c->asc[need] <= rem + tl &&
                           rem <= prefix_window_upper(c, ni, need) + tl;
                can_take = can_take && need - 1 >= 0 && need - 1 <= n - ni && c->asc[need - 1] <= rt + tl &&
                           rt <= prefix_window_upper(c, ni, need - 1) + tl;
            }
            if (can_skip) {
                if (can_take) stack[sp++] = (st){ni, rem, s.r, s.picked, s.mask};
                else { s.i = ni; continue; }
            } else if (!can_take) break;
            s = (st){ni, rem - c->vd[i], (s.r - c->res[i]) & c->mmask, s.picked + 1, s.mask | c->bit[i]};
        }
    }
    acc->nodes += local_nodes;
}

static void light_search_batched(const lctx *restrict c, const st *restrict jobs, size_t nj) {
    #pragma omp parallel
    {
        acc_t acc = {0};
        light_batch *b = checked_alloc(1, sizeof(light_batch), 1);
        /* each job is finished (final drain) before the next one is taken,
           so dynamic scheduling balances the threads as in the plain DFS */
        #pragma omp for schedule(dynamic, 1)
        for (size_t k = 0; k < nj; k++) {
            light_dfs_batched(c, jobs[k], &acc, b);
            light_batch_drain(c, b, &acc, 1);
        }
        for (int i = 0; i <= n; ++i) free(b->ready[i].a);
        free(b);
        acc_merge(&acc);
    }
}
