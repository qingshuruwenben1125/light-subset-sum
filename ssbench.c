/*
    * Subset-sum benchmark: every algorithm lists ALL solutions and reports
    *        count + order-independent checksum of solution masks (original positions).
    *
    *        light_t     Light V3.5 idea, single thread: DFS in descending order,
    *                    suffix-sum / item-size / item-count bounds, plus the suffix
    *                    residue table (low B bits of the remaining target).   Inner nodes
use
    *                    only doubles (for bounds) and B-bit residues; exact multiword
    *                    arithmetic happens only at candidate leaves.
    *        light_n     Same DFS without the residue table.
    *        mitm_hash Horowitz–Sahni meet-in-the-middle, hash table on exact half sums.
    *        mitm_sort Same, sorted lists + two pointers (no hash table).
    *        ss          Schroeppel–Shamir: four quarter lists, two heaps, O(2^(n/4))
memory.
    *
    * Numbers are fixed-width unsigned integers of WORDS 64-bit words (compile -
DWORDS=k).
    * Usage: ssbench ALGO INPUT_FILE [RESIDUE_BITS]
    * Input file: n, T, then n non-negative decimal integers, whitespace separated.
    */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <time.h>
#include <unistd.h>
#include <omp.h>


#ifndef WORDS
#define WORDS 1
#endif
#ifndef LIGHT_PF_LOCALITY
#define LIGHT_PF_LOCALITY 3
#endif


typedef struct { uint64_t w[WORDS]; } big;


static int big_cmp(const big *a, const big *b) {
         for (int i = WORDS - 1; i >= 0; i--) {
                  if (a->w[i] != b->w[i]) return a->w[i] < b->w[i] ? -1 : 1;
         }
         return 0;
}
static int big_eq(const big *a, const big *b) {
         for (int i = 0; i < WORDS; i++) if (a->w[i] != b->w[i]) return 0;
     return 1;
}
static void big_add(big *r, const big *a, const big *b) {
     unsigned __int128 c = 0;
     for (int i = 0; i < WORDS; i++) {
          c += (unsigned __int128)a->w[i] + b->w[i];
          r->w[i] = (uint64_t)c;
          c >>= 64;
     }
     if (c) { fprintf(stderr, "overflow: raise WORDS\n"); exit(3); }
}
/* r = a - b, returns 1 if a < b (result then meaningless) */
static int big_sub(big *r, const big *a, const big *b) {
     unsigned __int128 borrow = 0;
     for (int i = 0; i < WORDS; i++) {
          unsigned __int128 x = (unsigned __int128)a->w[i];
          unsigned __int128 y = (unsigned __int128)b->w[i] + borrow;
          if (x >= y) { r->w[i] = (uint64_t)(x - y); borrow = 0; }
          else { r->w[i] = (uint64_t)((x + ((unsigned __int128)1 << 64)) - y);
borrow = 1; }
     }
     return (int)borrow;
}
/* doubles are only used for bounds; every value is scaled by 2^-SCALE so that
numbers
    far beyond 1e308 stay finite.      The same scale is applied to all values and to
T. */
static int SCALE = 0;
static double big_to_d(const big *a) {
     double d = 0;
     for (int i = WORDS - 1; i >= 0; i--) if (a->w[i]) d += ldexp((double)a->w[i],
64 * i - SCALE);
     return d;
}
static int big_bits(const big *a) {
     for (int i = WORDS - 1; i >= 0; i--) if (a->w[i]) return 64 * i + 64 -
__builtin_clzll(a->w[i]);
     return 0;
}
static int big_parse(big *r, const char *s) {
     memset(r, 0, sizeof *r);
     for (; *s; s++) {
          if (*s < '0' || *s > '9') return 0;
          unsigned __int128 c = (unsigned)(*s - '0');
          for (int i = 0; i < WORDS; i++) {
              c += (unsigned __int128)r->w[i] * 10;
              r->w[i] = (uint64_t)c;
               c >>= 64;
          }
          if (c) { fprintf(stderr, "number too large for WORDS=%d\n", WORDS);
exit(3); }
    }
    return 1;
}


static uint64_t splitmix(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}


static int n;
static big T, A[64];
static uint64_t n_solutions, checksum, nodes, lookups, hits, candidates;
static size_t table_bytes;
static double build_seconds;
static double now(void);
static FILE *mask_output;

static void write_mask(uint64_t mask) {
    if (!mask_output) return;
    if (fwrite(&mask, sizeof mask, 1, mask_output) != 1) {
        perror("write solution mask");
        exit(3);
    }
}

static void record(uint64_t mask) {
    n_solutions++;
    checksum += splitmix(mask);
    write_mask(mask);
}

typedef struct { uint64_t sols, chk, nodes, lookups, hits, candidates; } acc_t;

static void acc_rec(acc_t *a, uint64_t mask) {
    a->sols++;
    a->chk += splitmix(mask);
    if (mask_output) {
        #pragma omp critical(mask_writer)
        write_mask(mask);
    }
}

static void acc_merge(const acc_t *a) {
    #pragma omp critical
    {
        n_solutions += a->sols;
        checksum += a->chk;
        nodes += a->nodes;
        lookups += a->lookups;
        hits += a->hits;
        candidates += a->candidates;
    }
}

#include "fingerprints.h"
#include "ss_mod_fp.h"
#include "dp_count.h"
#include "residue_tree.h"
#include "residue_hybrid.h"

static double now(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}


/* ------------------------------------------------------------------ Light */
/* conservative slack for double comparisons: exact for integers < 2^53, relative
otherwise */
static double slack(double a, double b) { return 1e-12 * (fabs(a) + fabs(b)) +
(SCALE ? 0.0 : 0.25); }


static residue_tree tree_stats;
static residue_hybrid hybrid_stats;

typedef struct { int i; double rem; uint64_t r; int picked; uint64_t mask; } st;
typedef struct {
    big v[64]; double vd[64]; uint64_t res[64], bit[64];
    double suf[65], pre[65], asc[65], Td; uint64_t mmask;
    void *rows[65];
    unsigned char row_tree[65];   /* row stored as tree root (else plain bitmap) */
    int use_tree, cr;
} lctx;


/* Subtracting two large cumulative sums can lose small tail items.
   Include the error of both cumulative sums in the upper bound. */
static double prefix_window_upper(const lctx *c, int start, int count) {
    double before = c->pre[start], after = c->pre[start + count];
    return (after - before) + slack(after, before);
}

/* DFS of one subtree; identical rules to the sequential version */
static void light_dfs(const lctx *restrict c, st start, acc_t *restrict acc) {
    st stack[130]; int sp = 0;
    uint64_t local_nodes = 0;
    stack[sp++] = start;
    const double Td = c->Td;
    while (sp) {
        st s = stack[--sp];
        int i = s.i; double rem = s.rem; uint64_t r = s.r; int picked = s.picked;
uint64_t mask = s.mask;
        for (;;) {
               local_nodes++;
               double tl = slack(rem, Td);
               if (c->cr >= 0) {
                   int need = c->cr - picked;
                   if (need < 0 || need > n - i || c->asc[need] > rem + tl || rem > prefix_window_upper(c, i, need) + tl) break;
               }
               if (i < n && c->vd[i] > rem + tl) {
                   int a = i, b = n;
                   while (a < b) { int m = (a + b) / 2; if (c->vd[m] > rem + tl) a =
m + 1; else b = m; }
                   i = a;
                   if (rem > c->suf[i] + tl) break;
               }
               const void *row = c->rows[i];
               if (row) {
                   int reachable = c->row_tree[i] ? residue_tree_contains(row, r)
                       : (int)((((const uint64_t *)row)[r >> 6] >> (r & 63)) & 1);
                   acc->lookups++;
                   acc->hits += reachable;
                   if (!reachable) break;
               }
               if (i == n) {
                   if (r == 0 && fabs(rem) <= tl && (c->cr < 0 || picked == c->cr))
{
                       acc->candidates++;
                       if (exact_match(mask)) acc_rec(acc, mask);
                   }
                   break;
               }
               int ni = i + 1;
               int can_skip = rem <= c->suf[ni] + tl;
               int can_take = c->vd[i] <= rem + tl;
               if (c->cr >= 0) {
                   int need = c->cr - picked;
                   double rt = rem - c->vd[i];
                   can_skip = can_skip && need <= n - ni && c->asc[need] <= rem + tl
&& rem <= prefix_window_upper(c, ni, need) + tl;
                   can_take = can_take && need - 1 >= 0 && need - 1 <= n - ni && c->asc[need - 1] <= rt + tl &&
                                 rt <= prefix_window_upper(c, ni, need - 1) + tl;
              }
              if (can_skip) {
                   if (can_take) stack[sp++] = (st){ni, rem, r, picked, mask};
                   else { i = ni; continue; }
              } else if (!can_take) break;
              rem -= c->vd[i]; r = (r - c->res[i]) & c->mmask; mask |= c->bit[i];
picked++; i = ni;
          }
    }
    acc->nodes += local_nodes;
}


static int light_batched;

#include "light_batch.h"

static inline int light_row_contains(int tree, const void *row, uint64_t r) {
    if (tree) return residue_tree_contains(row, r);
    return (int)((((const uint64_t *)row)[r >> 6] >> (r & 63)) & 1);
}

static inline void light_row_prefetch_root(const void *row, uint64_t r) {
    __builtin_prefetch(&((const uintptr_t *)row)[r >> LEAF_BITS], 0, LIGHT_PF_LOCALITY);
}

static inline void light_row_prefetch_leaf(int tree, const void *row, uint64_t r) {
    if (!tree) { __builtin_prefetch(&((const uint64_t *)row)[r >> 6], 0, LIGHT_PF_LOCALITY); return; }
    residue_tree_prefetch(row, r);
}

static void light(int use_table, int B) {
    double build_start = now();
    { int bits = big_bits(&T); for (int i = 0; i < n; i++) if (big_bits(&A[i]) >
bits) bits = big_bits(&A[i]);
        SCALE = bits > 900 ? bits - 900 : 0; }
    lctx *c = calloc(1, sizeof(lctx));
    int ord[64];
    for (int i = 0; i < n; i++) ord[i] = i;
    for (int i = 0; i < n; i++)
          for (int j = i + 1; j < n; j++)
              if (big_cmp(&A[ord[j]], &A[ord[i]]) > 0 ||
                   (big_cmp(&A[ord[j]], &A[ord[i]]) == 0 && ord[j] > ord[i])) {
                   int t = ord[i]; ord[i] = ord[j]; ord[j] = t;
              }
    c->mmask = (B >= 64) ? ~0ULL : ((1ULL << B) - 1);
    c->use_tree = use_table == 2;   /* use_table: 1 flat, 2 tree, 3 hybrid */
    for (int i = 0; i < n; i++) {
          c->v[i] = A[ord[i]]; c->vd[i] = big_to_d(&c->v[i]);
          c->res[i] = c->v[i].w[0] & c->mmask; c->bit[i] = 1ULL << ord[i];
    }
    c->suf[n] = 0; for (int i = n - 1; i >= 0; i--) c->suf[i] = c->suf[i + 1] +
c->vd[i];
    c->pre[0] = 0; for (int i = 0; i < n; i++) c->pre[i + 1] = c->pre[i] + c->vd[i];
    c->asc[0] = 0; for (int k = 1; k <= n; k++) c->asc[k] = c->asc[k - 1] + c->vd[n - k];
    c->Td = big_to_d(&T);


    if (use_table == 3) {
        build_residue_hybrid(&hybrid_stats, c->res, B);
        for (int i = 0; i <= n; ++i) {
            c->rows[i] = hybrid_stats.rows[i];
            c->row_tree[i] = hybrid_stats.is_tree[i];
        }
    } else if (c->use_tree) {
        build_residue_tree(&tree_stats, c->res, B);
        for (int i = 0; i <= n; ++i) {
            c->rows[i] = tree_stats.roots[i].branches;
            c->row_tree[i] = 1;
        }
    } else if (use_table) {                          /* suffix residue table, shared read-
only by all threads */
          const size_t W = ((size_t)1 << B) / 64;
          uint64_t *cur = calloc(W, 8);
          cur[0] = 1;
          c->rows[n] = cur;
          table_bytes = W * 8;
          for (int i = n - 1; i >= 0; i--) {
              uint64_t *nx = malloc(W * 8);
               size_t sh = (size_t)c->res[i], ws = sh / 64; int bs = (int)(sh % 64);
               #pragma omp parallel for schedule(static)
               for (size_t k = 0; k < W; k++) {
                   size_t src = (k + W - ws) % W, prev = (src + W - 1) % W;
                   uint64_t rot = bs ? (cur[src] << bs) | (cur[prev] >> (64 - bs)) :
cur[src];
                   nx[k] = cur[k] | rot;
               }
               int full = 1;
               for (size_t k = 0; k < W; k++) if (nx[k] != ~0ULL) { full = 0; break;
}
               if (full) { free(nx); break; }
               c->rows[i] = nx; cur = nx;
               table_bytes += W * 8;
           }
       }


       build_seconds = now() - build_start;
       int lo = n + 1, hi = -1;
       for (int k = 0; k <= n; k++) {
           double tl = slack(c->Td, c->Td);
           if (c->asc[k] <= c->Td + tl && c->Td <= c->pre[k] + tl) { if (k < lo) lo
= k; if (k > hi) hi = k; }
       }
       if (lo > hi) {
           if (use_table == 3) free_residue_hybrid(&hybrid_stats);
           else if (c->use_tree) free_residue_tree(&tree_stats);
           else for (int i = 0; i <= n; ++i) free(c->rows[i]);
           free(c);
           return;
       }
       c->cr = (lo == hi) ? lo : -1;


       /* split the top of the tree into independent jobs (like V3.5 _split_jobs) */
       int threads = omp_get_max_threads();
       size_t want = threads > 1 ? (size_t)64 * threads : 1, cap = want * 2 + 2, nj
= 1;
       st *jobs = malloc(cap * sizeof(st)), *nxt = malloc(cap * sizeof(st));
       jobs[0] = (st){0, c->Td, T.w[0] & c->mmask, 0, 0};
       while (nj && nj < want && jobs[0].i < n) {
           size_t m = 0;
           for (size_t k = 0; k < nj; k++) {
               st s = jobs[k]; int i = s.i, ni = i + 1;
               double tl = slack(s.rem, c->Td);
               if (c->vd[i] <= s.rem + tl)
                   nxt[m++] = (st){ni, s.rem - c->vd[i], (s.r - c->res[i]) & c->mmask, s.picked + 1, s.mask | c->bit[i]};
               if (s.rem <= c->suf[ni] + tl) nxt[m++] = (st){ni, s.rem, s.r,
s.picked, s.mask};
           }
           st *t = jobs; jobs = nxt; nxt = t; nj = m;
       }
       if (light_batched) light_search_batched(c, jobs, nj);
       else {
       #pragma omp parallel
       {
           acc_t acc = {0};
         #pragma omp for schedule(dynamic, 1)
         for (size_t k = 0; k < nj; k++) light_dfs(c, jobs[k], &acc);
         acc_merge(&acc);
       }
       }
     free(jobs); free(nxt);
     if (use_table == 3) free_residue_hybrid(&hybrid_stats);
     else if (c->use_tree) free_residue_tree(&tree_stats);
     else for (int i = 0; i <= n; ++i) free(c->rows[i]);
     free(c);
}


/* ------------------------------------------------------------------ MITM */
typedef struct { big v; uint32_t idx; } item;


static item *half_sums(int from, int cnt) {
     size_t size = (size_t)1 << cnt;
     item *L = malloc(size * sizeof(item));
     memset(&L[0], 0, sizeof(item));
     size_t have = 1;
     for (int k = 0; k < cnt; k++) {
         #pragma omp parallel for schedule(static) if (have >= 4096)
         for (size_t j = 0; j < have; j++) {
                big_add(&L[have + j].v, &L[j].v, &A[from + k]);
                L[have + j].idx = (uint32_t)(have + j);
         }
         have <<= 1;
     }
     for (size_t j = 0; j < size; j++) L[j].idx = (uint32_t)j;
     return L;
}
static uint64_t big_hash(const big *a) {
     uint64_t h = 0;
     for (int i = 0; i < WORDS; i++) h = splitmix(h ^ a->w[i]);
     return h;
}


static void mitm_hash(void) {
     int h = n / 2, h2 = n - h;
     item *L = half_sums(0, h), *R = half_sums(h, h2);
     size_t nl = (size_t)1 << h, nr = (size_t)1 << h2;
     int P = omp_get_max_threads();
     uint64_t *H = malloc(nl * sizeof(uint64_t));
     #pragma omp parallel for schedule(static)
     for (size_t j = 0; j < nl; j++) H[j] = big_hash(&L[j].v);
     size_t cap = 1;                                        /* per-partition capacity
*/
     while (cap < 2 * (nl / P + 1)) cap <<= 1;
     int64_t *slot = malloc((size_t)P * cap * sizeof(int64_t));
     int64_t *next = malloc(nl * sizeof(int64_t));
    #pragma omp parallel num_threads(P)
    {
        int t = omp_get_thread_num();
        int64_t *sl = slot + (size_t)t * cap;
        for (size_t i = 0; i < cap; i++) sl[i] = -1;
        for (size_t j = 0; j < nl; j++) {
            if ((int)(((unsigned __int128)H[j] * (unsigned)P) >> 64) != t)
continue;
            size_t p = H[j] & (cap - 1);
            for (;;) {
                if (sl[p] < 0) { sl[p] = (int64_t)j; next[j] = -1; break; }
                if (big_eq(&L[sl[p]].v, &L[j].v)) { next[j] = next[sl[p]];
next[sl[p]] = (int64_t)j; break; }
                p = (p + 1) & (cap - 1);
            }
        }
    }
    #pragma omp parallel
    {
        acc_t acc = {0};
        big need;
        #pragma omp for schedule(static)
        for (size_t j = 0; j < nr; j++) {
            if (big_sub(&need, &T, &R[j].v)) continue;
            uint64_t hv = big_hash(&need);
            int t = (int)(((unsigned __int128)hv * (unsigned)P) >> 64);
            const int64_t *sl = slot + (size_t)t * cap;
            size_t p = hv & (cap - 1);
            for (;;) {
                int64_t s = sl[p];
                if (s < 0) break;
                if (big_eq(&L[s].v, &need)) {
                    for (int64_t q = s; q >= 0; q = next[q]) acc_rec(&acc,
(uint64_t)L[q].idx | ((uint64_t)R[j].idx << h));
                    break;
                }
                p = (p + 1) & (cap - 1);
            }
        }
        acc_merge(&acc);
    }
    free(L); free(R); free(H); free(slot); free(next);
}


static int item_cmp(const void *a, const void *b) {
    int c = big_cmp(&((const item *)a)->v, &((const item *)b)->v);
    return c ? c : (((const item *)a)->idx < ((const item *)b)->idx ? -1 : 1);
}


static void mitm_sort(void) {
    int h = n / 2, h2 = n - h;
    item *L = half_sums(0, h), *R = half_sums(h, h2);
    size_t nl = (size_t)1 << h, nr = (size_t)1 << h2;
    qsort(L, nl, sizeof(item), item_cmp);
    qsort(R, nr, sizeof(item), item_cmp);
    size_t a = 0; int64_t b = (int64_t)nr - 1;
    big s;
    while (a < nl && b >= 0) {
        big_add(&s, &L[a].v, &R[b].v);
        int c = big_cmp(&s, &T);
        if (c < 0) a++;
        else if (c > 0) b--;
        else {
             size_t a2 = a; while (a2 < nl && big_eq(&L[a2].v, &L[a].v)) a2++;
             int64_t b2 = b; while (b2 >= 0 && big_eq(&R[b2].v, &R[b].v)) b2--;
             for (size_t x = a; x < a2; x++)
                   for (int64_t y = b; y > b2; y--) record((uint64_t)L[x].idx |
((uint64_t)R[y].idx << h));
             a = a2; b = b2;
        }
    }
    free(L); free(R);
}


/* ------------------------------------------------------------------ Schroeppel–
Shamir */
typedef struct { big v; uint32_t i, j; } hent;
typedef struct { hent *h; size_t len; int desc; } heap;


static int hless(const heap *H, const hent *x, const hent *y) {
    int c = big_cmp(&x->v, &y->v);
    return H->desc ? c > 0 : c < 0;
}
static void hpush(heap *H, hent e) {
    size_t k = H->len++;
    H->h[k] = e;
    while (k) { size_t p = (k - 1) / 2; if (!hless(H, &H->h[k], &H->h[p])) break;
        hent t = H->h[k]; H->h[k] = H->h[p]; H->h[p] = t; k = p; }
}
static hent hpop(heap *H) {
    hent top = H->h[0];
    H->h[0] = H->h[--H->len];
    size_t k = 0;
    for (;;) {
         size_t l = 2 * k + 1, r = l + 1, m = k;
         if (l < H->len && hless(H, &H->h[l], &H->h[m])) m = l;
         if (r < H->len && hless(H, &H->h[r], &H->h[m])) m = r;
         if (m == k) break;
         hent t = H->h[k]; H->h[k] = H->h[m]; H->h[m] = t; k = m;
    }
    return top;
}


static void ss(void) {
    int q1 = n / 4, q2 = n / 2 - q1, q3 = (n - n / 2) / 2, q4 = n - n / 2 - q3;
    int o2 = q1, o3 = q1 + q2, o4 = o3 + q3;
    item *LA = half_sums(0, q1), *LB = half_sums(o2, q2), *LC = half_sums(o3,
q3), *LD = half_sums(o4, q4);
    size_t na = (size_t)1 << q1, nb = (size_t)1 << q2, nc = (size_t)1 << q3, nd =
(size_t)1 << q4;
    qsort(LA, na, sizeof(item), item_cmp); qsort(LB, nb, sizeof(item), item_cmp);
    qsort(LC, nc, sizeof(item), item_cmp); qsort(LD, nd, sizeof(item), item_cmp);
    heap H1 = {malloc(na * sizeof(hent)), 0, 0}, H2 = {malloc(nc * sizeof(hent)),
0, 1};
    for (uint32_t i = 0; i < na; i++) { hent e; big_add(&e.v, &LA[i].v,
&LB[0].v); e.i = i; e.j = 0; hpush(&H1, e); }
    for (uint32_t i = 0; i < nc; i++) { hent e; big_add(&e.v, &LC[i].v, &LD[nd -
1].v); e.i = i; e.j = (uint32_t)(nd - 1); hpush(&H2, e); }
    hent *run1 = malloc(sizeof(hent) * 1024), *run2 = malloc(sizeof(hent) *
1024);
    size_t cap1 = 1024, cap2 = 1024;
    big s;
#define ADV1(e) do { if ((e).j + 1 < nb) { hent f = (e); f.j++; big_add(&f.v, &LA[f.i].v, &LB[f.j].v); hpush(&H1, f); } } while (0)
#define ADV2(e) do { if ((e).j > 0) { hent f = (e); f.j--; big_add(&f.v, &LC[f.i].v, &LD[f.j].v); hpush(&H2, f); } } while (0)
    while (H1.len && H2.len) {
         big_add(&s, &H1.h[0].v, &H2.h[0].v);
         int c = big_cmp(&s, &T);
         if (c < 0) { hent e = hpop(&H1); ADV1(e); }
         else if (c > 0) { hent e = hpop(&H2); ADV2(e); }
         else {
             big v1 = H1.h[0].v, v2 = H2.h[0].v;
             size_t k1 = 0, k2 = 0;
             /* pop the whole run of equal sums; successors with the same sum join
the run */
             while (H1.len && big_eq(&H1.h[0].v, &v1)) {
                   if (k1 == cap1) { cap1 *= 2; run1 = realloc(run1, cap1 *
sizeof(hent)); }
                   hent e = hpop(&H1); run1[k1++] = e; ADV1(e);
             }
                while (H2.len && big_eq(&H2.h[0].v, &v2)) {
                    if (k2 == cap2) { cap2 *= 2; run2 = realloc(run2, cap2 *
sizeof(hent)); }
                    hent e = hpop(&H2); run2[k2++] = e; ADV2(e);
                }
                for (size_t x = 0; x < k1; x++)
                    for (size_t y = 0; y < k2; y++)
                        record((uint64_t)LA[run1[x].i].idx |
((uint64_t)LB[run1[x].j].idx << o2) |
                               ((uint64_t)LC[run2[y].i].idx << o3) |
((uint64_t)LD[run2[y].j].idx << o4));
           }
     }
     free(run1); free(run2); free(H1.h); free(H2.h); free(LA); free(LB); free(LC);
free(LD);
}


/* ------------------------------------------------------------------ modular
Schroeppel–Shamir
    Every solution (a,b,c,d) has exactly one class r = (a+b) mod 2^m; for that
class c+d ≡ T-r.
    Classes are independent, so they run in parallel.     Memory per class ~ 2^(n/4)
entries.       */
typedef struct { big v; uint32_t i, j; } pent;
static int pent_cmp(const void *x, const void *y) {
     int c = big_cmp(&((const pent *)x)->v, &((const pent *)y)->v);
     if (c) return c;
     const pent *a = x, *b = y;
     return a->i != b->i ? (a->i < b->i ? -1 : 1) : (a->j < b->j ? -1 : (a->j > b->j));
}
static void bucket(const item *L, size_t len, int m, size_t **start, uint32_t
**idx) {
     size_t M = (size_t)1 << m;
     *start = calloc(M + 1, sizeof(size_t)); *idx = malloc(len *
sizeof(uint32_t));
     for (size_t j = 0; j < len; j++) (*start)[(L[j].v.w[0] & (M - 1)) + 1]++;
     for (size_t r = 0; r < M; r++) (*start)[r + 1] += (*start)[r];
     size_t *fill = malloc(M * sizeof(size_t)); memcpy(fill, *start, M *
sizeof(size_t));
     for (size_t j = 0; j < len; j++) (*idx)[fill[L[j].v.w[0] & (M - 1)]++] =
(uint32_t)j;
     free(fill);
}
static void ss_mod(void) {
     int q1 = n / 4, q2 = n / 2 - q1, q3 = (n - n / 2) / 2, q4 = n - n / 2 - q3;
     int o2 = q1, o3 = q1 + q2, o4 = o3 + q3;
    item *LA = half_sums(0, q1), *LB = half_sums(o2, q2), *LC = half_sums(o3,
q3), *LD = half_sums(o4, q4);
    size_t na = (size_t)1 << q1, nc = (size_t)1 << q3;
    int m = q2 < q4 ? q2 : q4; if (m > 24) m = 24; if (m < 1) m = 1;
    size_t M = (size_t)1 << m;
    size_t *sB, *sD; uint32_t *iB, *iD;
    bucket(LB, (size_t)1 << q2, m, &sB, &iB);
    bucket(LD, (size_t)1 << q4, m, &sD, &iD);
    uint64_t Tr = T.w[0] & (M - 1);
    #pragma omp parallel
    {
        acc_t acc = {0};
        size_t capL = 1024, capR = 1024;
        pent *PL = malloc(capL * sizeof(pent)), *PR = malloc(capR *
sizeof(pent));
        big s;
        #pragma omp for schedule(dynamic, 16)
        for (size_t r = 0; r < M; r++) {
            size_t kl = 0, kr = 0;
            for (size_t a = 0; a < na; a++) {
                   size_t rb = (r - (LA[a].v.w[0] & (M - 1))) & (M - 1);
                   for (size_t q = sB[rb]; q < sB[rb + 1]; q++) {
                       if (kl == capL) { capL *= 2; PL = realloc(PL, capL *
sizeof(pent)); }
                       big_add(&PL[kl].v, &LA[a].v, &LB[iB[q]].v); PL[kl].i =
(uint32_t)a; PL[kl].j = iB[q]; kl++;
                   }
            }
            size_t want = (Tr - r) & (M - 1);
            for (size_t c = 0; c < nc; c++) {
                   size_t rd = (want - (LC[c].v.w[0] & (M - 1))) & (M - 1);
                   for (size_t q = sD[rd]; q < sD[rd + 1]; q++) {
                       if (kr == capR) { capR *= 2; PR = realloc(PR, capR *
sizeof(pent)); }
                       big_add(&PR[kr].v, &LC[c].v, &LD[iD[q]].v); PR[kr].i =
(uint32_t)c; PR[kr].j = iD[q]; kr++;
                   }
            }
            if (!kl || !kr) continue;
            qsort(PL, kl, sizeof(pent), pent_cmp);
            qsort(PR, kr, sizeof(pent), pent_cmp);
            size_t x = 0; int64_t y = (int64_t)kr - 1;
            while (x < kl && y >= 0) {
                   big_add(&s, &PL[x].v, &PR[y].v);
                   int cmp = big_cmp(&s, &T);
                   if (cmp < 0) x++;
                   else if (cmp > 0) y--;
                   else {
                       size_t x2 = x; while (x2 < kl && big_eq(&PL[x2].v, &PL[x].v))
x2++;
                       int64_t y2 = y; while (y2 >= 0 && big_eq(&PR[y2].v,
&PR[y].v)) y2--;
                       for (size_t u = x; u < x2; u++)
                            for (int64_t w = y; w > y2; w--)
                                acc_rec(&acc, (uint64_t)LA[PL[u].i].idx |
((uint64_t)LB[PL[u].j].idx << o2) |
                                              ((uint64_t)LC[PR[w].i].idx << o3) |
((uint64_t)LD[PR[w].j].idx << o4));
                       x = x2; y = y2;
                   }
            }
        }
        acc_merge(&acc);
        free(PL); free(PR);
    }
    free(sB); free(sD); free(iB); free(iD); free(LA); free(LB); free(LC);
free(LD);
}


/* ------------------------------------------------------------------ main */
static long peak_image_rss_kib(void) {
    FILE *status = fopen("/proc/self/status", "r");
    if (!status) return 0;
    char line[256];
    long kib = 0;
    while (fgets(line, sizeof line, status)) {
        if (sscanf(line, "VmHWM: %ld kB", &kib) == 1) break;
    }
    fclose(status);
    return kib;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s light_auto|light_t|light_tree|light_hybrid|light_t_batch|light_tree_batch|light_hybrid_batch|light_n|mitm_hash|mitm_sort|ss|ss_mod|mitm_fp|mitm_asym|ss_mod_fp|dp_count FILE [B_OR_RIGHT_ITEMS] [MASK_FILE]\n", argv[0]); return 2; }
    const char *algo = argv[1];
    int B = argc > 3 ? atoi(argv[3]) : 23;
    FILE *f = fopen(argv[2], "r");
    if (!f) { perror("input"); return 2; }
    char buf[4096];
    if (fscanf(f, "%d", &n) != 1 || n < 1 || n > 64) { fprintf(stderr, "badn\n"); return 2; }
    if (fscanf(f, "%4095s", buf) != 1 || !big_parse(&T, buf)) { fprintf(stderr,
"bad T\n"); return 2; }
    for (int i = 0; i < n; i++)
        if (fscanf(f, "%4095s", buf) != 1 || !big_parse(&A[i], buf)) {
fprintf(stderr, "bad value %d\n", i); return 2; }
    fclose(f);
    if (strncmp(algo, "mitm", 4) == 0 && n > 52) { fprintf(stderr, "n too largefor MITM here\n"); return 2; }


    if (!strncmp(algo, "light_", 6) && (B < 6 || B > 28)) {
        fprintf(stderr, "Light residue bits must be 6..28\n");
        return 2;
    }
    if (argc > 4 && !strcmp(algo, "dp_count")) {
        fprintf(stderr, "dp_count provides exact counts and has no mask output\n");
        return 2;
    }
    if (argc > 4) {
        mask_output = fopen(argv[4], "wb");
        if (!mask_output) { perror("mask file"); return 2; }
    }
    double t0 = now();
    if (!strcmp(algo, "light_t")) light(1, B);
    else if (!strcmp(algo, "light_tree")) light(2, B);
    else if (!strcmp(algo, "light_n")) light(0, B);
    else if (!strcmp(algo, "light_t_batch")) { light_batched = 1; light(1, B); }
    else if (!strcmp(algo, "light_tree_batch")) { light_batched = 1; light(2, B); }
    else if (!strcmp(algo, "light_hybrid")) light(3, B);
    else if (!strcmp(algo, "light_auto")) {
        /* hybrid table; batch the lookups once a bitmap row no longer fits in L2 */
        long l2 = sysconf(_SC_LEVEL2_CACHE_SIZE);
        if (l2 <= 0) l2 = 2L << 20;
        light_batched = ((size_t)1 << B) / 8 > (size_t)l2;
        light(3, B);
    }
    else if (!strcmp(algo, "light_hybrid_batch")) { light_batched = 1; light(3, B); }
    else if (!strcmp(algo, "mitm_hash")) mitm_hash();
    else if (!strcmp(algo, "mitm_sort")) mitm_sort();
      else if (!strcmp(algo, "ss")) ss();
      else if (!strcmp(algo, "ss_mod")) ss_mod();
    else if (!strcmp(algo, "mitm_fp")) mitm_fp(n / 2);
    else if (!strcmp(algo, "mitm_asym")) mitm_fp(B);
    else if (!strcmp(algo, "ss_mod_fp")) ss_mod_fp();
    else if (!strcmp(algo, "dp_count")) dp_count();
      else { fprintf(stderr, "unknown algo\n"); return 2; }
      double el = now() - t0;
    if (mask_output && fclose(mask_output)) { perror("mask file"); return 3; }
      struct rusage ru; getrusage(RUSAGE_SELF, &ru);
      printf("{\"algo\":\"%s\",\"n\":%d,\"words\":%d,\"solutions\":%llu,\"checksum\":\"%016llx\","
             "\"threads\":%d,\"seconds\":%.4f,\"maxrss_mb\":%.1f,\"nodes\":%llu,"
             "\"lookups\":%llu,\"hits\":%llu,\"candidates\":%llu,\"table_bytes\":%zu,\"build_seconds\":%.6f,\"vmhwm_mib\":%.3f,"
             "\"tree_branches\":%zu,\"tree_shared\":%zu,\"tree_empty\":%zu,\"tree_full\":%zu,"
             "\"tree_sparse\":%zu,\"tree_dense\":%zu,\"tree_scratch_bytes\":%zu,"
             "\"hybrid_flat_rows\":%zu,\"hybrid_tree_rows\":%zu,\"hybrid_shared\":%zu,\"hybrid_empty\":%zu,"
             "\"hybrid_full\":%zu,\"hybrid_sparse\":%zu,\"hybrid_dense\":%zu,\"batched\":%d}\n",
             algo, n, WORDS, (unsigned long long)n_solutions, (unsigned long
long)checksum, omp_get_max_threads(), el,
             ru.ru_maxrss / 1024.0, (unsigned long long)nodes, (unsigned long long)lookups,
             (unsigned long long)hits, (unsigned long long)candidates, table_bytes, build_seconds, peak_image_rss_kib() / 1024.0,
             tree_stats.branches, tree_stats.shared, tree_stats.empty, tree_stats.full,
             tree_stats.sparse, tree_stats.dense, tree_stats.scratch_bytes,
             hybrid_stats.flat_rows, hybrid_stats.tree_rows, hybrid_stats.shared, hybrid_stats.empty,
             hybrid_stats.full, hybrid_stats.sparse, hybrid_stats.dense, light_batched);
      return 0;
}
