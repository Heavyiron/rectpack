/* =========================================================================
 * rectpack.c - single-bin 2D packing ("which items to put on ONE sheet").
 *
 * Maximizes the area-weighted coverage of one bin: depth-first search over
 * item order/orientation/candidate positions with sound upper bounds,
 * several deterministic item orders plus randomized restarts (OpenMP), a
 * quick dominance-filtered sweep first and an exhaustive phase second, and
 * a greedy repair pass at the end. Progress is reported through a callback.
 * ========================================================================= */

#define _POSIX_C_SOURCE 199309L
#include "rectpack.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdatomic.h>
#include <math.h>
#include <float.h>
#include <stdarg.h>

#if defined(_WIN32)
  #define WIN32_LEAN_AND_MEAN
  #include <windows.h>
#else
  #include <time.h>
#endif

#ifdef _OPENMP
  #include <omp.h>
#endif

#define RP_CAND_INITIAL 256
#define RP_CAND_HARD_CAP (1 << 16)
#define RP_UB_SUFFIX_MAX_N 512
#define RP_TAIL_POW_CACHE_BITS 8
#define RP_STAGNATION_SEC 3.0
/* Sweep stops when idle longer than max(floor, factor * time of the last improvement). */
#define RP_HEUR_STAGNATION_SEC 0.15
#define RP_HEUR_STAGNATION_FACTOR 2.0
#define RP_EXHAUST_CONSENSUS_MAX_N 40
#define RP_CAND_MEM_BUDGET ((int64_t)64 << 20)
#define RP_FAST_ROW_CANDIDATES 16
#define RP_PHASE1_MIN_BUDGET 1.0
#define RP_PHASE1_FRACTION   0.2
#define RP_PHASE1_MAX_SEC    0.5
#define RP_PUBLISH_EVERY 256
#define RP_MAXRECTS_FREE_CAP 256
#define RP_MAXRECTS_MAX_SEC 0.010
#define RP_MAXRECTS_BUDGET_FRACTION 0.02
/* Restarts: random/perturbed attempts are cut after this many nodes, then the limit grows x1.5. */
#define RP_RESTART_NODES 50000
/* Small sheets: after all fixed-order trees are exhausted, restarts keep running for
 * max(this, time spent so far) before the consensus stop is honoured. */
#define RP_CONSENSUS_GRACE_SEC 0.1
#define RP_RESTART_MAX_NODES ((int64_t)4 << 20)
/* Time reserved for the LNS polish at the end of the exhaustive phase. */
#define RP_LNS_RESERVE_MAX_SEC 0.5
#define RP_LNS_RESERVE_FRACTION 0.15

#if defined(_WIN32)
static INIT_ONCE g_freq_once = INIT_ONCE_STATIC_INIT;
static LARGE_INTEGER g_freq;
static BOOL CALLBACK _rp_freq_init(PINIT_ONCE once, PVOID param, PVOID *ctx) {
    (void)once; (void)param; (void)ctx;
    QueryPerformanceFrequency(&g_freq);
    return TRUE;
}
static double now_sec(void) {
    InitOnceExecuteOnce(&g_freq_once, _rp_freq_init, NULL, NULL);
    LARGE_INTEGER c;
    QueryPerformanceCounter(&c);
    return (double)c.QuadPart / (double)g_freq.QuadPart;
}
#else
static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}
#endif

static inline int imin(int a, int b) { return a < b ? a : b; }
static inline int imax(int a, int b) { return a > b ? a : b; }

static void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) { fprintf(stderr, "[rectpack] fatal: out of memory (malloc %llu bytes)\n",
                  (unsigned long long)n); abort(); }
    return p;
}
static void *xcalloc(size_t nmemb, size_t size) {
    void *p = calloc(nmemb ? nmemb : 1, size ? size : 1);
    if (!p) { fprintf(stderr, "[rectpack] fatal: out of memory (calloc %llu*%llu bytes)\n",
                  (unsigned long long)nmemb, (unsigned long long)size); abort(); }
    return p;
}
static void *xrealloc(void *ptr, size_t n) {
    void *p = realloc(ptr, n ? n : 1);
    if (!p) { fprintf(stderr, "[rectpack] fatal: out of memory (realloc %llu bytes)\n",
                  (unsigned long long)n); abort(); }
    return p;
}

/* Verbose log: stderr (console / redirected) and, on Windows, OutputDebugString
 * (Visual Studio "Output" window or Sysinternals DebugView). Lines must end with '\n'. */
static void rp_log(const char *fmt, ...) {
    char buf[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);
    fputs(buf, stderr);
#if defined(_WIN32)
    OutputDebugStringA(buf);
#endif
}
#define RP_VLOG(cfg, ...) do { if ((cfg)->verbose) rp_log(__VA_ARGS__); } while (0)

/* Where the current best layout came from (reported in verbose mode). */
enum { RP_STAGE_SEED = 0, RP_STAGE_SWEEP = 1, RP_STAGE_FULL = 2, RP_STAGE_LNS = 3 };
#define RP_SRC_LNS      100
#define RP_SRC_GREEDY   200
#define RP_SRC_MAXRECTS 201
#define RP_SRC_REPAIR   300

static const char *stage_name(int stage) {
    return stage == RP_STAGE_SEED ? "seed" : stage == RP_STAGE_SWEEP ? "sweep" :
           stage == RP_STAGE_LNS ? "lns" : "full";
}
static const char *src_name(int tag, char *buf, size_t n) {
    switch (tag) {
        case RP_SRC_LNS: return "lns";
        case RP_SRC_GREEDY: return "greedy-seed";
        case RP_SRC_MAXRECTS: return "maxrects-seed";
        case RP_SRC_REPAIR: return "greedy-repair";
        default:
            if (tag >= 4) return "random-restart";
            snprintf(buf, n, tag < 2 ? "base-order-%d" : "alt-order-%d", tag);
            return buf;
    }
}

static inline unsigned xorshift32(unsigned *state) {
    unsigned x = *state;
    if (x == 0) x = 0x9e3779b9u;
    x ^= x << 13; x ^= x >> 17; x ^= x << 5;
    *state = x;
    return x;
}

typedef struct { int x, y; } pt_t;

static inline int insert_unique(int * restrict arr, int n, int val) {
    int lo = 0, hi = n;
    while (lo < hi) {
        int mid = (lo + hi) >> 1;
        if (arr[mid] < val) lo = mid + 1;
        else hi = mid;
    }
    if (lo < n && arr[lo] == val) return n;
    if (n > lo) memmove(&arr[lo + 1], &arr[lo], sizeof(int) * (size_t)(n - lo));
    arr[lo] = val;
    return n + 1;
}

typedef struct {
    int w, h;
    int rotated;
    int64_t footprint;
} orientation_t;

typedef struct {
    int orig_index;
    int w0, h0;
    int can_rotate;
    int priority;
    int64_t area;
    double weighted_area;
    double dens;
    int sig;
    int n_orientations;
    orientation_t orientations[2];
} witem_t;

static void add_orientation(witem_t *it, const rp_config_t *cfg, int w, int h, int rotated) {
    int64_t padded_w = (int64_t)w + cfg->gap_x;
    int64_t padded_h = (int64_t)h + cfg->gap_y;
    if (padded_w > cfg->bin_w || padded_h > cfg->bin_h) return;
    it->orientations[it->n_orientations++] = (orientation_t){
        (int)padded_w, (int)padded_h, rotated, padded_w * padded_h
    };
}

typedef struct {
    int x, y, w, h;
    int search_idx;
    int rotated;
} rect_t;

typedef struct shared_knap_s {
    _Atomic double best_score;
    _Atomic int64_t best_priority;
    int64_t proof_priority;
    int64_t layout_value;
    int64_t item_penalty;
    int64_t item_penalty_min_area;
    _Atomic int proven;
    _Atomic unsigned exhausted_orders;
    _Atomic double consensus_time;
    int64_t proof_area;
    rect_t *out_flat;
    int *out_placed;
    int n;
    int64_t bin_area;
    _Atomic int64_t total_nodes;

    rp_progress_cb cb;
    void *cb_user_data;
    double cb_min_interval;
    _Atomic double cb_last_time;
    double start_time;
    _Atomic double last_improve_time;
    double stagnation_sec;
    double stagnation_factor;
    const rp_item_t *orig_items;
    /* Instrumentation: written under publish_lock (or single-threaded phases). */
    int cur_stage;
    rp_trace_cb trace;
    unsigned trace_cutoffs;
    int trace_attempts;
    int src_tag;
    int src_stage;
    double src_time;
#ifdef _OPENMP
    omp_lock_t publish_lock;
#endif
} shared_knap_t;

typedef struct {
    int64_t max_area;
    int64_t min_overhead;
} gap_bound_t;

#define RP_SHORT_EDGE_DEPTH 24

/* Row k = sorted candidate coordinates for a bin that holds k items. Rows are built lazily by
 * gen_candidates from row k-1 plus the last placed rect; bin_place only marks row k+1 stale.
 * Invariant: a node that placed an item at count k-1 has called gen_candidates at count k-1,
 * so row k-1 is valid for the current prefix. Only the knapsack workspaces have short_edges
 * (seed, repair and LNS use NULL and the scalar path). */
typedef struct {
    int nx, ny, valid;
    int xs[RP_SHORT_EDGE_DEPTH], ys[RP_SHORT_EDGE_DEPTH];
} short_edges_t;

typedef struct {
    rp_config_t cfg;
    int n;
    witem_t *items;
    int64_t *suffix_area;
    int64_t *suffix_priority;
    double *suffix_weighted_area;
    gap_bound_t *suffix_gap;

    int k;
    rect_t **bin_rects;
    int *bin_count;
    int *bin_cap;
    int64_t *bin_used_area;
    int first_empty_bin;

    int *scratch_xs;
    int *scratch_ys;
    int *scratch_rx;
    int *scratch_ry;
    int *scratch_re;
    int *scratch_be;
    int *scratch_act;
    int scratch_cap;
    short_edges_t *short_edges;

    pt_t **cand_levels;
    int *cand_level_cap;
    int *cand_storage_cap;
    int64_t cand_storage_bytes;
    int cand_nlevels;
    int cand_truncated;
    int64_t cand_bytes;

    double deadline;
    int timed_out;
    int64_t nodes;
    int64_t next_publish_node;
    int64_t node_limit;
    int trace_stop;
    double trace_best;
    int src_tag;

    rp_bin_item_result_t *cb_buf;

    rect_t *best_rects;
    int best_count;

    int randomize;
    unsigned rng;

    int64_t best_value;
    int64_t best_priority;
    double best_score;

    int64_t item_penalty;
    int64_t item_penalty_min_area;
    struct shared_knap_s *shared_kn;

    int64_t bin_area;
    int64_t total_capacity;
    double cached_shared_best;
    int64_t cached_shared_priority;
    double *max_dens;
    int *skip_to;
    int p_is_one;
    int p_gt_one;
    int custom_weights;

    int64_t *ub_cuma;
    double *ub_cumv;
    double *ub_dens;
    int ub_stride;
    int *ub_order;
    struct tail_pow_entry *tail_pow_cache;
} solver_t;

typedef struct tail_pow_entry {
    int64_t area;
    double value;
} tail_pow_entry_t;

// Each worker keeps the same exponent across attempts; only positive tail areas reach here.
static inline double tail_pow(solver_t *s, int64_t area) {
    size_t slot = ((uint64_t)area * UINT64_C(11400714819323198485)) >> (64 - RP_TAIL_POW_CACHE_BITS);
    tail_pow_entry_t *entry = &s->tail_pow_cache[slot];
    if (entry->area != area) {
        entry->value = pow((double)area, s->cfg.area_exponent);
        entry->area = area;
    }
    return entry->value;
}

static int cand_reserve(solver_t *s, int level, int need) {
    if (need <= s->cand_level_cap[level]) {
        if (!s->cand_levels[level]) {
            s->cand_levels[level] = (pt_t *)xmalloc(sizeof(pt_t) * RP_CAND_INITIAL);
            s->cand_storage_cap[level] = RP_CAND_INITIAL;
            s->cand_storage_bytes += sizeof(pt_t) * RP_CAND_INITIAL;
        }
        return 1;
    }
    if (s->cand_level_cap[level] >= RP_CAND_HARD_CAP) return 0;
    int ncap = s->cand_level_cap[level] * 2;
    if (ncap < need) ncap = need;
    if (ncap > RP_CAND_HARD_CAP) ncap = RP_CAND_HARD_CAP;
    int64_t add = (int64_t)sizeof(pt_t) * (ncap - s->cand_level_cap[level]);
    if (s->cand_bytes + add > RP_CAND_MEM_BUDGET) {
        ncap = need;
        if (ncap > RP_CAND_HARD_CAP) return 0;
        add = (int64_t)sizeof(pt_t) * (ncap - s->cand_level_cap[level]);
        if (s->cand_bytes + add > RP_CAND_MEM_BUDGET) return 0;
    }
    if (ncap > s->cand_storage_cap[level]) {
        s->cand_levels[level] = (pt_t *)xrealloc(s->cand_levels[level], sizeof(pt_t) * (size_t)ncap);
        s->cand_storage_bytes += (int64_t)sizeof(pt_t) * (ncap - s->cand_storage_cap[level]);
        s->cand_storage_cap[level] = ncap;
    }
    s->cand_bytes += add;
    s->cand_level_cap[level] = ncap;
    return 1;
}

static int cmp_int_asc(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

static int collect_edges(int * restrict raw, int * restrict dst, const int * restrict vals, int cnt, int limit) {
    int m = 0;
    for (int i = 0; i < cnt; i++) if (vals[i] <= limit) raw[m++] = vals[i];
    int n = 1; dst[0] = 0;
    if (m == 0) return n;
    qsort(raw, (size_t)m, sizeof(int), cmp_int_asc);
    for (int i = 0; i < m; i++) if (raw[i] != dst[n - 1]) dst[n++] = raw[i];
    return n;
}

#define RP_BITSET_MAX_X 512

static int edge_lower_bound(const int *xs, int n, int value) {
    int lo = 0;
    while (lo < n) {
        int mid = lo + (n - lo) / 2;
        if (xs[mid] < value) lo = mid + 1;
        else n = mid;
    }
    return lo;
}

// Converts coordinate bounds in place; the scalar search must not resume afterward.
static inline void index_wide_ranges(const int *xs, int nx, int *lo, int *hi, int cnt) {
    for (int i = 0; i < cnt; i++) {
        lo[i] = edge_lower_bound(xs, nx, lo[i] + 1);
        hi[i] = edge_lower_bound(xs, nx, hi[i]);
    }
}

static inline void block_wide_row(uint64_t *blocked, int nx, int words, int y, int cnt,
                                  const int *lo, const int *hi, const int *ry, const int *be) {
    for (int i = 0; i < cnt; i++) {
        if (y >= be[i] || y <= ry[i] || lo[i] == hi[i]) continue;
        int a = lo[i] / 64, b = (hi[i] - 1) / 64;
        uint64_t left = UINT64_MAX << (lo[i] % 64);
        uint64_t right = UINT64_MAX >> (63 - (hi[i] - 1) % 64);
        if (a == b) blocked[a] |= left & right;
        else {
            blocked[a] |= left;
            for (int j = a + 1; j < b; j++) blocked[j] = UINT64_MAX;
            blocked[b] |= right;
        }
    }
    if (nx % 64) blocked[words - 1] |= UINT64_MAX << (nx % 64);
}

static int gen_wide_candidates(solver_t *s, int level, int cnt, int nx, int ny,
                               const int *xs, const int *ys, int *lo, int *hi,
                               const int *ry, const int *be) {
    index_wide_ranges(xs, nx, lo, hi, cnt);
    const int words = (nx + 63) / 64;
    pt_t *out = s->cand_levels[level];
    int cap = out ? s->cand_level_cap[level] : 0;
    int m = 0;
    for (int iy = 0; iy < ny; iy++) {
        uint64_t blocked[RP_BITSET_MAX_X / 64] = {0};
        const int y = ys[iy];
        block_wide_row(blocked, nx, words, y, cnt, lo, hi, ry, be);
        for (int j = 0; j < words; j++) {
            for (uint64_t free_bits = ~blocked[j]; free_bits; free_bits &= free_bits - 1) {
                if (m == cap) {
                    if (!cand_reserve(s, level, m + 1)) { s->cand_truncated = 1; return m; }
                    out = s->cand_levels[level]; cap = s->cand_level_cap[level];
                }
                out[m++] = (pt_t){ xs[j * 64 + __builtin_ctzll(free_bits)], y };
            }
        }
    }
    return m;
}

static int find_wide_first(int cnt, int nx, int start_y, int ny, pt_t *first,
                           const int *xs, const int *ys, int *lo, int *hi,
                           const int *ry, const int *be) {
    index_wide_ranges(xs, nx, lo, hi, cnt);
    const int words = (nx + 63) / 64;
    for (int iy = start_y; iy < ny; iy++) {
        uint64_t blocked[RP_BITSET_MAX_X / 64] = {0};
        const int y = ys[iy];
        block_wide_row(blocked, nx, words, y, cnt, lo, hi, ry, be);
        for (int j = 0; j < words; j++) {
            uint64_t free_bits = ~blocked[j];
            if (!free_bits) continue;
            *first = (pt_t){ xs[j * 64 + __builtin_ctzll(free_bits)], y };
            return 1;
        }
    }
    return 0;
}

static int gen_candidates(solver_t * restrict s, int level, int b, int w, int h, pt_t *first) {
    const int max_x = s->cfg.bin_w - w, max_y = s->cfg.bin_h - h;
    if (max_x < 0 || max_y < 0) return 0;
    const rect_t * restrict rs = s->bin_rects[b];
    const int cnt = s->bin_count[b];
    if (cnt == 0) {
        if (first) { *first = (pt_t){ 0, 0 }; return 1; }
        if (!cand_reserve(s, level, 1)) { s->cand_truncated = 1; return 0; }
        pt_t *out0 = s->cand_levels[level];
        out0[0].x = 0; out0[0].y = 0;
        return 1;
    }
    int * restrict xs = s->scratch_xs; int * restrict ys = s->scratch_ys;
    const int *candidate_xs = xs, *candidate_ys = ys;
    int * restrict RX = s->scratch_rx; int * restrict RY = s->scratch_ry;
    int * restrict RE = s->scratch_re; int * restrict BE = s->scratch_be;
    int * restrict act = s->scratch_act;
    for (int i = 0; i < cnt; i++) {
        RX[i] = rs[i].x - w; RY[i] = rs[i].y - h;
        RE[i] = rs[i].x + rs[i].w; BE[i] = rs[i].y + rs[i].h;
    }
    int nx, ny;
    if (s->short_edges && cnt < RP_SHORT_EDGE_DEPTH) {
        short_edges_t *edges = &s->short_edges[cnt];
        if (!edges->valid) {
            const short_edges_t *prev = &s->short_edges[cnt - 1];
            edges->nx = prev->nx; edges->ny = prev->ny;
            memcpy(edges->xs, prev->xs, sizeof(int) * (size_t)prev->nx);
            memcpy(edges->ys, prev->ys, sizeof(int) * (size_t)prev->ny);
            edges->nx = insert_unique(edges->xs, edges->nx, rs[cnt - 1].x + rs[cnt - 1].w);
            edges->ny = insert_unique(edges->ys, edges->ny, rs[cnt - 1].y + rs[cnt - 1].h);
            edges->valid = 1;
        }
        candidate_xs = edges->xs; candidate_ys = edges->ys;
        nx = edges->nx; ny = edges->ny;
        while (candidate_xs[nx - 1] > max_x) nx--;
        while (candidate_ys[ny - 1] > max_y) ny--;
    } else if (cnt < 64) {
        nx = 0; xs[nx++] = 0; ny = 0; ys[ny++] = 0;
        for (int i = 0; i < cnt; i++) {
            if (RE[i] <= max_x) nx = insert_unique(xs, nx, RE[i]);
            if (BE[i] <= max_y) ny = insert_unique(ys, ny, BE[i]);
        }
    } else {
        nx = collect_edges(act, xs, RE, cnt, max_x);
        ny = collect_edges(act, ys, BE, cnt, max_y);
    }
    const int exhaustive = s->cfg.disable_dominance_filter;
    pt_t *out = s->cand_levels[level];
    int cap = out ? s->cand_level_cap[level] : 0;
    int m = 0;
    if (!first && exhaustive && nx >= 64 && nx <= RP_BITSET_MAX_X && ny >= 16) {
        m = gen_wide_candidates(s, level, cnt, nx, ny, candidate_xs, candidate_ys, RX, RE, RY, BE);
        out = s->cand_levels[level];
        goto candidates_done;
    }
    const int wide_first = first && exhaustive && nx >= 64 && nx <= RP_BITSET_MAX_X;
    int active_in_empty_rows = 0;
    for (int iy = 0; iy < ny; iy++) {
        const int y = candidate_ys[iy];
        int na = 0;
        for (int i = 0; i < cnt; i++) if (y < BE[i] && y > RY[i]) act[na++] = i;
        if (wide_first && ny - iy >= 16) {
            // Avoid preparing bitsets until several expensive rows have yielded no position.
            if (iy >= 4 && active_in_empty_rows >= 4 * 24)
                return find_wide_first(cnt, nx, iy, ny, first, candidate_xs, candidate_ys, RX, RE, RY, BE);
            active_in_empty_rows += na;
        }
        const int row_end = exhaustive ? RP_CAND_HARD_CAP + 1 : m + RP_FAST_ROW_CANDIDATES;
        for (int ix = 0; ix < nx;) {
            const int x = candidate_xs[ix++];
            for (int k = 0; k < na; k++) {
                const int i = act[k];
                if (x < RE[i] && x > RX[i]) {
                    // This rectangle blocks every later origin before its right edge.
                    while (ix < nx && candidate_xs[ix] < RE[i]) ix++;
                    goto next_x;
                }
            }
            if (first) { *first = (pt_t){ x, y }; return 1; }
            if (m == cap) {
                if (!cand_reserve(s, level, m + 1)) { s->cand_truncated = 1; goto candidates_done; }
                out = s->cand_levels[level]; cap = s->cand_level_cap[level];
            }
            out[m++] = (pt_t){ x, y };
            if (m == row_end) break;
        next_x:;
        }
        if (!exhaustive && s->cand_truncated) break;
    }
candidates_done:
    if (s->randomize && m > 1) {
        for (int i = m - 1; i > 0; i--) {
            int j = (int)(xorshift32(&s->rng) % (unsigned)(i + 1));
            pt_t tmp = out[i]; out[i] = out[j]; out[j] = tmp;
        }
    }
    return m;
}

static inline void bin_place(solver_t *s, int b, int x, int y, int w, int h, int search_idx, int rotated) {
    int cnt = s->bin_count[b];
    if (cnt == s->bin_cap[b]) {
        int new_cap = s->bin_cap[b] * 2;
        if (new_cap > s->n) new_cap = s->n;
        if (new_cap <= s->bin_cap[b]) new_cap = s->bin_cap[b] + 1;
        s->bin_rects[b] = (rect_t *)xrealloc(s->bin_rects[b], sizeof(*s->bin_rects[b]) * (size_t)new_cap);
        s->bin_cap[b] = new_cap;
    }
    rect_t *rs = s->bin_rects[b];
    rs[cnt].x = x; rs[cnt].y = y; rs[cnt].w = w; rs[cnt].h = h;
    rs[cnt].search_idx = search_idx; rs[cnt].rotated = rotated;
    s->bin_count[b] = cnt + 1;
    if (s->short_edges && cnt + 1 < RP_SHORT_EDGE_DEPTH) {
        // A child gets its own row, so backtracking needs no edge updates; it is built on first read.
        s->short_edges[cnt + 1].valid = 0;
    }
    s->bin_used_area[b] += (int64_t)w * h;
    if (b == s->first_empty_bin) {
        while (s->first_empty_bin < s->k && s->bin_count[s->first_empty_bin] > 0) s->first_empty_bin++;
    }
}
static inline void bin_unplace(solver_t *s, int b) {
    int cnt = s->bin_count[b] - 1;
    rect_t *rs = s->bin_rects[b];
    s->bin_used_area[b] -= (int64_t)rs[cnt].w * rs[cnt].h;
    s->bin_count[b] = cnt;
    if (cnt == 0 && b < s->first_empty_bin) s->first_empty_bin = b;
}
static void alloc_bins(solver_t *s, int k, int initial_cap) {
    s->k = k;
    s->bin_rects = (rect_t **)xmalloc(sizeof(*s->bin_rects) * (size_t)k);
    s->bin_count = (int *)xcalloc((size_t)k, sizeof(*s->bin_count));
    s->bin_cap = (int *)xmalloc(sizeof(*s->bin_cap) * (size_t)k);
    s->bin_used_area = (int64_t *)xcalloc((size_t)k, sizeof(*s->bin_used_area));
    int cap0 = initial_cap;
    if (cap0 > s->n) cap0 = s->n;
    if (cap0 < 1) cap0 = 1;
    for (int b = 0; b < k; b++) {
        s->bin_cap[b] = cap0;
        s->bin_rects[b] = (rect_t *)xmalloc(sizeof(*s->bin_rects[b]) * (size_t)cap0);
    }
    s->first_empty_bin = 0;
    s->scratch_cap = s->n + 1;
    s->scratch_xs = (int *)xmalloc(sizeof(*s->scratch_xs) * (size_t)s->scratch_cap);
    s->scratch_ys = (int *)xmalloc(sizeof(*s->scratch_ys) * (size_t)s->scratch_cap);
    s->scratch_rx = (int *)xmalloc(sizeof(*s->scratch_rx) * (size_t)s->scratch_cap);
    s->scratch_ry = (int *)xmalloc(sizeof(*s->scratch_ry) * (size_t)s->scratch_cap);
    s->scratch_re = (int *)xmalloc(sizeof(*s->scratch_re) * (size_t)s->scratch_cap);
    s->scratch_be = (int *)xmalloc(sizeof(*s->scratch_be) * (size_t)s->scratch_cap);
    s->scratch_act = (int *)xmalloc(sizeof(*s->scratch_act) * (size_t)s->scratch_cap);
    s->cand_nlevels = s->n > 0 ? s->n : 1;
    s->cand_levels = (pt_t **)xcalloc((size_t)s->cand_nlevels, sizeof(pt_t *));
    s->cand_level_cap = (int *)xmalloc((size_t)s->cand_nlevels * sizeof(int));
    s->cand_storage_cap = (int *)xcalloc((size_t)s->cand_nlevels, sizeof(int));
    for (int i = 0; i < s->cand_nlevels; i++) s->cand_level_cap[i] = RP_CAND_INITIAL;
    s->cand_bytes = (int64_t)sizeof(pt_t) * RP_CAND_INITIAL * s->cand_nlevels;
    s->cand_truncated = 0;
    s->bin_area = (int64_t)s->cfg.bin_w * s->cfg.bin_h;
    s->total_capacity = (int64_t)k * s->bin_area;
}
static void free_bins(solver_t *s) {
    for (int b = 0; b < s->k; b++) free(s->bin_rects[b]);
    free(s->bin_rects); free(s->bin_count); free(s->bin_cap); free(s->bin_used_area);
    free(s->scratch_xs); free(s->scratch_ys); free(s->scratch_rx); free(s->scratch_ry);
    free(s->scratch_re); free(s->scratch_be); free(s->scratch_act);
    if (s->cand_levels) { for (int i = 0; i < s->cand_nlevels; i++) free(s->cand_levels[i]); free(s->cand_levels); }
    free(s->cand_level_cap); free(s->cand_storage_cap);
}

static int cmp_witem_orig_index(const void *a, const void *b) {
    const witem_t *ia = (const witem_t *)a; const witem_t *ib = (const witem_t *)b;
    return ia->orig_index - ib->orig_index;
}

#define RP_ORDER_PERIM_DESC 100

static int cmp_witem_perim_desc(const void *a, const void *b) {
    const witem_t *ia = (const witem_t *)a, *ib = (const witem_t *)b;
    int pa = ia->w0 + ia->h0, pb = ib->w0 + ib->h0;
    if (pa != pb) return pa > pb ? -1 : 1;
    if (ia->area != ib->area) return ia->area > ib->area ? -1 : 1;
    return ia->orig_index - ib->orig_index;
}

/* Identical items (same signature) must stay adjacent, otherwise skip_to cannot prune
 * their symmetric placements. Stable: groups keep the order of their first member. */
static void group_identical(witem_t *items, int n) {
    int *head = (int *)xmalloc(sizeof(int) * (size_t)n * 4);
    int *tail = head + n, *next = tail + n, *gorder = next + n;
    for (int i = 0; i < n; i++) { head[i] = -1; next[i] = -1; }
    int ng = 0;
    for (int i = 0; i < n; i++) {
        int g = items[i].sig;
        if (head[g] < 0) { head[g] = tail[g] = i; gorder[ng++] = g; }
        else { next[tail[g]] = i; tail[g] = i; }
    }
    witem_t *tmp = (witem_t *)xmalloc(sizeof(witem_t) * (size_t)n);
    int k = 0;
    for (int gi = 0; gi < ng; gi++)
        for (int i = head[gorder[gi]]; i >= 0; i = next[i]) tmp[k++] = items[i];
    memcpy(items, tmp, sizeof(witem_t) * (size_t)n);
    free(tmp); free(head);
}

typedef struct { double key; int idx; int priority; } noisy_key_t;
static int cmp_noisy_key(const void *a, const void *b) {
    const noisy_key_t *x = (const noisy_key_t *)a, *y = (const noisy_key_t *)b;
    if (x->priority != y->priority) return x->priority > y->priority ? -1 : 1;
    if (x->key != y->key) return x->key > y->key ? -1 : 1;
    return x->idx - y->idx;
}

/* Area-sorted order (descending, or ascending for p < 1) with a random per-signature
 * factor: stays close to the order that gives the tightest bounds, but differs between
 * attempts. Identical items share one factor, so they remain adjacent. */
static void build_perturbed_items(const witem_t *base, int n, witem_t *out, unsigned *rng, int ascending) {
    noisy_key_t *keys = (noisy_key_t *)xmalloc(sizeof(*keys) * (size_t)n);
    double *factor = (double *)xmalloc(sizeof(*factor) * (size_t)n);
    for (int i = 0; i < n; i++) factor[i] = -1.0;
    const double inv = 1.0 / 16777216.0;
    double amp = 0.1 + 0.4 * ((xorshift32(rng) >> 8) * inv);
    for (int i = 0; i < n; i++) {
        const witem_t *it = &base[i];
        if (factor[it->sig] < 0.0) factor[it->sig] = 1.0 + amp * (2.0 * ((xorshift32(rng) >> 8) * inv) - 1.0);
        double key = (double)it->area * factor[it->sig];
        keys[i].key = ascending ? -key : key;
        keys[i].idx = i;
        keys[i].priority = it->priority;
    }
    qsort(keys, (size_t)n, sizeof(*keys), cmp_noisy_key);
    for (int i = 0; i < n; i++) out[i] = base[keys[i].idx];
    free(factor); free(keys);
}

static void build_thread_items(const witem_t *base, int n, witem_t *out, unsigned *rng, int order_mode, int ascending) {
    memcpy(out, base, sizeof(witem_t) * n);
    switch (order_mode) {
        case 0: return;
        case 2:
            /* Small sheets: the input order reaches layouts the sorted orders do not, and was
             * observed to solve tight instances instantly. Big sheets: a second perturbed order. */
            if (n <= RP_EXHAUST_CONSENSUS_MAX_N) {
                qsort(out, (size_t)n, sizeof(witem_t), cmp_witem_orig_index);
                group_identical(out, n);
            } else {
                build_perturbed_items(base, n, out, rng, ascending);
            }
            return;
        case 1: {
            for (int i = 0, j = n - 1; i < j; i++, j--) { witem_t t = out[i]; out[i] = out[j]; out[j] = t; }
            return;
        }
        case RP_ORDER_PERIM_DESC: { qsort(out, (size_t)n, sizeof(witem_t), cmp_witem_perim_desc); return; }
        default: {
            build_perturbed_items(base, n, out, rng, ascending);
            return;
        }
    }
}

#define RP_NUM_BASE_ORDERS 4

static void knap_snapshot_local(solver_t *s) {
    s->best_count = s->bin_count[0];
    memcpy(s->best_rects, s->bin_rects[0], (size_t)s->best_count * sizeof(*s->best_rects));
}

static int knap_report_due(const shared_knap_t *shared, double now) {
    return !(now - atomic_load_explicit(&shared->cb_last_time, memory_order_relaxed) < shared->cb_min_interval);
}

/* Recheck under the publish lock so callbacks cannot overlap or go backwards. */
static void knap_report_locked(solver_t *s, shared_knap_t *shared) {
    if (!shared->cb) return;
    double now = now_sec();
    if (!knap_report_due(shared, now)) return;
    atomic_store_explicit(&shared->cb_last_time, now, memory_order_relaxed);
    for (int i = 0; i < shared->n; i++) {
        rp_bin_item_result_t *item = &s->cb_buf[i];
        *item = (rp_bin_item_result_t){ .item_id = shared->orig_items[i].id, .placed = shared->out_placed[i] };
        if (item->placed) {
            const rect_t *r = &shared->out_flat[i];
            item->x = r->x; item->y = r->y;
            item->w = r->w - s->cfg.gap_x; item->h = r->h - s->cfg.gap_y;
            item->rotated = r->rotated;
        }
    }
    shared->cb(shared->cb_user_data, shared->n, s->cb_buf, shared->layout_value, shared->bin_area, now - shared->start_time);
}

static void knap_maybe_heartbeat(solver_t *s, double now) {
    shared_knap_t *shared = s->shared_kn;
    if (!shared->cb || !knap_report_due(shared, now)) return;
#ifdef _OPENMP
    omp_set_lock(&shared->publish_lock);
#endif
    knap_report_locked(s, shared);
#ifdef _OPENMP
    omp_unset_lock(&shared->publish_lock);
#endif
}

static int knap_should_stop(shared_knap_t *shared) {
    if (atomic_load_explicit(&shared->proven, memory_order_relaxed)) return 1;
    unsigned mask = atomic_load_explicit(&shared->exhausted_orders, memory_order_relaxed);
    if (shared->n > RP_EXHAUST_CONSENSUS_MAX_N) return mask != 0;
    if (mask != (1u << RP_NUM_BASE_ORDERS) - 1) return 0;
    /* A fixed item order cannot reach every layout, so exhausting the four base orders is
     * not a proof. Give the randomized restarts a grace period before stopping. */
    double now = now_sec();
    double t = atomic_load_explicit(&shared->consensus_time, memory_order_relaxed);
    if (t == 0.0) {
        double expected = 0.0;
        if (atomic_compare_exchange_strong_explicit(&shared->consensus_time, &expected, now,
                                                     memory_order_relaxed, memory_order_relaxed)) t = now;
        else t = expected;
    }
    double grace = t - shared->start_time;
    if (grace < RP_CONSENSUS_GRACE_SEC) grace = RP_CONSENSUS_GRACE_SEC;
    return now - t >= grace;
}

static void knap_check_proof(shared_knap_t *shared) {
    if (shared->layout_value != shared->proof_area ||
        atomic_load_explicit(&shared->best_priority, memory_order_relaxed) != shared->proof_priority) return;
    atomic_store_explicit(&shared->proven, 1, memory_order_relaxed);
}

static int knap_stagnated(const shared_knap_t *shared, double now) {
    if (shared->stagnation_sec <= 0.0) return 0;
    double last = atomic_load_explicit(&shared->last_improve_time, memory_order_relaxed);
    double limit = shared->stagnation_sec;
    double scaled = shared->stagnation_factor * (last - shared->start_time);
    if (scaled > limit) limit = scaled;
    return now - last > limit;
}

/* Called only under the publication lock, or before/after the search workers. */
static void trace_cutoffs(shared_knap_t *shared, double elapsed) {
    if (!shared->trace) return;
    const double times[] = {0.3, 0.5, 1.0, 2.0};
    for (unsigned i = 0; i < 4; i++) {
        if (elapsed < times[i] || (shared->trace_cutoffs & (1u << i))) continue;
        if (shared->src_time > times[i]) continue;
        shared->trace_cutoffs |= 1u << i;
        rp_trace_t record = { .kind = 2, .stage = shared->src_stage, .source = shared->src_tag,
            .area = shared->layout_value, .priority = atomic_load_explicit(&shared->best_priority, memory_order_relaxed),
            .score = atomic_load_explicit(&shared->best_score, memory_order_relaxed),
            .end_sec = times[i], .best_sec = shared->src_time };
        shared->trace(&record);
    }
}

static void trace_attempt(solver_t *s, double start, double end, int stop) {
    shared_knap_t *shared = s->shared_kn;
    if (!shared->trace_attempts) return;
    rp_trace_t record = { .stage = shared->cur_stage, .source = s->src_tag, .stop = stop,
        .truncated = s->cand_truncated, .nodes = s->nodes, .priority = s->best_priority,
        .area = s->best_value, .score = s->best_score, .start_sec = start - shared->start_time,
        .end_sec = end - shared->start_time, .best_sec = s->trace_best };
#ifdef _OPENMP
    record.worker = omp_get_thread_num();
#endif
    shared->trace(&record);
}

static void knap_maybe_publish(solver_t *s) {
    shared_knap_t *shared = s->shared_kn;
    if (s->best_priority < atomic_load_explicit(&shared->best_priority, memory_order_relaxed) ||
        (shared->proof_priority == 0 && s->best_score < atomic_load_explicit(&shared->best_score, memory_order_relaxed))) return;
#ifdef _OPENMP
    omp_set_lock(&shared->publish_lock);
#endif
    int64_t priority = atomic_load_explicit(&shared->best_priority, memory_order_relaxed);
    double score = atomic_load_explicit(&shared->best_score, memory_order_relaxed);
    if (!atomic_load_explicit(&shared->proven, memory_order_relaxed) &&
        (s->best_priority > priority || (s->best_priority == priority &&
         (s->best_score > score || (s->best_score == score && s->best_value > shared->layout_value))))) {
        double publish_time = shared->trace ? now_sec() : 0.0;
        if (shared->trace) trace_cutoffs(shared, publish_time - shared->start_time);
        atomic_store_explicit(&shared->best_priority, s->best_priority, memory_order_relaxed);
        atomic_store_explicit(&shared->best_score, s->best_score, memory_order_relaxed);
        if (!shared->trace) publish_time = now_sec();
        atomic_store_explicit(&shared->last_improve_time, publish_time, memory_order_relaxed);
        shared->src_tag = s->src_tag; shared->src_stage = shared->cur_stage;
        shared->src_time = publish_time - shared->start_time;
        shared->layout_value = s->best_value;
        memset(shared->out_placed, 0, (size_t)s->n * sizeof(*shared->out_placed));
        for (int i = 0; i < s->best_count; i++) {
            const rect_t *r = &s->best_rects[i];
            shared->out_flat[r->search_idx] = *r;
            shared->out_placed[r->search_idx] = 1;
        }
        knap_check_proof(shared);
        knap_report_locked(s, shared);
    }
#ifdef _OPENMP
    omp_unset_lock(&shared->publish_lock);
#endif
}

static inline int64_t gap_area_bound(gap_bound_t gap, int64_t capacity) {
    if (gap.max_area == 0 || capacity <= gap.min_overhead) return 0;
    // With k items, covered area is at most min(k*A, capacity - k*D).
    // The maximum is at one of the integers bracketing capacity/(A+D).
    int64_t unit = gap.max_area + gap.min_overhead;
    int64_t count = capacity / unit;
    int64_t tail = capacity % unit - gap.min_overhead;
    return count * gap.max_area + (tail > 0 ? tail : 0);
}

static void knap_search(solver_t *s, int idx, int64_t current_area, double current_weighted_value, int current_count, int64_t current_priority) {
    if (s->timed_out) return;
    s->nodes++;
    if (s->nodes == 1 || (s->nodes & 4095) == 0) {
        double now = now_sec();
        int stop = now >= s->deadline ? 1 : s->nodes >= s->node_limit ? 2 :
            knap_should_stop(s->shared_kn) ? (atomic_load_explicit(&s->shared_kn->proven, memory_order_relaxed) ? 3 : 4) :
            knap_stagnated(s->shared_kn, now) ? 5 : 0;
        if (stop) { s->trace_stop = stop; s->timed_out = 1; return; }
        shared_knap_t *shared = s->shared_kn;
#ifdef _OPENMP
        /* A higher priority can lower the score; pruning needs them from the same incumbent. */
        if (shared->proof_priority != 0) omp_set_lock(&shared->publish_lock);
#endif
        s->cached_shared_priority = atomic_load_explicit(&shared->best_priority, memory_order_relaxed);
        s->cached_shared_best = atomic_load_explicit(&shared->best_score, memory_order_relaxed);
#ifdef _OPENMP
        if (shared->proof_priority != 0) omp_unset_lock(&shared->publish_lock);
#endif
        knap_maybe_heartbeat(s, now);
    }
    if (s->p_is_one) current_weighted_value = (double)current_area;
    double current_score = current_weighted_value - (double)s->item_penalty * current_count;
    int64_t global_best_priority = s->best_priority;
    double global_best_score = s->best_score;
    if (s->cached_shared_priority > global_best_priority ||
        (s->cached_shared_priority == global_best_priority && s->cached_shared_best > global_best_score)) {
        global_best_priority = s->cached_shared_priority;
        global_best_score = s->cached_shared_best;
    }
    if (current_priority > s->best_priority || (current_priority == s->best_priority &&
        (current_score > s->best_score || (current_score == s->best_score && current_area > s->best_value)))) {
        s->best_priority = current_priority; s->best_score = current_score; s->best_value = current_area;
        knap_snapshot_local(s);
        if (s->shared_kn->trace_attempts) s->trace_best = now_sec() - s->shared_kn->start_time;
        if ((current_area == s->shared_kn->proof_area && current_priority == s->shared_kn->proof_priority) ||
            current_priority > s->cached_shared_priority || s->nodes >= s->next_publish_node) {
            knap_maybe_publish(s);
            s->next_publish_node = s->nodes + RP_PUBLISH_EVERY;
            if (atomic_load_explicit(&s->shared_kn->proven, memory_order_relaxed)) { s->trace_stop = 3; s->timed_out = 1; return; }
        } else if (current_priority == s->cached_shared_priority && current_score > s->cached_shared_best) {
            atomic_store_explicit(&s->shared_kn->last_improve_time, now_sec(), memory_order_relaxed);
        }
    }
    if (idx >= s->n) return;
    int64_t priority_bound = current_priority + s->suffix_priority[idx];
    if (priority_bound < global_best_priority) return;
    int64_t remaining_cap = s->bin_area - s->bin_used_area[0];
    double suffix_w = s->suffix_weighted_area[idx];
    int64_t ub_rem = 0; double ub_rem_dens = 0.0; int ub_has_tail = 0;
    double cap_bound;
    if (s->suffix_area[idx] <= remaining_cap) {
        cap_bound = suffix_w;
    } else if (s->p_is_one) {
        cap_bound = (double)remaining_cap;
    } else if (s->ub_cuma) {
        const int64_t *ca = s->ub_cuma + (size_t)idx * s->ub_stride;
        const double *cv = s->ub_cumv + (size_t)idx * s->ub_stride;
        const double *dd = s->ub_dens + (size_t)idx * s->ub_stride;
        int len = s->n - idx;
        int lo = 0, hi = len;
        while (lo < hi) { int mid = (lo + hi + 1) >> 1; if (ca[mid] <= remaining_cap) lo = mid; else hi = mid - 1; }
        cap_bound = cv[lo];
        if (lo < len) {
            int64_t rem = remaining_cap - ca[lo];
            if (rem > 0) { ub_rem = rem; ub_rem_dens = dd[lo + 1]; ub_has_tail = 1; cap_bound += (double)rem * ub_rem_dens; }
        }
    } else {
        cap_bound = (double)remaining_cap * s->max_dens[idx];
    }
    if (cap_bound > suffix_w) cap_bound = suffix_w;
    double ub_score = current_weighted_value + cap_bound - (double)s->item_penalty * current_count;
    // Suffix and path sums are accumulated in different orders. Do not prune a
    // potential score tie just because the floating-point bound rounded down.
    double roundoff = (fabs(current_weighted_value) + fabs(cap_bound) +
        fabs((double)s->item_penalty * current_count)) * (s->n + 4.0) * DBL_EPSILON;
    int64_t area_bound = s->suffix_area[idx] < remaining_cap ? s->suffix_area[idx] : remaining_cap;
    if (s->p_is_one && s->item_penalty == 0) {
        ub_score = (double)(current_area + area_bound);
        roundoff = 0;
    }
    if (priority_bound == global_best_priority) {
        if (ub_score + roundoff < global_best_score) return;
        if (priority_bound == s->best_priority && ub_score + roundoff <= s->best_score &&
            current_area <= s->best_value && s->best_value - current_area >= area_bound) return;
        if (s->suffix_gap) {
            int64_t gap_bound = gap_area_bound(s->suffix_gap[idx], remaining_cap);
            if (gap_bound < area_bound &&
                ((double)(current_area + gap_bound) < global_best_score ||
                 (priority_bound == s->best_priority && current_area + gap_bound <= s->best_value))) return;
        }
        if (ub_has_tail && s->p_gt_one && ub_rem > 0) {
            double tight = ub_score - (double)ub_rem * ub_rem_dens + tail_pow(s, ub_rem);
            if (tight + roundoff < global_best_score) return;
        }
    }
    const witem_t *it = &s->items[idx];
    const int reverse = it->n_orientations == 2 && s->randomize && (xorshift32(&s->rng) & 1);
    int count_delta = it->area >= s->item_penalty_min_area;
    for (int o = 0; o < it->n_orientations; o++) {
        const orientation_t *orient = &it->orientations[o ^ reverse];
        if (orient->footprint > remaining_cap) continue;
        int m = gen_candidates(s, idx, 0, orient->w, orient->h, NULL);
        pt_t *cand = s->cand_levels[idx];
        for (int c = 0; c < m; c++) {
            bin_place(s, 0, cand[c].x, cand[c].y, orient->w, orient->h, it->orig_index, orient->rotated);
            knap_search(s, idx + 1, current_area + it->area, current_weighted_value + it->weighted_area, current_count + count_delta, current_priority + it->priority);
            bin_unplace(s, 0);
            if (s->timed_out) return;
        }
    }
    knap_search(s, s->skip_to[idx], current_area, current_weighted_value, current_count, current_priority);
}

static void knap_greedy_seed(const solver_t *base, rect_t *out_flat, int *out_placed, int64_t *out_seed_area, double *out_seed_score, int64_t *out_seed_priority) {
    solver_t s; memset(&s, 0, sizeof(s));
    s.cfg = base->cfg; s.n = base->n;
    const int first_only = s.cfg.disable_dominance_filter;
    alloc_bins(&s, 1, 16);
    for (int i = 0; i < base->n; i++) out_placed[i] = 0;
    double seed_weighted = 0.0; int64_t seed_area = 0; int64_t seed_priority = 0; int seed_count = 0;
    for (int idx = 0; idx < s.n; idx++) {
        const witem_t *it = &base->items[idx];
        for (int o = 0; o < it->n_orientations; o++) {
            const orientation_t *orient = &it->orientations[o];
            pt_t first;
            if (gen_candidates(&s, idx, 0, orient->w, orient->h, first_only ? &first : NULL) > 0) {
                if (!first_only) first = s.cand_levels[idx][0];
                bin_place(&s, 0, first.x, first.y, orient->w, orient->h, it->orig_index, orient->rotated);
                seed_weighted += it->weighted_area; seed_area += it->area; seed_priority += it->priority;
                if (it->area >= base->cfg.item_penalty_min_area) seed_count++;
                break;
            }
        }
    }
    rect_t *rs = s.bin_rects[0];
    for (int i = 0; i < s.bin_count[0]; i++) { rect_t *r = &rs[i]; out_flat[r->search_idx] = *r; out_placed[r->search_idx] = 1; }
    *out_seed_area = seed_area;
    *out_seed_priority = seed_priority;
    *out_seed_score = (base->p_is_one ? (double)seed_area : seed_weighted)
        - (double)base->cfg.item_count_penalty * seed_count;
    free_bins(&s);
}

typedef struct { int x, y, right, bottom; } free_rect_t;

static int contains_rect(free_rect_t outer, free_rect_t inner) {
    return outer.x <= inner.x && outer.y <= inner.y &&
        outer.right >= inner.right && outer.bottom >= inner.bottom;
}

static int add_free_rect(free_rect_t *free_rects, int kept, int n, free_rect_t rect) {
    // A fragment cannot contain a survivor unless its parent already did.
    for (int i = 0; i < kept; i++)
        if (contains_rect(free_rects[i], rect)) return n;
    for (int i = kept; i < n;) {
        if (contains_rect(free_rects[i], rect)) return n;
        if (contains_rect(rect, free_rects[i])) free_rects[i] = free_rects[--n];
        else i++;
    }
    if (n == RP_MAXRECTS_FREE_CAP) return -1;
    free_rects[n] = rect;
    return n + 1;
}

static int maxrects_split(const free_rect_t *free_rects, int n, free_rect_t used, free_rect_t *next) {
    int hits[RP_MAXRECTS_FREE_CAP];
    int kept = 0, nhits = 0;
    // The input is already pruned. Keep disjoint rectangles without comparing
    // them to one another, then split every intersecting rectangle.
    for (int i = 0; i < n; i++) {
        free_rect_t r = free_rects[i];
        if (used.x >= r.right || used.right <= r.x || used.y >= r.bottom || used.bottom <= r.y)
            next[kept++] = r;
        else
            hits[nhits++] = i;
    }
    int count = kept;
    for (int i = 0; i < nhits; i++) {
        free_rect_t r = free_rects[hits[i]];
        if (used.x > r.x) {
            count = add_free_rect(next, kept, count, (free_rect_t){r.x, r.y, used.x, r.bottom});
            if (count < 0) return -1;
        }
        if (used.right < r.right) {
            count = add_free_rect(next, kept, count, (free_rect_t){used.right, r.y, r.right, r.bottom});
            if (count < 0) return -1;
        }
        if (used.y > r.y) {
            count = add_free_rect(next, kept, count, (free_rect_t){r.x, r.y, r.right, used.y});
            if (count < 0) return -1;
        }
        if (used.bottom < r.bottom) {
            count = add_free_rect(next, kept, count, (free_rect_t){r.x, used.bottom, r.right, r.bottom});
            if (count < 0) return -1;
        }
    }
    return count;
}

typedef enum { MR_BSSF, MR_BAF, MR_BLSF, MR_BL } maxrects_rule_t;

static const orientation_t *maxrects_choose(const free_rect_t *free_rects, int nfree,
                                            const witem_t *it, maxrects_rule_t rule, free_rect_t *used) {
    const orientation_t *chosen = NULL;
    int64_t best = 0;
    int best_tie = 0;
    for (int j = 0; j < nfree; j++) {
        free_rect_t r = free_rects[j];
        int w = r.right - r.x, h = r.bottom - r.y;
        for (int o = 0; o < it->n_orientations; o++) {
            const orientation_t *orient = &it->orientations[o];
            int dx = w - orient->w, dy = h - orient->h;
            if (dx < 0 || dy < 0) continue;
            int64_t fit;
            int tie;
            switch (rule) {
                case MR_BAF:  fit = (int64_t)w * h - orient->footprint; tie = imin(dx, dy); break;
                case MR_BLSF: fit = imax(dx, dy); tie = imin(dx, dy); break;
                case MR_BL:   fit = r.y + orient->h; tie = r.x; break;
                default:      fit = imin(dx, dy); tie = imax(dx, dy); break; // BSSF
            }
            if (chosen && fit > best) continue;
            if (chosen && fit == best) {
                if (tie > best_tie) continue;
                if (tie == best_tie && (r.y > used->y || (r.y == used->y && r.x >= used->x))) continue;
            }
            best = fit;
            best_tie = tie;
            chosen = orient;
            *used = (free_rect_t){r.x, r.y, r.x + orient->w, r.y + orient->h};
        }
    }
    return chosen;
}

static int knap_maxrects_seed(const solver_t *base, double deadline, maxrects_rule_t rule,
                             rect_t *placements, shared_knap_t *shared,
                             int64_t *out_area, double *out_score, int64_t *out_priority) {
    free_rect_t buffers[2][RP_MAXRECTS_FREE_CAP];
    free_rect_t *free_rects = buffers[0], *next = buffers[1];
    free_rects[0] = (free_rect_t){0, 0, base->cfg.bin_w, base->cfg.bin_h};
    int nfree = 1;
    int count = 0, best_count = 0, penalized_count = 0;
    int64_t area = 0, priority = 0;
    double weighted = 0.0;
    for (int i = 0; i < base->n && nfree > 0; i++) {
        if ((i & 15) == 0 && now_sec() >= deadline) break;
        const witem_t *it = &base->items[i];
        const int penalized = it->area >= base->cfg.item_penalty_min_area;
        if (it->priority == 0 && penalized && it->weighted_area < (double)base->cfg.item_count_penalty) continue;
        free_rect_t used = {0};
        const orientation_t *chosen = maxrects_choose(free_rects, nfree, it, rule, &used);
        if (!chosen) continue;
        if (now_sec() >= deadline) break;
        placements[count++] = (rect_t){used.x, used.y, chosen->w, chosen->h, it->orig_index, chosen->rotated};
        area += it->area; weighted += it->weighted_area; priority += it->priority;
        penalized_count += penalized;
        double score = (base->p_is_one ? (double)area : weighted) -
            (double)base->cfg.item_count_penalty * penalized_count;
        if (priority > *out_priority || (priority == *out_priority &&
            (score > *out_score || (score == *out_score && area > *out_area)))) {
            best_count = count;
            *out_area = area; *out_score = score; *out_priority = priority;
            if (area == shared->proof_area && priority == shared->proof_priority) break;
        }
        if (i + 1 == base->n) break;
        nfree = maxrects_split(free_rects, nfree, used, next);
        free_rect_t *prev = free_rects;
        free_rects = next; next = prev;
    }
    if (best_count) {
        memset(shared->out_placed, 0, (size_t)base->n * sizeof(*shared->out_placed));
        for (int i = 0; i < best_count; i++) {
            rect_t r = placements[i];
            shared->out_flat[r.search_idx] = r;
            shared->out_placed[r.search_idx] = 1;
        }
    }
    return best_count != 0;
}

static void knap_greedy_repair(const solver_t *base, shared_knap_t *shared) {
    const int n = base->n;
    int n_unplaced = 0;
    for (int i = 0; i < n; i++) if (!shared->out_placed[i]) n_unplaced++;
    if (n_unplaced == 0) return;
    solver_t s; memset(&s, 0, sizeof(s));
    s.cfg = base->cfg; s.cfg.disable_dominance_filter = 1; s.n = n;
    alloc_bins(&s, 1, n > 0 ? n : 1);
    for (int i = 0; i < n; i++) {
        if (!shared->out_placed[i]) continue;
        const rect_t *r = &shared->out_flat[i];
        bin_place(&s, 0, r->x, r->y, r->w, r->h, i, r->rotated);
    }
    const int small_first = (base->cfg.area_exponent < 1.0 && shared->proof_priority == 0);
    int *unplaced = (int *)xmalloc((size_t)n_unplaced * sizeof(*unplaced));
    int pending = 0;
    for (int k = 0; k < n; k++) {
        int idx = small_first ? n - 1 - k : k;
        if (!shared->out_placed[base->items[idx].orig_index]) unplaced[pending++] = idx;
    }
    double best_score = atomic_load_explicit(&shared->best_score, memory_order_relaxed);
    int64_t best_area = shared->layout_value;
    int cap_proven = 0;
    for (;;) {
        int placed_any = 0;
        const int64_t remaining_cap = s.bin_area - s.bin_used_area[0];
        for (int k = 0; k < pending && !placed_any; k++) {
            const witem_t *it = &base->items[unplaced[k]];
            int count_delta = (it->area >= shared->item_penalty_min_area) ? 1 : 0;
            int64_t new_area = best_area + it->area;
            double new_score = base->p_is_one && shared->item_penalty == 0 ? (double)new_area :
                best_score + it->weighted_area - (double)shared->item_penalty * count_delta;
            if (it->priority == 0 && (new_score < best_score || (new_score == best_score && new_area <= best_area))) continue;
            for (int o = 0; o < it->n_orientations; o++) {
                const orientation_t *orient = &it->orientations[o];
                if (orient->footprint > remaining_cap) continue;
                pt_t first;
                if (!gen_candidates(&s, 0, 0, orient->w, orient->h, &first)) continue;
                bin_place(&s, 0, first.x, first.y, orient->w, orient->h, it->orig_index, orient->rotated);
                shared->out_flat[it->orig_index] = s.bin_rects[0][s.bin_count[0] - 1];
                shared->out_placed[it->orig_index] = 1;
                if (shared->trace) trace_cutoffs(shared, now_sec() - shared->start_time);
                best_score = new_score; best_area = new_area; shared->layout_value = new_area;
                atomic_fetch_add_explicit(&shared->best_priority, it->priority, memory_order_relaxed);
                atomic_store_explicit(&shared->best_score, best_score, memory_order_relaxed);
                atomic_store_explicit(&shared->last_improve_time, now_sec(), memory_order_relaxed);
                shared->src_tag = RP_SRC_REPAIR; shared->src_stage = shared->cur_stage;
                shared->src_time = now_sec() - shared->start_time;
                placed_any = 1;
                pending--;
                memmove(unplaced + k, unplaced + k + 1, (size_t)(pending - k) * sizeof(*unplaced));
                knap_check_proof(shared);
                cap_proven = atomic_load_explicit(&shared->proven, memory_order_relaxed);
                break;
            }
        }
        if (!placed_any || cap_proven) break;
    }
    free(unplaced);
    free_bins(&s);
}

#define RP_LNS_ITEMS 16
#define RP_LNS_NODES 2048
#define RP_LNS_MAX_ATTEMPTS 512
#define RP_LNS_STALL_ATTEMPTS 48

static void lns_search(solver_t *s, const witem_t *const *choices, int n, int idx,
                       int64_t area, double score, double roundoff) {
    if (s->timed_out) return;
    if ((s->nodes & 15) == 0) {
        int stop = now_sec() >= s->deadline ? 1 : s->nodes >= RP_LNS_NODES ? 2 : 0;
        if (stop) { s->trace_stop = stop; s->timed_out = 1; return; }
    }
    s->nodes++;
    if (s->p_is_one) score = (double)area;
    if ((s->p_is_one && area > s->best_value) || (!s->p_is_one && score > s->best_score + roundoff)) {
        s->best_value = area;
        s->best_score = score;
        knap_snapshot_local(s);
        if (s->shared_kn->trace_attempts) s->trace_best = now_sec() - s->shared_kn->start_time;
        knap_maybe_publish(s);
        if (atomic_load_explicit(&s->shared_kn->proven, memory_order_relaxed)) {
            s->trace_stop = 3; s->timed_out = 1;
            return;
        }
    }
    if (idx == n) return;
    const witem_t *it = choices[idx];
    int64_t capacity = s->bin_area - s->bin_used_area[0];
    for (int o = 0; o < it->n_orientations && !s->timed_out; o++) {
        const orientation_t *orient = &it->orientations[o];
        if (orient->footprint > capacity) continue;
        int m = gen_candidates(s, idx, 0, orient->w, orient->h, NULL);
        const pt_t *points = s->cand_levels[idx];
        for (int i = 0; i < m && !s->timed_out; i++) {
            bin_place(s, 0, points[i].x, points[i].y, orient->w, orient->h, it->orig_index, orient->rotated);
            lns_search(s, choices, n, idx + 1, area + it->area, score + it->weighted_area, roundoff);
            bin_unplace(s, 0);
        }
    }
    lns_search(s, choices, n, idx + 1, area, score, roundoff);
}

static void knap_run_lns(const solver_t *base, double deadline, shared_knap_t *shared) {
    if (now_sec() >= deadline || atomic_load_explicit(&shared->proven, memory_order_relaxed)) return;
    if (shared->trace) {
        rp_trace_t record = { .kind = 3, .stage = shared->src_stage, .source = shared->src_tag,
            .area = shared->layout_value, .priority = atomic_load_explicit(&shared->best_priority, memory_order_relaxed),
            .score = atomic_load_explicit(&shared->best_score, memory_order_relaxed),
            .end_sec = now_sec() - shared->start_time, .best_sec = shared->src_time };
        shared->trace(&record);
    }
    solver_t s = {0};
    s.cfg = base->cfg;
    s.cfg.disable_dominance_filter = 0;
    s.p_is_one = base->p_is_one;
    s.n = base->n;
    s.shared_kn = shared;
    if (shared->cb) s.cb_buf = (rp_bin_item_result_t *)xmalloc((size_t)s.n * sizeof(*s.cb_buf));
    s.randomize = 1;
    s.rng = 0xe7b317a5u;
    s.src_tag = RP_SRC_LNS;
    s.best_rects = (rect_t *)xmalloc((size_t)s.n * sizeof(*s.best_rects));
    alloc_bins(&s, 1, 32);
    int64_t total_nodes = 0;
    /* sweep: how many removal neighbourhoods were tried since the layout last improved
     * (first every single item, then random pairs); stalled: attempts without improvement. */
    int sweep = 0, stalled = 0;
    for (int attempt = 0; attempt < RP_LNS_MAX_ATTEMPTS && stalled < RP_LNS_STALL_ATTEMPTS; attempt++) {
        double now = now_sec();
        if (now >= deadline || atomic_load_explicit(&shared->proven, memory_order_relaxed)) break;
        int count = 0;
        for (int i = 0; i < s.n; i++) count += shared->out_placed[i];
        if (count < 2) break;
        const int in_sweep = sweep < count;
        int remove_a = in_sweep ? sweep : (int)(xorshift32(&s.rng) % (unsigned)count);
        int remove_b = -1;
        if (!in_sweep && count >= 3) {
            remove_b = (int)(xorshift32(&s.rng) % (unsigned)(count - 1));
            if (remove_b >= remove_a) remove_b++;
        }
        sweep++;
        const witem_t *choices[RP_LNS_ITEMS];
        int n = 0, pos = 0;
        int64_t area = 0;
        double score = 0.0;
        s.bin_count[0] = 0; s.bin_used_area[0] = 0; s.first_empty_bin = 0;
        for (int i = 0; i < s.n; i++) {
            const witem_t *it = &base->items[i];
            if (!shared->out_placed[it->orig_index]) continue;
            int slot = pos++;
            if (slot == remove_a || slot == remove_b) {
                choices[n++] = it;
                continue;
            }
            const rect_t *r = &shared->out_flat[it->orig_index];
            bin_place(&s, 0, r->x, r->y, r->w, r->h, r->search_idx, r->rotated);
            area += it->area; score += it->weighted_area;
        }
        int removed = n;
        int64_t capacity = s.bin_area - s.bin_used_area[0];
        int start = attempt == 0 ? 0 : (int)(xorshift32(&s.rng) % (unsigned)s.n);
        for (int step = 0, i = start; step < s.n && n < RP_LNS_ITEMS; step++) {
            const witem_t *it = &base->items[i];
            if (!shared->out_placed[it->orig_index]) {
                for (int o = 0; o < it->n_orientations; o++) {
                    if (it->orientations[o].footprint > capacity) continue;
                    choices[n++] = it;
                    break;
                }
            }
            if (++i == s.n) i = 0;
        }
        if (n == removed) {
            if (shared->trace_attempts) {
                s.nodes = 0; s.cand_truncated = 0; s.trace_best = -1.0;
                s.best_value = area; s.best_score = s.p_is_one ? (double)area : score;
                trace_attempt(&s, now, now_sec(), 6);
            }
            stalled++;
            continue;
        }
        for (int i = n - 1; i > 0; i--) {
            int j = (int)(xorshift32(&s.rng) % (unsigned)(i + 1));
            const witem_t *swap = choices[i]; choices[i] = choices[j]; choices[j] = swap;
        }
        s.deadline = fmin(deadline, now + 0.008);
        s.timed_out = 0; s.nodes = 0; s.cand_truncated = 0;
        s.trace_stop = 0; s.trace_best = -1.0;
        s.best_value = shared->layout_value;
        s.best_score = atomic_load_explicit(&shared->best_score, memory_order_relaxed);
        double roundoff = s.best_score * ((s.n + 4.0) * (2 * DBL_EPSILON));
        const int64_t before_value = s.best_value;
        const double before_score = s.best_score;
        lns_search(&s, choices, n, 0, area, score, roundoff);
        if (shared->trace_attempts) trace_attempt(&s, now, now_sec(), s.trace_stop);
        total_nodes += s.nodes;
        if (s.best_value != before_value || s.best_score != before_score) { stalled = 0; sweep = 0; }
        else stalled++;
    }
    atomic_fetch_add_explicit(&shared->total_nodes, total_nodes, memory_order_relaxed);
    if (shared->trace) {
        rp_trace_t record = { .kind = 4, .stage = shared->src_stage, .source = shared->src_tag,
            .area = shared->layout_value, .priority = atomic_load_explicit(&shared->best_priority, memory_order_relaxed),
            .score = atomic_load_explicit(&shared->best_score, memory_order_relaxed),
            .end_sec = now_sec() - shared->start_time, .best_sec = shared->src_time };
        shared->trace(&record);
    }
    free(s.cb_buf);
    free(s.best_rects);
    free_bins(&s);
}

static void init_attempt_workspace(solver_t *s, const solver_t *base, shared_knap_t *shared) {
    s->cfg = base->cfg;
    s->p_is_one = base->p_is_one;
    s->p_gt_one = base->p_gt_one;
    s->custom_weights = base->custom_weights;
    s->n = base->n;
    size_t n = (size_t)s->n;
    s->items = (witem_t *)xmalloc(n * sizeof(*s->items));
    s->suffix_area = (int64_t *)xmalloc((n + 1) * sizeof(*s->suffix_area));
    s->suffix_weighted_area = (double *)xmalloc((n + 1) * sizeof(*s->suffix_weighted_area));
    s->suffix_priority = (int64_t *)xmalloc((n + 1) * sizeof(*s->suffix_priority));
    if (s->p_is_one && s->cfg.item_count_penalty == 0 && (s->cfg.gap_x || s->cfg.gap_y))
        s->suffix_gap = (gap_bound_t *)xmalloc(n * sizeof(*s->suffix_gap));
    s->max_dens = (double *)xmalloc((n + 1) * sizeof(*s->max_dens));
    s->skip_to = (int *)xmalloc((n + 1) * sizeof(*s->skip_to));
    if (!s->p_is_one && s->n <= RP_UB_SUFFIX_MAX_N) {
        size_t cells = (n + 1) * (n + 1);
        s->ub_stride = s->n + 1;
        s->ub_cuma = (int64_t *)xmalloc(cells * sizeof(*s->ub_cuma));
        s->ub_cumv = (double *)xmalloc(cells * sizeof(*s->ub_cumv));
        s->ub_dens = (double *)xmalloc(cells * sizeof(*s->ub_dens));
        s->ub_order = (int *)xmalloc(n * sizeof(*s->ub_order));
        if (s->p_gt_one) s->tail_pow_cache = (tail_pow_entry_t *)xcalloc(1u << RP_TAIL_POW_CACHE_BITS, sizeof(*s->tail_pow_cache));
    }
    s->best_rects = (rect_t *)xmalloc(n * sizeof(*s->best_rects));
    if (shared->cb) s->cb_buf = (rp_bin_item_result_t *)xmalloc(n * sizeof(*s->cb_buf));
    s->item_penalty = shared->item_penalty;
    s->item_penalty_min_area = shared->item_penalty_min_area;
    s->shared_kn = shared;
    s->short_edges = (short_edges_t *)xmalloc(RP_SHORT_EDGE_DEPTH * sizeof(*s->short_edges));
    for (int i = 0; i < RP_SHORT_EDGE_DEPTH; i++) s->short_edges[i].valid = 0;
    s->short_edges[0] = (short_edges_t){ .nx = 1, .ny = 1 };
    alloc_bins(s, 1, 64);
}

static void build_ub_suffix(solver_t *s) {
    int *order = s->ub_order;
    const size_t stride = (size_t)s->ub_stride;
    s->ub_cuma[(size_t)s->n * stride] = 0;
    s->ub_cumv[(size_t)s->n * stride] = 0.0;
    s->ub_dens[(size_t)s->n * stride] = 0.0;
    for (int idx = s->n - 1; idx >= 0; idx--) {
        int have = s->n - idx - 1;
        int64_t *ca = s->ub_cuma + (size_t)idx * stride;
        double *cv = s->ub_cumv + (size_t)idx * stride;
        double *dd = s->ub_dens + (size_t)idx * stride;
        double density = s->items[idx].dens;
        int p = 0;
        if (have && dd[stride + have] >= density) {
            p = have;
        } else if (have && dd[stride + 1] >= density) {
            int lo = 1, hi = have;
            while (lo < hi) {
                int mid = lo + (hi - lo + 1) / 2;
                if (dd[stride + mid] >= density) lo = mid;
                else hi = mid - 1;
            }
            p = lo;
        }
        if (p < have) memmove(order + p + 1, order + p, (size_t)(have - p) * sizeof(*order));
        order[p] = idx;
        // The prefix before insertion has the same summation order as the previous row.
        if (p) {
            memcpy(ca, ca + stride, (size_t)(p + 1) * sizeof(*ca));
            memcpy(cv, cv + stride, (size_t)(p + 1) * sizeof(*cv));
            memcpy(dd, dd + stride, (size_t)(p + 1) * sizeof(*dd));
        } else {
            ca[0] = 0; cv[0] = 0.0; dd[0] = 0.0;
        }
        for (int k = p; k <= have; k++) {
            const witem_t *it = &s->items[order[k]];
            ca[k + 1] = ca[k] + it->area;
            if (s->custom_weights && ca[k + 1] > s->bin_area) ca[k + 1] = s->bin_area + 1;
            cv[k + 1] = cv[k] + it->weighted_area;
            dd[k + 1] = it->dens;
        }
    }
}

static void run_one_attempt_knap(solver_t *workspace, const solver_t *base, double deadline,
                                  int order_mode, unsigned seed, int64_t node_limit, shared_knap_t *shared) {
    double trace_start = shared->trace_attempts ? now_sec() : 0.0;
    if (!workspace->items) init_attempt_workspace(workspace, base, shared);
    solver_t s = *workspace;
    s.cfg = base->cfg;  /* disable_dominance_filter changes between phases */
    s.rng = seed;
    s.src_tag = order_mode;
    s.node_limit = node_limit;
    int items_mode = order_mode;
    if (items_mode == 1 && !(base->cfg.area_exponent < 1.0)) items_mode = RP_ORDER_PERIM_DESC;
    build_thread_items(base->items, base->n, s.items, &s.rng, items_mode, base->cfg.area_exponent < 1.0);
    s.suffix_area[s.n] = 0; s.suffix_weighted_area[s.n] = 0.0; s.suffix_priority[s.n] = 0;
    int64_t linear_area_limit = s.bin_area + 1;
    gap_bound_t gap = { 0, INT64_MAX };
    int64_t running = 0; double running_weighted = 0.0;
    for (int i = base->n - 1; i >= 0; i--) {
        const witem_t *it = &s.items[i];
        running += it->area; running_weighted += it->weighted_area;
        if ((s.p_is_one || s.custom_weights) && running > linear_area_limit) running = linear_area_limit;
        s.suffix_area[i] = running; s.suffix_weighted_area[i] = running_weighted;
        s.suffix_priority[i] = s.suffix_priority[i + 1] + it->priority;
        if (s.suffix_gap) {
            if (it->n_orientations) {
                int64_t footprint = it->orientations[0].footprint;
                if (it->n_orientations == 2 && it->orientations[1].footprint < footprint)
                    footprint = it->orientations[1].footprint;
                if (it->area > gap.max_area) gap.max_area = it->area;
                if (footprint - it->area < gap.min_overhead) gap.min_overhead = footprint - it->area;
            }
            s.suffix_gap[i] = gap;
        }
    }
    s.max_dens[base->n] = 0.0;
    double md = 0.0;
    for (int i = base->n - 1; i >= 0; i--) { if (s.items[i].dens > md) md = s.items[i].dens; s.max_dens[i] = md; }
    s.skip_to[base->n] = base->n;
    for (int i = base->n - 1; i >= 0; i--)
        s.skip_to[i] = (i + 1 < base->n && s.items[i].sig == s.items[i + 1].sig) ? s.skip_to[i + 1] : (i + 1);
    if (s.ub_cuma) build_ub_suffix(&s);
    // Allocation and physical storage capacities survive; logical search state does not.
    s.deadline = deadline;
    s.randomize = (order_mode >= RP_NUM_BASE_ORDERS);
    s.timed_out = 0; s.nodes = 0; s.next_publish_node = 0;
    s.trace_stop = 0; s.trace_best = -1.0;
    s.cand_truncated = 0;
    s.cand_bytes = (int64_t)sizeof(pt_t) * RP_CAND_INITIAL * s.cand_nlevels;
    s.best_value = 0; s.best_priority = 0; s.best_score = 0.0; s.best_count = 0;
    s.cached_shared_best = 0.0; s.cached_shared_priority = 0;
    s.bin_count[0] = 0; s.bin_used_area[0] = 0; s.first_empty_bin = 0;
    for (int i = 0; i < s.cand_nlevels; i++) s.cand_level_cap[i] = RP_CAND_INITIAL;
    knap_search(&s, 0, 0, 0.0, 0, 0);
    knap_maybe_publish(&s);
    atomic_fetch_add_explicit(&shared->total_nodes, s.nodes, memory_order_relaxed);
    // Completing a fixed-order tree is a search-budget heuristic, not a certificate.
    if (s.cfg.disable_dominance_filter && order_mode < RP_NUM_BASE_ORDERS &&
        !s.timed_out && !s.cand_truncated && now_sec() < deadline) {
        atomic_fetch_or_explicit(&shared->exhausted_orders, 1u << order_mode, memory_order_relaxed);
    }
    // Different orders can grow different levels; don't retain their combined high-water mark.
    int64_t storage_limit = (int64_t)sizeof(pt_t) * RP_CAND_INITIAL * s.cand_nlevels;
    if (storage_limit < RP_CAND_MEM_BUDGET) storage_limit = RP_CAND_MEM_BUDGET;
    for (int i = 0; s.cand_storage_bytes > storage_limit && i < s.cand_nlevels; i++) {
        if (s.cand_storage_cap[i] <= s.cand_level_cap[i]) continue;
        free(s.cand_levels[i]);
        s.cand_levels[i] = NULL;
        s.cand_storage_bytes -= (int64_t)sizeof(pt_t) * s.cand_storage_cap[i];
        s.cand_storage_cap[i] = 0;
    }
    workspace->cand_storage_bytes = s.cand_storage_bytes;
    if (shared->trace_attempts) trace_attempt(&s, trace_start, now_sec(), s.trace_stop);
}

static void free_attempt_workspace(solver_t *s) {
    if (!s->items) return;
    free_bins(s); free(s->items); free(s->suffix_area); free(s->suffix_weighted_area); free(s->suffix_priority);
    free(s->suffix_gap); free(s->max_dens); free(s->skip_to);
    free(s->ub_cuma); free(s->ub_cumv); free(s->ub_dens); free(s->ub_order); free(s->tail_pow_cache);
    free(s->best_rects); free(s->cb_buf); free(s->short_edges);
}

/* Repeated attempts with a growing node limit. Heavy-tailed DFS usually gets stuck in one
 * subtree; a fresh (perturbed) order every few ten thousand nodes escapes it. */
static void knap_run_restarts(solver_t *workspace, const solver_t *base, double deadline,
                              int order_mode, unsigned seed, shared_knap_t *shared) {
    int64_t limit = RP_RESTART_NODES;
    for (unsigned attempt = 0; ; attempt++) {
        double now = now_sec();
        if (now >= deadline || knap_should_stop(shared) || knap_stagnated(shared, now)) break;
        run_one_attempt_knap(workspace, base, deadline, order_mode, seed ^ (attempt * 0x5bf03635u + 1u), limit, shared);
        limit += limit / 2;
        if (limit > RP_RESTART_MAX_NODES) limit = RP_RESTART_MAX_NODES;
    }
}

/* Base orders 2 and 3 are perturbed orders (different seeds). For big instances they are
 * restarted; for small ones (n <= RP_EXHAUST_CONSENSUS_MAX_N) a single full-length attempt
 * is kept so that exhausting its tree can still count towards the consensus stop. */
#define RP_FIRST_PERTURBED_ORDER 2
static int order_uses_restarts(const solver_t *base, int om) {
    return om >= RP_FIRST_PERTURBED_ORDER && om < RP_NUM_BASE_ORDERS && base->n > RP_EXHAUST_CONSENSUS_MAX_N;
}

static void knap_run_orders(const solver_t *base, double deadline, shared_knap_t *shared) {
    int nt = base->cfg.num_threads > 0 ? base->cfg.num_threads : 1;
#ifndef _OPENMP
    nt = 1;
#endif
    if (nt <= 1) {
        solver_t workspace = {0};
        for (int om = 0; om < RP_NUM_BASE_ORDERS; om++) {
            double now = now_sec();
            if (now >= deadline || knap_should_stop(shared) || knap_stagnated(shared, now)) break;
            double slice = (deadline - now) / (RP_NUM_BASE_ORDERS - om);
            /* Keep the slice below the stagnation window so the later orders still get to start. */
            if (om < RP_NUM_BASE_ORDERS - 1 && shared->stagnation_sec > 0.0) {
                double cap = 0.9 * shared->stagnation_sec / (RP_NUM_BASE_ORDERS - om);
                if (slice > cap) slice = cap;
            }
            double sub_deadline = now + slice;
            unsigned seed = 0x2545f491u ^ ((unsigned)om * 2654435761u);
            if (order_uses_restarts(base, om)) knap_run_restarts(&workspace, base, sub_deadline, om, seed, shared);
            else run_one_attempt_knap(&workspace, base, sub_deadline, om, seed, INT64_MAX, shared);
        }
        if (base->n <= RP_EXHAUST_CONSENSUS_MAX_N && base->cfg.time_limit_sec > 0 && now_sec() < deadline)
            knap_run_restarts(&workspace, base, deadline, RP_NUM_BASE_ORDERS, 0x2545f491u, shared);
        free_attempt_workspace(&workspace);
    } else {
#ifdef _OPENMP
        #pragma omp parallel num_threads(nt)
        {
            solver_t workspace = {0};
            int tid = omp_get_thread_num();
            /* A thread owns the orders with om % nt == tid, i.e. tid < nt only; with more threads than
             * orders the surplus owns none. Each owner shares its time like in the single-thread path;
             * otherwise the later orders never start. */
            int mine = tid < RP_NUM_BASE_ORDERS && tid < nt ? (RP_NUM_BASE_ORDERS - tid + nt - 1) / nt : 0;
            for (int om = tid, left = mine; left > 0; om += nt, left--) {
                double now = now_sec();
                if (now >= deadline || knap_should_stop(shared) || knap_stagnated(shared, now)) break;
                double order_deadline = deadline;
                if (left > 1) {
                    /* Short enough that the thread's next order starts before a stagnation stop. */
                    double slice = (deadline - now) / left;
                    if (shared->stagnation_sec > 0.0 && slice > 0.6 * shared->stagnation_sec) slice = 0.6 * shared->stagnation_sec;
                    order_deadline = now + slice;
                }
                unsigned seed = 0x2545f491u ^ ((unsigned)om * 2654435761u);
                if (order_uses_restarts(base, om)) knap_run_restarts(&workspace, base, order_deadline, om, seed, shared);
                else run_one_attempt_knap(&workspace, base, order_deadline, om, seed, INT64_MAX, shared);
            }
            if (base->cfg.time_limit_sec > 0)
                knap_run_restarts(&workspace, base, deadline, RP_NUM_BASE_ORDERS,
                                  0x2545f491u ^ ((unsigned)tid * 2654435761u), shared);
            free_attempt_workspace(&workspace);
        }
#endif
    }
}

static void knap_run_primary(const solver_t *base, double deadline, shared_knap_t *shared, int order_mode) {
    if (now_sec() >= deadline) return;
    if (atomic_load_explicit(&shared->proven, memory_order_relaxed)) return;
    unsigned seed = 0x2545f491u ^ ((unsigned)order_mode * 2654435761u);
    solver_t workspace = {0};
    run_one_attempt_knap(&workspace, base, deadline, order_mode, seed, INT64_MAX, shared);
    free_attempt_workspace(&workspace);
}

static int cmp_area_desc(const void *a, const void *b) {
    const witem_t *ia = (const witem_t *)a, *ib = (const witem_t *)b;
    if (ia->priority != ib->priority) return ia->priority > ib->priority ? -1 : 1;
    if (ia->area != ib->area) return ia->area > ib->area ? -1 : 1;
    int max_a = imax(ia->w0, ia->h0);
    int max_b = imax(ib->w0, ib->h0);
    if (max_a != max_b) return max_a > max_b ? -1 : 1;
    return ia->orig_index - ib->orig_index;
}

typedef struct { int index; int64_t key; int priority; double weight; } sig_pair_t;
static int cmp_sig_pair(const void *a, const void *b) {
    const sig_pair_t *pa = (const sig_pair_t *)a; const sig_pair_t *pb = (const sig_pair_t *)b;
    if (pa->key < pb->key) return -1;
    if (pa->key > pb->key) return 1;
    if (pa->priority != pb->priority) return (pa->priority > pb->priority) - (pa->priority < pb->priority);
    return (pa->weight > pb->weight) - (pa->weight < pb->weight);
}
static void assign_signatures(solver_t *s) {
    int n = s->n;
    sig_pair_t *pairs = (sig_pair_t *)xmalloc(sizeof(sig_pair_t) * (size_t)n);
    for (int i = 0; i < n; i++) {
        witem_t *it = &s->items[i];
        int a = it->w0, b = it->h0;
        if (it->can_rotate && a > b) { int t = a; a = b; b = t; }
        pairs[i].index = i;
        pairs[i].priority = it->priority;
        pairs[i].weight = s->custom_weights ? it->weighted_area : 0.0;
        pairs[i].key = ((int64_t)a << 32) | ((int64_t)b << 1) | (it->can_rotate ? 1 : 0);
    }
    qsort(pairs, n, sizeof(sig_pair_t), cmp_sig_pair);
    int next_sig = 0;
    if (n > 0) {
        s->items[pairs[0].index].sig = next_sig;
        for (int i = 1; i < n; i++) { if (cmp_sig_pair(&pairs[i], &pairs[i - 1]) != 0) next_sig++; s->items[pairs[i].index].sig = next_sig; }
    }
    free(pairs);
}

void rp_config_default(rp_config_t *cfg, int bin_w, int bin_h) {
    cfg->bin_w = bin_w; cfg->bin_h = bin_h; cfg->allow_rotation = 1;
    cfg->gap_x = 0; cfg->gap_y = 0; cfg->time_limit_sec = 0; cfg->num_threads = 1;
    cfg->verbose = 0; cfg->on_progress = NULL; cfg->progress_user_data = NULL;
    cfg->progress_min_interval_sec = 0.2; cfg->item_count_penalty = 0; cfg->item_penalty_min_area = 0;
    cfg->disable_dominance_filter = 0; cfg->area_exponent = 1.0;
}

int rp_pack_single_bin(const rp_item_t *items, int n_items, const rp_config_t *cfg, rp_bin_solution_t *out) {
    return rp_pack_single_bin_prioritized(items, NULL, n_items, cfg, out);
}

int rp_pack_single_bin_prioritized(const rp_item_t *items, const int *priorities, int n_items, const rp_config_t *cfg, rp_bin_solution_t *out) {
    return rp_pack_single_bin_weighted(items, NULL, priorities, n_items, cfg, out);
}

int rp_pack_single_bin_weighted(const rp_item_t *items, const double *weights, const int *priorities,
                                int n_items, const rp_config_t *cfg, rp_bin_solution_t *out) {
    return rp_pack_single_bin_traced(items, weights, priorities, n_items, cfg, out, NULL);
}

int rp_pack_single_bin_traced(const rp_item_t *items, const double *weights, const int *priorities,
                              int n_items, const rp_config_t *cfg, rp_bin_solution_t *out, rp_trace_cb trace) {
    return rp_pack_single_bin_diagnostics(items, weights, priorities, n_items, cfg, out, trace, 1);
}

int rp_pack_single_bin_diagnostics(const rp_item_t *items, const double *weights, const int *priorities,
                                   int n_items, const rp_config_t *cfg, rp_bin_solution_t *out,
                                   rp_trace_cb trace, int trace_attempts) {
    if (!out) return RP_ERR_INVALID_ARGS;
    memset(out, 0, sizeof(*out));
    if (!items || n_items <= 0 || !cfg || cfg->bin_w <= 0 || cfg->bin_h <= 0) { out->status = RP_ERR_INVALID_ARGS; return out->status; }
    if (cfg->gap_x < 0 || cfg->gap_y < 0 || !isfinite(cfg->area_exponent) || cfg->area_exponent < 0.0) { out->status = RP_ERR_INVALID_ARGS; return out->status; }
    double t0 = now_sec();
    solver_t base; memset(&base, 0, sizeof(base));
    base.cfg = *cfg;
    base.custom_weights = weights != NULL;
    base.p_is_one = !weights && cfg->area_exponent == 1.0;
    base.p_gt_one = !weights && cfg->area_exponent > 1.0;
    if (base.cfg.item_count_penalty < 0) base.cfg.item_count_penalty = 0;
    if (base.cfg.item_penalty_min_area < 0) base.cfg.item_penalty_min_area = 0;
    base.n = n_items;
    base.items = (witem_t *)xmalloc(sizeof(witem_t) * (size_t)n_items);
    int64_t bin_area = (int64_t)cfg->bin_w * cfg->bin_h;
    int64_t eligible_area = 0;
    int64_t eligible_priority = 0;
    int has_penalized_item = 0;
    double sum_weighted = 0;
    for (int i = 0; i < n_items; i++) {
        witem_t *w = &base.items[i];
        w->orig_index = i; w->w0 = items[i].w; w->h0 = items[i].h;
        w->can_rotate = (items[i].rotation_override == -1) ? cfg->allow_rotation : (items[i].rotation_override != 0);
        if (w->w0 <= 0 || w->h0 <= 0) { out->status = RP_ERR_INVALID_ARGS; free(base.items); return out->status; }
        w->area = (int64_t)w->w0 * w->h0;
        w->weighted_area = weights ? weights[i] : (cfg->area_exponent == 1.0) ? (double)w->area : (cfg->area_exponent == 2.0) ? (double)w->area * (double)w->area : pow((double)w->area, cfg->area_exponent);
        if (weights) {
            if (!isfinite(weights[i]) || weights[i] <= 0.0) { out->status = RP_ERR_INVALID_ARGS; free(base.items); return out->status; }
            w->dens = fmax(DBL_MIN, w->weighted_area / (double)w->area);
        } else {
            w->dens = (cfg->area_exponent == 1.0) ? 1.0 : pow((double)w->area, cfg->area_exponent - 1.0);
        }
        w->sig = -1;
        sum_weighted += w->weighted_area;
        if (!isfinite(sum_weighted)) { out->status = RP_ERR_INVALID_ARGS; free(base.items); return out->status; }
        w->n_orientations = 0;
        add_orientation(w, cfg, w->w0, w->h0, 0);
        if (w->can_rotate && w->w0 != w->h0) add_orientation(w, cfg, w->h0, w->w0, 1);
        if (w->n_orientations != 0) {
            if (eligible_area <= bin_area) eligible_area += w->area;
            if (w->area >= base.cfg.item_penalty_min_area) has_penalized_item = 1;
            w->priority = priorities && priorities[i] > 0 ? priorities[i] : 0;
            eligible_priority += w->priority;
        } else {
            w->priority = 0;
        }
    }
    qsort(base.items, n_items, sizeof(witem_t), cmp_area_desc);
    assign_signatures(&base);
    int64_t cap = eligible_area < bin_area ? eligible_area : bin_area;
    double deadline = (cfg->time_limit_sec > 0) ? (t0 + cfg->time_limit_sec) : (t0 + 1e15);
    int nt = cfg->num_threads > 0 ? cfg->num_threads : 1;
#ifndef _OPENMP
    nt = 1;
#endif
    shared_knap_t shared;
    shared.out_flat = (rect_t *)xmalloc(sizeof(rect_t) * (size_t)n_items);
    shared.out_placed = (int *)xcalloc((size_t)n_items, sizeof(int));
    shared.n = n_items; shared.bin_area = bin_area;
    shared.trace = trace; shared.trace_cutoffs = 0;
    shared.trace_attempts = trace && trace_attempts;
    // Every eligible item has positive area, so hitting their area sum certifies
    // that all are placed. For an unpenalized linear score the bin area also suffices.
    shared.proof_area = -1;
    shared.proof_priority = eligible_priority;
    if (base.cfg.item_count_penalty == 0 || !has_penalized_item) {
        if (base.p_is_one) shared.proof_area = cap;
        else if (eligible_area <= bin_area) shared.proof_area = eligible_area;
    }
    shared.item_penalty = base.cfg.item_count_penalty; shared.item_penalty_min_area = base.cfg.item_penalty_min_area;
    atomic_init(&shared.total_nodes, 0); atomic_init(&shared.proven, 0);
    atomic_init(&shared.exhausted_orders, 0);
    atomic_init(&shared.consensus_time, 0.0);
    shared.cb = cfg->on_progress; shared.cb_user_data = cfg->progress_user_data;
    shared.cb_min_interval = cfg->progress_min_interval_sec > 0 ? cfg->progress_min_interval_sec : 0.2;
    atomic_init(&shared.cb_last_time, 0.0);
    shared.start_time = t0; shared.orig_items = items;
#ifdef _OPENMP
    omp_init_lock(&shared.publish_lock);
#endif
    int64_t seed_value = 0, seed_priority = 0; double seed_score = 0.0; int seed_tag = RP_SRC_GREEDY;
    knap_greedy_seed(&base, shared.out_flat, shared.out_placed, &seed_value, &seed_score, &seed_priority);
    if (seed_priority == 0 && seed_score < 0) {
        memset(shared.out_placed, 0, (size_t)n_items * sizeof(*shared.out_placed));
        seed_value = 0; seed_score = 0;
    }
    if (seed_value != shared.proof_area || seed_priority != shared.proof_priority) {
        double now = now_sec();
        double budget = cfg->time_limit_sec > 0 ? cfg->time_limit_sec * RP_MAXRECTS_BUDGET_FRACTION : RP_MAXRECTS_MAX_SEC;
        double seed_deadline = fmin(deadline, now + fmin(budget, RP_MAXRECTS_MAX_SEC));
        if (now < seed_deadline) {
            // Give the original short-side rule first use of the shared budget.
            const maxrects_rule_t rules[] = { MR_BSSF, MR_BAF, MR_BLSF, MR_BL };
            rect_t *placements = (rect_t *)xmalloc(sizeof(*placements) * (size_t)n_items);
            for (size_t k = 0; k < sizeof(rules) / sizeof(*rules); k++) {
                if (now_sec() >= seed_deadline) break;
                if (knap_maxrects_seed(&base, seed_deadline, rules[k], placements, &shared,
                                       &seed_value, &seed_score, &seed_priority))
                    seed_tag = RP_SRC_MAXRECTS;
                if (seed_value == shared.proof_area && seed_priority == shared.proof_priority) break;
            }
            free(placements);
        }
    }
    atomic_init(&shared.best_score, seed_score);
    atomic_init(&shared.best_priority, seed_priority);
    shared.layout_value = seed_value; atomic_init(&shared.last_improve_time, t0); shared.stagnation_sec = RP_STAGNATION_SEC;
    shared.stagnation_factor = 0.0;
    shared.cur_stage = RP_STAGE_SEED; shared.src_stage = RP_STAGE_SEED;
    shared.src_tag = seed_tag; shared.src_time = now_sec() - t0;
    if (cfg->verbose) {
        char nb[32];
        rp_log("[rectpack]   seed (%s): t=%.3fs value=%lld\n", src_name(seed_tag, nb, sizeof nb),
               shared.src_time, (long long)seed_value);
    }
    knap_check_proof(&shared);
    int full_only = (base.cfg.disable_dominance_filter != 0);
    if (!atomic_load_explicit(&shared.proven, memory_order_relaxed)) {
        if (full_only) {
            shared.stagnation_sec = 0.0;
            shared.cur_stage = RP_STAGE_FULL;
            knap_run_orders(&base, deadline, &shared);
            RP_VLOG(cfg, "[rectpack]   full done: t=%.3fs value=%lld nodes=%lld\n", now_sec() - t0,
                    (long long)shared.layout_value, (long long)atomic_load_explicit(&shared.total_nodes, memory_order_relaxed));
        } else {
            double now = now_sec(); double budget = deadline - now;
            int try_complete_small_sheet = n_items <= RP_EXHAUST_CONSENSUS_MAX_N &&
                eligible_area <= bin_area && shared.proof_area == eligible_area;
            if (!try_complete_small_sheet && budget >= RP_PHASE1_MIN_BUDGET) {
                double slice = budget * RP_PHASE1_FRACTION;
                if (slice > RP_PHASE1_MAX_SEC) slice = RP_PHASE1_MAX_SEC;
                double sweep_end = now + slice;
                if (sweep_end > deadline) sweep_end = deadline;
                base.cfg.disable_dominance_filter = 0;
                shared.stagnation_sec = RP_HEUR_STAGNATION_SEC;
                shared.stagnation_factor = RP_HEUR_STAGNATION_FACTOR;
                shared.cur_stage = RP_STAGE_SWEEP;
                if (nt > 1) knap_run_orders(&base, sweep_end, &shared);
                else {
                    int primary_om = (base.cfg.area_exponent < 1.0) ? 1 : 0;
                    knap_run_primary(&base, sweep_end, &shared, primary_om);
                }
                shared.stagnation_factor = 0.0;
                RP_VLOG(cfg, "[rectpack]   sweep done: t=%.3fs value=%lld nodes=%lld\n", now_sec() - t0,
                        (long long)shared.layout_value, (long long)atomic_load_explicit(&shared.total_nodes, memory_order_relaxed));
            }
            if (!atomic_load_explicit(&shared.proven, memory_order_relaxed)) {
                double now2 = now_sec();
                if (now2 < deadline) {
                    base.cfg.disable_dominance_filter = 1;
                    shared.cur_stage = RP_STAGE_FULL;
                    double remaining = deadline - now2;
                    double stag = 0.25 * remaining;
                    if (stag < 1.0) stag = 1.0;
                    if (stag > RP_STAGNATION_SEC) stag = RP_STAGNATION_SEC;
                    // If all eligible items can fit by area, keep trying other orders
                    // until that layout is found or the caller's time budget runs out.
                    shared.stagnation_sec = try_complete_small_sheet ? 0.0 : stag;
                    // Leave small complete-fit cases and explicit exhaustive solves alone.
                    double reserve = !priorities && shared.item_penalty == 0 && eligible_area > bin_area &&
                        isfinite(cfg->time_limit_sec) && cfg->time_limit_sec >= 1.0
                        ? fmin(RP_LNS_RESERVE_MAX_SEC, remaining * RP_LNS_RESERVE_FRACTION) : 0.0;
                    knap_run_orders(&base, deadline - reserve, &shared);
                    RP_VLOG(cfg, "[rectpack]   full done: t=%.3fs value=%lld nodes=%lld\n", now_sec() - t0,
                            (long long)shared.layout_value, (long long)atomic_load_explicit(&shared.total_nodes, memory_order_relaxed));
                    if (reserve > 0.0) {
                        shared.cur_stage = RP_STAGE_LNS;
                        knap_run_lns(&base, fmin(deadline, now_sec() + reserve), &shared);
                        RP_VLOG(cfg, "[rectpack]   lns done: t=%.3fs value=%lld nodes=%lld\n", now_sec() - t0,
                                (long long)shared.layout_value, (long long)atomic_load_explicit(&shared.total_nodes, memory_order_relaxed));
                    }
                }
            }
        }
        if (!atomic_load_explicit(&shared.proven, memory_order_relaxed)) {
            knap_greedy_repair(&base, &shared);
            RP_VLOG(cfg, "[rectpack]   repair done: t=%.3fs value=%lld\n", now_sec() - t0, (long long)shared.layout_value);
        }
    }
#ifdef _OPENMP
    omp_destroy_lock(&shared.publish_lock);
#endif
    int64_t achieved = shared.layout_value;
    out->status = RP_OK; out->n_items = n_items; out->covered_area = achieved; out->bin_area = bin_area;
    out->optimal = atomic_load_explicit(&shared.proven, memory_order_relaxed);
    out->solve_time_sec = now_sec() - t0;
    out->nodes_explored = atomic_load_explicit(&shared.total_nodes, memory_order_relaxed);
    out->threads_used = nt;
    if (trace) {
        trace_cutoffs(&shared, out->solve_time_sec);
        rp_trace_t record = { .kind = 1, .stage = shared.src_stage, .source = shared.src_tag,
            .stop = out->optimal ? 3 : now_sec() >= deadline ? 1 :
                knap_should_stop(&shared) ? 4 : knap_stagnated(&shared, now_sec()) ? 5 : 0,
            .nodes = out->nodes_explored, .priority = atomic_load_explicit(&shared.best_priority, memory_order_relaxed),
            .area = achieved, .score = atomic_load_explicit(&shared.best_score, memory_order_relaxed),
            .end_sec = out->solve_time_sec, .best_sec = shared.src_time };
        trace(&record);
    }
    out->items = (rp_bin_item_result_t *)malloc(sizeof(rp_bin_item_result_t) * (size_t)n_items);
    if (!out->items) {
        out->status = RP_ERR_OUT_OF_MEMORY; out->n_items = 0;
        free(base.items); free(shared.out_flat); free(shared.out_placed);
        return out->status;
    }
    for (int idx = 0; idx < n_items; idx++) {
        rp_bin_item_result_t *r = &out->items[idx];
        r->item_id = items[idx].id; r->placed = shared.out_placed[idx];
        if (r->placed) {
            rect_t *rc = &shared.out_flat[idx];
            r->x = rc->x; r->y = rc->y; r->w = rc->w - cfg->gap_x; r->h = rc->h - cfg->gap_y; r->rotated = rc->rotated;
        } else { r->x = r->y = r->w = r->h = 0; r->rotated = 0; }
    }
    if (cfg->verbose) {
        char nb[32];
        double nps = out->solve_time_sec > 0 ? (double)out->nodes_explored / out->solve_time_sec : 0.0;
        rp_log("[rectpack] single-bin: n=%d covered_area=%lld/%lld cap=%lld optimal=%d nodes=%lld (%.0f nodes/s) time=%.3fs threads=%d\n",
               n_items, (long long)achieved, (long long)bin_area, (long long)cap, out->optimal,
               (long long)out->nodes_explored, nps, out->solve_time_sec, out->threads_used);
        rp_log("[rectpack]   best layout: %s, stage=%s, found at %.3fs\n",
               src_name(shared.src_tag, nb, sizeof nb), stage_name(shared.src_stage), shared.src_time);
    }
    free(base.items); free(shared.out_flat); free(shared.out_placed);
    return RP_OK;
}

void rp_free_bin_solution(rp_bin_solution_t *sol) {
    if (!sol) return;
    free(sol->items); sol->items = NULL; sol->n_items = 0;
}
