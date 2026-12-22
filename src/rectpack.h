#ifndef RECTPACK_H
#define RECTPACK_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    RP_OK = 0,
    RP_ERR_INVALID_ARGS = -1,
    RP_ERR_OUT_OF_MEMORY = -2
} rp_status_t;

typedef struct {
    int id;
    int w;
    int h;
    int rotation_override; /* -1: use cfg.allow_rotation, 0: forbid, 1: allow */
} rp_item_t;

typedef struct {
    int item_id;
    int placed;
    int x, y, w, h;
    int rotated;
} rp_bin_item_result_t;

typedef struct {
    rp_status_t status;
    int n_items;
    rp_bin_item_result_t *items;
    int64_t covered_area;
    int64_t bin_area;
    int optimal; /* nonzero only if the objective and coverage-area tie-break are certified */
    double solve_time_sec;
    int64_t nodes_explored;
    int threads_used;
} rp_bin_solution_t;

/* Called synchronously from solver threads with the best objective layout so far.
 * Calls within one solve are serialized in elapsed-time order; independent solves
 * may call concurrently. Items are in input order and valid only during the call.
 * Keep the callback short: it runs under the solve's publication lock. */
typedef void (*rp_progress_cb)(void *user_data, int n_items, const rp_bin_item_result_t *items, int64_t current_value, int64_t bin_area, double elapsed_sec);

/* Keep the ctypes binding in sync. sizeof(rp_config_t) is 96 on x86-64. */
typedef struct {
    int bin_w;
    int bin_h;
    int allow_rotation;
    int gap_x;  /* extra spacing reserved along the X axis for every placed item, independent of rotation */
    int gap_y;  /* extra spacing reserved along the Y axis for every placed item, independent of rotation */
    double time_limit_sec;
    int num_threads;
    int verbose;

    rp_progress_cb on_progress;
    void *progress_user_data;
    double progress_min_interval_sec;

    int64_t item_count_penalty;
    int64_t item_penalty_min_area;
    int disable_dominance_filter;
    double area_exponent;
} rp_config_t;

void rp_config_default(rp_config_t *cfg, int bin_w, int bin_h);

int rp_pack_single_bin(const rp_item_t *items, int n_items, const rp_config_t *cfg, rp_bin_solution_t *out);
/* Maximize the sum of nonnegative priorities before the normal packing objective. */
int rp_pack_single_bin_prioritized(const rp_item_t *items, const int *priorities, int n_items, const rp_config_t *cfg, rp_bin_solution_t *out);
/* Weights are positive finite item values in input order, not multipliers. */
int rp_pack_single_bin_weighted(const rp_item_t *items, const double *weights, const int *priorities,
                                int n_items, const rp_config_t *cfg, rp_bin_solution_t *out);
/* kind: 0=attempt, 1=final, 2=incumbent at cutoff. Stage/source match verbose output.
 * stop: 0=completed, 1=deadline, 2=node limit, 3=proof, 4=consensus, 5=stagnation, 6=no LNS candidates.
 * The callback must be thread-safe; the record is valid only during the call. */
typedef struct {
    int kind, stage, source, stop, truncated, worker;
    int64_t nodes, priority, area;
    double score, start_sec, end_sec, best_sec;
} rp_trace_t;
typedef void (*rp_trace_cb)(const rp_trace_t *record);
int rp_pack_single_bin_traced(const rp_item_t *items, const double *weights, const int *priorities,
                              int n_items, const rp_config_t *cfg, rp_bin_solution_t *out, rp_trace_cb trace);
/* Also emits kind=3 and kind=4: the incumbent immediately before and after LNS. */
int rp_pack_single_bin_diagnostics(const rp_item_t *items, const double *weights, const int *priorities,
                                   int n_items, const rp_config_t *cfg, rp_bin_solution_t *out,
                                   rp_trace_cb trace, int trace_attempts);
void rp_free_bin_solution(rp_bin_solution_t *sol);

#ifdef __cplusplus
}
#endif

#endif /* RECTPACK_H */
