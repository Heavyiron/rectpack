#include "rectpack.h"
#include <stdio.h>

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "line %d: %s\n", __LINE__, #expr); return 1; \
} } while (0)

int main(void) {
    rp_config_t cfg;
    rp_bin_solution_t out;
    rp_config_default(&cfg, 10, 10);
    cfg.time_limit_sec = 1.0;
    rp_item_t items[] = {{11, 10, 10, 0}, {12, 8, 8, 0}};
    const int priorities[] = {0, 1};
    const double weights[] = {1, 2};
    CHECK(rp_pack_single_bin(items, 2, &cfg, &out) == RP_OK);
    CHECK(out.n_items == 2 && out.items[0].item_id == 11);
    CHECK(out.items[0].placed && !out.items[1].placed && out.covered_area == 100);
    rp_free_bin_solution(&out);
    CHECK(!out.items && out.n_items == 0);

    CHECK(rp_pack_single_bin_prioritized(items, priorities, 2, &cfg, &out) == RP_OK);
    CHECK(!out.items[0].placed && out.items[1].placed && out.covered_area == 64);
    rp_free_bin_solution(&out);
    CHECK(rp_pack_single_bin_weighted(items, weights, NULL, 2, &cfg, &out) == RP_OK);
    CHECK(!out.items[0].placed && out.items[1].placed);
    rp_free_bin_solution(&out);
    const double invalid[] = {1, 0};
    CHECK(rp_pack_single_bin_weighted(items, invalid, NULL, 2, &cfg, &out) == RP_ERR_INVALID_ARGS);
    rp_free_bin_solution(&out);
    return 0;
}
