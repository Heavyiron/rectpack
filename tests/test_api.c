#include "rectpack.h"
#include <stdio.h>

#define CHECK(expr) do { if (!(expr)) { \
    fprintf(stderr, "line %d: %s\n", __LINE__, #expr); return 1; \
} } while (0)

static int check_seed(rp_item_t *items, int n, int scale) {
    rp_config_t cfg;
    rp_bin_solution_t out;
    rp_config_default(&cfg, 26 * scale, 21 * scale);
    cfg.gap_x = scale;
    cfg.gap_y = 2 * scale;
    cfg.time_limit_sec = 2.0;
    int64_t area = 0;
    for (int i = 0; i < n; i++) {
        items[i].w *= scale;
        items[i].h *= scale;
        area += (int64_t)items[i].w * items[i].h;
    }
    CHECK(rp_pack_single_bin(items, n, &cfg, &out) == RP_OK);
    CHECK(out.optimal && out.nodes_explored == 0);
    CHECK(out.n_items == n && out.covered_area == area);
    for (int i = 0; i < n; i++) {
        rp_bin_item_result_t a = out.items[i];
        CHECK(a.placed && a.item_id == items[i].id);
        CHECK(!a.rotated || items[i].rotation_override == 1);
        CHECK(a.w == (a.rotated ? items[i].h : items[i].w));
        CHECK(a.h == (a.rotated ? items[i].w : items[i].h));
        CHECK(a.x >= 0 && a.x + a.w <= cfg.bin_w - cfg.gap_x);
        CHECK(a.y >= 0 && a.y + a.h <= cfg.bin_h - cfg.gap_y);
        for (int j = 0; j < i; j++) {
            rp_bin_item_result_t b = out.items[j];
            CHECK(a.x + a.w + cfg.gap_x <= b.x || b.x + b.w + cfg.gap_x <= a.x ||
                  a.y + a.h + cfg.gap_y <= b.y || b.y + b.h + cfg.gap_y <= a.y);
        }
    }
    rp_free_bin_solution(&out);
    return 0;
}

static int test_maxrects_seeds(void) {
    // Each case first fits completely at the indicated rule in the seed order.
    rp_item_t bssf[] = {{1,11,11,1}, {2,2,11,0}, {3,5,2,0}, {4,10,6,1}, {5,11,3,1}, {6,3,10,0}};
    rp_item_t baf[]  = {{1,11,4,0}, {2,13,5,0}, {3,4,4,0}, {4,10,8,1}, {5,4,6,1}, {6,10,8,1}};
    rp_item_t blsf[] = {{1,9,9,1}, {2,9,11,0}, {3,3,11,1}, {4,3,11,0}};
    rp_item_t bl[]   = {{1,10,2,0}, {2,9,11,1}, {3,8,5,0}, {4,3,3,0}, {5,7,12,0}, {6,9,5,1}};
    CHECK(check_seed(bssf, 6, 1) == 0);
    CHECK(check_seed(baf, 6, 10000) == 0); // Free areas exceed 32 bits.
    CHECK(check_seed(blsf, 4, 1) == 0);
    CHECK(check_seed(bl, 6, 1) == 0);
    return 0;
}

int main(void) {
    CHECK(test_maxrects_seeds() == 0);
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
