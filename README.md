# rectpack-native

Pack rectangles on a fixed-size sheet with a C11 solver and a Python
`ctypes` binding. The solver chooses a subset when the whole job does
not fit. Each result includes coordinates, orientations and the IDs
of the remaining items.

[Download v1.0.1](https://github.com/Heavyiron/rectpack/releases/tag/v1.0.1)
· [C API](https://github.com/Heavyiron/rectpack/blob/v1.0.0/src/rectpack.h)
· [Python binding](https://github.com/Heavyiron/rectpack/blob/main/python/rectpack_py.py)

## Try it in Python

Install the wheel for 64-bit Python 3.9 or later on Windows x64
(x86-64-v2 CPU) or Linux x86-64 with glibc. The wheel includes the native
solver and its OpenMP runtime. No compiler is needed.

~~~sh
python -m pip install rectpack-native
~~~

The import name is `rectpack_native`. It can coexist with the separate
[`rectpack` project](https://pypi.org/project/rectpack/), which has a different API.

~~~python
from rectpack_native import Item, RectPack

solver = RectPack()
result = solver.pack_single_bin(
    [Item(1, 60, 40), Item(2, 40, 30), Item(3, 10, 40)],
    bin_w=102, bin_h=40, gap_x=1, gap_y=1,
    allow_rotation=True, area_exponent=1.0, time_limit_sec=0.25,
)
for part in result.placed:
    print(part.item_id, part.x, part.y, part.w, part.h, part.rotated)
print("Remaining IDs", result.leftover_ids)
~~~

All three parts fit in a single row when the second part rotates.
The widths are 60, 30 and 10, with two gaps of 1. Their order can vary.

For the standalone ZIP on GitHub, extract the archive and use
`from rectpack_py import Item, RectPack` with an explicit path, for example
`RectPack(r"C:\tools\rectpack.dll")` or `RectPack("/opt/rectpack/librectpack.so")`.

## Choosing a layout

- Give every item a unique integer ID. Pass raw sizes in one consistent
  unit. Python rounds sizes to a grid with `scale=100` by default.
  Keep scaled sizes, IDs and padded sheet dimensions in the signed
  32-bit range. Choose a scale that represents the required precision.
- Use `Item(4, 35, 18, allow_rotation=False)` for a fixed orientation.
  An item can override the global rotation setting. The X and Y gaps
  stay on the sheet axes when a part turns.
- For maximum covered area use `area_exponent=1.0`. The Python default
  of 1.2 favors large parts. The C API also accepts priorities and
  explicit positive weights. Priority is compared first.
- The solver combines a MaxRects seed, branch-and-bound search,
  randomized restarts and local improvements. Set a positive time
  budget to limit search. The limit is approximate. Use `optimal` to
  tell whether the result was certified. A feasible result can be
  useful even when there is no proof.
- `pack_sheets_greedy` repeats single-sheet packing. It does not minimize
  the number of sheets globally. There is no fixed sheet limit by default
  (`max_sheets=None`); pass an explicit limit if needed. Empty attempts are
  omitted from results and sheet callbacks. After an empty attempt, the
  helper skips the largest remaining item and retries. A `RuntimeWarning`
  reports any unplaced items, including those left at an explicit limit.
  Check all returned placement IDs against the original job.
  The solver does not enforce guillotine cuts.

### MaxRects in the current source

If the greedy layout fails to prove optimality, the solver tries Best
Short Side Fit, Best Area Fit, Best Long Side Fit and Bottom Left in that
order. All four starts share 2% of the time limit, capped at 10 ms
(10 ms for an unlimited solve). Each start can improve the incumbent by
priority, then score, then covered area. A proof ends the search immediately.
The v1.0.0 binaries used only Best Short Side Fit for this step;
v1.0.1 includes all four starts.

## C API

The C API uses integer coordinates. Reserve the gap once on each sheet
axis, as the Python binding does internally. The following example
uses the same 102 × 40 usable sheet and gaps as above.

~~~c
#include "rectpack.h"
#include <stdio.h>

int main(void) {
    rp_item_t parts[] = {{1, 60, 40, -1}, {2, 40, 30, -1}, {3, 10, 40, -1}};
    rp_config_t cfg;
    rp_config_default(&cfg, 102 + 1, 40 + 1);
    cfg.gap_x = cfg.gap_y = 1;
    cfg.time_limit_sec = 0.25;
    rp_bin_solution_t result;
    int status = rp_pack_single_bin(parts, 3, &cfg, &result);
    if (status == RP_OK) {
        for (int i = 0; i < result.n_items; ++i) {
            const rp_bin_item_result_t *p = &result.items[i];
            if (p->placed) printf("%d at %d,%d\n", p->item_id, p->x, p->y);
        }
    }
    rp_free_bin_solution(&result);
    return status == RP_OK ? 0 : 1;
}
~~~

The placement array follows input order. Release it once with
`rp_free_bin_solution`. A progress callback can run on a worker thread.
Copy any placement data you need before returning. The result's
`bin_area` includes the extra gap allowance. For physical utilization
divide `covered_area` by the usable sheet area.

Validate input sizes and bound the worker count in a long-running
service. Some internal allocations abort the process on exhaustion.
The time budget does not limit memory usage.

## Build and test

Use CMake 3.16 or later and GCC. OpenMP is enabled by default.
For a serial build add `-DRECTPACK_USE_OPENMP=OFF`.

~~~sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
(cd build && ctest --output-on-failure)
~~~

On Linux the result is `build/librectpack.so`. Python tests run when
CMake finds an interpreter. For the prebuilt Linux x86-64 library,
use glibc 2.29 or later and the GNU OpenMP runtime (`libgomp.so.1`).

Cross-compile the Windows x64 DLL with MinGW-w64 on Linux or WSL.

~~~sh
cmake -S . -B build-win -DCMAKE_SYSTEM_NAME=Windows \
  -DCMAKE_C_COMPILER=x86_64-w64-mingw32-gcc -DCMAKE_BUILD_TYPE=Release
cmake --build build-win --parallel
~~~

Run `build-win/test_rectpack.exe` and
`python tests/test_bindings.py build-win/rectpack.dll` on Windows.
The DLL targets x86-64-v2 and includes its OpenMP runtime.

### Package a Python wheel

Use Python 3.11 or later to build in a clean checkout. The staging
script verifies the archive against the SHA-256 digest recorded in
`.github/pypi-release.json`. To use a downloaded archive, pass the
directory containing it as the script's argument.

~~~sh
python -m pip install build
python tools/stage_native.py
python -m build --wheel
~~~

The Linux release job also runs `auditwheel repair` to bundle the GNU
OpenMP runtime. After installing a wheel, run
`python -I tests/test_bindings.py --installed` to test the installed copy.

## Acknowledgments

Thanks to [Ramcharan](https://github.com/p-ramcharan-dev), author of
[fastrectpack](https://github.com/p-ramcharan-dev/fastrectpack/blob/f474cb04e7b2c1175f6be07e819c53fa0cdb6f9a/src/fastrectpack/_native.cpp).
His implementation of Jukka Jylänki's MaxRects algorithm inspired two
changes in our C solver. We skip comparisons between unchanged free
rectangles during pruning and try several placement rules for the initial
layout.

## License

rectpack is released under the [MIT License](https://github.com/Heavyiron/rectpack/blob/main/LICENSE).
The wheels and Windows ZIP include third-party notices in `notices/`.
