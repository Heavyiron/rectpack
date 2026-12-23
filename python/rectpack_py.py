import ctypes
import os
import warnings
from dataclasses import dataclass, field
from typing import List, Optional, Tuple

__all__ = [
    "Item",
    "BinPlacement",
    "BinResult",
    "RectPackError",
    "RectPack",
    "suggest_penalty_mm2",
    "auto_filler_threshold_mm2",
    "auto_tune_prefer_fewer_items",
]


class _RpItem(ctypes.Structure):
    _fields_ = [
        ("id", ctypes.c_int32),
        ("w", ctypes.c_int32),
        ("h", ctypes.c_int32),
        ("rotation_override", ctypes.c_int32),
    ]


class _RpBinItemResult(ctypes.Structure):
    _fields_ = [
        ("item_id", ctypes.c_int32),
        ("placed", ctypes.c_int32),
        ("x", ctypes.c_int32),
        ("y", ctypes.c_int32),
        ("w", ctypes.c_int32),
        ("h", ctypes.c_int32),
        ("rotated", ctypes.c_int32),
    ]


_RP_PROGRESS_CB = ctypes.CFUNCTYPE(
    None,
    ctypes.c_void_p,
    ctypes.c_int32,
    ctypes.POINTER(_RpBinItemResult),
    ctypes.c_int64,
    ctypes.c_int64,
    ctypes.c_double,
)


class _RpConfig(ctypes.Structure):
    _fields_ = [
        ("bin_w", ctypes.c_int32),
        ("bin_h", ctypes.c_int32),
        ("allow_rotation", ctypes.c_int32),
        ("gap_x", ctypes.c_int32),
        ("gap_y", ctypes.c_int32),
        ("time_limit_sec", ctypes.c_double),
        ("num_threads", ctypes.c_int32),
        ("verbose", ctypes.c_int32),
        ("on_progress", _RP_PROGRESS_CB),
        ("progress_user_data", ctypes.c_void_p),
        ("progress_min_interval_sec", ctypes.c_double),
        ("item_count_penalty", ctypes.c_int64),
        ("item_penalty_min_area", ctypes.c_int64),
        ("disable_dominance_filter", ctypes.c_int32),
        ("area_exponent", ctypes.c_double),
    ]


class _RpBinSolution(ctypes.Structure):
    _fields_ = [
        ("status", ctypes.c_int32),
        ("n_items", ctypes.c_int32),
        ("items", ctypes.POINTER(_RpBinItemResult)),
        ("covered_area", ctypes.c_int64),
        ("bin_area", ctypes.c_int64),
        ("optimal", ctypes.c_int32),
        ("solve_time_sec", ctypes.c_double),
        ("nodes_explored", ctypes.c_int64),
        ("threads_used", ctypes.c_int32),
    ]


RP_OK = 0
RP_ERR_INVALID_ARGS = -1
RP_ERR_OUT_OF_MEMORY = -2
_STATUS_NAMES = {
    RP_OK: "OK",
    RP_ERR_INVALID_ARGS: "INVALID_ARGS",
    RP_ERR_OUT_OF_MEMORY: "OUT_OF_MEMORY",
}


@dataclass
class Item:
    id: int
    w: float
    h: float
    allow_rotation: Optional[bool] = None
    # Note: w/h are the item's raw physical dimensions. Do NOT pre-pad these
    # with gap spacing yourself - pass gap_x/gap_y to pack_single_bin()
    # instead, so the solver can apply the gap correctly per-axis even when
    # rotation is allowed and gap_x != gap_y.

    def __iter__(self):
        yield self.id
        yield self.w
        yield self.h
        yield self.allow_rotation


@dataclass
class BinPlacement:
    item_id: int
    x: float
    y: float
    w: float
    h: float
    rotated: bool


@dataclass
class BinResult:
    status: int
    covered_area: float
    bin_area: float
    optimal: bool
    solve_time_sec: float
    nodes_explored: int
    threads_used: int
    placed: List[BinPlacement] = field(default_factory=list)
    leftover_ids: List[int] = field(default_factory=list)

    @property
    def coverage_pct(self) -> float:
        return 100.0 * self.covered_area / self.bin_area if self.bin_area else 0.0


class RectPackError(Exception):
    pass


def suggest_penalty_mm2(items: List[Item], filler_max_area_mm2: float = 0.0, k: float = 0.15) -> float:
    areas = [it.w * it.h for it in items if it.w * it.h >= filler_max_area_mm2]
    if len(areas) < 2:
        return 0.0
    return k * (max(areas) - min(areas))


def auto_filler_threshold_mm2(items: List[Item], min_gap_ratio: float = 1.5) -> float:
    areas = sorted(it.w * it.h for it in items)
    if len(areas) < 2:
        return 0.0
    best_ratio = 1.0
    best_boundary = 0.0
    for i in range(len(areas) - 1):
        if areas[i] <= 0:
            continue
        ratio = areas[i + 1] / areas[i]
        if ratio > best_ratio:
            best_ratio = ratio
            best_boundary = (areas[i] * areas[i + 1]) ** 0.5
    if best_ratio < min_gap_ratio:
        return 0.0
    return best_boundary


def auto_tune_prefer_fewer_items(
    items: List[Item], k: float = 0.15, min_gap_ratio: float = 1.5
) -> Tuple[float, float]:
    filler = auto_filler_threshold_mm2(items, min_gap_ratio=min_gap_ratio)
    penalty = suggest_penalty_mm2(items, filler_max_area_mm2=filler, k=k)
    return filler, penalty


class RectPack:
    def __init__(self, lib_path: Optional[str] = None):
        if lib_path is None:
            name = "rectpack.dll" if os.name == "nt" else "librectpack.so"
            lib_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), name)
        if not os.path.isfile(lib_path):
            raise FileNotFoundError(f"Shared library not found: {lib_path}")
        self._lib = ctypes.CDLL(lib_path)

        self._lib.rp_config_default.argtypes = [ctypes.POINTER(_RpConfig), ctypes.c_int, ctypes.c_int]
        self._lib.rp_config_default.restype = None

        self._lib.rp_pack_single_bin.argtypes = [
            ctypes.POINTER(_RpItem),
            ctypes.c_int,
            ctypes.POINTER(_RpConfig),
            ctypes.POINTER(_RpBinSolution),
        ]
        self._lib.rp_pack_single_bin.restype = ctypes.c_int

        self._lib.rp_free_bin_solution.argtypes = [ctypes.POINTER(_RpBinSolution)]
        self._lib.rp_free_bin_solution.restype = None

        expected = {
            "_RpItem": 16,
            "_RpConfig": 96,
            "_RpBinItemResult": 28,
            "_RpBinSolution": 64,
        }
        actual = {
            "_RpItem": ctypes.sizeof(_RpItem),
            "_RpConfig": ctypes.sizeof(_RpConfig),
            "_RpBinItemResult": ctypes.sizeof(_RpBinItemResult),
            "_RpBinSolution": ctypes.sizeof(_RpBinSolution),
        }
        if actual != expected:
            raise RectPackError(
                f"ABI mismatch, expected {expected}, got {actual}. "
                f"Did rectpack.h change? Update rectpack_py.py to match."
            )

    def pack_single_bin(
        self,
        items: List[Item],
        bin_w: float,
        bin_h: float,
        allow_rotation: bool = True,
        time_limit_sec: float = 15.0,
        scale: int = 100,
        num_threads: int = 4,
        verbose: bool = False,
        on_progress=None,
        progress_min_interval_sec: float = 0.1,
        prefer_fewer_items_penalty_mm2: float = 0.0,
        filler_max_area_mm2: float = 0.0,
        auto_prefer_fewer_items: bool = False,
        area_exponent: float = 1.2,
        gap_x: float = 0.0,
        gap_y: float = 0.0,
    ) -> BinResult:
        if auto_prefer_fewer_items and items:
            filler_max_area_mm2, prefer_fewer_items_penalty_mm2 = auto_tune_prefer_fewer_items(items)

        if not items:
            return BinResult(
                status=RP_OK,
                covered_area=0,
                bin_area=(bin_w + gap_x) * (bin_h + gap_y),
                optimal=True,
                solve_time_sec=0.0,
                nodes_explored=0,
                threads_used=1,
            )

        cfg = _RpConfig()
        # bin is expanded by one gap unit on each axis so a trailing item's
        # gap padding can overhang past the usable sheet edge without eating
        # into the usable area itself.
        self._lib.rp_config_default(
            ctypes.byref(cfg),
            int(round((bin_w + gap_x) * scale)),
            int(round((bin_h + gap_y) * scale)),
        )
        cfg.allow_rotation = 1 if allow_rotation else 0
        cfg.gap_x = int(round(gap_x * scale))
        cfg.gap_y = int(round(gap_y * scale))
        cfg.time_limit_sec = float(time_limit_sec)
        cfg.num_threads = num_threads
        cfg.verbose = 1 if verbose else 0
        cfg.progress_min_interval_sec = float(progress_min_interval_sec)
        cfg.item_count_penalty = int(round(prefer_fewer_items_penalty_mm2 * scale * scale))
        cfg.item_penalty_min_area = int(round(filler_max_area_mm2 * scale * scale))
        cfg.area_exponent = float(area_exponent)

        _cb_holder = [None]
        if on_progress is not None:
            def _trampoline(user_data, n_items, c_items_ptr, covered_area, bin_area, elapsed_sec):
                placed = []
                for i in range(n_items):
                    it = c_items_ptr[i]
                    if it.placed:
                        placed.append(
                            BinPlacement(
                                item_id=it.item_id,
                                x=it.x / scale,
                                y=it.y / scale,
                                w=it.w / scale,
                                h=it.h / scale,
                                rotated=bool(it.rotated),
                            )
                        )
                coverage_pct = 100.0 * covered_area / bin_area if bin_area else 0.0
                on_progress(placed, coverage_pct, elapsed_sec)

            _cb_holder[0] = _RP_PROGRESS_CB(_trampoline)
            cfg.on_progress = _cb_holder[0]

        c_items = (_RpItem * len(items))()
        for i, it in enumerate(items):
            c_items[i].id = it.id
            c_items[i].w = int(round(it.w * scale))
            c_items[i].h = int(round(it.h * scale))
            c_items[i].rotation_override = -1 if it.allow_rotation is None else (1 if it.allow_rotation else 0)

        sol = _RpBinSolution()
        status = self._lib.rp_pack_single_bin(c_items, len(items), ctypes.byref(cfg), ctypes.byref(sol))
        del _cb_holder

        try:
            if status != RP_OK:
                raise RectPackError(f"rp_pack_single_bin failed: {_STATUS_NAMES.get(status, status)}")

            placed, leftover = [], []
            for i in range(sol.n_items):
                it = sol.items[i]
                if it.placed:
                    placed.append(
                        BinPlacement(
                            item_id=it.item_id,
                            x=it.x / scale,
                            y=it.y / scale,
                            w=it.w / scale,
                            h=it.h / scale,
                            rotated=bool(it.rotated),
                        )
                    )
                else:
                    leftover.append(it.item_id)

            return BinResult(
                status=sol.status,
                covered_area=sol.covered_area / (scale * scale),
                bin_area=sol.bin_area / (scale * scale),
                optimal=bool(sol.optimal),
                solve_time_sec=sol.solve_time_sec,
                nodes_explored=sol.nodes_explored,
                threads_used=sol.threads_used,
                placed=placed,
                leftover_ids=leftover,
            )
        finally:
            self._lib.rp_free_bin_solution(ctypes.byref(sol))

    def pack_sheets_greedy(
        self,
        items: List[Item],
        bin_w: float,
        bin_h: float,
        allow_rotation: bool = True,
        time_limit_per_sheet_sec: float = 15.0,
        max_sheets: Optional[int] = None,
        scale: int = 100,
        num_threads: int = 4,
        verbose: bool = False,
        on_sheet_done=None,
        on_progress=None,
        progress_min_interval_sec: float = 0.1,
        prefer_fewer_items_penalty_mm2: float = 0.0,
        filler_max_area_mm2: float = 0.0,
        auto_prefer_fewer_items: bool = False,
        area_exponent: float = 1.2,
        gap_x: float = 0.0,
        gap_y: float = 0.0,
    ) -> List[BinResult]:
        """Pack successive nonempty sheets, with no fixed sheet limit by default.

        Warn if any input item remains unplaced (including an explicit sheet
        limit or an empty solve). Results and sheet callbacks only describe
        sheets containing at least one placement.
        """
        if auto_prefer_fewer_items and items:
            filler_max_area_mm2, prefer_fewer_items_penalty_mm2 = auto_tune_prefer_fewer_items(items)
            auto_prefer_fewer_items = False

        remaining = list(items)
        if max_sheets is None:
            max_sheets = len(remaining)
        skipped_ids: List[int] = []
        results: List[BinResult] = []
        sheet_idx = 0
        while remaining and sheet_idx < max_sheets:
            res = self.pack_single_bin(
                remaining,
                bin_w,
                bin_h,
                allow_rotation=allow_rotation,
                time_limit_sec=time_limit_per_sheet_sec,
                scale=scale,
                num_threads=num_threads,
                verbose=verbose,
                on_progress=on_progress,
                progress_min_interval_sec=progress_min_interval_sec,
                prefer_fewer_items_penalty_mm2=prefer_fewer_items_penalty_mm2,
                filler_max_area_mm2=filler_max_area_mm2,
                auto_prefer_fewer_items=auto_prefer_fewer_items,
                area_exponent=area_exponent,
                gap_x=gap_x,
                gap_y=gap_y,
            )
            if not res.placed:
                biggest = max(remaining, key=lambda it: it.w * it.h)
                skipped_ids.append(biggest.id)
                remaining.remove(biggest)
                continue

            results.append(res)
            if on_sheet_done:
                on_sheet_done(sheet_idx, res)
            placed_ids = {p.item_id for p in res.placed}
            remaining = [it for it in remaining if it.id not in placed_ids]
            sheet_idx += 1

        unplaced_ids = skipped_ids + [it.id for it in remaining]
        if unplaced_ids:
            sample = ", ".join(str(item_id) for item_id in unplaced_ids[:10])
            suffix = ", ..." if len(unplaced_ids) > 10 else ""
            reasons = []
            if skipped_ids:
                reasons.append(f"{len(skipped_ids)} after empty solves")
            if remaining:
                reasons.append(f"{len(remaining)} at the sheet limit")
            warnings.warn(
                f"pack_sheets_greedy left {len(unplaced_ids)} item(s) unplaced "
                f"({'; '.join(reasons)}; IDs: {sample}{suffix})",
                RuntimeWarning,
                stacklevel=2,
            )
        return results

