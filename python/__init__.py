"""Pack 2D rectangles using the bundled native solver."""

from .rectpack_py import (
    BinPlacement,
    BinResult,
    Item,
    RectPack,
    RectPackError,
    auto_filler_threshold_mm2,
    auto_tune_prefer_fewer_items,
    suggest_penalty_mm2,
)
from .rectpack_py import __all__
