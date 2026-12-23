import sys
import unittest
from itertools import combinations
from pathlib import Path

if __name__ == "__main__" and sys.argv[1:2] == ["--installed"]:
    from rectpack_native import Item, RectPack, RectPackError
else:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
    from rectpack_py import Item, RectPack, RectPackError


class PackingTests(unittest.TestCase):
    def pack(self, items, width=10, height=5, rotate=False, gx=1, gy=1):
        return self.rp.pack_single_bin(
            items, width, height, allow_rotation=rotate, gap_x=gx, gap_y=gy,
            scale=100, num_threads=1, time_limit_sec=0.25, area_exponent=1.0,
        )

    def test_gap_between_items_only(self):
        items = [Item(1, 5, 3), Item(2, 5, 3)]
        result = self.pack(items)
        self.assertEqual(len(result.placed), 1)
        self.assertCountEqual([result.placed[0].item_id, *result.leftover_ids], [1, 2])
        a, b = sorted(self.pack(items, width=11).placed, key=lambda p: p.x)
        self.assertAlmostEqual(b.x - a.x - a.w, 1)
        self.assertAlmostEqual(b.x + b.w, 11)

    def test_rotation_and_override(self):
        self.assertEqual(self.pack([Item(1, 2, 6)]).leftover_ids, [1])
        for item, rotate in [(Item(1, 2, 6), True), (Item(1, 2, 6, True), False)]:
            p, = self.pack([item], rotate=rotate).placed
            self.assertTrue(p.rotated)
            self.assertEqual((p.w, p.h), (6, 2))
        self.assertFalse(self.pack([Item(1, 2, 6, False)], rotate=True).placed)

    def test_fractional_dimensions(self):
        items = [Item(i, 3.25, 2.5) for i in range(4)]
        result = self.pack(items, 7, 6, gx=0.5, gy=1)
        self.assertEqual(len(result.placed), 4)
        for a, b in combinations(result.placed, 2):
            self.assertTrue(abs(a.x - b.x) >= 3.75 or abs(a.y - b.y) >= 3.5)

    def test_quick_start(self):
        result = self.rp.pack_single_bin(
            [Item(1, 60, 40), Item(2, 40, 30), Item(3, 10, 40)],
            bin_w=102, bin_h=40, gap_x=1, gap_y=1, allow_rotation=True,
            area_exponent=1.0, num_threads=2, time_limit_sec=0.25,
        )
        self.assertEqual(result.leftover_ids, [])
        self.assertCountEqual([p.item_id for p in result.placed], [1, 2, 3])
        self.assertEqual([p.item_id for p in result.placed if p.rotated], [2])
        x = 0
        for part in sorted(result.placed, key=lambda p: p.x):
            self.assertEqual((part.x, part.y, part.h), (x, 0, 40))
            self.assertEqual(part.w, {1: 60, 2: 30, 3: 10}[part.item_id])
            x += part.w + 1

    def test_multiple_sheets(self):
        items = [Item(i, 9, 5) for i in range(3)]
        sheets = self.rp.pack_sheets_greedy(items, 10, 5, num_threads=2,
                                           time_limit_per_sheet_sec=0.25)
        self.assertEqual(len(sheets), 3)
        self.assertCountEqual([p.item_id for s in sheets for p in s.placed], range(3))

    def test_oversized_items_do_not_create_empty_sheets(self):
        items = [Item(1, 9, 5), Item(2, 20, 20), Item(3, 30, 30)]
        callbacks = []
        with self.assertWarnsRegex(RuntimeWarning, r"left 2 item"):
            sheets = self.rp.pack_sheets_greedy(
                items, 10, 5, num_threads=1, time_limit_per_sheet_sec=0.01,
                on_sheet_done=lambda idx, res: callbacks.append((idx, res)),
            )
        self.assertEqual(len(sheets), 1)
        self.assertEqual([p.item_id for p in sheets[0].placed], [1])
        self.assertEqual(callbacks, [(0, sheets[0])])
        self.assertCountEqual(sheets[0].leftover_ids, [2, 3])

    def test_all_oversized_return_no_sheets(self):
        callbacks = []
        with self.assertWarnsRegex(RuntimeWarning, r"left 2 item"):
            sheets = self.rp.pack_sheets_greedy(
                [Item(1, 20, 20), Item(2, 30, 30)], 10, 5,
                num_threads=1, time_limit_per_sheet_sec=0.01,
                on_sheet_done=lambda idx, res: callbacks.append(idx),
            )
        self.assertEqual(sheets, [])
        self.assertEqual(callbacks, [])

    def test_default_sheet_limit_exceeds_200(self):
        items = [Item(i, 10, 5) for i in range(205)]
        callbacks = []
        sheets = self.rp.pack_sheets_greedy(
            items, 10, 5, allow_rotation=False, num_threads=1,
            time_limit_per_sheet_sec=0.01,
            on_sheet_done=lambda idx, res: callbacks.append(idx),
        )
        self.assertEqual(len(sheets), 205)
        self.assertTrue(all(len(s.placed) == 1 for s in sheets))
        self.assertCountEqual([p.item_id for s in sheets for p in s.placed], range(205))
        self.assertEqual(callbacks, list(range(205)))

    def test_explicit_sheet_limit_warns(self):
        items = [Item(i, 10, 5) for i in range(3)]
        with self.assertWarnsRegex(RuntimeWarning, r"left 1 item.*sheet limit"):
            sheets = self.rp.pack_sheets_greedy(
                items, 10, 5, max_sheets=2, allow_rotation=False,
                num_threads=1, time_limit_per_sheet_sec=0.01,
            )
        self.assertEqual(len(sheets), 2)
        self.assertEqual(len(sheets[-1].leftover_ids), 1)

    def test_empty_input(self):
        self.assertEqual(self.rp.pack_sheets_greedy([], 10, 5), [])

    def test_invalid_dimensions(self):
        with self.assertRaises(RectPackError):
            self.pack([Item(7, 0, 5)])


if __name__ == "__main__":
    source = sys.argv.pop(1)
    PackingTests.rp = RectPack() if source == "--installed" else RectPack(str(Path(source).resolve()))
    unittest.main()
