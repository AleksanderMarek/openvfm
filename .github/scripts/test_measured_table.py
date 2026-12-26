"""python3 -m unittest discover -s .github/scripts"""

import contextlib
import io
import tempfile
import unittest
from pathlib import Path

import measured_table

HEADER = "name,value,unit,limit,target\n"
NOW = HEADER + (
    '"check: same",0.06,%,2e-1,\n'
    '"check: moved",0.07,%,2e-1,\n'
    '"check: rounding",2e-7,,1e-5,\n'
    '"check: stress",195.84,MPa,3e-2,195.83\n'
    '"check: <b>|new",1e0,,,\n'
)
BEFORE = HEADER + (
    '"check: same",0.0601,%,2e-1,\n'
    '"check: moved",0.06,%,2e-1,\n'
    '"check: rounding",1e-7,,1e-5,\n'
    '"check: stress",195.83,MPa,3e-2,195.83\n'
    '"check: old",5e-1,,,\n'
)


class Table(unittest.TestCase):
    def table(self, now: str, before: str | bytes | None) -> str:
        with tempfile.TemporaryDirectory() as folder:
            files = [Path(folder) / "now.csv", Path(folder) / "before.csv"]
            files[0].write_text(now, encoding="utf-8")
            if isinstance(before, str):
                before = before.encode()
            if before is not None:
                files[1].write_bytes(before)
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                measured_table.main([str(f) for f in files])
            return out.getvalue()

    def mark(self, table: str, name: str) -> str:
        (row,) = [line for line in table.splitlines() if f"check: {name} " in line]
        return row.split("|")[-2].strip()

    def test_no_change(self):
        table = self.table(NOW, NOW)
        self.assertIn("No value changed", table)

    def test_marks(self):
        table = self.table(NOW, BEFORE)
        self.assertEqual(self.mark(table, "same"), "")
        self.assertEqual(self.mark(table, "rounding"), "")
        self.assertEqual(self.mark(table, "moved"), "**changed**")
        self.assertEqual(self.mark(table, "stress"), "**changed**")
        self.assertEqual(self.mark(table, "old"), "**gone**")
        self.assertIn("2 changed, 1 new, 1 gone", table)
        self.assertIn("check: &lt;b&gt;\\|new", table)

    def test_outside_the_limit(self):
        table = self.table(HEADER + '"check: over",3e-1,%,2e-1,\n', None)
        self.assertEqual(self.mark(table, "over"), "**outside the limit**")

    def test_no_baseline(self):
        table = self.table(NOW, None)
        self.assertIn("Nothing to compare with", table)
        self.assertEqual(self.mark(table, "moved"), "")

    def test_damaged_baseline(self):
        for damaged in ["", "a,b\n1,2\n", HEADER + "x,y,,,\n", b"\xff\xfe\0"]:
            with self.subTest(damaged=damaged):
                table = self.table(NOW, damaged)
                self.assertIn("damaged or has another format", table)
                self.assertEqual(self.mark(table, "moved"), "")

    def test_no_values_of_this_run(self):
        self.assertIn("recorded no values", self.table("", BEFORE))


if __name__ == "__main__":
    unittest.main()
