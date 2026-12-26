"""Turn the values which `tests/public.rs` measured into a Markdown table.

    VFM_MEASURED=new.csv VFM_REQUIRE_DATA=1 cargo test --release --test public
    python3 .github/scripts/measured_table.py new.csv          # the values
    python3 .github/scripts/measured_table.py new.csv old.csv  # and what changed

The first file has this run, the second an earlier one. A file `about.csv` beside either
says where its values are from, one `key,value` in each line.

It reports and never judges: the limits are those of the tests. So a missing or damaged
file gives a sentence, and the exit code is 0. Needs no packages.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

COLUMNS = ["name", "value", "unit", "limit", "target"]

# A value counts as changed if it moved by more than this share of what its test allows:
# of the limit of an error, or of the tolerance around a published number. A flow curve
# error with a limit of 0.2% is marked from a change of 0.002 points, long before the test
# fails, and any new digit of a published stress or r-value is marked. An error which is
# only rounding, such as 1e-7 against a limit of 1e-5, can double without a mark.
SHARE_OF_LIMIT = 0.01
# A value without a limit (the parameters of a fit) is marked from this relative change.
# The optimiser stops at steps of about 1e-6, so less than this is not a difference.
RELATIVE = 1e-5


def read(file: Path) -> dict[str, dict]:
    """The rows by name. Raises `ValueError` or `OSError` if this is not such a file."""
    with open(file, newline="", encoding="utf-8") as text:
        lines = list(csv.reader(text, strict=True))
    if not lines or lines[0] != COLUMNS:
        raise ValueError("another format")
    rows = {}
    for line in lines[1:]:
        if len(line) != len(COLUMNS):
            raise ValueError("another format")
        name, value, unit, limit, target = line
        rows[name] = {
            "value": float(value),
            "unit": unit,
            "limit": float(limit) if limit else None,
            "target": float(target) if target else None,
        }
    return rows


def about(file: Path) -> dict[str, str]:
    try:
        with open(file.parent / "about.csv", newline="", encoding="utf-8") as text:
            return {line[0]: line[1] for line in csv.reader(text) if len(line) == 2}
    except (OSError, ValueError, csv.Error):
        return {}


def escape(text: str) -> str:
    """Text from a file as text in Markdown: no HTML, links, code or new lines."""
    text = " ".join(text.split())[:200]
    for character, entity in [("&", "&amp;"), ("<", "&lt;"), (">", "&gt;")]:
        text = text.replace(character, entity)
    return "".join("\\" + c if c in "\\`*_[]|~" else c for c in text)


def changed(now: dict, before: dict) -> bool:
    a, b = now["value"], before["value"]
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) != math.isnan(b)
    if a == b:
        return False
    limit = now["limit"]
    allowed = SHARE_OF_LIMIT * limit if limit else RELATIVE * abs(b)
    return not abs(a - b) <= allowed


def outside(row: dict) -> bool:
    if row["limit"] is None:
        return False
    return not abs(row["value"] - (row["target"] or 0.0)) < row["limit"]


def number(value: float | None) -> str:
    return "" if value is None else f"{value:.6g}"


def limit_of(row: dict) -> str:
    if row["limit"] is None:
        return ""
    if row["target"] is None:
        return f"< {number(row['limit'])}"
    return f"{number(row['target'])} ± {number(row['limit'])}"


def source(file: Path) -> str:
    known = about(file)
    parts = [f"{key} {escape(value)}" for key, value in known.items()]
    return ", ".join(parts)


def report(now_file: Path, before_file: Path | None) -> str:
    text = ["## Measured values of the checks on the public dataset", ""]
    try:
        now = read(now_file)
    except (OSError, ValueError, csv.Error):
        text.append("This run recorded no values: see the log of the tests.")
        return "\n".join(text) + "\n"

    before = None
    if before_file is None or not before_file.is_file():
        text.append(
            "Nothing to compare with: there are no values of an earlier successful run on "
            "`master` (none yet, expired, or this is a fork)."
        )
    else:
        try:
            before = read(before_file)
        except (OSError, ValueError, csv.Error):
            text.append(
                "No comparison: the file of the earlier run is damaged or has another "
                "format."
            )

    rows = []
    counts = {"changed": 0, "new": 0, "gone": 0, "outside the limit": 0}
    for name in [*now, *(n for n in before or {} if n not in now)]:
        here, there = now.get(name), (before or {}).get(name)
        marks = []
        if before is not None:
            if here is None:
                marks.append("gone")
            elif there is None:
                marks.append("new")
            elif changed(here, there):
                marks.append("changed")
        if here is not None and outside(here):
            marks.append("outside the limit")
        for mark in marks:
            counts[mark] += 1
        row = here or there
        rows.append(
            [
                escape(name),
                number(here and here["value"]),
                number(there and there["value"]),
                escape(row["unit"]),
                limit_of(row),
                f"**{', '.join(marks)}**" if marks else "",
            ]
        )

    found = [f"{count} {mark}" for mark, count in counts.items() if count]
    if before is not None:
        text.append(f"Compared with the run on `master`: {source(before_file)}.")
        text.append("")
        text.append(
            f"**Of {len(rows)} values: {', '.join(found)}.** See the last column."
            if found
            else f"**No value changed**, of {len(rows)}."
        )
    elif found:
        text += ["", f"**{', '.join(found)}.** See the last column."]
    if here_from := source(now_file):
        text += ["", f"This run: {here_from}."]
    text += [
        "",
        "| Value | This run | Before | Unit | Limit | Mark |",
        "|---|---:|---:|---|---|---|",
    ]
    # A damaged file of the earlier run cannot make the summary too large for GitHub.
    text += ["| " + " | ".join(row) + " |" for row in rows[:500]]
    return "\n".join(text) + "\n"


def main(arguments: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("now", type=Path, help="CSV of this run")
    parser.add_argument("before", type=Path, nargs="?", help="CSV of an earlier run")
    args = parser.parse_args(arguments)
    print(report(args.now, args.before), end="")


if __name__ == "__main__":
    main()
