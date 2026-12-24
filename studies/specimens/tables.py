"""Tables of the fits which `fits.sh` left in a folder.

    python3 studies/specimens/tables.py data/shapes/fits [--seeds]

One row for each shape, kind of data and group. With noise: median over the repeats, and the
smallest and the largest in brackets; `--seeds` lists the repeats. `converged` and `at best`
are of 8 starts. A fit without a converged start gives the end with the smallest residual,
which is not a result; it is marked `!`.
"""

import argparse
import re
from dataclasses import dataclass
from pathlib import Path
from statistics import median

SHAPES = [
    "deep-notched-tall",
    "hourglass",
    "spline-notch",
    "d-specimen",
    "perforated-cross",
    "compliant",
]
NAME = re.compile(
    r"(?P<shape>.+?)(_noise(?P<repeat>\d))?-(?P<route>exact|linear)-ends(?P<ends>\d+)-(?P<group>.+)"
)


@dataclass
class Fit:
    errors: list[float]  # stress %, r, equibiaxial %, then inside % and outside %
    best: int
    converged: int


def cells(line: str) -> list[str]:
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def read(path: Path, group: str) -> Fit:
    rows = [
        cells(line)
        for line in path.read_text().splitlines()
        if line.startswith(f"| {group} |")
    ]
    fit, regions = rows[0], rows[1]
    best, converged = map(int, re.match(r"(\d+), (\d+) of 8", fit[10]).groups())
    return Fit([*map(float, fit[2:5]), *map(float, regions[4:6])], best, converged)


def plain(group: str) -> str:
    return re.sub(r"_noise\d", "", group)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("folder", type=Path)
    parser.add_argument("--seeds", action="store_true", help="every repeat")
    args = parser.parse_args()
    found: dict[tuple, dict[int, Fit]] = {}
    for path in sorted(args.folder.glob("*.md")):
        name = NAME.fullmatch(path.stem)
        if not name:
            raise SystemExit(f"{path} is not from fits.sh")
        repeat = int(name["repeat"] or 0)
        kind = "noisy" if repeat else name["route"]
        key = (plain(name["group"]), kind, int(name["ends"]), name["shape"])
        found.setdefault(key, {})[repeat] = read(path, name["group"])

    order = {"exact": 0, "linear": 1, "noisy": 2}
    label = {"exact": "exact F", "linear": "exact displacements", "noisy": "noisy"}
    print(
        "| Group | Data | Rows removed | Shape | Stress, % | r | Equibiaxial, % "
        "| Stress inside, % | outside, % | At best, converged, of 8 |"
    )
    print("|---|---|---|---|---|---|---|---|---|---|")

    def key_of(key):
        group, kind, ends, shape = key
        return (":" in group or group == "45+90", len(group) > 5, order[kind], -ends)

    for key in sorted(found, key=lambda k: (*key_of(k), SHAPES.index(k[3]), k[0])):
        group, kind, ends, shape = key
        fits = [found[key][repeat] for repeat in sorted(found[key])]
        marks = ["" if fit.converged else "!" for fit in fits]
        shown = []
        for i, digits in enumerate((2, 3, 2, 2, 2)):
            values = [fit.errors[i] for fit in fits]
            text = f"{median(values):.{digits}f}"
            if args.seeds and len(values) > 1:
                each = (f"{v:.{digits}f}{m}" for v, m in zip(values, marks))
                text = " / ".join(each)
            elif len(values) > 1:
                text += f" ({min(values):.{digits}f} to {max(values):.{digits}f})"
            shown.append(text + ("!" if len(values) == 1 else "") * bool(marks[0]))
        starts = "; ".join(f"{fit.best}, {fit.converged}" for fit in fits)
        cells_ = [group, label[kind], str(ends), shape, *shown, starts]
        print("| " + " | ".join(cells_) + " |")


if __name__ == "__main__":
    main()
