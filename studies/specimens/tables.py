"""Tables of the fits which `fits.sh` left in a folder.

    python3 studies/specimens/tables.py data/shapes/fits [--seeds]

One row for each shape, kind of data and group. With noise: median over the repeats, and the
smallest and the largest in brackets; `--seeds` lists the repeats. Of 8 starts: how many
converged by the criterion of the solver (no parameter would change by more than 1e-6), and
how many stop at the same end as the best one, all parameters within 0.5%, converged or not.
`!` marks a fit where no start converged.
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
    r"(?P<shape>.+?)(_noise(?P<repeat>\d))?-(?P<route>exact|linear|quadratic)-ends(?P<ends>\d+)-(?P<group>.+)"
)


@dataclass
class Fit:
    errors: list[float]  # stress %, r, equibiaxial %, then inside % and outside %
    same: int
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
    found = list(map(float, fit[1].split(",")))
    at_best, converged = map(int, re.match(r"(\d+), (\d+) of 8", fit[10]).groups())
    # Those not at a converged best are listed below the table, that of the row included if
    # it did not converge.
    others = [
        list(map(float, line.split(": ")[1].split(", SSR")[0].split(",")))
        for line in path.read_text().splitlines()
        if line.startswith(f"- {group}: ")
    ]
    near = [
        all(abs(a - b) <= 5e-3 * abs(b) for a, b in zip(other, found))
        for other in others
    ]
    errors = [*map(float, fit[2:5]), *map(float, regions[4:6])]
    return Fit(errors, at_best + sum(near), converged)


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
        kind = name["route"]
        if repeat:
            kind = "noisy" if kind == "linear" else f"noisy, {kind}"
        key = (plain(name["group"]), kind, int(name["ends"]), name["shape"])
        found.setdefault(key, {})[repeat] = read(path, name["group"])

    order = ["exact", "linear", "noisy", "quadratic", "noisy, quadratic"]
    label = {"exact": "exact F", "linear": "exact displacements"}
    label["quadratic"] = "exact displacements, quadratic"
    print(
        "| Group | Data | Rows removed | Shape | Stress, % | r | Equibiaxial, % "
        "| Stress inside, % | outside, % | Converged; at the same end, of 8 |"
    )
    print("|---|---|---|---|---|---|---|---|---|---|")

    def key_of(key):
        group, kind, ends, shape = key
        return (
            ":" in group or group == "45+90",
            len(group) > 5,
            order.index(kind),
            -ends,
        )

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
        starts = " / ".join(f"{fit.converged}; {fit.same}" for fit in fits)
        cells_ = [group, label.get(kind, kind), str(ends), shape, *shown, starts]
        print("| " + " | ".join(cells_) + " |")


if __name__ == "__main__":
    main()
