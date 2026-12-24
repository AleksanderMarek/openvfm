"""Make a test with known material parameters: CalculiX, then values on a DIC grid.

    CCX=<path to ccx> uv run --project scripts/fe scripts/fe/specimen.py \\
        --shape hole-notches --output data/fe_hole_notches --exact data/fe_hole_notches_exact

`--output` gets the layout of `data/full_data_displacement`. `--exact` gets that of
`data/exact_linear` on the same points: strain ln V, deformation gradient `F/`, Cauchy
stress and areas. Rows run along +Y, so in a picture with row 0 at the top, Y points
down, as in the DIC data. The origin is the centre of the sheet.

`model.json` in every folder records the shape, the hardening law and its parameters.

A shape is a rectangular sheet, pulled along Y at both ends, less ellipses: holes, or
notches if they cross its edge. `--width`, `--height`, `--cut` and `--roi` replace those
of the named shape. The shapes of `shapes.py` have outlines of any form instead, which
these options do not change. Their grid spans the widest row of the region, and their
areas are those of the parts of the cells inside the outline, as with `--exact-areas`.
"""

import argparse
import json
import tempfile
from dataclasses import asdict, fields
from pathlib import Path

import numpy as np
from fe import (
    ELEMENTS,
    Hill,
    Located,
    Ludwik,
    Material,
    Mesh,
    Yld2000,
    read_results,
    solve,
    write_grid,
)
from mesh import Cut, Shape, Sheet, mesh
from outline import Outline, coverage, point_areas
from shapes import OUTLINES

SHAPES = {
    # Like the specimen behind data/full_data.
    "double-notch": Shape(
        Sheet(45.0, 32.0, [Cut(-22.5, 0, 13.5, 13.5), Cut(22.5, 0, 13.5, 13.5)]),
        17.8,
        0.5,
    ),
    # Fig. 2b of Marek, Davis, Kim and Pierron, 2020: 45 x 135 mm with grips, notches of
    # radius 11 mm. The paper does not give the length of the grips: 30 mm is assumed.
    # Region and pull are about those of the test DN-45-3.
    "deep-notched": Shape(
        Sheet(45.0, 75.0, [Cut(-22.5, 0, 11, 11), Cut(22.5, 0, 11, 11)]), 17.6, 1.5
    ),
    # An off-centre hole and two different notches at different heights.
    "hole-notches": Shape(
        Sheet(
            24.0,
            44.0,
            [Cut(-3.5, 2, 3, 3), Cut(12, -4, 2.5, 2.5), Cut(-12, -6, 1.5, 1.5)],
        ),
        22.0,
        0.5,
    ),
    # Fig. 1 of Marek, Davis and Pierron, 2017.
    "paper-2017": Shape(
        Sheet(45.0, 30.0, [Cut(-18, 0, 10, 10), Cut(18, 0, 10, 10)]), 15.0, 0.3
    ),
    **OUTLINES,
}


def grid(
    width: float, roi: float, pitch: float
) -> tuple[np.ndarray, np.ndarray, float]:
    """Points centred in square cells which fill the width exactly, so that the cells add
    up to the cross-section. That changes the pitch a little, and it is returned."""
    columns = round(width / pitch)
    pitch = width / columns
    lines = [
        (np.arange(n) - (n - 1) / 2) * pitch for n in (columns, round(roi / pitch))
    ]
    x, y = np.meshgrid(*lines)
    return x, y, pitch


def span(shape: Outline, roi: float) -> tuple[float, float]:
    """Left and right end of the material in the region of height `roi`."""
    rows = [shape.intervals(y) for y in np.linspace(-0.5, 0.5, 2001) * roi]
    return min(row[0, 0] for row in rows), max(row[-1, 1] for row in rows)


def edges(centres: np.ndarray, pitch: float) -> np.ndarray:
    """Of cells of one size about evenly spaced centres."""
    return np.append(centres - pitch / 2, centres[-1] + pitch / 2)


def row_widths(
    shape: Sheet | Outline, x: np.ndarray, y: np.ndarray, inside: np.ndarray
) -> np.ndarray:
    """For each row: number of pieces of material without a point, and the summed width
    of its cells less the true one, mm."""
    pitch, found = x[0, 1] - x[0, 0], []
    for row, height in enumerate(y[:, 0]):
        pieces = shape.intervals(height)
        at = x[row, inside[row]]
        missed = sum(not ((at > a) & (at < b)).any() for a, b in pieces)
        found.append((missed, len(at) * pitch - np.diff(pieces).sum()))
    return np.array(found)


def width_at(sheet: Sheet, y: float) -> float:
    """Of the smallest band about x = 0 which holds the part of the sheet up to |y| from
    the middle. Only round notches at the edges are considered."""
    half = sheet.width / 2
    for cut in sheet.cuts:
        above = max(abs(y - cut.y), abs(-y - cut.y))
        if abs(cut.x) + cut.rx > sheet.width / 2 and above < cut.ry:
            reach = cut.rx * np.sqrt(1 - (above / cut.ry) ** 2)
            half = min(half, abs(cut.x) - reach)
    return 2 * half


def grid_of(
    width: float, height: float, columns: int, rows: int
) -> tuple[np.ndarray, np.ndarray, tuple[float, float]]:
    """As `grid`, with a given number of points in cells which need not be square."""
    pitch = width / columns, height / rows
    lines = [(np.arange(n) - (n - 1) / 2) * p for n, p in zip((columns, rows), pitch)]
    x, y = np.meshgrid(*lines)
    return x, y, pitch


def polar(f: np.ndarray) -> np.ndarray:
    """ln V of deformation gradients (..., 2, 2)."""
    values, vectors = np.linalg.eigh(f @ np.swapaxes(f, -1, -2))
    return np.einsum("...ik,...k,...jk->...ij", vectors, 0.5 * np.log(values), vectors)


# The hardening laws, by name, and all their parameters.
LAWS = {"linear": Material, "ludwik": Ludwik}
PARAMETERS = {
    "e": "Young's modulus, MPa",
    "nu": "Poisson's ratio",
    "y0": "initial yield stress, MPa",
    "h": "linear: hardening modulus, MPa",
    "k": "Ludwik: K, MPa",
    "n": "Ludwik: exponent, above 0 and at most 1",
}


def material_of(law: str, given: dict[str, float | None]) -> Material | Ludwik:
    """With the default of the law for what is None."""
    values = {name: value for name, value in given.items() if value is not None}
    unknown = [f"--{name}" for name in values if name not in names_of(LAWS[law])]
    if unknown:
        raise ValueError(f"{', '.join(unknown)} is not for {law} hardening")
    return LAWS[law](**values)


# Stress between integration points is bilinear through 2 x 2 of them.
NO_EXACT = (
    "--exact does not work with CPS8, which has 3 x 3 integration points in the plane "
    "where 2 x 2 are expected: use CPS8R, or leave --exact out"
)


def names_of(law: type) -> list[str]:
    return [field.name for field in fields(law)]


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--shape", choices=SHAPES, default="hole-notches")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--exact", type=Path, help="folder for exact strain, F and stress"
    )
    parser.add_argument("--width", type=float, help="mm")
    parser.add_argument("--height", type=float, help="mm, between the grips")
    parser.add_argument(
        "--cut",
        type=Cut.parse,
        action="append",
        help="X,Y,R or X,Y,RX,RY[,ANGLE] in mm; repeat",
    )
    parser.add_argument("--roi", type=float, help="height of the grid, mm")
    parser.add_argument("--pull", type=float, help="last displacement, mm")
    parser.add_argument("--steps", type=int, default=50)
    parser.add_argument(
        "--ramp",
        type=float,
        default=1.0,
        help="pull (step / steps)^RAMP: above 1 for finer steps at the start [default: 1]",
    )
    parser.add_argument(
        "--pitch",
        type=float,
        help="of the grid, mm, about [default: 0.1618, others in shapes.py]",
    )
    parser.add_argument(
        "--points",
        metavar="NX,NY",
        help="number of points in the region between the notches, instead of --pitch",
    )
    parser.add_argument(
        "--centroids",
        action="store_true",
        help="strain and F linear between the centroids of elements, like griddata",
    )
    parser.add_argument(
        "--small-strain",
        action="store_true",
        help="no geometric nonlinearity; strain is the symmetric gradient",
    )
    parser.add_argument(
        "--clamped", action="store_true", help="hold both ends along X too"
    )
    parser.add_argument("--thickness", type=float, default=1.5)
    parser.add_argument(
        "--hardening",
        choices=LAWS,
        default="linear",
        help="Y = Y0 + H p, or ludwik, Y = Y0 + K p^n [default: linear]",
    )
    for name, what in PARAMETERS.items():
        defaults = [
            f"{getattr(kind, name):g} for {law}"
            for law, kind in LAWS.items()
            if name in names_of(kind)
        ]
        parser.add_argument(
            f"--{name}", type=float, help=f"{what} [default: {', '.join(defaults)}]"
        )
    parser.add_argument(
        "--hill",
        metavar="S22,S33,S12",
        help="Hill48 with these yield stresses in MPa and Ludwik hardening along the "
        "rolling direction; needs CCX with umat_hill.f, see README.md",
    )
    parser.add_argument(
        "--yld2000",
        metavar="A1,...,A8[,EXPONENT]",
        help="Yld2000-2D with these alphas, exponent 6 by default, and Ludwik hardening; "
        "needs CCX with umat_yld2000.f, see README.md",
    )
    parser.add_argument(
        "--angle",
        type=float,
        help="with --hill or --yld2000: degrees from x to the rolling direction, positive towards y; "
        "90 minus the angle between pull and rolling direction",
    )
    parser.add_argument(
        "--exact-areas",
        action="store_true",
        help="areas of the parts of cells inside the outline, not of whole cells",
    )
    parser.add_argument(
        "--size",
        type=float,
        help="of elements, mm [default: 0.6, others in shapes.py]",
    )
    parser.add_argument(
        "--size-at-cuts",
        type=float,
        help="of elements, mm; the smallest at the radii of an outline "
        "[default: 0.2, others in shapes.py]",
    )
    parser.add_argument(
        "--element", default="CPS8R", choices=("CPS4", "CPS4R", "CPS8", "CPS8R")
    )
    parser.add_argument("--model-thickness", type=float, help="mm, see solve in fe.py")
    parser.add_argument(
        "--substeps", type=int, default=4, help="increments in a load step"
    )
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--work", type=Path, help="keep the files of CalculiX here")
    parser.add_argument(
        "--reuse",
        action="store_true",
        help="export the results in --work again; only the options of the grid count",
    )
    args = parser.parse_args()

    shape = SHAPES[args.shape]
    if isinstance(shape.sheet, Outline) and (args.width or args.height or args.cut):
        parser.error("--width, --height and --cut are for sheets, not for outlines")
    if args.exact and args.element == "CPS8" and not args.reuse:
        parser.error(NO_EXACT)
    size = args.size or shape.size
    size_at_cuts = args.size_at_cuts or shape.size_at_cuts
    if args.reuse:
        if not args.work:
            parser.error("--reuse needs --work")
        settings = json.loads((args.work / "model.json").read_text())
        # gmsh does not number a mesh the same way twice, so it was saved.
        if args.exact and settings["element"] == "CPS8":
            parser.error(NO_EXACT)
        model = Mesh(**np.load(args.work / "mesh.npz"))
        results = read_results(
            args.work, model, settings["thickness"], len(settings["pull"])
        )
    else:
        steps = np.arange(1, args.steps + 1) / args.steps
        try:
            material = material_of(
                args.hardening, {name: getattr(args, name) for name in PARAMETERS}
            )
            if args.hill and args.yld2000:
                raise ValueError("--hill and --yld2000 exclude each other")
            if args.hill:
                if args.hardening != "ludwik" or args.angle is None:
                    raise ValueError("--hill needs --hardening ludwik and --angle")
                s22, s33, s12 = map(float, args.hill.split(","))
                material = Hill(
                    **asdict(material), s22=s22, s33=s33, s12=s12, angle=args.angle
                )
            elif args.yld2000:
                if args.hardening != "ludwik" or args.angle is None:
                    raise ValueError("--yld2000 needs --hardening ludwik and --angle")
                values = [float(v) for v in args.yld2000.split(",")]
                material = Yld2000(
                    **asdict(material),
                    alphas=values[:8],
                    exponent=(values[8:] or [6.0])[0],
                    angle=args.angle,
                )
            elif args.angle is not None:
                raise ValueError("--angle is for --hill and --yld2000")
        except ValueError as error:
            parser.error(str(error))
        sheet = shape.sheet
        recorded = {
            "width": args.width or sheet.width,
            "height": args.height or sheet.height,
        }
        if isinstance(sheet, Outline):
            recorded |= {"shape": args.shape, "outline": sheet.record()}
        else:
            cuts = args.cut or sheet.cuts
            recorded["cuts"] = [asdict(cut) for cut in cuts]
            sheet = Sheet(recorded["width"], recorded["height"], cuts)
        settings = {
            "sheet": recorded,
            "thickness": args.thickness,
            "material": {"hardening": args.hardening, **asdict(material)},
            "element": args.element,
            "size": size,
            "size_at_cuts": size_at_cuts,
            "substeps": args.substeps,
            "small_strain": args.small_strain,
            "clamped": args.clamped,
            "pull": ((args.pull or shape.pull) * steps**args.ramp).tolist(),
        }
        order = 2 if args.element in ELEMENTS[8] else 1
        model = mesh(sheet, size, size_at_cuts, order)
        with tempfile.TemporaryDirectory() as temporary:
            results = solve(
                model,
                args.element,
                args.thickness,
                material,
                settings["pull"],
                args.work or Path(temporary),
                stress=args.exact is not None,
                substeps=args.substeps,
                threads=args.threads,
                keep=args.work is not None,
                model_thickness=args.model_thickness,
                small_strain=args.small_strain,
                clamped=args.clamped,
            )
            if args.work:
                np.savez(args.work / "mesh.npz", **vars(model))
                (args.work / "model.json").write_text(json.dumps(settings))
        print(f"CalculiX: {results.seconds:.0f} s on {args.threads} threads")
    print(f"{len(model.elements)} {settings['element']}, {len(model.nodes)} nodes")
    if args.exact and results.stress is None:
        parser.error("the results in --work have no stress; run with --exact")

    width, thickness = settings["sheet"]["width"], settings["thickness"]
    roi = args.roi or shape.roi
    outline = settings["sheet"].get("outline")
    if outline:
        sheet = Outline.read(outline)
    else:
        cuts = [Cut(**cut) for cut in settings["sheet"]["cuts"]]
        sheet = Sheet(width, settings["sheet"]["height"], cuts)
    if args.points:
        if outline:
            parser.error("--points is for sheets, not for outlines")
        columns, rows = map(int, args.points.split(","))
        x, y, pitch = grid_of(width_at(sheet, roi / 2), roi, columns, rows)
        cell = pitch[0] * pitch[1]
    else:
        left, right = span(sheet, roi) if outline else (-width / 2, width / 2)
        x, y, pitch = grid(right - left, roi, args.pitch or shape.pitch)
        x = x + (left + right) / 2
        cell = pitch**2
    located = Located(model, np.stack([x.ravel(), y.ravel()], 1))
    inside = located.inside.reshape(x.shape)
    count = int(inside.sum())
    if outline or args.exact_areas:
        sides = pitch if args.points else (pitch, pitch)
        share = coverage(sheet, edges(x[0], sides[0]), edges(y[:, 0], sides[1]))
        areas = cell * point_areas(share, inside)[inside]
    else:
        areas = np.full(count, cell)

    def write(path: Path, values: np.ndarray) -> None:
        full = np.full(x.shape, np.nan)
        full[inside] = values
        write_grid(path, full)

    force = "\n".join(f"{f:.10g}" for f in results.force) + "\n"
    u = located.displacement(results.displacement)
    if args.centroids:
        gradient = located.interpolated_from_centroids(results.displacement)
    else:
        gradient = located.gradient(results.displacement)
    f = np.eye(2) + gradient
    if settings.get("small_strain"):
        strain = 0.5 * (gradient + np.swapaxes(gradient, -1, -2))
    else:
        strain = polar(f)
    settings |= {
        "roi": roi,
        "pitch": pitch,
        "centroids": args.centroids,
        "exact_areas": bool(outline or args.exact_areas),
        "elements": len(model.elements),
    }
    for folder in filter(None, (args.output, args.exact)):
        write(folder / "X.csv", x[inside])
        write(folder / "Y.csv", y[inside])
        (folder / "FGlob.csv").write_text(force)
        (folder / "model.json").write_text(json.dumps(settings, indent=1) + "\n")
    for t in range(len(results.force)):
        write(args.output / "Ux" / f"{t}.csv", u[t, :, 0])
        write(args.output / "Uy" / f"{t}.csv", u[t, :, 1])
    if args.exact:
        write(args.exact / "area.csv", areas * thickness)
        stress = located.from_integration_points(results.stress)
        for t in range(len(results.force)):
            for i, j in np.ndindex(2, 2):
                write(args.exact / "F" / f"c{i + 1}{j + 1}" / f"{t}.csv", f[t, :, i, j])
            for k, (i, j) in enumerate(((0, 0), (1, 1), (0, 1))):
                name = f"c{i + 1}{j + 1}/{t}.csv"
                write(args.exact / "strain" / name, strain[t, :, i, j])
                write(args.exact / "stress" / name, stress[t, :, k])
    missed, wide = row_widths(sheet, x, y, inside).T
    print(
        f"{int(missed.sum())} pieces of material without a point, in "
        f"{np.count_nonzero(missed)} rows; width of whole cells less the true one, mean "
        f"{wide.mean():+.4f} mm; areas {areas.sum() / (inside.sum() * cell) - 1:+.3%} "
        "against whole cells"
    )
    major = np.linalg.eigvalsh(strain[-1])[:, 1]
    print(
        f"{count} points on {x.shape[0]} x {x.shape[1]}, force {results.force[-1]:.0f} N, largest "
        f"strain at the end: median {np.median(major):.2%}, 95% {np.quantile(major, 0.95):.2%}, "
        f"maximum {major.max():.2%}"
    )


if __name__ == "__main__":
    main()
