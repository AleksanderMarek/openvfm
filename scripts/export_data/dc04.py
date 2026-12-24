"""Export the measured DC04 tests of the 2020 paper to the CSV layout of the Rust code.

    uv run --project scripts/export_data python scripts/export_data/dc04.py SOURCE OUTPUT [NAMES...]

SOURCE holds `vfm/`, `displacement/` and `documents/`. For each deep-notched test NAME
(DN-30-1 to DN-60-3, all by default) and for the reference tests this writes

- OUTPUT/NAME: the prepared data, X, Y, area, FGlob, strain/ and F/;
- OUTPUT/NAME_displacement: the DIC displacements, X, Y, FGlob, Ux/ and Uy/, at the load
  steps of the prepared data and of Table 7 of the paper;
- `steps.csv` in both: the number of each load step in the file of displacements, from 1,
  and whether the prepared data and Table 7 have it;
- OUTPUT/reference: dogbone and bulge tests (`reference` as a NAME gives only these).

`--double` writes only the displacements, at the load steps of the prepared data and at one
image midway between any two of them (column `double` of `steps.csv`), to see whether the
load steps are enough: `--double SOURCE data/dc04_double [NAMES...]`.

It stops if the material angle, the thickness, the direction of the axes or the force is
not as expected.
"""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
from scipy.io import loadmat

sys.path.insert(0, str(Path(__file__).resolve().parent))
from export_data import point_steps, write_steps

THICKNESS = 1.5  # mm, nominal, as in the paper
YOUNGS_MODULUS, POISSON_RATIO = 200e3, 0.3
# First number in the file names, by the angle between pull and rolling direction.
NUMBERS = {30: 4, 45: 3, 60: 5}


def steps(*ranges: tuple[int, int, int]) -> list[int]:
    """MATLAB ranges (first, step, last)."""
    return [i for first, step, last in ranges for i in range(first, last + 1, step)]


# Table 7 of the paper.
TABLE_7 = {
    "DN-45-1": steps((30, 5, 100), (110, 10, 360)),
    "DN-45-2": steps((30, 5, 250)),
    "DN-45-3": steps((90, 10, 200), (220, 20, 360), (370, 10, 550)),
    "DN-45-4": steps((100, 10, 490), (495, 5, 525)),
    "DN-30-1": steps((40, 10, 160), (190, 30, 370), (380, 10, 510)),
    "DN-30-2": steps((80, 10, 180), (200, 30, 400), (390, 10, 520)),
    "DN-30-3": steps((80, 10, 180), (200, 20, 360), (365, 5, 450), (455, 10, 515)),
    "DN-60-1": steps((60, 10, 160), (190, 30, 460), (470, 10, 580), (585, 1, 585)),
    "DN-60-2": steps((80, 10, 180), (200, 30, 400), (390, 10, 520)),
    "DN-60-3": steps((80, 10, 180), (200, 20, 360), (365, 5, 450), (455, 10, 525)),
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise SystemExit(message)


def write_grid(file: Path, grid: np.ndarray) -> None:
    np.savetxt(file, np.where(np.isnan(grid), "", grid), delimiter=",", fmt="%s")


def write_list(file: Path, step_numbers: list[int], *members: list[int]) -> None:
    rows = [[k, *(int(k in m) for m in members)] for k in step_numbers]
    header = ",".join(["step", "prepared", "table_7", "double"][: len(members) + 1])
    np.savetxt(file, rows, delimiter=",", fmt="%d", header=header, comments="")


def doubled(own: list[int]) -> list[int]:
    """The load steps and one between any two neighbours which have an image between them."""
    return sorted({*own, *((a + b) // 2 for a, b in zip(own, own[1:]))})


def frames(prepared: dict) -> list[int]:
    return prepared["dataInfo"][0, 0]["frames"].ravel().astype(int).tolist()


def export_prepared(data: dict, table: list[int], material_angle: float, output: Path) -> None:
    """The author's F and strain at the author's load steps."""
    x, y, area = data["X"], data["Y"], data["area"]
    info = data["dataInfo"][0, 0]
    require(float(info["angle"].item()) == material_angle, f"{output.name}: material angle")
    pitch = np.nanmedian(np.diff(x, axis=1)), np.nanmedian(np.diff(y, axis=0))
    require(pitch[0] > 0 > pitch[1], f"{output.name}: x must increase, y decrease")
    thickness = np.nanmedian(area) / -(pitch[0] * pitch[1])
    require(abs(thickness / THICKNESS - 1) < 2e-3, f"{output.name}: thickness {thickness}")

    output.mkdir(parents=True, exist_ok=True)
    for name, grid in (("X", x), ("Y", y), ("area", area)):
        write_grid(output / f"{name}.csv", grid)
    np.savetxt(output / "FGlob.csv", data["FGlob"], fmt="%s")
    write_list(output / "steps.csv", frames(data), frames(data), table)

    deformation = data["deformation"][0, 0]
    index = data["testProp"][0, 0]["indexlist"].ravel().astype(int) - 1
    for folder, names in (("strain", ("c11", "c22", "c12")), ("F", ("c11", "c12", "c21", "c22"))):
        for name in names:
            values = deformation[folder][0, 0][name]
            write_steps(output / folder / name, point_steps(values, index, x.shape))
    print(f"{output.name}: {len(index)} points x {len(frames(data))} steps")


def export_displacements(data: dict, output: Path, *wanted: list[int]) -> None:
    """The displacements of DIC, neither smoothed nor trimmed, at the load steps of any list."""
    use = sorted(set().union(*wanted))
    measured = ~np.isnan(data["X"])
    output.mkdir(parents=True, exist_ok=True)
    for name in ("X", "Y"):
        write_grid(output / f"{name}.csv", data[name])
    np.savetxt(output / "FGlob.csv", data["FGlob"].ravel()[np.array(use) - 1], fmt="%s")
    write_list(output / "steps.csv", use, *wanted)
    for name in ("Ux", "Uy"):
        grids = [data[name][:, :, k - 1] for k in use]
        require(
            not any(np.isnan(g[measured]).any() for g in grids),
            f"{output.name}: points without displacement",
        )
        write_steps(output / name, grids)
    print(f"{output.name}: {measured.sum()} points x {len(use)} steps")


def export_test(source: Path, output: Path, double: bool, name: str) -> None:
    _, angle, number = name.split("-")
    stem = f"DN_{NUMBERS[int(angle)]}_{number}"
    prepared = loadmat(source / "vfm" / f"{stem}_deformation_data_VFM.mat")
    if not double:
        export_prepared(prepared, TABLE_7[name], 90.0 - float(angle), output / name)
        check_strain(prepared["deformation"][0, 0], name)
    raw = loadmat(source / "displacement" / f"{stem}_displacement_data_reprocessed.mat")
    own = frames(prepared)
    require(
        np.array_equal(raw["FGlob"].ravel()[np.array(own) - 1], prepared["FGlob"].ravel()),
        f"{name}: the two files disagree on the force",
    )
    lists = (own, TABLE_7[name], doubled(own)) if double else (own, TABLE_7[name])
    export_displacements(raw, output / f"{name}_displacement", *lists)


def check_strain(deformation: np.void, name: str) -> None:
    """The strain in the file must be ln V of its F."""

    def tensor(field: str, names: tuple[str, ...]) -> np.ndarray:
        parts = [deformation[field][0, 0][k] for k in names]
        return np.stack(parts, axis=-1).reshape(*parts[0].shape, 2, 2)

    left, stretch, _ = np.linalg.svd(tensor("F", ("c11", "c12", "c21", "c22")))
    log_v = (left * np.log(stretch)[..., None, :]) @ np.swapaxes(left, -1, -2)
    error = np.abs(log_v - tensor("strain", ("c11", "c12", "c12", "c22"))).max()
    require(error < 1e-9, f"{name}: strain differs from ln V by {error:.1e}")


def dogbone_table(test: np.void) -> np.ndarray:
    """Axial and transverse plastic strain and true stress of one dogbone test.

    The file has `e_t - nu s / E` for the transverse plastic strain, where the elastic
    part is `-nu s / E`. It is corrected here; the published r-values have it right.
    """
    plastic = test["strain_p"][0, 0]
    stress = test["stress"].ravel()
    transverse = plastic["c11"].ravel() + 2 * POISSON_RATIO * stress / YOUNGS_MODULUS
    return np.column_stack([plastic["c22"].ravel(), transverse, stress])


def bulge_table(test: np.void) -> np.ndarray:
    """In-plane strains xx, yy, and membrane stress of one bulge test."""
    return np.column_stack([test[k].ravel() for k in ("exx", "eyy", "stress_membrane")])


def export_reference(source: Path, output: Path) -> None:
    folder = output / "reference"
    folder.mkdir(parents=True, exist_ok=True)
    data = loadmat(source / "documents" / "QS_data_DC04.mat")["data"][0, 0]
    save = partial(np.savetxt, delimiter=",", fmt="%.12g", comments="")
    for name in data.dtype.names:
        if name.startswith("DB_"):
            header = "axial_plastic,transverse_plastic,stress"
            table = dogbone_table(data[name][0, 0])
            save(folder / f"{name.replace('_', '-')}.csv", table, header=header)
    bulge = data["biaxial"][0, 0]
    for name in bulge.dtype.names:
        table = bulge_table(bulge[name][0, 0])
        save(folder / f"bulge-{name[-1]}.csv", table, header="exx,eyy,stress")
    print(f"reference: {len(list(folder.glob('*.csv')))} tests")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("names", nargs="*", default=[*TABLE_7, "reference"])
    parser.add_argument("--jobs", type=int, default=3, help="tests at the same time")
    parser.add_argument("--double", action="store_true", help="twice the load steps, see above")
    args = parser.parse_args()
    unknown = set(args.names) - {*TABLE_7, "reference"}
    require(not unknown, f"unknown tests: {', '.join(sorted(unknown))}")
    if "reference" in args.names and not args.double:
        export_reference(args.source, args.output)
    tests = [name for name in args.names if name != "reference"]
    with ProcessPoolExecutor(args.jobs) as pool:
        list(pool.map(partial(export_test, args.source, args.output, args.double), tests))


if __name__ == "__main__":
    main()
