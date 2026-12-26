"""Numbers, tables and figures of the document, from the files of a run."""

import csv
import json
import os
import re
import shutil
from dataclasses import dataclass
from pathlib import Path

import figures
import numpy as np
from checks import (
    Model,
    curve_change,
    curve_error,
    largest,
    log_strain,
    on_specimen,
    read_grid,
    read_series,
    reconstruct,
    section_forces,
)
from scipy.ndimage import binary_erosion

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
F = "c11", "c12", "c21", "c22"
TENSOR = "c11", "c22", "c12"
DISPLACEMENTS = "Ux", "Uy", "Uz"
FIELDS = "uniform", "total"
NAMES = {"uniform": "uniform virtual field", "total": "SBVFs"}
LOWEST = 1e-3  # plastic strain at which flow curves are first compared
SIGMA = 2.65  # points, the default width of the linear strain fit
AWAY = 8  # points, three times that: as far as the fit reaches
NEEDED = 0.6  # of a subset on the specimen, PARTIAL_SUBSET in scripts/dic/stereo.py


# --- Fits --------------------------------------------------------------------------------


@dataclass
class Fit:
    params: list[float]  # in the order of the law
    names: list[str]
    ssr: float
    agree: float  # largest relative difference in % between starts which converged
    failed: int  # starts which did not converge


def read_fit(folder: Path) -> Fit:
    with open(folder / "fits.csv") as file:
        rows = list(csv.DictReader(file))
    names = [n for n in rows[0] if f"start {n}" in rows[0]]
    good = [row for row in rows if row["converged"] == "true"]
    if not good:
        raise SystemExit(f"no start converged in {folder}")
    values = np.array([[float(row[n]) for n in names] for row in good])
    agree = 100 * float(np.abs(values / values[0] - 1).max())
    return Fit(
        values[0].tolist(), names, float(good[0]["SSR"]), agree, len(rows) - len(good)
    )


def read_work(path: Path) -> dict[str, np.ndarray]:
    """Columns as (steps, fields)."""
    with open(path) as file:
        rows = list(csv.DictReader(file))
    fields = 1 + max(int(row["field"]) for row in rows)
    return {
        name: np.array([float(row[name]) for row in rows]).reshape(-1, fields)
        for name in rows[0]
        if name not in ("step", "field")
    }


def correlation(work: dict[str, np.ndarray], params: list[float]) -> np.ndarray:
    """Of the parameters, to first order, for equal and independent residual errors."""
    columns = [v.ravel() for name, v in work.items() if name.startswith("d residual")]
    jacobian = np.stack(columns, 1) * params
    covariance = np.linalg.inv(jacobian.T @ jacobian)
    size = np.sqrt(np.diag(covariance))
    return covariance / np.outer(size, size)


# --- Tables ------------------------------------------------------------------------------


def table(head: list[str], rows: list[list[str]]) -> str:
    lines = [head, ["---"] * len(head), *rows]
    return "\n".join("| " + " | ".join(line) + " |" for line in lines)


def rms(values) -> float:
    values = np.asarray(values)
    return float(np.sqrt(np.nanmean(values**2)))


def without_motion(error: np.ndarray, x: np.ndarray, y: np.ndarray) -> list[float]:
    """RMS of each component of errors (steps, components, points), after the best plane
    of every step is taken out: vibration, tilt and even strain."""
    columns = np.stack([np.ones_like(x), x - x.mean(), y - y.mean()], 1)
    left = error - error @ np.linalg.pinv(columns).T @ columns.T
    return [rms(left[:, i]) for i in range(error.shape[1])]


def even_strain(error: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Strain 22 and 11 of the best plane of errors of U and V (steps, 2, points)."""
    columns = np.stack([np.ones_like(x), x - x.mean(), y - y.mean()], 1)
    slopes = error @ np.linalg.pinv(columns).T
    return np.stack([slopes[:, 1, 2], slopes[:, 0, 1]])


def rounded_down(value: float) -> float:
    """To two digits."""
    power = 10.0 ** (np.floor(np.log10(value)) - 1)
    return float(round(np.floor(value / power * (1 + 1e-9)) * power, 12))


def span(values) -> dict[str, float]:
    return {"low": float(min(values)), "high": float(max(values))}


# --- Everything --------------------------------------------------------------------------


class Evaluation:
    """`n` has the numbers for the document, `d` the fields for the figures. The steps
    follow the document, and each uses results of those before it."""

    def __init__(self, s: dict, out: Path, quick: bool = False):
        self.s, self.out, self.quick = s, out, quick
        self.seeds = s["measure"]["seeds"]
        self.first = f"noise{self.seeds[0]}"
        self.truth = [s["truth"][name] for name in ("y0", "k", "n")]
        self.n: dict = {
            "settings": s, "seeds_count": len(self.seeds), "first": self.first
        }  # fmt: skip
        self.d: dict = {
            "truth": self.truth, "settings": s, "out": out, "first": self.first,
        }  # fmt: skip
        self.limits: list[list[str]] = []
        self.expected: list[list[str]] = []
        self.fe()
        self.dic()
        self.images()
        self.strain()
        self.fits()
        self.stages()
        self.curves()
        self.work()
        self.wrong()
        self.n["table_limits"] = table(
            ["Exact data from the FE model", "Found", "Limit", ""], self.limits
        )
        self.n["table_expected"] = table(
            ["Measured data", "Found", "Expected", ""], self.expected
        )
        for name, rows in (("limits", self.limits), ("expected", self.expected)):
            good = sum("**" not in row[-1] for row in rows)
            self.n[f"{name}_met"], self.n[f"{name}_count"] = good, len(rows)
        self.n["missed"] = [r[0] for r in self.limits + self.expected if "**" in r[-1]]
        self.d["numbers"] = self.n

    def judge(self, what: str, value: float, name: str, unit: str, form: str) -> None:
        limit = self.s["limits"][name]
        said = "met" if value <= limit else "**missed**"
        self.limits.append([what, f"{value:{form}}{unit}", f"{limit:g}{unit}", said])

    def expect(self, what: str, values, range_, unit: str, form: str) -> bool:
        """`values` is a number or a list of which all must lie in the range."""
        values = np.atleast_1d(values)
        low, high = range_
        good = bool((values >= low).all() and (values <= high).all())
        said = "as expected" if good else "**not as expected**"
        if self.quick:  # the expectations are for the whole run
            said = "not judged"
        ends = sorted({f"{v:{form}}" for v in (values.min(), values.max())}, key=float)
        self.expected.append(
            [what, f"{' to '.join(ends)}{unit}", f"{low:g} to {high:g}{unit}", said]
        )
        return good

    # 1. Specimen and FE

    def fe(self) -> None:
        s, n, d = self.s, self.n, self.d
        folder = self.out / "fe/exact"
        x, y = read_grid(folder / "X.csv"), read_grid(folder / "Y.csv")
        valid = np.isfinite(x)
        force = np.loadtxt(folder / "FGlob.csv")
        model = self.model = Model(self.out / "fe/model.npz", s["every"])
        n["elements"], n["nodes"] = len(model.mesh.elements), len(model.mesh.nodes)
        n["steps"], n["increments"] = len(force), len(force) * s["fe"]["substeps"]
        n["force"], n["force_first"] = float(force.max()), float(force[0])
        n["exact_points"] = int(valid.sum())
        f = read_series(folder / "F", F)
        again = model.gradient(x, y, [-1])[0].reshape(4, *x.shape)
        n["fe_fields"] = float(np.nanmax(np.abs(again - f[-1])))
        self.judge("F calculated from the FE model file, against F in the dataset", n["fe_fields"], "fe_fields", "", ".0e")  # fmt: skip
        stress = read_series(folder / "stress", TENSOR)
        heights, sections = section_forces(s, x, y, f[-1], stress[-1])
        n["fe_sections"] = float(100 * np.abs(sections / force[-1] - 1).max())
        self.judge("Force through each section against the force of the grip", n["fe_sections"], "fe_sections", "%", ".2f")  # fmt: skip
        half = s["specimen"]["width"] / 2
        cuts = [[float(v) for v in cut.split(",")] for cut in s["specimen"]["cuts"]]
        n["ligament"] = 2 * half - sum(
            rx - (abs(x0) - half) for x0, _, rx, *_ in cuts[:2]
        )

        # Strains reached, from our own stress update at the true parameters.
        points = f[:, :, valid].transpose(0, 2, 1).reshape(len(f), -1, 2, 2)
        _, plastic, _ = reconstruct(s, self.truth, points)
        last = plastic[-1]
        n["p_quantile"] = float(np.quantile(last, 0.99))
        n["p_top"] = rounded_down(n["p_quantile"])
        self.range = d["range"] = (LOWEST, n["p_top"])
        n["curve_range"] = list(self.range)
        n["p_max"], n["p_median"] = float(last.max()), float(np.median(last))
        n["plastic_first"] = float(100 * (plastic[0] > 0).mean())
        n["area_1pc"] = float(100 * (last > 0.01).mean())
        n["area_5pc"] = float(100 * (last > 0.05).mean())
        field = np.full(x.shape, np.nan)
        field[valid] = last
        strain = read_series(folder / "strain", TENSOR)
        e11, e22, e12 = strain[-1][:, valid]
        middle, radius = (e11 + e22) / 2, np.hypot((e11 - e22) / 2, e12)
        n["strain_max"] = float(100 * (middle + radius).max())
        ratio = ((middle - radius) / (middle + radius))[last > 0.01]
        n["ratio_low"], n["ratio_high"] = map(float, np.quantile(ratio, [0.02, 0.98]))
        d |= {
            "exact_x": x, "exact_y": y, "force": force, "pull": model.pull,
            "sections": (heights, sections), "mesh": model.mesh,
            "exact_strain": strain[-1], "plastic": field,
        }  # fmt: skip

    # 3. DIC. Before the images, which need the size of a pixel and the motion.

    def dic(self) -> None:
        s, n, d, out = self.s, self.n, self.d, self.out
        setup = self.setup = json.loads((out / "images/setup.json").read_text())
        pixel = self.pixel = d["pixel"] = n["pixel"] = setup["mm_per_pixel"]
        n["camera"] = {k: setup[k] for k in ("angle_degrees", "distance_mm", "step")}
        level_folder = out / "images/exact_level"
        level = read_series(level_folder, DISPLACEMENTS)
        x, y = (read_grid(level_folder / f"{k}.csv") for k in "XY")
        # From the corner of the image to the middle of the specimen.
        self.middle = [(np.nanmin(v) + np.nanmax(v)) / 2 for v in (x, y)]
        x, y = d["x"], d["y"] = [v - m for v, m in zip((x, y), self.middle)]
        grid = self.grid = np.isfinite(x)
        outside = s["measure"]["outside"]
        used = self.used = d["used"] = slice(outside, len(grid) - outside)
        n["pitch"] = setup["step"] * pixel
        n["rows"], n["columns"] = grid.shape
        n["rows_used"] = grid.shape[0] - 2 * outside
        n["trim"] = f"{outside}:{len(grid) - outside},0:{grid.shape[1]}"
        n["points"], n["points_used"] = int(grid.sum()), int(grid[used].sum())
        n["height"], n["height_used"] = (
            n[name] * n["pitch"] for name in ("rows", "rows_used")
        )
        n["height_outside"] = outside * n["pitch"]
        inside = self.inside = binary_erosion(grid, np.ones((3, 3)))
        # The rows at the loaded ends are no edge of the specimen.
        edge = self.edge = (
            grid
            & ~binary_erosion(np.pad(grid, 1, mode="edge"), np.ones((3, 3)))[1:-1, 1:-1]
        )
        n["edge_points"] = int(edge.sum())
        n["moved"] = float(np.nanmax(np.abs(level[-1, :2])) / pixel)
        at = x[inside], y[inside]
        d["level"], d["dic_steps"], n["dic"] = level, {}, {}
        self.even = {}
        clean = None
        for name in ["clean", *(f"noise{seed}" for seed in self.seeds)]:
            measured = read_series(out / "dic" / name, DISPLACEMENTS)
            error = (measured - level) / pixel
            clean = measured if name == "clean" else clean
            n["dic"][name] = {
                "raw": [rms(error[:, i, inside]) for i in range(3)],
                "scatter": without_motion(error[:, :, inside], *at),
                "largest": [float(np.nanmax(np.abs(error[:, i]))) for i in range(3)],
                "edge": [rms(error[:, i, edge]) for i in range(3)],
                "noise": without_motion(
                    ((measured - clean) / pixel)[:, :, inside], *at
                ),
            }
            self.even[name] = even_strain(pixel * error[:, :2, inside], *at)
            d["dic_steps"][name] = [
                without_motion(e[None, :, inside], *at) for e in error
            ]
            if name in ("clean", self.first):
                d["measured" if name != "clean" else "measured_clean"] = measured[-1]
        found = n["dic"]
        noisy = [found[f"noise{seed}"] for seed in self.seeds]
        n["dic_worst"] = {
            part: np.max([v[part] for v in noisy], 0).tolist() for part in noisy[0]
        }
        n["dic_least"] = {
            part: np.min([v[part] for v in noisy], 0).tolist() for part in noisy[0]
        }
        n["dic_um"] = 1e3 * pixel * max(n["dic_worst"]["scatter"][:2])
        rows = []
        for i, axis in enumerate(
            ("U, across", "V, along the pull", "W, to the cameras")
        ):
            a, b, c = found["clean"], n["dic_least"], n["dic_worst"]
            rows.append(
                [axis, f"{a['scatter'][i]:.4f}", f"{a['edge'][i]:.4f}"]
                + [_range(b[k][i], c[k][i], ".4f") for k in ("scatter", "raw", "edge")]
            )
        n["table_dic"] = table(
            [
                "Error, pixels RMS",
                "No noise, inside",
                "No noise, at the edges",
                "Noise, inside",
                "Noise, inside, with the motion of the image",
                "Noise, at the edges",
            ],
            rows,
        )
        ranges = s["expected"]
        self.expect("Displacements U and V by DIC without noise", found["clean"]["scatter"][:2], ranges["dic_clean_uv"], " pixels", ".4f")  # fmt: skip
        self.expect("Displacements U and V by DIC with noise, every seed", [v for k in noisy for v in k["scatter"][:2]], ranges["dic_noise_uv"], " pixels", ".4f")  # fmt: skip
        self.expect("Displacement W by DIC with noise, every seed", [k["scatter"][2] for k in noisy], ranges["dic_noise_w"], " pixels", ".3f")  # fmt: skip

        unloaded = read_series(out / f"dic/{self.first}_unloaded", DISPLACEMENTS)
        d["unloaded"] = unloaded = unloaded / pixel
        n["rest"] = without_motion(unloaded[:, :, inside], *at)
        n["rest_shared"] = without_motion(unloaded[:, :, inside].mean(0)[None], *at)
        # Where DIC has no point of its own, so that the value comes from its neighbours.
        mask = figures.read_image(out / "images/mask.png") > 127
        d["mask"], subset = mask, s["dic"]["subset"]
        part = on_specimen(mask, subset)
        column, row = _project(
            setup, mask.shape, *(v + m for v, m in zip((x, y), self.middle))
        )
        d["share"] = np.full(grid.shape, np.nan)
        d["share"][grid] = part[row[grid], column[grid]]
        n["extrapolated"] = int((d["share"][grid] < NEEDED).sum())
        n["needed"] = 100 * NEEDED
        log = (out / f"logs/dic_{self.first}.log").read_text()
        poses = re.search(r"calibration from (\d+) of \d+ poses, error ([\d.]+)", log)
        n["calibration"] = float(poses[2])
        self.compare_published()

    def compare_published(self) -> None:
        """Our fields of the published seed against those in the dataset, which are rounded
        to 7 digits."""
        folder, n = self.out / "fe/noisy", self.n
        same = self.s["every"] == 1 and self.first == "noise1" and folder.exists()
        n["published_shift"] = float("nan")
        if same and read_grid(folder / "X.csv").shape == self.grid.shape:
            names = DISPLACEMENTS[:2]
            ours = read_series(self.out / "dic/noise1", names)
            theirs = read_series(folder, names)
            digits = np.vectorize(lambda v: float(f"{v:.7g}"))
            ok = np.isfinite(theirs)
            n["published_shift"] = float(np.abs(digits(ours[ok]) - theirs[ok]).max())

    # 2. Images

    def images(self) -> None:
        from camera import record

        s, n, d = self.s, self.n, self.d
        noise, last = s["noise"], n["steps"]
        d["recorded"] = {}
        for camera in (0, 1):
            for step in (0, last):
                path = self.out / f"images/cam{camera}_{step:02d}.tiff"
                random = np.random.default_rng([self.seeds[0], camera, 0, step])
                d["recorded"][camera, step] = record(
                    figures.read_image(path) / 256,
                    (noise["a"], noise["b"]),
                    random,
                    noise["vibration"],
                )
        first = d["recorded"][0, 0]
        n["image"] = {"height": first.shape[0], "width": first.shape[1]}
        n["images_count"] = 2 * (last + 1)
        grey = first[d["mask"]].astype(float)
        dark, bright = np.quantile(grey, [0.05, 0.95])
        n["grey"] = {
            "mean": float(grey.mean()), "dark": float(dark), "bright": float(bright),
            "noise_dark": float(np.sqrt(noise["a"] + noise["b"] * dark)),
            "noise_bright": float(np.sqrt(noise["a"] + noise["b"] * bright)),
        }  # fmt: skip

    # 4. Strain

    def strain(self) -> None:
        s, n, d, used = self.s, self.n, self.d, self.used
        fits = self.out / "vfm"
        x, y = d["x"][used], d["y"][used]
        true = d["strain"] = log_strain(self.model.gradient(x, y))
        found = {
            name: read_series(fits / name / "total/strain", TENSOR)
            for name in ("displacements", "displacements_narrow", "clean", "cropped", self.first)
        }  # fmt: skip
        d["strain_dic"] = found[self.first]
        # Farther from notches and sides than the fit reaches. At the loaded ends the rows
        # outside the region give it data.
        deep = binary_erosion(self.grid, np.ones((2 * AWAY + 1,) * 2))[used]
        inside, edge = self.inside[used], self.edge[used]
        n["sigma"], n["sigma_mm"] = SIGMA, SIGMA * n["pitch"]
        n["window"] = 2 * int(np.ceil(3 * SIGMA)) + 1
        n["away"] = AWAY * n["pitch"]
        n["deep_part"] = float(100 * deep.sum() / self.grid[used].sum())
        n["strain"] = {}
        for name, values in found.items():
            error = 1e6 * (values[-1] - true[-1])
            n["strain"][name] = {
                "all": [rms(e) for e in error],
                "deep": [rms(e[deep]) for e in error],
                "edge": [rms(e[edge]) for e in error],
                "largest": [float(np.nanmax(np.abs(e))) for e in error],
            }
        n["strain_first"] = n["strain"][self.first]
        titles = {
            "displacements": "Exact displacements",
            "clean": "DIC without noise",
            self.first: f"DIC with noise, seed {self.seeds[0]}",
            "displacements_narrow": "Exact displacements, narrower strain fit",
        }
        n["table_strain"] = table(
            [
                "Strain 22 calculated from",
                "All points",
                f"More than {n['away']:.1f} mm from the edges",
                "At the edges",
                "Largest error",
            ],
            [
                [title]
                + [f"{n['strain'][name][k][1]:.0f}" for k in ("all", "deep", "edge", "largest")]
                for name, title in titles.items()
            ],
        )  # fmt: skip
        n["edge_ratio"] = n["strain_first"]["edge"][1] / n["strain_first"]["deep"][1]
        n["strain_top"] = float(np.round(1e6 * np.nanmax(true[-1, 1]), -4))
        first, exact = n["strain_first"], n["strain"]["displacements"]
        ranges = s["expected"]
        self.expect(f"Strain 22, noise seed {self.seeds[0]}, last load step", first["all"][1], ranges["strain"], " microstrain", ".0f")  # fmt: skip
        self.expect("That, divided by the same from exact displacements", first["all"][1] / exact["all"][1], ranges["strain_noise_share"], "", ".3f")  # fmt: skip
        self.expect("Error of strain 22 at the edges, divided by that far from them", n["edge_ratio"], ranges["strain_edge_ratio"], "", ".1f")  # fmt: skip

        # What the rows outside the region are good for.
        both = [
            np.sqrt(np.nanmean((1e6 * (found[k][-1, 1] - true[-1, 1])) ** 2, 1))
            for k in ("displacements", "cropped")
        ]
        d["rows"] = np.nanmean(y, 1), *both
        n["end_rows"] = {
            "with": rms(both[0][[0, -1]]), "without": rms(both[1][[0, -1]])
        }  # fmt: skip

        # Noise of F alone: both sides come through the same strain fit.
        f = [
            read_series(fits / k / "total/F", F) for k in (self.first, "displacements")
        ]
        noise = 1e6 * (f[0] - f[1])
        near = self.grid[used] & ~deep
        n["f_noise"] = {
            name: span([rms(noise[:, i, where]) for i in range(4)])
            for name, where in (("deep", deep), ("near", near), ("inside", inside))
        }
        n["yield_strain"] = 1e6 * self.truth[0] / s["elastic"]["youngs_modulus"]
        if np.isfinite(n["published_shift"]):
            theirs = read_series(self.out / "fe/noisy/F", F)[:, :, used]
            n["published_f"] = float(np.nanmax(np.abs(f[0] - theirs)))
        else:
            n["published_f"] = float("nan")

    # 5. Identification

    def fits(self) -> None:
        n, fits = self.n, self.out / "vfm"
        n["fits"], n["curve"], n["curve_max"] = {}, {}, {}
        for path in sorted(fits.glob("*/*/fits.csv")):
            folder = path.parent
            fit, residual = read_fit(folder), _residual(folder)
            name = f"{folder.parent.name}_{folder.name}"
            n["fits"][name] = vars(fit) | {
                "residual": rms(residual), "worst": float(np.abs(residual).max())
            }  # fmt: skip
            if len(fit.params) == 3:
                n["curve"][name] = curve_error(fit.params, self.truth, self.range)
                n["curve_max"][name] = largest(fit.params, self.truth, self.range)
        # Short names for the text.
        for part in ("", "_unloaded", "_bending"):
            for kind in FIELDS:
                for values in (n["fits"], n["curve"], n["curve_max"]):
                    values[f"first{part}_{kind}"] = values[f"{self.first}{part}_{kind}"]
        n["starts_agree"] = max(v["agree"] for v in n["fits"].values())
        n["starts_failed"] = sum(v["failed"] for v in n["fits"].values())
        n["fits_count"] = len(list(fits.glob("*/*/fits.csv")))
        rows = [["**True material**", "", *self.params(self.truth, "**"), "", ""]]
        main = [("exact", "Exact F")]
        main += [(f"noise{k}", f"DIC with noise, seed {k}") for k in self.seeds]
        for kind in FIELDS:
            for name, title in main:
                key = f"{name}_{kind}"
                rows.append(
                    [title, NAMES[kind], *self.params(n["fits"][key]["params"])]
                    + [f"{n['curve'][key]:.2f}", f"{n['curve_max'][key]:.2f}"]
                )
        n["table_fits"] = table(
            ["Data", "Virtual fields", "Y0, MPa", "K, MPa", "n",
             "Error of the flow curve, % RMS", "Largest error, %"], rows,
        )  # fmt: skip
        for kind in FIELDS:
            self.judge(f"Flow curve from exact F, {NAMES[kind]}", n["curve"][f"exact_{kind}"], "curve_exact", "%", ".3f")  # fmt: skip
        n["strip_curve"] = max(n["curve"][f"strip_{kind}"] for kind in FIELDS)
        self.judge("Flow curve from a plain strip calculated by hand", n["strip_curve"], "curve_strip", "%", ".0e")  # fmt: skip
        if "published_uniform" in n["curve"]:
            n["published_change"] = max(
                largest(n["fits"][f"noise1_{k}"]["params"], n["fits"][f"published_{k}"]["params"], self.range)
                for k in FIELDS
            )  # fmt: skip
        else:
            n["published_change"] = float("nan")
            for kind in FIELDS:
                n["curve"][f"published_{kind}"] = float("nan")
        n["time"] = {
            kind: _times(self.out / f"logs/time_{kind}.log") for kind in FIELDS
        }

    @staticmethod
    def params(values, mark: str = "") -> list[str]:
        forms = ".2f", ".1f", ".4f"
        return [f"{mark}{v:{form}}{mark}" for v, form in zip(values, forms)]

    # 6. Where the error enters

    def stages(self) -> None:
        n, ranges = self.n, self.s["expected"]
        curve = n["curve"]
        n["noise_curve"] = {}
        for part in ("", "_unloaded", "_bending"):
            for kind in FIELDS:
                values = [curve[f"noise{k}{part}_{kind}"] for k in self.seeds]
                n["noise_curve"][f"{kind}{part}"] = span(values) | {
                    "mean": float(np.mean(values))
                }
        rows = [
            [title, *(f"{curve[f'{name}_{kind}']:.2f}" for kind in FIELDS)]
            for name, title in (
                ("exact", "exact F from the FE model"),
                ("displacements", "exact displacements from the FE model"),
                ("clean", "DIC on images without noise"),
            )
        ]
        rows.append(
            ["DIC on images with noise"]
            + [_range(n["noise_curve"][k]["low"], n["noise_curve"][k]["high"], ".2f") for k in FIELDS]
        )  # fmt: skip
        n["table_stages"] = table(
            ["The identification starts from", "Uniform virtual field", "SBVFs"], rows
        )
        n["bending_change"] = max(
            abs(curve[f"noise{k}_bending_{kind}"] - curve[f"noise{k}_{kind}"])
            for k in self.seeds
            for kind in FIELDS
        )
        n["spread"], n["scatter_y"] = {}, {}
        for kind in FIELDS:
            params = [n["fits"][f"noise{k}_{kind}"]["params"] for k in self.seeds]
            n["spread"][kind] = max(
                curve_error(a, b, self.range) for a in params for b in params
            )
        for kind in FIELDS:
            self.expect(f"Flow curve from exact displacements, {NAMES[kind]}", curve[f"displacements_{kind}"], ranges[f"curve_displacements_{kind}"], "%", ".2f")  # fmt: skip
        n["clean_change"] = {
            kind: abs(curve[f"clean_{kind}"] - curve[f"displacements_{kind}"])
            for kind in FIELDS
        }
        self.expect("Change of that error with DIC without noise", list(n["clean_change"].values()), ranges["curve_clean_change"], " points", ".2f")  # fmt: skip
        self.expect("Flow curves of any two noise seeds, largest difference", list(n["spread"].values()), ranges["curve_spread"], "%", ".2f")  # fmt: skip
        n["narrow_ratio"] = {
            kind: curve[f"displacements_narrow_{kind}"] / curve[f"displacements_{kind}"]
            for kind in FIELDS
        }
        self.expect("Error with a narrow strain fit, divided by that with the default, exact displacements", list(n["narrow_ratio"].values()), ranges["narrow_ratio"], "", ".2f")  # fmt: skip
        n["narrow_y0"] = n["fits"]["noise_narrow_uniform"]["params"][0] - self.truth[0]
        self.expect("Yield stress Y0 too high with a narrow strain fit and noise, uniform virtual field", n["narrow_y0"], ranges["narrow_noise_y0"], " MPa", ".1f")  # fmt: skip

    # 7. The flow curve

    def curves(self) -> None:
        n, fits = self.n, self.out / "vfm"
        n["correlation"] = {}
        for kind, file in (("uniform", "uniform"), ("total", "sensitivity")):
            work = read_work(fits / self.first / kind / f"work_{file}.csv")
            c = correlation(work, n["fits"][f"first_{kind}"]["params"])
            n["correlation"][kind] = {
                "Y0-K": float(c[0, 1]), "Y0-n": float(c[0, 2]), "K-n": float(c[1, 2])
            }  # fmt: skip
        rows, base = [], n["fits"]["first_uniform"]["params"]
        for name, title in (
            ("n_low", "n held too low"), ("first", "n found"), ("n_high", "n held too high")
        ):  # fmt: skip
            fit = n["fits"][f"{name}_uniform"]
            change = curve_error(fit["params"], base, self.range)
            rows.append(
                [title, *self.params(fit["params"]), f"{fit['residual']:.1f}"]
                + ["" if name == "first" else f"{change:.2f}"]
            )
            n[f"{name}_change"] = change
            n[f"{name}_k_size"] = 100 * abs(fit["params"][1] / base[1] - 1)
            n[f"{name}_k"] = 100 * (fit["params"][1] / base[1] - 1)
        n["table_n"] = table(
            ["", "Y0, MPa", "K, MPa", "n", "Residual, N RMS",
             "Change of the flow curve, % RMS"], rows,
        )  # fmt: skip
        for kind in FIELDS:
            found = np.array(
                [n["fits"][f"noise{k}_{kind}"]["params"] for k in self.seeds]
            )
            n["scatter_y"][kind] = {
                name: float(100 * np.ptp(found[:, i]) / self.truth[i])
                for i, name in enumerate(("Y0", "K", "n"))
            }

    # 8. Virtual work

    def work(self) -> None:
        s, n, d, fits = self.s, self.n, self.d, self.out / "vfm"
        d["work"] = {
            name: read_work(fits / name / "uniform/work_uniform.csv")
            for name in ("exact", "displacements", self.first)
        }
        d["work_total"] = {
            name: read_work(fits / name / "total/work_sensitivity.csv")
            for name in ("exact", self.first)
        }
        d["residuals"] = {
            name: _residual(fits / name / "uniform")
            for name in ("wrong_linear", *(f"noise{k}" for k in self.seeds))
        }
        found = [n["fits"][f"noise{k}_uniform"]["residual"] for k in self.seeds]
        n["residual"] = span(found)
        n["residual_percent"] = span([100 * v / n["force"] for v in found])
        n["residual_first"] = float(d["residuals"][self.first][0])
        self.even_strain()

        # The independent stress update, at the parameters which were found.
        folder = fits / "exact/total"
        f = read_series(folder / "F", F)
        ok = np.isfinite(f).all((0, 1))
        f = f[:, :, ok].transpose(0, 2, 1).reshape(len(f), -1, 2, 2)
        own, _, p22 = reconstruct(s, n["fits"]["exact_total"]["params"], f)
        rust = read_series(folder / "stress", TENSOR)[:, :, ok]
        n["stress"] = float(np.abs(own - rust).max())
        area, y = read_grid(folder / "area.csv")[ok], read_grid(folder / "Y.csv")
        height = np.nanmax(y) - np.nanmin(y)
        height *= 1 + 1 / (np.isfinite(y).any(1).sum() - 1)
        work = read_work(folder / "work_uniform.csv")["internal"][:, 0]
        n["work"] = float(100 * np.abs(p22 @ area / height / work - 1).max())
        self.judge("Stress at every point against a second program", n["stress"], "stress", " MPa", ".0e")  # fmt: skip

    def even_strain(self) -> None:
        """An error of the strain which is the same at all points of an image, and the
        force which it gives while the sheet is elastic."""
        s, n, d = self.s, self.n, self.d
        e, nu = s["elastic"]["youngs_modulus"], s["elastic"]["poisson_ratio"]
        used = self.grid[self.used]
        section = used.sum(1).mean() * n["pitch"] * s["specimen"]["thickness"]
        agree, force = [], {}
        for name in (f"noise{k}" for k in self.seeds):
            along, across = self.even[name]
            force[name] = e / (1 - nu**2) * (along + nu * across) * section
            changes = np.diff(force[name]), np.diff(d["residuals"][name])
            agree.append(float(np.corrcoef(*changes)[0, 1]))
        worst = int(np.abs(d["residuals"][self.first]).argmax())
        n["even"] = {
            "strain": 1e6 * rms([self.even[f"noise{k}"][0] for k in self.seeds]),
            "clean": 1e6 * rms(self.even["clean"][0]),
            "agree": min(agree),
            "step": worst + 1,
            "force": float(force[self.first][worst]),
            "residual": float(d["residuals"][self.first][worst]),
        }

    # 9. Wrong inputs

    def wrong(self) -> None:
        s, n, d, fits, range_ = self.s, self.n, self.d, self.n["fits"], self.range
        ranges, right = s["wrong"], fits["first_total"]["params"]
        p, force = curve_change(fits["wrong_force_total"]["params"], right, range_)
        p, both = curve_change(fits["wrong_force_and_e_total"]["params"], right, range_)
        p, small = curve_change(fits["wrong_small_total"]["params"], right, range_)
        late = p >= 0.02
        n["wrong_force"] = {
            "percent": 100 * (ranges["force_factor"] - 1),
            "late": span(force[late]), "early": span(force[~late]),
            "residual": fits["wrong_force_uniform"]["residual"],
        }  # fmt: skip
        n["wrong_both"] = span(both)
        one = 100 * (np.exp(-p) - 1)
        n["wrong_small"] = {
            "end": float(small[-1]), "one": float(one[-1]),
            "ratio": fits["wrong_small_uniform"]["residual"] / fits["first_uniform"]["residual"],
        }  # fmt: skip
        n["wrong_small_size"] = abs(n["wrong_small"]["end"])
        _, strip = curve_change(
            fits["strip_small_uniform"]["params"], self.truth, range_
        )
        n["strip_small"] = float(strip[-1])
        linear = fits["wrong_linear_uniform"]
        n["wrong_linear"] = {
            "percent": 100 * linear["residual"] / n["force"],
            "ratio": linear["residual"] / fits["first_uniform"]["residual"],
        }
        factor = ranges["force_factor"]
        rows = []

        def row(what: str, compared: str, value, name: str, unit: str, form: str):
            self.expect(f"{what}: {compared}", value, ranges[name], unit, form)
            rows.append([what, compared, *self.expected.pop()[1:]])

        force_title = f"Force multiplied by {factor:g}"
        both_title = f"Force and E multiplied by {factor:g}"
        curve_from = f"flow curve, plastic strain from {LOWEST:g}"
        row(force_title, f"flow curve, plastic strain from 0.02 to {range_[1]:g}", force[late], "force_shift", "%", "+.2f")  # fmt: skip
        row(force_title, "flow curve below 0.02, largest change", force[~late].max(), "force_shift_start", "%", "+.2f")  # fmt: skip
        row(both_title, f"{curve_from} to {range_[1]:g}", both, "force_and_e_shift", "%", "+.3f")  # fmt: skip
        row("Small strain formulation", f"flow curve at a plastic strain of {range_[1]:g}", small[-1], "small_strain_end", "%", "+.1f")  # fmt: skip
        row("Small strain formulation", "residual, divided by that of the right input", n["wrong_small"]["ratio"], "small_strain_residual", "", ".2f")  # fmt: skip
        row("Linear hardening", "residual, part of the largest force", n["wrong_linear"]["percent"], "linear_residual", "%", ".2f")  # fmt: skip
        row("Linear hardening", "residual, divided by that of the right input", n["wrong_linear"]["ratio"], "linear_ratio", "", ".1f")  # fmt: skip
        n["table_wrong"] = table(
            ["What is wrong", "What we compare", "Found", "Expected", ""], rows
        )
        n["wrong_met"] = sum("**" not in r[-1] for r in rows)
        n["wrong_count"] = len(rows)
        n["wrong_missed"] = [f"{r[0]}: {r[1]}" for r in rows if "**" in r[-1]]
        d["wrong"] = {"force": (p, force), "small": (p, small), "one": (p, one)}


def _range(low: float, high: float, form: str) -> str:
    a, b = f"{low:{form}}", f"{high:{form}}"
    return a if a == b else f"{a} to {b}"


def _residual(folder: Path) -> np.ndarray:
    """In N at every step: internal minus external work of the uniform field."""
    work = read_work(folder / "work_uniform.csv")
    return (work["internal"] - work["external"])[:, 0]


def _times(log: Path) -> dict[str, float]:
    """Milliseconds of one identification from the first starting point: minimum and median."""
    row = next(li for li in log.read_text().splitlines() if li.startswith("300, 1000"))
    low, middle = map(float, row.split()[-2:])
    return {"min_ms": low, "median_ms": middle}


def _project(setup: dict, shape, x: np.ndarray, y: np.ndarray):
    """Pixels of undeformed points in the first camera, which is turned by minus half the
    angle about the vertical axis, see `Rig` in scripts/dic/stereo.py."""
    a = np.radians(setup["angle_degrees"] / 2)
    size, distance = setup["mm_per_pixel"], setup["distance_mm"]
    middle = (np.array(shape[::-1]) - 1) / 2
    away = np.nan_to_num(x - middle[0] * size), np.nan_to_num(y - middle[1] * size)
    # Exact for points in the plane of the sheet; the sign of the turn is fixed by the
    # marks, whose pixels are known.
    best = None
    for sign in (1, -1):
        depth = distance + sign * away[0] * np.sin(a)
        column = setup["focal_pixels"] * away[0] * np.cos(a) / depth + middle[0]
        row = setup["focal_pixels"] * away[1] / depth + middle[1]
        marks = np.array(setup["marks_mm"])
        near = [np.nanargmin(np.hypot(x - m[0], y - m[1])) for m in marks]
        seen = np.stack([column.flat[near], row.flat[near]], 1)
        miss = np.abs(seen - setup["marks_pixels"]).max()
        if best is None or miss < best[0]:
            best = miss, column, row
    if best[0] > 0.5:
        raise SystemExit("points and marks do not match")
    return tuple(
        np.clip(np.rint(v).astype(int), 0, n - 1) for v, n in zip(best[1:], shape[::-1])
    )


# --- The document ------------------------------------------------------------------------


def fill(template: str, numbers: dict) -> str:
    """Replace `{{a.b.0}}` or `{{a.b:.2f}}` by the number with that path."""

    def value(match: re.Match) -> str:
        path, _, form = match[1].strip().partition(":")
        found = numbers
        for part in path.split("."):
            found = found[int(part) if isinstance(found, list) else part]
        return format(found, form)

    return re.sub(r"\{\{(.+?)\}\}", value, template)


def computer() -> str:
    """Processor, cores and memory of this machine, for the times. Linux only."""
    try:
        text = Path("/proc/cpuinfo").read_text()
        name = re.search(r"model name\s*: (.+)", text)[1]
        cores = int(re.search(r"cpu cores\s*: (\d+)", text)[1])
        memory = int(Path("/proc/meminfo").read_text().split()[1]) / 1024**2
    except (OSError, TypeError):
        return "a computer which we could not identify"
    name = re.sub(r"\((R|TM)\)| \d+-Core Processor| CPU.*", "", name)
    return f"{name} with {cores} cores, {os.cpu_count()} threads and {memory:.0f} GB of memory"


STAGE_TITLES = {
    "fe": "FE model and exact fields",
    "images": "Images",
    "dic": "Calibration and DIC",
    "vfm": "Strain and identification",
}


def make_report(
    s: dict, out: Path, seconds: dict[str, float], published: bool, quick: bool
) -> Path:
    found = Evaluation(s, out, quick)
    n, d = found.n, found.d
    n["minutes"] = sum(seconds.values()) / 60
    n["computer"] = computer()
    n["table_times"] = table(
        ["Stage", "Minutes"],
        [[STAGE_TITLES[k], f"{v / 60:.1f}"] for k, v in seconds.items()]
        + [["All", f"{n['minutes']:.1f}"]],
    )
    kind = "a quick run" if quick else "a run with other settings or another folder"
    n["note"] = (
        ""
        if published
        else f"> **This is not the published page**, but {kind}. Numbers, tables and "
        "figures are of this run. The sentences between them were written for the published "
        "run and may not fit.\n"
    )
    pictures = out / "report/demonstrator"
    shutil.rmtree(pictures, ignore_errors=True)
    pictures.mkdir(parents=True)
    figures.draw_all(d, pictures)
    document = out / "report/demonstrator.md"
    document.write_text(fill((HERE / "template.md").read_text(), n))
    kept = {
        name: value
        for name, value in n.items()
        if name not in ("settings", "note") and not name.startswith("table_")
    }
    (pictures / "results.json").write_text(json.dumps(kept, indent=1) + "\n")
    if published:
        target = ROOT / "docs/demonstrator"
        target.mkdir(exist_ok=True)
        # Only what an earlier run wrote.
        for old in (*target.glob("*.png"), *target.glob("*.json")):
            old.unlink()
        for file in pictures.iterdir():
            shutil.copyfile(file, target / file.name)
        shutil.copyfile(document, ROOT / "docs/demonstrator.md")
        document = ROOT / "docs/demonstrator.md"
    print(f"\n{n['table_limits']}\n\n{n['table_expected']}\n\n{n['table_wrong']}\n")
    print(f"{n['table_stages']}\n")
    return document
