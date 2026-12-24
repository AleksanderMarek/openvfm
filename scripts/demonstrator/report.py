"""Numbers, tables and figures of the document, from the files of a run."""

import csv
import json
import re
import shutil
from dataclasses import dataclass
from pathlib import Path

import figures
import numpy as np
from checks import (
    curve_change,
    largest,
    on_specimen,
    read_grid,
    read_series,
    reconstruct,
    section_forces,
    strain_of_meshes,
    yield_stress,
)
from fe import Mesh
from scipy.ndimage import binary_erosion

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
F = "c11", "c12", "c21", "c22"
TENSOR = "c11", "c22", "c12"
DISPLACEMENTS = "Ux", "Uy", "Uz"
FIELDS = "uniform", "total"
LOWEST = 1e-3  # plastic strain at which flow curves are first compared
AWAY = 8  # points, three times the default width of the fit
NEAR = 1.0  # mm from the outline, where strain of the two meshes is judged apart
SUBSET = 21  # pixels, of DIC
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


# --- Everything --------------------------------------------------------------------------


def evaluate(s: dict, out: Path) -> tuple[dict, dict]:
    """Numbers for the document, and fields for the figures."""
    limits, predictions = s["tolerances"], s["predictions"]
    seeds = s["noise"]["seeds"]
    truth = [s["truth"][name] for name in ("y0", "k", "n")]
    n: dict = {"tolerances": limits, "settings": s}  # numbers
    d: dict = {"truth": truth, "settings": s}  # data of the figures
    met: list[list[str]] = []

    def judge(what: str, value: float, limit: float, unit: str, digits: int) -> None:
        met.append(
            [
                what,
                f"{value:.{digits}f} {unit}",
                f"{limit:g} {unit}",
                "met" if value <= limit else "**missed**",
            ]
        )

    # FE
    exact = out / "fe/exact"
    x, y = read_grid(exact / "X.csv"), read_grid(exact / "Y.csv")
    valid = np.isfinite(x)
    force = np.loadtxt(exact / "FGlob.csv")
    coarse = np.loadtxt(out / "fe/coarse/FGlob.csv")
    f_exact = read_series(exact / "F", F)
    strain = read_series(exact / "strain", TENSOR)
    model = json.loads((exact / "model.json").read_text())
    n["elements"] = model["elements"]
    n["elements_coarse"] = json.loads((out / "fe/coarse/model.json").read_text())[
        "elements"
    ]
    n["points"], n["steps"] = int(valid.sum()), len(force)
    n["force"] = float(force.max())
    n["pitch"] = model["pitch"]
    n["fe_meshes"] = float(100 * np.abs(coarse / force - 1).max())
    n["fe_meshes_last"] = float(100 * (coarse[-1] / force[-1] - 1))
    strip = {k: np.array(v) for k, v in _json(out / "fe/strip/strip.json").items()}
    n["fe_strip"] = float(100 * np.abs(strip["calculix"] / strip["hand"] - 1).max())
    mesh = dict(np.load(out / "fe/work/mesh.npz"))
    other = np.array(
        [
            read_grid(out / f"fe/coarse_exact/strain/{name}/{len(force) - 1}.csv")
            for name in TENSOR
        ]
    )
    meshes = n["fe_strain"] = strain_of_meshes(
        x, y, strain[-1], other, Mesh(**mesh), NEAR
    )
    n["table_fe_strain"] = table(
        ["Region", "Points", "Strain 22, RMS", "Largest", "11, RMS", "12, RMS"],
        [
            [title, str(meshes[name]["points"])]
            + [
                f"{1e6 * v:.0f}"
                for v in (
                    meshes[name]["rms"][1],
                    meshes[name]["max"][1],
                    meshes[name]["rms"][0],
                    meshes[name]["rms"][2],
                )
            ]
            for name, title in (
                ("inside", "Inside"),
                ("near", f"Within {NEAR:g} mm of the outline"),
                ("all", "All points"),
            )
        ],
    )
    stress = read_series(exact / "stress", TENSOR)
    heights, sections = section_forces(s, x, y, f_exact[-1], stress[-1])
    n["fe_sections"] = float(100 * np.abs(sections / force[-1] - 1).max())
    n["fe_sections_mean"] = float(100 * (sections.mean() / force[-1] - 1))
    d |= {
        "x": x, "y": y, "force": force, "coarse": coarse, "strip": strip,
        "pull": np.array(model["pull"]), "sections": (heights, sections),
        "mesh": mesh, "strain": strain,
    }  # fmt: skip
    judge("FE: plain strip against hand calculation, force", n["fe_strip"], limits["fe_strip"], "%", 3)  # fmt: skip
    judge("FE: force of the two meshes", n["fe_meshes"], limits["fe_meshes"], "%", 3)
    for name, where in (("inside", "inside"), ("near", "near the outline")):
        judge(f"FE: strain 22 of the two meshes, {where}, last step, RMS", 1e6 * meshes[name]["rms"][1], 1e6 * limits[f"fe_strain_{name}"], "x 1e-6", 0)  # fmt: skip
    judge("FE: force through every section against the reaction", n["fe_sections"], limits["fe_sections"], "%", 2)  # fmt: skip

    # Strains reached, from our own stress update at the true parameters.
    def points_of(f: np.ndarray) -> np.ndarray:
        return f[:, :, valid].transpose(0, 2, 1).reshape(len(f), -1, 2, 2)

    _, plastic, _ = reconstruct(s, truth, points_of(f_exact))
    top = float(np.quantile(plastic[-1], 0.99))
    range_ = d["range"] = (LOWEST, top)
    n["p_top"], n["p_max"] = top, float(plastic[-1].max())
    n["p_median"] = float(np.median(plastic[-1]))
    n["area_1pc"] = float(100 * (plastic[-1] > 0.01).mean())
    d["plastic"] = np.full(x.shape, np.nan)
    d["plastic"][valid] = plastic[-1]
    e11, e22, e12 = strain[-1][:, valid]
    middle, radius = (e11 + e22) / 2, np.hypot((e11 - e22) / 2, e12)
    ratio = ((middle - radius) / (middle + radius))[plastic[-1] > 0.01]
    n["ratio_low"], n["ratio_high"] = map(float, np.quantile(ratio, [0.02, 0.98]))
    n["strain_max"] = float((middle + radius).max())

    # DIC
    pixel = d["pixel"] = n["pixel"] = _json(out / "images/setup.json")["mm_per_pixel"]
    level = read_series(out / "images/exact_level", DISPLACEMENTS)
    grid = np.isfinite(read_grid(out / "images/exact_level/X.csv"))
    inside = binary_erosion(grid, np.ones((3, 3)))
    edge = grid & ~inside
    if grid.shape != valid.shape:
        raise SystemExit("the grids of FE and DIC differ")
    d["grid"], d["level"] = grid, level
    names = ["clean", *(f"noise{seed}" for seed in seeds)]
    n["dic"], d["dic_steps"], rows = {}, {}, []
    at = x[inside], y[inside]
    n["scatter"] = {}
    for name in names:
        measured = read_series(out / "dic" / name, DISPLACEMENTS)
        error = (measured - level) / pixel
        parts = {"interior": error[:, :, inside], "edge": error[:, :, edge]}
        n["dic"][name] = {
            part: {
                "bias": [float(values[:, i].mean()) for i in range(3)],
                "rms": [rms(values[:, i]) for i in range(3)],
                "max": [float(np.abs(values[:, i]).max()) for i in range(3)],
            }
            for part, values in parts.items()
        }
        n["scatter"][name] = without_motion(parts["interior"], *at)
        for i, axis in enumerate("UVW"):
            a, b = n["dic"][name]["interior"], n["dic"][name]["edge"]
            rows.append(
                [
                    _title(name), axis, f"{a['bias'][i]:+.4f}", f"{a['rms'][i]:.4f}",
                    f"{a['max'][i]:.3f}", f"{b['rms'][i]:.4f}", f"{b['max'][i]:.3f}",
                ]
            )  # fmt: skip
        d["dic_steps"][name] = np.sqrt((parts["interior"] ** 2).mean(2))
        if name in ("clean", f"noise{seeds[0]}"):
            d["measured" if name != "clean" else "measured_clean"] = measured
    n["table_dic"] = table(
        ["Images", "", "Bias", "RMS", "Largest", "RMS at edges", "Largest at edges"],
        rows,
    )
    clean = n["dic"]["clean"]["interior"]["rms"]
    judge("DIC without noise: U and V, interior", max(clean[:2]), limits["dic_clean_uv"], "pixels", 4)  # fmt: skip
    judge(
        "DIC without noise: W, interior", clean[2], limits["dic_clean_w"], "pixels", 4
    )
    noisy = np.array([n["dic"][f"noise{k}"]["interior"]["rms"] for k in seeds]).max(0)
    judge("DIC with noise: U and V, interior, worst seed", max(noisy[:2]), limits["dic_noise_uv"], "pixels", 4)  # fmt: skip
    judge("DIC with noise: W, interior, worst seed", noisy[2], limits["dic_noise_w"], "pixels", 4)  # fmt: skip

    first = f"noise{seeds[0]}"
    unloaded = read_series(out / f"dic/{first}_unloaded", DISPLACEMENTS) / pixel
    n["floor"] = [rms(unloaded[:, i][:, inside]) for i in range(3)]
    n["floor_shared"] = [rms(unloaded[:, i][:, inside].mean(0)) for i in range(3)]
    n["scatter"]["rest"] = without_motion(unloaded[:, :, inside], *at)
    d["unloaded"] = unloaded
    # Where DIC has no point of its own, so that the value comes from its neighbours.
    mask = figures.read_image(out / "images/mask.png") > 127
    part = on_specimen(mask, SUBSET)
    setup = _json(out / "images/setup.json")
    column, row = _project(
        setup,
        mask.shape,
        read_grid(out / "images/exact/X.csv"),
        read_grid(out / "images/exact/Y.csv"),
    )
    d["share"] = np.full(grid.shape, np.nan)
    d["share"][grid] = part[row[grid], column[grid]]
    n["extrapolated"] = int((d["share"][grid] < NEEDED).sum())
    n["edge_points"] = int(edge.sum())
    log = (out / f"logs/vfm_{first}_total.log").read_text()
    dropped = re.search(r"dropped (\d+) point", log)
    n["dropped"] = int(dropped[1]) if dropped else 0
    noise_f = re.search(r"before that: ([\d.]+)e-6", log)
    n["noise_f"] = float(noise_f[1]) if noise_f else float("nan")

    # Strain
    fits = out / "vfm"
    used = read_series(fits / first / "total/strain", TENSOR)
    used_clean = read_series(fits / "clean/total/strain", TENSOR)
    used_exact = read_series(fits / "displacements/total/strain", TENSOR)
    narrow = read_series(fits / "displacements_narrow/total/strain", TENSOR)
    # Farther from the outline than the fit reaches with most of its weight.
    deep = binary_erosion(grid, np.ones((2 * AWAY + 1,) * 2))
    n["away"] = AWAY * n["pitch"]
    n["deep_part"] = float(100 * deep.sum() / grid.sum())
    d["strain_dic"] = used
    n["strain"] = {
        name: {
            "all": [rms(v[-1, i] - strain[-1, i]) for i in range(3)],
            "interior": [rms((v[-1, i] - strain[-1, i])[inside]) for i in range(3)],
            "edge": [rms((v[-1, i] - strain[-1, i])[edge]) for i in range(3)],
            "deep": [rms((v[-1, i] - strain[-1, i])[deep]) for i in range(3)],
            "max": [
                float(np.nanmax(np.abs(v[-1, i] - strain[-1, i]))) for i in range(3)
            ],
        }
        for name, v in (
            ("narrow", narrow),
            ("displacements", used_exact),
            ("clean", used_clean),
            (first, used),
        )
    }
    titles = {
        "narrow": "exact displacements, narrower fit (sigma 1)",
        "displacements": "exact displacements, default fit (sigma 2.65)",
        "clean": "stereo, no noise, default fit",
    }
    n["table_strain"] = table(
        [
            "Strain from",
            "Component",
            "RMS, all points",
            f"{n['away']:.1f} mm from the outline",
            "At the outline",
            "Largest",
        ],
        [
            [
                titles.get(name, f"stereo, noise, seed {seeds[0]}, default fit"),
                component,
            ]
            + [f"{1e6 * values[k][i]:.0f}" for k in ("all", "deep", "edge", "max")]
            for name, values in n["strain"].items()
            for i, component in ((1, "22"), (0, "11"), (2, "12"))
        ],
    )
    judge("Strain 22 with noise, last step, RMS", 1e6 * n["strain"][first]["all"][1], 1e6 * limits["strain"], "x 1e-6", 0)  # fmt: skip

    # Identification
    n["fits"], n["curve"] = {}, {}
    for folder in sorted(p for p in fits.iterdir() if (p / "total/fits.csv").exists()):
        for kind in FIELDS:
            fit = read_fit(folder / kind)
            name = f"{folder.name}_{kind}"
            n["fits"][name] = vars(fit) | {
                "residual": rms(_residual(folder / kind)),
                "worst": float(np.abs(_residual(folder / kind)).max()),
            }
            if len(fit.params) == 3:
                n["curve"][name] = largest(fit.params, truth, range_)
    judged = [
        ("exact", "Exact F", "curve_exact"),
        ("displacements", "Exact displacements", "curve_displacements"),
        ("clean", "Stereo DIC, no noise", "curve_clean"),
        *((f"noise{k}", f"Stereo DIC, noise, seed {k}", "curve_noise") for k in seeds),
    ]
    extra = [("moved", "Exact displacements, sheet moved and turned back", None)]
    extra += [
        (f"noise{k}_unloaded", f"Stereo DIC, noise, seed {k}, less unloaded", None)
        for k in seeds
    ]
    rows, details = [], []
    for name, title, limit in judged + extra:
        for kind in FIELDS:
            fit, curve = n["fits"][f"{name}_{kind}"], n["curve"][f"{name}_{kind}"]
            if limit:
                judge(f"Flow curve, {title}, {kind}", curve, limits[limit], "%", 2)  # fmt: skip
            result = (
                "" if not limit else ("met" if curve <= limits[limit] else "**missed**")
            )
            y0, k, exponent = fit["params"]
            details.append(
                [
                    title, kind, f"{y0:.2f}", f"{k:.1f}", f"{exponent:.4f}",
                    f"{curve:.2f}", f"{limits[limit]:g}" if limit else "", result,
                    f"{fit['residual']:.1f}",
                ]
            )  # fmt: skip
    n["table_fits"] = table(
        ["Data", "Fields", "Y0, MPa", "K, MPa", "n", "Flow curve error, %",
         "Tolerance, %", "", "Uniform field residual, N RMS"],
        [["**Truth**", "", *(f"**{v:g}**" for v in truth), "", "", "", ""], *details],
    )  # fmt: skip
    for name, title, limit in judged[:3]:
        a, b = (n["curve"][f"{name}_{kind}"] for kind in FIELDS)
        rows.append([title, f"{a:.2f}", f"{b:.2f}", f"{limits[limit]:g}"])
    worst = [max(n["curve"][f"noise{k}_{kind}"] for k in seeds) for kind in FIELDS]
    title = f"Stereo DIC, camera noise, worst of {len(seeds)}"
    rows.append([title, *(f"{v:.2f}" for v in worst), f"{limits['curve_noise']:g}"])
    n["curve_noise_worst"] = dict(zip(FIELDS, worst))
    n["table_headline"] = table(
        ["Strain from", "Uniform field", "Total sensitivity fields", "Tolerance"], rows
    )
    n["spread"] = {}
    for kind in FIELDS:
        params = [n["fits"][f"noise{k}_{kind}"]["params"] for k in seeds]
        n["spread"][kind] = max(largest(a, b, range_) for a in params for b in params)
        if len(seeds) > 1:
            judge(f"Flow curves of different noise seeds, {kind}", n["spread"][kind], limits["curve_spread"], "%", 2)  # fmt: skip
    residual = max(n["fits"][f"noise{k}_uniform"]["residual"] for k in seeds)
    n["residual"] = 100 * residual / n["force"]
    judge("Residual with noise, uniform field, RMS / largest force", n["residual"], limits["residual"], "%", 3)  # fmt: skip
    n["starts_agree"] = max(v["agree"] for v in n["fits"].values())
    n["starts_failed"] = sum(v["failed"] for v in n["fits"].values())

    # The independent stress update, at the parameters which were found.
    n["stress"], n["work"] = 0.0, 0.0
    for name in ("exact", first):
        folder = fits / name / "total"
        f = read_series(folder / "F", F)
        ok = np.isfinite(f).all((0, 1))
        found = n["fits"][f"{name}_total"]["params"]
        f = f[:, :, ok].transpose(0, 2, 1).reshape(len(f), -1, 2, 2)
        own, _, p22 = reconstruct(s, found, f)
        rust = read_series(folder / "stress", TENSOR)[:, :, ok]
        n["stress"] = max(n["stress"], float(np.abs(own - rust).max()))
        area, rows_y = read_grid(folder / "area.csv")[ok], read_grid(folder / "Y.csv")
        height = np.nanmax(rows_y) - np.nanmin(rows_y)
        height *= 1 + 1 / (np.isfinite(rows_y).any(1).sum() - 1)
        work = read_work(folder / "work_uniform.csv")["internal"][:, 0]
        n["work"] = max(n["work"], float(np.abs(p22 @ area / height / work - 1).max()))
    n["work"] *= 100
    judge("Stress of the solver against a second program, largest", n["stress"], limits["stress"], "MPa", 5)  # fmt: skip

    # What must fail
    base = n["fits"][f"{first}_total"]["params"]
    p, shift = curve_change(n["fits"]["wrong_force_total"]["params"], base, range_)
    n["wrong_force"] = [float(shift.min()), float(shift.max()), float(shift.mean())]
    _, small = curve_change(n["fits"]["wrong_small_total"]["params"], base, range_)
    n["wrong_small"] = float(small[-1])
    n["wrong_small_expected"] = float(100 * (np.exp(-top) - 1))
    n["wrong_small_half"] = float(np.interp(top / 2, p, small))
    n["wrong_small_half_expected"] = float(100 * (np.exp(-top / 2) - 1))
    # Why the first two came out as they did.
    _, both = curve_change(n["fits"]["wrong_force_and_e_total"]["params"], base, range_)
    n["wrong_force_and_e"] = [float(both.min()), float(both.max())]
    n["strip_curve"] = n["curve"]["strip_uniform"]
    p_strip, strip_small = curve_change(
        n["fits"]["strip_small_uniform"]["params"], truth, range_
    )
    miss = strip_small - 100 * (np.exp(-p_strip) - 1)
    n["strip_small"], n["strip_small_miss"] = float(strip_small[-1]), rms(miss)
    linear = n["fits"]["wrong_linear_uniform"]
    n["wrong_linear"] = 100 * linear["residual"] / n["force"]
    n["wrong_linear_ratio"] = (
        linear["residual"] / n["fits"][f"{first}_uniform"]["residual"]
    )
    low, high = predictions["linear_residual"]
    close = (
        max(abs(v - predictions["force_shift"]) for v in n["wrong_force"])
        <= predictions["force_margin"]
    )
    answers = [
        close,
        abs(n["wrong_small"] - n["wrong_small_expected"])
        <= predictions["small_strain_margin"],
        low <= n["wrong_linear"] <= high
        and n["wrong_linear_ratio"] >= predictions["linear_ratio"],
    ]
    said = ["as predicted" if a else "**not as predicted**" for a in answers]
    factor = predictions["force_factor"]
    n["table_wrong"] = table(
        ["What is wrong", "Predicted", "Found", ""],
        [
            [
                f"Force multiplied by {factor:g}",
                f"flow curve {predictions['force_shift']:+g}% ± {predictions['force_margin']:g}",
                f"{n['wrong_force'][0]:+.2f} to {n['wrong_force'][1]:+.2f}%",
                said[0],
            ],
            [
                "Small strain instead of large deformation",
                f"flow curve {n['wrong_small_expected']:+.1f}% ± "
                f"{predictions['small_strain_margin']:g} at p = {top:.3f}",
                f"{n['wrong_small']:+.1f}%",
                said[1],
            ],
            [
                "Linear hardening fitted",
                f"residual {low:g} to {high:g}% of the largest force, and at least "
                f"{predictions['linear_ratio']:g} times that of Ludwik",
                f"{n['wrong_linear']:.2f}%, {n['wrong_linear_ratio']:.1f} times",
                said[2],
            ],
        ],
    )
    d["wrong"] = {
        "force": (p, shift),
        "small": (p, small),
        "linear": curve_change([*linear["params"], 1.0], base, range_),
    }

    # How well the parameters are determined
    n["correlation"] = {}
    for kind, file in (("uniform", "uniform"), ("total", "sensitivity")):
        work = read_work(fits / first / kind / f"work_{file}.csv")
        c = correlation(work, n["fits"][f"{first}_{kind}"]["params"])
        n["correlation"][kind] = {
            "Y0-K": float(c[0, 1]), "Y0-n": float(c[0, 2]), "K-n": float(c[1, 2])
        }  # fmt: skip
    rows = []
    for name, title in (("n_low", "n held"), (first, "n free"), ("n_high", "n held")):
        fit = n["fits"][f"{name}_uniform"]
        y0, k, exponent = fit["params"]
        change = largest(fit["params"], n["fits"][f"{first}_uniform"]["params"], range_)
        rows.append(
            [title, f"{y0:.1f}", f"{k:.0f}", f"{exponent:.3f}", f"{fit['residual']:.1f}",
             "" if name == first else f"{change:.2f}"]
        )  # fmt: skip
        n[f"{name}_change"] = change
    n["table_n"] = table(
        ["", "Y0, MPa", "K, MPa", "n", "Residual, N RMS", "Flow curve moves by, %"],
        rows,
    )

    # Works and residuals
    d["work"] = {
        name: read_work(fits / name / "uniform/work_uniform.csv")
        for name in ("exact", first)
    }
    d["work_total"] = {
        name: read_work(fits / name / "total/work_sensitivity.csv")
        for name in ("exact", first)
    }
    n["seeds_count"] = len(seeds)
    # Short names for the text.
    for part in ("", "_unloaded"):
        for kind in FIELDS:
            n["fits"][f"first{part}_{kind}"] = n["fits"][f"{first}{part}_{kind}"]
    n["ppm"] = {
        "exact": 1e6 * n["strain"]["displacements"]["all"][1],
        "narrow": 1e6 * n["strain"]["narrow"]["all"][1],
        "noise": 1e6 * n["strain"][first]["all"][1],
        "deep": 1e6 * n["strain"][first]["deep"][1],
        "largest": 1e6 * n["strain"][first]["max"][1],
        "allowed": 1e6 * limits["strain"],
        "yield": 1e6 * truth[0] / s["elastic"]["youngs_modulus"],
    }
    n["residual_first"] = float(_residual(fits / first / "uniform")[0])
    n["load_cell"] = 0.002 * n["force"]
    n["force_first"] = float(force[0])
    n["met"] = sum(row[-1] == "met" for row in met)
    n["judged"] = len(met)
    n["missed"] = [row[0] for row in met if row[-1] != "met"]
    n["table_tolerances"] = table(["What", "Found", "Tolerance", ""], met)
    n["yield_top"] = float(yield_stress(truth, top))
    d["residuals"] = {
        name: _residual(fits / name / "uniform") for name in ("wrong_linear", first)
    }
    d["first"], d["out"] = first, out
    d["numbers"] = n
    return n, d


def _json(path: Path) -> dict:
    return json.loads(path.read_text())


def _residual(folder: Path) -> np.ndarray:
    """In N at every step: internal minus external work of the uniform field."""
    work = read_work(folder / "work_uniform.csv")
    return (work["internal"] - work["external"])[:, 0]


def _title(name: str) -> str:
    return (
        "no noise" if name == "clean" else f"noise, seed {name.removeprefix('noise')}"
    )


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


def repeat_text(s: dict, published: bool) -> str:
    path = ROOT / "docs/demonstrator/repeat.json"
    if not published or not path.exists():
        return "No second run is recorded for these numbers."
    found = json.loads(path.read_text())
    if found["settings"] != s:
        return "The recorded second run had other settings, so it does not count here."
    limit = s["tolerances"]["repeat"]
    return (
        f"A second run of everything, from an empty folder, moved no flow curve by more than "
        f"{found['curve']:.3f}% (tolerance {limit:g}%: "
        f"{'met' if found['curve'] <= limit else '**missed**'}), no parameter by more than "
        f"{found['parameter']:.3f}% and the largest force by {found['force']:.5f}%."
    )


def make_report(
    s: dict, out: Path, seconds: dict[str, float], published: bool, quick: bool
) -> dict:
    n, d = evaluate(s, out)
    n["seconds"] = {k: round(v) for k, v in seconds.items()}
    n["minutes"] = sum(seconds.values()) / 60
    n["times"] = ", ".join(f"{k} {v / 60:.1f}" for k, v in seconds.items())
    n["repeat_text"] = repeat_text(s, published)
    n["table_realistic"] = realistic_text(s, n, published)
    n["real"] = _json(ROOT / "docs/demonstrator/realistic.json")["summary"]
    n["real"]["worst"] = {k: max(v) for k, v in n["real"]["curve"]["noise"].items()}
    n["real"]["quiet"], n["real"]["loud"] = (
        pick(n["real"]["residual"]) for pick in (min, max)
    )
    n["note"] = (
        ""
        if published
        else "> **This is not the published run**: "
        + ("the quick one" if quick else "another output folder or changed settings")
        + ". Numbers, tables and figures are of this run. The sentences between them were "
        "written for the published one and may not fit.\n"
    )
    template = (HERE / "template.md").read_text()
    pictures = out / "report/demonstrator"
    shutil.rmtree(pictures, ignore_errors=True)
    pictures.mkdir(parents=True)
    figures.draw_all(d, pictures)
    document = out / "report/demonstrator.md"
    document.write_text(fill(template, n))
    kept = {
        "settings": s,
        "range": d["range"],
        "force": n["force"],
        "parameters": {k: v["params"] for k, v in n["fits"].items()},
        "curve_error_percent": n["curve"],
    }
    n["summary"] = summary(n)
    (pictures / "results.json").write_text(json.dumps(kept, indent=1) + "\n")
    if published:
        target = ROOT / "docs/demonstrator"
        target.mkdir(exist_ok=True)
        # Only what an earlier run wrote.
        for old in target.glob("*.png"):
            if old.name != "realistic.png":  # of `record_realistic`
                old.unlink()
        for file in pictures.iterdir():
            shutil.copyfile(file, target / file.name)
        document = ROOT / "docs/demonstrator.md"
        text = fill(template, n)
        document.write_text(text)
    print(f"\n{n['table_tolerances']}\n\n{n['table_wrong']}\n")
    return kept | {"document": document, "summary": n["summary"]}


REAL = HERE / "real_images.json"  # statistics of the photographs, not the photographs


def summary(n: dict) -> dict:
    """The results which section 10 compares. Lists are over the noise seeds."""
    seeds = n["settings"]["noise"]["seeds"]
    first = f"noise{seeds[0]}"
    return {
        "rest": n["scatter"]["rest"],
        "clean": n["scatter"]["clean"],
        "noise": [n["scatter"][f"noise{k}"] for k in seeds],
        "with_motion": [n["dic"][f"noise{k}"]["interior"]["rms"] for k in seeds],
        "noise_f": n["noise_f"],
        "strain": n["strain"][first]["all"],
        "strain_deep": n["strain"][first]["deep"],
        "strain_clean": n["strain"]["clean"]["all"],
        "curve": {
            name: {
                kind: [n["curve"][f"{prefix}{suffix}_{kind}"] for prefix in prefixes]
                for kind in FIELDS
            }
            for name, prefixes, suffix in (
                ("clean", ["clean"], ""),
                ("noise", [f"noise{k}" for k in seeds], ""),
                ("unloaded", [f"noise{k}" for k in seeds], "_unloaded"),
            )
        },
        "fits": {
            kind: [n["fits"][f"noise{k}_{kind}"]["params"] for k in seeds]
            for kind in FIELDS
        },
        "spread": n["spread"],
        "residual": [n["fits"][f"noise{k}_uniform"]["residual"] for k in seeds],
        "suggested": {kind: n["curve"][f"noise_suggested_{kind}"] for kind in FIELDS},
        "missed": n["missed"],
        "met": n["met"],
        "judged": n["judged"],
        "warnings": n["starts_failed"],
    }


def record_realistic(results: dict, out: Path, standard: Path) -> None:
    """Keep the results of the realistic run, and draw its figure, for the document."""
    if not (standard / "images/cam0_00.tiff").exists():
        print("no figure of realistic images: it needs the published run as well")
        return
    folder = ROOT / "docs/demonstrator"
    published = json.loads((folder / "results.json").read_text())["settings"]
    figures.realistic(
        {
            "Ideal": (standard / "images", published["noise"]),
            "Realistic": (out / "images", results["settings"]["noise"]),
        },
        json.loads(REAL.read_text()),
        folder / "realistic.png",
    )
    kept = {"settings": results["settings"], "summary": results["summary"]}
    (folder / "realistic.json").write_text(json.dumps(kept, indent=1) + "\n")


def realistic_text(s: dict, n: dict, published: bool) -> str:
    """Table of ideal and realistic images."""
    if not published:
        return "The comparison is in the published document only."
    found = _json(ROOT / "docs/demonstrator/realistic.json")
    other = {k: v for k, v in found["settings"].items() if k not in ("images", "noise")}
    if other != {k: v for k, v in s.items() if k not in ("images", "noise")}:
        return "The recorded realistic run had another specimen or other fits."
    both = summary(n), found["summary"]

    def row(title: str, value, digits: int, unit: float = 1.0) -> list[str]:
        return [title, *(f"{unit * value(v):.{digits}f}" for v in both)]

    rows = [
        row(f"DIC, {title}, {axis}, pixels RMS", lambda v, i=i, g=get: g(v, i), 4)
        for title, get in (
            ("at rest, noise", lambda v, i: v["rest"][i]),
            ("under load, no noise", lambda v, i: v["clean"][i]),
            (
                "under load, noise, worst seed",
                lambda v, i: max(k[i] for k in v["noise"]),
            ),
        )
        for i, axis in enumerate("UVW")
    ]
    rows += [
        row("Strain 22, all points, 1e-6 RMS", lambda v: v["strain"][1], 0, 1e6),
        row(
            f"Strain 22, {n['away']:.1f} mm from the outline, 1e-6 RMS",
            lambda v: v["strain_deep"][1],
            0,
            1e6,
        ),
        row("Change of F between load steps by noise, 1e-6", lambda v: v["noise_f"], 0),
    ]
    for kind in FIELDS:
        for name, title in (
            ("clean", "no noise"),
            ("noise", "noise, worst seed"),
            ("unloaded", "noise, less unloaded, worst seed"),
        ):
            rows.append(
                row(
                    f"**Flow curve, {kind}, {title}, %**"
                    if name == "noise"
                    else f"Flow curve, {kind}, {title}, %",
                    lambda v, k=kind, m=name: max(v["curve"][m][k]),
                    2,
                )
            )
        rows.append(
            row(
                f"Flow curves of different seeds, {kind}, %",
                lambda v, k=kind: v["spread"][k],
                2,
            )
        )
    rows.append(["Tolerances met", *(f"{v['met']} of {v['judged']}" for v in both)])
    return table(["", "Ideal images", "Realistic images"], rows)


def record_repeat(s: dict, results: dict) -> None:
    """Compare with the published results, and keep the differences next to them."""
    folder = ROOT / "docs/demonstrator"
    old = json.loads((folder / "results.json").read_text())
    if old["settings"] != s:
        raise SystemExit("the published run had other settings")
    curve, parameter = 0.0, 0.0
    for name, params in results["parameters"].items():
        before = old["parameters"][name]
        parameter = max(
            parameter, *(100 * abs(a / b - 1) for a, b in zip(params, before))
        )
        if len(params) == 3:
            curve = max(curve, largest(params, before, old["range"]))
    found = {
        "settings": s,
        "curve": curve,
        "parameter": parameter,
        "force": 100 * abs(results["force"] / old["force"] - 1),
    }
    (folder / "repeat.json").write_text(json.dumps(found, indent=1) + "\n")
    print(
        f"against the published run: flow curves within {curve:.4f}%, parameters within "
        f"{parameter:.4f}%, largest force {found['force']:.6f}%"
    )
