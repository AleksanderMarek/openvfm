"""The three Yld2000-2D tests of the public dataset with more camera noise.

    uv run --project scripts/stress_states scripts/dataset/noise_levels.py STAGE

It uses the images of `make_dataset.py`, without noise, in `<--work>/made`, and writes to
`--output`. Stages, in this order; what exists already is not made again:

- `trial`: three load steps of one test, for the noise of DIC on image pairs at rest;
- `dic`: stereo DIC of every noise level and seed set, four at once, one thread each;
- `fit`: the three tests together from every input, with F and the areas written;
- `report`: tables of noise and errors, and the figure.

Results and settings: docs/agents/records/doubled-noise.md.
"""

import argparse
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from demonstration import ALPHAS, GRID, INK, K, MUTED, N, ROOT, Y0, turned
from stress_states import _rolling_alpha, _yld2000

# Variance of the camera noise, a and b of settings.toml, by level.
LEVELS = {
    "published": (0.41, 0.0385),
    "doubled": (1.64, 0.154),
    "still": (1.64, 0.154),  # doubled, without vibration
    "none": (0.0, 0.0),
}
VIBRATION = 0.02
SEEDS = {30: 2, 45: 3, 60: 4}  # of seed set 1, the published one
APART = 10  # between the seeds of two sets
UNLOADED = 5  # more image pairs before loading, for the noise at rest
THREADS = 12
P = 0.002
CURVE = np.linspace(0.001, 0.18, 400)
ANGLES = np.arange(0, 91.0)


def read_grid(path: Path) -> np.ndarray:
    return np.genfromtxt(path, delimiter=",")


def series(folder: Path, names: tuple[str, ...]) -> np.ndarray:
    """(steps, names, rows, columns)."""
    steps = len(list((folder / names[0]).glob("*.csv")))
    return np.array(
        [[read_grid(folder / n / f"{t}.csv") for n in names] for t in range(steps)]
    )


def rms(values: np.ndarray) -> float:
    return float(np.sqrt(np.nanmean(values**2)))


def without_plane(e: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Errors (..., points) without the best plane: even motion, tilt and stretch."""
    columns = np.stack([np.ones_like(x), x - x.mean(), y - y.mean()], 1)
    return e - e @ np.linalg.pinv(columns).T @ columns.T


def correlate(rendered, output: Path, level: str, seed: int, *more: str) -> None:
    noise = LEVELS[level]
    if (output / "FGlob.csv").exists():
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    command = ["uv", "run", "--project", ROOT / "scripts/dic"]
    command += ["python", ROOT / "scripts/dic/stereo_correlate.py"]
    command += ["--images", rendered, "--output", output]
    if any(noise):
        command += ["--noise", *noise, seed]
        command += ["--vibration", 0 if level == "still" else VIBRATION]
        command += ["--unloaded", UNLOADED, f"{output}_unloaded"]
    command += ["--subset", 21, "--max-displacement", 150, "--threads", 1, *more]
    # --threads does not limit the linear algebra of NumPy.
    limits = "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"
    env = os.environ | dict.fromkeys(limits, "1")
    # pyvale leaves a log where it runs.
    with open(f"{output}.log", "w") as log:
        done = subprocess.run(
            [str(c) for c in command],
            stdout=log,
            stderr=log,
            cwd=output.parent,
            env=env,
        )
    print(output, "failed" if done.returncode else "done", flush=True)


def trial(args) -> None:
    """One test, first, middle and last load step."""
    source = args.work / "made/yld2000_45/rendered"
    folder = args.output / "trial/rendered"
    if not folder.exists():
        for name in ("exact/Ux", "exact/Uy", "exact/Uz"):
            (folder / name).mkdir(parents=True)
        for item in (*source.glob("target*"), *source.glob("*.csv")):
            (folder / item.name).symlink_to(item)
        for name in ("setup.json", "mask.png"):
            (folder / name).symlink_to(source / name)
        for name in ("X.csv", "Y.csv"):
            (folder / "exact" / name).symlink_to(source / "exact" / name)
        force = (source / "exact/FGlob.csv").read_text().split()
        kept = 1, 25, 50
        (folder / "exact/FGlob.csv").write_text(
            "".join(force[t - 1] + "\n" for t in kept)
        )
        for new, old in enumerate((0, *kept)):
            for c in (0, 1):
                (folder / f"cam{c}_{new:02d}.tiff").symlink_to(
                    source / f"cam{c}_{old:02d}.tiff"
                )
            for name in ("Ux", "Uy", "Uz") if new else ():
                (folder / f"exact/{name}/{new - 1}.csv").symlink_to(
                    source / f"exact/{name}/{old - 1}.csv"
                )
    jobs = [(level, level, ()) for level in ("published", "doubled")]
    jobs.append(("doubled_exact_calibration", "doubled", ("--calibration", "exact")))
    with ThreadPoolExecutor(4) as pool:
        list(
            pool.map(
                lambda j: correlate(
                    folder, args.output / "trial" / j[0], j[1], 3, *j[2]
                ),
                jobs,
            )
        )
    for name, *_ in jobs:
        at = args.output / "trial" / name
        print(name, at_rest(Path(f"{at}_unloaded")), against(at, folder / "exact"))


PITCH = 0.020242914979757085  # mm per pixel of all tests


def at_rest(folder: Path) -> np.ndarray:
    """RMS of U, V, W between images before loading, without the best plane, pixels.
    Every pair shares the reference image, as in a test."""
    x, y = read_grid(folder / "X.csv"), read_grid(folder / "Y.csv")
    ok = np.isfinite(x)
    e = without_plane(series(folder, ("Ux", "Uy", "Uz"))[..., ok], x[ok], y[ok])
    return np.round([rms(e[:, i]) / PITCH for i in range(3)], 4)


def against(folder: Path, exact: Path) -> np.ndarray:
    """The same for the loaded images, against the exact displacements."""
    x, y = read_grid(folder / "X.csv"), read_grid(folder / "Y.csv")
    ok = np.isfinite(x)
    names = "Ux", "Uy", "Uz"
    e = (series(folder, names) - series(exact, names))[..., ok]
    e = without_plane(e, x[ok], y[ok])
    return np.round([rms(e[:, i]) / PITCH for i in range(3)], 4)


def dic(args) -> None:
    jobs = [("none", 1)]
    jobs += [(level, s) for s in args.sets for level in args.levels]

    def one(job) -> None:
        level, s, pull = job
        correlate(
            args.work / f"made/yld2000_{pull}/rendered",
            args.output / f"dic/{level}_{s}/{pull}",
            level,
            SEEDS[pull] + APART * (s - 1),
        )

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(one, [(*job, pull) for job in jobs for pull in SEEDS]))


def inputs(args) -> dict[str, tuple[str, dict[int, Path]]]:
    """What to identify from: kind of data, and the folder of each test."""
    fe = args.work.parent / "fe_whole/yld2000"
    made = args.work / "made"
    found = {
        "exact_F": ("F", {p: fe / f"{p}_exact" for p in SEEDS}),
        "exact_U": (
            "displacements",
            {p: made / f"yld2000_{p}/rendered/exact_level" for p in SEEDS},
        ),
    }
    for folder in sorted((args.output / "dic").iterdir()):
        tests = {p: folder / str(p) for p in SEEDS}
        if all((t / "FGlob.csv").exists() for t in tests.values()):
            found[folder.name] = "displacements", tests
    return found


def fit(args) -> None:
    for name, (kind, tests) in inputs(args).items():
        folder = args.output / "tests" / name
        for pull, source in tests.items():
            here = folder / str(pull)
            if here.exists():
                continue
            here.mkdir(parents=True)
            # Not Uz, as in the dataset, so that no bending is removed.
            for item in ("X.csv", "Y.csv", "FGlob.csv", "Ux", "Uy", "F", "area.csv"):
                if (source / item).exists() and not (kind == "F" and item[0] == "U"):
                    (here / item).symlink_to(source / item)
            trim = 'trim = "8:161,0:247"\n' if kind == "displacements" else ""
            (here / "dataset.toml").write_text(
                f'data = "{kind}"\nmaterial_angle = {90 - pull}\n{trim}'
            )
        (folder / "dataset.toml").write_text(
            "youngs_modulus = 200_000\npoisson_ratio = 0.3\nthickness = 1.5\n"
        )
        runs = {"": []}
        if kind == "displacements":
            runs |= {f"_sigma{s}": ["--smoothing", s] for s in args.sigmas}
        if args.hold:
            runs["_hold"] = ["--unloading", "hold"]
        for suffix, options in runs.items():
            output = args.output / "fits" / (name + suffix)
            if (output / "out.txt").exists():
                continue
            output.mkdir(parents=True, exist_ok=True)
            command = [ROOT / "target/release/vfm", folder, "--yield", "yld2000"]
            command += ["--hardening", "ludwik", "--fields", "total"]
            command += ["--threads", THREADS, "--write", output, *options]
            done = subprocess.run(
                [str(c) for c in command], capture_output=True, text=True
            )
            (output / "out.txt").write_text(done.stdout + done.stderr)
            print(output.name, done.returncode, flush=True)


# --- Results ---


def material(law, alphas) -> tuple[np.ndarray, np.ndarray, float, np.ndarray]:
    """Yield stress at P and r over ANGLES, equibiaxial stress, flow curve along the
    rolling direction."""
    y0, k, n = law

    def f(stress) -> float:
        return float(_yld2000(alphas, 6, *stress))

    def at(value: float, p) -> np.ndarray:
        return (y0 + k * (np.asarray(p) / value) ** n) / value

    stress, r = [], []
    for angle in ANGLES:
        along = turned(np.array([1.0, 0.0, 0.0]), -angle)
        across = 1e-5 * turned(np.array([0.0, 1.0, 0.0]), -angle)
        value = f(along)
        width = (f(along + across) - f(along - across)) / 2e-5
        stress.append(at(value, P))
        r.append(-width / (value + width))
    both, rolling = f([1.0, 1.0, 0.0]), f([1.0, 0.0, 0.0])
    return np.array(stress), np.array(r), float(at(both, P)), at(rolling, CURVE)


def fitted(folder: Path) -> dict:
    """The best fit of the program, with what it prints about it."""
    text = (folder / "out.txt").read_text()
    row = re.search(r"^best +(.*)$", text.split("\nparameters.")[1], re.M)[1]
    values = [float(v) for v in row.split()]
    alphas = [np.nan, *values[3:10]]
    alphas[0] = _rolling_alpha(alphas, 6)
    stress, r, both, curve = material(values[:3], alphas)
    table = text.split("tension, by the angle")[1].splitlines()[2:9]
    table = np.array([[float(v) for v in line.split()] for line in table])
    # The program and the equations here must agree.
    assert np.allclose(stress[::15], table[:, 2], atol=0.02), folder
    assert np.allclose(r[::15], table[:, 3], atol=0.002), folder
    starts = re.findall(
        r"^\d +([\d.e+-]+) +(\d+) +(\d+) +[\d.]+ +[\d.]+ +(.*)$", text, re.M
    )
    return {
        "stress": stress,
        "r": r,
        "both": both,
        "curve": curve,
        "ssr": min(float(s[0]) for s in starts),
        "evals": [int(s[1]) for s in starts],
        "summary": re.search(r"^.*starting points.*$", text, re.M)[0].strip(),
        "force": [
            float(v) for v in re.findall(r"^(?:30|45|60) +([\d.]+)%$", text, re.M)
        ],
        "elastic": float(re.search(r"([\d.]+)% of the \d+ plastic ones", text)[1]),
    }


def errors(found: dict, true) -> list[float]:
    stress = 100 * (found["stress"] / true[0] - 1)
    r = found["r"] - true[1]
    return [
        stress[abs(stress).argmax()],
        rms(stress),
        r[abs(r).argmax()],
        rms(r),
        100 * (found["both"] / true[2] - 1),
        rms(100 * (found["curve"] / true[3] - 1)),
    ]


def strain_noise(args, name: str, suffix: str = "") -> list[float]:
    """F against exact displacements after the same fit, 1e-6 RMS over all components,
    steps and tests: far from edges, within 8 points of them, and the largest component
    of each; then the same inside without the even strain of each image."""
    inside, near, even = [], [], []
    for pull in SEEDS:
        a, b = (
            args.output / "fits" / (n + suffix) / str(pull) for n in (name, "exact_U")
        )
        parts = "F/c11", "F/c12", "F/c21", "F/c22"
        e = 1e6 * (series(a, parts) - series(b, parts))
        ok = np.isfinite(e).all((0, 1))
        # The loaded ends have data beyond them and are not edges.
        wide = np.pad(np.pad(ok, ((8, 8), (0, 0)), "edge"), ((0, 0), (8, 8)))
        deep = np.lib.stride_tricks.sliding_window_view(wide, (17, 17)).all((2, 3))
        inside.append([rms(e[:, i][:, deep]) for i in range(4)])
        near.append([rms(e[:, i][:, ok & ~deep]) for i in range(4)])
        flat = e - np.nanmean(e, (2, 3), keepdims=True)
        even.append([rms(flat[:, i][:, deep]) for i in range(4)])
    return [f(np.array(v)) for v in (inside, near, even) for f in (np.min, np.max)]


def report(args) -> None:
    true = material((Y0, K, N), ALPHAS)
    print("true, 0 45 90:", true[0][::45].round(2), true[1][::45].round(3), true[2])
    found = {
        f.parent.name: fitted(f.parent)
        for f in sorted((args.output / "fits").glob("*/out.txt"))
    }
    head = "Y max %, Y RMS %, r max, r RMS, equibiaxial %, curve RMS %"
    print(f"\n{'input':26} {head}; Y and r at 0 45 90; cost; force misfit; evals")
    rows = {name: errors(f, true) for name, f in found.items()}
    for name, f in found.items():
        print(
            f"{name:26}",
            *(f"{v:+.3f}" for v in rows[name]),
            "|",
            *f["stress"][::45].round(2),
            f"{f['both']:.2f}",
            "|",
            *f["r"][::45].round(3),
            f"| {f['ssr']:.4g} |",
            *f["force"],
            f"| {f['elastic']}% |",
            *f["evals"],
            "|",
            f["summary"],
        )
    print("\nmean [lowest, highest] over the seed sets, of the columns above")
    groups: dict[tuple[str, str], list[str]] = {}
    for name in found:
        if m := re.fullmatch(r"(published|doubled|still)_(\d+)(_.*)?", name):
            groups.setdefault((m[1], m[3] or ""), []).append(name)
    for (level, suffix), names in groups.items():
        v = np.array([rows[n] for n in names])
        print(f"{level + suffix:26} n={len(names)}", end="")
        for column in v.T:
            print(
                f"  {column.mean():+.3f} [{column.min():+.3f}, {column.max():+.3f}]",
                end="",
            )
        print()
        for what, k in (("Y %", 0), ("r", 1)):
            all_ = np.array([found[n][("stress", "r")[k]] for n in names])
            e = 100 * (all_ / true[0] - 1) if k == 0 else all_ - true[1]
            print(f"    {what}, mean error at 0 15 .. 90:", e.mean(0)[::15].round(3))
            print(
                "      scatter (std)              :",
                e.std(0, ddof=1)[::15].round(3) if len(names) > 1 else "",
            )
    if args.noise:
        print(
            "\nnoise: U V W at rest | loaded, pixels | F inside min max, near min max, inside without even strain min max, 1e-6"
        )
        for name in found:
            if not re.fullmatch(r"(published|doubled|still|none)_\d+(_sigma.*)?", name):
                continue
            base, _, sigma = name.partition("_sigma")
            line = [name]
            if not sigma:
                at = args.output / "dic" / base
                if not base.startswith("none"):
                    line.append(
                        np.mean(
                            [at_rest(Path(f"{at / str(p)}_unloaded")) for p in SEEDS], 0
                        ).round(4)
                    )
                line.append(
                    np.mean(
                        [
                            against(
                                at / str(p),
                                args.work / f"made/yld2000_{p}/rendered/exact_level",
                            )
                            for p in SEEDS
                        ],
                        0,
                    ).round(4)
                )
            line.append(np.round(strain_noise(args, base, name[len(base) :]), 1))
            print(*line, flush=True)
    draw(args, found, true)


def draw(args, found: dict, true) -> None:
    plt.rcParams.update(
        {"font.size": 10, "text.color": INK, "axes.labelcolor": MUTED}
        | {"xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID}
    )
    figure, axes = plt.subplots(1, 2, figsize=(10, 4.6), layout="constrained")
    names = ("Yield stress at 0.2% plastic strain, MPa", "r-value")
    looks = (
        ("published", "#257de0", "o", "published noise, 0.01 pixels"),
        ("doubled", "#f47230", "s", "doubled noise, 0.02 pixels"),
    )
    for ax, name, k in zip(axes, names, ("stress", "r")):
        ax.plot(
            ANGLES,
            true[0 if k == "stress" else 1],
            color=INK,
            lw=2.2,
            label="truth",
            zorder=3,
        )
        for level, color, mark, label in looks:
            sets = [n for n in found if re.fullmatch(rf"{level}_\d+", n)]
            for i, n in enumerate(sets):
                ax.plot(
                    *(ANGLES, found[n][k]),
                    **{"color": color, "lw": 1.1, "marker": mark, "markevery": 15},
                    **{"ms": 5.5, "mec": "white", "mew": 0.8, "alpha": 0.9},
                    label=f"{label}, {len(sets)} seed sets" if i == 0 else None,
                )
        ax.set_title(name)
        ax.set_xlabel("angle from the rolling direction, degrees")
        ax.set_xticks(range(0, 91, 15))
        ax.grid(color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
    axes[1].legend(frameon=False, loc="upper center")
    figure.savefig(args.output / "doubled-noise.png", dpi=130, facecolor="white")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    stages = {"trial": trial, "dic": dic, "fit": fit, "report": report}
    parser.add_argument("stage", choices=stages)
    data = ROOT / "data"
    parser.add_argument("--work", type=Path, default=data / "public_dataset_work/whole")
    parser.add_argument("--output", type=Path, default=data / "doubled_noise")
    parser.add_argument("--sets", type=int, nargs="+", default=[1, 2, 3])
    parser.add_argument(
        "--levels", nargs="+", default=["doubled", "published", "still"]
    )
    parser.add_argument("--sigmas", nargs="*", default=[], help="wider strain fits")
    parser.add_argument("--hold", action="store_true", help="also --unloading hold")
    parser.add_argument("--noise", action="store_true", help="report it, slow")
    args = parser.parse_args()
    args.work, args.output = args.work.resolve(), args.output.resolve()
    stages[args.stage](args)


if __name__ == "__main__":
    main()
