"""Notched tests of a sheet whose yield surface changes shape with plastic work, like DC04.

    P="uv run --project scripts/fe python studies/dc04/hardening.py"
    $P truths                          # curves of dogbones and bulge test -> three materials
    $P run full 45 [--threads 9]       # CalculiX, then strain, F, stress and displacements
    $P check full 45                   # stress against a separate integration; range of p
    $P run full 45-perforated-cross    # another shape of data/shapes, also for check
    $P table                           # stored fits against the truths
    $P forward bulgelaw 45             # that fit of `full` under the motion of `full`

Truths: `fixed`, the Yld2000-2D set of dogbones and bulge test at 10 MPa; `biaxial`, the same but
the equibiaxial stress ratio changes with plastic work as measured; `full`, all stress ratios and
r-values change as measured. `early`, added after the first results: `full` with the change
followed down to 2 MPa instead of 5. The flow curve at 0 degrees is 164 + 459 p^0.43 in all.
`hardening.sh` runs all of it. Needs data/dc04/reference, data/yld2000_dn (whose mesh, pulls and
load steps are used) and CCX with `umat_evolving.f`, see `scripts/fe/evolving.py`. Writes to
data/dc04_hardening. Rules and expectations: last part of `protocol.md`; results: `log.md`.
"""

import argparse
import csv
import json
import os
import subprocess
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parents[2]
sys.path.insert(0, str(ROOT / "scripts/fe"))
import evolving as ev  # noqa: E402
from fe import Mesh, read_results, solve, write_input, find_ccx  # noqa: E402
from integration_points import at_points, through_thickness  # noqa: E402

OUT = ROOT / "data/dc04_hardening"
MESHES = ROOT / "data/yld2000_dn/work"
REFERENCE = ROOT / "data/dc04/reference"
LAW = dict(e=200000.0, nu=0.3, y0=164.0, k=459.0, n=0.43)
FIXED = [1.071, 1.000, 0.774, 0.899, 0.923, 0.880, 0.975, 1.010]
NAMES = "s0/s0 s45/s0 s90/s0 sb/s0 r0 r45 r90 rb".split()
SPECIMENS = {0: "145", 45: "256", 90: "456"}
# Plastic work, MPa: from where the curves are steady to the uniform strain of the dogbones.
LEVELS = np.geomspace(5, 60, 12)
EARLY = np.geomspace(2, 60, 15)  # for the truth `early`
WINDOW = 0.2
THICKNESS = 1.5


def material(name: str, angle: float) -> ev.EvolvingYld2000:
    truth = json.loads((OUT / "truths.json").read_text())[name]
    return ev.EvolvingYld2000(**LAW, strains=truth["p"], alphas=truth["alphas"], angle=angle)


def strain_at(work) -> np.ndarray:
    """p at a plastic work of the law."""
    p = np.r_[0, np.geomspace(1e-8, 1, 20001)]
    return np.interp(work, ev.EvolvingYld2000.work(argparse.Namespace(**LAW), p), p)


# ---------------------------------------------------------------- the measured curves


def at_levels(strain, stress, across, levels=LEVELS) -> np.ndarray:
    """Stress and d(across)/d(strain) at each plastic work, by straight lines through the points
    within 20% of it."""
    end = int(np.argmax(stress)) + 1
    strain, stress, across = strain[:end], stress[:end], across[:end]
    work = np.r_[0, np.cumsum((stress[1:] + stress[:-1]) / 2 * np.diff(strain))]
    rising = np.maximum.accumulate(work)
    out = []
    for level in levels:
        near = abs(work / level - 1) < WINDOW
        if work.max() < level or near.sum() < 4:
            raise ValueError(f"no data at {level:.1f} MPa")
        x = strain[near] - np.interp(level, rising, strain)
        out.append((np.polyfit(x, stress[near], 1)[1], np.polyfit(x, across[near], 1)[0]))
    return np.array(out)


def measured(levels=LEVELS) -> np.ndarray:
    """(specimens, levels, 8) as `NAMES`; NaN where the bulge test has two specimens only."""
    read = lambda name: np.genfromtxt(REFERENCE / f"{name}.csv", delimiter=",", skip_header=1).T
    out = np.full((3, len(levels), 8), np.nan)
    for column, (angle, numbers) in enumerate(SPECIMENS.items()):
        for i, number in enumerate(numbers):
            along, across, stress = read(f"DB-{angle}-{number}")
            s, slope = at_levels(along, stress, across, levels).T
            out[i, :, column], out[i, :, 4 + column] = s, -slope / (1 + slope)
    for i in range(2):
        e1, e2, stress = read(f"bulge-{i + 1}")
        elastic = stress * (1 - LAW["nu"]) / LAW["e"]
        e1, e2 = e1 - elastic, e2 - elastic
        s, slope = at_levels(e1 + e2, stress, e2, levels).T
        out[i, :, 3], out[i, :, 7] = s, slope / (1 - slope)
    out[..., :4] /= out[..., 0].mean(0)[:, None]
    return out


def truths() -> None:
    out = made(LEVELS, ("fixed", "biaxial", "full")) | made(EARLY, ("early",))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "truths.json").write_text(json.dumps(out, indent=1))


def made(levels: np.ndarray, wanted: tuple[str, ...]) -> dict:
    found = measured(levels)
    mean, x = np.nanmean(found, 0), np.log(levels)
    smooth = np.stack([np.polyval(np.polyfit(x, m, 2), x) for m in mean.T], 1)
    smooth[:, 0] = 1
    p, fixed = strain_at(levels), ev.properties(np.array(FIXED))
    fixed_scaled = np.array(FIXED) * fixed[0]  # so that s0 is exactly the law
    fixed[0:4] /= fixed[0]
    print("W, MPa     " + " ".join(f"{w:6.1f}" for w in levels))
    print("p          " + " ".join(f"{v:6.3f}" for v in p))
    for i, name in enumerate(NAMES):
        spread = np.nanmean(np.nanmax(found[..., i], 0) - np.nanmin(found[..., i], 0))
        rest = abs(mean[:, i] - smooth[:, i]).max()
        print(f"{name:10s} " + " ".join(f"{v:6.3f}" for v in smooth[:, i])
              + f"  smoothing {rest:.3f}, range of specimens {spread:.3f}, fixed {fixed[i]:.3f}")
    only = np.tile(fixed, (len(p), 1))
    only[:, 3] = smooth[:, 3]
    out = {}
    for name in wanted:
        targets = {"fixed": None, "biaxial": only}.get(name, smooth)
        if targets is None:
            alphas = np.tile(fixed_scaled, (len(p), 1))
        else:
            start, alphas = fixed_scaled, []
            for target in targets:
                start = ev.alphas_from(target, start)
                alphas.append(start)
        out[name] = dict(p=p.tolist(), work=levels.tolist(), alphas=np.array(alphas).tolist())
        m = ev.EvolvingYld2000(**LAW, strains=p, alphas=alphas, angle=0)
        fine = np.geomspace(p[0], p[-1], 60)
        convex = min(ev.least_curvature(a) for a in m.at(fine))
        # Outward motion of the surface: Y' - d(seq)/dp > 0 for all directions of stress.
        rng = np.random.default_rng(0).normal(size=(4000, 3))
        rng /= np.linalg.norm(rng, axis=1)[:, None]
        least = np.inf
        for q in fine[1:-1]:
            f = [ev.equivalent(m.at(q * (1 + h)), rng) for h in (-1e-4, 1e-4)]
            relative = (f[1] - f[0]) / (2e-4 * q) / ((f[0] + f[1]) / 2)
            least = min(least, (1 - relative * m.flow_stress(q) / m.slope(q)).min())
        between = abs(ev.properties(m.at(fine))[:, 0] - 1).max()
        print(f"{name}: alphas {np.min(alphas):.3f} to {np.max(alphas):.3f}, least curvature "
              f"{convex:.1e} of the largest, least hardening {least:.2f} of that at 0 degrees, "
              f"s0/s0 - 1 between levels {between:.1e}")
        if name == "full":
            for a in np.array(alphas)[::3]:
                print("   ", a.round(3))
    return out


# ------------------------------------------------------------------------------- FE


def pull_of(test: str) -> int:
    """Of `45`, a notched test, or `45-hourglass`, another shape of `scripts/fe/shapes.py`."""
    return int(test.split("-")[0])


def mesh_of(test: str) -> tuple[Mesh, dict]:
    pull, _, shape = test.partition("-")
    folder = (ROOT / "data/shapes" / shape / "work" if shape else MESHES) / pull
    return Mesh(**np.load(folder / "mesh.npz")), json.loads((folder / "model.json").read_text())


def run(name: str, pull: str, threads: int) -> None:
    """Mesh, pull and load steps of data/yld2000_dn or data/shapes, then the export of `specimen.py`."""
    model, settings = mesh_of(pull)
    work, m = OUT / "work" / f"{name}-{pull}", material(name, 90 - pull_of(pull))
    shape = pull.partition("-")[2]
    grid = ["--shape", shape] if shape else ["--shape", "deep-notched", "--pitch", "0.14"]
    results = solve(
        model, settings["element"], settings["thickness"], m, settings["pull"], work,
        stress=True, substeps=settings["substeps"], threads=threads, keep=True,
        clamped=settings["clamped"],
    )
    np.savez(work / "mesh.npz", **vars(model))
    settings["material"] = {"hardening": "ludwik", "truth": name, **asdict(m)}
    settings["increments"] = results.increments
    (work / "model.json").write_text(json.dumps(settings))
    subprocess.run(
        [sys.executable, ROOT / "scripts/fe/specimen.py", "--reuse", *grid,
         "--work", work, "--output", OUT / name / str(pull),
         "--exact", OUT / f"{name}_exact" / str(pull)],
        check=True,
    )
    print(f"{name} {pull}: {results.seconds:.0f} s, {results.increments} increments")


def check(name: str, pull: str) -> None:
    """Stress at the integration points against `evolving.integrate`, and p in the region."""
    work = OUT / "work" / f"{name}-{pull}"
    model, settings = Mesh(**np.load(work / "mesh.npz")), json.loads((work / "model.json").read_text())
    steps, m = len(settings["pull"]), material(name, 90 - pull_of(pull))
    half = json.loads((OUT / name / pull / "model.json").read_text())["roi"] / 2
    results = read_results(work, model, settings["thickness"], steps)
    centre = model.nodes[model.elements[:, :4]].mean(1)
    kept = np.flatnonzero(abs(centre[:, 1]) <= half)
    _, area, f = at_points(model, kept, results.displacement)
    stress, p = ev.integrate(m, f.reshape(steps, -1, 2, 2), settings["substeps"])
    error = results.stress[:, kept].reshape(steps, -1, 3) - stress
    through = abs(through_thickness(work, len(model.elements), steps)[:, kept]).reshape(steps, -1)
    flat = np.maximum.accumulate(through, 0) < 0.5
    size = np.sqrt((error**2).mean(-1))
    print(f"{name} {pull}: stress of FE less Python, MPa: all points RMS {np.sqrt((size**2).mean()):.2f}, "
          f"most {abs(error).max():.1f}; stress through the thickness below 0.5 MPa so far "
          f"({flat.mean():.0%}): RMS {np.sqrt((size[flat]**2).mean()):.3f}, most {abs(error[flat]).max():.2f}")
    weight = area.ravel() / area.sum()
    order = np.argsort(p[-1])
    share = np.cumsum(weight[order])
    q = np.interp([0.05, 0.5, 0.95, 1], share, p[-1][order])
    w = m.work(q)
    high, low = LEVELS[-1], LEVELS[0]
    dw = np.diff(np.vstack([0 * p[:1], m.work(p)]), axis=0)
    total = (dw * weight).sum()
    under = (np.minimum(m.work(p[-1]), low) * weight).sum() / total
    print(f"  last step, 5, 50, 95, 100% of the area: p {q.round(3)}, work {w.round(1)} MPa; "
          f"share of all work below {low:.0f} MPa {under:.0%}, area above {high:.0f} MPa "
          f"{weight[m.work(p[-1]) > high].sum():.1%}")
    mean = np.average(m.work(p[-1]) / 2, weights=weight * m.work(p[-1]))
    print(f"  mean level at which work is done: {mean:.1f} MPa")
    # Mean of the two normal stresses over the flow stress: 0 shear, 0.5 tension, 1 about plane strain.
    state = results.stress[:, kept].reshape(steps, -1, 3)[..., :2].mean(-1) / m.flow_stress(p)
    np.savez_compressed(OUT / f"p-{name}-{pull}.npz", p=p, area=area.ravel(), state=state)


# ------------------------------------------------------------------- fits against truth


def level_shares(name: str, tests: tuple[str, ...] = ("30", "45", "60")) -> tuple[np.ndarray, np.ndarray]:
    """Values of p, and the plastic work of the tests done at each: every increment of
    work in the region of the fit counts at its own level."""
    p, weight = [], []
    for pull in tests:
        data = np.load(OUT / f"p-{name}-{pull}.npz")
        full = np.vstack([0 * data["p"][:1], data["p"]])
        p.append(((full[1:] + full[:-1]) / 2).ravel())
        work = np.diff(material(name, 0).work(full), axis=0)
        weight.append((work * data["area"]).ravel())
    p, weight = np.concatenate(p), np.concatenate(weight)
    order = np.argsort(p)
    return p[order], weight[order] / weight.sum()


def fitted(path: Path, model: str) -> tuple[ev.EvolvingYld2000 | None, list[str], list[float]]:
    """The best fit in a file of `yld2000.rs` as a fixed material: the alphas which the fit
    does not have follow from s0/s0 = 1 and from the bulge test. None for Hill48."""
    row = next(csv.reader(path.read_text().splitlines()[1:2]))
    values = [float(v) for v in row[4:]]
    law = dict(LAW, **dict(zip(("y0", "k", "n"), values)))
    if model == "hill":
        return None, row, values
    alphas = np.array(FIXED)
    if model in ("yld", "yldlaw"):
        alphas[1:], free, held = values[3:], [0], {0: 1.0}
    else:
        alphas[[1, 3, 4, 6, 7]], free, held = values[3:], [0, 2, 5], {0: 1.0, 3: 1.130, 7: 0.77}

    def miss(x):
        alphas[free] = x
        found = ev.properties(alphas)
        return [found[i] - v for i, v in held.items()]

    found = ev.least_squares(miss, alphas[free], xtol=1e-14, ftol=1e-14, gtol=1e-14)
    if max(abs(found.fun)) > 1e-7:
        raise ValueError(f"{path}: {found.fun}")
    alphas[free] = found.x
    two = [alphas.tolist()] * 2
    return ev.EvolvingYld2000(**law, strains=[0.01, 0.1], alphas=two, angle=0), row, values


def hill_properties(values: list[float]) -> np.ndarray:
    y0, _, _, s22, s33, s12 = values
    a, b, c = 1.0, (y0 / s22) ** 2, (y0 / s33) ** 2
    g, f, h = (a + c - b) / 2, (b + c - a) / 2, (a + b - c) / 2
    n = (y0 / s12) ** 2 / 2
    r = [h / g, n / (f + g) - 0.5, h / f]
    s45 = 1 / np.sqrt((f + g + 2 * n) / 4)
    return np.array([1, s45, s22 / y0, s33 / y0, *r, f / g])


def table() -> None:
    print(f"{'':32s}" + " ".join(f"{n:>7s}" for n in NAMES[1:]) + "  s at p=0.002, 0.05  SSR")
    for name in ("fixed", "biaxial", "full", "early"):
        m = material(name, 0)
        line = lambda what, v, more="", name=name: print(
            f"{name + ' ' + what:32s}" + " ".join(f"{x:7.3f}" for x in v[1:]) + more)
        for level in (2, 5, 10, 20, 40, 60):
            line(f"truth at {level} MPa", ev.properties(m.at(strain_at(level))))
        if (OUT / f"p-{name}-30.npz").exists():
            p, weight = level_shares(name)
            edges = np.searchsorted(np.cumsum(weight), np.linspace(0, 1, 401)[1:-1:2])
            line("truth, mean over work", ev.properties(m.at(p[edges])).mean(0))
            low, middle, high = m.work(np.interp([0.05, 0.5, 0.95], np.cumsum(weight), p))
            print(f"    5, 50, 95% of the work is done below {low:.1f}, {middle:.1f}, {high:.1f} MPa")
        for path in sorted((ROOT / "target/dc04_yld2000").glob(f"dc04_hardening_{name}_*-30+45+60.csv")):
            parts = path.stem.split("-")
            found, row, values = fitted(path, parts[-3])
            law = m if found is None else found
            if found is None:
                law = argparse.Namespace(**dict(LAW, y0=values[0], k=values[1], n=values[2]))
            v = hill_properties(values) if found is None else ev.properties(found.at(0.01))
            rows = path.read_text().splitlines()[1:]
            good = sum(r.startswith("1,") for r in rows), sum(r.startswith("1,1,") for r in rows)
            s = [law.y0 + law.k * q**law.n for q in (0.002, 0.05)]
            line(" ".join([parts[0].removeprefix(f"dc04_hardening_{name}_"), *parts[1:3]]), v,
                 f"  {s[0]:.1f} {s[1]:.1f}  {float(row[2]):.3e}  {good[0]} converged, {good[1]} same")


# ------------------------------------------------------------------------ forward run


def forward(name: str, pull: str, threads: int) -> None:
    """The middle of the sheet, held by the motion of the truth `full` on both cuts. `name` is
    a truth or the model of a fit to the exact F of `full`."""
    folder = OUT / "work" / f"full-{pull}"
    whole, settings = mesh_of(pull)
    steps = len(settings["pull"])
    truth = read_results(folder, whole, settings["thickness"], steps)
    inside = (abs(whole.nodes[whole.elements][..., 1]) <= 15).all(1)
    used = np.unique(whole.elements[inside])
    cut = np.intersect1d(used, whole.elements[~inside])
    number = np.full(len(whole.nodes), -1)
    number[used] = np.arange(len(used))
    up = whole.nodes[cut, 1] > 0
    part = Mesh(whole.nodes[used], number[whole.elements[inside]], number[cut[~up]], number[cut[up]], 0)
    motion = truth.displacement[:, cut]
    if name in ("full", "biaxial", "fixed"):
        m = material(name, 90 - pull_of(pull))
    else:
        path = ROOT / f"target/dc04_yld2000/dc04_hardening_full_exact-{name}-half-30+45+60.csv"
        m = fitted(path, name)[0]
        m.angle = 90 - pull_of(pull)
    work = OUT / "work" / f"forward-{name}-{pull}"
    work.mkdir(parents=True, exist_ok=True)
    job = work / "job.inp"
    write_input(job, part, "CPS8R", 0.01 * THICKNESS, m, np.array(settings["pull"]))
    text = job.read_text()
    head, rest = text.split("*AMPLITUDE, NAME=PULL\n")
    points, rest = rest[rest.index("*TIME POINTS") :].split("*STEP")
    amplitudes, held = [], []
    for i, node in enumerate(number[cut]):
        for k in (0, 1):
            amplitudes.append(f"*AMPLITUDE, NAME=A{i}X{k}\n0., 0.\n")
            amplitudes += [f"{t}., {u:.12g}\n" for t, u in enumerate(motion[:, i, k], 1)]
            held.append(f"*BOUNDARY, AMPLITUDE=A{i}X{k}\n{node + 1}, {k + 1}, {k + 1}, 1.\n")
    step = f", NLGEOM, INC=1000000\n*STATIC\n0.25, {steps}., {1e-6 * steps:.3g}, 0.25\n"
    output = rest[rest.index("*NODE PRINT") :]
    job.write_text(head + "".join(amplitudes) + points + "*STEP" + step + "".join(held) + output)
    env = os.environ | {"OMP_NUM_THREADS": str(threads), "OPENBLAS_NUM_THREADS": "1"}
    with open(work / "ccx.log", "w") as log:
        subprocess.run([find_ccx(), "-i", "job"], cwd=work, env=env, stdout=log, check=True)
    log = (work / "ccx.log").read_text()
    if "Job finished" not in log or m.SIGN not in log:
        raise SystemExit(f"CalculiX failed, see {work / 'ccx.log'}")
    found = read_results(work, part, THICKNESS, steps)
    for old in ("job.dat", "job.frd", "job.12d"):
        (work / old).unlink(missing_ok=True)
    np.savez_compressed(OUT / f"forward-{name}-{pull}.npz", displacement=found.displacement[-1],
                        force=found.force, truth=truth.force, nodes=part.nodes,
                        elements=part.elements, right=truth.displacement[-1][used])
    difference(name, pull)


def difference(name: str, pull: str) -> None:
    """Strain ln V of a forward run less that of the truth at the last load step."""
    from fe import Located
    from specimen import polar

    data = np.load(OUT / f"forward-{name}-{pull}.npz")
    part = Mesh(data["nodes"], data["elements"], np.array([0]), np.array([0]), 0)
    lines = np.arange(-22.5, 22.5, 0.14) + 0.07, np.arange(-14, 14, 0.14) + 0.07
    x, y = (v.ravel() for v in np.meshgrid(*lines))
    located = Located(part, np.stack([x, y], 1))
    at = y[located.inside]
    found, right = (polar(np.eye(2) + located.gradient(data[k])) for k in ("displacement", "right"))
    d = 1e6 * np.stack([(found - right)[:, i, j] for i, j in ((0, 0), (1, 1), (0, 1))])
    force = 100 * (data["force"] / data["truth"] - 1)[4:]
    text = []
    for half in (14.0, 8.8):
        rms = np.sqrt((d[:, abs(at) <= half] ** 2).mean(1))
        text.append(f"|y| < {half:4.1f}: 11, 22, 12 {rms.round()}, all {np.sqrt(rms**2 @ [1, 1, 2]):.0f}")
    print(f"{name} {pull}: " + "; ".join(text) + f"; force RMS {np.sqrt((force**2).mean()):.2f}%, "
          f"last {force[-1]:+.2f}%; {d.shape[1]} points")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("what", choices=["truths", "run", "check", "table", "forward", "difference"])
    parser.add_argument("name", nargs="?")
    parser.add_argument("pull", nargs="?")
    parser.add_argument("--threads", type=int, default=9)
    args = parser.parse_args()
    if args.what == "truths":
        truths()
    elif args.what == "run":
        run(args.name, args.pull, args.threads)
    elif args.what == "forward":
        forward(args.name, args.pull, args.threads)
    elif args.what == "table":
        table()
    else:
        {"check": check, "difference": difference}[args.what](args.name, args.pull)


if __name__ == "__main__":
    main()
