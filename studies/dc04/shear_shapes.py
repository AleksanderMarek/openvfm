"""Does a test at 45 degrees with shear give the equibiaxial stress? Tables and figure.

    P="uv run --project scripts/fe --with matplotlib python studies/dc04/shear_shapes.py"
    $P cut 45-perforated-cross       # that test up to the largest plastic strain of notched 45
    $P cut 45 45-perforated-cross    # notched 45 with as much of its work below 5 MPa as the cross
    $P tests                         # plastic strain, work and stress states of every test
    $P camera hourglass              # options of stereo_images.py: the view of studies/specimens
    $P noise noisy1                  # of the image pairs at rest
    $P table exact [MODEL...]        # every stored fit against the truth of its own tests
    $P figure OUTPUT.png SET...      # sets as `30+60+45-hourglass`

`shear_shapes.sh` runs all of it, after `hardening.py` made the tests. Measures and rules:
last part of `protocol.md`; results: `log.md`.
"""

import csv
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import convolve

import hardening as h
from hardening import OUT, ROOT, ev

FITS = ROOT / "target/dc04_yld2000"
REFERENCE = "30+45+60"
TRUTHS = "fixed", "full"
STATES = "shear", "tension", "plane strain", "equibiaxial"
LEVELS = 10.0, 20.0


# -------------------------------------------------------------- the line s11 = s22, with s12


def on_line(angle) -> np.ndarray:
    """Stress in material axes: 0 is shear, 90 equibiaxial, 45 tension at 45 degrees."""
    a = np.radians(angle)
    return np.stack([np.sin(a), np.sin(a), np.cos(a)], -1)


def plane_strain(alphas) -> float:
    """Where the sheet pulled at 45 degrees keeps its width."""
    a = np.linspace(45, 90, 9001)
    n = ev.normal(alphas, on_line(a))
    return float(a[np.argmin(abs(n[:, 0] + n[:, 1] - n[:, 2]))])


def larger_stress(m: ev.EvolvingYld2000, work: float, angle) -> np.ndarray:
    """Larger principal stress, MPa, after this plastic work of the law of `m` itself."""
    p = np.r_[0, np.geomspace(1e-8, 1, 20001)]
    p = np.interp(work, m.work(p), p)
    s = on_line(np.asarray(angle, float))
    return m.flow_stress(p) / ev.equivalent(m.at(p), s) * (s[..., 0] + s[..., 2])


def misses(m: ev.EvolvingYld2000, truth: ev.EvolvingYld2000) -> np.ndarray:
    """(level, state) of `STATES`: fit less truth, MPa, at the same direction of stress."""
    out = []
    for work in LEVELS:
        angles = [0, 45, plane_strain(truth.at(h.strain_at(work))), 90]
        out.append(larger_stress(m, work, angles) - larger_stress(truth, work, angles))
    return np.array(out)


# ------------------------------------------------------------------------------------ tests


def tests_of(group: str) -> tuple[str, ...]:
    return tuple(group.split("+"))


def mean_truth(name: str, group: str) -> np.ndarray:
    p, weight = h.level_shares(name, tests_of(group))
    edges = np.searchsorted(np.cumsum(weight), np.linspace(0, 1, 401)[1:-1:2])
    return ev.properties(h.material(name, 0).at(p[edges])).mean(0)


def low_share(name: str, d) -> np.ndarray:
    """Share of the plastic work up to each load step which was done below 5 MPa."""
    m, full = h.material(name, 0), np.vstack([0 * d["p"][:1], d["p"]])
    dw = np.diff(m.work(full), axis=0) * d["area"]
    low = m.work((full[1:] + full[:-1]) / 2) < 5
    total = np.cumsum(dw.sum(1))
    return np.cumsum((dw * low).sum(1)) / np.where(total > 0, total, np.nan)


def cut(test: str, like: str | None = None) -> None:
    """Links to the first load steps of `<test>`: as `<test>-cut` up to the one whose largest
    plastic strain is nearest to that of notched 45 at its end, or as `<test>-low` up to the
    one with the share of plastic work below 5 MPa which the test `like` has at its end."""
    kind = "low" if like else "cut"
    for name in TRUTHS:
        whole = np.load(OUT / f"p-{name}-{test}.npz")
        if like:
            aim = low_share(name, np.load(OUT / f"p-{name}-{like}.npz"))[-1]
            found = low_share(name, whole)
        else:
            aim = np.load(OUT / f"p-{name}-45.npz")["p"][-1].max()
            found = whole["p"].max(1)
        steps = int(np.nanargmin(abs(found - aim))) + 1
        for folder in (OUT / f"{name}_exact", OUT / name):
            old, new = folder / test, folder / f"{test}-{kind}"
            for path in sorted(old.rglob("*.csv")):
                place = new / path.relative_to(old)
                if path.stem.isdigit() and int(path.stem) >= steps:
                    continue
                place.parent.mkdir(parents=True, exist_ok=True)
                if path.name == "FGlob.csv":
                    place.write_text("\n".join(path.read_text().split()[:steps]) + "\n")
                elif not place.exists():
                    place.symlink_to(path.resolve())
        np.savez_compressed(OUT / f"p-{name}-{test}-{kind}.npz", p=whole["p"][:steps],
                            area=whole["area"], state=whole["state"][:steps])
        print(f"{name} {test}-{kind}: {steps} steps, largest p {whole['p'][steps - 1].max():.3f}, "
              f"found {found[steps - 1]:.3f}, aim {aim:.3f}")


def camera(shape: str) -> None:
    """As in `studies/specimens/gallery.py`."""
    from shapes import CAMERA, OUTLINES, STEP, VIEWS, picture

    view = picture(OUTLINES[shape], VIEWS[shape])
    sides = sorted(CAMERA, reverse=view.wide > view.high)
    print("--roi", OUTLINES[shape].roi, "--step", STEP, "--scale", view.scale, "--camera", *sides,
          "--centre", view.left + view.wide / 2, view.bottom + view.high / 2,
          "--target", view.scale / 0.02)


def slopes(u, x, y, ok) -> np.ndarray:
    """Gradient of u along x and y at the points `ok`, by weighted planes like the solver."""
    r = np.arange(-8, 9)
    window = np.exp(-0.5 * (r[:, None] ** 2 + r**2) / 2.65**2)
    x, y = np.nan_to_num(x), np.nan_to_num(y)
    total = lambda v: convolve(np.where(ok, v, 0.0), window, mode="constant")[ok]
    one = total(np.ones_like(x))
    mean = lambda v: total(v) / one
    mx, my, mu = mean(x), mean(y), mean(u)
    xx, yy, xy = mean(x * x) - mx**2, mean(y * y) - my**2, mean(x * y) - mx * my
    ux, uy = mean(u * x) - mu * mx, mean(u * y) - mu * my
    det = xx * yy - xy**2
    return np.stack([ux * yy - uy * xy, uy * xx - ux * xy]) / det


def noise(route: str) -> None:
    """Of the three image pairs at rest: displacement in pixels without its best plane, and
    strain after the plane fit of the solver, sigma 2.65 points, without its mean."""
    rms = lambda v: float(np.sqrt((v**2).mean()))
    for folder in sorted(p for t in TRUTHS for p in (OUT / f"{t}_{route}").glob("*_unloaded")):
        name = folder.parent.name.split("_")[0]
        test = folder.name.removesuffix("_unloaded")
        read = lambda name, folder=folder: np.genfromtxt(folder / f"{name}.csv", delimiter=",")
        x, y = read("X"), read("Y")
        ok, steps = np.isfinite(x), [p.stem for p in (folder / "Ux").glob("*.csv")]
        u = np.stack([[np.where(ok, read(f"{c}/{t}"), 0) for t in steps] for c in ("Ux", "Uy")])
        columns = np.stack([np.ones(ok.sum()), x[ok], y[ok]], 1)
        flat = u[..., ok] - u[..., ok] @ np.linalg.pinv(columns).T @ columns.T
        g = np.array([[slopes(v, x, y, ok) for v in c] for c in u])  # (component, pair, 2, point)
        setup = h.json.loads((OUT / f"images/{name}-{test}/setup.json").read_text())
        pixels = [rms(v) / setup["mm_per_pixel"] for v in flat]
        e = np.stack([g[0, :, 0], g[1, :, 1], (g[0, :, 1] + g[1, :, 0]) / 2])
        e = e - e.mean(-1, keepdims=True)
        print(f"{name:5s} {test:22s} pixels {np.round(pixels, 4)}, strain 11, 22, 12 "
              f"{[round(1e6 * rms(v)) for v in e]} microstrain, {setup['mm_per_pixel']:.4f} mm per pixel")


def tests() -> None:
    print("p at the end: 50, 95, 100% of the area | share of plastic work below 5, above 20, above "
          "60 MPa | by state, mean stress over flow stress below -0.1, to 0.25, 0.75, 0.95, above; "
          "the last with p above 0.04")
    for path in sorted(OUT.glob("p-*.npz")):
        _, name, test = path.stem.split("-", 2)
        d, m = np.load(path), h.material(name, 0)
        area, full = d["area"] / d["area"].sum(), np.vstack([0 * d["p"][:1], d["p"]])
        order = np.argsort(full[-1])
        q = np.interp([0.5, 0.95, 1], np.cumsum(area[order]), full[-1][order])
        dw = np.diff(m.work(full), axis=0) * area
        level = m.work((full[1:] + full[:-1]) / 2)
        share = [dw[level < 5].sum(), dw[level > 20].sum(), dw[level > 60].sum()]
        by = np.histogram(d["state"], [-9, -0.1, 0.25, 0.75, 0.95, 9], weights=dw)[0]
        by = [*by, dw[(d["state"] > 0.95) & (d["p"] > 0.04)].sum()]
        share, by = (" ".join(f"{100 * x / dw.sum():5.1f}" for x in v) for v in (share, by))
        print(f"{name:5s} {test:24s} {len(d['p'])} steps | {q.round(3)} | {share} | {by}")


# ------------------------------------------------------------------------------------- fits


def fit_of(name: str, route: str, model: str, group: str):
    """The material, converged and same among the starts, SSR, alphas on their bounds."""
    path = FITS / f"dc04_hardening_{name}_{route}-{model}-half-{group}.csv"
    if not path.exists():
        return None
    try:
        found, best, values = h.fitted(path, model)
    except ValueError as error:
        print(f"not a material: {error}")
        return None
    rows = list(csv.reader(path.read_text().splitlines()[1:]))
    bound = sum(min(abs(v - 0.3), abs(v - 3)) < 1e-6 for v in values[3:])
    return found, sum(r[0] == "1" for r in rows), sum(r[1] == "1" for r in rows), float(best[2]), bound


def groups(name: str, route: str, model: str) -> list[str]:
    start = f"dc04_hardening_{name}_{route}-{model}-half-"
    found = [p.stem.removeprefix(start) for p in FITS.glob(start + "*.csv")]
    return sorted(found, key=lambda g: (g != REFERENCE, not g.startswith("30+60"), g))


def table(route: str, models: list[str]) -> None:
    for name in (*TRUTHS, "early"):
        truth = h.material(name, 0)
        print(f"\n{name}: s45/s0, sb/s0 | r at 0, 45, 90 | rb | E, MPa | shear, tension, plane "
              "strain, equibiaxial at 10; at 20 MPa | SSR | converged, same | on bounds | gaps closed")
        for work in (5, 10, 20, 40):
            v = ev.properties(truth.at(h.strain_at(work)))
            print(f"  truth at {work:2d} MPa {'':27s} {v[1]:.3f} {v[3]:.3f} | {v[4:7].round(2)} | {v[7]:.2f}")
        for model in models:
            reference = None
            for group in groups(name, route, model):
                found = fit_of(name, route, model, group)
                if found is None:
                    continue
                m, converged, same, ssr, bound = found
                if not all((OUT / f"p-{name}-{t}.npz").exists() for t in tests_of(group)):
                    continue
                v, right = ev.properties(m.at(0.01)), mean_truth(name, group)
                off, d = np.abs(v - right)[[5, 3]], misses(m, truth)
                reference = off if group == REFERENCE else reference
                gap = "" if reference is None else (1 - off / reference).round(2)
                print(f"{model:9s}{group:34s} {v[1]:.3f} {v[3]:.3f} | {v[4]:.2f} {v[5]:.2f} {v[6]:.2f} | "
                      f"{v[7]:.2f} | {np.sqrt((d**2).mean()):5.1f} | {d[0].round(1)} {d[1].round(1)} | "
                      f"{ssr:.2e} | {converged} {same} | {bound} | {gap}")
                if model == models[0]:
                    print(f"{'':9s}{'  truth, mean over its work':34s} {right[1]:.3f} {right[3]:.3f} | "
                          f"{right[4]:.2f} {right[5]:.2f} {right[6]:.2f} | {right[7]:.2f}")


# ----------------------------------------------------------------------------------- figure

STYLES = {
    "30+45+60": ("#257de0", "notched at 30, 45 and 60"),
    "30+60": ("#8a8a8a", "notched at 30 and 60 only"),
    "30+60+45-hourglass": ("#00b894", "notched at 30 and 60, hourglass at 45"),
    "30+60+45-perforated-cross": ("#f47230", "notched at 30 and 60, perforated cross at 45"),
    "45-perforated-cross": ("#6a4ce2", "perforated cross at 45 alone"),
}
INK, MUTED = "#191919", "#666666"


def figure(output: Path, sets: list[str], route: str = "exact", work: float = 20.0) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#c2c2c2", "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.labelcolor": MUTED, "text.color": INK, "axes.titlesize": 12.5})
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.6), sharey="row")
    line, turn = np.linspace(0, 90, 361), np.arange(0, 91.0)
    for (upper, lower), name, title in zip(axes.T, TRUTHS, (
            "Surface does not change with plastic work", "Surface changes as measured on DC04")):
        truth = h.material(name, 0)
        flow = truth.flow_stress(h.strain_at(work))
        r = lambda a: np.array([ev.r_value(a, x) for x in turn])
        upper.axhline(0, color=INK, lw=2.5)
        lower.fill_between(turn, *(r(truth.at(h.strain_at(w))) for w in (5.0, 40.0)),
                           color="#d9d9d9", lw=0, label="truth, 5 to 40 MPa of plastic work")
        lower.plot(turn, r(truth.at(h.strain_at(10.0))),
                   color=INK, lw=2.5, label="truth at 10 MPa")
        for group in sets:
            found = fit_of(name, route, "yld", group)
            if found is None:
                raise SystemExit(f"no fit of {name} {group}")
            colour, label = STYLES[group]
            style = dict(color=colour, lw=2.2, label=label)
            upper.plot(line, larger_stress(found[0], work, line) - larger_stress(truth, work, line), **style)
            lower.plot(turn, r(found[0].at(0.01)), **style)
        marks = [0, 45, plane_strain(truth.at(h.strain_at(work))), 90]
        for x in marks:
            upper.axvline(x, color="#e7e7e7", lw=1, zorder=0)
        upper.set(title=f"{title}\n", xticks=marks, xlim=(0, 90), xlabel="")
        upper.set_xticklabels(["shear", "tension at 45°", "plane strain", "\nequibiaxial"])
        for label, side in zip(upper.get_xticklabels(), ("left", "center", "center", "right")):
            label.set_ha(side)
        upper.text(0, 1.02, f"Yield stress, fit less truth, at {work:.0f} MPa of plastic work "
                   f"(0° flow stress {flow:.0f} MPa)", transform=upper.transAxes, color=MUTED, fontsize=10.5)
        lower.set(xticks=range(0, 91, 15), xlim=(0, 90), xlabel="Angle of pull to the rolling direction, degrees")
        lower.set_title("r-value against angle", loc="left", color=MUTED, fontsize=10.5)
        for ax in (upper, lower):
            ax.grid(axis="y", color="#e7e7e7", lw=0.8)
            ax.set_axisbelow(True)
    axes[0, 0].set_ylabel("MPa")
    axes[1, 0].set_ylabel("r")
    handles, labels = axes[1, 1].get_legend_handles_labels()
    fig.suptitle("Can a test with shear replace a biaxial test? Fits of one Yld2000-2D surface, "
                 + {"exact": "exact strain"}.get(route, route), x=0.06, ha="left", fontsize=15)
    fig.legend(handles, labels, loc="lower center", ncols=4, frameon=False)
    fig.tight_layout(rect=(0, 0.075, 1, 0.985))
    fig.savefig(output, dpi=130, facecolor="white")


def main() -> None:
    what, *rest = sys.argv[1:] or ["help"]
    if what == "cut":
        cut(*rest)
    elif what == "camera":
        camera(rest[0])
    elif what == "noise":
        noise(rest[0])
    elif what == "tests":
        tests()
    elif what == "table":
        table(rest[0], rest[1:] or ["yld", "bulge", "bulgelaw"])
    elif what == "figure":
        figure(Path(rest[0]), rest[1:])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
