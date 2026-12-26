"""Tables of the Yld2000-2D part of the DC04 study, from the stored fits.

    uv run --project scripts/dic python studies/dc04/report.py [--json target/dc04_yld2000/report.json]

Measures are those of `studies/dc04/protocol.md`. The program `dc04_yld2000` gives stress ratio,
r and force; the curves of the dogbone and bulge tests come from `data/dc04/reference`.
"""

import argparse
import json
import subprocess
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FITS = ROOT / "target/dc04_yld2000"
PROGRAM = ROOT / "target/release/examples/dc04_yld2000"
ANGLES = np.arange(0, 91, 5)
AXES = [0, 9, 18]  # of ANGLES
E, NU = 200e3, 0.3
STRAIN = np.linspace(0.002, 0.1, 50)
BULGE = np.linspace(0.01, 0.1, 50), np.linspace(0.1, 0.3, 50)
RB = 0.77  # published
R_SCATTER = 0.08, 0.09, 0.13  # published, one standard deviation of three specimens
LAW = "164,459,0.43"
# Published parameters; those of Yld2000-2D with the flow curve of equation 25.
SOURCES = {
    "dogbones, Hill48, yield stresses": f"hill,{LAW},166.3,201.2,94.1",
    "dogbones, Hill48, r-values": f"hill,{LAW},166.1,201.2,104.6",
    "dogbones and bulge, Yld2000-2D, 10 MPa": f"yldfull,{LAW},1.071,1.000,0.774,0.899,0.923,0.880,0.975,1.010",
    "dogbones and bulge, Yld2000-2D, 25 MPa": f"yldfull,{LAW},1.061,0.994,0.663,0.879,0.899,0.740,0.964,1.092",
    "paper, set 1, Yld2000-2D": f"yldfull,{LAW},1.120,0.979,0.913,0.900,0.930,1.067,1.009,0.857",
    "paper, set 1 and bulge, Yld2000-2D": f"yldfull,{LAW},1.090,0.982,0.752,0.902,0.920,0.900,0.977,0.968",
}
MEMBERS = {
    "all": "30-1 30-2 45-1 45-3 45-4 60-1 60-2",
    "set1": "30-2 45-3 60-2",
    "set2": "30-1 45-1 60-1",
    "good": "30-1 45-3 45-4 60-1",
    "30+45": "30-1 30-2 45-1 45-3 45-4",
    "30+60": "30-1 30-2 60-1 60-2",
    "45+60": "45-1 45-3 45-4 60-1 60-2",
    "30": "30-1 30-2",
    "45": "45-1 45-3 45-4",
    "60": "60-1 60-2",
}
SOUND = [f"DN-{t}" for t in MEMBERS["all"].split()]
BENT = ["DN-30-3", "DN-45-2", "DN-60-3"]


def stress(law: list[float], ratio: float, strain: np.ndarray) -> np.ndarray:
    y0, k, n = law
    return ratio * (y0 + k * (np.asarray(strain) * ratio) ** n)


def rms(values: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.square(values))))


def reference() -> dict:
    """Curves and r of the dogbone tests, and the two ranges of the bulge test."""
    folder = ROOT / "data/dc04/reference"
    out = {"curves": [], "each": [], "r": [], "r_each": [], "bulge": []}
    for angle in (0, 45, 90):
        curves, ratios = [], []
        for file in sorted(folder.glob(f"DB-{angle}-*.csv")):
            axial, across, s = np.genfromtxt(file, delimiter=",", skip_header=1).T
            curves.append(crossing(axial, s, STRAIN))
            used = (axial > 0.08) & (axial < 0.12)
            slope = (axial[used] @ across[used]) / (axial[used] @ axial[used])
            ratios.append(-slope / (1 + slope))
        assert len(curves) == 3
        out["each"].append(np.array(curves))
        out["curves"].append(np.mean(curves, 0))
        out["r"].append(float(np.mean(ratios)))
        out["r_each"].append(ratios)
    for at in BULGE:
        curves = []
        for file in sorted(folder.glob("bulge-*.csv")):
            exx, eyy, s = np.genfromtxt(file, delimiter=",", skip_header=1).T
            curves.append(crossing(exx + eyy - 2 * (1 - NU) / E * s, s, at))
        out["bulge"].append(np.mean(curves, 0))
    return out


def crossing(strain: np.ndarray, s: np.ndarray, at: np.ndarray) -> np.ndarray:
    """Linear between the first point beyond each strain and the one before it."""
    first = np.array([np.argmax(strain >= e) for e in at])
    assert (first > 0).all()
    part = (at - strain[first - 1]) / (strain[first] - strain[first - 1])
    return s[first - 1] + part * (s[first] - s[first - 1])


def truth() -> dict:
    """What the dogbone tests are for the simulated ones."""
    m = describe("sim1", {"truth": SOURCES["dogbones and bulge, Yld2000-2D, 10 MPa"]})["truth"]
    return {
        "curves": [stress(m["law"], m["ratio"][i], STRAIN) for i in AXES],
        "r": [m["r"][i] for i in AXES],
        "bulge": [stress(m["law"], m["biaxial"], at) for at in BULGE],
        "material": m,
    }


def describe(name: str, sources: dict[str, str]) -> dict[str, dict]:
    file = FITS / f"describe-{name}.txt"
    file.write_text("".join(f"{k.replace(',', ';')},{v}\n" for k, v in sources.items()))
    text = subprocess.run([PROGRAM, "describe", name, file], check=True, capture_output=True, text=True).stdout
    found = [json.loads(line) for line in text.splitlines()]
    return dict(zip(sources, found))


def fits(name: str) -> dict[str, dict]:
    """Of the best end of every stored fit: parameters, and how the starts ended."""
    out = {}
    for file in sorted(FITS.glob(f"{name}-*.csv")):
        model, fields, group = file.stem.removeprefix(f"{name}-").split("-", 2)
        rows = [line.split(",") for line in file.read_text().splitlines()[1:]]
        out[f"{model} {fields} {group}"] = {
            "model": model, "fields": fields, "group": group,
            "text": f"{'hill' if model == 'hill' else 'yld'}," + ",".join(rows[0][4:]),
            "ssr": float(rows[0][2]),
            "converged": sum(r[0] == "1" for r in rows),
            "same": sum(r[1] == "1" for r in rows),
            "evaluations": sorted(int(r[3]) for r in rows)[len(rows) // 2],
        }
    return out


def second(name: str) -> dict[str, str]:
    """The second solution of Yld2000-2D, `cycle` in `yld2000.sh`, without and with the limit of 0.3."""
    out = {}
    for lowest, label in (("-0.5", "second"), ("0.3", "second at the limit")):
        for file in sorted(FITS.glob(f"second{lowest}-{name}-*.txt")):
            last = file.read_text().splitlines()[-1]
            if last.startswith("parameters: "):
                out[f"yld {label} {file.stem.split('-', 2 if lowest == '0.3' else 3)[-1]}"] = "yld," + last.split(": ")[1]
    return out


def judge(m: dict, against: dict, force: dict[str, list[float]]) -> dict:
    curves = [100 * (stress(m["law"], m["ratio"][i], STRAIN) / c - 1) for i, c in zip(AXES, against["curves"])]
    bulge = [100 * (stress(m["law"], m["biaxial"], at) / c - 1) for at, c in zip(BULGE, against["bulge"])]
    r = [m["r"][i] for i in AXES]
    return {
        "yield": [float(stress(m["law"], q, 0.002)) for q in m["ratio"]],
        "curve_rms": [rms(c) for c in curves],
        "curve_mean": [float(c.mean()) for c in curves],
        "stress_error": rms([rms(c) for c in curves]),
        "r": r,
        "r_error": rms(np.subtract(r, against["r"])),
        "bulge_rms": [rms(c) for c in bulge],
        "bulge_mean": [float(c.mean()) for c in bulge],
        "force_rms": {t: 100 * rms(np.subtract(f, force[t])) / rms(force[t]) for t, f in m["force"].items()},
        "force_mean": {t: 100 * (np.sum(f) / np.sum(force[t]) - 1) for t, f in m["force"].items()},
    }


def sound(m: dict, stored: dict) -> str:
    if stored["converged"] == 0:
        return "none converged"
    return "negative r" if min(m["r"]) < 0 else ""


def three(values: list[float], digits: int) -> str:
    return ", ".join(f"{v:.{digits}f}" for v in values)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--json", type=Path, default=FITS / "report.json")
    args = parser.parse_args()
    dogbones, true = reference(), truth()
    result = {
        "angles": ANGLES.tolist(), "strain": STRAIN.tolist(),
        "dogbones": {
            "curves": np.array(dogbones["curves"]).tolist(), "each": np.array(dogbones["each"]).tolist(),
            "r": dogbones["r"], "r_each": dogbones["r_each"], "bulge": np.array(dogbones["bulge"]).tolist(),
        },
        "truth": true["material"], "sets": {},
    }
    at_yield = [c[0] for c in dogbones["curves"]]
    print(f"Dogbone tests: stress at 0.002 {three(at_yield, 1)}; r {three(dogbones['r'], 2)}")
    print(f"Simulated truth: stress {three([c[0] for c in true['curves']], 1)}; r {three(true['r'], 2)}, biaxial ratio {true['material']['biaxial']:.3f}, rb {true['material']['rb']:.2f}")
    for name in ("real", "keep", "matchid", "sim1", "sim2", "sim3"):
        stored = fits(name)
        if not stored:
            continue
        measured = not name.startswith("sim")
        folder = ROOT / ("data/yld2000_dn/dic" + name[3:] if not measured else "data/dc04_matchid" if name == "matchid" else "data/dc04_dic")
        sources = {k: v["text"] for k, v in stored.items()} | second(name) | (SOURCES if measured else {})
        found = describe(name, sources)
        tests = next(iter(found.values()))["force"]
        force = {t: np.loadtxt(folder / t / "FGlob.csv").tolist() for t in tests}
        rows = {}
        for key, m in found.items():
            entry = judge(m, dogbones if measured else true, force) | {
                k: m[k] for k in ("law", "ratio", "r", "biaxial", "rb") if k != "r"
            } | {"r_all": m["r"]}
            if key in stored:
                entry |= {k: stored[key][k] for k in ("model", "fields", "group", "ssr", "converged", "same", "evaluations")}
                entry["note"] = sound(m, stored[key])
                entry["reconstructed"] = m["force"]
            rows[key] = entry
        result["sets"][name] = {"rows": rows, "force": force}
        print(f"\n## {name}\n")
        print("| Fit | Stress at 0.002, 0/45/90 | Curves, RMS % (mean) | Stress error, % | r, 0/45/90 | r error | Biaxial ratio, rb | Bulge to 0.1, to 0.3, RMS % (mean) | Converged, same, of 8 | |")
        print("|" + "---|" * 10)
        for key, e in rows.items():
            curves = ", ".join(f"{a:.1f} ({b:+.1f})" for a, b in zip(e["curve_rms"], e["curve_mean"]))
            bulge = ", ".join(f"{a:.1f} ({b:+.1f})" for a, b in zip(e["bulge_rms"], e["bulge_mean"]))
            ends = f"{e['converged']}, {e['same']}" if "converged" in e else ""
            print(f"| {key} | {three([e['yield'][i] for i in AXES], 1)} | {curves} | {e['stress_error']:.1f} | {three(e['r'], 2)} | {e['r_error']:.2f} | {e['biaxial']:.3f}, {e['rb']:.2f} | {bulge} | {ends} | {e.get('note', '')} |")
        print("\nForce, RMS % (mean); [ ] = fitted\n")
        print("| Fit | " + " | ".join(tests) + " |\n|" + "---|" * (len(tests) + 1))
        for key, e in rows.items():
            group = e.get("group", "")
            seen = MEMBERS[group].split() if group in MEMBERS else group.replace("DN-", "").replace("!", "").split("+")
            cells = [f"{e['force_rms'][t]:.1f} ({e['force_mean'][t]:+.1f})" for t in tests]
            print(f"| {key} | " + " | ".join(f"[{c}]" if t.replace("DN-", "") in seen else c for t, c in zip(tests, cells)) + " |")
    args.json.write_text(json.dumps(result) + "\n")


if __name__ == "__main__":
    main()
