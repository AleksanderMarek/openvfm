# /// script
# dependencies = ["numpy"]
# ///
"""Reference values for tests/hill_plasticity.rs.

A line-by-line translation of reference/matlab/HillPlasticityC_nlgeom.m, written
without looking at the Rust code. Writes reference.csv next to this file:

    uv run tests/hill48_reference/generate.py

Strain (tensor shear) and stress are in specimen axes, except for the `rotating`
cases: these list ln U and R^T s R, in axes that turn with the material.
`rotation` is the angle of R, `material_angle` the one of the rolling direction,
both in degrees, counter-clockwise.
"""

from pathlib import Path

import numpy as np

E, NU = 200e3, 0.3
TOLERANCE = 1e-5  # options.tol in main_Identification.m, on seq^2 - Y^2
ITERATION_LIMIT = 300

# [s11, s22, s33, s12, hardening...]
PARAMETERS = {
    "linear": [180.0, 160.0, 210.0, 95.0, 1500.0],
    # s11 differs from K e0^n = 183.8 MPa.
    "Swift": [170.0, 190.0, 200.0, 105.0, 530.0, 0.01, 0.23],
}


def hardening(p, h, kind):
    slope_at = 1e-10 if p == 0 else p
    if kind == "linear":
        return h[0] + p * h[1], h[1]
    if kind == "Swift":
        return h[0] * (h[1] + p) ** h[2], h[2] * h[0] * (h[1] + slope_at) ** (h[2] - 1)
    if kind == "Ludwik":
        return h[0] + h[1] * p ** h[2], h[1] * h[2] * slope_at ** (h[2] - 1)
    raise ValueError(kind)


def rotate(x, r):
    y = r @ np.array([[x[0], x[2]], [x[2], x[1]]]) @ r.T
    return np.array([y[0, 0], y[1, 1], y[0, 1]])


def coefficients(params, kind):
    s11, s22, s33, s12 = params[:4]
    if kind == "Swift":
        h = params[4:7]
        s0 = hardening(0.0, h, kind)[0]
    else:
        h = [s11, *params[4:]]
        s0 = s11
    r11, r22 = (s0 / s11) ** 2, (s0 / s22) ** 2
    return r11, r22, r11 + r22 - (s0 / s33) ** 2, (s0 / s12) ** 2, h


def hill(params, kind, strain, rotations):
    """One point. `rotations` holds Rmatdef, from global to material axes."""
    r11, r22, r33, r12, h = coefficients(params, kind)
    d = E / (1 - NU**2) * np.array([[1, NU, 0], [NU, 1, 0], [0, 0, 0.5 * (1 - NU)]])
    p = np.array([[2 * r11, -r33, 0], [-r33, 2 * r22, 0], [0, 0, 2 * r12]])
    dp = d @ p

    def mapped(multiplier, trial, peeq, y):
        """Stress, plastic strain and excess for a multiplier. `y` is the yield
        stress of the previous iteration, as in the MATLAB code."""
        s = np.linalg.solve(np.eye(3) + multiplier * dp, trial)
        new = peeq + multiplier * (p @ s) @ s / y
        y, dy = hardening(new, h, kind)
        return s, new, y, dy, 0.5 * s @ p @ s - y**2

    def initial_guess(trial, peeq, y):
        bounds = np.array([1e-6, 2e-6])
        guess = -1000.0
        while guess < 0:
            res = [mapped(b, trial, peeq, y)[4] for b in bounds]
            a = (res[1] - res[0]) / (bounds[1] - bounds[0])
            guess = -(res[0] - a * bounds[0]) / a
            bounds = bounds * 0.01
        return guess

    stress, history, peeq = np.zeros(3), [], 0.0  # stress in global axes
    previous = np.zeros(3)
    for e, r in zip(strain, rotations):
        de = rotate(e - previous, r)
        previous = e
        de[2] *= 2
        trial = rotate(stress, r) + d @ de
        y, dy = hardening(peeq, h, kind)
        excess = 0.5 * trial @ p @ trial - y**2
        s = trial
        if excess >= 0:
            new, multiplier, iterations = peeq, initial_guess(trial, peeq, y), 0
            while abs(excess) > TOLERANCE:
                gradient = p @ s
                ds = -np.linalg.solve(np.eye(3) + multiplier * dp, d @ gradient)
                d1, d2 = gradient @ ds, gradient @ s
                slope = d1 - 2 * y * dy * (d2 + multiplier * d1) * y / (
                    y**2 + dy * multiplier * d2
                )
                if excess / slope > multiplier:
                    multiplier *= 0.9
                else:
                    multiplier -= excess / slope
                s, new, y, dy, excess = mapped(multiplier, trial, peeq, y)
                iterations += 1
                if iterations == ITERATION_LIMIT:
                    raise RuntimeError("not converged")
            peeq = new
        stress = rotate(s, r.T)
        history.append([*stress, peeq])
    return np.array(history)


def path(*segments):
    """Total strain from (end point, number of steps) segments."""
    points, start = [], np.zeros(3)
    for end, n in segments:
        end = np.array(end)
        points += [start + (end - start) * (i + 1) / n for i in range(n)]
        start = end
    return np.array(points)


def rotation_matrix(degrees):
    c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    return np.array([[c, -s], [s, c]])


PATHS = {
    "monotonic_small_steps": path(([-0.01, 0.03, 0.004], 100)),
    "monotonic_large_steps": path(([-0.02, 0.05, 0.01], 4)),
    "one_step": path(([-0.03, 0.10, 0.02], 1)),
    "unloading_reloading": path(
        ([-0.004, 0.01, 0.0], 15), ([-0.001, 0.003, 0.0], 15), ([-0.008, 0.02, 0.0], 20)
    ),
    "shear_reversal": path(([0, 0, 0.01], 15), ([0, 0, -0.01], 20), ([0, 0, 0.01], 20)),
    "equibiaxial": path(([0.02, 0.02, 0.0], 25)),
    "biaxial_with_shear": path(([0.02, 0.01, 0.003], 25)),
    "random": np.cumsum(np.random.default_rng(1).normal(0, 2e-3, (60, 3)), axis=0),
}


def main():
    rows = ["case,hardening,material_angle,rotation,e11,e22,e12,s11,s22,s12,peeq"]

    def write(case, kind, angle, rotation, strain, result):
        for a, e, r in zip(rotation, strain, result):
            numbers = ",".join(repr(float(v)) for v in [angle, a, *e, *r])
            rows.append(f"{case},{kind},{numbers}")

    for kind, params in PARAMETERS.items():
        for name, strain in PATHS.items():
            for angle in [0.0, 30.0] if name == "random" else [0.0]:
                r = [rotation_matrix(angle).T] * len(strain)
                result = hill(params, kind, strain, r)
                write(name, kind, angle, np.zeros(len(strain)), strain, result)

        # Stretch to 5%, then rotate at constant stretch, then stretch further.
        # `gradual` is the rotation level of a real test: 3 degrees while stretching.
        log_u = path(([-0.02, 0.05, 0.005], 20), ([-0.02, 0.05, 0.005], 5), ([-0.03, 0.07, 0.007], 10))
        histories = {
            "rotating_gradual": np.linspace(3 / 35, 3, 35),
            "rotating_5_steps": np.concatenate([np.zeros(20), np.linspace(9, 45, 5), np.full(10, 45)]),
            "rotating_1_step": np.concatenate([np.zeros(20), np.full(15, 45)]),
        }
        for name, angles in histories.items():
            r = [rotation_matrix(a) for a in angles]
            log_v = np.array([rotate(e, q) for e, q in zip(log_u, r)])
            result = hill(params, kind, log_v, [q.T for q in r])
            for i, q in enumerate(r):
                result[i, :3] = rotate(result[i, :3], q.T)
            write(name, kind, 0.0, angles, log_u, result)

    Path(__file__).with_name("reference.csv").write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
