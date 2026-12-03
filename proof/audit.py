"""Independent elastic-star replay. Run with Python, NumPy, SciPy and SymPy."""

import itertools
import json
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

root = Path(__file__).resolve().parents[1]
path = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "submission/star.json"
law = json.loads(path.read_text())
x, y, z = sp.symbols("x y z")
F = 0
budget = 0
for term in law["terms"]:
    coef = sp.Rational(term["coefficient"])
    powers = set(itertools.permutations(term["powers"]))
    F += coef * sum(x**i * y**j * z**k for i, j, k in powers)
    budget += len(powers) * abs(coef)
central_energy = F.subs({x: 1, y: 1, z: 1})
F /= central_energy


def spherical(expr):
    return expr.subs({z: y}).expand()


rho = spherical(F)
f1, f2 = [spherical(F.diff(i)) for i in (x, y)]
f11, f12, f22, f23 = [
    spherical(F.diff(i, j)) for i, j in [(x, x), (x, y), (y, y), (y, z)]
]
G = sp.cancel((f1 - f2) / (x - y))
assert G.is_polynomial(x, y)
pr = 2 * x * f1 - rho
pt = 2 * y * f2 - rho
q = pt - pr


def dlogeta(p):
    return (-4 * x * p.diff(x) + 2 * y * p.diff(y)) / 3


def evaluator(expressions):
    # Expansion about the isotropic center preserves its cancellations in binary64.
    polynomials = [
        sp.horner(sp.Poly(e, x, y).shift_list([1, 1]).as_expr(), [x, y])
        for e in expressions
    ]
    return sp.lambdify([x, y], polynomials, modules="numpy", cse=True)


bulk = evaluator(
    [rho, pr, pt, q, pr.diff(x), pr.diff(y), dlogeta(pr), 2 * x * q.diff(x), dlogeta(q)]
)
acoustics = evaluator([f1, f2, f11, f12, f22, f23, G])
rho0, pc, _, _, pu0, _, E0, _, _ = bulk(0.0, 0.0)
D0 = 2 * pu0
chi = 3 * (D0 + E0)
d2 = -((rho0 + pc) * (rho0 / 3 + pc) + rho0 * E0) / (2 * D0)
h2 = (3 * d2 + rho0) / 5


def ode(r, state, omega2=0.0):
    u, v, mass, phi, log_displacement, traction_ratio = state
    rho, p, _, q, pu, pv, E, qd, qh = bulk(u - 1, v - 1)
    D = 2 * u * pu
    g = 1 - 2 * mass / r
    red = np.exp(3 * phi) / np.sqrt(g)
    gravity = (mass / r**2 + r * p) / g
    dv = 2 * v * (np.sqrt(u / (v * g)) - 1) / r
    dp = 2 * q / r - (rho + p) * gravity
    du = (dp - pv * dv) / pu
    potential = 4 * ((qd - q) / r) ** 2 + D * (
        (2 * q - 6 * qh) / r**2
        - 4 * dp / r
        + (6 * q / r - dp) * gravity
        - 2 * (rho + p) * p / g
    )
    dlog = (traction_ratio / red - 3 * (D + E)) / (r * D)
    ds = (3 * E / (r * D) - dlog) * traction_ratio - red * r * potential / D
    ds -= omega2 * r * (rho + p) * np.exp(phi) / g**1.5
    return du, dv, r * r * rho, gravity, dlog, ds


def surface(r, state):
    return bulk(state[0] - 1, state[1] - 1)[1]


surface.terminal = True
surface.direction = -1


def solve(r0, rtol):
    initial = [
        1 + (2 * d2 - 4 * h2 / 3) * r0 * r0,
        1 + 2 * h2 * r0 * r0 / 3,
        rho0 * r0**3 / 3,
        (rho0 / 3 + pc) * r0 * r0 / 2,
        0.0,
        chi,
    ]
    sol = solve_ivp(
        ode,
        (r0, 5.0),
        initial,
        method="DOP853",
        rtol=rtol,
        atol=rtol * 0.02,
        max_step=0.008,
        events=surface,
        dense_output=True,
    )
    assert sol.success and len(sol.t_events[0]) == 1
    radius = float(sol.t_events[0][0])
    r = np.linspace(r0, radius, 32769)
    profile = np.column_stack(([1.0, 1.0, 0.0, 0.0, 0.0, chi], sol.sol(r)))
    u, v, m, phi, logz, S = profile
    f1, f2, f11, f12, f22, f23, G = acoustics(u - 1, v - 1)
    a, c = 1 + v * G / f1, 1 + 2 * u * f11 / f1
    b, d = 1 + 2 * v * f22 / f2, 1 + u * G / f2
    e = 1 + v * (f22 - f23) / f2
    mixing = np.abs((2 * f12 + G) * np.sqrt(u * v / (f1 * f2)))

    def positive(A, B, C, D):
        # Equivalent to positive semidefiniteness for every angle.
        endpoints = np.minimum.reduce([A, B, C, D]) >= 0.0
        envelope = np.sqrt(np.maximum(A * D, 0.0)) + np.sqrt(np.maximum(B * C, 0.0))
        return endpoints & (envelope >= mixing)

    def lower_is_valid(s):
        return (s <= e).all() and positive(a - s, b - s, c - s, d - s).all()

    def upper_is_valid(s):
        return (s >= e).all() and positive(s - a, s - b, s - c, s - d).all()

    def threshold(test, lower):
        lo, hi = -1.0, 2.0
        assert test(lo) == lower and test(hi) != lower
        for _ in range(52):
            mid = (lo + hi) / 2
            if test(mid) == lower:
                lo = mid
            else:
                hi = mid
        return lo if lower else hi

    rho, p, pt, _, pu, *_ = bulk(u - 1, v - 1)

    def mode(w2, details=False):
        trajectory = solve_ivp(
            lambda r, y: ode(r, y, w2),
            (r0, radius),
            initial,
            method="DOP853",
            rtol=rtol,
            atol=rtol * 0.02,
            max_step=0.008,
        )
        assert trajectory.success
        return trajectory if details else trajectory.y[-1, -1] / chi

    endpoint = [mode(0.0), mode(0.002)]
    assert endpoint[0] > 0 > endpoint[1]
    omega2 = brentq(mode, 0.0, 0.002, xtol=2e-14)
    fundamental = mode(omega2, details=True)
    lapse2_center = (1 - 2 * m[-1] / radius) * np.exp(-2 * phi[-1])
    residual = float(fundamental.y[-1, -1] / chi)
    assert abs(residual) < 1e-9 and fundamental.y[4].min() > -10
    return dict(
        omega2_center=omega2,
        omega2_infinity=omega2 * lapse2_center,
        omega2_in_units_M_over_R3=omega2 * lapse2_center * radius**3 / m[-1],
        eigenmode_traction_residual=residual,
        eigenmode_min_displacement=float(np.exp(fundamental.y[4].min())),
        center_lapse_squared=float(lapse2_center),
        radius=radius,
        mass=float(m[-1]),
        compactness=float(m[-1] / radius),
        stability_indicator=float(S[-1] / chi),
        min_displacement=float(np.exp(logz.min())),
        speed_squared_min=threshold(lower_is_valid, True),
        speed_squared_max=threshold(upper_is_valid, False),
        min_density=float(rho.min()),
        min_tangential_pressure=float(pt.min()),
        min_radial_pressure=float(p.min()),
        min_dominant_energy_slack=float(np.minimum(rho - p, rho - pt).min()),
        min_radial_modulus=float((2 * u * pu).min()),
        min_acoustic_inertia=float(np.minimum(f1, f2).min()),
        min_stretch_squared=float(min(u.min(), v.min())),
        max_stretch_squared=float(max(u.max(), v.max())),
        surface_radial_pressure=float(p[-1]),
        surface_tangential_pressure=float(pt[-1]),
        center_start_radius=r0,
        relative_tolerance=rtol,
        radial_samples=len(u),
    )


print(
    json.dumps(
        dict(
            orbits=len(law["terms"]),
            central_energy=str(central_energy),
            degree=max(sum(v["powers"]) for v in law["terms"]),
            coefficient_budget=float(budget / central_energy),
            central_pressure=float(pc),
            central_D=float(D0),
            central_bulk=float(D0 + E0),
            runs=[solve(2e-5, 2e-10), solve(7e-6, 2e-12)],
        ),
        indent=2,
    )
)
