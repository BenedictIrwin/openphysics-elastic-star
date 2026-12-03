"""Refine an independently obtained elastic law on its observed active constraints."""

import ctypes
import itertools
import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.linalg import null_space
from scipy.optimize import brentq

here = Path(__file__).resolve().parent
powers = sorted(
    (p for p in itertools.combinations_with_replacement(range(7), 3) if sum(p) <= 6),
    key=lambda p: (sum(p), p),
)
keys = [(i, j) for i in range(7) for j in range(7 - i)]
weights = np.array([len(set(itertools.permutations(p))) for p in powers])
# U converts symmetric powers of (x_i - 1) to ordinary symmetric monomial coefficients.
U = np.zeros((23, 23))
fields = np.zeros((23, 28, 14))
for ix, pattern in enumerate(powers):
    for i, j, k in set(itertools.permutations(pattern)):
        for a, b, c in itertools.product(range(i + 1), range(j + 1), range(k + 1)):
            if a <= b <= c:
                U[ix, powers.index((a, b, c))] += (
                    comb(i, a)
                    * comb(j, b)
                    * comb(k, c)
                    * (-1) ** (i + j + k - a - b - c)
                )
        s = j + k
        pr, pt, eta = 2 * i - 1, 2 * j - 1, (2 * s - 4 * i) / 3
        fields[ix, keys.index((i, s)), :7] += [
            1,
            pr,
            pt,
            2 * i * pr,
            eta * pr,
            2 * i * (pt - pr),
            eta * (pt - pr),
        ]
        for h, du, dv, factor in [
            (7, 1, 0, i),
            (8, 0, 1, j),
            (9, 2, 0, i * (i - 1)),
            (10, 1, 1, i * j),
            (11, 0, 2, j * (j - 1)),
            (12, 0, 2, j * k),
        ]:
            if factor:
                fields[ix, keys.index((i - du, s - dv)), h] += factor
    # Polynomial long division of (F1-F2) by (u-v) before numerical evaluation.
    residual = {k: v for k, v in zip(keys, fields[ix, :, 7] - fields[ix, :, 8]) if v}
    while residual:
        i, j = max(residual)
        val = residual.pop((i, j))
        fields[ix, keys.index((i - 1, j)), 13] += val
        reduced = i - 1, j + 1
        residual[reduced] = residual.get(reduced, 0.0) + val
        if residual[reduced] == 0:
            del residual[reduced]

shift = np.array(
    [
        [comb(i, a) * comb(j, b) if i >= a and j >= b else 0 for a, b in keys]
        for i, j in keys
    ]
)
basis = np.einsum("pq,qkj,ki->ijp", U, fields, shift).copy()
basis[abs(basis) < 1e-9] = 0
ptr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
integrate = ctypes.CDLL(str(here / "sensitivities.so")).integrate
integrate.argtypes = [ptr, ptr, ctypes.c_int, ptr]
integrate.restype = None


def data(x, n):
    result = np.empty((4 + 8 * (n + 1), 24))
    integrate(x, basis, n, result)
    return result[:4], result[4:].reshape(n + 1, 8, 24)


# Each window contains a distinct minimum identified during the initial search.
windows = [
    (0, 0.60, 0.75),
    (0, 0.82, 0.95),
    (0, 1.0, 1.0),
    (1, 0.14, 0.38),
    (1, 0.54, 0.73),
    (2, 0.48, 0.71),
    (2, 0.80, 0.92),
    (2, 0.94, 0.994),
    (3, 0.818, 0.856),
    (3, 1.0, 1.0),
]
W = np.r_[U[1:] * weights, np.zeros((1, 23))].T


def minjet(v, lo, hi):
    n = len(v) - 1
    l = round(lo * n)
    r = round(hi * n)
    k = l + np.argmin(v[l : r + 1, 0])
    m = np.clip(k, 2, n - 2)
    # Fourth-order interpolation of both the minimum and its parameter gradient.
    f = v[m - 2 : m + 3, 0]
    c = np.polynomial.polynomial.polyfit(np.arange(-2, 3), f, 4)
    a, b = max(l - m, -2), min(r - m, 2)
    der = np.polynomial.polynomial.polyder(c)
    der2 = np.polynomial.polynomial.polyder(der)
    t = float(k - m)
    for _ in range(4):
        h = np.polynomial.polynomial.polyval(t, der2)
        if h < 1e-15:
            break
        t = np.clip(t - np.polynomial.polynomial.polyval(t, der) / h, a, b)
    vv = v[k]
    w = np.array(
        [
            np.prod([(t - j) / (i - j) for j in range(-2, 3) if j != i])
            for i in range(-2, 3)
        ]
    )
    z = w @ v[m - 2 : m + 3]
    return z if z[0] <= vv[0] else vv


def phys(x, n, holes, sign):
    h, g = data(x, n)
    c = (np.r_[1.0, x[:-1]] @ U) * weights
    con = [h[2], h[1] - np.r_[0.00010011, np.zeros(23)]]
    for j, l, r in windows:
        con.append(minjet(g[:, j, :], l, r) - np.r_[1.25e-8, np.zeros(23)])
    con.append(np.r_[c @ sign - 999.99999, sign @ W] / 100)
    for j in holes:
        con.append(np.r_[c[j], W[j]] / 10)
    return np.r_[h[0, None, :], con]


def refine(x, n):
    holes = [2, 10]
    sign = np.sign((np.r_[1.0, x[:-1]] @ U) * weights)
    sign[holes] = 0
    h, g = data(x, n)
    rows = np.r_[
        g[:: max(n // 50, 1), :5, 1:].reshape(-1, 23) / 12, W / 900, np.eye(23) / 5000
    ]
    _, s, v = np.linalg.svd(rows, full_matrices=False)
    B = v.T / s

    def obs(y):
        f = phys(y, n, holes, sign)
        return f[:, 0], f[:, 1:] @ B

    def project(y):
        for k in range(12):
            f, j = obs(y)
            if max(abs(f[1:])) < 5e-13:
                break
            y = y + B @ np.linalg.lstsq(j[1:], -f[1:], rcond=None)[0]
        return y

    x = project(x)
    if n >= 1536:
        return x
    trust = 0.04
    for i in range(15):
        f, j = obs(x)
        constraints = j[1:]
        tangent = null_space(constraints, rcond=1e-11)
        multipliers = np.linalg.lstsq(constraints.T, j[0], rcond=1e-12)[0]
        weights_lagrangian = np.r_[1.0, -multipliers]
        projected_gradient = j[0] @ tangent
        curvature = []
        for col in tangent.T:
            dx = B @ col * 4e-6
            directional = (obs(x + dx)[1] - obs(x - dx)[1]) / 8e-6
            curvature.append(weights_lagrangian @ directional @ tangent)
        curvature = np.array(curvature)
        e, V = np.linalg.eigh(-(curvature + curvature.T) / 2)
        g = projected_gradient @ V
        damp = max(0.0, -e.min() + 1e-12)
        if np.linalg.norm(g / np.maximum(e + damp, 1e-14)) > trust:
            damp = brentq(
                lambda v: np.linalg.norm(g / np.maximum(1e-18, e + v)) - trust,
                damp,
                1e8,
            )
        step = B @ tangent @ V @ (g / np.maximum(e + damp, 1e-14))
        for k in range(12):
            alpha = 2.0**-k
            trial = project(x + alpha * step)
            f1, _ = obs(trial)
            c = (np.r_[1.0, trial[:-1]] @ U) * weights
            if (
                np.all(sign * c >= -0.002)
                and max(abs(f1[1:])) < 1e-7
                and f1[0] > f[0] + 1e-12
            ):
                x = trial
                trust = min(0.5, trust * 1.35) if alpha > 0.7 else trust * 0.9
                break
        else:
            trust *= 0.35
            if trust < 1e-5:
                break
    return x


if __name__ == "__main__":
    start = json.loads((here / "starting-law.json").read_text())
    c = np.zeros(23)
    for term in start["terms"]:
        c[powers.index(tuple(term["powers"]))] = float(term["coefficient"])
    x = np.r_[np.linalg.solve(U.T, c / (c @ weights))[1:], 1.186584]
    for n in (285, 720, 1536, 3500, 5500):
        x = refine(x, n)
    c = np.r_[1.0, x[:-1]] @ U
    terms = [
        dict(powers=p, coefficient=format(v, ".15f"))
        for p, v in zip(powers, c)
        if abs(v) > 1e-14
    ]
    Path("reconstructed-star.json").write_text(
        json.dumps(dict(terms=terms), indent=2) + "\n"
    )
