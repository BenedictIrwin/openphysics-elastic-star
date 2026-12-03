"""Symbolically verify the two learned formulas and the angular square decomposition."""

import json
from pathlib import Path
import sympy as sp

folder = Path(__file__).resolve().parents[1] / "evidence"
revision = "cc42df4c0958f062169ead5c3248758d6c3cddee"


def learned(name, variables):
    record = json.loads((folder / f"learned-{name}.json").read_text())
    assert record["version"] == "1.48.0" and record["revision"] == revision
    assert record["reply"]["status"] == "verified"
    return sp.sympify(record["reply"]["closed_form"], locals=variables)


u, v, t, g, h = sp.symbols("u v t g h")
a = -v * g * (1 - t) - 2 * u * h * t
b = -2 * v * h * (1 - t) - u * g * t
off2 = u * v * (2 * h - g) ** 2 * t * (1 - t)
trace = learned("trace", {"r": u / v, "t": t})
assert sp.expand(a * b - off2 - 2 * h * g * v**2 * trace) == 0

A, B, C, D, y, k = sp.symbols("A B C D y k", nonnegative=True)
threshold = learned("envelope", {"p": A * D, "q": B * C})
det = (A * A + C * C * y) * (B * B + D * D * y) - k * y
squares = (A * B - C * D * y) ** 2 + y * (threshold - k)
assert sp.expand(det - squares) == 0
print(
    "Both recovered formulas and the all-angle square decomposition hold identically."
)

x1, x2, x3 = sp.symbols("x1 x2 x3")
discriminant = (x1 - x2) ** 2 * (x2 - x3) ** 2 * (x3 - x1) ** 2
on_sphere = {x1: u, x2: v, x3: v}
for term in (discriminant, *(discriminant.diff(x) for x in (x1, x2, x3))):
    assert term.subs(on_sphere) == 0
for i, j, multiplier in [(x1, x1, 0), (x1, x2, 0), (x2, x2, 2), (x2, x3, -2)]:
    assert (
        sp.expand(discriminant.diff(i, j).subs(on_sphere) - multiplier * (u - v) ** 4)
        == 0
    )
print(
    "The degree-six discriminant preserves the spherical energy and gives the stated shear shifts."
)
