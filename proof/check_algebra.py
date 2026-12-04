"""Symbolically verify the restricted-family identity, the angular square decomposition and the discriminant shifts.

Both identities are checked directly from their stated closed forms, which follow by expanding the determinants by hand."""

import sympy as sp

u, v, t, g, h = sp.symbols("u v t g h")
a = -v * g * (1 - t) - 2 * u * h * t
b = -2 * v * h * (1 - t) - u * g * t
off2 = u * v * (2 * h - g) ** 2 * t * (1 - t)
trace = (1 - t + (u / v) * t) ** 2
assert sp.expand(a * b - off2 - 2 * h * g * v**2 * trace) == 0

A, B, C, D, y, k = sp.symbols("A B C D y k", nonnegative=True)
threshold = (A * D + B * C) ** 2
det = (A * A + C * C * y) * (B * B + D * D * y) - k * y
squares = (A * B - C * D * y) ** 2 + y * (threshold - k)
assert sp.expand(det - squares) == 0
print(
    "The restricted-family identity and the all-angle square decomposition hold identically."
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
