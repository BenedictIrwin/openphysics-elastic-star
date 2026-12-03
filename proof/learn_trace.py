"""Recover the angular acoustic determinant for a nonlinear volumetric perturbation."""

from pathlib import Path
from fractions import Fraction as F
import json, random
from vitrify_mcp.exact_learning import run, VERSION

assert VERSION == "1.48.0"
rng = random.Random(37)
rows = []
for i in range(160):
    v = F(rng.randrange(35, 95), 100)
    ratio = F(rng.randrange(22, 98), 100)
    u = ratio * v
    t = F(rng.randrange(1, 100), 100)
    c, d = F(rng.randrange(2, 12), 9), F(rng.randrange(1, 9), 7)
    H = F(-rng.randrange(1, 6), 29)
    # Unnormalized complement of the acoustic tensor on the meridional plane
    g = -(c + d * v)
    f11 = H
    f22 = H
    f12 = c + d * v + H
    first = -v * g * (1 - t) - 2 * u * f11 * t
    second = -2 * v * f22 * (1 - t) - u * g * t
    off2 = u * v * (2 * f12 + g) ** 2 * t * (1 - t)
    a = (first * second - off2) / (2 * H * g * v**2)
    rows.append([float(ratio), float(t), float(a)])
p = dict(kind="table", names=["r", "t", "y"], rows=rows, timeout_s=100)
reply = run.learned(p)
(Path(__file__).resolve().parents[1] / "evidence/learned-trace.json").write_text(
    json.dumps(
        dict(
            version=VERSION,
            revision="cc42df4c0958f062169ead5c3248758d6c3cddee",
            payload=p,
            reply=reply,
        ),
        indent=2,
    )
    + "\n"
)
print(VERSION, reply.get("status"), reply.get("closed_form"), str(reply)[:1300])
