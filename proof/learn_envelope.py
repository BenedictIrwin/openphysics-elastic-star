"""Recover the angular envelope from synthetic two-by-two acoustic matrices."""

import json
import random
from fractions import Fraction
from pathlib import Path

from vitrify_mcp.exact_learning import VERSION, run

assert VERSION == "1.48.0"
rng = random.Random(3702)
rows = []
for i in range(180):
    A, B, C, D = [
        Fraction(rng.randrange(2, 60), rng.randrange(17, 48)) for j in range(4)
    ]
    a, b, c, d = A * A, B * B, C * C, D * D
    # The minimizing positive y is found by differentiating ab/y + cd*y.
    y = A * B / (C * D)
    threshold = (a + c * y) * (b + d * y) / y
    rows.append([float(A * D), float(B * C), float(threshold)])
payload = dict(kind="table", names=["p", "q", "k"], rows=rows, timeout_s=100)
reply = run.learned(payload)
out = Path(__file__).resolve().parents[1] / "evidence/learned-envelope.json"
out.write_text(
    json.dumps(
        dict(
            version=VERSION,
            revision="cc42df4c0958f062169ead5c3248758d6c3cddee",
            payload=payload,
            reply=reply,
        ),
        indent=2,
    )
    + "\n"
)
print(reply)
