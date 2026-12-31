"""Recompute the fifth-moment thresholds and check the diagonal corrections."""
import json
from fractions import Fraction as Q
from math import comb
from pathlib import Path


def require(ok):
    if not ok:
        raise ArithmeticError("inconsistent moment calculation")


w = json.loads(Path(__file__).with_name("witness.json").read_text())
scale = w["scale"]
weights = [Q(a, scale) for a in w["base"]]
diagonal = [1, 1, 1, 1, 0, 1, 1, 1, 0, 1, 0, 1]
means = [0, Q(1, 3), 0, Q(1, 5), 0, 0, Q(22, 105), 0, 0, 0, 0, 0]
A = sum(a * (d - h) for a, d, h in zip(weights, diagonal, means, strict=True))
b = -(weights[9] + weights[10]) / 16
C = [Q(0), Q(0)]
for k, ell, m, eta, v in w["fixed"]:
    require((k, ell, m, eta) in ((0, 4, 4, -1), (1, 2, 2, -1), (1, 2, 2, 1)))
    C[k] += Q(v, scale)
for k, ell, eta, row in w["positive"]:
    indices = [m for m in range(ell + 1) if m % 4 == 2 * k and (m or eta == 1)]
    for m, v in zip(indices, row, strict=True):
        C[k] += Q(v, scale)**2 * comb(2 * ell, ell - m) * (2 if m else 1)
D = A + C[0] - 8 * C[1]
require(A == Q(-110496785431, 500000000000))
require(b == Q(3498673263, 160000000000))
require(C == [Q(1668764242351159258108, 10**22), Q(-7743529635595254506, 10**22)])
require(D == Q(-479223229184078705844, 10**22))
for n, floor in ((17, "0.01436"), (18, "0.00680"), (19, "0.0000433")):
    delta = Q(n - 17, 2)
    offset = sum(a * ((n - 1) * (d - 19 * h) / Q(18) + n * h - d)
                 for a, d, h in zip(weights, diagonal, means, strict=True))
    offset += sum(c * (Q(n - 1, 18) - delta**k) for k, c in enumerate(C))
    require(offset == (n - 19) * D / 18)
    require(n == 19 or offset != (n - 19) * (A + C[0] - Q(17, 2) * C[1]) / 18)
    m = (Q(n - 1, 10**6) + offset) / (n * b)
    require(Q(floor) < m < Q(4, 75))
    print(n, "M >", m)
