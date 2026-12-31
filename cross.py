"""Independent spinor evaluation, interpolation and integer sign check."""

import json
from functools import cache
from math import comb, lcm
from pathlib import Path

import numpy as np
import verify
from flint import fmpq as Q
from flint import fmpq_mat, fmpq_poly


def require(ok):
    if not ok:
        raise ArithmeticError("cross-check failed")


@cache
def middle(l, n, b):
    # Project a rotated raw tensor sum onto one fixed output word.
    # Here b is the tangent of the half-angle of the y rotation.
    p = fmpq_poly([1, -b])
    q = fmpq_poly([b, 1])
    return [
        (p ** (l + m) * q ** (l - m))[l - n] * comb(2 * l, l + m) / (1 + b * b) ** l
        for m in range(-l, l + 1)
    ]


def angle(j):
    b = Q(j, 3)
    return (1 - b * b) / (1 + b * b), 2 * b / (1 + b * b)


@cache
def phase(i, p):
    c, s = angle(i)
    a, b = Q(1), Q(0)
    for _ in range(abs(p)):
        a, b = a * c - b * s, a * s + b * c
    return a, b if p >= 0 else -b


@cache
def plane(p, q):
    return np.array(
        [
            [
                phase(i, p)[0] * phase(j, q)[0] - phase(i, p)[1] * phase(j, q)[1]
                for j in range(7)
            ]
            for i in range(7)
        ],
        dtype=object,
    )


def values(record, b):
    t = (1 - b * b) / (1 + b * b)
    x = plane(1, 0)
    y = plane(0, 1)
    A = x * ((1 + t) ** 2 / 4)
    B = y * ((1 - t) ** 2 / 4)
    h = -(5 * ((A + B) + (A - B)) + 7 * (A * (3 * t - 2) + B * (3 * t + 2))) * Q(1, 2)
    r = 2 * A**2 - (1 + t) ** 4 / 16
    s = 2 * B**2 - (1 - t) ** 4 / 16
    z = 2 * A * B
    L = (1 + 6 * t * t + t**4) / 8 + z
    vals = [
        t + Q(1, 18),
        t * t - Q(8, 27),
        t**3 + Q(1, 18),
        t**4 - Q(7, 45),
        z,
        t * L + Q(1, 18),
        t * t * L - Q(313, 1890),
        r + Q(1, 18),
        s,
        t * r + Q(1, 18),
        t * s,
        t * t * (r + s + z) + Q(1, 18),
    ]
    scale = record["scale"]
    total = sum(v * Q(w, scale) for w, v in zip(record["base"], vals, strict=True))
    for k, _, _, e, w in record["fixed"]:
        total += ((h * (A + e * B) if k else r - s) + Q(1, 18)) * Q(w, scale)
    for k, l, e, row in record["positive"]:
        entries = {}
        for m, w in zip(
            [m for m in range(l + 1) if m % 4 == 2 * k and (m > 0 or e == 1)],
            row,
            strict=True,
        ):
            if w:
                entries[m] = Q(w, scale)
                if m:
                    entries[-m] = e * entries[m]
        norm = sum(w * w * comb(2 * l, l + m) for m, w in entries.items())
        P = sum(
            plane((m + n) // 4, (m - n) // 4) * (a * d * middle(l, n, b)[m + l])
            for m, a in entries.items()
            for n, d in entries.items()
        )
        total += (P * h if k else P) + norm / 18
    return total, 4 - 4 * h * h


def transform(data, nodes):
    for axis, xs in enumerate(nodes):
        r = len(xs)
        gram = fmpq_mat(
            [
                [
                    comb(r - 1, j) * ((1 + x) / 2) ** j * ((1 - x) / 2) ** (r - 1 - j)
                    for j in range(r)
                ]
                for x in xs
            ]
        )
        s = np.moveaxis(data, axis, 0)
        matrix = fmpq_mat(s.reshape(r, -1).tolist())
        z = (gram.inv() * matrix).tolist()
        data = np.moveaxis(np.array(z, dtype=object).reshape(s.shape), 0, axis)
    scale = lcm(*(int(x.denominator) for x in data.flat))
    return np.array([int(v * scale) for v in data.flat], dtype=object).reshape(
        data.shape
    )


def half(data, j):
    d = data.shape[j] - 1
    weights = np.array(
        [[comb(i, k) << (d - i) for k in range(d + 1)] for i in range(d + 1)],
        dtype=object,
    )
    u = np.moveaxis(data, j, 0)
    a = u.reshape(d + 1, -1)
    left = (weights @ a).reshape(u.shape)
    right = (weights @ a[::-1]).reshape(u.shape)[::-1]
    return np.moveaxis(left, 0, j), np.moveaxis(right, 0, j)


def passes(F, G):
    # Find an open separating interval by direct comparisons.
    if F.max() < 0 or G.max() < 0:
        return True
    bad = F >= 0
    if G[bad].max() >= 0:
        return False
    numer, denom = 0, 1
    for u, v in zip(F[bad], G[bad]):
        if u * denom > -v * numer:
            numer, denom = u, -v
    return (F[G > 0] * denom + G[G > 0] * numer < 0).all()


def exhaust(P, C):
    stack = [(P, C, 0)]
    leaves = maxdepth = 0
    while stack:
        f, c, d = stack.pop()
        if passes(f, c):
            leaves += 1
            maxdepth = max(d, maxdepth)
        else:
            require(d < 60)
            j = (2, 0, 1, 0)[d % 4]
            stack.extend((u, v, d + 1) for u, v in zip(half(f, j), half(c, j)))
    print("Exact alternative tree", leaves, maxdepth)


if __name__ == "__main__":
    record = json.loads(Path(__file__).with_name("witness.json").read_text())
    f, c = verify.polynomial(record)
    nodes = [[angle(j)[0] for j in range(r)] for r in [14, 7, 7]]
    P, C = [], []
    for i, t in enumerate(nodes[0]):
        p, q = values(record, Q(i, 3))
        for j, x in enumerate(nodes[1]):
            for k, y in enumerate(nodes[2]):
                require(p[j, k] == f(t, x, y))
                require(q[j, k] == c(t, x, y))
        P.append(p)
        C.append(q)
    print("686 exact spinor comparisons passed", flush=True)
    exhaust(transform(np.array(P) + Q(1, 1000000), nodes), transform(np.array(C), nodes))


def controls(record):
    from copy import deepcopy

    for i in range(8):
        altered = deepcopy(record)
        if i == 0:
            altered["scale"] = 0
        if i == 1:
            altered["fixed"][1][1] = 3
        if i == 2:
            altered["positive"][2][0] = 2
        if i == 3:
            altered["positive"][2][2] = 0
        if i == 4:
            altered["positive"][2][3].pop()
        if i == 5:
            altered["positive"] = []
        if i == 6:
            altered["base"] = [0] * 12
        if i == 7:
            altered["base"][0] = 100000000000000
        try:
            verify.prove(*verify.polynomial(altered))
        except ArithmeticError:
            continue
        raise AssertionError("unexpected success in negative control")
    print("Eight altered records rejected")


if __name__ == "__main__":
    controls(record)
