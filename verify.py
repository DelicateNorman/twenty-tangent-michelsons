"""Integer Bernstein verification of a separation on the relative-rotation domain."""

import json
from math import comb
from pathlib import Path

import numpy as np
from flint import fmpq as Q
from flint import fmpq_mpoly_ctx

ctx = fmpq_mpoly_ctx.get(["t", "x", "y"])
t, x, y = ctx.gens()


def check(ok):
    if not ok:
        raise ArithmeticError("invalid certificate")


def cheb(n, u):
    a, b = 1, u
    for _ in range(n):
        a, b = b, 2 * u * b - a
    return a


def rot(l, m, n):
    # Jacobi polynomial times half-angle factors
    a, b = (1 + t) / 2, (1 - t) / 2
    return sum(
        comb(l - n, l - m - i)
        * comb(l + n, i)
        * (-1) ** i
        * a ** ((m + n) // 2 + l - m - i)
        * b ** ((m - n) // 2 + i)
        for i in range(l - m + 1)
    )


def entry(l, m, n, e):
    if n > m:
        return entry(l, n, m, e)
    p, q = (m + n) // 4, (m - n) // 4
    v = rot(l, m, n) * cheb(p, x) * cheb(q, y)
    if n:
        v += e * rot(l, m, -n) * cheb(q, x) * cheb(p, y)
    return v


def polynomial(record):
    a = (1 + t) ** 2 / 4
    b = (1 - t) ** 2 / 4
    z = 2 * a * b * x * y
    r = a * a * (2 * x * x - 1)
    s = b * b * (2 * y * y - 1)
    L = a * a + b * b + z
    K = (21 * t - 4) * a * x + (21 * t + 14) * b * y
    h = -K / 2
    basis = (
        t,
        t * t,
        t**3,
        t**4,
        z,
        t * L,
        t * t * L,
        r,
        s,
        t * r,
        t * s,
        t * t * (r + s + z),
    )
    target = (0, Q(1, 3), 0, Q(1, 5), 0, 0, Q(22, 105), 0, 0, 0, 0, 0)
    scale = record["scale"]
    check(type(scale) is int and scale > 0 and len(record["base"]) == 12)
    f = 0
    for g, mu, w in zip(basis, target, record["base"], strict=True):
        check(type(w) is int)
        f += Q(w, scale) * (g + (g(1, 1, 1) - 19 * mu) / 18)
    for k, l, m, e, w in record["fixed"]:
        check(all(type(u) is int for u in (k, l, m, e, w)))
        check((k, l, m, e) in [(0, 4, 4, -1), (1, 2, 2, -1), (1, 2, 2, 1)])
        f += Q(w, scale) * (h**k * entry(l, m, m, e) + Q(1, 18))
    for k, l, e, coeff in record["positive"]:
        check(all(type(u) is int for u in (k, l, e, *coeff)))
        check(k in (0, 1) and e in (-1, 1) and 0 <= l <= 10)
        indices = [i for i in range(2 * k, l + 1, 4) if i or e == 1]
        check(len(indices) == len(coeff))
        for m, c in zip(indices, coeff):
            for n, d in zip(indices, coeff):
                if c * d:
                    w = Q(
                        c * d * (2 if max(m, n) else 1) * comb(2 * l, l + min(m, n)),
                        scale**2,
                    )
                    f += w * (h**k * entry(l, m, n, e) + Q(int(m == n), 18))
    return f, 4 - K**2


def bernstein(p, degrees):
    P = p.compose(2 * t - 1, 2 * x - 1, 2 * y - 1)
    b = np.full(tuple(d + 1 for d in degrees), Q(0), dtype=object)
    for idx, val in P.to_dict().items():
        b[idx] = val
    for axis, d in enumerate(degrees):
        a = np.moveaxis(b, axis, 0)
        v = np.array(
            [[Q(comb(i, j), comb(d, j)) for j in range(d + 1)] for i in range(d + 1)],
            dtype=object,
        )
        b = np.moveaxis((v @ a.reshape(d + 1, -1)).reshape(a.shape), 0, axis)
    e = max(abs(w) for w in b.flat)
    check(e > 0)
    return np.array(
        [int((w * (2**49) / e).ceil()) for w in b.flat], dtype=np.int64
    ).reshape(b.shape)


def split(arr, axis):
    a = np.moveaxis(arr, axis, 0)
    n = len(a)
    left = np.empty_like(a)
    right = np.empty_like(a)
    for i in range(n):
        left[i] = a[0]
        right[n - 1 - i] = a[-1]
        if i < n - 1:
            a = (a[1:] + a[:-1] + 1) // 2
    return np.moveaxis(left, 0, axis), np.moveaxis(right, 0, axis)


def exclude(a):
    p, c = a
    if p.max() < 0 or c.max() < 0:
        return True
    bad = p >= 0
    if c[bad].max() >= 0:
        return False
    L, R = 0, 1
    for v, w in zip(p[bad], c[bad]):
        v, w = int(v), -int(w)
        if v * R > L * w:
            L, R = v, w
    good = c > 0
    if not good.any():
        return True
    return all(-int(v) * R > int(w) * L for v, w in zip(p[good], c[good]))


def prove(f, c):
    deg = (13, 6, 6)
    check(all(d <= b for p in (f, c) for d, b in zip(p.degrees(), deg)))
    arrays = np.stack([bernstein(p, deg) for p in (f, c)])
    stack = [(arrays, 0, "")]
    leaves = depth = 0
    while stack:
        a, d, s = stack.pop()
        if exclude(a):
            leaves += 1
            depth = max(depth, d)
            continue
        if d >= 90:
            raise ArithmeticError(("could not separate", s))
        i = (1, 2, 1, 3)[d % 4]
        l, r = split(a, i)
        stack.extend([(l, d + 1, s + "0"), (r, d + 1, s + "1")])
    print("leaves and maximum depth", leaves, depth)


if __name__ == "__main__":
    record = json.loads(Path(__file__).with_name("witness.json").read_text())
    f, c = polynomial(record)
    print("polynomial degrees", f.degrees(), c.degrees())
    prove(f + Q(1, 1000000), c)
