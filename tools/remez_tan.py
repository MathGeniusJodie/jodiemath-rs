#!/usr/bin/env python3
"""Rational Remez fit for tan_wide's kernel.

  tan(r) ~= r * (1 + p0 y + p1 y^2) / (1 + q0 y + q1 y^2),   y = r^2

minimising the relative error over |r| <= 1 (the |x| < 1 lanes; reduced
arguments stay within pi/4). Double precision is plenty: the error is 3e-10.
Prints f32 coefficients (nearest) in Rust syntax. The shipped ones are these
moved by a few ulps to lower the f32 error of n/d and d/n.
"""
import math
import struct
import sys

R = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
NP, NQ = 2, 2
N = NP + NQ + 1
YMAX = R * R


def target(y):
    r = math.sqrt(y)
    return math.tan(r) / r if y > 1e-9 else 1 + y / 3


def rational(c, y):
    num = 1 + sum(c[j] * y ** (j + 1) for j in range(NP))
    den = 1 + sum(c[NP + j] * y ** (j + 1) for j in range(NQ))
    return num, den


def solve(a, b):
    n = len(b)
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(a[k][i]))
        a[i], a[p], b[i], b[p] = a[p], a[i], b[p], b[i]
        for k in range(n):
            if k != i:
                f = a[k][i] / a[i][i]
                a[k] = [x - f * z for x, z in zip(a[k], a[i])]
                b[k] -= f * b[i]
    return [b[i] / a[i][i] for i in range(n)]


xs = [YMAX / 2 * (1 - math.cos(math.pi * (i + 0.5) / N)) for i in range(N)]
c, e = [-1 / 9, 0.0, -4 / 9, 0.0], 0.0
for _ in range(30):
    # Newton on num - target * den * (1 +- e) = 0 at the reference points.
    for _ in range(15):
        a, b = [], []
        for i, x in enumerate(xs):
            s = 1 - 2 * (i & 1)
            g = target(x)
            num, den = rational(c, x)
            a.append(
                [x ** (j + 1) for j in range(NP)]
                + [-g * (1 + s * e) * x ** (j + 1) for j in range(NQ)]
                + [-g * den * s]
            )
            b.append(g * den * (1 + s * e) - num)
        d = solve(a, b)
        c = [u + v for u, v in zip(c, d)]
        e += d[-1]
    # Exchange: the largest error of each sign run on a fine grid.
    ext = []
    for k in range(1, 20001):
        y = YMAX * k / 20000
        num, den = rational(c, y)
        v = num / den / target(y) - 1
        if ext and ext[-1][1] * v > 0:
            if abs(v) > abs(ext[-1][1]):
                ext[-1] = (y, v)
        else:
            ext.append((y, v))
    while len(ext) > N:
        ext.pop(0 if abs(ext[0][1]) < abs(ext[-1][1]) else -1)
    xs = [y for y, _ in ext]

f32 = lambda v: struct.unpack("<f", struct.pack("<f", v))[0]
short = lambda v: next(s for s in (f"{f32(v):.{n}g}" for n in range(1, 12)) if f32(float(s)) == f32(v))
print(f"// |r| <= {R}: tan rel err {abs(e):.3g} (2^{math.log2(abs(e)):.1f})")
print("let p: [f32; 2] = [%s];" % ", ".join(short(v) for v in c[:NP]))
print("let q: [f32; 2] = [%s];" % ", ".join(short(v) for v in c[NP:]))
