"""Certify the ordering of steady and escape lengths, by positive operator bounds."""

import argparse
import numpy as np
from scipy.fft import rfft, irfft
from scipy.sparse.linalg import cg, LinearOperator, eigsh
from flint import acb, arb, arb_poly, ctx


def need(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def g(x):
    return 2 / ((x * x + 4).sqrt() + x) ** 2


def primitives(s):
    pi = arb.pi()
    t = (s * s + 4).sqrt()
    if s == 0:
        first = 16 / (3 * pi)
    else:
        m = 4 / (s * s + 4)
        first = (
            4
            * t
            * ((1 + m) * acb(m).elliptic_e().real - (1 - m) * acb(m).elliptic_k().real)
            / (3 * pi * m)
        )
    second = (
        s * s / 2
        - s**4 / 24
        + s * t * (s * s - 14) / 24
        - 3 * (s / 2).asinh()
        + 8 * s / 3
    )
    return first, second


def column(values, h):
    a = [2 * (values[1] - values[0]) / h]
    return a + [
        (values[j - 1] + values[j + 1] - 2 * values[j]) / h
        for j in range(1, len(values) - 1)
    ]


def apply(col, x):
    n = len(x)
    poly = arb_poly(col[:0:-1] + col) * arb_poly(x)
    return [poly[n - 1 + j] for j in range(n)]


def floating(col):
    v = np.array(list(map(float, col)))
    spectrum = rfft(np.r_[v, 0.0, v[:0:-1]])
    n = len(v)

    def action(x):
        return irfft(spectrum * rfft(x, n=2 * n))[:n]

    return action


def steady(L, n, h):
    v = [g(h * j) for j in range(n + 1)]
    p = column([x + h * j / 2 for j, x in enumerate(v)], h)
    rhs = [(v[i] - v[i + 1]) / h for i in reversed(range(n))]
    act = floating(p)
    mat = LinearOperator((n, n), matvec=lambda x: x - act(x), dtype=float)
    sol, info = cg(mat, np.array(list(map(float, rhs))), rtol=1e-13)
    need(info == 0, "no static trial")
    u = list(map(arb, sol.tolist()))
    pu = apply(p, u)
    res = [x - y - b for x, y, b in zip(u, pu, rhs)]
    trial = arb(1) / 2 + h * sum(x * (r - b) for x, r, b in zip(u, res, rhs))
    gap = 4 * g(L) / (L * L + 4).sqrt()
    loss = h * sum(x * x for x in res) / gap
    chi = 4 * (arb(4) / 3) ** 2 * (h / arb.pi()) ** 2
    lower = (trial - loss) / (1 + chi)
    need(lower > 0 and trial > 0, "static bound")
    factor = 3 * arb.pi() ** 2 / 8
    print("transmission bounds", (2 * lower).str(12), (2 * trial).str(12), flush=True)
    return p, factor * lower**2, factor * trial**2


def check(length, n, direction):
    L = arb(length)
    h = L / n
    p, lo, hi = steady(L, n, h)
    lam = lo if direction == "above" else hi
    F, H = zip(*(primitives(j * h) for j in range(n + 1)))
    a, b = column(F, h), column(H, h)
    need(all(x > 0 for x in a + b), "time moment sign")
    need(
        a[0] + 2 * sum(a[1:]) < 2 and b[0] + 2 * sum(b[1:]) < arb(16) / 3,
        "time moment area",
    )
    col = [x + lam * y + lam**2 * z / 2 for x, y, z in zip(p, a, b)]
    need(all(c > 0 for c in col), "positivity")
    mat = LinearOperator((n, n), matvec=floating(col), dtype=float)
    _, v = eigsh(mat, k=1, which="LA", v0=np.ones(n), tol=1.0e-14)
    u = [arb(abs(float(x))) for x in v[:, 0]]
    need(all(x > 0 for x in u), "trial vector")
    ratios = [a / b for a, b in zip(apply(col, u), u)]
    top = lam * (L * L + 4).sqrt()
    need(top < 4, "flight bound")
    remainder = lam**3 * top.exp() * (4 + 6 * L.log()) / 6
    chi = (h / arb.pi()) ** 2 * 4 * (arb(4) / 3) ** 2 * lam * (3 * top).exp()
    need(chi < 1, "mesh")
    penalty = 2 * chi / (1 - chi)
    margins = [
        r - 1 if direction == "above" else 1 - r - remainder - penalty for r in ratios
    ]
    print(
        "tested rate",
        lam.str(12),
        "remainder",
        remainder.str(6),
        "projection",
        penalty.str(6),
    )
    print("approximate least signed margin", min(map(float, margins)), flush=True)
    need(all(x > 0 for x in margins), "ordering not certified")
    print(
        "certified escape length",
        direction,
        "steady length at",
        length,
        "with",
        n,
        "cells",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("length", type=int)
    cli.add_argument("direction", choices=["above", "below"])
    cli.add_argument("cells", type=int)
    cli.add_argument("--bits", type=int, choices=[96, 128, 192, 256], default=128)
    args = cli.parse_args()
    if args.length < 1 or args.cells < 4:
        cli.error("need length >=1 and >=4 cells")
    ctx.prec = args.bits
    check(args.length, args.cells, args.direction)
