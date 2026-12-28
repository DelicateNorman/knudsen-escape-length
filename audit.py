"""Cross-check the cell integrals by direct flight geometry; bound the limit by series."""

import numpy as np
from math import pi, sin, factorial
from scipy.integrate import quad
from flint import arb, ctx
from certify import column, g, primitives, need


def moment(s, j):
    def f(phi):
        b = 2 * sin(phi / 2)
        return b**4 * (s * s + b * b) ** (j / 2 - 2) / (2 * pi)

    return quad(f, 0, pi, epsabs=2e-13, epsrel=2e-13)[0]


def check():
    for h in (0.03125, 0.5, 2.0):
        a = arb(h)
        j1, j2 = zip(*(primitives(a * i) for i in range(7)))
        j0 = [g(a * i) + a * i / 2 for i in range(7)]
        for j, vals in enumerate((j0, j1, j2)):
            for k, ref in enumerate(column(vals, a)):

                def integrate(u):
                    return (1 - abs(u)) * moment(h * (u + k), j) * h

                num = quad(
                    integrate, -1, 1, points=[0], epsabs=1.0e-11, epsrel=1.0e-11
                )[0]
                need(abs(float(ref) - num) < 1e-10, "cell integral")
        print("18 triangular cell integrals verified numerically", h)
    # Independently separate the axial slope w and the cross-section chord.
    for k, j, ref in [(0, 0, 1.0), (1, 0, 2.0), (2, 0, 16 / 3), (0, 2, 8 / 3)]:
        A = quad(lambda t: (2 * sin(t)) ** (1 + k + j), 0, pi)[0]
        B = quad(lambda t: 2 * (1 + t * t) ** (k / 2 - 2) * t**j, 0, np.inf)[0]
        need(abs(A * B / (2 * pi) - ref) < 1.0e-11, "total moment")
        print("flight moment", k, j, A * B / (2 * pi))


def constant():
    p = arb.pi()

    def integral(n):
        return (
            3
            * (
                sum(
                    2 * (-1) ** k * p ** (2 * k) / (2 * k * factorial(2 * k))
                    + (-1) ** (k + 1)
                    * p ** (2 * k)
                    / ((2 * k - 1) * factorial(2 * k - 1))
                    for k in range(1, n + 1)
                )
                - 2
            )
            / 8
        )

    # Adjacent partial sums enclose the integral: signs in each combined term alternate.
    bounds = integral(20).union(integral(21))
    need(arb(".19555") < bounds < arb(".19556"), "constant bracket")
    print("series enclosure", bounds.str(20))

    def integrand(t):
        return (-4 * sin(pi * t / 2) ** 2 + pi * (1 - t) * sin(pi * t)) / t

    result = 3 * quad(integrand, 0, 1)[0] / 8
    need(abs(float(bounds) - result) < 1e-14, "quadrature")
    print("direct integral", result)


if __name__ == "__main__":
    ctx.prec = 160
    check()
    constant()
