"""Numerical diagnostic: piecewise linear product integration. No interval claims."""

import numpy as np
from scipy.linalg import solve_toeplitz, matmul_toeplitz
from scipy.sparse.linalg import LinearOperator, eigs
from scipy.special import roots_legendre, sici
from scipy.optimize import brentq


def g(x):
    return 2 / (x + np.hypot(2, x)) ** 2


def q(x):
    return 2 * g(x) / np.hypot(2, x)


def shape(s):
    t = np.hypot(2, s)
    return q(s) * (2 / t + s / t**2)


def experiment(L, n, order=12, angles=64, endpoints=False):
    h = L / n
    nodes = np.arange(n + 1) * h
    x, w = roots_legendre(order)
    t = (x + 1) / 2
    v = w * h / 2
    s = nodes[:-1, None] + t * h
    y, z = roots_legendre(angles)
    b = 2 * np.sin(np.pi * (1 + y) / 4)

    def matrix(k):
        a = k @ ((1 - t) * v)
        d = k @ (t * v)
        edge = np.r_[a, 0.0]
        col = edge + np.r_[a[0], d]

        def apply(u):
            return matmul_toeplitz(col, u) - edge * u[0] - edge[::-1] * u[-1]

        return col, edge, apply

    p = shape(s)
    col, edge, op = matrix(p)
    rhs = q(L - nodes)
    first = np.zeros(n + 1)
    first[0] = 1
    # Two endpoint columns correct the full Toeplitz solve.
    r = solve_toeplitz(first - col, np.column_stack((rhs, edge, edge[::-1])))
    u = r[:, 0] - r[:, 1:] @ np.linalg.solve(np.eye(2) + r[[0, -1], 1:], r[[0, -1], 0])
    assert max(abs(op(np.ones(n + 1)) + q(nodes) + rhs - 1)) < 1e-11
    assert max(abs(u + u[::-1] - 1)) < 1e-8
    assert max(abs(u - op(u) - rhs)) < 1e-8
    expa = 2 / (nodes + np.hypot(nodes, 2))
    integ = (expa + expa**3 / 3) / 2
    T = 2 * (g(L) * (1 - u[-1]) + 0.5 * u[0] - np.dot(np.diff(integ), np.diff(u)) / h)
    steady = 8 / (3 * T)
    dist = np.hypot(s[..., None], b)
    kernel = z * (b / dist) ** 4 / 4

    def root(lam):
        k = p + np.sum(np.expm1(lam * dist) * kernel, axis=2)
        _, _, act = matrix(k)
        A = LinearOperator((n + 1, n + 1), matvec=act, dtype=float)
        return (
            eigs(
                A,
                k=1,
                which="LR",
                tol=2e-13,
                v0=np.ones(n + 1),
                return_eigenvectors=False,
            )[0].real
            - 1
        )

    guess = 2 * np.pi**2 / (3 * steady**2)
    rate = brentq(root, 0, max(3 * guess, 10 / (L + 1) ** 2), xtol=1.0e-15)
    transient = np.pi * np.sqrt(2 / 3 / rate)
    if endpoints:
        _, _, op = matrix(p + np.sum(np.expm1(rate * dist) * kernel, axis=2))
        A = LinearOperator((n + 1, n + 1), matvec=op, dtype=float)
        _, ev = eigs(A, k=1, which="LR", tol=1.0e-13, v0=np.ones(n + 1))
        phi = ev[:, 0].real
        _, _, deriv = matrix(np.sum(np.exp(rate * dist) * dist * kernel, axis=2))
        return np.array(
            [-2 * u[0] ** 2, -(phi[-1] ** 2) / np.trapezoid(phi * deriv(phi), dx=h)]
        )
    return T, rate, steady, transient, transient - steady


if __name__ == "__main__":
    si, ci = sici(np.pi)
    print(
        "limiting difference",
        3 / 8 * (2 * (ci - np.euler_gamma - np.log(np.pi)) + np.pi * si - 2),
    )
    for L in [0.1, 0.5, 1, 2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128, 256]:
        n = max(80, int(L * 8))
        val = np.array(experiment(L, n))
        fine = np.array(experiment(L, 2 * n))
        print(L, n, *((4 * fine - val) / 3), "shift", fine[-1] - val[-1], flush=True)
    for L, n in ((1, 320), (8, 512), (32, 1024), (86, 2048)):
        delta = L * 1.0e-4

        def both(j):
            a = np.array(experiment(L + delta, j)[:2])
            b = np.array(experiment(L - delta, j)[:2])
            return np.array([experiment(L, j, endpoints=True), (a - b) / (2 * delta)])

        coarse = both(n // 2)
        fine = both(n)
        endpoint, fd = (4 * fine - coarse) / 3
        rel = max(abs(endpoint / fd - 1))
        print("length derivatives", L, endpoint, fd, rel, flush=True)
        assert rel < 2.0e-5
