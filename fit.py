"""Mid-cell search only, with exact cell-average kernel. Not a bound."""

import numpy as np
from scipy.optimize import brentq, minimize


def K(y):
    n = len(y)
    t = (np.arange(n) + 0.5) / n
    return (
        (1 - t) * np.cumsum(y) + (np.cumsum(((1 - t) * y)[::-1])[::-1] - (1 - t) * y)
    ) / n - y / (6 * n * n)



def solvebudget(n, pr=False):
    t = (np.arange(n) + 0.5) / n

    def solve(d):
        def obj(x):
            f = np.exp(x)
            z = K(1 / f) - d
            A = np.mean((t * f) ** 2)
            B = np.mean((z * f) ** 2)
            D = f.mean()
            val = 3 * np.sqrt(15 * A * B) / D
            return val, val * (
                (t * f) ** 2 / A + ((z * f) ** 2 - K(z * f * f) / f) / B - f / D
            ) / n

        return minimize(
            obj,
            -0.05 * t,
            method="L-BFGS-B",
            jac=True,
            bounds=[(-5, 0)] * n,
            options=dict(ftol=1e-15, gtol=1e-13, maxcor=20),
        )

    d = brentq(lambda u: solve(u).fun - 1, 0.23, 0.26, xtol=1.0e-12)
    f = np.exp(solve(d).x)
    z = K(1 / f) - d
    A = np.mean((t * f) ** 2)
    B = np.mean((z * f) ** 2)
    D = f.mean()
    beta = np.sqrt(B / A)
    lam = 2 / (3 * np.sqrt(15))
    G = 2 * np.mean(f * f * z) / beta
    corr = 2 * d * d + d * (3 * lam * D - lam * lam / (4 * d) * np.arctan(d / beta)) / G
    print(n, d, beta, D, G, corr, np.mean(f >= 0.999999))
    if pr:
        print(f[-n // 4 :: max(n // 40, 1)])
    return f


if __name__ == "__main__":
    for n in (12, 24, 60, 120, 360, 1080, 3240):
        solvebudget(n, n == 60)
