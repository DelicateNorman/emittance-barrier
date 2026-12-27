"""Independent floating collocation. No uniqueness or globality test."""

import numpy as np
from scipy.integrate import solve_bvp, simpson
from scipy.optimize import brentq

lam = 2 / (3 * np.sqrt(15))


def field(t, z, H, b):
    L = b * t * t + z * z / b
    H = np.maximum(H, 0)
    low = np.zeros_like(t)
    high = np.ones_like(t)
    for _ in range(55):
        a = (low + high) * 0.5
        below = (2 * L * a - lam) * a**2 < 2 * H / b
        low = np.where(below, a, low)
        high = np.where(below, high, a)
    return (low + high) * 0.5


def ode(t, v, p):
    z, x, H, u = v[:4]
    b = p[0]
    f = field(t, z, H, b)
    A, B = b * (t * f) ** 2, (z * f) ** 2 / b
    return np.array([-x, 1 / f, -u, f * f * z, A - B, A + B - lam * f])


def boundary(v, w, p):
    return np.r_[v[1], v[3:], w[2], w[4:]]


def run(tol):
    t = np.linspace(0.0, 1.0, 100)
    guess = np.array(
        [0.28 - 0.53 * t * t, t, 0.06 * (1 - t * t), 0.12 * t, t * 0, t * 0]
    )
    sol = solve_bvp(ode, boundary, t, guess, p=[0.375], tol=tol, max_nodes=12000)
    assert sol.success
    b = sol.p[0]
    d = -sol.y[0, -1]

    def cutoff(x):
        z, _, H = sol.sol(x)[:3]
        return 2 * (b * x * x + z * z / b) - lam - 2 * H / b

    s = brentq(cutoff, 0.45, 0.9)
    t = np.linspace(0, 1, 20001)
    z, _, H, u = sol.sol(t)[:4]
    f = field(t, z, H, b)
    D = simpson(f, x=t)
    G = 2 * u[-1] / b
    corr = 2 * d * d + d * (3 * lam * D - lam**2 / (4 * d) * np.arctan(d / b)) / G
    A = simpson((t * f) ** 2, x=t)
    B = simpson((z * f) ** 2, x=t)
    print(
        "residual target",
        tol,
        "nodes",
        sol.x.size,
        "d,b,cutoff,tail,c,F2",
        d,
        b,
        s,
        f[-1],
        corr,
        135 * A * B / D**2,
    )


if __name__ == "__main__":
    run(1e-6)
    run(1e-9)
