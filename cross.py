"""Independent real-ball check: integrate slopes backward; Newton tangent proposals."""

from flint import arb, ctx
from barrier import S, P, V


def sample(xs, ys, x):
    for lft, rgt, a, b in zip(xs, xs[1:], ys, ys[1:]):
        if lft <= x <= rgt:
            return arb(a + ((b - a) * (x - lft)) // (rgt - lft)) / 1000
    raise ValueError


def verify():
    ctx.prec = 140
    n = 300
    k = 10
    s = [sample(range(0, 21 * n, n), S, 20 * i + 10) for i in range(n)]
    g = [arb(0)]
    for a in s:
        g.append(g[-1] + a / n)
    G = [arb(0)] * (n + 1)
    for i in reversed(range(n)):
        G[i] = G[i + 1] + (g[i] + g[i + 1]) / (2 * n)
    grid = [1100]
    while grid[-1] > 40:
        grid.append(max(40, (10 * grid[-1] + 10) // 11))
    low = arb(1)
    count = 0
    for w in grid:
        v = arb(w) / 100
        alpha = sample(V, P, w)
        H = [z + alpha * (n - i) / n for i, z in enumerate(G)]
        assert all(h > 0 for h in H[:-1]) and H[-1] == 0
        B = arb("0.3443") * v
        total = arb(0)
        for i in range(n):
            h = H[i].min(H[i + 1])
            r = arb(i + 1) / n
            lb = arb(10000)
            for j in range(k + 1):
                z = 1 - r * j / k
                A = arb("0.997") * (v * i / n) ** 2 + z**2 - (r / (2 * k)) ** 2
                assert A > 0
                a, b, c = float(A), float(B), float(h)
                p = b / (2 * a) + (c / (2 * a)) ** (1 / 3)
                for _ in range(7):
                    p -= (2 * a * p - b - c / p**2) / (2 * a + 2 * c / p**3)
                p = arb(p)
                assert p > 0
                slope = h / (p * p)
                lb = lb.min(2 * p * slope - s[i] * z - ((B + slope) / 2) ** 2 / A)
                count += 1
            total += lb / n
        low = low.min(total - alpha)
    print("real ball knots", len(grid), "checks", count, "least lower estimate", low)
    assert low > 0


if __name__ == "__main__":
    verify()
