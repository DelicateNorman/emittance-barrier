"""All-integer test of the positive-bend barrier."""

from bisect import bisect_right

S = (
    1033,
    1015,
    967,
    897,
    812,
    720,
    628,
    539,
    457,
    382,
    315,
    255,
    204,
    158,
    119,
    86,
    59,
    36,
    18,
    6,
    0,
)
V = (
    40,
    70,
    100,
    140,
    180,
    200,
    220,
    240,
    250,
    260,
    280,
    300,
    350,
    400,
    500,
    600,
    700,
    900,
    1100,
)
P = (
    -165,
    -167,
    -160,
    -135,
    -88,
    -56,
    -30,
    -19,
    -7,
    9,
    44,
    83,
    197,
    333,
    673,
    1102,
    1624,
    2946,
    4646,
)
SCALE = 10**8


def interp(X, Y, x):
    i = min(len(X) - 2, bisect_right(X, x) - 1)
    return (Y[i] * (X[i + 1] - x) + Y[i + 1] * (x - X[i])) // (X[i + 1] - X[i])


def verify(n=400, k=12):
    # Scale mesh endpoints v/100; alpha and s are in thousandths.
    grid = [40]
    while grid[-1] < 1100:
        grid.append(min(1100, grid[-1] * 11 // 10))
    s = [interp(list(range(0, 21 * n, n)), S, 10 * (2 * i + 1)) for i in range(n)]
    # kernel and alpha weight, denominator 2000 n^2
    hd = 2000 * n * n
    K = [
        2 * (n - i) * sum(s[:i]) + sum((2 * n - 2 * j - 1) * s[j] for j in range(i, n))
        for i in range(n + 1)
    ]
    ad = 4 * 10**7 * n * n * k * k
    bd = 10**6
    zd = n * k
    count = 0
    all_margins = []
    for v in grid:
        alpha = interp(V, P, v)
        H = [x + 2 * n * alpha * (n - i) for i, x in enumerate(K)]
        assert min(H) >= 0
        b = 3443 * v
        total = 0
        for i in range(n):
            h = min(H[i], H[i + 1])
            best = None
            for j in range(k + 1):
                z = zd - (i + 1) * j
                a = 4 * 997 * v * v * i * i * k * k + (4 * z * z - (i + 1) ** 2) * 10**7
                assert a > 0
                # Select tangent point u/10000 by integer bisection.
                m = 10000
                lo, hi = 0, 10**7
                while hi - lo > 1:
                    u = (lo + hi) // 2
                    if (2 * a * u * bd - b * ad * m) * u * u * hd < h * m**3 * ad * bd:
                        lo = u
                    else:
                        hi = u
                u = hi
                # 2H/p -(B+H/p^2)^2/(4A) - s z
                d = bd * hd * u * u
                c = b * hd * u * u + h * m * m * bd
                val = (
                    2 * SCALE * h * m // (hd * u)
                    + (-SCALE * c * c * ad) // (4 * a * d * d)
                    + (-SCALE * s[i] * z) // (1000 * zd)
                )
                best = val if best is None else min(best, val)
                count += 1
            total += best
        margin = total // n - alpha * (SCALE // 1000)
        all_margins.append((margin, v, alpha))
    print(
        "knots",
        len(grid),
        "tests",
        count,
        "worst floor, scale, multiplier",
        min(all_margins),
    )
    assert min(all_margins)[0] > 0


if __name__ == "__main__":
    verify()
