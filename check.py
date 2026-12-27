"""Exact positive-core and finite signed-magnet witnesses."""

from fractions import Fraction as Q

TAIL = (
    997276,
    970847,
    943808,
    916252,
    888261,
    859911,
    831267,
    802386,
    773311,
    744069,
    714678,
    685134,
    655418,
    625484,
    595262,
    564643,
    533469,
    501508,
    468416,
    433658,
    396343,
    354810,
    305304,
    234629,
)
PROFILE = [Q(1)] * 56 + [Q(a, 10**6) for a in TAIL]
SHIFT = Q("0.24920")


def square(p, h):
    return sum(
        a * b * h ** (i + j + 1) / (i + j + 1)
        for i, a in enumerate(p)
        for j, b in enumerate(p)
    )


def core(F, d):
    assert type(d) in (Q, int) and all(type(x) is Q for x in F)
    h = Q(1, len(F))
    D = A = B = x = t = Q(0)
    M = sum((1 - (i + Q(1, 2)) * h) * h / f for i, f in enumerate(F))
    z = M - d
    for f in F:
        assert 0 < f <= 1
        D += h * f
        A += f * f * square([t, 1], h)
        B += f * f * square([z, -x, -1 / (2 * f)], h)
        z -= h * x + h * h / (2 * f)
        x += h / f
        t += h
    assert t == 1 and z == -d
    return 135 * A * B / D**2


def rods(R, cost):
    a = cost / R
    rods = [((1 + a) / (len(PROFILE) * f), f) for f in PROFILE]
    reverse = Q(1, 5)
    gap = R - sum(length for length, _ in rods) - a / reverse
    return rods + [(gap, Q(0)), (a / reverse, -reverse)]


def finite(R, segments, beta, cot):
    assert beta > R * cot > 0 and R > 0
    assert all(
        type(a) in (int, Q)
        for a in [R, beta, cot] + [x for row in segments for x in row]
    )
    x = t = Q(0)
    moment = Q(0)
    for h, k in segments:
        assert h > 0 and abs(k) <= 1
        moment += h * k * (x + h / 2)
        x += h
        t += h * k
    assert x == R and t == 1
    W = moment + beta * cot
    x = t = A = B = D = rev = Q(0)
    for h, k in segments:
        D += h * k**2
        rev += h * max(0, -k)
        A += abs(k) ** 3 * square([t, k], h)
        B += abs(k) ** 3 * square([W, -x * k, -k / 2], h)
        W -= k * h * (x + h / 2)
        x += h
        t += k * h
    assert W == beta * cot
    return rev, Q(135, 4) * ((beta * A + B / beta) / D) ** 2


if __name__ == "__main__":
    assert core([Q(1)], Q(0)) == 6
    witness = core(PROFILE, SHIFT)
    assert witness < 1
    print("core F squared in millionths, floor", int(witness * 10**6))
    for R in (50, 100, 250, 1000, 5000):
        price = SHIFT + Q(2, 5 * R)
        rev, F2 = finite(R, rods(R, price), Q("0.3727"), Q(1, R**3))
        print(
            "peak",
            R,
            "scaled reverse",
            R * rev,
            "F squared in millionths, floor",
            int(F2 * 10**6),
        )
        assert F2 < 1 and rev * R == price
