"""Boole quadrature in position coordinates, including backward moments."""

from check import Q, PROFILE, SHIFT, rods, core, finite


def audit(rows, end):
    pos = [Q(0)]
    turn = [Q(0)]
    for h, k in rows:
        pos.append(pos[-1] + h)
        turn.append(turn[-1] + k * h)
    tail = end
    D = A = B = Q(0)
    for i in reversed(range(len(rows))):
        h, k = rows[i]
        D += k * k * h
        for j, w in enumerate((7, 32, 12, 32, 7)):
            x = pos[i] + j * h / 4
            r = turn[i + 1] - k * (pos[i + 1] - x)
            v = tail + k * (pos[i + 1] ** 2 - x**2) / 2
            A += w * h * abs(k) ** 3 * r * r / 90
            B += w * h * abs(k) ** 3 * v * v / 90
        tail += k * (pos[i + 1] ** 2 - pos[i] ** 2) / 2
    return A, B, D


def reject(action):
    try:
        action()
    except AssertionError:
        return
    raise AssertionError("invalid control accepted")


if __name__ == "__main__":
    rows = [(1 / (len(PROFILE) * f), f) for f in PROFILE]
    A, B, D = audit(rows, -SHIFT)
    assert 135 * A * B / D**2 == core(PROFILE, SHIFT) < 1
    assert core(PROFILE, Q("0.248")) > 1
    for R in (50, 100, 250, 1000, 5000):
        b, c = Q("0.3727"), Q(1, R**3)
        rows = rods(R, SHIFT + Q(2, 5 * R))
        A, B, D = audit(rows, b * c)
        assert Q(135, 4) * ((b * A + B / b) / D) ** 2 == finite(R, rows, b, c)[1] < 1
        bad = rods(R, Q("0.247"))
        assert finite(R, bad, b, c)[1] > 1
    print(
        "backward moment and degree-four checks agree on core and five signed magnets"
    )
    print("six insufficient targets confirmed")
    for x in [0, -1, Q(11, 10), 0.5]:
        reject(lambda: core([x], SHIFT))
    for edit in (rows[:-1], rows + [(Q(0), Q(1))], rows[:-1] + [(rows[-1][0], Q(-2))]):
        reject(lambda: finite(R, edit, b, c))
    for value in (0, b / R, -c):
        reject(lambda: finite(R, rows, b, value))
    print("ten invalid designs or phases rejected")
