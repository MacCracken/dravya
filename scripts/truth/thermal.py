"""thermal.py - the bridge to ushma: what its documentation says of given temperatures, over exact numbers."""
from base import *
import base
_mine = list(base.CASES)
import metals
base.CASES[:] = _mine                                              # its cases are its own

NU = (0.0, 0.3, 0.33, 0.49, 0.4999999999999999, 0.5, -0.5, 1.0, 0.9999999999999999)


def solid(rng):
    """E, nu, the yield strength and alpha."""
    return [near(rng, 1e9, 4e11), rng.choice(NU + (rng.uniform(-0.9, 0.49),) * 6), near(rng, 1e6, 2e9), rng.choice((1e-5, -1e-6, signed(rng, near(rng, 1e-7, 1e-4)), 0.0) + (near(rng, 1e-6, 3e-5),) * 6)]


def temperatures(rng, n):
    """A reference and n temperatures, some equal to it."""
    r = rng.choice((293.0, 293.15, rng.uniform(100, 900)))
    return [r] + [rng.choice((r, r + rng.randrange(-200, 1500), rng.uniform(3, 3000), step(r, rng.choice((-1, 1))))) for _ in range(n)]


def held(m, t, r, kind):
    """Stress on the held normals."""
    e, v, y, a = m
    x = -(R(e) * R(a) * (R(t) - R(r)))
    d = [R(1), 1 - R(v), 1 - 2 * R(v)][kind]
    if d.sign() == 0:
        return 0.0 if x.sign() == 0 else math.copysign(inf, x.sign())
    return x / d


def rows(n):
    def f(rng):
        for i in range(200):
            yield solid(rng) + temperatures(rng, n)
        yield [2e11, 0.3, 2.5e8, 1.2e-5, 0.0, inf][:4] + [0.0] * (n + 1)
    return f


@truth("constrained_thermal_stress", rows(1))
def _(e, v, y, a, r, t):
    out = []
    for kind in range(3):
        x = held((e, v, y, a), t, 0.0, kind)                       # t is a difference here
        out += [x, x if kind else 0.0, x if kind == 2 else 0.0]
    return out


def rises(rng):
    for i in range(200):
        yield [signed(rng, near(rng, 1e-6, 1e-1)) for _ in range(6)] + solid(rng) + [signed(rng, near(rng, 1e-1, 1e3))]


@truth("mechanical_strain", rises)
def _(xx, yy, zz, xy, yz, xz, e, v, y, a, dt):
    return [R(xx) - R(a) * R(dt), R(yy) - R(a) * R(dt), R(zz) - R(a) * R(dt), xy, yz, xz] + [R(a) * R(dt)] * 3 + [0.0] * 3


@truth("max_thermal_delta_t", rows(0))
def _(e, v, y, a, r):
    if a == 0:
        return [inf] * 3
    d = abs(R(e) * R(a))
    return [R(y) / d, R(y) * (1 - R(v)) / d, inf]


@truth("grid_1d", rows(7))
def _(e, v, y, a, r, *t):
    m = (e, v, y, a)
    first = -1
    for i, x in enumerate(t):
        s = held(m, x, r, 1)
        if first < 0 and (abs(s) == inf if isinstance(s, float) and s else not isinstance(s, float) and bool(abs(s) >= R(y))):
            first = i
    return [first] + [held(m, x, r, 2) for x in t]


def histories(rng):
    """A coefficient, an exponent, then the signed stresses at a node."""
    for i in range(150):
        n = rng.randrange(0, 14)
        scale = 10 ** rng.uniform(6, 9)
        yield [near(rng, 1e8, 3e9), rng.uniform(-0.2, -0.04)] + [rng.choice((rng.uniform(-1, 1) * scale, rng.randrange(-5, 6) * 1e7)) for _ in range(n)]
    yield [0.0, -0.1, 0.0, 1e8, 0.0]
    yield [1e9, 0.0, 0.0, 1e8, 0.0]
    yield [1e9, -0.1, 1e8, 1e8, 1e8]


@truth("thermal_fatigue_damage", histories)
def _(c, b, *s):
    total = R(0)
    counted = metals.flow(metals.turning(s), False)
    for x, count in zip(counted[::3], counted[2::3]):
        if x.sign():
            if c == 0 or b == 0:
                return [inf]
            total = total + R(count) * X.exp(-X.ln(x / (2 * R(c))) / R(b))
    return [total]


@truth("steps_time", lambda rng: ([near(rng, 1e-6, 1e4), rng.randrange(0, 10 ** 7)] for _ in range(100)))
def _(dt, n): return [R(dt) * n]
