"""kernel.py - the arithmetic of src/xreal.cyr itself, at arguments of every size."""
from base import *


def deep(v):
    """v as a sum of five binary64 numbers, each the nearest to what those before it leave: 250 bits of it."""
    out = []
    e = 0
    if v.lo or v.hi:
        a = min(abs(v.lo), abs(v.hi))
        e = a.numerator.bit_length() - a.denominator.bit_length()
        e -= a < Q(2) ** e
    least = Q(2) ** (e - 250)
    for _ in range(5):
        b = X.nearest(v)
        out.append(b)
        v = v - R(X.float_of(b)) if b & INF != INF else Real(0)
        if len(out) == 1 and b & ~(1 << 63) < 1 << 60:      # near the end of the range the later parts would not fit
            v = Real(0)
        if abs(v.hi) < least:
            v = Real(0)
    return out


def grow(k, n):
    def rows(rng):
        for i in range(n):
            pick = (wide, anybits, lambda r: short(r), lambda r: signed(r, near(r, 1e-3, 1e3)))[i % 4]
            yield [pick(rng) for _ in range(k)]
    return rows


@truth("x_add", grow(2, 400))
def _(a, b): return [R(a) + R(b)]


@truth("x_mul", grow(2, 400))
def _(a, b): return [R(a) * R(b)]


@truth("x_quot", grow(2, 400))
def _(a, b): return [R(a) / R(b) if b else math.copysign(inf, a) if a else math.nan]


def ties(rng):
    # (2m+1) d / 2 over d lies in the middle of two numbers, and one unit to either side does not
    for i in range(300):
        d = float(rng.getrandbits(26) | 1)
        m = rng.getrandbits(26) | 1 << 25
        yield [float((2 * m + 1) * (1 << 27) + rng.choice((-1, 0, 1))) * d, d * 2 ** 27, 0.0, 1.0]
    for i in range(300):
        a, c, d = wide(rng, -40, 40), wide(rng, -300, 300), wide(rng, -40, 40)
        yield [a, d, c, d]


@truth("x_quot2", ties)                    # a/b + c/d over one denominator
def _(a, b, c, d): return [R(a) / R(b) + R(c) / R(d)]


@truth("x_det3", grow(9, 300))
def _(*m):
    a, b, c, d, e, f, g, h, i = map(R, m)
    return [a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)]


def almost(rng):
    # rows that nearly depend on each other: the determinant is far below its terms
    for i in range(200):
        r = [wide(rng, -5, 5) for _ in range(6)]
        s, t = wide(rng, -3, 3), wide(rng, -3, 3)
        yield r + [s * r[k] + t * r[3 + k] for k in range(3)]


CASES.append(("x_det3n", CASES[-1][1], almost))


def positive(n):
    def rows(rng):
        for i in range(n):
            yield [abs((anybits, lambda r: near(r, 1e-6, 1e6), lambda r: step(1.0, r.randrange(-9, 9)))[i % 3](rng))]
        for x in (4.0, 9.0, 2.25, 1e-300, 5e-324, 1.7976931348623157e308, float(94906267 ** 2 // 1), (2.0 ** 27 + 1) ** 2):
            yield [x]
    return rows


@truth("x_sqrt", positive(400))
def _(a): return deep(X.sqrt(R(a)))


@truth("x_ln", positive(400))
def _(a): return deep(X.ln(R(a)))


def exps(rng):
    for i in range(300):
        yield [rng.uniform(-750, 715)]
    for i in range(100):
        yield [wide(rng, -70, 4)]
    for x in (0.0, 709.782712893384, 709.7827128933841, -745.1332191019411, -745.1332191019412, -745.2, 1e300, -1e300):
        yield [x]


@truth("x_exp", exps)
def _(a):
    if abs(a) > 1000:
        return [inf if a > 0 else 0.0, 0, 0, 0, 0]
    return deep(X.exp(R(a)))


def pows(rng):
    for i in range(300):
        yield [near(rng, 1e-3, 1e3), rng.uniform(-30, 30)]
    for i in range(100):
        yield [near(rng, 1e-300, 1e300), rng.uniform(-1.05, 1.05)]
    for x, y in ((2.0, 0.5), (4.0, 0.5), (8.0, 1.5), (134217729.0, 2.0), (94906267.0, 2.0), (9.0, -0.5), (2.0, -1074.0), (0.0, 2.5),
                 (1.0, 1e300), (3.0, 0.0), (1e-200, 2.0), (1e200, 2.0), (4.0, -537.5)):
        yield [x, y]


@truth("x_pow", pows)
def _(a, b): return deep(X.power(R(a), R(b)))


def angles(rng):
    for i in range(200):
        yield [rng.uniform(-10, 10)]
    for i in range(100):
        yield [anybits(rng)]
    for k in range(1, 60):                                # next to the multiples of pi/2, where one of them nearly vanishes
        yield [float(k * X.pi().lo / 2)]
    for x in (0.0, 5e-324, 1.7976931348623157e308, 6381956970095103.0 * 2.0 ** 797, 1e22):
        yield [x]


@truth("x_sincos", angles)
def _(a):
    s, c = X.sincos(R(a))
    return deep(s) + deep(c)
