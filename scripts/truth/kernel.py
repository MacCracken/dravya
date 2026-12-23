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


def halves(rng, n):
    """d, k with d odd: d 2^-75 + 2^-k over d 2^1000 lies the closer to 2^-1075, the greater k."""
    for i in range(n):
        yield float(rng.getrandbits(1 + i % 12) | 1), rng.randrange(120, 1000)


def ties(rng):
    # (2m+1) d / 2 over d lies in the middle of two numbers, and one unit to either side does not
    for i in range(300):
        d = float(rng.getrandbits(26) | 1)
        m = rng.getrandbits(26) | 1 << 25
        yield [float((2 * m + 1) * (1 << 27) + rng.choice((-1, 0, 1))) * d, d * 2 ** 27, 0.0, 1.0]
    for i in range(300):
        a, c, d = wide(rng, -40, 40), wide(rng, -300, 300), wide(rng, -40, 40)
        yield [a, d, c, d]
    for d, k in halves(rng, 150):                         # a hair to either side of half the least number
        yield [d * 2.0 ** -75, d * 2.0 ** 1000, signed(rng, 2.0 ** -k), d * 2.0 ** 1000]


@truth("x_quot2", ties)                    # a/b + c/d over one denominator
def _(a, b, c, d): return [R(a) / R(b) + R(c) / R(d)]


def roots(rng):
    for d, k in halves(rng, 300):                         # next to the middle of two of the least numbers, 0 among them
        m = float(rng.getrandbits(1 + rng.randrange(18)) | 1) if rng.random() < 0.5 else 1.0
        yield [m * m * d * 2.0 ** -600, signed(rng, 2.0 ** -(600 + k % 474)), d * 2.0 ** 900, 2.0 ** 650]
    for i in range(100):
        yield [near(rng, 1e-9, 1e9), near(rng, 1e-9, 1e-3), near(rng, 1e-9, 1e9), 1.0]


@truth("x_rootq", roots)                   # sqrt((a + b) / (c d))
def _(a, b, c, d): return [X.sqrt((R(a) + R(b)) / (R(c) * R(d)))]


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
    for i in range(60):                                   # so small that all but the 1 is lost
        yield [wide(rng, -1070, -70)]
    for x in (0.0, 709.782712893384, 709.7827128933841, -745.1332191019411, -745.1332191019412, -745.2, 1e300, -1e300, 5e-324,
              1e12, -1e13, 3e17):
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
                 (1.0, 1e300), (3.0, 0.0), (1e-200, 2.0), (1e200, 2.0), (4.0, -537.5),
                 (-2.0, 3.0), (-0.5, -2.0), (-3.0, 40.0), (-1.0, 1e15 + 1), (-1.0, 1e300), (-1.5, 1001.0), (-1.5, 1000.0),
                 (-1.25, -801.0), (0.1, 64.0), (0.1, 65.0), (0.1, -64.0), (-0.1, 7.0)):
        yield [x, y]


@truth("x_pow", pows)
def _(a, b): return deep(X.power(R(a), R(b)))


def ratios(rng):
    """a, b, c for (a / b)^c, with a / b exactly 1, next to it and anywhere, and c of every size."""
    for i in range(120):
        a = near(rng, 1e-3, 1e12)
        yield [a, a, signed(rng, near(rng, 1e-300, 1e300))]
    for i in range(80):
        a = near(rng, 1e-3, 1e12)
        yield [a, step(a, rng.choice((-3, -2, -1, 1, 2, 3))), signed(rng, near(rng, 1e-3, 1e9))]
    for i in range(120):
        yield [near(rng, 1e-3, 1e3), near(rng, 1e-3, 1e3), rng.choice((2.0, 3.0, -1.0, -2.0, 10.0, 0.5, -7.0, 1.0, 1.09, 0.31, 20.0))]
    for i in range(80):
        yield [near(rng, 1e-3, 1e3), near(rng, 1e-3, 1e3), rng.uniform(-40, 40)]


def cut(v, most=1000):
    """e^v, or what it rounds to when v is past the range."""
    if v.lo > most:
        return Real(Q(2) ** 1100)
    return Real(0) if v.hi < -most else X.exp(v)


@truth("x_powq2", ratios)                  # (a / b)^c
def _(a, b, c):
    q = R(a) / R(b)
    if c == int(c) and abs(c) <= 64:
        return deep(X.power(q, R(c)))
    v = cut(R(c) * X.ln(q))
    if v.exact() and v.lo != 1:
        return [inf if v.lo else 0.0, 0, 0, 0, 0]
    return deep(v)


def lesses(rng):
    """a, b, c with 0 < a < b for 1 - (a / b)^c."""
    for i in range(200):
        a, b = sorted((near(rng, 1e-3, 1e3), near(rng, 1e-3, 1e3)))
        yield [a, b, rng.choice((1.0, 2.0, 1.09, 1.03, 0.5, near(rng, 1e-3, 30), near(rng, 1e-320, 1e-3), near(rng, 1e2, 1e300)))]
    for i in range(100):                                  # so near to 1 that the quotient itself would be cut to it
        b = near(rng, 1e-3, 1e3)
        a = step(b, -rng.randrange(1, 5))
        yield [a, b, rng.choice((1.0, 1.09, near(rng, 1e-300, 1e3)))]
    for c in (2.0 ** -340, 2.0 ** -400, 5e-324, 1.0, 1e-3):
        yield [1.0, 2.0, c]


@truth("x_less", lesses)
def _(a, b, c):
    q = R(a) / R(b)
    return [1 - (X.power(q, R(c)) if c == int(c) and c <= 64 else cut(R(c) * X.ln(q)))]


def far(rng):
    """a, b, k: a + b (1 - 2^-k), with an a so little that the quotient (a + b - b 2^-k) / b is as good as 1."""
    for k in (30, 300, 390, 440, 900, 1000):
        for b in (1.0, 3.0, 0.1):
            yield [-b * 2.0 ** -k, b, 1.0]
            yield [-b * 2.0 ** -k, b, 1.09]
            for c in (0.001, 0.7, 30.3):                  # a power as great as the quotient is near to 1
                yield [-b * 2.0 ** -k, b, c * 2.0 ** k]


@truth("x_less2", far)                     # 1 - ((a + b) / b)^c
def _(a, b, c):
    q = (R(a) + R(b)) / R(b)
    return [1 - (q if c == 1 else X.exp(R(c) * X.ln(q)))]


def angles(rng):
    for i in range(200):
        yield [rng.uniform(-10, 10)]
    for i in range(100):
        yield [anybits(rng)]
    for k in range(1, 60):                                # next to the multiples of pi/2, where one of them nearly vanishes
        yield [float(k * X.pi().lo / 2)]
    for x in (0.0, 5e-324, 1.7976931348623157e308, 6381956970095103.0 * 2.0 ** 797, 1e22):
        yield [x]
    for k in range(60):                                   # where the reduction takes its first or second 40 bits off
        yield [signed(rng, math.ldexp(rng.random() + 1, 38 + k // 10 + 40 * (k % 2)))]


@truth("x_sincos", angles)
def _(a):
    s, c = X.sincos(R(a))
    return deep(s) + deep(c)
