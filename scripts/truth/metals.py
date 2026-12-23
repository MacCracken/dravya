"""metals.py - material, constitutive, fatigue, fracture and bridge: the formulas of their documentation over exact
numbers. The solutions of the two Ramberg-Osgood equations are bracketed: see `solve`."""
from base import *
import edge

F = Q


def ratio(n, d):
    return [n / d if d.sign() else 0.0]


def solve(rising, x):
    """The root t > 0 of a function that rises through 0 there, given as rising(rational) -> Real. x is a float next to it.

    Its answer is a Real holding t, between two points with proved signs, 2^-120 of t apart, or less when `prove` tries
    with more bits. The points come from the chord, and from halving where that fails: only their signs count."""
    fine = X.BITS // 4 - 5
    lo = hi = Q(x) if x > 0 and x < inf else Q(1)
    step = Q(1, 2 ** 40)
    while rising(lo).sign() > 0:
        lo = lo * (1 - step) if step < 1 else lo / step
        step = step * 1024
    step = Q(1, 2 ** 40)
    while rising(hi).sign() <= 0:
        hi = hi * (1 + step)
        step = step * 1024
    k = 4
    a, b = rising(lo).lo, rising(hi).lo
    while (hi - lo) * 2 ** fine > hi:
        w = hi - lo
        tries = [lo + w / 2]
        if k >= 4 and a < 0 < b:
            c = lo - a * w / (b - a)
            tries = [c - w / 2 ** k, c + w / 2 ** k]
        for mid in tries:
            mid = X._down(mid, fine + 80)
            if not lo < mid < hi:
                continue
            f = rising(mid)
            s = f.sign()
            if s == 0:
                return Real(mid)
            if s < 0:
                lo, a = mid, f.lo
            else:
                hi, b = mid, f.lo
        k = min(2 * k, fine) if (hi - lo) * 2 ** (k - 2) < w else k // 2 if k >= 4 else 4
    return Real(lo, hi)


# -- material ----------------------------------------------------------------------------------------------------------

# As printed in the sources that docs/development/sources.md names, not 1.2.1's.
PRESETS = [x.split() for x in """
200e9 0.30 250e6 400e6 7850 12e-6
68.9e9 0.33 276e6 310e6 2700 23.6e-6
117e9 0.346 69e6 221e6 8910 16.9e-6
113.8e9 0.31 880e6 950e6 4430 8.6e-6
70e9 0.20 45e6 45e6 2500 9e-6
4.45e6 0.4997 26e6 26e6 1091 120e-6
33e9 0.20 2.9e6 2.9e6 2350 10e-6
12.3e9 0.369 51.3e6 105e6 762 4.9e-6
181e9 0.28 1500e6 1500e6 1600 0.02e-6
200e9 0.29 240e6 620e6 7900 16.6e-6
135e9 0.26 195e6 300e6 7250 11.0e-6
96.5e9 0.32 124e6 338e6 8500 20.5e-6
1.1e9 0.45 23e6 33e6 960 180e-6""".strip().splitlines()]


@truth("material_presets", lambda rng: ([k] for k in range(13)))
def _(k): return [D(x) for x in PRESETS[k]]


def three(rng):
    for i in range(40):
        yield [near(rng, 1e9, 1e12), signed(rng, near(rng, 1e-7, 1e-3)), signed(rng, near(rng, 1e-3, 1e4))]
        yield [wide(rng, -300, 300) for _ in range(3)]
    yield [200e9, 12e-6, 100.0]
    yield [1e200, 1e-200, 1e200]


@truth("material_thermal_stress", three)
def _(e, a, t): return [R(e) * R(a) * R(t)]


def tables(rng):
    """Two points and a temperature: t0 < t1, the values there."""
    for i in range(80):
        t0 = near(rng, 1, 1000)
        t1 = rng.choice((t0 + near(rng, 1e-3, 500), step(t0, rng.randrange(1, 5)), t0 + 1e-13))
        if t1 <= t0:
            t1 = step(t0)
        x, y = near(rng, 1e9, 1e12), near(rng, 1e9, 1e12)
        yield [t0, x, t1, y, rng.choice((t0, t1, t0 + (t1 - t0) * rng.random(), t0 + (t1 - t0) * rng.random(), t0 - 1, t1 + 1))]
        yield [-t1, -x, -t0, y, -t0 - (t1 - t0) * rng.random()]


@truth("material_at_temperature", tables)
def _(t0, x, t1, y, t):
    if t <= t0:
        return [x]
    if t >= t1:
        return [y]
    return [R(x) + (R(t) - R(t0)) * (R(y) - R(x)) / (R(t1) - R(t0))]


# -- constitutive ------------------------------------------------------------------------------------------------------

def nus(rng):
    return rng.choice((rng.uniform(-0.99, 0.499), rng.uniform(0.2, 0.45), step(0.5, -rng.randrange(1, 40)), step(-1.0, -rng.randrange(1, 40)), 0.5, -1.0, 0.3, 0.0, 0.7))


def elastic_rows(n, extra):
    def rows(rng):
        for i in range(n):
            yield [near(rng, 1e5, 1e12), nus(rng)] + extra(rng)
        yield [0.0, 0.3] + extra(rng)
    return rows


def voigt(a, b, c):
    z = Real(0)
    return [a, b, b, z, z, z, b, a, b, z, z, z, b, b, a, z, z, z, z, z, z, c, z, z, z, z, z, z, c, z, z, z, z, z, z, c]


def with_nans(rows, at, fallback):
    """The rows, and a few more: an ordinary one and those of `fallback` with a NaN in each place of `at`."""
    def more(rng):
        given = list(rows(rng))
        yield from given
        for r in given[:1] + fallback:
            for i in at:
                yield r[:i] + [math.nan] + r[i + 1:]
    return more


unknown = lambda *a: any(x != x for x in a)


@truth("stiffness_matrix", with_nans(elastic_rows(60, lambda rng: []), (0, 1), [[1e9, 0.7], [1e9, 0.5], [0.0, 0.3]]))
def _(e, v):
    if unknown(e, v):
        return voigt(*[math.nan] * 3)
    if not -1 < v < 0.5:
        return [Real(0)] * 36
    e, v = R(e), R(v)
    d = (1 + v) * (1 - 2 * v)
    return voigt(e * (1 - v) / d, e * v / d, e / (2 * (1 + v)))


@truth("compliance_matrix", with_nans(elastic_rows(60, lambda rng: []), (0, 1), [[0.0, 0.3]]))
def _(e, v):
    if e != e or e == 0 and v != v:
        return voigt(*[math.nan] * 3)
    if v != v:
        return voigt(1 / R(e), v, v)
    if e == 0:
        return [Real(0)] * 36
    e, v = R(e), R(v)
    return voigt(1 / e, -v / e, 2 * (1 + v) / e)


def six(lo, hi):
    def f(rng):
        a = signed(rng, near(rng, lo, hi))
        return rng.choice(([signed(rng, near(rng, lo, hi)) for _ in range(6)], [a, a, step(a, 3), 0.0, 0.0, a], [a, -a, 0.0, a, 0.0, 0.0],
                           [a, 0.0, 0.0, 0.0, 0.0, 0.0]))
    return f


@truth("stress_from_strain_3d", with_nans(elastic_rows(100, six(1e-8, 1e-1)), range(8), [[1e9, 0.7] + [1e-3] * 6]))
def _(e, v, *s):
    if unknown(e, v) or unknown(*s) and not -1 < v < 0.5:
        return [math.nan] * 6
    if not -1 < v < 0.5:
        return [Real(0)] * 6
    if unknown(*s):
        n = unknown(*s[:3])
        s, was = [0.0 if n and i < 3 or x != x else x for i, x in enumerate(s)], s
        return [math.nan if n and i < 3 or was[i] != was[i] else x for i, x in enumerate(LAWS["stress_from_strain_3d"](e, v, *s))]
    e, v = R(e), R(v)
    lam, g = e * v / ((1 + v) * (1 - 2 * v)), e / (2 * (1 + v))
    tr = sum(map(R, s[:3]), Real(0))
    return [lam * tr + 2 * g * R(x) for x in s[:3]] + [g * R(x) for x in s[3:]]


@truth("strain_from_stress_3d", with_nans(elastic_rows(100, six(1e3, 1e10)), range(8), [[0.0, 0.3] + [1e6] * 6]))
def _(e, v, *s):
    if unknown(e, v) or unknown(*s) and e == 0:
        return [math.nan] * 6
    if e == 0:
        return [Real(0)] * 6
    if unknown(*s):
        n = unknown(*s[:3])
        s, was = [0.0 if n and i < 3 or x != x else x for i, x in enumerate(s)], s
        return [math.nan if n and i < 3 or was[i] != was[i] else x for i, x in enumerate(LAWS["strain_from_stress_3d"](e, v, *s))]
    e, v = R(e), R(v)
    tr = sum(map(R, s[:3]), Real(0))
    return [((1 + v) * R(x) - v * tr) / e for x in s[:3]] + [2 * (1 + v) * R(x) / e for x in s[3:]]


def bars(tangent):
    def rows(rng):
        for i in range(80):
            e, y = near(rng, 1e9, 1e12), near(rng, 1e6, 1e9)
            eps = rng.choice((near(rng, 1e-6, 1e-1), y / e, step(y / e, rng.randrange(-3, 4)), step(y / e, 1)))
            yield [e, y] + ([rng.choice((0.0, e, e * rng.random() / 10))] if tangent else []) + [signed(rng, eps)]
        for x in (0.001, -0.001):                                  # no strength at all, a NaN, a stress that underflows
            yield [200e9, 0.0] + [0.0] * tangent + [x]
            yield [200e9, math.nan] + [2e9] * tangent + [x]
            yield [1e-300, 0.0] + [1e-310] * tangent + [x * 1e-20]
            yield [math.nan, 250e6] + [2e9] * tangent + [x]
            for y in (250e6, inf):                                 # a strain, and a strength, without end
                yield [200e9, y] + [2e9] * tangent + [math.copysign(inf, x)]
            yield [200e9, inf] + [2e9] * tangent + [x]
        yield [0.0, math.nan] + [0.0] * tangent + [1.0]
        yield [0.0, 1.0] + [0.0] * tangent + [math.nan]
        yield [200e9, 250e6] + [2e9] * tangent + [math.nan]
        yield [0.0, 1.0] + [0.0] * tangent + [1.0]
        yield [2.0, 2.0] + [0.5] * tangent + [1.0]                 # exactly at yield is not past it
        yield [200e9, 250e6] + [2e9] * tangent + [0.00125]
        yield [200e9, 250e6] + [2e9] * tangent + [0.0]
    return rows


def sg(x, like): return -x if like < 0 else x


@truth("elastic_perfectly_plastic", bars(0))
def _(e, y, eps):
    if unknown(e, y, eps):
        return [math.nan, 0]
    if inf in (y, abs(eps)):
        s = e * eps
        return [math.copysign(y, eps), 1] if abs(s) > y else [s, 0]
    s = R(e) * R(eps)
    return [sg(R(y), eps), 1] if abs(s) > R(y) else [s, 0]


@truth("bilinear_hardening", bars(1))
def _(e, y, t, eps):
    if unknown(e, y, eps):
        return [math.nan, math.nan, 0]
    if e == 0:
        return [0.0, 0.0, 0]
    if y == inf:
        return [e * eps, 0.0, 0]
    if abs(eps) == inf:
        return [eps, eps, 1]
    s = R(e) * R(eps)
    if abs(s) <= R(y):
        return [s, 0.0, 0]
    over = abs(R(eps)) - R(y) / R(e)
    return [sg(R(y) + R(t) * over, eps), sg(over * (1 - R(t) / R(e)), eps), 1]


def alloys(what):
    def rows(rng):
        for i in range(40):
            e, k = near(rng, 1e9, 1e12), near(rng, 1e7, 1e10)
            n = rng.choice((1.0, 2.0, 5.0, 10.0, rng.uniform(1, 50), rng.uniform(1, 50)))
            yield [e, k, n, signed(rng, k * near(rng, 1e-3, 3) if what == "stress" else near(rng, 1e-9, 1))]
        if what == "stress":
            yield from ([200e9, 1e9, 10.0, 0.0], [0.0, 1.0, 1.0, 5.0], [2.0, 0.0, 1.0, 5.0], [200e9, 1e9, 0.5, 4e8], [1.0, 1.0, 2.0, 1.0],
                        [200e9, 1e9, 10.0, 1e-300], [1e-13, 1.0, 2.0, 3.0])
        else:
            yield from ([2.0, 2.0, 1.0, 3.0], [1.0, 1.0, 2.0, 2.0], [1.0, 1.0, 2.0, 0.75], [200e9, 1e9, 50.0, 1e10], [200e9, 1e9, 3.0, 1e-300], [1.0, 1.0, 1.0, 0.0])
            # E epsilon in the middle of two numbers, and a plastic strain far below it that settles the rounding
            for n in (3.0, 20.0, 30.0):
                yield [step(1.0), 1e6, n, 1.5]
                yield [step(1.0), 1e6, n, -1.5]
                yield [step(1.0, 3), 1e6, n, 1.5]
    return rows


def ro(e, k, n, s):
    return s / R(e) + (X.power(s / R(k), R(n)) if s.sign() else 0)


@truth("ramberg_osgood_strain", alloys("stress"))
def _(e, k, n, s):
    if e <= 0:
        return [0.0]
    if k <= 0:
        return [R(s) / R(e)]
    return [sg(ro(e, k, n, R(abs(s))), s)]


@truth("ramberg_osgood_stress", alloys("strain"))
def _(e, k, n, y):
    a = abs(y)
    if a == 0:
        return [0.0]
    guess = min(math.log(e) + math.log(a), math.log(k) + math.log(a) / n)
    return [sg(solve(lambda s: ro(e, k, n, Real(s)) - R(a), math.exp(min(guess, 700))), y)]


def histories(cells):
    """cells: y, H, C, accumulated, back stress, plastic strain of the state, then E and the strain."""
    def rows(rng):
        for i in range(120):
            e, y = near(rng, 1e9, 1e12), near(rng, 1e6, 1e9)
            h = rng.choice((0.0, 0.0, e * rng.random(), near(rng, 1e6, 1e10)))
            c = rng.choice((0.0, 0.0, e * rng.random(), near(rng, 1e6, 1e10)))
            p = rng.choice((0.0, signed(rng, near(rng, 1e-6, 1e-1))))
            acc = abs(p) * rng.choice((1, 1, 3))
            back = c * p
            eps = p + signed(rng, y / e) * rng.choice((0.5, 1, 1, near(rng, 1, 100)))
            s = [y, h, c, acc, back, p]
            for k in range(6):
                if k not in cells:
                    s[k] = 0.0
            yield [s[k] for k in cells] + [e, eps]
        s = [250e6, 0.0, 0.0, 0.0, 0.0, 0.0]
        yield [s[k] for k in cells] + [200e9, 0.00125]
        for h, c in ((-200e9, 0.0), (0.0, -200e9), (-300e9, 0.0), (0.0, -300e9), (-100e9, -100e9), (-150e9, 0.0), (0.0, -150e9)):
            s = [250e6, h, c, 0.0, 0.0, 0.0]                       # softening: E + H + C at 0, below it, above it
            yield [s[k] for k in cells] + [200e9, 0.01]
        for p, eps in ((0.0, 0.01), (0.0, inf), (0.0, -inf), (2.0, 0.01)):          # it never yields
            yield [[inf, 0.0, 0.0, 0.0, 0.0, p][k] for k in cells] + [200e9, eps]
        for c in (inf, -inf):                                      # a step of 0, and none
            yield [[250e6, 0.0, c, 0.5, 1e6, 0.25][k] for k in cells] + [200e9, 0.3]
    return rows


def step_state(y, h, c, acc, back, p, e, eps):
    held = [y, h, c, acc, back, p]
    if unknown(y, h, acc, back, p, e, eps):
        return math.nan, [y, h, c] + [math.nan] * 3
    if y == inf:
        return e * (R(eps) - R(p)) if abs(eps) < inf else e * eps, held
    slope = c
    y, h, acc, back, p, e, eps = map(R, (y, h, acc, back, p, e, eps))
    trial = e * (eps - p)
    xi = trial - back
    over = abs(xi) - (y + h * acc)
    if over <= 0:
        return trial, held
    if unknown(slope):                                             # which only a step past yield asks for
        return math.nan, held[:3] + [math.nan] * 3
    if abs(slope) == inf:                                          # over / inf = 0, and C times that is not a number
        return trial, held[:4] + [math.nan if slope > 0 else held[4], held[5]]
    c = R(slope)
    d = e + h + c
    if d.sign() <= 0:
        return trial, held
    g = over / d
    s = -g if xi.sign() < 0 else g
    return trial - e * s, held[:3] + [acc + g, back + c * s, p + s]


for name, cells in (("isotropic", (0, 1, 3, 5)), ("kinematic", (0, 2, 4, 5)), ("combined", (0, 1, 2, 3, 4, 5))):
    def go(*a, cells=cells):
        s = [0.0] * 6
        for k, v in zip(cells, a):
            s[k] = v
        stress, after = step_state(*s, *a[len(cells):])
        return [stress] + [after[k] for k in cells]
    soft = [[[250e6, h, c, 0.0, 0.0, 0.0][k] for k in cells] + [200e9, 0.01] for h, c in ((0.0, 0.0), (-300e9 * (1 in cells), -300e9 * (2 in cells)))]
    truth(name + "_hardening_apply_uniaxial", with_nans(histories(cells), range(len(cells) + 2), soft + [soft[0][:-1] + [0.001]]))(go)


@truth("isotropic_hardening_current_yield", histories((0, 1, 3, 5)))
def _(y, h, acc, *_): return [y if y == inf else R(y) + R(h) * R(acc)]


@truth("combined_hardening_current_yield", histories((0, 1, 2, 3, 4, 5)))
def _(y, h, c, acc, *_): return [y if y == inf else R(y) + R(h) * R(acc)]


JC = [[90e6, 292e6, 0.31, 0.025, 1.09, 1.0, 293.0, 1356.0], [792e6, 510e6, 0.26, 0.014, 1.03, 1.0, 293.0, 1793.0],
      [1098e6, 1092e6, 0.93, 0.014, 1.1, 1.0, 293.0, 1878.0]]


@truth("johnson_cook_presets", lambda rng: ([k] for k in range(3)))
def _(k): return JC[k]


def flows(rng):
    for i in range(120):
        j = list(rng.choice(JC))
        if rng.random() < 0.3:
            j = [near(rng, 1e6, 1e9), near(rng, 1e6, 1e9), rng.random(), rng.random() / 10, rng.uniform(0.5, 2), near(rng, 1e-4, 10), 293.0, near(rng, 500, 4000)]
        yield j + [rng.choice((0.0, near(rng, 1e-6, 3), -0.1)), rng.choice((1.0, near(rng, 1e-3, 1e6), near(rng, 1, 1e6), step(j[5]))),
                   rng.choice((293.0, near(rng, 200, 4000), rng.uniform(j[6], j[7]), step(j[7], -1), j[7], step(293.0)))]
    j = JC[0]
    yield j[:5] + [0.0, 293.0, 293.0, 0.1, 5.0, 1000.0]
    for m in (0.0, -1.0, 0.5):                                                     # T_melt = T_room: no temperature at all
        for t in (200.0, 293.0, 1000.0):
            yield j[:4] + [m, 1.0, 293.0, 293.0, 0.1, 5.0, t]
    for m in (1e-13, 1e-9, 1e-30, 1.0, 2.0, 3.0):                                  # a T* or an m that leaves 1 - T*^m next to 0
        for t in (step(1356.0, -1), step(1356.0, -9), 1355.9999, 800.0, step(293.0)):
            yield j[:4] + [m] + j[5:] + [0.1, 1.0, t]
    yield [90e6, 0.0, 1.0, 0.0, 1.1, 0.0, -1.267471784928496e130, 1356.0, 0.0, 1.0, 649.1734947491746]        # T* within 2^-385 of 1
    yield [90e6, 0.0, 1.0, 0.0, 1.0, 0.0, -1.267471784928496e130, 1356.0, 0.0, 1.0, 649.1734947491746]
    yield [90e6, 0.0, 1.0, 0.0, 3.161708280047379e108, 0.0, -1.1765475990687642e111, 1356.0, 0.0, 1.0, 969.9410301584264]
    yield [90e6, 0.0, 1.0, 0.0, 1.4092277754156464e144, 0.0, -1.1781904972627509e145, 1356.0, 0.0, 1.0, 1134.8479318144573]
    yield [90e6, 0.0, 1.0, 0.0, 3.646977546148465e117, 0.0, -3.127661331107824e120, 1356.0, 0.0, 1.0, 7.230530195435748]
    for x in (1e100, 1e110, 1e120, 1e130, 1e300):                                  # (1 - 1/x)^x
        for m in (x, x / 4, 7 * x):
            yield [1e8, 0.0, 1.0, 0.0, m, 1.0, -x, 1.0, 0.1, 1.0, 0.0]
    for b, n, eps in ((-1e8, 0.5, 9.0), (-37500000.0, 1.5, 4.0), (-4e8, 0.5, 0.5625), (-2e8, 0.25, 5.0625)):       # A + B eps^n = 0, or nearly
        yield [3e8, b, n, 0.0, 1.0, 0.0, 293.0, 1356.0, eps, 1.0, 293.0]
    for b, n, eps in ((-3e8, -1.0, 3.0), (-3e8, -0.5, 9.0), (-1e8, 2.0 ** -260, 3.0), (-1e8, 2.0 ** -300, 0.5), (-5e7, 2.0 ** -10, 2.0 ** 1023), (-5e7, 2.0 ** -10, 2.0 ** -1024)):
        yield [1e8, b, n, 0.0, 1.0, 0.0, 293.0, 1356.0, eps, 1.0, 293.0]           # the same, and where they do not quite cancel
    yield [5e-324, 0.0, 1.0, 0.0, 1.0, 0.0, 2.0 ** -200, 2.0, 0.0, 1.0, 1.0]          # above half the least number, by 2^-201 of it
    yield [5e-324, 0.0, 1.0, 0.0, 1.0, 0.0, -2.0 ** -200, 2.0, 0.0, 1.0, 1.0]
    for t in (293.0, 800.0, 1356.0):                                               # 0 to a negative power
        yield j[:4] + [-1.0] + j[5:] + [0.1, 1.0, t]
        yield j[:2] + [-0.31] + j[3:] + [0.0, 1.0, t]
        yield [j[0], 0.0, -0.31] + j[3:] + [0.0, 1.0, t]
        yield j[:2] + [-0.31] + j[3:6] + [1356.0, 293.0, 0.0, 1.0, t]
        yield j[:2] + [-0.31, j[3], -1.0] + j[5:] + [0.0, 1.0, t]                  # infinite times a number below 0, or 0
        yield [1e8, -1e8, -0.31, j[3], -1.0] + j[5:] + [0.0, 1.0, t]
        yield j[:2] + [-0.31, j[3], 0.0] + j[5:] + [0.0, 1.0, t]
        yield j[:2] + [-0.31, j[3], -1.0, 1.0, 1356.0, 293.0, 0.0, 1.0, t]
        yield [0.0, 0.0, 1.0, j[3], -1.0] + j[5:] + [0.1, 1.0, t]
        yield [1e8, -1e8, 0.0, j[3], -1.0] + j[5:] + [0.1, 1.0, t]
    yield j[:2] + [-0.31, -1.0] + j[4:] + [0.0, 1000.0, 800.0]
    yield j[:2] + [-0.31, -1.0, 1.09, -1.0] + j[6:] + [0.0, -1000.0, 800.0]
    for m in (1.09, 1.0, 0.0, -1.0):                                               # a metal that never melts
        yield j[:4] + [m, 1.0, 293.0, inf, 0.1, 100.0, 500.0]
        yield [1e8, 0.0, 1.0, 0.0, m, 0.0, 293.0, -inf, 0.0, 1.0, 5.0]
        for room, melt, t in ((inf, 1356.0, 500.0), (-inf, 1356.0, 500.0), (293.0, inf, inf), (293.0, -inf, inf), (293.0, 1356.0, inf), (293.0, 1356.0, -inf),
                              (1356.0, 293.0, inf), (inf, inf, 500.0), (-inf, -inf, 500.0), (inf, inf, inf), (inf, 1356.0, inf), (inf, -inf, 500.0)):
            yield j[:4] + [m, 1.0, room, melt, 0.1, 5.0, t]
    for k in range(11):                                                            # a NaN anywhere
        r = j + [0.1, 5.0, 1000.0]
        r[k] = math.nan
        yield r


@truth("johnson_cook_flow_stress", flows)
def _(*all_):
    if any(x != x for x in all_):
        return [math.nan]
    a, b, n, c, m, ref, room, melt, eps, rate, t = all_
    p = lambda x, y: X.power(x, R(y)) if x.sign() else Real(0 if y > 0 else 1) if y >= 0 else inf
    s = p(R(max(eps, 0.0)), n)
    r = R(rate) / R(ref) if ref else Real(1)
    fast = 1 + R(c) * X.ln(r) if r > 1 else Real(1)
    cold = Real(1)
    if melt != room:
        far, wide = abs(t) == inf or abs(room) == inf, abs(melt) == inf or abs(room) == inf
        if far and wide:
            return [math.nan]
        h = Real(0) if wide else Real((t > 0) == (melt > room)) if far else (R(t) - R(room)) / (R(melt) - R(room))
        f = p(Real(0) if h < 0 else Real(1) if h > 1 else h, m)
        cold = -inf if isinstance(f, float) else 1 - f
    if isinstance(s, float) or isinstance(cold, float):            # one of them is infinite: a sign is left, or nothing
        lead = R(b) if isinstance(s, float) else R(a) + R(b) * s
        sign = lead.sign() * fast.sign() * (-1 if isinstance(cold, float) else cold.sign())
        return [math.copysign(inf, sign) if sign else math.nan]
    return [(R(a) + R(b) * s) * fast * cold]


def rubbers(rng):
    for i in range(60):
        g = near(rng, 1e4, 1e10)
        yield [g, rng.choice((inf, near(rng, 1e5, 1e13), 2e12, 3e12, 5e14))]
    yield [1e6, 0.0]
    yield [1e6, -1.0]
    yield [1e6, math.nan]
    yield [math.nan, 1e9]


@truth("neo_hookean_from_moduli", rubbers)
def _(g, k): return [g if g != g else R(g) / 2, k if k != k else 2 / R(k) if 0 < k < inf else 0.0]


@truth("neo_hookean_from_elastic", with_nans(lambda rng: [*elastic_rows(80, lambda rng: [])(rng), [-1e6, 0.7], [-1e6, 0.3]], (0, 1),
                                             [[1e6, 0.5], [1e6, -1.0], [1e6, 0.7]]))
def _(e, v):
    if unknown(e, v):
        return [math.nan] * 2
    d = 4 * (1 + R(v))                                             # a bulk modulus that is positive: E and 1 - 2 nu of one sign
    return ratio(R(e), d) + [6 * (1 - 2 * R(v)) / R(e) if e > 0 and v < 0.5 or e < 0 and v > 0.5 else 0.0]


def stretches(rng):
    for i in range(60):
        c = near(rng, 1e4, 1e10)
        yield [c, 0.0, rng.choice((near(rng, 0.1, 10), 1 + signed(rng, near(rng, 1e-15, 1e-2)), 1.0, near(rng, 1e-14, 1e-11), abs(wide(rng, -60, 60))))]
    yield [1e6, 0.0, 0.0]
    yield [1e6, 0.0, -2.0]


@truth("neo_hookean_uniaxial_stress", stretches)
def _(c, d, l): return [2 * R(c) * (R(l) ** 2 - 1 / R(l)) if l > 0 else 0.0]


@truth("neo_hookean_uniaxial_tangent", stretches)
def _(c, d, l): return [2 * R(c) * (2 * R(l) + 1 / R(l) ** 2) if l > 0 else 0.0]


def energies(rng):
    for i in range(100):
        j = rng.choice((1.0, rng.uniform(0.5, 2), 1 + signed(rng, near(rng, 1e-15, 1e-3)), 8.0, near(rng, 1e-14, 1e-11)))
        i1 = rng.choice((3.0, X.float_of(X.nearest(3 * X.power(R(j), Q(2, 3)))), rng.uniform(3, 20), 12.0))
        yield [near(rng, 1e4, 1e10), rng.choice((0.0, near(rng, 1e-14, 1e-5), 2 / 3e12)), i1, j]
    yield [1e6, 0.0, 3.0, 0.0]
    yield [1e6, 1e-9, 3.0, -1.0]
    yield [1e6, 0.0, 12.0, 8.0]


@truth("neo_hookean_strain_energy", energies)
def _(c, d, i1, j):
    if j <= 0:
        return [inf]
    return [R(c) * (X.power(R(j), Q(-2, 3)) * R(i1) - 3) + ((R(j) - 1) ** 2 / R(d) if d else 0)]


def woven(rng):
    for i in range(150):
        e = [near(rng, 1e9, 2e11) for _ in range(3)]
        if rng.random() < 0.2:
            e = [e[0]] * 3
        g = [near(rng, 1e8, 1e11) for _ in range(3)]
        v = [rng.uniform(-0.6, 0.6) for _ in range(3)]
        if rng.random() < 0.2:
            v = [rng.choice((0.5, 0.3, 0.499999, -0.2))] * 3
        yield e + g + v
    yield [1e9] * 3 + [1e9] * 3 + [2.0, 2.0, -2.0]
    yield [1e9] * 3 + [1e9] * 3 + [0.5] * 3
    yield [1e9] * 3 + [1e9, 0.0, 1e9] + [0.3] * 3
    yield [1e9] * 3 + [1e9, -1e9, 1e9] + [0.3] * 3
    yield [0.0, 1e9, 1e9] + [1e9] * 3 + [0.3] * 3


@truth("orthotropic_stiffness_matrix", with_nans(woven, range(9), [[1e9] * 3 + [1e9, 0.0, 1e9] + [0.3] * 3, [1e9] * 6 + [2.0, 2.0, -2.0]]))
def _(*o):
    if unknown(*o):
        z, k = [Real(0)] * 3, [math.nan] * 3
        return (k + z) * 3 + sum(([math.nan if i == j else Real(0) for i in range(6)] for j in (3, 4, 5)), [])
    e1, e2, e3, g12, g23, g13, a, b, c = map(R, o)
    z = Real(0)
    if min(o[:6]) <= 0:
        return [z] * 36
    # The compliance matrix, inverted by cofactors; it has to be positive definite (Sylvester's criterion, on every pair).
    s = [[1 / e1, -a / e1, -c / e1], [-a / e1, 1 / e2, -b / e2], [-c / e1, -b / e2, 1 / e3]]
    m = lambda i, j: (s[(i + 1) % 3][(j + 1) % 3] * s[(i + 2) % 3][(j + 2) % 3] - s[(i + 1) % 3][(j + 2) % 3] * s[(i + 2) % 3][(j + 1) % 3])
    det = sum((s[0][j] * m(0, j) for j in range(3)), z)
    if any(m(i, i) <= 0 for i in range(3)) or det <= 0:
        return [z] * 36
    k = [[m(j, i) / det for j in range(3)] for i in range(3)]
    return (k[0] + [z] * 3 + k[1] + [z] * 3 + k[2] + [z] * 6 + [g12] + [z] * 6 + [g23] + [z] * 6 + [g13])


# -- fatigue -----------------------------------------------------------------------------------------------------------

def loads(rng):
    for i in range(80):
        a = near(rng, 1e8, 3e9)
        yield [near(rng, 1e7, 2e9), a, rng.choice((-rng.uniform(0.04, 0.2), -0.5, -0.25, -0.1, -0.12, 1.0, -1.0))]
        yield [abs(wide(rng, -50, 50)), abs(wide(rng, -50, 50)), wide(rng, -4, 4)]
    yield from ([0.0, 1e9, -0.1], [1e8, 0.0, -0.1], [1e8, 1e9, 0.0], [-1.0, 1e9, -0.1], [1e9, 1e9, -0.1], [1e8, 1e-13, -0.5], [1e8, 1e9, -1e-13],
                [7e8, 7e8, -1e-200], [step(7e8), 7e8, -1e-200], [step(7e8), 7e8, -1e-15], [step(7e8, -1), 7e8, -1e-15],
                [1e8, -1e9, -0.1], [1e8, -1e9, -0.5], [1e8, -1e9, -0.2], [1e8, -1e9, -1.0], [1e8, -3e9, -0.0625],
                [math.nan, 1e9, inf], [1e8, math.nan, inf])                       # a NaN to the power 1 / inf


def real(x, y, then):
    """then(x^y), and a NaN where x^y is no real number: x below 0 and y not whole."""
    return then(X.power(x, y)) if x.sign() >= 0 or y.lo.denominator == 1 else math.nan


def basquin(s, a, b, half):
    if s == 0:
        return [inf]
    if a == 0 or b == 0 or s < 0:
        return [0.0]
    y = X.ln(abs(R(s) / R(a))) / R(b)
    if a < 0 and (1 / R(b)).lo.denominator != 1:
        return [math.nan]
    if y > 10 ** 6:
        return [inf]
    if y < -10 ** 6:
        return [0.0]
    return [real(R(s) / R(a), 1 / R(b), lambda p: half * p)]


truth("basquin_cycles", loads)(lambda s, a, b: basquin(s, a, b, 1))
truth("basquin_cycles_reversals", loads)(lambda s, a, b: basquin(s, a, b, Q(1, 2)))


def blocks(rng):
    for i in range(60):
        n = rng.randrange(0, 12)
        r = []
        for _ in range(n):
            r += [rng.choice((0.0, float(rng.randrange(1, 10 ** 6)), near(rng, 1, 1e6))), rng.choice((near(rng, 1e2, 1e9), float(rng.randrange(1, 100))))]
        yield r
    yield [1.0, 3.0, 1.0, 3.0, 1.0, 3.0]                      # a third three times is 1, not less
    yield [1.0, 10.0] * 10
    yield [1.0, 3.0, 1.0, 3.0, -2.0, 3.0]
    yield [5.0, 0.0, 1.0, 2.0]
    yield [0.0, 0.0, 1.0, 2.0]
    yield [1.0, inf, 1.0, 2.0]
    yield [1.0, 49.0] * 400
    yield [-1.0, 0.0, 1.0, 2.0]                               # a static failure, whatever its count is
    yield [-1.0, -5.0]
    yield [inf, inf]
    yield [inf, inf, 1.0, 2.0]
    yield [math.nan, inf]
    yield [1.0, math.nan, 1.0, 2.0]
    yield [1.0, math.nan, 1.0, 0.0]
    yield [math.nan, 0.0]
    yield [math.nan, 2.0]
    yield [0.0, math.nan, 1.0, 2.0]                           # no cycles do nothing, whatever the life is
    yield [1.0, 2.0, -1.0, 2.0]
    yield [-1.0, 3.0]
    yield [1.0, 7.0, 6.0, 7.0]
    yield [1.0, 3.0, 2.0 ** -53, 1.0, 2.0, 3.0]               # 1 + 2^-53, the middle of two numbers
    yield [1.0, 3.0, 2.0 ** -53, 1.0, 2.0, 3.0, 1e-300, 1.0]
    for i in range(20):                                       # thirds, sevenths ... that add to such a middle
        d = float(rng.choice((3, 5, 7, 11, 13, 49, 1001)))
        k = float(rng.randrange(1, int(d)))
        yield [k, d, float(rng.randrange(1, 2 ** 20)) * 2 + 1, 2.0 ** 54, d - k, d]


@truth("miners_rule", blocks)
def _(*r):
    s = Real(0)
    if any(n and n == n and l <= 0 for n, l in zip(r[::2], r[1::2])):         # failure is certain, whatever else is not known
        return [inf]
    if any(n and (l != l or n != n) for n, l in zip(r[::2], r[1::2])):
        return [math.nan]
    for n, l in zip(r[::2], r[1::2]):
        if n and l < inf and l > 0:
            s = s + R(n) / R(l)
    return [s]


@truth("endurance_limit_estimate", lambda rng: ([x] for x in [near(rng, 1e8, 3e9) for _ in range(30)] + [1400e6, step(1400e6), 0.0]))
def _(u): return [min(R(u) / 2, D("700e6"))]


def means(rng):
    for i in range(100):
        s = near(rng, 1e8, 3e9)
        yield [near(rng, 1e6, 1e9), rng.choice((s * rng.random(), step(s, -rng.randrange(0, 5)), -s * rng.random(), step(s, 1), s * 1.2)), s]
    yield from ([1e8, 1e8, 0.0], [1e8, 0.0, 0.0], [1e8, 1e8, -5.0], [0.0, 1e8, 2e8], [1e8, 1e-300, 1e-13], [1e8, math.nan, inf])


def mean_stress(k):
    def f(a, m, s):
        if m <= 0:
            return [a]
        if s <= 0 or m >= s:
            return [inf]
        return [R(a) / (1 - (R(m) / R(s)) ** k)]
    return f


truth("goodman_correction", means)(mean_stress(1))
truth("soderberg_correction", means)(mean_stress(1))
truth("gerber_correction", means)(mean_stress(2))


def two_stresses(rng):
    for i in range(60):
        a = signed(rng, near(rng, 1e3, 1e9))
        yield [a, signed(rng, near(rng, 1e3, 1e9))]
        yield [wide(rng), wide(rng)]
        yield [a, step(a, rng.randrange(-9, 9))]
    yield from ([-1e8, 0.0], [1e8, 0.0], [0.0, 0.0], [-1e8, 1e-13], [1.7e308, 1.7e308], [-1.7e308, 1.7e308], [5e-324, 0.0], [0.0, 1e8])


@truth("stress_ratio", two_stresses)
def _(a, b): return [R(a) / R(b) if b else 1.0 if a == 0 else math.copysign(inf, a)]


@truth("stress_amplitude_mean", two_stresses)
def _(a, b): return [(R(b) - R(a)) / 2, (R(b) + R(a)) / 2]


def lives(k):
    def rows(rng):
        for i in range(80):
            r = [near(rng, 1e9, 1e12), near(rng, 1e8, 3e9), -rng.uniform(0.04, 0.2), near(rng, 0.01, 2), -rng.uniform(0.3, 0.9), near(rng, 0.5, 1e9)]
            yield r[:k]
        yield [200e9, 1e9, -0.5, 0.5, -0.5, 1e3][:k]
        yield [0.0, 1e9, -0.1, 0.5, -0.5, 1e3][:k]
        yield [200e9, 0.0, -0.1, 0.5, -0.5, 1e3][:k]
        yield [200e9, 1e9, -0.1, 0.5, -0.5, 0.0][:k]
        yield [200e9, 1e9, -0.1, 0.5, -0.5, 0.5][:k]
        yield [1e9, 1e9, -0.5, 1.0, -1.0, 8.0][:k]                 # 1/4 + 1/16
        yield [1e9, 1e9, -0.5, -4.0, -1.0, 8.0][:k]                # 1/4 - 1/4
        yield [1e9, 1e9, -0.5, -4.0, -0.75, 8.0][:k]               # a base below 0: whole powers have a value, others none
        yield [1e9, 1e9, -0.5, -4.0, -1.5, 8.0][:k]
        yield [1e9, 1e9, -0.1, -4.0, -0.5, 8.0][:k]
        yield [1e9, 1e9, 0.0, 1.0, 0.0, 8.0][:k]                   # powers of 0, which are 1 but for a NaN
        yield [math.nan, 1.0, -inf, 1.0, -0.5, 8.0][:k]
    return rows


@truth("coffin_manson_strain", lives(6))
def _(e, s, b, f, c, n):
    if e == 0 or n <= 0:
        return [0.0]
    r = 2 * R(n)
    return [R(s) / R(e) * X.power(r, R(b)) + R(f) * X.power(r, R(c))]


@truth("coffin_manson_transition_life", lives(5))
def _(e, s, b, f, c):
    if s == 0 or b == c:
        return [0.0]
    r = R(f) * R(e) / R(s)
    return [real(r, 1 / (R(b) - R(c)), lambda p: p / 2)]


def finishes(rng):
    for i in range(60):
        a, b = rng.choice(((1.58, -0.085), (4.51, -0.265), (57.7, -0.718), (272.0, -0.995)))
        yield [a, b, near(rng, 1e8, 2.5e9)]
    yield [1.58, -0.085, 0.0]
    yield [1.58, -0.085, 1e6]
    yield [4.51, -0.265, 1e-13]
    yield [4.51, 0.0, 4e8]


@truth("marin_surface_factor", finishes)
def _(a, b, u): return [R(a) * X.power(R(u) / 10 ** 6, R(b)) if u else 1.0]


@truth("marin_size_factor", lambda rng: ([x] for x in [near(rng, 1e-3, 1) for _ in range(120)] + [step(b, k) for b in (0.00762, 0.051, 0.254) for k in range(-3, 4)] + [0.0, -1.0, 50.0, 0.01]))
def _(d):
    if d <= 0.00762:
        return [1.0]
    m = 1000 * R(d)
    if d <= 0.051:
        return [D("1.24") * X.power(m, Q(-107, 1000))]
    return [D("1.51") * X.power(m if d <= 0.254 else Real(254), Q(-157, 1000))]


@truth("marin_reliability_factor", lambda rng: ([x] for x in [rng.uniform(-1, 7) for _ in range(60)] + [0.0, 1.288, 1.645, 2.326, 3.091, 3.719, 6.25, step(6.25, -1), step(6.25)]))
def _(z): return [min(max(1 - D("0.08") * R(z), Real(Q(1, 2))), Real(1))]


def factors(rng):
    for i in range(40):
        yield [near(rng, 1e7, 1e9)] + [rng.uniform(0.5, 1) for _ in range(rng.randrange(0, 9))]
    yield [1e8] + [rng.uniform(0.9, 1.1) for _ in range(300)]
    yield [1e8, 0.9, 0.0, 0.8]


@truth("marin_corrected_endurance", factors)
def _(b, *f):
    p = R(b)
    for x in f:
        p = p * R(x)
    return [p]


# -- rainflow: ASTM E1049-85, written out again on exact numbers -------------------------------------------------------

def turning(s):
    s = [x for x in s if x == x]
    s = [x for i, x in enumerate(s) if i == 0 or x != s[i - 1]]
    return [x for i, x in enumerate(s) if i in (0, len(s) - 1) or (s[i - 1] < x) == (x > s[i + 1])]


def flow(p, repeating):
    out, held, start = [], [], 0
    rng = lambda a, b: abs(Q(a) - Q(b))
    for x in p:
        held.append(x)
        while len(held) - start >= 3 and rng(held[-1], held[-2]) >= rng(held[-2], held[-3]):
            a, b = held[-3], held[-2]
            if not repeating and len(held) - 3 == start:
                start += 1
                out.append((a, b, 0.5))
            else:
                del held[-3:-1]
                out.append((a, b, 1.0))
    out += [(a, b, 0.5) for a, b in zip(held[start:], held[start + 1:])]
    return [v for a, b, c in out for v in (Real(rng(a, b)), (R(a) + R(b)) / 2, c)]


def signals(rng):
    for i in range(60):
        n = rng.randrange(0, 40)
        yield [float(rng.randrange(-5, 6)) for _ in range(n)]                      # plateaus, equal ranges
        yield [signed(rng, near(rng, 1, 1e9)) for _ in range(n)]
        yield [1.0 + signed(rng, near(rng, 1e-16, 1e-14)) for _ in range(n)]       # ranges that rounding makes equal
        yield [signed(rng, near(rng, 1e-200, 1e-160)) for _ in range(n)]           # increments whose product underflows
    yield [-2.0, 1.0, -3.0, 5.0, -1.0, 3.0, -4.0, 4.0, -2.0]                       # the standard's figure 6
    yield [1.0, 2.0, 2.0, math.nan, 3.0, 1.0, math.nan]
    yield [math.nan]
    yield [math.nan, 4.0]
    yield [3.0, 3.0, 3.0]
    yield [-1.7e308, 1.7e308, -1.7e308]


@truth("extract_turning_points", signals)
def _(*s): return turning(s)


def no_nans(rng): return ([x for x in s if x == x] for s in signals(rng))


@truth("rainflow_count", no_nans)
def _(*s): return flow(s, False)


@truth("rainflow_count_periodic", signals)
def _(*s):
    p = turning(s)
    if len(p) < 2:
        return []
    far = max(range(len(p)), key=lambda i: (abs(p[i]), i))
    return flow(turning(p[far:] + p[:far] + [p[far]]), True)


def curves(rng):
    """An amplitude, then the table's pairs."""
    for i in range(80):
        n = rng.randrange(2, 7)
        s = sorted((near(rng, 1e7, 1e9) for _ in range(n)), reverse=rng.random() < 0.5)
        c = sorted((near(rng, 1e2, 1e9) for _ in range(n)), reverse=s[0] < s[-1])
        a = rng.choice((near(rng, min(s), max(s)), s[0], s[-1], s[n // 2], near(rng, 1e6, 1e10)))
        yield [a] + [x for p in zip(s, c) for x in p]
    yield [2e8, 1e8, 1e6, 4e8, 1e4]                                                # halfway: 1e5
    yield [1e8, 1e8, 5.0, 1e8, 7.0]
    yield [1.0, 1.0, 5.0]
    yield [-1.0, 1.0, 5.0, 2.0, 6.0]
    yield [1.0, -1.0, 5.0, 2.0, 6.0]
    a = 3e8
    yield [step(a), a, 1e5, step(a, 2), 1e4]
    for a in (1e8, 2e8, 4e8):                                                      # a life without end
        yield [a, 1e8, inf, 4e8, 1e4]
        yield [a, 4e8, 1e4, 1e8, inf]
        yield [a, 4e8, inf, 1e8, inf]
        yield [a, 4e8, 1e4, 1e8, math.nan]
        yield [a, 4e8, math.nan, 1e8, 1e6]
    yield [math.nan, 4e8, 1e4, 1e8, 1e6]
    yield [2e8, math.nan, 1e4, 1e8, 1e6]
    yield [2e8]


@truth("sn_interpolate", curves)
def _(a, *t):
    pts = list(zip(t[::2], t[1::2]))
    if len(pts) < 2 or not a > 0:
        return [0, 0.0]
    for (s1, n1), (s2, n2) in zip(pts, pts[1:]):
        if s1 <= a <= s2 or s2 <= a <= s1:
            if s1 <= 0 or s2 <= 0 or n1 <= 0 or n2 <= 0:
                return [0, 0.0]
            if s1 == a or s2 == a:
                return [1, n1 if s1 == a else n2]
            if n1 != n1 or n2 != n2:
                return [1, math.nan]
            if inf in (n1, n2):
                return [1, inf]
            y = X.ln(R(n1)) + X.ln(R(a) / R(s1)) / X.ln(R(s2) / R(s1)) * X.ln(R(n2) / R(n1))
            return [1, X.power(Real(10), 5) if (a, s1, s2, n1, n2) == (2e8, 1e8, 4e8, 1e6, 1e4) else X.exp(y)]
    return [0, 0.0]


def notches(rng):
    for i in range(40):
        yield [rng.uniform(1, 6), signed(rng, near(rng, 1e6, 1e9)), near(rng, 1e10, 1e12)]
        yield [wide(rng, -90, 90) for _ in range(3)]
    yield [3.0, 1e8, 0.0]


@truth("neuber_product", notches)
def _(kt, s, e): return [(R(kt) * R(s)) ** 2 / R(e) if e else 0.0]


def roots_of_notches(rng):
    for i in range(30):
        yield [rng.uniform(1, 6), signed(rng, near(rng, 1e6, 1e9)), near(rng, 1e10, 1e12), near(rng, 1e8, 1e10), rng.choice((1.0, 5.0, 2.0, 0.5, 0.0, rng.uniform(1, 30)))]
    yield [1.0, 0.0, 1e11, 1e9, 5.0]
    yield [1e-9, 1e-9, 1e11, 1e9, 5.0]                                             # a product below 1e-12
    yield [-2.0, 1e8, 1e11, 1e9, 5.0]
    for n in (3.0, 20.0, 30.0):                                                    # nearly elastic: only the plastic part rounds
        yield [1.5, step(1.0), 1.0, 1e6, n]
        yield [-1.5, step(1.0, 3), 1.0, 1e6, n]
        yield [1.0, 1.5, 1.0, 1e6, n]
        yield [1.0, 1.0, 1.0, 1e6, n]


@truth("neuber_ramberg_osgood", roots_of_notches)
def _(kt, s, e, k, n):
    p = abs(R(kt) * R(s))
    if p.sign() == 0:
        return [0.0, 0.0]
    f = lambda x: Real(x) ** 2 + R(e) * Real(x) * X.power(Real(x) / R(k), R(n)) - p * p
    lp = math.log(abs(kt)) + math.log(abs(s))
    u = min(lp, (2 * lp - math.log(e) + n * math.log(k)) / (n + 1))
    t = solve(f, math.exp(u))
    neg = -1 if (kt < 0) != (s < 0) else 1
    return [neg * t, neg * p * p / (R(e) * t)]


# -- fracture ----------------------------------------------------------------------------------------------------------

EDGE = D(edge.FACTOR)


def cracks(k):
    def rows(rng):
        for i in range(50):
            yield [signed(rng, near(rng, 1e6, 1e9)), near(rng, 1e-6, 1), near(rng, 1e-4, 10)][:k]
            yield [wide(rng, -200, 200)] + [abs(wide(rng, -200, 200)) for _ in range(k - 1)]
        yield [1e8, 0.0, 0.5][:k]
        yield [1e8, 0.01, 0.0][:k]
    return rows


def ki(s, a): return s * X.sqrt(X.pi() * R(a))


truth("ki_center_crack_infinite", cracks(2))(lambda s, a: [ki(R(s), a)])
truth("ki_edge_crack", cracks(2))(lambda s, a: [EDGE * ki(R(s), a)])
truth("ki_penny_crack", cracks(2))(lambda s, a: [2 / X.pi() * ki(R(s), a)])


def plates(rng):
    for i in range(150):
        w = near(rng, 1e-3, 10)
        yield [signed(rng, near(rng, 1e6, 1e9)), rng.choice((w / 2 * rng.random(), w / 2, step(w / 2, -rng.randrange(1, 9)), w, near(rng, 1e-9, 1e-3) * w)), w]
    yield [1e8, 0.01, 0.0]
    yield [1e8, 0.01, -1.0]
    yield [1e8, 0.0, 1.0]
    yield [1e8, 1e-14, 1e-13]
    yield [1e8, -0.01, 1.0]
    yield [1e8, 5e-324, 1.5e-323]                                                  # half the width is no binary64 number
    yield [1e8, 1e-323, 1.5e-323]
    yield [1e8, math.nan, 1.0]
    yield [1e8, 0.01, math.nan]


@truth("ki_center_crack_finite", plates)
def _(s, a, w):
    if w <= 0:
        return [0.0]
    if a < 0:
        return [math.nan]
    l = 2 * R(a) / R(w)
    if l >= 1:
        return [inf]
    return [ki(R(s), a) * (1 - Q(25, 1000) * l ** 2 + Q(6, 100) * l ** 4) / X.sqrt(X.cos(X.pi() * l / 2))]


def holes(rng):
    yield from cracks(3)(rng)
    yield [1e8, 0.01, -0.005]
    yield [1e8, 0.01, -0.01]
    yield [1e8, -0.01, 0.01]
    yield [1e8, 0.01, inf]                                    # every crack is short beside a hole without end,
    yield [-1e8, inf, 0.01]                                   # and one without end has forgotten the hole
    yield [1e8, inf, 0.0]
    yield [1e8, inf, inf]


@truth("ki_crack_at_hole", holes)
def _(s, a, r):
    if a <= 0 or r < 0:
        return [0.0]
    if a == inf:
        return [inf * s if r < inf else math.nan]
    if r == 0:
        return [ki(R(s), a)]
    x = R(a) / R(r) if r < inf else Real(0)
    return [ki(R(s), a) * (1 + 1 / (2 * x ** 2 + D("1.93") * x + D("0.539")) + 1 / (2 * (x + 1)))]


truth("critical_crack_length", cracks(2))(lambda s, k: [(R(k) / R(s)) ** 2 / X.pi() if s > 0 else inf])
truth("fracture_stress", cracks(2))(lambda k, a: [inf if k <= 0 else R(a) / X.sqrt(X.pi() * R(k))])


def releases(rng):
    for i in range(80):
        yield [near(rng, 1e9, 1e12), rng.uniform(-0.99, 0.499), near(rng, 1, 1e6)]
        yield [4.0 ** rng.randrange(-20, 20), 0.0, 4.0 ** rng.randrange(-20, 20) * 9]
    yield from ([1e11, 1.0, 0.0], [1e11, -1.0, 0.0], [1e11, 2.0, 0.0], [1e11, -1.0, 1.0])
    yield from ([0.0, 0.3, 1.0], [1e11, 1.0, 1.0], [1e11, 0.3, -1.0], [1e11, 0.3, 0.0], [1e11, 2.0, 1.0], [1e-13, 0.3, 1.0])


@truth("kic_from_energy_release", releases)
def _(e, v, g):
    if e <= 0 or g <= 0 or abs(v) == 1:
        return [0.0]
    if abs(v) > 1:
        return [math.nan]
    return [X.sqrt(R(e) * R(g) / (1 - R(v) ** 2))]


def growth(rng):
    for i in range(60):
        yield [near(rng, 1e-13, 1e-9), rng.choice((2.0, 3.0, 4.0, rng.uniform(2, 5))), near(rng, 1, 200)]
    yield [1e-11, 3.0, 0.0]
    yield [1e-11, 3.0, -5.0]
    yield [2.0, math.nan, 1.0]                                # 1 to a power that is not a number is not 1
    yield [2.0, 0.0, 1.0]                                     # nor is what is not a number to the power 0


@truth("paris_law_rate", growth)
def _(c, m, k): return [R(c) * X.power(R(k), R(m)) if k > 0 else 0.0]


def crack_lives(rng):
    for i in range(100):
        a = near(rng, 1e-6, 1e-2)
        m = rng.choice((2.0, 3.0, 4.0, 2.5, rng.uniform(2, 5), rng.uniform(0, 5), step(2.0, rng.randrange(-20, 21)), 2 + near(rng, 1e-14, 1e-6)))
        yield [near(rng, 1e-13, 1e-9), m, near(rng, 10, 500), a, rng.choice((a * rng.uniform(1, 100), step(a, rng.randrange(1, 9))))]
    yield from ([1e-11, 3.0, 100.0, 0.02, 0.01], [1e-11, 3.0, 0.0, 0.01, 0.02], [0.0, 3.0, 100.0, 0.01, 0.02], [1e-11, 3.0, 100.0, 0.0, 0.02],
                [1e-11, 3.0, 100.0, math.nan, 0.02], [1e-11, 3.0, 100.0, 0.01, math.nan], [1e-11, 3.0, 100.0, 0.01, inf], [1e-11, 0.0, 100.0, 0.01, 0.02], [math.nan, 3.0, 100.0, 0.01, 0.02],
                [1e-11, math.nan, 100.0, 0.01, 0.02], [1e-11, 3.0, math.nan, 0.01, 0.02], [1e-11, 3.0, -1.0, 0.01, 0.02])
    for m in (0.0, 1.0, 3.0, 4.0, 6.0, 1e3, 1e5, -4.0):                             # neighbouring lengths, and great exponents
        for k in (1, 2, 5):
            yield [1e-11, m, 0.5, 0.01, step(0.01, k)]
        yield [1e-300, m, 0.5, 0.25, 1.0]
    yield [1e-11, 3.0, 100.0, 0.02, 0.02]                                          # nothing to grow, and lengths that are none
    yield [1e-11, 3.0, 100.0, -0.01, 0.02]
    yield [1e-11, 3.0, 100.0, 0.02, 0.01]


@truth("paris_law_life", crack_lives)
def _(c, m, s, a, b):
    if not 0 < a < b < inf:                                        # nor for a length that is a NaN: 1.2.1's choice
        return [0.0]
    if s <= 0 or c <= 0:
        return [inf]
    e = 1 - R(m) / 2
    k = R(c) * X.power(R(s) * X.sqrt(X.pi()), R(m))
    if e.sign() == 0:
        return [X.ln(R(b) / R(a)) / k]
    return [(X.power(R(b), e) - X.power(R(a), e)) / (k * e)]


def modes(rng):
    for i in range(80):
        yield [signed(rng, near(rng, 1e5, 1e9)) for _ in range(3)] + [near(rng, 1e9, 1e12), rng.uniform(-0.99, 0.499)]
    yield [1e7, 0.0, 0.0, 200e9, 0.3]
    yield [1e7, 1e7, 1e7, 0.0, 0.3]
    yield [1e7, 1e7, 1e7, 1e-13, 0.3]


@truth("j_integral_from_sifs", modes)
def _(a, b, c, e, v):
    if e == 0:
        return [0.0]
    g = R(e) / (2 * (1 + R(v)))
    return [(R(a) ** 2 + R(b) ** 2) * (1 - R(v) ** 2) / R(e) + R(c) ** 2 / (2 * g)]


@truth("j_integral_mode_i", releases)
def _(k, v, e): return [R(k) ** 2 * (1 - R(v) ** 2) / R(e) if e else 0.0]


@truth("k_from_j_integral", releases)
def _(e, v, j):
    if j < 0 or e <= 0:
        return [0.0]
    if j == 0:
        return [0.0]
    d = 1 - R(v) ** 2
    if d.sign() == 0:
        return [inf]
    return [X.sqrt(R(j) * R(e) / d) if d.sign() > 0 else math.nan]


# -- bridge ------------------------------------------------------------------------------------------------------------

def densities(rng):
    for i in range(120):
        yield [rng.choice((near(rng, 50, 2500), step(528.3333333333334, rng.randrange(-4, 5)), float(rng.randrange(100, 2000, 100))))]
    yield [0.0]
    yield [-1.0]


truth("bone_density_to_youngs_modulus", densities)(lambda r: [D("3790e6") * (R(r) / 1000) ** 3 if r > 0 else 0.0])


def bone(r):
    a = D("0.6") * R(r) / 1000
    if a < D("0.317"):
        return D("137e6") * X.power(a, Q(188, 100))
    return D("114e6") * X.power(a, Q(172, 100))


truth("bone_density_to_yield_strength", densities)(lambda r: [bone(r) if r > 0 else 0.0])
truth("bone_safety_factor", lambda rng: ([rng.choice((signed(rng, near(rng, 1e5, 1e9)), 0.0, 1e-16)), d[0]] for d in densities(rng)))(
    lambda s, r: [inf if s == 0 else bone(r) / abs(R(s)) if r > 0 else 0.0])


def shares(rng):
    for i in range(60):
        a = signed(rng, near(rng, 1e-3, 1e6))
        yield [a, near(rng, 1e-8, 1e6)]
        yield [wide(rng), wide(rng)]
    yield [1.0, 0.0]
    yield [1.0, 1e-13]


def per(a, b): return [abs(R(a)) / R(b) if b > 0 else 0.0]


for name in ("muscle_force_to_tendon_stress", "collision_to_contact_stress", "velocity_to_strain_rate"):
    truth(name, shares)(per)
truth("impact_to_fracture_volume", shares)(lambda a, b: per(max(a, 0.0), b))
truth("temperature_to_thermal_strain", shares)(lambda a, b: [R(a) * R(b)])
truth("e_field_to_piezo_stress", shares)(lambda a, b: [R(a) * R(b)])
truth("tendon_strain_to_force", three)(lambda a, b, c: [R(a) * R(b) * R(c)])
truth("thermal_gradient_to_stress", lambda rng: (r + [near(rng, 1e-3, 10)] for r in three(rng)))(lambda a, b, c, d: [R(a) * R(b) * R(c) * R(d)])


def fluxes(rng):
    for i in range(60):
        b = near(rng, 0.1, 3)
        yield [signed(rng, rng.choice((b * rng.random(), b, step(b), step(b, -1), 2 * b))), signed(rng, near(rng, 1e-7, 1e-2)), b]
    yield [1.0, 1e-5, 0.0]
    yield [1.0, 1e-5, -1.0]


@truth("magnetic_to_magnetostrictive_strain", fluxes)
def _(b, s, t):
    if t <= 0:
        return [0.0]
    return [R(s) * min(abs(R(b)) / R(t), Real(1)) ** 2]


def rocks(rng):
    """Fractions, then as many densities."""
    for i in range(60):
        n = rng.randrange(0, 8)
        yield [rng.random() for _ in range(n)] + [rng.uniform(1000, 8000) for _ in range(n)]
    yield [0.1] * 10 + [2650.0] * 10
    yield [0.0, 0.0, 1.0, 2.0]
    yield [0.5, -0.5, 1.0, 2.0]
    yield [1e-13, 1e-13, 2000.0, 3000.0]
    yield [0.5, inf, 1.0, 2.0]
    yield [0.5, 0.5, 1.0, inf]
    yield [0.5, 0.5, 1.0, math.nan]
    yield [0.5, math.nan, 1.0, 2.0]


@truth("mineral_fractions_to_density", rocks)
def _(*r):
    f, d = r[:len(r) // 2], r[len(r) // 2:]
    if any(not 0 <= x < inf for x in f) or any(not abs(x) < inf for x in d):       # a NaN as well: 1.2.1's choice
        return [0.0]
    s = sum(map(R, f), Real(0))
    return [sum((R(a) * R(b) for a, b in zip(f, d)), Real(0)) / s if s.sign() else 0.0]


truth("grain_size_to_toughness_scale", lambda rng: ([x] for x in [near(rng, 1e-4, 100) for _ in range(40)] + [0.0, -1.0, 0.25, 4.0, 1.0]))(
    lambda d: [1 / X.sqrt(R(d)) if d > 0 else 0.0])

nans(own={"material_at_temperature", "ramberg_osgood_stress", "miners_rule", "extract_turning_points", "rainflow_count_periodic", "mineral_fractions_to_density"},
     used={"isotropic_hardening_current_yield": (0, 1, 2), "combined_hardening_current_yield": (0, 1, 3), "neo_hookean_uniaxial_stress": (0, 2),
           "neo_hookean_uniaxial_tangent": (0, 2), "paris_law_life": (0, 1, 2)})
