"""bridges.py - what 2.1.0 added: bone at a strain rate, Hertz's contact, mixtures of minerals, materials over temperature,
and ushma's grids and networks under each constraint. The formulas are written as their sources print them, over exact
numbers; docs/development/sources.md names the sources. 1.2.1 has none of these functions, so its rows are not replayed by
scripts/conflicts/."""
from base import *
import base
_mine = list(base.CASES)
import thermal
base.CASES[:] = _mine                                              # its cases are its own

THIRD, FIFTH = Q(1, 3), Q(1, 5)


def odd(rng, bits):
    """An odd whole number of so many bits."""
    return float(rng.getrandbits(bits) | 1 << (bits - 1) | 1)


# -- bone at a strain rate -----------------------------------------------------------------------------------------------

def bones(rng):
    for i in range(100):
        rate = rng.choice((near(rng, 1e-4, 1e3), near(rng, 1e-4, 1e3), 1.0, 0.01, 0.002))
        yield [rng.choice((near(rng, 50, 2500), float(rng.randrange(100, 2000, 100)))), signed(rng, rate)]
        yield [abs(wide(rng, -150, 150)), wide(rng)]
    for i in range(20):                                            # 2^(+-50) to the power 0.06 is 8 or 1/8
        yield [odd(rng, 25), rng.choice((2.0 ** 50, 2.0 ** -50))]  # strengths, most of them halfway
        m = rng.randrange(16815, 21184) | 1                        # moduli halfway: 1895 m^3 has 54 bits
        yield [5.0 * m, rng.choice((2.0 ** 50, 2.0 ** -50))]
    yield from ([1800.0, 0.0], [0.0, 1.0], [-1.0, 1.0], [0.0, 0.0], [1800.0, -0.0], [1800.0, -0.01], [1800.0, 1.0])


def rated(coefficient, k):
    """coefficient rho^k rate^0.06 in MPa, rho in g/cm^3 and the rate in 1/s (Carter & Hayes 1977, Eqs. 3 and 5)."""
    def law(density, rate):
        if density <= 0:
            return [0.0]
        return [D(coefficient) * 10 ** 6 * (R(density) / 1000) ** k * X.power(abs(R(rate)), Q("0.06"))]
    return law


truth("bone_strength_at_rate", bones)(rated("68", 2))
truth("bone_youngs_modulus_at_rate", bones)(rated("3790", 3))


# -- Hertz's contact -----------------------------------------------------------------------------------------------------

RATIOS = (0.0, 0.3, 0.33, 0.4999999999999999, 0.5, -0.5, 1.0, -1.0, 0.9999999999999999)


def pairs(rng):
    for i in range(120):
        yield [near(rng, 1e6, 1e12), rng.uniform(-0.5, 0.5), near(rng, 1e6, 1e12), rng.choice(RATIOS)]
        yield [wide(rng), rng.choice(RATIOS), wide(rng), rng.uniform(-2, 2)]
    yield [2e11, 0.3, 2e11, 0.3]
    yield [2e11, 1.0, 2e11, -1.0]
    yield [0.0, 0.3, 2e11, 0.3]
    yield [0.0, 0.3, 0.0, 0.3]
    yield [inf, 0.3, 2e11, 0.3]                                    # a rigid body: what its nu is does not matter
    yield [2e11, 0.3, inf, 0.0]
    yield [inf, 0.3, inf, 0.3]


@truth("contact_modulus", pairs)
def _(e1, v1, e2, v2):
    if inf in (e1, e2):
        soft = [(e, v) for e, v in ((e1, v1), (e2, v2)) if e < inf]
        return [R(e) / (1 - R(v) ** 2) for e, v in soft] or [inf]
    c1, c2 = 1 - R(v1) ** 2, 1 - R(v2) ** 2
    n, d = R(e1) * R(e2), c1 * R(e2) + c2 * R(e1)
    if d.sign() == 0:
        return [0.0]
    if n.sign() and c1.sign() and c2.sign():
        assert n / d == 1 / (c1 / R(e1) + c2 / R(e2))              # as it is printed
    return [n / d]


def contacts(rng):
    """A force, a relative radius and a contact modulus."""
    for i in range(100):
        yield [signed(rng, near(rng, 1e-3, 1e7)), near(rng, 1e-4, 10), near(rng, 1e6, 1e12)]
        yield [wide(rng), abs(wide(rng)), abs(wide(rng))]
    for i in range(20):                                            # radii that are short numbers
        yield [4 * float(rng.randrange(1, 100000)) ** 3, 1.0, 3.0]
    yield from ([0.0, 0.01, 1e11], [10.0, 0.0, 1e11], [10.0, -0.01, 1e11], [10.0, 0.01, 0.0], [10.0, 0.01, -1e11], [-0.0, 0.0, 0.0])


def patch(f, r, e):
    """The radius of the contact, a^3 = 3 F R / (4 E*)."""
    return X.power(3 * abs(R(f)) * R(r) / (4 * R(e)), THIRD)


truth("hertz_contact_radius", contacts)(lambda f, r, e: [patch(f, r, e) if r > 0 and e > 0 else 0.0])


@truth("hertz_peak_pressure", contacts)
def _(f, r, e):
    if not (r > 0 and e > 0) or f == 0:
        return [0.0]
    return [3 * abs(R(f)) / (2 * X.pi() * patch(f, r, e) ** 2)]


def impacts(rng):
    """A reduced mass, a speed, a relative radius and a contact modulus."""
    for i in range(100):
        yield [near(rng, 1e-6, 1e4), signed(rng, near(rng, 1e-4, 100)), near(rng, 1e-4, 10), near(rng, 1e6, 1e12)]
        yield [abs(wide(rng)), wide(rng), abs(wide(rng)), abs(wide(rng))]
    for i in range(20):                                            # 15 w exactly, halfway between two numbers
        w = float(rng.randrange(2 ** 53 // 15 + 1, 2 ** 54 // 15) | 1)
        yield [w, signed(rng, 1.0), 6075.0, 6 * w]
    yield from ([1.0, 0.0, 0.05, 1e11], [0.0, 1.0, 0.05, 1e11], [-1.0, 1.0, 0.05, 1e11], [1.0, 1.0, 0.0, 1e11], [1.0, 1.0, 0.05, 0.0],
                [1.0, 1.0, 0.05, -1e11], [1.0, 1.0, -0.05, 1e11])


@truth("hertz_impact_force", impacts)
def _(m, v, r, e):
    if not (m > 0 and r > 0 and e > 0) or v == 0:
        return [0.0]
    m, v, r, e = map(R, (m, v, r, e))
    force = X.power(Q(125, 36) * e ** 2 * r * m ** 3 * v ** 6, FIFTH)
    # m v^2 / 2 = (8/15) E* sqrt(R) d^(5/2) gives the deepest approach d, and F = (4/3) E* sqrt(R) d^(3/2) the force there
    d = X.power(15 * m * v ** 2 / (16 * e * X.sqrt(r)), Q(2, 5))
    same = Q(4, 3) * e * X.sqrt(r) * X.power(d, Q(3, 2))
    assert same.lo <= force.hi and force.lo <= same.hi
    return [force]


# -- mixtures ------------------------------------------------------------------------------------------------------------

def blends(rng):
    """Shares, then as many moduli."""
    for i in range(80):
        n = rng.randrange(1, 9)
        yield [rng.random() for _ in range(n)] + [near(rng, 1e8, 1e12) for _ in range(n)]
        n = rng.randrange(1, 5)
        yield [abs(wide(rng)) for _ in range(n)] + [abs(wide(rng)) for _ in range(n)]
    yield [0.28, 0.35, 0.2, 0.17] + ROCK_K
    yield [0.28, 0.35, 0.2, 0.17] + ROCK_G
    yield [0.0, 0.5, 0.5, 0.0, 1e10, 2e10]                         # what has no share does not count
    yield [0.2, 0.8, 0.0, 1e10]                                    # pores
    yield [0.5, 0.5, 0.0, 0.0]
    yield [0.0, 0.0, 1e10, 2e10]                                   # nothing at all
    yield []
    yield [0.5, -0.5, 1e10, 2e10]
    yield [0.5, 0.5, 1e10, -2e10]
    yield [0.5, inf, 1e10, 2e10]
    yield [0.5, 0.5, inf, 2e10]


ROCK_K = [37.7e9, 70.6e9, 56.2e9, 49.9e9]                          # Aligholi & Khandelwal 2022, rock R1
ROCK_G = [44.4e9, 34.3e9, 28.4e9, 27.1e9]


def halves(r):
    """Shares and moduli as exact numbers, those with a share only; or None where the documentation refuses them."""
    f, x = r[:len(r) // 2], r[len(r) // 2:]
    if any(not 0 <= y < inf for y in r) or not any(f):
        return None
    return zip(*[(R(a), R(b)) for a, b in zip(f, x) if a])


def voigt(f, m):
    return sum((a * b for a, b in zip(f, m)), Real(0)) / sum(f, Real(0))


def reuss(f, m):
    if any(b.sign() == 0 for b in m):
        return Real(0)
    return sum(f, Real(0)) / sum((a / b for a, b in zip(f, m)), Real(0))


def average(law):
    def answer(*r):
        got = halves(r)
        return [0.0 if got is None else law(*map(list, got))]
    return answer


truth("mixture_voigt", blends)(average(voigt))
truth("mixture_reuss", blends)(average(reuss))
truth("mixture_hill", blends)(average(lambda f, m: (voigt(f, m) + reuss(f, m)) / 2))


def solids(rng):
    """Shares, then as many bulk moduli, then as many shear moduli."""
    for i in range(100):
        n = rng.randrange(1, 7)
        g = [near(rng, 1e8, 1e12) for _ in range(n)]
        if i % 5 == 0:
            g = [g[0]] * n                                         # then both bounds of K are one number
        if i % 7 == 0:
            g[rng.randrange(n)] = 0.0                              # a fluid
        yield [rng.random() for _ in range(n)] + [near(rng, 1e8, 1e12) for _ in range(n)] + g
        n = rng.randrange(1, 4)
        yield [abs(wide(rng)) for _ in range(n)] + [abs(wide(rng)) for _ in range(2 * n)]
    yield [0.28, 0.35, 0.2, 0.17] + ROCK_K + ROCK_G
    yield [0.584, 0.146, 0.27, 36e9, 75e9, 2.2e9, 45e9, 31e9, 0.0]
    yield [0.8, 0.2, 37e9, 0.0, 44e9, 0.0]                         # pores
    yield [0.5, 0.5, 2.2e9, 1e5, 0.0, 0.0]                         # two fluids
    yield [0.5, 0.5, 0.0, 0.0, 0.0, 0.0]                           # nothing but pores
    yield [0.5, 0.5, 0.0, 0.0, 1e9, 2e9]
    yield [0.5, 0.5, 0.0, 1e9, 1e9, 0.0]                           # the order of the two is not the same
    yield [0.0, 0.5, 0.5, 1e12, 1e10, 2e10, 1e12, 1e10, 2e10]      # what has no share sets no bound
    for last in ((1.0, 1.0), (100.0, 100.0), (1.0, 100.0), (100.0, 1.0)):     # also when it comes last
        yield [0.5, 0.5, 0.0, 10.0, 20.0, last[0], 10.0, 20.0, last[1]]
    yield [0.0, 1.0, 0.0, 2.0, 0.0, 0.0]
    yield [3.0, 2.0, 1e10, 2e10, 1e10, 2e10]                       # parts of 5
    yield []
    yield [0.0, 0.0, 1e10, 2e10, 1e10, 2e10]
    yield [0.5, -0.5, 1e10, 2e10, 1e10, 2e10]
    yield [0.5, 0.5, 1e10, -2e10, 1e10, 2e10]
    yield [0.5, 0.5, 1e10, 2e10, 1e10, -2e10]
    yield [0.5, 0.5, inf, 2e10, 1e10, 2e10]
    yield [0.5, 0.5, 1e10, 2e10, inf, 2e10]
    yield [math.nan, 0.5, 1e10, 2e10, 1e10, 2e10]
    yield [0.5, 0.5, math.nan, 2e10, 1e10, 2e10]
    yield [0.5, 0.5, 1e10, 2e10, 1e10, math.nan]


def shifted(f, m, z):
    """<1 / (m + z)>^-1 - z, the mean weighted by the shares f, which add up to 1: Lambda and Gamma of the bounds."""
    if any((x + z).sign() == 0 for x in m):
        return Real(0)
    return 1 / sum((a / (x + z) for a, x in zip(f, m)), Real(0)) - z


def zeta(k, g):
    return g / 6 * (9 * k + 8 * g) / (k + 2 * g) if g.sign() else Real(0)


def between(f, k, g):
    """Hashin & Shtrikman's bounds for any number of phases, in Walpole's form (Avseth, Mukerji & Mavko, Eq. 1.4)."""
    whole = sum(f, Real(0))
    f = [a / whole for a in f]
    out = [shifted(f, k, 4 * end(g) / 3) for end in (min, max)] + [shifted(f, g, zeta(end(k), end(g))) for end in (min, max)]
    for low, high, m in ((*out[:2], k), (*out[2:], g)):
        assert reuss(f, m) <= low <= high <= voigt(f, m)
    return out


@truth("mixture_hashin_shtrikman", solids)
def _(*r):
    n = len(r) // 3
    if any(not 0 <= y < inf for y in r) or not any(r[:n]):
        return [7]                                                 # DRAVYA_ERR_INVALID_PARAMETER
    f, k, g = zip(*[(R(a), R(b), R(c)) for a, b, c in zip(r[:n], r[n:2 * n], r[2 * n:]) if a])
    return [0] + between(f, k, g)


# -- materials over temperature ------------------------------------------------------------------------------------------

def tables(rng):
    """A temperature, the one without stress, the datum; then points of a temperature, E, nu, the expansion, in order."""
    for i in range(160):
        n = rng.randrange(1, 6)
        ts = sorted({rng.choice((float(rng.randrange(200, 1500)), near(rng, 100, 2000))) for _ in range(n)})
        rows = [[near(rng, 1e9, 4e11), rng.choice((0.3, rng.uniform(-0.9, 0.49))), rng.choice((1e-5, signed(rng, near(rng, 1e-7, 1e-4))))] for t in ts]
        datum = rng.choice((293.15, ts[0], near(rng, 100, 2000)))
        yield [rng.choice((rng.choice(ts), near(rng, 100, 2200))), rng.choice((datum, rng.choice(ts), near(rng, 100, 2200))), datum] + sum(([t] + r for t, r in zip(ts, rows)), [])
        ts = sorted({wide(rng, -200, 200) for _ in range(2)})
        rows = [[abs(wide(rng, -200, 200)), rng.uniform(-0.9, 0.49), wide(rng, -200, 200)] for t in ts]
        yield [rng.choice((ts[0], ts[-1], wide(rng, -200, 200))), wide(rng, -200, 200), wide(rng, -200, 200)] + sum(([t] + r for t, r in zip(ts, rows)), [])
    here = [300.0, 2e11, 0.3, 1e-5, 500.0, 1e11, 0.4, 2e-5]
    yield [400.0, 300.0, 300.0] + here
    yield [400.0, 400.0, 300.0] + here                             # no strain where there is no change
    yield [400.0, 400.0, 293.15] + here
    yield [300.0, 500.0, 300.0] + here
    yield [900.0, 100.0, 293.15] + here                            # past both ends
    yield [400.0, 300.0, 300.0, 300.0, 2e11, 0.5, 1e-5, 500.0, 1e11, 0.5, 1e-5]       # nothing gives way in nu = 0.5
    yield [300.0, 300.0, 300.0, 300.0, 2e11, 0.5, 1e-5, 500.0, 1e11, 0.5, 1e-5]
    yield [400.0, 300.0, 300.0, 300.0, 2e11, 1.0, 1e-5, 500.0, 1e11, 1.0, 1e-5]


def line(points, k, t):
    """Column k of a table at t: on the straight line between two points, the nearest point's outside of them."""
    if t <= points[0][0]:
        return R(points[0][k])
    for p, q in zip(points, points[1:]):
        if t <= q[0]:
            return R(p[k]) + (R(q[k]) - R(p[k])) * (R(t) - R(p[0])) / (R(q[0]) - R(p[0]))
    return R(points[-1][k])


def points_of(r):
    return [r[i:i + 4] for i in range(0, len(r), 4)]


def grown(t, free, datum, points):
    """alpha(T) (T - T0) - alpha(Tref) (Tref - T0), for a mean coefficient from T0 on."""
    e = lambda x: line(points, 3, x) * (R(x) - R(datum))
    return e(t) - e(free)


@truth("temp_thermal_strain", tables)
def _(t, free, datum, *r):
    return [grown(t, free, datum, points_of(r))]


@truth("temp_constrained_thermal_stress", tables)
def _(t, free, datum, *r):
    points, out = points_of(r), []
    x = -(line(points, 1, t) * grown(t, free, datum, points))
    for kind in range(3):
        d = 1 - kind * line(points, 2, t)
        s = x / d if d.sign() else math.copysign(inf, x.sign()) if x.sign() else 0.0
        out += [s, s if kind else 0.0, s if kind == 2 else 0.0]
    return out


# -- ushma's grids and networks, under each constraint --------------------------------------------------------------------

@truth("nodes_with", thermal.rows(12))
def _(e, v, y, a, r, *t):
    """For each constraint the first node that yields, or -1, then the three normal stresses of each node."""
    out, m = [], (e, v, y, a)
    for kind in range(3):
        s = [thermal.held(m, x, r, kind) for x in t]
        far = [abs(x) == inf if isinstance(x, float) and x else bool(abs(R(x) if isinstance(x, float) else x) >= R(y)) for x in s]
        out.append(far.index(True) if kind < 2 and True in far else -1)
        for x in s:
            out += [x, x if kind else 0.0, x if kind == 2 else 0.0]
    return out


nans(used={"temp_thermal_strain": (0, 1, 2)})


# -- what the sources print ----------------------------------------------------------------------------------------------

def printed(got, *want):
    """Every number of `got` rounds to the one in print."""
    for x, text in zip(got, want):
        half = Q(5, 10 ** (len(text.partition(".")[2]) + 1))
        assert abs(X.Real.of(x) - Q(text)) <= Real(half), (x, text)


def check():
    law = LAWS
    share = [0.28, 0.35, 0.2, 0.17]
    for rock, want in ((ROCK_K, ("55.0", "51.7", "53.3")), (ROCK_G, ("34.7", "33.5", "34.1"))):          # Aligholi & Khandelwal, Table 3
        printed([law[f"mixture_{n}"](*share, *rock)[0] / 10 ** 9 for n in ("voigt", "reuss", "hill")], *want)
    # Shigley, problem 3-149: 10 N on balls of 25 and 40 mm, a = 0.0990 mm. Its 487.2 MPa is worked out from that rounded radius.
    e = X.float_of(X.nearest(law["contact_modulus"](207e9, 0.292, 71.7e9, 0.333)[0]))
    r = 0.0125 * 0.02 / 0.0325
    printed([law["hertz_contact_radius"](10.0, r, e)[0] * 1000], "0.0990")
    assert abs(law["hertz_peak_pressure"](10.0, r, e)[0] / 10 ** 6 - D("487.2")) < D("0.1")
    # Problem 3-151: 20 N on a 30 mm ball of steel on steel, a = 0.1258 mm.
    e = X.float_of(X.nearest(law["contact_modulus"](207e9, 0.292, 207e9, 0.292)[0]))
    printed([law["hertz_contact_radius"](20.0, 0.015, e)[0] * 1000], "0.1258")
    # Carter & Hayes: 221 MPa for compact bone of 1.8 g/cm^3 at 1 per second is what their coefficient stands on, within 0.4 %.
    assert abs(law["bone_strength_at_rate"](1800.0, 1.0)[0] / 10 ** 6 - 221) < Real(1)
    # EN 1993-1-2, Eq. 3.1a: 1.2e-5 T + 0.4e-8 T^2 - 2.416e-4, T in degrees Celsius. Its mean coefficient from 20 on is a line.
    mean = lambda c: D("1.2e-5") + D("0.4e-8") * (c + 20)
    length = lambda c: D("1.2e-5") * c + D("0.4e-8") * c * c - D("2.416e-4")
    assert mean(500) * 480 - mean(100) * 80 == length(500) - length(100) == D("5.76e-3")


X.prove(check)
