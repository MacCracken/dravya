"""contact.py - what 2.2.0 added: when Hertz's contact begins to yield, how far two spheres approach and how long an impact
lasts, and the contact of cylinders. The formulas are written as their sources print them, over exact numbers;
docs/development/sources.md names the sources. 1.2.1 has none of these functions, so its rows are not replayed by
scripts/conflicts/."""
import functools
from base import *
import base
_mine = list(base.CASES)
import bridges
base.CASES[:] = _mine                                              # its cases are its own
from bridges import contacts, impacts, odd, patch, printed

THIRD, FIFTH = Q(1, 3), Q(1, 5)


# -- the stress on the axis of the circle ----------------------------------------------------------------------------------
#
# With p0 the peak pressure, a the circle's radius, z the depth and A = atan(a / z), so that z / a = cot A (Popov, Hess &
# Willert 2019, Eq. 2.32; Green 2005, Eqs. 6 and 7):
#
#     sigma_z = -p0 / (1 + (z/a)^2) = -p0 sin^2 A
#     sigma_r = sigma_t = -p0 [(1 + nu) (1 - (z/a) atan(a/z)) - sin^2 A / 2]
#
# The shear stress there is half of sigma_r - sigma_z, and the von Mises stress is all of it.

def across(nu, a):
    """(sigma_r - sigma_z) / p0 on the axis at the angle a."""
    s, c = X.sincos(a)
    return Q(3, 2) * s * s - (1 + R(nu)) * (1 - a * c / s)


_deepest = {}


def deepest(nu):
    """The angle where that is greatest, for -1 < nu <= 1/2. Its derivative by the angle, times sin^2 A, is

        h(A) = 3 sin^3 A cos A - (1 + nu) (A - sin A cos A).

    With y = pi - 2 A that is a quarter of 3 sin y (1 + cos y) - 2 (1 + nu) (pi - y - sin y), whose own derivative, (1 + cos y)
    (6 cos y - 3 + 2 (1 + nu)), is positive up to one y and negative from there to pi. It starts below 0 at y = 0 and ends at 0,
    so it has one zero between, and there the stress has its one summit. The interval that is returned holds it: the sign is
    proved at both ends."""
    key = nu, X.BITS
    if key in _deepest:
        return _deepest[key]
    m = 1 + R(nu)

    def h(a):
        s, c = X.sincos(a)
        return 3 * s ** 3 * c - m * (a - s * c), s * s * (9 * c * c - 3 * s * s - 2 * m)
    lo, hi = 1.0, math.pi / 2                                      # floats only find the place
    f = lambda a: 3 * math.sin(a) ** 3 * math.cos(a) - float(m.lo) * (a - math.sin(a) * math.cos(a))
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    a = Q(lo)
    for _ in range(X.BITS.bit_length() + 1):
        v, slope = h(Real(a))
        a = X._down((a - v / slope).lo, X.BITS + 40)
    d = Q(1, 1 << (X.BITS - 20))
    assert h(Real(a - d))[0] > 0 > h(Real(a + d))[0]
    _deepest[key] = Real(a - d, a + d)
    return _deepest[key]


def shear(nu):
    """The greatest shear stress on the axis over p0. At nu = -1 it lies on the surface, where it is 3/4."""
    return Real(Q(3, 4)) if nu == -1 else across(nu, deepest(nu)) / 2


def depth(nu):
    """Where it is, over the radius of the circle."""
    if nu == -1:
        return Real(0)
    s, c = X.sincos(deepest(nu))
    return c / s


def edge(nu):
    """The von Mises stress on the surface at the circle's edge over p0: sigma_r = -sigma_t = (1 - 2 nu) p0 / 3 there, and
    sigma_z = 0 (Popov, Hess & Willert 2019, Eq. 2.32)."""
    third = (1 - 2 * R(nu)) / 3
    r, t = third, -third
    return X.sqrt(((r - t) ** 2 + t ** 2 + r ** 2) / 2)


def worst(nu):
    """The greatest von Mises stress anywhere, over p0: scripts/truth/field.py looks through the whole body for it."""
    inside, rim = 2 * shear(nu), edge(nu)
    return inside if inside > rim else rim


# -- arguments -------------------------------------------------------------------------------------------------------------

METALS = (0.0, 0.25, 0.28, 0.292, 0.3, 0.33, 0.333, 0.346, 0.4997)
ENDS = (0.5, -1.0, step(0.5, -1), step(-1.0, -1), step(-1.0, -1000), -0.9999999, 1e-300, -1e-300, 5e-324, 1e-17, -1e-17, -0.5, 0.25)


@functools.lru_cache(None)
def turn():
    """The two neighbours between which the edge takes over from the axis, near nu = -0.342."""
    def rim(nu):
        return edge(nu) > 2 * shear(nu)
    lo, hi = -0.4, -0.3
    assert rim(lo) and not rim(hi)
    while step(lo, -1) != hi:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if rim(mid) else (lo, mid)
    return lo, hi


def ratio(rng):
    """A Poisson's ratio that a body can have."""
    return rng.choice((rng.uniform(0, 0.5), rng.uniform(0, 0.5), rng.uniform(-1, 0), rng.choice(METALS)))


WRONG = (step(0.5), step(-1.0), 0.7, -1.5, 1e300)


def scales(rng, lo, hi):
    """A number that a function multiplies by something that depends on nu alone, and the nu."""
    for i in range(110):
        yield [signed(rng, near(rng, lo, hi)) if i % 4 else near(rng, lo, hi), ratio(rng)]
    for i in range(60):
        yield [abs(wide(rng)), ratio(rng)]
    for nu in ENDS + turn():
        yield [near(rng, lo, hi), nu]
        yield [odd(rng, 53), nu]
    for i in range(12):                                            # at nu = -1 the shear stress is 3/4 p0, often halfway
        yield [odd(rng, 53), -1.0]
    yield [X.float_of(X.INF - 1), 0.3]
    yield [5e-324, 0.3]
    yield [5e-324, -1.0]
    for nu in WRONG:
        yield [1.0, nu]
    yield from ([0.0, 0.3], [-0.0, 0.3], [-1.0, 0.3], [-1.0, 0.7], [1.0, 0.3])


def known(nu):
    return -1 <= nu <= 0.5


truth("hertz_peak_shear", lambda rng: scales(rng, 1e5, 1e11))(lambda p, nu: [abs(R(p)) * shear(nu) if known(nu) else 0.0])
truth("hertz_peak_shear_depth", lambda rng: scales(rng, 1e-7, 1e-1))(
    lambda a, nu: [R(a) * depth(nu) if a > 0 and known(nu) else 0.0])
truth("hertz_yield_pressure", lambda rng: scales(rng, 1e5, 1e10))(
    lambda y, nu: [R(y) / worst(nu) if y > 0 and known(nu) else 0.0])


def bodies(rng):
    """A relative radius, a contact modulus, a yield strength and a Poisson's ratio."""
    for i in range(130):
        yield [near(rng, 1e-4, 10), near(rng, 1e6, 1e12), near(rng, 1e5, 1e10), ratio(rng)]
    for i in range(60):
        yield [abs(wide(rng, -100, 100)) for _ in range(3)] + [ratio(rng)]
    for i in range(20):
        yield [abs(wide(rng)) for _ in range(3)] + [ratio(rng)]
    for nu in ENDS + turn() + WRONG:
        yield [0.0125, 1.1e11, 250e6, nu]
    yield from ([0.0, 1e11, 250e6, 0.3], [0.01, 0.0, 250e6, 0.3], [0.01, 1e11, 0.0, 0.3], [-0.01, 1e11, 250e6, 0.3],
                [0.01, -1e11, 250e6, 0.3], [0.01, 1e11, -250e6, 0.3], [-0.0, 1e11, 250e6, 0.3], [0.01, 1e11, 250e6, 0.3])


def begins(r, e, y, nu):
    """The force at first yield, for exact numbers: p0^3 = 6 F E*^2 / (pi^3 R^2) with p0 the pressure at first yield."""
    p = y / worst(nu)
    return (X.pi() * p) ** 3 * r ** 2 / (6 * e ** 2)


@truth("hertz_yield_force", bodies)
def _(r, e, y, nu):
    if not (r > 0 and e > 0 and y > 0 and known(nu)):
        return [0.0]
    return [begins(R(r), R(e), R(y), nu)]


def movers(rng):
    for row in bodies(rng):
        yield [abs(wide(rng, -100, 100)) if row[0] > 100 else near(rng, 1e-6, 1e4)] + row
    yield from ([0.0, 0.01, 1e11, 250e6, 0.3], [-1.0, 0.01, 1e11, 250e6, 0.3], [0.5, 0.01, 1e11, 250e6, 0.3])


def energy(f, r, e):
    """What it takes to press two spheres together to the force f: 2/5 of F d, with d = a^2 / R the approach."""
    d = X.power(9 * f ** 2 / (16 * r * e ** 2), THIRD)
    return Q(2, 5) * f * d


@truth("hertz_yield_velocity", movers)
def _(m, r, e, y, nu):
    if not (m > 0 and r > 0 and e > 0 and y > 0 and known(nu)):
        return [0.0]
    m, r, e, y = map(R, (m, r, e, y))
    return [X.sqrt(2 * energy(begins(r, e, y, nu), r, e) / m)]     # m v^2 / 2 is that energy


# -- how far and how long --------------------------------------------------------------------------------------------------

def presses(rng):
    yield from contacts(rng)
    for i in range(40):                                            # 3 F / (4 E*) = q^3 k^2 and R = k give exactly q^2 k
        q, k, e = rng.randrange(1, 1 << 11), rng.randrange(1, 1 << 7), 2.0 ** rng.randrange(-20, 40)
        yield [4 * e * q ** 3 * k ** 2, float(k), 3 * e]


@truth("hertz_approach", presses)
def _(f, r, e):
    if not (r > 0 and e > 0) or f == 0:
        return [0.0]
    d = X.power(9 * R(f) ** 2 / (16 * R(r) * R(e) ** 2), THIRD)
    same = patch(f, r, e) ** 2 / R(r)                              # Popov, Hess & Willert 2019, Eq. 2.29
    assert same.lo <= d.hi and d.lo <= same.hi
    return [d]


@functools.lru_cache(None)
def beta(bits):
    return X.beta(Q(2, 5), Q(1, 2), Q(2, 5))                       # cut elsewhere than for the table in src/xconst.cyr


def lasts(m, v, r, e):
    """The duration of an impact: 4/5 B(2/5, 1/2) d / v, with d the closest approach (Popov, Hess & Willert 2019, Eq. 2.37)."""
    d = X.power(15 * m * v ** 2 / (16 * e * X.sqrt(r)), Q(2, 5))
    return Q(4, 5) * beta(X.BITS) * d / v


@truth("hertz_impact_duration", impacts)
def _(m, v, r, e):
    if not (m > 0 and r > 0 and e > 0):
        return [0.0]
    return [lasts(R(m), abs(R(v)), R(r), R(e)) if v else inf]


# -- cylinders -------------------------------------------------------------------------------------------------------------

def lines(rng):
    """A force, a length, a relative radius and a contact modulus."""
    for i in range(130):
        yield [signed(rng, near(rng, 1e-3, 1e7)), near(rng, 1e-4, 10), near(rng, 1e-4, 10), near(rng, 1e6, 1e12)]
        if i % 2:
            yield [wide(rng), abs(wide(rng)), abs(wide(rng)), abs(wide(rng))]
    good = [1000.0, 0.02, 0.01, 1.1e11]
    for i in range(1, 4):
        for bad in (0.0, -1.0, -0.0):
            yield good[:i] + [bad] + good[i + 1:]
    yield [0.0] + good[1:]
    yield [-0.0] + good[1:]
    yield good


def strip(f, l, r, e):
    """Half the width of the contact, b = sqrt(4 F R / (pi L E*)) (Green 2005, Eq. 16)."""
    return X.sqrt(4 * abs(R(f)) * R(r) / (X.pi() * R(l) * R(e)))


def line_mises(nu, z):
    """The von Mises stress beneath the middle of a strip at the depth z b, over p0, where all three normal stresses are the
    principal ones and the strain along the strip is 0."""
    root = X.sqrt(1 + z * z)
    down, across = -1 / root, -((1 + 2 * z * z) / root - 2 * z)
    along = nu * (down + across)
    return X.sqrt(((down - across) ** 2 + (across - along) ** 2 + (along - down) ** 2) / 2)


def touching(law):
    return lambda f, l, r, e: [law(f, l, r, e) if f and l > 0 and r > 0 and e > 0 else 0.0]


truth("hertz_line_half_width", lines)(touching(strip))
truth("hertz_line_peak_pressure", lines)(touching(lambda f, l, r, e: 2 * abs(R(f)) / (X.pi() * R(l) * strip(f, l, r, e))))


@truth("hertz_impact_radius", impacts)
def _(m, v, r, e):
    if not (m > 0 and r > 0 and e > 0) or v == 0:
        return [0.0]
    a = X.power(15 * R(m) * R(v) ** 2 * R(r) ** 2 / (16 * R(e)), FIFTH)
    # the patch of the greatest force, a^3 = 3 F R / (4 E*)
    force = X.power(Q(125, 36) * R(e) ** 2 * R(r) * R(m) ** 3 * R(v) ** 6, FIFTH)
    same = X.power(3 * force * R(r) / (4 * R(e)), THIRD)
    assert same.lo <= a.hi and a.lo <= same.hi
    return [a]


nans()


# -- what the sources print ------------------------------------------------------------------------------------------------

def close(x, text, within):
    assert abs(X.Real.of(x) - D(text)) <= D(within), (x, text)


def check():
    law = LAWS
    for i in range(0, 11):                                         # Green 2005, Eqs. 10 and 11, his fits for 0 <= nu <= 1/2
        nu = i / 20
        fit = R(nu)
        close(depth(nu) - D("0.33136") * fit, "0.38167", "0.0006")
        close(1 / worst(nu) - D("0.87825") * fit - D("0.54373") * fit * fit, "1.30075", "0.0015")
        assert edge(nu) < 2 * shear(nu)                            # beneath the surface first
    close(depth(0.3), "0.48", "0.005")                             # Shigley 3-19: about 0.48 a for nu = 0.3
    close(shear(0.3), "0.310", "0.0005")
    # Popov, Hess & Willert 2019, Eq. 2.37: the impact lasts 2.94 d / v.
    printed([Q(4, 5) * beta(X.BITS)], "2.94")
    # Green 2005, Table 1: cylinders of 1 m and 1 m, E = 200 GPa, nu = 0.32, under the load of his Eq. 24, have b =
    # 0.013967 m and p0 = 1.556062 GPa: b = 2 p0 R / E*.
    e = 200 * 10 ** 9 / (2 * (1 - D("0.32") ** 2))
    r, b = Real(Q(1, 2)), D("0.013967")
    load = X.pi() * b * b * e / (4 * r)
    p = 2 * load / (X.pi() * b)
    close(p / 10 ** 9, "1.556062", "0.0001")
    f, l, r, e = (X.float_of(X.nearest(x)) for x in (load, Real(1), r, e))
    close(law["hertz_line_half_width"](f, l, r, e)[0], "0.013967", "0.0000001")
    close(law["hertz_line_peak_pressure"](f, l, r, e)[0] / 10 ** 9, "1.556062", "0.0001")
    # What src/bridge.cyr says of where a strip yields by von Mises, in plane strain (Green 2005, Eqs. 17 to 19).
    for nu, z, y, within in (("0.3", "0.70", "1.79", "0.005"), ("0.193", "0", "1.6287", "0.0001"), ("0.195", "0.58", "1.635", "0.001")):
        deepest_z, least = min(((Q(i, 100), 1 / line_mises(D(nu), Q(i, 100))) for i in range(0, 120)), key=lambda x: x[1].lo)
        assert abs(deepest_z - Q(z)) <= Q(1, 100), (nu, deepest_z)
        close(least, y, within)
    # Shigley, tutorial 3-19, example T3.19.1: 800 lbf on a 2 in wide wheel of 6 in of cast iron on a steel rail, in inches
    # and pounds: b = 1.214e-2 in, and 20 980 psi, worked out from that rounded b.
    e = 1 / ((1 - D("0.211") ** 2) / D("14.5e6") + (1 - D("0.292") ** 2) / D("30e6"))
    row = 800.0, 2.0, 3.0, X.float_of(X.nearest(e))
    printed([law["hertz_line_half_width"](*row)[0] * 100], "1.214")
    printed([Real(800) * 2 / (X.pi() * 2 * D("1.214e-2")) / 1000], "20.98")
    close(law["hertz_line_peak_pressure"](*row)[0], "20980", "10")
    # What src/bridge.cyr says of four of src/material.cyr's metals: a ball of 1 cm on a flat of its own metal, in mm/s.
    for young, nu, strength, density, text, within in (
            (200e9, 0.3, 250e6, 7850, "4.8", "0.1"), (117e9, 0.346, 69e6, 8910, "0.5", "0.05"),
            (68.9e9, 0.33, 276e6, 2700, "90", "2"), (113.8e9, 0.31, 880e6, 4430, "460", "5")):
        r, y = Real(Q(1, 100)), R(strength)
        e, m = R(young) / (1 - R(nu) ** 2) / 2, Q(4, 3) * X.pi() * r ** 3 * density
        flat = X.sqrt(2 * energy(begins(r, e, y, nu), r, e) / m)
        pair = X.sqrt(4 * energy(begins(r / 2, e, y, nu), r / 2, e) / m)
        close(flat * 1000, text, within)
        close(pair / flat, "0.5", "1e-40")


X.prove(check)
