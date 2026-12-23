"""solids.py - elastic, stress, strain, yield and beam: the formulas of their documentation over exact numbers."""
from base import *
import roots

SPECIAL = (0.0, 0.5, -1.0, 1.0, 0.25, -0.5, 0.3, 1e-300, 5e-324)


def moduli(n):
    """Pairs (a modulus, a Poisson's ratio): everyday ones, ones next to the limits, and any numbers at all."""
    def rows(rng):
        for i in range(n):
            e = near(rng, 1e5, 1e12)
            yield [e, rng.uniform(-0.99, 0.499)]
            yield [e, step(rng.choice((0.5, -1.0, 1.0, -0.5)), rng.randrange(-40, 40))]
            yield [wide(rng), wide(rng, -40, 40)]
        for nu in SPECIAL:
            yield [200e9, nu]
        yield [0.0, 0.3]
    return rows


def pairs(n, *extra):
    def rows(rng):
        for i in range(n):
            yield [near(rng, 1e6, 1e12), near(rng, 1e6, 1e12)]
            yield [wide(rng), wide(rng)]
            yield [short(rng), short(rng)]
            a = near(rng, 1e6, 1e12)
            yield [a, -3 * a]                             # next to 3K + G = 0
        yield from (list(e) for e in extra)
        yield [1.0, 0.0]
        yield [0.0, 1.0]
        yield [0.0, 0.0]
    return rows


def ratio(n, d):
    return [n / d if d.sign() else 0.0]


@truth("hookes_law", pairs(40))
def _(e, x): return [R(e) * R(x)]


@truth("bulk_modulus", moduli(60))
def _(e, v): return ratio(R(e), 3 * (1 - 2 * R(v)))


@truth("shear_modulus", moduli(60))
def _(e, v): return ratio(R(e), 2 * (1 + R(v)))


@truth("lame_lambda", moduli(60))
def _(e, v): return ratio(R(e) * R(v), (1 + R(v)) * (1 - 2 * R(v)))


@truth("strain_from_stress", pairs(40, (1e-13, 5.0), (1e-300, 1e-300)))
def _(e, s): return ratio(R(s), R(e))


@truth("youngs_from_shear", moduli(60))
def _(g, v): return [2 * R(g) * (1 + R(v))]


@truth("youngs_from_bulk_shear", pairs(60))
def _(k, g): return ratio(9 * R(k) * R(g), 3 * R(k) + R(g))


@truth("poisson_from_bulk_shear", pairs(60))
def _(k, g): return ratio(3 * R(k) - 2 * R(g), 2 * (3 * R(k) + R(g)))


@truth("plane_stress_modulus", moduli(60))
def _(e, v): return ratio(R(e), 1 - R(v) ** 2)


@truth("plane_strain_modulus", moduli(60))
def _(e, v): return ratio(R(e) * (1 - R(v)), (1 + R(v)) * (1 - 2 * R(v)))


CASES.append(("p_wave_modulus", CASES[-1][1], moduli(20)))


def same_shear(rng):
    yield from pairs(50)(rng)
    for i in range(50):
        g = near(rng, 1e9, 1e11)
        yield [step(2 * g, rng.randrange(-30, 30)), g]


@truth("poisson_from_youngs_shear", same_shear)
def _(e, g): return ratio(R(e) - 2 * R(g), 2 * R(g))


# -- stress ------------------------------------------------------------------------------------------------------------

def tensors(n, after=lambda rng, s: []):
    def rows(rng):
        def give(*s):
            return [float(x) for x in s] + after(rng, s)
        for i in range(n):
            f = lambda lo=1e3, hi=1e9: signed(rng, near(rng, lo, hi))
            a, b, c = f(), f(), f()
            yield give(a, b, c, f(), f(), f())
            yield give(a, b, 0, f(), 0, 0)                         # plane stress
            yield give(a, 0, 0, 0, 0, 0)
            yield give(0, 0, 0, a, 0, 0)
            yield give(a, a, a, 0, 0, 0)
            yield give(a, a, step(a, rng.randrange(-9, 9)), 0, 0, 0)     # a tiny difference of large stresses
            yield give(1e8, step(1e8, rng.randrange(-9, 9)), 1e8, f(1e-9, 1e-5), 0, f(1e-9, 1e-5))
            yield give(a, a, b, 0, 0, 0)
            yield give(*[short(rng) for _ in range(6)])
            yield give(*[wide(rng, -40, 40) for _ in range(6)])
            yield give(*[wide(rng, -20, 20) * 1e-150 for _ in range(6)])
            r = [f() for _ in range(3)]                            # rank one: two principal stresses near 0
            yield give(r[0] * r[0], r[1] * r[1], r[2] * r[2], r[0] * r[1], r[1] * r[2], r[0] * r[2])
        yield give(0, 0, 0, 0, 0, 0)
        yield give(250e6, 0, 0, 0, 0, 0)
        yield give(2, 2, 2, 1, 1, 1)                               # eigenvalues 4, 1, 1
        yield give(1, 5e-324, 0, 0, 0, 0)
        yield give(1e9, 0, 0, 1e-170, 0, 0)                        # a principal stress that underflows, below 0
        yield give(-1e9, 0, 0, 1e-170, 0, 0)
        yield give(0, 0, 0, -0.0, -0.0, -0.0)
        yield give(-0.0, -0.0, -0.0, 1, -0.0, 0)
        yield give(0, 0, 0, 1e-20, 2e-20, 3e-20)
    return rows


def dev(a, b, c):
    m = (R(a) + R(b) + R(c)) / 3
    return R(a) - m, R(b) - m, R(c) - m


def j2(s):
    a, b, c = dev(*s[:3])
    return (a * a + b * b + c * c) / 2 + R(s[3]) ** 2 + R(s[4]) ** 2 + R(s[5]) ** 2


def i1(s): return R(s[0]) + R(s[1]) + R(s[2])


@truth("stress_hydrostatic", tensors(20))
def _(*s): return [i1(s) / 3]


# the last: above the middle of two numbers, by a bit far below
@truth("stress_i1", lambda rng: [*tensors(20)(rng), [1.0, 2.0 ** -53, 2.0 ** -300, 0.0, 0.0, 0.0]])
def _(*s): return [i1(s)]


@truth("stress_i2", tensors(30))
def _(*s):
    x, y, z, a, b, c = map(R, s)
    return [x * y + y * z + z * x - a * a - b * b - c * c]


@truth("stress_i3", tensors(30))
def _(*s):
    x, y, z, a, b, c = map(R, s)
    return [x * (y * z - b * b) - a * (a * z - b * c) + c * (a * b - y * c)]


@truth("stress_j2", tensors(30))
def _(*s): return [j2(s)]


@truth("stress_von_mises", tensors(40))
def _(*s): return [X.sqrt(3 * j2(s))]


@truth("stress_octahedral_shear", tensors(30))
def _(*s): return [X.sqrt(Q(2, 3) * j2(s))]


@truth("stress_deviatoric", tensors(20))
def _(*s): return list(dev(*s[:3])) + [R(x) for x in s[3:]]


@truth("stress_principal_stresses", tensors(30))
def _(*s): return roots.eigen(*s)


@truth("stress_max_shear", tensors(30))
def _(*s): return [roots.spread(s) / 2]


def second(rng, s):
    return [signed(rng, near(rng, 1e-3, 1e9)) if rng.random() < 0.9 else 0.0 for _ in range(6)]


@truth("stress_add", tensors(5, second))
def _(*s): return [R(s[i]) + R(s[i + 6]) for i in range(6)]


@truth("stress_sub", tensors(5, second))
def _(*s): return [R(s[i]) - R(s[i + 6]) for i in range(6)]


@truth("stress_scale", tensors(5, lambda rng, s: [short(rng)]))
def _(*s): return [R(s[i]) * R(s[6]) for i in range(6)]


# -- yield -------------------------------------------------------------------------------------------------------------

def strength(rng, s):
    """A yield strength: far from the stress, or within a few units of its von Mises or Tresca value, or exactly there;
    now and then a NaN or an infinity."""
    if rng.random() < 0.05:
        return [rng.choice((math.nan, inf, -inf))]
    k = rng.randrange(6)
    if k == 0:
        return [near(rng, 1e6, 1e10)]
    if k == 1:
        return [rng.choice((0.0, -5.0))]
    big = X.sqrt(3 * j2(s))
    if k >= 4:
        try:
            big = roots.spread(s)
        except X.Unsure:
            pass
    return [step(X.float_of(X.round_q(big.lo)), rng.randrange(-1, 2))]


@truth("von_mises_check", tensors(40, strength))
def _(*s): return [s[6] <= 0 or abs(s[6]) < inf and 3 * j2(s) >= R(s[6]) ** 2]


@truth("tresca_check", tensors(40, strength))
def _(*s): return [s[6] <= 0 or abs(s[6]) < inf and roots.spread(s[:6]) >= R(s[6])]


def factor(s, stress):
    """No shear at all is safe; an infinite strength keeps its sign."""
    if j2(s).sign() == 0:
        return [inf]
    return [s[6] if abs(s[6]) == inf else R(s[6]) / stress]


@truth("safety_factor", tensors(30, strength))
def _(*s): return factor(s, X.sqrt(3 * j2(s)))


@truth("safety_factor_tresca", tensors(30, strength))
def _(*s): return factor(s, roots.spread(s[:6]) if j2(s).sign() else 0)


def cone(rng, s):
    a = rng.uniform(0, 0.5)
    k = float(X.sqrt(j2(s)).lo) + a * sum(s[:3])
    return [a, step(k, rng.randrange(-3, 4)) if math.isfinite(k) and k else 1.0]


@truth("drucker_prager_check", tensors(30, cone))
def _(*s): return [X.sqrt(j2(s)) + R(s[6]) * i1(s) >= R(s[7])]


def soils(rng):
    for i in range(60):
        yield [rng.uniform(-1.5, 1.5), near(rng, 1e2, 1e6)]
    for x in ((0.0, 1e4), (math.pi / 6, 5e4), (math.pi / 2, 1e4), (0.3, 0.0), (1e-200, 1.0), (1e10, 1.0),
              (2.5e12, 1.0), (3e12, 1.0), (3000000000001.0, 1.0), (3000000000002.0, 1.0)):
        yield list(x)


@truth("drucker_prager_from_mohr_coulomb", soils)
def _(phi, c):
    s, co = X.sincos(R(phi))
    d = X.sqrt(3) * (3 - s)
    return [2 * s / d, 6 * R(c) * co / d]


# -- strain ------------------------------------------------------------------------------------------------------------

@truth("strain_volumetric", tensors(10))
def _(*s): return [i1(s)]


@truth("strain_deviatoric", tensors(10))
def _(*s): return list(dev(*s[:3])) + [R(x) for x in s[3:]]


@truth("strain_effective", tensors(30))
def _(*s):
    a, b, c = dev(*s[:3])
    x, y, z = map(R, s[3:])
    return [X.sqrt(Q(2, 3) * (a * a + b * b + c * c + (x * x + y * y + z * z) / 2))]


def lengths(rng):
    for i in range(60):
        a = near(rng, 1e-6, 1e3)
        yield [a, a * rng.uniform(0.3, 3)]
        yield [a, step(a, rng.randrange(-50, 50))]
        yield [a, a * (1 + near(rng, 1e-15, 1e-2))]
        yield [abs(wide(rng)), abs(wide(rng))]
    for x in ((3.0, 3.0), (0.1, 0.1), (5e-324, 5e-324), (1.7976931348623157e308,) * 2, (1.0, 1.0), (100.0, 100.1), (1e-13, 2e-13), (5e-324, 1.7976931348623157e308), (0.0, 1.0), (-1.0, 2.0), (2.0, -1.0), (1.0, 2.0)):
        yield list(x)


@truth("engineering_strain", lengths)
def _(a, b): return ratio(R(b) - R(a), R(a))


@truth("true_strain", lengths)
def _(a, b): return [X.ln(R(b) / R(a)) if a > 0 and b > 0 else 0.0]


# -- beam --------------------------------------------------------------------------------------------------------------

def spans(k):
    def rows(rng):
        for i in range(25):
            yield [near(rng, 1e-3, 1e6), near(rng, 1e-2, 1e2), near(rng, 1e9, 1e12), near(rng, 1e-12, 1e-3)][:k]
            yield [wide(rng, -60, 60) for _ in range(k)]
            yield [abs(short(rng)) + 1 for _ in range(k)]
            yield [abs(wide(rng, -500, 500)) for _ in range(k)]
        yield [1.0] * k
        yield [1.0] * (k - 1) + [0.0]
        yield [0.0] + [2.0] * (k - 1)
    return rows


for name, c, k, n in (("cantilever_deflection", 1, 3, 3), ("cantilever_deflection_udl", 1, 4, 8), ("simply_supported_deflection", 1, 3, 48),
                      ("simply_supported_deflection_udl", 5, 4, 384), ("fixed_fixed_deflection", 1, 3, 192)):
    truth(name, spans(4))(lambda f, l, e, i, c=c, k=k, n=n: ratio(c * R(f) * R(l) ** k, n * R(e) * R(i)))

truth("bending_stress", spans(3))(lambda m, y, i: ratio(R(m) * R(y), R(i)))
truth("torsional_stress", spans(3))(lambda t, r, j: ratio(R(t) * R(r), R(j)))
truth("shear_stress_beam", spans(4))(lambda v, q, i, b: ratio(R(v) * R(q), R(i) * R(b)))
truth("angle_of_twist", spans(4))(lambda t, l, g, j: ratio(R(t) * R(l), R(g) * R(j)))
truth("euler_buckling_load", spans(3))(lambda e, i, l: ratio(X.pi() ** 2 * R(e) * R(i), R(l) ** 2))
truth("moment_of_inertia_rect", spans(2))(lambda b, h: [R(b) * R(h) ** 3 / 12])
truth("moment_of_inertia_circle", spans(1))(lambda r: [X.pi() * R(r) ** 4 / 4])
truth("moment_of_inertia_hollow_circle", spans(2))(lambda r, q: [X.pi() / 4 * (R(r) ** 4 - R(q) ** 4)])
truth("moment_of_inertia_hollow_rect", spans(4))(lambda b, h, c, g: [(R(b) * R(h) ** 3 - R(c) * R(g) ** 3) / 12])
truth("polar_moment_circle", spans(1))(lambda r: [X.pi() * R(r) ** 4 / 2])
truth("polar_moment_hollow_circle", spans(2))(lambda r, q: [X.pi() / 2 * (R(r) ** 4 - R(q) ** 4)])
truth("section_modulus_rect", spans(2))(lambda b, h: [R(b) * R(h) ** 2 / 6])
truth("section_modulus_circle", spans(1))(lambda r: [X.pi() * R(r) ** 3 / 4])

nans(used={x: (0, 1, 2) for x in ("stress_hydrostatic", "stress_i1", "strain_volumetric")})
