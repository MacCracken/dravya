"""laminates.py - composite: the formulas of its documentation over exact numbers.

A laminate's sums are taken over groups of plies with the same material and the same angle but for its sign, so that what
cancels by symmetry is exactly 0 here too; an interval alone could not say so. The loads are solved for by Gauss's
elimination on Reals."""
from base import *

Z = Real(0)
PI = math.pi
T300 = [138e9, 11e9, 5.5e9, 0.28, 1500e6, 900e6, 27e6, 200e6, 80e6]
GLASS = [39e9, 8.6e9, 3.8e9, 0.28, 1080e6, 620e6, 39e6, 128e6, 89e6]


@truth("lamina_presets", lambda rng: ([k] for k in range(2)))
def _(k):
    return [D(x) for x in ("138e9 11e9 5.5e9 0.28 1500e6 900e6 27e6 200e6 80e6", "39e9 8.6e9 3.8e9 0.28 1080e6 620e6 39e6 128e6 89e6")[k].split()]


def ply_kinds(rng):
    k = rng.randrange(6)
    if k < 2:
        return list((T300, GLASS)[k])
    if k == 2:                                                     # isotropic: G = E / (2 (1 + nu)), rounded
        e = near(rng, 1e9, 1e12)
        v = rng.uniform(0, 0.45)
        return [e, e, e / (2 * (1 + v)), v] + T300[4:]
    e1 = near(rng, 1e10, 3e11)
    return [e1, near(rng, 1e9, e1), near(rng, 1e8, 1e10), rng.uniform(0, 0.4)] + [near(rng, 1e7, 3e9) for _ in range(5)]


ODD = ([0.0, 0.0, 0.0, 0.3], [0.0, 10e9, 1e9, 0.3], [100e9, 0.0, 0.0, 0.3], [100e9, 0.0, 1e9, 0.3], [-1.0, 1e9, 1e9, 0.3], [1e9, 1e9, -1.0, 0.3],
       [1e9, 1e9, 1e9, 1.0], [1e9, 1e9, 1e9, 1.5], [1e9, 4e9, 1e9, 0.5], [1e9, 4e9, 1e9, 0.4999999999999999], [1e-13, 1e-14, 1e-14, 0.3])


NO = [math.nan] * 4


def not_known(l): return any(x != x for x in l[:3]) or l[3] != l[3] and l[0] != 0


def q_of(l):
    """Q11, Q12, Q22 and Q66; of a ply whose constants are not all known, nothing is."""
    e1, e2, g, v = l[:4]
    if not_known(l):
        return NO
    if min(e1, e2, g) < 0:
        return [Z] * 4
    if e1 == 0:
        return [Z, Z, R(e2), R(g)]
    d = R(e1) - R(v) ** 2 * R(e2)
    if d <= 0:
        return [Z] * 4
    return [R(e1) ** 2 / d, R(v) * R(e1) * R(e2) / d, R(e1) * R(e2) / d, R(g)]


def laminas(*angle):
    def rows(rng):
        for i in range(60):
            yield ply_kinds(rng) + [f(rng) for f in angle]
        for o in ODD:
            yield o + T300[4:] + [f(rng) for f in angle]
        for o in (T300, ODD[0], ODD[4], ODD[7]):                   # a NaN, beside a constant that no ply has as well
            for k in range(4):
                yield o[:k] + [math.nan] + o[k + 1:4] + T300[4:] + [f(rng) for f in angle]
        if angle:
            yield T300 + [math.nan]
            yield ODD[7] + T300[4:] + [math.nan]
    return rows


@truth("lamina_nu21", laminas())
def _(e1, e2, g, v, *_): return [R(v) * R(e2) / R(e1) if e1 else 0.0]


@truth("lamina_stiffness_matrix", laminas())
def _(*l):
    a, b, c, g = q_of(l)
    return [a, b, Z, b, c, Z, Z, Z, g]


ANGLES = [0.0, math.pi / 4, -math.pi / 4, math.pi / 2, math.pi / 3, -math.pi / 6, 1e-9, math.pi]


def angle(rng): return rng.choice(ANGLES + [rng.uniform(-4, 4)] * 6)


def bar(q, t):
    """Qbar 11, 12, 22, 16, 26, 66."""
    if q is NO or t != t:
        return [math.nan] * 6
    a, b, d, g = q
    s, c = X.sincos(R(t))
    if a.sign() == 0 and b.sign() == 0 and d.sign() == 0 and g.sign() == 0:
        return [Z] * 6
    k = c * s
    return [a * c ** 4 + 2 * (b + 2 * g) * k * k + d * s ** 4, (a + d - 4 * g) * k * k + b * (c ** 4 + s ** 4),
            a * s ** 4 + 2 * (b + 2 * g) * k * k + d * c ** 4, k * ((a - b - 2 * g) * c * c - (d - b - 2 * g) * s * s),
            k * ((a - b - 2 * g) * s * s - (d - b - 2 * g) * c * c), (a + d - 2 * b - 2 * g) * k * k + g * (c ** 4 + s ** 4)]


FULL = (0, 1, 3, 1, 2, 4, 3, 4, 5)


@truth("lamina_transformed_stiffness", laminas(angle))
def _(*l):
    b = bar(q_of(l), l[9])
    return [b[i] for i in FULL]


# -- laminates: rows of plies, eleven numbers each ---------------------------------------------------------------------

def layup(rng, few=False):
    kind = ply_kinds(rng)
    t = rng.choice((0.125e-3, 0.25e-3, near(rng, 1e-6, 1e-2), 1e-6))
    n = rng.randrange(1, 4)
    k = rng.randrange(6)
    if k == 0:
        half = [kind + [angle(rng), t] for _ in range(n)]
        plies = half + half[::-1]                                  # symmetric: B = 0
    elif k == 1:
        a = rng.uniform(0.1, 1.4)
        plies = [kind + [x, t] for x in (a, -a, -a, a)]            # balanced as well: A16 = A26 = 0
    elif k == 2:
        plies = [kind + [0.0, t] for _ in range(n)]
    elif k == 3:
        plies = [kind + [x, t] for x in (0.0, math.pi / 2)]
    else:
        plies = [ply_kinds(rng) + [angle(rng), near(rng, 1e-5, 1e-3)] for _ in range(n)]
    return [x for p in plies for x in p]


def layups(rng):
    for i in range(80):
        yield layup(rng)
    yield []
    yield T300 + [0.0, 0.0]
    for o in ODD[:4]:
        yield o + T300[4:] + [0.0, 1e-3] + T300 + [0.5, 1e-3]
    for k in (0, 1, 2, 3, 9, 10):
        yield T300 + [0.5, 1e-3] + (T300 + [0.0, 1e-3])[:k] + [math.nan] + (T300 + [0.0, 1e-3])[k + 1:]


def split(r): return [tuple(r[i:i + 11]) for i in range(0, len(r), 11)]


def lost(plies):
    """Whether the stiffness of some ply, its angle or its thickness is not known."""
    return any(not_known(p) or p[9] != p[9] or p[10] != p[10] for p in plies)


def abd_of(plies):
    if lost(plies):
        return [[math.nan] * 6 for _ in range(3)]
    groups = {}
    z = -sum((R(p[10]) for p in plies), Z) / 2
    for p in plies:
        t = R(p[10])
        m = z + t / 2
        z = z + t
        g = groups.setdefault((p[:9], abs(p[9])), [[Z] * 3, [Z] * 3])
        w = [t, t * m, t * (m * m + t * t / 12)]
        sg = -1 if p[9] < 0 else 1
        for i in range(3):
            g[0][i] = g[0][i] + w[i]                               # 11, 12, 22, 66 are even in the angle
            g[1][i] = g[1][i] + sg * w[i]                          # 16 and 26 are odd
    out = [[Z] * 6 for _ in range(3)]
    for (l, a), (even, odd) in groups.items():
        b = bar(q_of(l), a)
        for i in range(3):
            for j in range(6):
                k = (odd if j in (3, 4) else even)[i]
                if k.sign() and not (b[j].exact() and b[j].sign() == 0):
                    out[i][j] = out[i][j] + k * b[j]
    return out


@truth("abd_matrix", layups)
def _(*r): return [m[i] for m in abd_of(split(r)) for i in FULL]


def matrices(rng):
    """Twenty-seven numbers: A, B and D as abd_matrix gives them, and any others."""
    f = lambda v: X.float_of(X.nearest(v))
    for i in range(50):
        yield [f(m[i]) for m in abd_of(split(layup(rng))) for i in FULL]
    for i in range(20):
        yield [short(rng) for _ in range(27)]
    for i in range(6):
        yield [wide(rng, -300, 300) for _ in range(27)]
    one = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
    yield one + [0.0] * 9 + one
    yield one + one + one                                          # [I I; I I]
    yield one + [0.0] * 9 + [0.0] * 9
    yield [0.0] * 9 + one + [0.0] * 9
    yield one + [0.0] * 9 + [1e-200 * x for x in one]
    yield [0.0] * 27


def eliminate(m, rhs):
    """x with m x = rhs, or None; m is a list of rows of Reals."""
    n = len(m)
    m = [row + r for row, r in zip([list(r) for r in m], rhs)]
    for c in range(n):
        nz = [r for r in range(c, n) if not (m[r][c].exact() and m[r][c].lo == 0)]
        if not nz:
            return None
        p = max(nz, key=lambda r: abs(m[r][c].lo))
        if m[p][c].sign() == 0:
            return None
        m[c], m[p] = m[p], m[c]
        for r in range(n):
            if r != c and not (m[r][c].exact() and m[r][c].lo == 0):
                f = m[r][c] / m[c][c]
                m[r] = [Z if k == c else x if (y.exact() and y.lo == 0) else x - f * y for k, (x, y) in enumerate(zip(m[r], m[c]))]
    return [[x / m[r][r] for x in m[r][n:]] for r in range(n)]


@truth("abd_inverse", matrices)
def _(*v):
    a, b, d = (list(map(R, v[i:i + 9])) for i in (0, 9, 18))
    m = [a[3 * i:3 * i + 3] + b[3 * i:3 * i + 3] for i in range(3)] + [b[3 * i:3 * i + 3] + d[3 * i:3 * i + 3] for i in range(3)]
    x = eliminate(m, [[Real(int(i == j)) for j in range(6)] for i in range(6)])
    if x is None:
        return [0]
    return [1] + [x[i][j] for i in range(3) for j in range(3)] + [x[i][j + 3] for i in range(3) for j in range(3)] + [x[i + 3][j + 3] for i in range(3) for j in range(3)]


def loose(plies):
    """Whether some strain meets no resistance. A strain has three components, here (ex + ey) / 2, (ex - ey) / 2 and gxy / 2.
    A ply at the angle t resists one combination of them along its fibers, (1, cos 2t, sin 2t), one across them,
    (1, -cos 2t, -sin 2t), and one in shear, (0, -sin 2t, cos 2t), the same at every height. The first two kinds are points of
    one circle, no two of which fall together unless kind and angle are the same, for no rational number but 0 is a multiple of
    pi / 4; and any three points of a circle are independent. Shears alone never hold more than two components. One such
    point and two shears hold all three; two points and one shear do, unless the shear is along their chord: the points are
    of one kind, and the shear's angle is midway between theirs."""
    held, shears = set(), set()
    for p in plies:
        if p[10]:
            a, _, d, g = q_of(p)
            held |= {(kind, p[9]) for kind, x in enumerate((a, d)) if x.sign()}
            shears |= {p[9]} if g.sign() else set()
    if len(held) == 2 and len(shears) == 1:
        (k, a), (m, b) = held
        return k == m and Q(a) + Q(b) == 2 * Q(*shears)
    return len(held) < 3 and (not held or len(shears) < 2)


def plane(plies, load):
    if loose(plies):
        return None
    abd = abd_of(plies)
    m = [[abd[i // 3 + j // 3][FULL[3 * (i % 3) + j % 3]] for j in range(6)] for i in range(6)]
    if any(all(x.exact() and x.lo == 0 for x in row) for row in m):
        return None
    x = eliminate(m, [[R(v)] for v in load])
    return x and [v[0] for v in x]


def faces(plies, x):
    """Per ply its stresses at the bottom and the top, in its own directions."""
    z = -sum((R(p[10]) for p in plies), Z) / 2
    out = []
    for p in plies:
        top = z + R(p[10])
        a, b, d, g = q_of(p)
        s, c = X.sincos(R(p[9]))
        both = []
        for h in (z, top):
            ex, ey, gm = (x[i] + h * x[i + 3] if h.sign() else x[i] for i in range(3))
            e1 = c * c * ex + s * s * ey + c * s * gm
            e2 = s * s * ex + c * c * ey - c * s * gm
            both.append((a * e1 + b * e2, b * e1 + d * e2, g * (2 * c * s * (ey - ex) + (c * c - s * s) * gm)))
        out.append(both)
        z = top
    return out


EVERY = [k * math.pi / 12 for k in range(-6, 7)]                    # every 15 degrees


def loaded(rng):
    """Six loads, then the plies."""
    for i in range(80):
        r = layup(rng)
        load = [signed(rng, near(rng, 1e2, 1e6)) for _ in range(3)] + [signed(rng, near(rng, 1e-2, 1e2)) for _ in range(3)]
        yield load + r
    for i in range(10):
        n = rng.randrange(1, 4)
        yield [1e5, 0.0, 0.0, 0.0, 0.0, 0.0] + (ply_kinds(rng) + [0.0, 0.25e-3]) * n                 # one direction: one stress
    for i in range(60):                                            # plies of which only fibers are left, or little more
        few = [rng.choice(([138e9, 0.0, 0.0, 0.28],) * 5 + ([138e9, 0.0, 5e9, 0.28], [0.0, 11e9, 0.0, 0.0], [0.0, 11e9, 5e9, 0.0])) for _ in range(rng.randrange(2, 5))]
        yield [1e5, 3e4, -2e4, 0.0, 0.0, 0.0] + [x for l in few for x in l + T300[4:] + [rng.choice(EVERY), 0.25e-3]]
    yield ([1e5, 1e5, -3e4, 1e5, 0.0, 1e5, 138e9, 0.0, 0.0, 0.28] + T300[4:] + [-PI / 4, 1e60, 0.0, 11e9, 0.0, 0.0] + T300[4:]
           + [-PI / 6, 1e54, 0.0, 0.0, 5e9, 0.0] + T300[4:] + [PI / 2, 4e56])         # rows of the matrix with nothing in common
    yield [0.0, 1e5, -3e4, 1e5, 0.0, 0.0, 0.0, 11e9, 5e9, 0.0] + T300[4:] + [-PI / 2, 1e58, 138e9, 0.0, 0.0, 0.28] + T300[4:] + [2.0 ** -31, 1e54]
    for k in (0, 1, 2, 3, 9, 10):                                  # a NaN in a ply, and all the loads
        yield [1e5] * 6 + T300 + [0.5, 1e-3] + (T300 + [0.0, 1e-3])[:k] + [math.nan] + (T300 + [0.0, 1e-3])[k + 1:]
    bare = [138e9, 0.0, 0.0, 0.28] + T300[4:] + [0.0, 1e-3]
    for k in (0, 1, 2, 3, 9):                                      # a NaN in a ply without a thickness, beside bare fibers and by itself
        for r in (bare, []):
            yield [1e5, 3e4, -2e4, 0.0, 0.0, 0.0] + r + (T300 + [0.3, 0.0])[:k] + [math.nan] + (T300 + [0.3, 0.0])[k + 1:]
    yield [math.nan] * 6 + (T300 + [0.3, 1e-3]) * 2
    yield [math.nan] * 6 + [1e11, 0.0, 0.0, 0.3] + T300[4:] + [0.0, 1e-3]
    yield [1e5] * 6
    yield [1e5] * 6 + [1e11, 0.0, 0.0, 0.3] + T300[4:] + [0.0, 1e-3]
    yield [1e5] * 6 + (T300 + [0.3, 1e-9]) * 2                                                        # very thin
    yield [2.0 ** 53, 0.0, 0.0, 0.5, 0.0, 0.0] + T300[:3] + [0.0] + T300[4:] + [0.0, 1.0]              # 2^53 + 3 on top: a tie
    only = lambda k, *at: [x for a in at for x in [138e9 * (k == 0), 11e9 * (k == 1), 5e9 * (k == 2), 0.0] + T300[4:] + [a, 0.25e-3]]
    for r in (only(2, 0.0, 0.3, 0.5), only(0, 0.25, -0.25) + only(2, 0.0), only(0, 0.0, PI / 2) + only(2, PI / 4), only(1, PI / 4, -PI / 4) + only(2, 0.0),
              only(0, 0.25, -0.25) + only(2, 0.1), only(0, 0.25) + only(1, -0.25) + only(2, 0.0), only(0, 0.25) + only(2, 0.0, 0.1)):
        yield [1e5, 3e4, -2e4, 0.0, 0.0, 0.0] + r                  # three combinations that are dependent, and three that are not
        yield [math.nan] * 6 + r
    yield [1e5, 3e4, -2e4, 0.0, 0.0, 0.0] + only(0, PI / 4, PI / 2) + T300 + [0.0, 0.0]                     # a sound ply without a thickness
    yield ([1e5, 3e4, -2e4, 0.0, 0.0, 0.0, 138e9, 0.0, 0.0, 0.0] + T300[4:] + [0.0, 2.0 ** -41, 0.0, 0.0, 5e9, 0.0] + T300[4:] + [PI / 4, 1.0]
           + [138e9, 0.0, 0.0, 0.0] + T300[4:] + [PI / 2, 2.0 ** -43])         # singular, though an elimination has something left
    for a, n in ((1.5 * 2.0 ** -18, 1), (1.5 * 2.0 ** -57, 1), (2.0 ** -52, 1), (1.5 * 2.0 ** -30, 16), (0.75, 1)):               # bare fibers next to each other
        yield [3.0, 1.0, 2.0, 0.5, 0.25, 0.75] + [x for k, t in ((n, 0.125), (0, 0.25), (-n, 0.125)) for x in [142e9, 0.0, 0.0, 0.0] + T300[4:] + [step(a, k), t]]


@truth("laminate_ply_stresses", loaded)
def _(*r):
    plies = split(r[6:])
    if lost(plies) or r[0] != r[0] and not loose(plies):
        return [1] + [math.nan] * 6 * len(plies)
    x = plane(plies, r[:6]) if r[0] == r[0] else None
    if x is None:
        return [0]
    return [1] + [v for ply in faces(plies, x) for face in ply for v in face]


# -- criteria ----------------------------------------------------------------------------------------------------------

def stressed(*extra):
    def rows(rng):
        for i in range(120):
            l = ply_kinds(rng)
            s = [signed(rng, near(rng, 1e5, 2e9)) for _ in range(3)]
            if rng.random() < 0.3:
                s[rng.randrange(3)] = 0.0
            if rng.random() < 0.2:
                s = [rng.choice((l[4], -l[5], 0.0)), rng.choice((l[6], -l[7], 0.0)), rng.choice((l[8], 0.0))]
            yield s + l + [f(rng) for f in extra]
        yield [0.0] * 3 + T300 + [f(rng) for f in extra]
        for k in range(4, 9):
            l = list(T300)
            l[k] = 0.0
            yield [1e6, -1e6, 1e6] + l + [f(rng) for f in extra]
        yield [1e6, 1e6, 1e6] + T300[:4] + [1e-13] * 5 + [f(rng) for f in extra]
        for k in range(4, 9):                                      # a mode switched off, alone or with others
            l = list(T300)
            for m in range(k, 9):
                l[m] = inf
                for s in ([3e9, 1e6, 1e6], [-1e9, -1e8, 5e7]):
                    yield s + l + [f(rng) for f in extra]
        for k in range(3):                                         # a NaN
            for s in ([3e9, 1e6, 1e6], [-1e9, -1e8, 5e7], [0.0, 0.0, 0.0]):
                s[k] = math.nan
                yield s + T300 + [f(rng) for f in extra]
        for k in range(4, 9):                                      # a strength that is a NaN, which only some stresses ask for
            l = list(T300)
            l[k] = math.nan
            for s in ([1e9, 1e6, 1e6], [-1e9, -1e8, 5e7], [0.0, 0.0, 0.0]):
                yield s + l + [f(rng) for f in extra]
            for z in range(4, 9):                                  # and one that is 0 beside it
                if z != k:
                    yield [1e9, -1e7, 1e6] + l[:z] + [0.0] + l[z + 1:] + [f(rng) for f in extra]
        for k in range(4, 9):                                      # what is left of Tsai-Wu's terms is 0
            l = list(T300)
            l[k] = inf
            yield [600e6 if k > 5 else 0.0, -173e6 if k not in (6, 7) else 0.0, 0.0] + l + [f(rng) for f in extra]
        yield [0.0, 1.1680985023981826e286, 0.0] + T300[:4] + [4.8e-5, inf, 1.1680985023981826e286, 3.1964084289450577e-164, 80e6] + [f(rng) for f in extra]
        yield [134217727.0, -1e-200, 0.0] + T300[:4] + [1.0] * 4 + [inf] + [f(rng) for f in extra]
        yield [134217727.0, 0.0, 1e-200] + T300[:4] + [1.0] * 2 + [inf] * 2 + [1.0] + [f(rng) for f in extra]
        for s in ([3e9, 1e6, math.nan], [-3e9, 1e6, math.nan]):    # a shear that is a NaN, where fibers do not ask for it
            yield s + T300 + [0.0 for f in extra]
        yield [math.nan] * 3 + T300 + [f(rng) for f in extra]
        yield [math.nan] * 3 + T300[:4] + [0.0] * 5 + [f(rng) for f in extra]
        # strengths whose product is a square, and an index next to the middle of two numbers
        yield [134217727.0, -1e-200, 0.0] + T300[:4] + [1.0] * 5 + [f(rng) for f in extra]
        yield [134217727.0, -1e-200, 0.0] + T300[:4] + [4.0, 1.0, 1.0, 1.0, 1.0] + [f(rng) for f in extra]
        yield [3.0, 5.0, 0.0] + T300[:4] + [2.0, 8.0, 3.0, 12.0, 1.0] + [f(rng) for f in extra]
    return rows


def dead(l): return any(x == 0 for x in l[4:9])


def over(x, d):
    """x / d for a stress and a strength, which may be infinite."""
    return Z if abs(d) == inf else R(x) / R(d)


def unknown(*v): return any(x != x for x in v)


def side(x, t, c): return c if x < 0 else t                        # tension for a stress that is not known


def largest(*pairs):
    """The largest of |x| / d: a NaN for one among them, and else infinite for a d of 0."""
    if unknown(*(v for p in pairs for v in p)):
        return [math.nan]
    return [inf] if any(d == 0 for _, d in pairs) else [max(abs(over(x, d)) for x, d in pairs)]


@truth("max_stress_failure_index", stressed())
def _(a, b, t, *l): return [inf] if dead(l) else largest((a, side(a, l[4], l[5])), (b, side(b, l[6], l[7])), (t, l[8]))


@truth("tsai_hill_failure_index", stressed())
def _(a, b, t, *l):
    x, y = side(a, l[4], l[5]), side(b, l[6], l[7])
    if 0 in (x, y, l[8]):
        return [inf]
    if unknown(a, b, t, x, y, l[8]):
        return [math.nan]
    return [over(a, x) ** 2 - over(a, x) * over(b, x) + over(b, y) ** 2 + over(t, l[8]) ** 2]


def wu(a, b, t, l, f):
    if dead(l):
        return [inf]
    if unknown(a, b, t, f, *l[4:9]):
        return [math.nan]
    xt, xc, yt, yc, s = l[4:9]
    r = over(a, xt) - over(a, xc) + over(b, yt) - over(b, yc) + over(a, xt) * over(a, xc) + over(b, yt) * over(b, yc) + over(t, s) ** 2
    k = 2 * R(f) * R(a) * R(b)
    f12 = X.sqrt(over(1.0, xt) * over(1.0, xc) * over(1.0, yt) * over(1.0, yc))
    return [r + k * f12 if k.sign() and f12.sign() else r]


truth("tsai_wu_failure_index", stressed())(lambda a, b, t, *l: wu(a, b, t, l, -0.5))
truth("tsai_wu_failure_index_custom", stressed(lambda rng: rng.choice((0.0, -0.5, rng.uniform(-1, 1)))))(
    lambda a, b, t, *l: wu(a, b, t, l[:9], l[9]))


@truth("hashin_failure_with_alpha", stressed(lambda rng: rng.choice((0.0, 1.0, rng.random()))))
def _(a, b, t, *l):
    if dead(l):
        return [inf] * 4
    nan = math.nan
    xt, xc, yt, yc, s = l[4:9]
    sh = over(t, s) ** 2 if not unknown(t, s) else None
    sq = lambda x, d, k: nan if unknown(d, k) or k and sh is None else over(x, d) ** 2 + (R(k) * sh if k else 0)
    return [nan if a != a else sq(a, xt, l[9]) if a > 0 else 0.0, nan if a != a else sq(a, xc, 0) if a < 0 else 0.0,
            nan if b != b else sq(b, yt, 1) if b >= 0 else 0.0, nan if b != b else sq(b, yc, 1) if b < 0 else 0.0]


def indices(rng):
    """The four indices of a record: any numbers, 1 and its neighbours, NaNs and infinities."""
    odd = [0.0, 1.0, step(1.0), step(1.0, -1), math.nan, inf, 0.5, 2.0]
    for i in range(120):
        yield [rng.choice(odd + [near(rng, 1e-6, 1e3)]) for _ in range(4)]
    for k in range(4):
        for x in odd:
            yield [x if m == k else 0.0 for m in range(4)]
            yield [x if m == k else math.nan for m in range(4)]


def top(*v): return math.nan if any(x != x for x in v) else max(v)


@truth("hashin_verdicts", indices)
def _(ft, fc, mt, mc): return [top(ft, fc), top(mt, mc), top(ft, fc, mt, mc), any(x >= 1 for x in (ft, fc, mt, mc))]


def strained(rng):
    for i in range(80):
        a = [near(rng, 1e-3, 5e-2) for _ in range(5)]
        yield [signed(rng, near(rng, 1e-5, 5e-2)) for _ in range(3)] + a
    yield [0.0] * 3 + [0.01] * 5
    yield [1e-3, -1e-3, 1e-3, 0.0, 0.01, 0.01, 0.01, 0.01]
    yield [-1e-3, -1e-3, 1e-3, 0.0, 0.01, 0.01, 0.01, 0.01]
    yield [1e-3, 1e-3, 1e-3] + [1e-13] * 5
    yield [math.nan, 1e-3, 1e-3] + [0.01] * 5
    yield [1e-3, 1e-3, math.nan] + [0.01] * 5
    yield [1e-3, 1e-3, 1e-3] + [0.01, 0.01, math.nan, 0.01, 0.01]
    yield [1e-3, 1e-3, 1e-3] + [inf] * 4 + [0.01]
    yield [math.nan, 1e-3, 1e-3] + [0.0] + [0.01] * 4                 # a NaN beside a limit of 0
    yield [1e-3, 1e-3, math.nan] + [0.01] * 4 + [0.0]
    yield [1e-3, math.nan, 1e-3] + [0.0] + [0.01] * 4
    yield [1e-3, 1e-3, 1e-3] + [0.01, math.nan, 0.01, math.nan, 0.01]  # limits that are not asked for
    yield [1e-3, 1e-3, 1e-3] + [0.0, 0.01, 0.01, 0.01, math.nan]


@truth("max_strain_failure_index", strained)
def _(a, b, t, *l): return largest((a, side(a, l[0], l[1])), (b, side(b, l[2], l[3])), (t, l[4]))


def turned(rng):
    for i in range(150):
        a = signed(rng, near(rng, 1e3, 1e9))
        yield rng.choice(([a, 0.0, 0.0], [a, a, 0.0], [0.0, 0.0, a], [a, signed(rng, near(rng, 1e3, 1e9)), signed(rng, near(rng, 1e3, 1e9))])) + [angle(rng)]


@truth("transform_stress_to_material", turned)
def _(x, y, t, th):
    s, c = X.sincos(R(th))
    x, y, t = map(R, (x, y, t))
    if (x - y).sign() == 0 and t.sign() == 0:                      # the same in every direction
        return [x, x, Z]
    return [c * c * x + s * s * y + 2 * c * s * t, s * s * x + c * c * y - 2 * c * s * t, c * s * (y - x) + (c * c - s * s) * t]


# -- progressive failure -------------------------------------------------------------------------------------------------

def failing(rng):
    """Three forces, the four factors, the passes allowed, then the plies."""
    usual = [0.07, 0.14, 0.2, 0.4]
    for i in range(40):
        kind = rng.choice((T300, GLASS))
        t = 0.25e-3
        angles = rng.choice(([0.0, math.pi / 2, math.pi / 2, 0.0], [math.pi / 4, -math.pi / 4], [0.0, math.pi / 4, -math.pi / 4, math.pi / 2], [0.0, 0.0], [0.0, 0.7]))
        f = near(rng, 1e4, 3e6)
        load = rng.choice(([f, 0.0, 0.0], [-f, 0.0, 0.0], [f, f / 3, f / 5], [0.0, 0.0, f / 3]))
        yield load + rng.choice((usual, usual, [0.0] * 4, [0.5] * 4, [0.07, 0.03, 0.0, 0.1])) + [rng.choice((0, 1, 2, 10, 10, 10))] + [x for a in angles for x in kind + [a, t]]
    yield [1e5, 0.0, 0.0] + usual + [5]
    # bending from a layup that is not symmetric: faces in tension and in compression, and moduli of every kind
    for i in range(40):
        plies = [ply_kinds(rng) + [angle(rng), near(rng, 1e-4, 1e-3)] for _ in range(rng.randrange(2, 5))]
        f = near(rng, 1e4, 1e7)
        yield [signed(rng, f), signed(rng, f * rng.random()), signed(rng, f * rng.random())] + rng.choice((usual, [0.3, 0.1, 0.9, 0.7])) + [10] + [x for p in plies for x in p]
    one = T300 + [0.0, 1e-3]
    for load in ([3e6, 3e5, 0.0], [-3e6, 3e5, 0.0], [3e6, -3e5, 0.0], [1e3, 1e3, 0.0], [math.nan, 1e3, 0.0], [0.0, 0.0, math.nan]):
        yield load + usual + [10] + one
        yield load + usual + [10] + one * 2
    for angles, load in (([PI / 4, PI / 2], [3e4, 0.0, 0.0]), ([PI / 4, PI / 2], [2e4, 1e5, 0.0]), ([PI / 6, PI / 2], [2e4, 1e5, 0.0]),
                         ([-PI / 4, PI / 2], [2e4, 1e5, 0.0]), ([PI / 4, PI / 2] * 2, [5e4, 2e5, 0.0]), ([PI / 6, PI / 6, PI / 2, PI / 2], [5e4, 2e5, 0.0])):
        yield load + [0.07, 0.07, 0.0, 0.0] + [20] + [x for a in angles for x in T300 + [a, 0.25e-3]]     # only fibers are left, two ways
    for i in range(30):
        angles = [rng.choice(EVERY) for _ in range(rng.randrange(2, 5))]
        yield [near(rng, 1e4, 1e6), near(rng, 1e4, 1e6), 0.0, 0.07, 0.14, 0.0, 0.0, 20] + [x for a in angles for x in T300 + [a, 0.25e-3]]
    for k in (0, 1, 2, 3, 9, 10):                                  # a stiffness that is not known, by itself and in a sound laminate
        yield [1e3, 1e3, 0.0] + usual + [10] + one[:k] + [math.nan] + one[k + 1:]
        yield [1e3, 1e3, 0.0] + usual + [10] + one + one[:k] + [math.nan] + one[k + 1:]
        yield [1e3, 1e3, 0.0] + usual + [10] + one[:4] + [0.0] + one[5:] + one[:k] + [math.nan] + one[k + 1:]
    for k in (4, 5, 6, 7, 8):                                      # no stress along the fibers, or across them, and a strength not known
        for load in ([0.0, 1e3, 0.0], [1e3, 0.0, 0.0]):
            yield load + usual + [10] + one[:3] + [0.0] + one[4:k] + [math.nan] + one[k + 1:]
    for k in range(4, 9):                                          # a strength that is 0, or a NaN, or infinite
        for x in (0.0, math.nan, inf):
            for load in ([3e6, 3e5, 1e5], [-3e6, -3e5, 1e3]):
                l = list(one)
                l[k] = x
                yield load + usual + [10] + l
    dead_ply = one[:8] + [0.0] + one[9:]
    for k in range(4):                                             # a factor that is a NaN, of a ply failed in every way
        f = usual[:k] + [math.nan] + usual[k + 1:]
        yield [2e6, 0.0, 0.0] + f + [10] + dead_ply
        yield [2e6, 0.0, 0.0] + f + [10] + one + one[:9] + [PI / 2, 1e-3]
    for k in (0, 2, 9):                                            # the same in a ply without a thickness
        for r in (one[:1] + [0.0, 0.0] + one[3:], []):
            yield [1e5, 3e4, -2e4] + usual + [10] + r + one[:k] + [math.nan] + one[k + 1:10] + [0.0]
    yield ([-1161388.3883262086, 0.0, -236257.89552399804, 1.0, 0.0, 1.0, 0.07, 4] + T300[:8] + [0.0, 0.0, 0.25e-3]
           + T300[:2] + [math.nan] + T300[3:7] + [0.0] + T300[8:] + [PI / 2, 0.0])
    yield [1e3, 0.0, 0.0] + usual + [10] + [math.nan] + dead_ply[1:]
    yield [math.nan, 1e3, 0.0] + usual + [10] + one[:2] + [0.0] + one[3:]          # a singular stiffness, whatever the load is
    yield [math.nan, 0.0, 0.0, 0.07, 0.14, 0.0, 0.0, 2] + dead_ply[:9] + [PI / 4, 0.25e-3]
    yield [math.nan, 0.0, 0.0] + usual + [10] + dead_ply
    yield [math.nan, 0.0, 0.0] + usual + [10]
    yield [5e6, 0.0, 0.0] + usual + [10] + one[:6] + [math.nan] + one[7:]          # the fibers fail, whatever the matrix does


@truth("progressive_failure", failing)
def _(nx, ny, nxy, ft, fc, mt, mc, limit, *r):
    given = split(r)
    plies = [list(p) for p in given]
    n = len(plies)
    fib, mat = [set() for _ in given], [set() for _ in given]              # by mode: the smaller factor counts
    done, state = 0, 1
    left = lambda m, k: math.nan if unknown(m, k) else X.float_of(X.nearest(R(m) * R(k)))
    least = lambda v: math.nan if unknown(*v) else min(v, default=1.0)
    while done < limit and state == 1:
        done += 1
        now = [tuple(p) for p in plies]
        blind = lost(now) or unknown(nx, ny, nxy)                  # no stress is known; a ply without a strength fails still
        x = None if blind else plane(now, [nx, ny, nxy, 0.0, 0.0, 0.0])
        if not lost(now) and (loose(now) if blind else x is None):  # singular, whatever the load is
            state = 2
            break
        at = [[]] * n if blind else faces(now, x)
        state, open_ = 0, blind and not all(map(dead, now))
        for i, both in enumerate(at):
            p = plies[i]
            xt, xc, yt, yc, s = p[4:9]
            new_f, new_m = set(), set()
            for a, b, t in [] if dead(p) else both:
                sa, sb = a.sign(), b.sign()
                f = [(a, xt), (t, s)] if sa > 0 else [(a, xc)] if sa else []
                m = [(b, yt if sb >= 0 else yc), (t, s)]
                for terms, failed, side in ((f, new_f, "tension" if sa > 0 else "compression"), (m, new_m, "tension" if sb >= 0 else "compression")):
                    if any(d != d for _, d in terms):
                        open_ = True
                    elif sum(((v / R(d)) ** 2 for v, d in terms if d != inf), Z) >= 1:
                        failed.add(side)
            if dead(p):
                new_f = new_m = {"tension", "compression"}
            if new_f - fib[i] or new_m - mat[i]:
                state = 1
                fib[i] |= new_f
                mat[i] |= new_m
                a = least([{"tension": ft, "compression": fc}[x] for x in fib[i]])
                b = least([{"tension": mt, "compression": mc}[x] for x in mat[i]])
                e1, e2, g, v = given[i][:4]
                p[:4] = [left(e1, a), left(e2, b), left(g, b), left(v, a)]
        if state == 0 and open_:
            state = 3
    return [done, int(state == 0), int(state == 2 or (n > 0 and all(fib)))] + [int(bool(x)) for x in fib + mat] + [v for p in plies for v in p[:4]]


nans(own={"max_stress_failure_index", "tsai_hill_failure_index", "tsai_wu_failure_index", "tsai_wu_failure_index_custom", "max_strain_failure_index"},
     used={"lamina_nu21": (0, 1, 3)})
