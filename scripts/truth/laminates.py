"""laminates.py - composite: the formulas of its documentation over exact numbers.

A laminate's sums are taken over groups of plies with the same material and the same angle but for its sign, so that what
cancels by symmetry is exactly 0 here too; an interval alone could not say so. The loads are solved for by Gauss's
elimination on Reals."""
from base import *

Z = Real(0)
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


def q_of(l):
    e1, e2, g, v = l[:4]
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


def split(r): return [tuple(r[i:i + 11]) for i in range(0, len(r), 11)]


def abd_of(plies):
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


def fibers_only(plies):
    """Whether what is left are fibers in fewer than three directions, which some strain does not stretch: a strain has
    three components, and each direction resists one combination of them, at every height of its ply."""
    qs = [(q_of(p), p[9]) for p in plies]
    if any(x.sign() for q, _ in qs for x in q[1:]):
        return False
    return len({a for q, a in qs if q[0].sign()}) < 3


def plane(plies, load):
    if fibers_only(plies):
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


def loaded(rng):
    """Six loads, then the plies."""
    for i in range(80):
        r = layup(rng)
        load = [signed(rng, near(rng, 1e2, 1e6)) for _ in range(3)] + [signed(rng, near(rng, 1e-2, 1e2)) for _ in range(3)]
        yield load + r
    for i in range(10):
        n = rng.randrange(1, 4)
        yield [1e5, 0.0, 0.0, 0.0, 0.0, 0.0] + (ply_kinds(rng) + [0.0, 0.25e-3]) * n                 # one direction: one stress
    yield [1e5] * 6
    yield [1e5] * 6 + [1e11, 0.0, 0.0, 0.3] + T300[4:] + [0.0, 1e-3]
    yield [1e5] * 6 + (T300 + [0.3, 1e-9]) * 2                                                        # very thin


@truth("laminate_ply_stresses", loaded)
def _(*r):
    plies = split(r[6:])
    x = plane(plies, r[:6])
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
    return rows


def dead(l): return any(x == 0 for x in l[4:9])


def share(x, t, c):
    m = t if x >= 0 else c
    return abs(R(x)) / R(m) if m else None


def largest(*v): return [inf if any(x is None for x in v) else max(v)]


@truth("max_stress_failure_index", stressed())
def _(a, b, t, *l): return [inf] if dead(l) else largest(share(a, l[4], l[5]), share(b, l[6], l[7]), share(t, l[8], l[8]))


@truth("tsai_hill_failure_index", stressed())
def _(a, b, t, *l):
    x, y = l[4] if a >= 0 else l[5], l[6] if b >= 0 else l[7]
    if 0 in (x, y, l[8]):
        return [inf]
    a, b, t, x, y, s = map(R, (a, b, t, x, y, l[8]))
    return [(a / x) ** 2 - a * b / x ** 2 + (b / y) ** 2 + (t / s) ** 2]


def wu(a, b, t, l, f):
    if dead(l):
        return [inf]
    a, b, t = map(R, (a, b, t))
    xt, xc, yt, yc, s = map(R, l[4:9])
    r = (1 / xt - 1 / xc) * a + (1 / yt - 1 / yc) * b + a * a / (xt * xc) + b * b / (yt * yc) + (t / s) ** 2
    k = 2 * R(f) * a * b
    return [r + k * X.sqrt(1 / (xt * xc * yt * yc)) if k.sign() else r]


truth("tsai_wu_failure_index", stressed())(lambda a, b, t, *l: wu(a, b, t, l, -0.5))
truth("tsai_wu_failure_index_custom", stressed(lambda rng: rng.choice((0.0, -0.5, rng.uniform(-1, 1)))))(lambda a, b, t, *l: wu(a, b, t, l[:9], l[9]))


@truth("hashin_failure_with_alpha", stressed(lambda rng: rng.choice((0.0, 1.0, rng.random()))))
def _(a, b, t, *l):
    if dead(l):
        return [inf] * 4
    al = R(l[9])
    xt, xc, yt, yc, s = map(R, l[4:9])
    p, q, sh = R(a), R(b), (R(t) / s) ** 2
    return [(p / xt) ** 2 + al * sh if a > 0 else 0.0, (p / xc) ** 2 if a < 0 else 0.0, (q / yt) ** 2 + sh if b >= 0 else 0.0, (q / yc) ** 2 + sh if b < 0 else 0.0]


def strained(rng):
    for i in range(80):
        a = [near(rng, 1e-3, 5e-2) for _ in range(5)]
        yield [signed(rng, near(rng, 1e-5, 5e-2)) for _ in range(3)] + a
    yield [0.0] * 3 + [0.01] * 5
    yield [1e-3, -1e-3, 1e-3, 0.0, 0.01, 0.01, 0.01, 0.01]
    yield [-1e-3, -1e-3, 1e-3, 0.0, 0.01, 0.01, 0.01, 0.01]
    yield [1e-3, 1e-3, 1e-3] + [1e-13] * 5


@truth("max_strain_failure_index", strained)
def _(a, b, t, *l): return largest(share(a, l[0], l[1]), share(b, l[2], l[3]), share(t, l[4], l[4]))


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
    """Three forces, the two factors, the passes allowed, then the plies."""
    for i in range(40):
        kind = rng.choice((T300, GLASS))
        t = 0.25e-3
        angles = rng.choice(([0.0, math.pi / 2, math.pi / 2, 0.0], [math.pi / 4, -math.pi / 4], [0.0, math.pi / 4, -math.pi / 4, math.pi / 2], [0.0, 0.0], [0.0, 0.7]))
        f = near(rng, 1e4, 3e6)
        load = rng.choice(([f, 0.0, 0.0], [-f, 0.0, 0.0], [f, f / 3, f / 5], [0.0, 0.0, f / 3]))
        yield load + rng.choice(([0.07, 0.14], [0.0, 0.0], [0.5, 0.5], [0.07, 0.0])) + [rng.choice((0, 1, 2, 10, 10, 10))] + [x for a in angles for x in kind + [a, t]]
    yield [1e5, 0.0, 0.0, 0.07, 0.14, 5]


@truth("progressive_failure", failing)
def _(nx, ny, nxy, ff, fm, limit, *r):
    plies = [list(p) for p in split(r)]
    n = len(plies)
    fib, mat = [0] * n, [0] * n
    done, state = 0, 1
    fl = lambda v: X.float_of(X.nearest(v))
    while done < limit and state == 1:
        done += 1
        x = plane([tuple(p) for p in plies], [nx, ny, nxy, 0.0, 0.0, 0.0])
        if x is None:
            state = 2
            break
        state = 0
        for i, both in enumerate(faces([tuple(p) for p in plies], x)):
            p = plies[i]
            xt, xc, yt, yc, s = map(R, p[4:9])
            bad_f = bad_m = False
            for a, b, t in both:
                sh = (t / s) ** 2
                sa, sb = a.sign(), b.sign()
                bad_f |= bool(((a / xt) ** 2 + sh if sa > 0 else (a / xc) ** 2) >= 1)
                bad_m |= bool((b / (yt if sb >= 0 else yc)) ** 2 + sh >= 1)
            if bad_f and not fib[i]:
                fib[i], state = 1, 1
                p[0], p[1], p[2] = (fl(R(v) * R(ff)) for v in p[:3])
            if bad_m and not mat[i]:
                mat[i], state = 1, 1
                p[1], p[2] = (fl(R(v) * R(fm)) for v in p[1:3])
    return [done, int(state == 0), int(state == 2 or (n > 0 and all(fib)))] + fib + mat + [v for p in plies for v in p[:3]]
