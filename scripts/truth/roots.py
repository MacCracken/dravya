"""roots.py - the real roots of a cubic with rational coefficients, proved: each is given exactly or between two rationals
where the cubic changes sign, and repeated roots are found by dividing them out, never by looking close."""
import exact as X
from exact import Q, Real


def ev(p, x):
    r = Q(0)
    for c in p:
        r = r * x + c
    return r


def _trim(p):
    while p and p[0] == 0:
        p = p[1:]
    return p


def _mod(a, b):
    a = list(a)
    while len(a) >= len(b):
        f = a[0] / b[0]
        for i, c in enumerate(b):
            a[i] -= f * c
        a = a[1:]
    return _trim(a)


def _gcd(a, b):
    while b:
        a, b = b, _mod(a, b)
    return [c / a[0] for c in a]


def _isolate(p, lo, hi):
    """The one root of p in (lo, hi), where p has opposite signs at the ends, to BITS bits."""
    # p over the integers at x = n / 2^k
    den = 1
    for c in p:
        den = max(den, c.denominator)
    ci = [int(c * den) for c in p]
    sl = 1 if ev(p, lo) > 0 else -1

    def sign(n, k):
        r = 0
        for i, c in enumerate(ci):
            r = r * n + (c << k * i)
        return (r > 0) - (r < 0)
    if lo < 0 < hi:                                       # settle which side of 0 it is on, for a relative width
        s = sign(0, 0)
        if s == 0:
            return Real(0)
        if s == sl:
            lo = Q(0)
        else:
            hi = Q(0)
    neg = hi <= 0
    # find its size: 2^e <= |x| <= 2^(e+1)
    a, b = (abs(hi), abs(lo)) if neg else (lo, hi)       # 0 <= a < |x| < b
    sg = -1 if neg else 1
    sa = -sl if neg else sl

    def at(q):
        v = ev(p, sg * q)
        return (v > 0) - (v < 0)
    e = b.numerator.bit_length() - b.denominator.bit_length() + 1
    f = (a.numerator.bit_length() - a.denominator.bit_length() - 1) if a else -8000
    while e - f > 1:
        m = (e + f) // 2
        q = Q(2) ** m
        if q >= b:
            e = m
            continue
        if q <= a:
            f = m
            continue
        s = at(q)
        if s == 0:
            return Real(sg * q)
        if s == sa:
            f, a = m, q
        else:
            e, b = m, q
    k = max(0, X.BITS - f)
    n, m = -((-a.numerator << k) // a.denominator), (b.numerator << k) // b.denominator
    while m - n > 1:
        c = (n + m) // 2
        s = sign(sg * c, k)
        if s == 0:
            return Real(Q(sg * c, 1 << k))
        if s == sa:
            n = c
        else:
            m = c
    lo, hi = Q(n, 1 << k), Q(m, 1 << k)
    lo, hi = max(lo, a), min(hi, b)
    return Real(lo, hi) if sg > 0 else Real(-hi, -lo)


def cubic(b, c, d):
    """The three roots of x^3 + b x^2 + c x + d, all real, the largest first."""
    p = [Q(1), Q(b), Q(c), Q(d)]
    dp = [Q(3), 2 * p[1], p[2]]
    g = _gcd(p, dp)
    if len(g) == 3:                                       # a triple root
        return [Real(-p[1] / 3)] * 3
    if len(g) == 2:                                       # a double root r and a single one
        r = -g[1]
        return sorted([Real(r), Real(r), Real(-p[1] - 2 * r)], key=lambda v: -v.lo)
    # three single roots, one on each side of the two extremes and one between
    s = X.sqrt(p[1] ** 2 - 3 * p[2])
    top = [((-p[1] + sgn * s) / 3) for sgn in (-1, 1)]
    ends = [(t.lo + t.hi) / 2 for t in top]
    if ev(p, ends[0]) <= 0 or ev(p, ends[1]) >= 0:
        raise X.Unsure
    far = 1 + max(abs(v) for v in p[1:])
    return [_isolate(p, ends[1], far), _isolate(p, ends[0], ends[1]), _isolate(p, -far, ends[0])]


def eigen(xx, yy, zz, xy, yz, xz):
    """The eigenvalues of the symmetric matrix, the largest first."""
    xx, yy, zz, xy, yz, xz = map(Q, (xx, yy, zz, xy, yz, xz))
    i1 = xx + yy + zz
    i2 = xx * yy + yy * zz + zz * xx - xy ** 2 - yz ** 2 - xz ** 2
    i3 = xx * (yy * zz - yz ** 2) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz)
    return cubic(-i1, i2, -i3)


def spread(s):
    """sigma1 - sigma3; exact when it is a short number."""
    e = eigen(*s)
    d = e[0] - e[2]
    if d.exact():
        return d
    lo, hi = X.round_q(d.lo), X.round_q(d.hi)
    # a difference that is a binary64 number, or the middle of two, is found by trying it: with sigma2 = I1 - sigma1 - sigma3,
    # sigma1 and sigma3 are roots a distance D apart iff the resultant below is 0
    for q in {Q(X.float_of(lo)), Q(X.float_of(hi)), (Q(X.float_of(lo)) + Q(X.float_of(hi))) / 2}:
        if d.lo <= q <= d.hi and _apart(s, q):
            return Real(q)
    return d


def _apart(s, d):
    xx, yy, zz, xy, yz, xz = map(Q, s)
    m = (xx + yy + zz) / 3
    a, b, c = xx - m, yy - m, zz - m
    j2 = (a * a + b * b + c * c) / 2 + xy ** 2 + yz ** 2 + xz ** 2
    j3 = a * (b * c - yz ** 2) - xy * (xy * c - yz * xz) + xz * (xy * yz - b * xz)
    y = d * d
    return y ** 3 - 6 * j2 * y ** 2 + 9 * j2 ** 2 * y - 4 * j2 ** 3 + 27 * j3 ** 2 == 0
