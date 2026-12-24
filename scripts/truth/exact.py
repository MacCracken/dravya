"""exact.py - real numbers with proof: rational intervals that hold the true value.

A `Real` is a pair of rationals, lo <= x <= hi. Rational numbers are held exactly (lo == hi). What is irrational comes
from a series with a bound on its remainder, or from an integer square root, and its interval is as narrow as the
working precision asks. Nothing here is a float, and no mathematical library is called: the only facts used are the
exact arithmetic of Python's integers and the series themselves.

`nearest` gives the binary64 number nearest to a Real, ties to even. It answers only when both ends of the interval
round to the same number, so its answer is proved; otherwise it raises `Unsure`, and `prove` tries again with more bits.
"""
from fractions import Fraction as Q
from math import isqrt
import struct

BITS = 500          # the working precision; `prove` raises it


class Unsure(Exception):
    """The interval is too wide to answer."""


def _down(q, bits):
    """q rounded towards minus infinity to `bits` significant bits."""
    n, d = q.numerator, q.denominator
    if n == 0 or (d & (d - 1) == 0 and n.bit_length() <= bits):
        return q
    s = bits - (abs(n).bit_length() - d.bit_length())
    m = (n << s) // d if s >= 0 else n // (d << -s)
    return Q(m, 1 << s) if s >= 0 else Q(m << -s)


def _up(q, bits):
    return -_down(-q, bits)


class Real:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        assert self.lo <= self.hi

    # -- arithmetic: exact on rationals, rounded outwards on proper intervals
    @staticmethod
    def of(x):
        return x if isinstance(x, Real) else Real(x)

    @staticmethod
    def _out(lo, hi):
        if lo == hi:
            return Real(lo)
        return Real(_down(lo, BITS), _up(hi, BITS))

    def exact(self):
        return self.lo == self.hi

    def __neg__(self):
        return Real(-self.hi, -self.lo)

    def __add__(self, o):
        o = Real.of(o)
        return Real._out(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __sub__(self, o):
        return self + (-Real.of(o))

    def __rsub__(self, o):
        return Real.of(o) + (-self)

    def __mul__(self, o):
        o = Real.of(o)
        if self is o or (self.exact() and o.exact()):
            if self is o and not self.exact():
                a, b = sorted((abs(self.lo), abs(self.hi)))
                return Real._out(Q(0) if self.lo <= 0 <= self.hi else a * a, b * b)
            return Real(self.lo * o.lo)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Real._out(min(p), max(p))
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = Real.of(o)
        if o.lo <= 0 <= o.hi:
            if o.exact():
                raise ZeroDivisionError
            raise Unsure
        return self * Real(1 / o.hi, 1 / o.lo)

    def __rtruediv__(self, o):
        return Real.of(o) / self

    def __pow__(self, n):
        assert isinstance(n, int)
        if n < 0:
            return 1 / self ** -n
        r = Real(1)
        b = self
        while n:
            if n & 1:
                r = r * b
            n >>= 1
            if n:
                b = b * b
        return r

    def __abs__(self):
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return Real(0, max(-self.lo, self.hi))

    # -- order: answered only when it is certain
    def sign(self):
        if self.lo > 0:
            return 1
        if self.hi < 0:
            return -1
        if self.lo == self.hi:
            return 0
        raise Unsure

    def __lt__(self, o): return (self - o).sign() < 0
    def __le__(self, o): return (self - o).sign() <= 0
    def __gt__(self, o): return (self - o).sign() > 0
    def __ge__(self, o): return (self - o).sign() >= 0
    def __eq__(self, o): return (self - o).sign() == 0
    def __hash__(self): return hash((self.lo, self.hi))
    def __repr__(self): return f"Real({float(self.lo)!r}..{float(self.hi)!r})"


def sqrt(x):
    x = Real.of(x)
    if x.lo < 0:
        if x.hi < 0:
            raise ValueError("sqrt of a negative number")
        raise Unsure
    if x.lo == 0 and not x.exact():
        raise Unsure
    lo, hi = _sqrt_down(x.lo), _sqrt_down(x.hi)
    if x.exact() and lo * lo == x.lo:
        return Real(lo)
    return Real(lo, hi * (1 + Q(1, 1 << (BITS - 2))))   # the cut is below one part in 2^(BITS-1)


def _sqrt_down(q):
    """The greatest multiple of a fine power of two whose square is <= q; exact for the square of a short rational."""
    if q == 0:
        return Q(0)
    n, d = q.numerator, q.denominator
    rn, rd = isqrt(n), isqrt(d)
    if rn * rn == n and rd * rd == d:
        return Q(rn, rd)
    s = BITS + max(0, (d.bit_length() - n.bit_length()) // 2 + 1)
    return Q(isqrt((n << (2 * s)) // d), 1 << s)


def cbrt(x):
    return power(x, Q(1, 3))


# -- series, each with its remainder bounded -----------------------------------------------------------------------

def _atanh_small(z, bits):
    """atanh(z) for a rational 0 <= z < 1/2, as (lo, hi): the tail after z^(2n+1)/(2n+1) is below its first term/(1-z^2)."""
    if z == 0:
        return Q(0), Q(0)
    s = bits + 40 + max(0, z.denominator.bit_length() - z.numerator.bit_length())
    one = 1 << s
    zi = (z.numerator << s) // z.denominator            # below z by less than one unit
    u = zi * zi >> s
    term, total, k = zi, 0, 1
    while term:
        total += term // k
        term = term * u >> s
        k += 2
    # each of the k/2 terms was cut by at most a few units, and z itself by one unit: 8(k+4) units cover them all
    err = 8 * (k + 4)
    return Q(max(total - err, 0), one), Q(total + err, one)


_LN2 = {}


def _ln2():
    if BITS not in _LN2:
        lo, hi = _atanh_small(Q(1, 3), BITS + 1200)     # ln 2 = 2 atanh(1/3)
        _LN2[BITS] = Real(2 * lo, 2 * hi)
    return _LN2[BITS]


def _ln_q(q):
    """ln of a rational q > 0 as (lo, hi)."""
    n, d = q.numerator, q.denominator
    k = n.bit_length() - d.bit_length()
    m = q / Q(2) ** k
    if m > Q(4, 3):
        m, k = m / 2, k + 1
    elif m < Q(2, 3):
        m, k = m * 2, k - 1
    if m >= 1:
        lo, hi = _atanh_small((m - 1) / (m + 1), BITS)
    else:
        hi, lo = (-v for v in _atanh_small((1 - m) / (1 + m), BITS))
    lo, hi = 2 * lo, 2 * hi
    if k:
        t = _ln2()
        lo, hi = lo + min(k * t.lo, k * t.hi), hi + max(k * t.lo, k * t.hi)
    return lo, hi


def ln(x):
    x = Real.of(x)
    if x.lo <= 0:
        if x.hi <= 0:
            raise ValueError("ln of a number that is not positive")
        raise Unsure
    if x.exact() and x.lo == 1:
        return Real(0)
    return Real._out(_ln_q(x.lo)[0], _ln_q(x.hi)[1])


def _exp_q(q):
    """exp of a rational as (lo, hi)."""
    if q == 0:
        return Q(1), Q(1)
    t = _ln2()
    k = round(q / t.lo)
    r = Real(q) - Real(k) * t                            # |r| < 0.35
    s = BITS + 40
    one = 1 << s
    out = []
    for end, up in ((r.lo, 0), (r.hi, 1)):
        ri = (end.numerator << s) // end.denominator     # towards minus infinity
        term, total, n = one, 0, 0
        while abs(term) > 1:
            total += term
            n += 1
            term = term * ri // (n << s)
        err = 4 * (n + 4)                                # n floors of a unit each, and a tail below two units
        out.append(Q(total + (err if up else -err), one))
    return out[0] * Q(2) ** k, out[1] * Q(2) ** k


def exp(x):
    x = Real.of(x)
    if x.exact() and x.lo == 0:
        return Real(1)
    return Real._out(_exp_q(x.lo)[0], _exp_q(x.hi)[1])


def power(x, y):
    """x^y for x > 0, for 0 to a positive power, and for x < 0 to a whole one. A rational power that is itself rational
    comes out exact."""
    x, y = Real.of(x), Real.of(y)
    if y.exact() and y.lo.denominator == 1:
        if abs(y.lo) <= 64:
            return x ** int(y.lo)
        if x.hi < 0:
            r = power(-x, y)
            return -r if y.lo.numerator & 1 else r
    if x.exact() and x.lo == 0:
        if y.sign() <= 0:
            raise ZeroDivisionError
        return Real(0)
    if x.exact() and y.exact():
        e = _root_exact(x.lo, y.lo)
        if e is not None:
            return Real(e)
    return exp(y * ln(x))


def _iroot(n, k):
    """The k-th root of the integer n when it is whole, else None."""
    if n in (0, 1):
        return n
    if n.bit_length() <= k:                              # 1 < root < 2
        return None
    lo, hi = 1, 1 << (n.bit_length() // k + 1)
    while lo < hi:
        mid = (lo + hi + 1) >> 1
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo if lo ** k == n else None


def _root_exact(x, y):
    p, q = y.numerator, y.denominator
    if q > 4096 or abs(p) > 4096:
        return None
    a, b = _iroot(x.numerator, q), _iroot(x.denominator, q)
    if a is None or b is None:
        return None
    return Q(a, b) ** p


_PI = {}


def pi():
    """Machin: pi = 16 atan(1/5) - 4 atan(1/239), each series cut with its error counted."""
    if BITS not in _PI:
        s = BITS + 2400
        one = 1 << s

        def at(k):
            total, term, n, sign = 0, one // k, 1, 1
            while term:
                total += sign * (term // n)
                term //= k * k
                n += 2
                sign = -sign
            return total, n + 4
        a, ea = at(5)
        b, eb = at(239)
        v, e = 16 * a - 4 * b, 16 * ea + 4 * eb
        _PI[BITS] = Real(Q(v - e, one), Q(v + e, one))
    return _PI[BITS]


def _sincos_small(r):
    """(sin, cos) of a rational |r| <= 1 as two (lo, hi) pairs."""
    s = BITS + 40 + (max(0, r.denominator.bit_length() - abs(r.numerator).bit_length()) if r else 0)
    one = 1 << s
    ri = (r.numerator << s) // r.denominator
    out = []
    for term, n in ((ri, 1), (one, 0)):
        total = 0
        while abs(term) > 1:
            total += term
            term = -(term * ri >> s) * ri // ((n + 1) * (n + 2) << s)
            n += 2
        err = 8 * (n + 4)
        out.append((Q(total - err, one), Q(total + err, one)))
    return out


def sincos(x):
    x = Real.of(x)
    if x.exact() and x.lo == 0:
        return Real(0), Real(1)
    half = pi() / 2
    k = round(x.lo / half.lo)
    r = Real(x.lo, x.hi) - Real(k) * half
    if abs(r.lo) > 1 or abs(r.hi) > 1:
        raise Unsure
    s1, c1 = _sincos_small(r.lo)
    w = r.hi - r.lo                                      # sin and cos move by no more than the argument does
    s, c = Real._out(s1[0] - w, s1[1] + w), Real._out(c1[0] - w, c1[1] + w)
    return ((s, c), (c, -s), (-s, -c), (-c, s))[k & 3]


def sin(x): return sincos(x)[0]
def cos(x): return sincos(x)[1]


def _cut(x):
    """x to the working precision, outwards, also where it is one rational: a long sum of those grows without end."""
    return Real(_down(x.lo, BITS), _up(x.hi, BITS))


def beta(p, q, at=Q(1, 2)):
    """Euler's beta function of two rationals above 0 and up to 1: the integral of t^(p-1) (1-t)^(q-1) from 0 to 1, cut in
    two at `at`. Each part is a series without a negative term, x^p sum (1-q)_n / n! x^n / (p+n), whose terms fall at least
    as fast as x^n."""
    def part(p, q, x):
        term, total, n = Real(1), Real(0), 0                 # (1-q)_n x^n / n!, at most x^n
        while term.hi > Q(1, 1 << (BITS + 20)):
            total = total + _cut(term / (p + n))
            term = _cut(term * x * (n + 1 - q) / (n + 1))
            n += 1
        rest = term.hi / (p + n) / (1 - x)
        return power(x, p) * Real(total.lo, total.hi + rest)
    assert 0 < p <= 1 and 0 < q <= 1 and 0 < at < 1
    return part(p, q, at) + part(q, p, 1 - at)


# -- binary64 ------------------------------------------------------------------------------------------------------

INF = 0x7FF0000000000000
NAN = 0x7FF8000000000000


def bits_of(f):
    return struct.unpack("<Q", struct.pack("<d", f))[0]


def float_of(b):
    return struct.unpack("<d", struct.pack("<Q", b))[0]


def round_q(q):
    """The bits of the binary64 number nearest to the rational q, ties to even; an exact 0 is +0."""
    if q == 0:
        return 0
    neg = q < 0
    n, d = abs(q.numerator), q.denominator
    e = n.bit_length() - d.bit_length()
    if (n << -e if e < 0 else n) < (d << e if e > 0 else d):
        e -= 1                                           # now 2^e <= |q| < 2^(e+1)
    ulp = max(e - 52, -1074)
    num, den = (n << -ulp, d) if ulp < 0 else (n, d << ulp)
    m, r = divmod(num, den)
    if 2 * r > den or (2 * r == den and m & 1):
        m += 1
    if m >= 1 << 53:
        m, ulp = m >> 1, ulp + 1
    if ulp > 971:
        b = INF
    elif m < 1 << 52:
        b = m
    else:
        b = (ulp + 1075) << 52 | (m - (1 << 52))
    return b | (1 << 63 if neg else 0)


def nearest(x):
    x = Real.of(x)
    a, b = round_q(x.lo), round_q(x.hi)
    if a != b:
        raise Unsure
    return a


def prove(f, *args, most=16000):
    """f(*args) as bits, tried with more and more precision until its interval rounds to one number."""
    global BITS
    keep = BITS
    try:
        while True:
            try:
                return f(*args)
            except Unsure:
                if BITS >= most:
                    raise
                BITS *= 2
    finally:
        BITS = keep
