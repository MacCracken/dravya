"""selftest.py - exact.py against facts that need no library: identities, and the printed digits of known constants."""
import random
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exact as X
from exact import Q, Real


def holds(r, digits):
    q = Q(digits)
    ulp = Q(1, 10 ** len(digits.split(".")[1]))
    assert q <= r.lo and r.hi <= q + ulp, (digits, r)


# Digits as printed in Abramowitz & Stegun, tables 1.1 and 4.x (cut, not rounded)
holds(X.pi(), "3.14159265358979323846264338327950288419716939937510")
holds(X.ln(2), "0.69314718055994530941723212145817656807550013436025")
holds(X.exp(1), "2.71828182845904523536028747135266249775724709369995")
holds(X.sqrt(2), "1.41421356237309504880168872420969807856967187537694")


def meet(x, y):
    assert x.lo <= y.hi and y.lo <= x.hi and x.hi - x.lo <= Q(1, 1 << 480), (x, y)


# B(1/2, 1/2) = pi, B(1/3, 2/3) = pi / sin(pi / 3), B(1, q) = 1 / q, and where the integral is cut does not matter
meet(X.beta(Q(1, 2), Q(1, 2)), X.pi())
meet(X.beta(Q(1, 3), Q(2, 3)), 2 * X.pi() / X.sqrt(3))
meet(X.beta(Q(1), Q(2, 5)), Real(Q(5, 2)))
for at in (Q(1, 3), Q(5, 7)):
    meet(X.beta(Q(2, 5), Q(1, 2), at), X.beta(Q(2, 5), Q(1, 2)))

rng = random.Random(1)
for _ in range(400):
    a = Real(Q(rng.getrandbits(53), 1 << rng.randrange(20, 90)) + Q(1, 1 << 80))
    b = Real(Q(rng.getrandbits(53), 1 << rng.randrange(20, 90)) + Q(1, 1 << 80))

    def overlap(x, y):
        assert x.lo <= y.hi and y.lo <= x.hi, (a, b)
        assert x.hi - x.lo <= max(abs(x.hi), Q(1, 1 << 60)) / (1 << 300)
    overlap(X.ln(a) + X.ln(b), X.ln(a * b))
    overlap(X.exp(X.ln(a)), a)
    s, c = X.sincos(a)
    overlap(s * s + c * c, Real(1))
    s2, _ = X.sincos(a + b)
    t, d = X.sincos(b)
    overlap(s2, s * d + c * t)
    r = X.sqrt(a)
    overlap(r * r, a)
    f = X.float_of(rng.getrandbits(63) % X.INF)
    assert X.round_q(Q(f)) == X.bits_of(f)
    assert X.round_q((Q(f) + Q(f) * Q(1, 1 << 60))) == X.bits_of(f) or f < 1e-290
print("exact.py: the constants and 400 rounds of identities hold")
