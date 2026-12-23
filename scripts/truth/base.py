"""base.py - what the truth modules share: how a case is written, and where its arguments come from.

A case is a function of the library with its mathematics written out again from the documentation, over the exact numbers
of exact.py. `truth(...)` registers it. Its arguments arrive as floats; `R(x)` is the exact number an argument is.
It returns a list: a Real is rounded to binary64, a float gives its bits, an int is a word as it stands.
"""
import math
import random
import exact as X
from exact import Q, Real, INF, NAN

CASES = []
LAWS = {}                                                          # every truth by its name


def R(x):
    return Real(Q(x))


def D(text):
    """A published constant: the decimal as it is printed."""
    return Real(Q(text))


inf = math.inf


def word(v):
    if isinstance(v, Real):
        return X.nearest(v)
    if isinstance(v, bool):
        return int(v)
    if isinstance(v, int):
        return v & (1 << 64) - 1
    if v != v:
        return NAN
    return X.bits_of(v)


def truth(name, rows):
    """Registers the decorated function as the truth of `name`, at the argument lists that rows(rng) yields."""
    def put(f):
        CASES.append((name, f, rows))
        LAWS[name] = f
        return f
    return put


# -- arguments ---------------------------------------------------------------------------------------------------------

def near(rng, lo, hi):
    """A number of a full 53 bits between lo and hi, evenly spread in its logarithm."""
    return math.exp(rng.uniform(math.log(lo), math.log(hi)))


def signed(rng, x):
    return x if rng.random() < 0.5 else -x


def short(rng):
    """A number with few digits, as people write them."""
    return round(rng.uniform(-1000, 1000), rng.randrange(0, 3))


def wide(rng, emin=-300, emax=300):
    """Any magnitude at all."""
    return signed(rng, math.ldexp(rng.getrandbits(53) | 1 << 52, rng.randrange(emin, emax) - 52))


def anybits(rng):
    """Any finite binary64 number, subnormals included."""
    return signed(rng, X.float_of(rng.randrange(1, INF)))


def step(x, n=1):
    """x moved by n units in the last place."""
    b = X.bits_of(abs(x)) + n
    return math.copysign(X.float_of(max(b, 0)), x)
