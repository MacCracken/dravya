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


def nans(own=(), used={}):
    """The rule for a NaN, for every function registered so far that gives one number: an argument that is one makes the
    result one, also where another argument has an answer of its own, such as 0.0 for a zero divisor. It adds rows for
    that: a few of the function's rows, the hand-made ones at their end among them, with a NaN for each argument in turn.
    `used` names the arguments that count where some of a record's do not, and `own` the functions whose laws say what a
    NaN gives."""
    for k, (name, f, rows) in enumerate(CASES):
        first = X.prove(lambda: next((r for r in rows(random.Random(name)) if r and all(abs(x) < inf for x in r)), None))
        if name in own or first is None:
            continue
        out = X.prove(f, *first)
        if len(out) != 1 or isinstance(out[0], int):
            continue

        def law(*a, f=f, at=used.get(name)):
            return [math.nan] if any(a[i] != a[i] for i in at or range(len(a))) else f(*a)

        def more(rng, rows=rows, at=used.get(name)):
            given = list(rows(rng))
            yield from given
            for r in given[:2] + given[-12:]:
                for i in (at or range(len(r)))[:8]:
                    yield r[:i] + [math.nan] + r[i + 1:]
        CASES[k] = (name, law, more)
        LAWS[name] = law


# -- arguments ---------------------------------------------------------------------------------------------------------

def near(rng, lo, hi):
    """A number of a full 53 bits between lo and hi, spread over their binary orders of magnitude. math.exp and math.log
    are not used, here or for any other argument: their last bits differ from one C library to the next, and with them the
    digests would."""
    if hi <= 4 * lo:
        return min(lo + (hi - lo) * rng.random(), hi)
    least, most = math.frexp(lo)[1], math.frexp(hi)[1]
    while True:
        x = math.ldexp(rng.getrandbits(53) | 1 << 52, rng.randint(least, most) - 53)
        if lo <= x <= hi:
            return x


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
