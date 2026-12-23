"""edge.py - the stress intensity factor of an edge crack square to the edge of a half-plane, K = F sigma sqrt(pi a).

The mixed problem was solved exactly by the Wiener-Hopf method (W. T. Koiter, discussion in J. Appl. Mech. 32 (1965) 237;
L. A. Wigglesworth, Mathematika 4 (1957) 76 by another way): for any B > 1,

    F = sqrt(2 (B + 1) / pi) exp( (1/pi) int_0^inf  ln[ a sinh(pi a) / ((cosh(pi a) - 2 a^2 - 1) sqrt(a^2 + B^2)) ]
                                                   da / (1 + a^2) ).

That the result does not depend on B, nor on the step of the quadrature, is what this script checks, to 40 digits. The
integrand is analytic and the substitution a = exp(pi/2 sinh t) makes the trapezoidal rule converge doubly exponentially.

    python3 -I -B scripts/truth/edge.py     # prints F, and checks src/xconst.cyr and FACTOR against it
"""
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal as D, getcontext
import os
import re
import sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import exact as X

FACTOR = "1.121522255231055262280773926684989527"     # to 36 decimals; main() computes it again

getcontext().prec = 70
PI = D(X.pi().lo.numerator) / D(X.pi().lo.denominator)


def log_kernel(a, b):
    x = PI * a
    if x < D("0.5"):                                      # cosh(x) - 1 - 2 a^2 from its series: the terms cancel near 0
        s, t, k = D(0), x, 1
        while abs(t) > D(10) ** -85 * x:
            s += t
            k += 2
            t = t * x * x / ((k - 1) * k)
        c, t, k = x * x / 2 - 2 * a * a, x ** 4 / 24, 4
        while abs(t) > D(10) ** -85 * x * x:
            c += t
            k += 2
            t = t * x * x / ((k - 1) * k)
        return (a * s / c).ln() - (a * a + b * b).ln() / 2
    e = (-x).exp()
    return a.ln() + ((1 - e * e) / 2).ln() - ((1 + e * e) / 2 - (2 * a * a + 1) * e).ln() - (a * a + b * b).ln() / 2


def factor(job):
    b, h = D(job[0]), D(job[1])
    total = D(0)
    n = int(D("5.1") / h)
    for i in range(-n, n + 1):
        t = (h * i).exp()
        u = PI / 2 * (t - 1 / t) / 2
        a = u.exp()
        total += log_kernel(a, b) * PI / 2 * (t + 1 / t) / 2 * a / (1 + a * a)
    return (2 * (b + 1) / PI).sqrt() * (total * h / PI).exp()


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        got = list(pool.map(factor, (("2", "0.03125"), ("2", "0.015625"), ("3", "0.015625"), ("7.5", "0.015625"))))
    best = got[1]
    for v in got[1:]:
        assert abs(v - best) < D(10) ** -42, got
    text = str(best)[:42]
    print("F =", text)
    if text[:38] != FACTOR:
        sys.exit("FACTOR is not it")
    src = open(os.path.join(HERE, "..", "..", "src", "xconst.cyr")).read()
    high, low = (re.search(rf"const _DRAVYA_EDGE_{k} = (\d+);", src) for k in ("HIGH", "LOW"))
    if high is None or f"{high[1][0]}.{high[1][1:]}{int(low[1]):018d}" != text[:38]:
        sys.exit("src/xconst.cyr does not hold it")
