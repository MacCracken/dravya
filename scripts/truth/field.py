"""field.py - where a body under Hertz's pressure is stressed most, looked for in all of it.

contact.py takes two places into account: the axis beneath the middle of the circle, and the circle's edge on the surface.
This script goes through the whole field that Huber found in 1904 (Popov, Hess & Willert 2019, Eq. 2.32), for
Poisson's ratios from -1 to 1/2, and finds nothing above the larger of those two. It looks at a grid with floats, so it is a
search and not a proof. The field itself is checked first: that it rests, that it fits together, that the surface carries
Hertz's pressure within the circle and nothing outside, and that it is contact.py's on the axis.

    python3 -I -B scripts/truth/field.py
"""
import math
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import contact
from exact import Q, Real


def field(r, z, nu):
    """sigma_r, sigma_t, sigma_z and tau_rz for p0 = a = 1, at r > 0 and z >= 0 into the body."""
    s = r * r + z * z - 1
    root = math.sqrt(s * s + 4 * z * z)
    u = (s + root) / 2 if s > 0 else 2 * z * z / (root - s) if root > s else 0.0
    ru = math.sqrt(u)
    k = z / ru if u > 0 else math.sqrt(max(0.0, 1 - r * r))        # z / sqrt(u), also in its limit inside the circle
    turn = (1 + nu) * ru * math.atan2(1, ru)
    a = (1 - 2 * nu) / (3 * r * r) * (1 - k ** 3)
    deep = k ** 3 * u / (u * u + z * z) if u > 0 else k            # u / (u^2 + z^2) goes to 1 / k^2
    b = u * (1 - nu) / (1 + u)
    slide = r * z * z * ru / ((u * u + z * z) * (1 + u)) if u > 0 else 0.0
    return a + deep + k * (b + turn - 2), -a - k * (2 * nu + b - turn), -deep, -slide


def mises(r, t, z, s):
    return math.sqrt(((r - t) ** 2 + (t - z) ** 2 + (z - r) ** 2) / 2 + 3 * s * s)


def tresca(r, t, z, s):
    m, d = (r + z) / 2, math.hypot((r - z) / 2, s)
    return max(m + d, t) - min(m - d, t)


def rests(nu, r, z, h=1e-5):
    """The two equations of equilibrium, by differences."""
    by_r = [(p - q) / (2 * h) for p, q in zip(field(r + h, z, nu), field(r - h, z, nu))]
    by_z = [(p - q) / (2 * h) for p, q in zip(field(r, z + h, nu), field(r, z - h, nu))]
    x = field(r, z, nu)
    return max(abs(by_r[0] + by_z[3] + (x[0] - x[1]) / r), abs(by_r[3] + by_z[2] + x[3] / r))


def fits(nu, r, z, h=1e-3):
    """The strains belong to one displacement where the body rests and the sum of the normal stresses is harmonic."""
    whole = lambda r, z: sum(field(r, z, nu)[:3])
    here = whole(r, z)
    return abs((whole(r + h, z) + whole(r - h, z) + whole(r, z + h) + whole(r, z - h) - 4 * here) / h ** 2
               + (whole(r + h, z) - whole(r - h, z)) / (2 * h * r))


SPAN = [i / 50 for i in range(1, 126)]
FINE = [1 + d * 10.0 ** -k for k in range(1, 7) for d in (-3, -1, 1, 3)] + [1.0]
DEEP = [0.0] + [10.0 ** -k for k in range(6, 1, -1)] + SPAN


def main():
    edge_first = {}
    for nu in (0.5, 0.4, 0.3, 0.2, 0.1, 0.0, -0.1, -0.15, -0.2, -0.3, -0.33, -0.35, -0.4, -0.5, -0.7, -0.9, -1.0):
        for r, z in ((0.3, 0.2), (0.7, 0.4), (1.2, 0.1), (1.0, 1.0), (2.0, 0.7)):
            assert rests(nu, r, z) < 1e-8, (nu, r, z, rests(nu, r, z))
            assert fits(nu, r, z) < 1e-3, (nu, r, z, fits(nu, r, z))
        for r in (0.1, 0.5, 0.9, 0.999, 1.001, 1.5, 3.0):
            _, _, down, slide = field(r, 0.0, nu)
            assert abs(down + math.sqrt(max(0.0, 1 - r * r))) < 1e-12 and slide == 0, (nu, r, down, slide)
        for angle in (0.4, 0.9, 1.4):
            x = field(1e-3, 1 / math.tan(angle), nu)
            assert abs(x[0] - x[2] - float(contact.across(nu, Real(Q(angle))).lo)) < 1e-5, (nu, angle, x)
        inside, rim = float(2 * contact.shear(nu).lo), float(contact.edge(nu).lo)
        states = [field(r, z, nu) for r in SPAN + FINE for z in DEEP]
        most = max(mises(*x) for x in states)
        assert 0.999 * max(inside, rim) < most < max(inside, rim) + 1e-9, (nu, most, inside, rim)
        rim3 = float(contact.edge(nu).lo) * 2 / math.sqrt(3)       # 2 (1 - 2 nu) / 3, by the greatest shear stress
        most3 = max(tresca(*x) for x in states)
        assert 0.999 * max(inside, rim3) < most3 < max(inside, rim3) + 1e-9, (nu, most3, inside, rim3)
        edge_first[nu] = rim > inside, rim3 > inside
    assert [nu for nu in edge_first if edge_first[nu][0]] == [-0.35, -0.4, -0.5, -0.7, -0.9, -1.0]
    assert [nu for nu in edge_first if edge_first[nu][1]] == [-0.15, -0.2, -0.3, -0.33, -0.35, -0.4, -0.5, -0.7, -0.9, -1.0]
    print("Hertz's contact: nowhere in the body is the stress above that on the axis or at the circle's edge")


if __name__ == "__main__":
    main()
