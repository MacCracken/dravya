"""report.py - writes docs/development/conflicts.md: every proved row where dravya 1.2.1 (rust-old/) gives something else.

    python3 -I -B scripts/truth/gen.py --write              # the proved rows
    python3 -I -B scripts/conflicts/report.py [--check]     # replays them through 1.2.1, then writes (or compares) the page

It needs cargo and the crates of rust-old/Cargo.lock. Nothing here feeds the port or its truth: 1.2.1 is only being compared.
"""
import collections
import hashlib
import math
import os
import struct
import subprocess
import sys
from decimal import Decimal
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts", "truth"))
import register

PAGE = os.path.join(ROOT, "docs", "development", "conflicts.md")
FLAGS = {"von_mises_check": {0}, "tresca_check": {0}, "drucker_prager_check": {0}, "elastic_perfectly_plastic": {1},
         "bilinear_hardening": {2}, "sn_interpolate": {0}, "abd_inverse": {0}, "laminate_ply_stresses": {0}, "grid_1d": {0},
         "hashin_verdicts": {3}}
ROWS_AS = {"steps_time": {1}, "material_presets": {0}}   # arguments that are integers
KINDS = [("flag", "yes for no, or no for yes"), ("list", "a list of another length, or a refusal"), ("sign", "the wrong sign"),
         ("lost", "0, infinity or NaN for a number, or a number for NaN"), ("noise", "a number where the exact value is 0"),
         ("off", "a number that differs"), ("zero", "-0 for +0 or the reverse")]


def real(w):
    return struct.unpack("<d", struct.pack("<Q", w))[0]


def flag(name, k, n):
    return k < 3 + 2 * ((n - 3) // 6) if name == "progressive_failure" else k in FLAGS.get(name, ())


def kind(name, k, n, w, g):
    """How 1.2.1's word g differs from the proved word w, or None."""
    if w == g:
        return None
    if flag(name, k, n):
        return "flag"
    a, b = real(w), real(g)
    if a != a and b != b:
        return None
    if a == b:
        return "zero"
    if a == 0:
        return "noise"
    if any(x != x or math.isinf(x) or x == 0 for x in (a, b)):
        return "lost"
    return "sign" if (a < 0) != (b < 0) else "off"


def text(name, k, n, w):
    return ("yes" if w else "no") if flag(name, k, n) else repr(real(w))


def short(x):
    """x, with an exponent where that is shorter and x is large or small."""
    plain = repr(x)
    if x == 0 or x != x or math.isinf(x):
        return plain
    sign, digits, power = Decimal(plain).normalize().as_tuple()
    digits = "".join(map(str, digits))
    power += len(digits) - 1
    if 1e-4 <= abs(x) < 1e6:
        return plain
    return min(plain, "-" * sign + digits[0] + ("." + digits[1:] if digits[1:] else "") + f"e{power}", key=len)


def share(a, b):
    """|b - a| / |a| in words."""
    r = abs(b - a) / abs(a) if abs(b - a) != math.inf else math.inf
    return f"{100 * r:.2g} %" if 1e-4 <= r < 10 else f"{r:.1e}"


def replay():
    env = dict(os.environ, CARGO_TARGET_DIR=os.path.join(ROOT, "build", "conflicts"))
    subprocess.run(["cargo", "run", "--release", "--offline", "--quiet", "--manifest-path", os.path.join(HERE, "Cargo.toml")],
                   cwd=ROOT, env=env, check=True)
    parts, notes = [], []
    for line in open(os.path.join(ROOT, "build", "rust_rows.txt")):
        if line[0] == "@":
            parts.append((*line[1:].split(), []))
        elif parts[-1][0] == "json":
            notes.append(line.split())
        else:
            given, rest = line.split("=")
            parts[-1][2].append([[int(x, 16) for x in t.split()] for t in (given, *rest.split("|"))])
    return parts, notes


def by_cause(parts):
    rows = iter(p for p in parts if p[0] == "register")
    for title, why, cases in register.CAUSES:
        yield f"### {title}\n\n{why}\n\n| Function | Arguments | Result | Exact | 1.2.1 |\n|---|---|---|---|---|\n"
        for name in cases:
            _, got, all_rows = next(rows)
            assert got == name
            for given, want, had in all_rows:
                args = [str(w) if k in ROWS_AS.get(name, ()) else short(real(w)) for k, w in enumerate(given)]
                args = ", ".join(args) if len(args) <= 11 else ", ".join(args[:6]) + f", .. ({len(args)} numbers)"
                if len(want) != len(had):
                    show = lambda v: "refused" if not v or len(v) == 1 and flag(name, 0, 1) else ", ".join(text(name, k, len(v), w) for k, w in enumerate(v))
                    yield f"| `{name}` | {args} | all | {show(want)} | {show(had)} |\n"
                    continue
                bad = [k for k, (w, g) in enumerate(zip(want, had)) if kind(name, k, len(want), w, g) not in (None, "zero")]
                bad.sort(key=lambda k: -abs(real(had[k]) - real(want[k])) if real(want[k]) == real(want[k]) else 0)
                assert bad, f"{name}: 1.2.1 agrees here, so this is no conflict"
                most = len(bad) if name == "material_presets" else 3
                for k in sorted(bad[:most]):
                    yield (f"| `{name}` | {args} | {'' if len(want) == 1 else f'[{k}]'} | {text(name, k, len(want), want[k])} "
                           f"| {text(name, k, len(want), had[k])} |\n")
                if len(bad) > most:
                    yield f"| | | | | and {len(bad) - most} more of its {len(want)} numbers |\n"
        yield "\n"


def by_function(parts):
    total, table = collections.Counter(), []
    for module, name, rows in parts:
        if module in ("register", "json"):
            continue
        count, worst = collections.Counter(), (0, None, None)
        for _, want, had in rows:
            n = len(want)
            kinds = ["list"] if n != len(had) else [kind(name, k, n, w, g) for k, (w, g) in enumerate(zip(want, had))]
            row = next((k for k, _ in KINDS if k in kinds), None)
            count[row] += 1
            if n == len(had):
                for k, w, g in zip(kinds, want, had):
                    a, b = real(w), real(g)
                    if k == "off" and abs(b - a) / abs(a) > worst[0]:
                        worst = (abs(b - a) / abs(a), a, b)
        total.update(count)
        same = count.pop(None, 0)
        most = f"{worst[1]!r} | {worst[2]!r} | {share(worst[1], worst[2])}" if worst[0] else "| |"
        table.append(f"| `{name}` | {len(rows)} | {len(rows) - same} | "
                     + ", ".join(f"{count[k]} {k}" for k, _ in KINDS if count[k]) + f" | {most} |\n")
    rows = sum(total.values())
    pins = hashlib.sha256(open(os.path.join(ROOT, "scripts", "truth", "digests.txt"), "rb").read()).hexdigest()
    yield (f"{rows} rows of {len(table)} functions, those that `scripts/truth/digests.txt` pins (`{pins[:16]}`) but for `bridges` and `contact`, whose functions 1.2.1 does not have; 1.2.1 gives the exact result in {total[None]} of them. The rows are chosen to be "
           "hard as well as everyday, so the shares say nothing about everyday use.\n\n| Kind | Rows | What 1.2.1 gives |\n|---|---|---|\n")
    for k, what in KINDS:
        yield f"| {k} | {total[k]} | {what} |\n"
    yield ("\nA row counts once, as the first kind above that it shows. The last columns are the number that is most off relative to "
           "the exact one, among those of kind *off*.\n\n| Function | Rows | Differ | Kinds | Exact | 1.2.1 | Off by |\n"
           "|---|---|---|---|---|---|---|\n")
    yield from table


def page():
    parts, notes = replay()
    yield ("# Conflicts with 1.2.1\n\nWhere dravya 1.2.1, the Rust crate, and the accurate result differ, the port gives the "
           "accurate one ([ADR 003](../adr/003-conflicts-with-1.2.1.md)). This page lists both values. "
           "`scripts/conflicts/report.py` writes it: it replays the proved rows ([ADR 002](../adr/002-one-error-limit.md)) through "
           "1.2.1. Do not edit it by hand.\n\nArguments and results are in the units and the order that the functions document: SI, but for a grain size "
           "in mm, Paris' constants, which go with MPa sqrt(m), and the surface factor's `a`, which is for MPa; "
           "`[k]` is the k-th number of a result with several, counted from 0.\n\n## By cause\n\n"
           "The port is held to every exact value of this section by `tests/register.tcyr`.\n\n")
    yield from by_cause(parts)
    *some, (read, _, wrong, _) = notes
    yield ("### Numbers read from JSON\n\n1.2.1 reads JSON through serde_json without its `float_roundtrip` feature: of "
           f"{int(read):,} random numbers of 17 digits, {int(wrong):,} came back as a neighbour of the nearest binary64. The port "
           "reads the nearest.\n\n| Text | Exact | 1.2.1 |\n|---|---|---|\n")
    for line in some:
        yield "| " + " | ".join(line) + " |\n"
    yield "\n## By function\n\n"
    yield from by_function(parts)


if __name__ == "__main__":
    out = "".join(page())
    if "--check" in sys.argv:
        sys.exit(0 if open(PAGE).read() == out else "docs/development/conflicts.md is out of date")
    open(PAGE, "w").write(out)
    print(PAGE, len(out.splitlines()), "lines")
