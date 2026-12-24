"""gen.py - writes the corpus tests/golden/<module>.txt from the truth modules beside it, and keeps its digests.

    python3 -I -B scripts/truth/gen.py                      # check: every file regenerates to its committed digest
    python3 -I -B scripts/truth/gen.py --write [module ..]  # the same, and write the corpus
    python3 -I -B scripts/truth/gen.py --pin [module ..]    # write the corpus, and its digests: after a change of the truth

The corpus is generated, never committed; digests.txt is, and only --pin changes it. The generator is seeded by the case's
name, so that a case added or changed leaves the others' rows as they were.
"""
import functools
import hashlib
import importlib
import os
import random
import sys
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import base
import exact

MODULES = ["kernel", "solids", "metals", "laminates", "thermal", "bridges", "contact", "register"]
GOLDEN = os.path.join(HERE, "..", "..", "tests", "golden")


def cases_of(module):
    base.CASES.clear()
    sys.modules.pop(module, None)
    importlib.import_module(module)
    return list(base.CASES)


_loaded = {}


CHUNK = 60                                                         # rows a job


@functools.lru_cache(8)
def rows_of(module, k):
    if module not in _loaded:
        _loaded[module] = cases_of(module)
    name, f, rows = _loaded[module][k]
    return name, f, exact.prove(lambda: list(rows(random.Random(name))))     # some rows are drawn near an exact value


def count_of(case):
    return len(rows_of(*case)[2])


def text_of(job):
    """A chunk of one function's part of a module's file, from row `at` on."""
    module, k, at = job
    name, f, rows = rows_of(module, k)
    out = ["@" + name] if at == 0 else []
    for args in rows[at:at + CHUNK]:
        res = exact.prove(lambda *a: [base.word(v) for v in f(*a)], *args)
        out.append(" ".join(f"{base.word(a):016x}" for a in args) + " = " + " ".join(f"{w:016x}" for w in res))
    return "".join(line + "\n" for line in out)


def main():
    pin = "--pin" in sys.argv
    write = pin or "--write" in sys.argv
    asked = [a for a in sys.argv[1:] if not a.startswith("--")] or MODULES
    if set(sys.argv[1:]) - {"--pin", "--write"} - set(MODULES):
        sys.exit(__doc__)
    path = os.path.join(HERE, "digests.txt")
    held = dict(reversed(line.split()) for line in open(path)) if os.path.exists(path) else {}
    bad = 0
    os.makedirs(GOLDEN, exist_ok=True)
    with ProcessPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as pool:
        cases = [(m, k) for m in asked for k in range(len(cases_of(m)))]
        jobs = [(m, k, at) for (m, k), n in zip(cases, pool.map(count_of, cases)) for at in range(0, max(n, 1), CHUNK)]
        parts = dict(zip(jobs, pool.map(text_of, jobs)))
        for module in asked:
            text = "".join(parts[j] for j in jobs if j[0] == module)
            digest = hashlib.sha256(text.encode()).hexdigest()
            rows = sum(1 for line in text.splitlines() if "=" in line)
            if write:
                open(os.path.join(GOLDEN, module + ".txt"), "w").write(text)
            was = held.get(module, "none")
            if pin:
                held[module] = digest
                if was != digest:
                    print(f"{module}: pinned anew, was {was[:16]}")
            elif was != digest:
                bad += 1
                print(f"{module}: the digest differs, held is {was[:16]}")
            print(f"{module}: {rows} rows, {digest[:16]}")
    if pin:
        with open(path, "w") as f:
            f.writelines(f"{held[m]}  {m}\n" for m in MODULES if m in held)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
