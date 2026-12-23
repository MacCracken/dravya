"""gen.py - writes the corpus tests/golden/<module>.txt from the truth modules beside it, and keeps its digests.

    python3 -I -B scripts/truth/gen.py                      # check: every file regenerates to its committed digest
    python3 -I -B scripts/truth/gen.py --write [module ..]  # write the corpus and scripts/truth/digests.txt

The corpus is generated, never committed; digests.txt is. The generator is seeded by the case's name, so that a case
added or changed leaves the others' rows as they were.
"""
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

MODULES = ["kernel", "solids", "metals", "laminates", "thermal", "register"]
GOLDEN = os.path.join(HERE, "..", "..", "tests", "golden")


def cases_of(module):
    base.CASES.clear()
    sys.modules.pop(module, None)
    importlib.import_module(module)
    return list(base.CASES)


_loaded = {}


def text_of(job):
    """One function's part of a module's file."""
    module, k = job
    if module not in _loaded:
        _loaded[module] = cases_of(module)
    name, f, rows = _loaded[module][k]
    out = ["@" + name]
    rng = random.Random(name)
    for args in rows(rng):
        res = exact.prove(lambda *a: [base.word(v) for v in f(*a)], *args)
        out.append(" ".join(f"{base.word(a):016x}" for a in args) + " = " + " ".join(f"{w:016x}" for w in res))
    return "\n".join(out) + "\n"


def main():
    write = "--write" in sys.argv
    asked = [a for a in sys.argv[1:] if not a.startswith("--")] or MODULES
    path = os.path.join(HERE, "digests.txt")
    held = dict(reversed(line.split()) for line in open(path)) if os.path.exists(path) else {}
    bad = 0
    os.makedirs(GOLDEN, exist_ok=True)
    with ProcessPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as pool:
        jobs = [(m, k) for m in asked for k in range(len(cases_of(m)))]
        parts = dict(zip(jobs, pool.map(text_of, jobs)))
        for module in asked:
            text = "".join(parts[j] for j in jobs if j[0] == module)
            digest = hashlib.sha256(text.encode()).hexdigest()
            rows = sum(1 for line in text.splitlines() if "=" in line)
            if write:
                open(os.path.join(GOLDEN, module + ".txt"), "w").write(text)
                held[module] = digest
            elif held.get(module) != digest:
                bad += 1
                print(f"{module}: the digest differs")
            print(f"{module}: {rows} rows, {digest[:16]}")
    if write:
        with open(path, "w") as f:
            f.writelines(f"{held[m]}  {m}\n" for m in MODULES if m in held)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
