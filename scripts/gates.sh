#!/usr/bin/env bash
# gates.sh — everything that must hold before a commit or a release. CI runs the same script.
#
#   bash scripts/gates.sh                 # everything; logs in build/gates/
#   bash scripts/gates.sh suites fuzz     # some parts, of: truth style build suites fuzz
#
#   truth   the arithmetic of the proofs checks itself; the corpus regenerates to its committed digests; the constants
#   style   the lock, format, lint and vet
#   build   the program, the core bundle, and the example against its expected output
#   suites  every suite on x86_64, aarch64 (qemu) and Windows (wine), and the same output on all three
#   fuzz    the harnesses, with poisoned memory and checked bounds
#
# The suites are built side by side with --locked, which only reads lib/; other cyrius steps run one at a time. Nothing is repaired and
# nothing outside build/ and tests/golden/ is written. Benchmarks are apart: `cyrius bench tests/dravya.bcyr`, on a quiet
# host. So is the comparison with 1.2.1, which needs cargo: scripts/conflicts/report.py --check.
set -u
cd "$(dirname "$0")/.." || exit 2
ALL="truth style build suites fuzz"
for p in "$@"; do case " $ALL " in *" $p "*) ;; *) echo "usage: gates.sh [part ..], of: $ALL"; exit 2 ;; esac; done
PARTS=" ${*:-$ALL} "
OUT=build/gates
mkdir -p "$OUT" tests/golden
export WINEDEBUG=-all
JOBS=$(($(nproc) / 4 > 1 ? $(nproc) / 4 : 1))
BAD=0

step() { # step <name> <command ..> : runs it, and says how it ended
    local name=$1 log=$OUT/${1// /-}.log t=$SECONDS
    shift
    if "$@" > "$log" 2>&1; then
        echo "ok    $name ($((SECONDS - t)) s)"
    else
        BAD=$((BAD + 1))
        echo "FAIL  $name ($((SECONDS - t)) s): $log"
        tail -15 "$log" | sed 's/^/      | /'
    fi
}
want() { case "$PARTS" in *" $1 "*) return 0 ;; esac; return 1; }

lint() { # no warning of the linter's, and no text put off without a place where it is tracked
    cyrius lint src/*.cyr tests/*.cyr tests/*.*cyr docs/examples/*.cyr > "$OUT/lint.txt" 2>&1
    ! grep -E '^ +(warn|deferral) line' "$OUT/lint.txt"
}
versions() { # the manifest takes its version from VERSION; the changelog must know it
    grep -q "^## \[$(cat VERSION)\]" CHANGELOG.md
}
example() {
    cyrius build docs/examples/basic.cyr "$OUT/basic" && "$OUT/basic" | diff docs/examples/basic.expected -
}
compile() { # compile <suite> <target>; `verdict` fails for a build that did
    local bin=$OUT/$1.$2 flag=
    case $2 in aarch64) flag=--aarch64 ;; win) flag=--win ;; esac
    rm -f "$bin" "$bin.txt"
    cyrius build --locked $flag --features thermal "$OUT/$1.cyr" "$bin" > "$bin.build" 2>&1
}
run() { # run <suite> <target> : its output, without the carriage returns of Windows
    local bin=$OUT/$1.$2
    case $2 in elf) "$bin" ;; aarch64) qemu-aarch64 "$bin" ;; win) wine "$bin" ;; esac > "$bin.raw" 2> "$bin.err"
    echo "exit $?" >> "$bin.raw"
    tr -d '\r' < "$bin.raw" > "$bin.txt"
}
export -f compile run
export OUT
verdict() { # verdict <suite> <target> : it passed, and said what the x86_64 build said
    [ -s "$OUT/$1.$2" ] || { cat "$OUT/$1.$2.build"; return 1; }
    tail -3 "$OUT/$1.$2.txt"
    grep -q ', 0 failed' "$OUT/$1.$2.txt" && grep -qx 'exit 0' "$OUT/$1.$2.txt" && cmp "$OUT/$1.elf.txt" "$OUT/$1.$2.txt"
}

if want truth; then
    step "exact arithmetic" python3 -I -B scripts/truth/selftest.py
    step "edge crack factor" python3 -I -B scripts/truth/edge.py
    step "constants" python3 -I -B scripts/gen_tables.py
    step "corpus" python3 -I -B scripts/truth/gen.py
fi
if want style; then
    step "lock" cyrius deps --verify
    step "version" versions
    step "format" cyrius fmt --check src/*.cyr tests/*.cyr tests/*.*cyr docs/examples/*.cyr
    step "lint" lint
    step "vet" cyrius vet src/main.cyr
fi
if want build; then
    step "program" cyrius build src/main.cyr "$OUT/dravya"
    step "bundles" cyrius distlib --all --check
    step "example" example
fi
if want suites; then
    [ -s tests/golden/register.txt ] || step "write the corpus" python3 -I -B scripts/truth/gen.py --write
    TARGETS="elf"
    command -v qemu-aarch64 > /dev/null && TARGETS="$TARGETS aarch64" || echo "SKIP  aarch64: no qemu-aarch64"
    command -v wine > /dev/null && TARGETS="$TARGETS win" || echo "SKIP  win: no wine"
    for f in tests/*.tcyr; do
        s=$(basename "$f" .tcyr)
        { echo 'include "lib/assert.cyr"'; cat "$f"; } > "$OUT/$s.cyr"
        for t in $TARGETS; do echo "$s $t"; done
    done > "$OUT/runs"
    xargs -P "$JOBS" -L 1 bash -c 'compile "$0" "$1"' < "$OUT/runs"
    xargs -P "$JOBS" -L 1 bash -c 'run "$0" "$1"' < "$OUT/runs"
    for s in $(basename -s .tcyr tests/*.tcyr); do for t in $TARGETS; do step "$s on $t" verdict "$s" "$t"; done; done
fi
if want fuzz; then
    for f in tests/*.fcyr; do step "fuzz $(basename "$f" .fcyr)" cyrius fuzz --poison=ab --bounds "$f"; done
fi
[ "$BAD" = 0 ] && echo "all gates hold" || echo "$BAD failed"
exit $((BAD > 0))
