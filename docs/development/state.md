# dravya: current state

> Volatile facts. Rules are in [CLAUDE.md](../../CLAUDE.md), decisions in [adr/](../adr/).

## Version

**2.2.1**: roots of exact numbers in a twentieth of the time or less, the circle of an impact in one step, and what the ready
concrete, oak and cast iron hold when they are pressed; nothing older changed its results. 2.2.0 brought contact and impact, nine
functions. 2.1.0 brought the bridges, 18 functions
between dravya and its neighbours, which 1.2.1 does not have either. 2.0.1 gave the materials their sources and repaired what a
P(-1) audit found ([report](../audit/2026-12-23-audit.md)). 2.0.0 was the port of the Rust crate 1.2.1 to Cyrius, a major version
because names, arguments and results changed.

## Toolchain and dependencies

- Cyrius 6.7.24, pinned in `cyrius.cyml`
- The core needs the standard library only. `dist/dravya-thermal.cyr` needs [ushma](https://github.com/MacCracken/ushma) 2.0.1,
  which brings hisab 3.4.1. The four suites that use it also pass with hisab 3.6.0

## What there is

- All 15 modules of 1.2.1 and all 213 of its public functions, and 29 more, in 19 source files
- The one error limit, for every function: [ADR 002](../adr/002-one-error-limit.md)
- 32,957 proved results of 171 functions, and suites for the rest: text, JSON, lists, errors, memory, logging
- A check for each of 1.2.1's 376 tests but four, which differ on purpose: [which one](../audit/2026-12-23-rust-tests.md)
- Fifteen suites with 2,410 assertions, equal to the byte on x86_64, aarch64 (under qemu) and Windows (under wine).
  **No run on real ARM or Windows hardware yet**
- Three fuzz harnesses, 50 benches, one example
- Every public function has a comment and is named in a suite; the gates check both
- `scripts/gates.sh` runs all of it but the benches; CI runs the same script

## Known gaps

- Three material numbers have a weak source: brass's Poisson's ratio, and the expansion of rubber and oak
  ([sources.md](sources.md))
- What the one error limit does not reach, all of it far outside of real loads and materials, is listed in
  [ADR 002](../adr/002-one-error-limit.md)
- The benchmarks were taken on a busy computer
- `cyrius distlib --all` exits with 1 for the thermal bundle, because it does not know ushma's and the core's names when it
  checks that bundle by itself. The bundle is right: the thermal suite and `--check` pass

## Consumers

None uses the port yet. kiran names the Rust crate, 1.2. impetus, soorat, ushma, sharira, bijli and khanij are in Cyrius, and the
bridges are made for them; [ADR 004](../adr/004-who-owns-a-bridge.md) says which side of each is whose.
