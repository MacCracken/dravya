# dravya: current state

> Volatile facts. Rules are in [CLAUDE.md](../../CLAUDE.md), decisions in [adr/](../adr/).

## Version

**2.0.1**: sourced material values, and the repairs of a P(-1) audit ([report](../audit/2026-12-23-audit.md)). 2.0.0 was the
port of the Rust crate 1.2.1 to Cyrius, a major version because names, arguments and results changed.

## Toolchain and dependencies

- Cyrius 6.7.24, pinned in `cyrius.cyml`
- The core needs the standard library only. `dist/dravya-thermal.cyr` needs [ushma](https://github.com/MacCracken/ushma) 2.0.1,
  which brings hisab

## What there is

- All 15 modules of 1.2.1 and all 213 of its public functions, in 19 source files
- The one error limit, for every function: [ADR 002](../adr/002-one-error-limit.md)
- 26,687 proved results of 148 functions, and suites for the rest: text, JSON, lists, errors, memory, logging
- A check for each of 1.2.1's 376 tests but four, which differ on purpose: [which one](../audit/2026-12-23-rust-tests.md)
- Thirteen suites with 1,943 assertions, equal to the byte on x86_64, aarch64 (under qemu) and Windows (under wine).
  **No run on real ARM or Windows hardware yet**
- Three fuzz harnesses, 36 benches, one example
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

impetus, soorat, kiran/joshua, ushma, sharira. None uses the port yet.
