# dravya: current state

> Volatile facts. Rules are in [CLAUDE.md](../../CLAUDE.md), decisions in [adr/](../adr/).

## Version

`VERSION` says 1.2.1, the number of the Rust crate that was ported. The port is complete and **unreleased**: the maintainer
chooses its number. It changes results, names and arguments, so by SemVer it is a major version.

## Toolchain and dependencies

- Cyrius 6.7.24, pinned in `cyrius.cyml`
- The core needs the standard library only. `dist/dravya-thermal.cyr` needs [ushma](https://github.com/MacCracken/ushma) 2.0.1,
  which brings hisab

## What there is

- All 15 modules of 1.2.1 and all 213 of its public functions, in 19 source files
- The one error limit, for every function: [ADR 002](../adr/002-one-error-limit.md)
- 21,022 proved results of 147 functions, and suites for the rest: text, JSON, lists, errors, memory, logging
- Nine suites, equal to the byte on x86_64, aarch64 (under qemu) and Windows (under wine). **No run on real ARM or Windows
  hardware yet**
- Two fuzz harnesses, 36 benches, one example
- `scripts/gates.sh` runs all of it but the benches; CI runs the same script

## Known gaps

- Some material values have no checked source: [sources.md](sources.md)
- The benchmarks were taken on a busy computer
- `cyrius distlib --all` exits with 1 for the thermal bundle, because it does not know ushma's and the core's names when it
  checks that bundle by itself. The bundle is right: the thermal suite and `--check` pass
- 1.2.1's 376 tests were not ported one by one. What they check is covered by the proved rows and the suites, but there is no
  ledger that says which covers which

## Consumers

impetus, soorat, kiran/joshua, ushma, sharira. None uses the port yet.
