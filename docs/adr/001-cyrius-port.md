# 001 — Port to Cyrius: 1.2.1 says what, not how much

## Status: Accepted

2026-12-22

## Context

dravya 1.2.1 is a Rust crate. AGNOS is moving to Cyrius, and dravya's siblings (brahmanda, falak, tara) are already there. A
port usually takes the old program's results as the reference. For a library whose purpose is accuracy that would be the wrong
reference: 1.2.1's results carry its rounding, its shortcuts and its mistakes.

## Decision

- 1.2.1 decides **which features** there are: every public function and type has a counterpart. It decides no value.
- Where 1.2.1 and the accurate result differ, the accurate one wins ([ADR 003](003-conflicts-with-1.2.1.md)).
- What is accurate comes from exact mathematics and cited sources ([ADR 002](002-one-error-limit.md)), never from what a
  program printed: neither 1.2.1 nor the port itself.
- A model that is documented as simplified is ported as it is documented. Better ones are in the
  [roadmap](../development/roadmap.md).
- The Rust crate stays in `rust-old/`, unchanged, as the list of features and for the comparison in
  [conflicts.md](../development/conflicts.md).
- Structure follows the siblings: names start with `dravya_`, `Dravya` and `DRAVYA_`; the core is one bundle,
  `dist/dravya.cyr`; the bridge to ushma is a bundle of its own, `dist/dravya-thermal.cyr`.

## Consequences

- Code that compares results of 1.2.1 and the port for equality will find differences, mostly in the last digit.
- hisab is no longer needed by the core: its Newton iteration, matrix inverse and epsilon had no place under ADR 002. The
  thermal bridge still brings it, through ushma.
- What had only a place in Rust is gone: `tol`, `max_iter` and `n_steps` arguments, two slices of different length, and the
  `soorat-compat` feature, whose types need no library and are in the core.
