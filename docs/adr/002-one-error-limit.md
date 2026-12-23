# 002 — One error limit for every function

## Status: Accepted

2026-12-22

## Context

The port needs one statement of how accurate a result is, for every function, that is never raised to make a test pass. The
usual way, binary64 arithmetic with a tolerance per function, fails on three counts. Formulas such as `E / (3 (1 - 2 nu))`
have no useful bound near their poles. A tolerance chosen from what a program achieves is a truth taken from that program. And
library functions such as `pow` differ between targets, while results must be identical on every one.

## Decision

**A result is the exact value of the documented formula at the binary64 arguments given, rounded once to the nearest binary64,
ties to even.** The limit is therefore half a unit in the last place, for every function, and results on every target are the
same bits. Yes-or-no results and lists are exact.

What that means at the edges:

| Case | Result |
|---|---|
| A published decimal, such as Shigley's 1.24 or Keyak's 0.317 | the decimal as printed, not the binary64 number next to it |
| pi and other irrational constants | the real number |
| A divisor | is zero only when it is exactly zero; then the documented fallback, usually 0.0 with a warning |
| An exact zero | +0 |
| A result too small for binary64 | 0 with the sign of the exact value |
| NaN | always `0x7FF8000000000000`, and only from a NaN, or where the formula has no real value |
| An infinite argument | outside the limit: what the function documents, or IEEE 754's rules |
| The Marin size limits, 7.62, 51 and 254 mm | the binary64 number nearest to each is on the limit |

How it is done (`src/xreal.cyr`): arguments are taken as the exact numbers they are, sums and products are exact, and
quotients, roots, powers and circular functions carry at least 384 bits, all in integer arithmetic on the caller's stack. The
last step rounds. Roots of an equation are found by exact comparisons, so the starting guess, the only place where binary64
functions such as `f64_ln` are used, cannot change the answer.

How it is checked: `scripts/truth/` computes every expected value independently, in Python, with exact rationals and intervals
that are narrowed until the rounding is certain. It is written from the formulas and their sources and never calls the library.
The rows, over 21,000, are chosen to be everyday, next to every pole and limit, and at the ends of the binary64 range. Every
row must match to the bit on x86_64, aarch64 and Windows. `scripts/truth/digests.txt` pins the rows.

Two honest limits of the method:

- The transcendental functions carry 384 bits. An exact value closer than about 2^-190 of its size to the middle of two
  binary64 numbers would be taken for a tie. No such case is known, and none can be excluded by proof.
- For the same reason the laminate solvers claim the limit for stiffness matrices whose condition number is well below 2^190.
  No laminate comes near.

The limit is about arithmetic. How well a formula describes a material is another matter; each function's comment gives its
source and range.

## Consequences

- A test never needs a tolerance, and a change of any bit is seen.
- It is slower: microseconds where 1.2.1 took nanoseconds ([benchmarks](../benchmarks-rust-v-cyrius.md)). This was accepted at
  the outset.
- A new function needs its truth in `scripts/truth/` first, from a source, and then its code.
- The limit is not to be raised. A function that cannot meet it is not ready.
