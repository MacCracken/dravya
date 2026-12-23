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
| A divisor | is zero only when it is exactly zero; then the documented fallback, usually 0.0 with a warning, but a NaN when another argument is one (ADR 003) |
| An exact zero | +0 |
| A result too small for binary64 | 0 with the sign of the exact value |
| NaN | a result is always `0x7FF8000000000000`, and only for a NaN, or where the formula has no real value. Numbers of a record that a function only carries over stay as they are |
| A negative number to a power | a real number for a whole exponent, and NaN for another |
| An infinite argument | outside the limit: what the function documents, or IEEE 754's rules |
| The Marin size limits, 7.62, 51 and 254 mm | the binary64 number nearest to each is on the limit |

How it is done (`src/xreal.cyr`): arguments are taken as the exact numbers they are, and sums and products are exact.
Quotients, roots to the fourth and whole powers to the 64th are exact where the result is a short number. Everything else
carries more bits than it needs: quotients, roots and circular functions about 383, exponentials 376, logarithms 346, and
other powers about 335. All of it is integer arithmetic on the caller's stack. The last step rounds. Roots of an equation are
found by exact comparisons, so the starting guess, the only place where binary64 functions such as `f64_ln` are used, cannot
change the answer.

How it is checked: `scripts/truth/` computes every expected value independently, in Python, with exact rationals and intervals
that are narrowed until the rounding is certain. It is written from the formulas and their sources and never calls the library.
The rows, over 26,000, are chosen to be everyday, next to every pole and limit, and at the ends of the binary64 range. Every
row must match to the bit on x86_64, aarch64 and Windows. `scripts/truth/digests.txt` pins the rows.

Honest limits of the method, all of them far outside of what a material or a load can be:

- A number that is not exact stands for a value within about 2^-245 of its size. A result that lies closer than that to the
  middle of two binary64 numbers is taken for a tie, and a term that is smaller than that beside the rest of its sum can be
  lost. Such cases can be written down: 1/3 of the way there needs loads that differ by 2^244. Those that ordinary numbers can
  reach, such as a quotient that is a tie, or a notch that stays elastic, are settled exactly.
- Whether the stiffness of a laminate is singular, as that of plies which kept nothing but their fibers, is not computed. It
  is decided exactly, from the plies' constants and angles.
- For a stiffness that is not singular the solvers claim the limit up to a condition number of about 2^190. Bare fibers in
  three directions, the worst there is, reach that number with about 2^-47 rad between them. A sum that is more than 2^250
  times below the parts that cancel in it counts as 0. So of a ply turned by theta on one at 0, terms of the order of theta^2
  come out as 0 below about 2^-125 rad.
- A stress in a laminate that is exactly 0 is recognised as such only up to a condition number of about 2^80 in a ply at 90
  degrees, whose cosine of 6e-17 leaves only small terms to compare with, and of about 2^130 in others. Above that it can come
  out as noise, such as 2e-84 beside 1e23. Real laminates are far below that: of 1,200 random ones, with up to six plies of
  0.01 to 10 mm, sound, failed or of bare fibers at whole degrees, none was above 2^54.
- A power past 2^(±2^60) counts as infinite or 0.
- Progressive failure goes through passes. Each takes the moduli that the one before gave back, which are binary64 numbers.

The limit is about arithmetic. How well a formula describes a material is another matter; each function's comment gives its
source and range.

## Consequences

- A test never needs a tolerance, and a change of any bit is seen.
- It is slower: microseconds where 1.2.1 took nanoseconds ([benchmarks](../benchmarks-rust-v-cyrius.md)). This was accepted at
  the outset.
- A new function needs its truth in `scripts/truth/` first, from a source, and then its code.
- The limit is not to be raised. A function that cannot meet it is not ready.
