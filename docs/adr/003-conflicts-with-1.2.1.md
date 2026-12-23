# 003 — Conflicts with 1.2.1 are listed with both values

## Status: Accepted

2026-12-22

## Context

ADR 001 lets the accurate result win over 1.2.1's. Whoever relied on 1.2.1 must be able to see where, and by how much.

## Decision

- [`docs/development/conflicts.md`](../development/conflicts.md) lists the conflicts, by cause and by function, each with the
  exact value and 1.2.1's. `scripts/conflicts/report.py` writes it, by replaying the proved rows of ADR 002 through the Rust
  crate. `tests/register.tcyr` holds the port to every exact value in its first section.
- 1.2.1's documented behaviour is kept where it is a choice and not an error: which function returns 0.0, infinity or an error
  for arguments that make no sense, and that a NaN stress never looks safe.
- 1.2.1's models are kept, including the simplified ones.

These are changes of behaviour beyond rounding:

| Function | 1.2.1 | The port |
|---|---|---|
| every function with a guard | a divisor below 1e-12 counts as zero | only zero does |
| `material_copper` | 117 GPa, 62 and 210 MPa | 120 GPa, 69 and 220 MPa, as cited |
| `material_titanium` | 114 GPa, Poisson's ratio 0.33 | 113.8 GPa, 0.342, as cited |
| `ki_edge_crack`, `kii_edge_crack` | factor 1.12 | 1.12152225523..., exact for the half-plane |
| `neo_hookean_strain_energy` | no volumetric term when D1 < 1e-12 | always there |
| `ramberg_osgood_stress`, `neuber_ramberg_osgood` | take `tol` and `max_iter`; may stop early or give up | take neither; the root |
| `neuber_ramberg_osgood` | any exponent | an exponent of -1 or below, or arguments that are not finite, are an error |
| `orthotropic_stiffness_matrix` | a matrix for constants no material can have | zeros, with a warning (Lempriere 1968) |
| `lamina_stiffness_matrix` with E1 = 0 | keeps Q12 | Q12 = 0 |
| `abd_inverse`, `laminate_ply_stresses` | refuse a thin laminate | refuse only a singular one |
| `stress_ratio(NaN, 0)`, `marin_size_factor(NaN)` | 1.0 and 0.633 | NaN |
| `bilinear_hardening` with a NaN | says it yields | says it does not |
| the transient thermal stress | adds the time step by step | time = steps x dt |
| reading JSON | the last digit may be off | the nearest binary64 |

## Consequences

- An agreement with 1.2.1 is no evidence that a result is right, and a difference no evidence that it is wrong.
- `rust-old/` must stay buildable for the page to be regenerated. The gates do not need it.
