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
  for arguments that make no sense.
- A NaN never makes a number look safe: whatever a NaN goes into is a NaN, also where another argument has a fallback of
  its own, such as 0.0 for a divisor of 0. A yes-or-no function answers whether something is certain, so a NaN gives "no":
  not yielded, not failed. Whoever needs to tell the two apart asks for the number. There are three exceptions, and the
  comment of each function says so:
  - What is not used is not looked at: ν12 of a ply with E1 = 0, a strength in compression under tension, the shears in a
    mean stress.
  - A failure that is certain stays one: a ply with a strength of 0, a block of Miner's rule that is a static failure.
  - What 1.2.1 documents for a NaN stays: `TempDependentMaterial::at_temperature` takes the hottest point, `paris_law_life`
    of a crack length that is a NaN and `mineral_fractions_to_density` with one are 0, with a warning. `extract_turning_points`
    and `rainflow_count_periodic` pass over samples that are NaNs. The least and the greatest value of a stress field, a
    deformation and a damage map are those of the finite ones.
- A warning that names a fallback is given only when the fallback is what comes back, so not beside a NaN.
- 1.2.1's models are kept, including the simplified ones. Where a source shows that a constant or a fit is not what 1.2.1
  says it is, the source wins.

These are changes of behaviour beyond rounding:

| Function | 1.2.1 | The port |
|---|---|---|
| every function with a guard | a divisor below 1e-12 counts as zero | only zero does |
| the materials but steel | typical values without a source | cited ones for a named product: [all of them](../development/conflicts.md#material-values), [sources](../development/sources.md) |
| `ki_crack_at_hole` | Tada's fit, 1 % high to 2.1 % low | Schijve's, within 0.3 % |
| `progressive_failure`, `DegradationFactors` | two factors: 0.07 on E1, E2 and G12 for the fibers, 0.14 on E2 and G12 for the matrix | Tan's four: 0.07 and 0.14 on E1 and ν12, 0.2 and 0.4 on E2 and G12, for tension and compression |
| `ki_edge_crack`, `kii_edge_crack` | factor 1.12 | 1.12152225523..., exact for the half-plane |
| `neo_hookean_strain_energy` | no volumetric term when D1 < 1e-12 | always there |
| `ramberg_osgood_stress`, `neuber_ramberg_osgood` | take `tol` and `max_iter`; may stop early or give up | take neither; the root |
| `neuber_ramberg_osgood` | any exponent | an exponent of -1 or below, or arguments that are not finite, are an error |
| `orthotropic_stiffness_matrix` | a matrix for constants no material can have | zeros, with a warning (Lempriere 1968) |
| `lamina_stiffness_matrix` with E1 = 0 | keeps Q12 | Q12 = 0 |
| `abd_inverse`, `laminate_ply_stresses` | refuse a thin laminate | refuse only a singular one |
| every function that gives a number, for a NaN beside or as an argument with a fallback: strains and stresses, beams, both safety factors, cracks, mean stress, Basquin, Neuber, Ramberg-Osgood, neo-Hookean, bone, and more | the fallback: 0, infinity, or a number without the NaN ([examples](../development/conflicts.md#arguments-that-are-not-numbers)) | NaN |
| the stiffness and compliance matrices, and stress and strain through them, with a constant that is a NaN | zeros, or some NaNs | NaN in every entry that takes it: all but the zeros of the pattern, and in the compliance matrix the 1/E of the diagonal when only nu is a NaN |
| `stress_ratio(NaN, 0)`, `marin_size_factor(NaN)` | 1.0 and 0.633 | NaN |
| `johnson_cook_flow_stress` with a NaN | a number for some | NaN |
| `paris_law_life` with a NaN stress range, C or m | infinite, or 0 | NaN |
| Hashin's indices for a NaN stress | 0 | NaN |
| `HashinResult::is_failed` with a NaN in one mode | no | yes when another mode has failed |
| `progressive_failure` with a NaN load | "converged, not collapsed" | neither converged nor collapsed, unless the collapse is certain |
| a hardening step where E + H + C is not positive | a stress that cannot be | the trial stress, with a warning |
| `sn_interpolate` at or beside an infinite life | NaN | infinite |
| the peak and the fatigue damage of a thermal history with a NaN | 0 | NaN |
| `bilinear_hardening` with a NaN for E, the yield strength or the strain | says it yields | says it does not |
| the transient thermal stress | adds the time step by step | time = steps x dt |
| reading JSON | the last digit may be off | the nearest binary64 |
| reading a stress field, a shape or a damage map | takes lists that do not fit its size | refuses them, as its checking constructor does |
| reading JSON with a broken text, or nesting past 128 levels, the document itself included, in a member it does not know | takes it | refuses it |

## Consequences

- An agreement with 1.2.1 is no evidence that a result is right, and a difference no evidence that it is wrong.
- `rust-old/` must stay buildable for the page to be regenerated. The gates do not need it.
