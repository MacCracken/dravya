# Benchmarks: Rust 1.2.1 against the Cyrius port

ns per call, for 1.2.1's 36 criterion benches and their twins of the same names in `tests/dravya.bcyr`.

The port is slower by design: it computes with exact integers and rounds once ([ADR 002](adr/002-one-error-limit.md)), where
1.2.1 uses the processor's floating point. Speed is measured, and never gated.

**These are first figures, not a clean record.** Both columns were taken on 2026-12-22 on one computer while other programs
kept 20 to 27 processes busy. The Cyrius column is the least of three runs of `cyrius bench tests/dravya.bcyr`, each the least
of nine windows. The Rust column is the lower bound of one `cargo bench -- --quick`. Read them as sizes, not to the digit, and
take them again on an idle computer before a release.

| Bench | Rust 1.2.1 | Cyrius |
|---|---:|---:|
| `stress/von_mises` | 25.7 | 4,731 |
| `stress/principal_stresses` | 139 | 11,367 |
| `stress/max_shear` | 128 | 7,950 |
| `stress/j2` | 17.7 | 2,246 |
| `stress/deviatoric` | 16.5 | 4,435 |
| `elastic/hookes_law` | 1.5 | 9.0 |
| `elastic/bulk_modulus` | 9.5 | 1,858 |
| `beam/cantilever_deflection` | 37.5 | 2,417 |
| `beam/euler_buckling` | 3.1 | 2,003 |
| `yield/safety_factor` | 8.2 | 7,767 |
| `fatigue/basquin_cycles` | 25.1 | 63,112 |
| `fatigue/miners_rule_100` | 187 | 128,302 |
| `fatigue/goodman_correction` | 4.6 | 1,510 |
| `strain/effective_strain` | 8.2 | 7,377 |
| `constitutive/stress_from_strain` | 12.0 | 12,049 |
| `constitutive/stiffness_matrix` | 14.6 | 7,489 |
| `constitutive/elastic_perfectly_plastic` | 1.6 | 267 |
| `constitutive/bilinear_hardening` | 3.4 | 4,286 |
| `constitutive/ramberg_osgood_strain` | 16.9 | 62,802 |
| `constitutive/ramberg_osgood_stress` | 224 | 382,667 |
| `composite/abd_matrix_4ply` | 156 | 279,566 |
| `composite/tsai_wu` | 8.9 | 10,813 |
| `composite/transform_stress` | 13.6 | 34,425 |
| `constitutive/iso_hardening` | 2.8 | 5,580 |
| `fatigue/rainflow_100` | 605 | 13,618 |
| `fatigue/neuber_ramberg_osgood` | 260 | 425,019 |
| `beam/bending_stress_thin_strip` | 1.4 | 1,574 |
| `material/temp_dependent_at_temperature` | 13.8 | 11,497 |
| `fracture/paris_law_life` | 43.0 | 191,544 |
| `fracture/ki_crack_at_hole` | 4.1 | 10,363 |
| `fatigue/rainflow_periodic_100` | 433 | 5,327 |
| `fatigue/extract_turning_points_1000` | 1,258 | 10,638 |
| `composite/hashin` | 4.6 | 5,479 |
| `composite/progressive_failure_4ply` | 2,467 | 3,772,000 |
| `constitutive/kin_hardening_cycle` | 33.4 | 43,244 |
| `constitutive/ramberg_osgood_stress_n20` | 137 | 127,525 |

1.2.1's own record is `rust-old/bench-history.csv`.
