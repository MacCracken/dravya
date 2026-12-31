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

## 2.0.0 against 2.0.1

Taken on 2026-12-23 while other programs kept 51 to 76 processes busy, so that the clock was lower than for the table above: only
the two columns here can be compared. Each is the least of 48 runs, 24 on each of two cores, the two versions in turn. µs per call:

| Bench | 2.0.0 | 2.0.1 | First core | Second core |
|---|---:|---:|---:|---:|
| `constitutive/ramberg_osgood_strain` | 103 | 8.3 | −91 % | −92 % |
| `constitutive/ramberg_osgood_stress` | 614 | 50.1 | −92 % | −92 % |
| `constitutive/ramberg_osgood_stress_n20` | 204 | 16.7 | −92 % | −91 % |
| `fatigue/neuber_ramberg_osgood` | 691 | 59.3 | −91 % | −91 % |
| `fatigue/miners_rule_100` | 219 | 128 | −42 % | −41 % |
| `fracture/paris_law_life` | 307 | 194 | −41 % | −37 % |
| `composite/progressive_failure_4ply` | 6,083 | 4,553 | −26 % | −25 % |
| `fatigue/basquin_cycles` | 104 | 94.1 | −11 % | −7 % |
| `material/temp_dependent_at_temperature` | 17.7 | 21.3 | +18 % | +21 % |
| `stress/j2` | 3.4 | 4.1 | +14 % | +19 % |
| `stress/deviatoric` | 7.3 | 8.6 | +20 % | +18 % |
| `constitutive/bilinear_hardening` | 6.6 | 7.6 | +15 % | +15 % |
| `fatigue/extract_turning_points_1000` | 16.6 | 18.0 | +9 % | +15 % |
| `stress/von_mises` | 7.8 | 8.3 | +5 % | +6 % |
| `beam/euler_buckling` | 3.1 | 3.3 | +8 % | +5 % |

The Ramberg-Osgood functions and Neuber's rule are faster because whole powers are products now, not a logarithm and an
exponential. The other 21 benches moved by 6 % or less, but for `hookes_law`, a single product: 18 ns, was 14.

## 2.1.0

Taken on 2026-12-23 with 5 to 8 other processes busy, the two versions in turn, each figure the least of 12 runs on one core. The 36
benches above moved by -5.6 to +3.3 % against 2.0.1, which is noise. New functions, which 1.2.1 does not have, in ns per call:

| Bench | First core | Second core |
|---|---:|---:|
| `bridge/bone_strength_at_rate` | 57,149 | 57,204 |
| `bridge/contact_modulus` | 2,940 | 2,954 |
| `bridge/hertz_contact_radius` | 58,180 | 57,921 |
| `bridge/hertz_peak_pressure` | 61,489 | 62,090 |
| `bridge/hertz_impact_force` | 57,578 | 57,732 |
| `bridge/mixture_hill_3` | 10,028 | 10,119 |
| `bridge/mixture_hashin_shtrikman_3` | 40,046 | 39,849 |
| `material/temp_thermal_strain` | 3,213 | 3,209 |

A cube root, a fifth root and a power of 0.06 cost most: each is a logarithm and an exponential to 335 bits.

## 2.2.0

Taken on 2026-12-23 with all 16 threads busy. Of 24 runs of each version in turn on one core, the least times still differed by
-37 to +56 %, and not alike on two cores, so they say nothing. What does not depend on the load is how many instructions a run
executes, by the processor's own counter. The 44 benches above come to 14.887 billion with 2.1.0 and with 2.2.0, and three runs
of each differ by less than 5 in 100,000.

New functions, in instructions per call, counted over 1,000 calls. The time is that count at the 90 ps per instruction that
`bridge/hertz_contact_radius` had above, an estimate and not a measurement:

| Bench | Instructions | About |
|---|---:|---:|
| `bridge/hertz_contact_radius`, to compare | 642,996 | 58 µs |
| `bridge/hertz_approach` | 649,693 | 59 µs |
| `bridge/hertz_impact_duration` | 657,902 | 59 µs |
| `bridge/hertz_peak_shear` | 2,118,696 | 191 µs |
| `bridge/hertz_yield_velocity` | 2,336,913 | 211 µs |
| `bridge/hertz_line_peak_pressure` | 97,383 | 9 µs |

The place of the greatest shear stress costs most: a sine and a cosine to 384 bits, four times over.

## 2.2.1

A cube root or a fifth root of numbers that are exact is found by Newton's steps in binary64 and settled by whole numbers, not by a
logarithm and an exponential. Taken on 2026-12-31 at a load average of 21 to 26 on 16 threads, the two versions in turn, three
runs each, the least; µs per call:

| Bench | 2.2.0 | 2.2.1 | |
|---|---:|---:|---:|
| `bridge/hertz_contact_radius` | 93.1 | 3.1 | −97 % |
| `bridge/hertz_impact_force` | 94.6 | 4.2 | −96 % |
| `bridge/hertz_approach` | 96.6 | 2.2 | −98 % |
| `bridge/hertz_impact_radius` | new | 3.0 | |

1.2.1's own record is `rust-old/bench-history.csv`.
