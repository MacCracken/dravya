# Changelog

## [2.0.0] - 2026-12-22

dravya is now a Cyrius library: a port of the Rust crate 1.2.1 with all of its features. Its results are the accurate ones, and
not 1.2.1's where the two differ.

### Breaking
- **Language** - Cyrius 6.7.24 in place of Rust. The crate is frozen in `rust-old/`.
- **Names, arguments, errors** - see the [migration guide](docs/guides/migration-from-rust.md).
- **Results** - most differ from 1.2.1's in the last digits, some by much more. Every kind of difference, with both values, is
  in [conflicts.md](docs/development/conflicts.md) ([ADR 003](docs/adr/003-conflicts-with-1.2.1.md)).

### Added
- **One error limit for every function** - the exact value of the formula, rounded once, and the same bits on x86_64, aarch64
  and Windows ([ADR 002](docs/adr/002-one-error-limit.md)). 21,022 results are proved by independent exact arithmetic in
  `scripts/truth/`.
- **docs** - the list of conflicts, the [sources](docs/development/sources.md) of the constants, and better models in the
  [roadmap](docs/development/roadmap.md).
- **scripts/gates.sh** - everything that must hold; CI runs the same script.

### Changed
- **guards** - a divisor counts as zero only when it is zero: 1.2.1 took anything below 1e-12, and so gave 0 for the bulk
  modulus at ν = 0.4999999999999.
- **material** - copper and titanium have the values of a cited datasheet ([sources](docs/development/sources.md)). Copper
  C11000: E 117 → 120 GPa, yield strength 62 → 69 MPa, tensile strength 210 → 220 MPa. Ti-6Al-4V: E 114 → 113.8 GPa,
  Poisson's ratio 0.33 → 0.342.
- **fracture** - `ki_edge_crack`, `kii_edge_crack`: factor 1.12 → 1.12152225523..., the exact solution's (+0.14 %).
- **constitutive** - `ramberg_osgood_stress`, and `neuber_ramberg_osgood` in **fatigue**: no `tol` or `max_iter`; the root is
  always found.
- **fatigue**, **constitutive** - a NaN argument gives NaN in `stress_ratio`, `marin_size_factor` and
  `johnson_cook_flow_stress`, which gave ordinary numbers for some.

### Fixed
- **yield**, **constitutive** - `tresca_check` and `elastic_perfectly_plastic` said "no" exactly at yield (rounding on the way
  → exact comparison).
- **stress** - principal stresses of a bar in tension were not 0 across it (trigonometric solution → exact roots).
- **constitutive** - `neo_hookean_strain_energy` left out the volume when D1 < 1e-12, which made the energy of a stiff solid
  negative. `orthotropic_stiffness_matrix` gave a matrix for constants that no material can have; now zeros, with a warning.
- **composite** - `abd_inverse` refused thin laminates as singular (fixed threshold → exact determinant).
- **fatigue** - `extract_turning_points` lost turns whose slopes' product underflows (product → signs).
- **thermal** - the time of a transient's step added up rounding (sum → steps × dt).
- **json** - a number is read to the nearest binary64; about 29 % of random 17-digit numbers were read as a neighbour.

### Removed
- **paris_law_life** - the argument `n_steps`, which was ignored.
- **progressive_failure** - the form that returned a tuple; `dravya_progressive_failure` is 1.2.1's
  `progressive_failure_detailed`.
- **hisab** from the core; the thermal bridge still brings it, through ushma.

### Performance
- Slower by design: 6 times for `hookes_law`, about 900 in the middle of the 36 benches, 4,500 for `paris_law_life`.
  `stress/von_mises` 26 ns → 4.7 µs, `fatigue/basquin_cycles` 25 ns → 63 µs. First figures, from a busy computer:
  [all 36](docs/benchmarks-rust-v-cyrius.md).

## [1.2.1] - 2026-12-14

Toolchain and dependency refresh plus a P(-1) audit. Most items are bug fixes; several change
documented edge-case return values, and two add a public struct field (see **Breaking**).

### Breaking
Narrow source break for code that builds these structs with a struct literal. Code that uses the
constructors, or deserializes JSON written by 1.2.0, is unaffected.
- **constitutive** — `IsotropicHardening`, `KinematicHardening` and `CombinedHardening` gain a
  `plastic_strain: f64` field (`#[serde(default)]`). Migration: use `::new(..)`, or add
  `plastic_strain: 0.0` to the literal.
- **thermal** — `ThermalStepResult` gains `signed_stress: Vec<f64>`. Migration: add the field,
  holding the in-plane biaxial stress per node (or `vec![]` if it is unused).

### Changed
- **toolchain** — MSRV 1.89 → **1.100** (edition 2024 remains the latest edition). CI's MSRV job
  runs 1.100; actions bumped to `checkout@v7`, `codecov-action@v7`, `action-gh-release@v3`; tool
  installs use `--locked`; CI also runs `cargo test --no-default-features`.
- **dependencies** — hisab 1.3.0 → 1.4.0 (now `default-features = false, features = ["num"]`),
  ushma 1.3.0 → 1.4.0 (optional; `default-features = false, features = ["material", "numerical"]`),
  serde 1.0.230, thiserror 2.0.21, tracing 0.1.44, tracing-subscriber 0.3.23. Dev: criterion
  0.5 → 0.8.2 (benches use `std::hint::black_box`), serde_json 1.0.157.
- **manifest** — `license` uses the non-deprecated SPDX id `GPL-3.0-only`; dropped the redundant
  `homepage` (cargo 1.100 lints it). `deny.toml` moved to the v2 schema.
- **lib** — `#![forbid(unsafe_code)]`, enforcing what SECURITY.md already stated.
- **fatigue** — mean-stress corrections (Goodman/Gerber/Soderberg): compressive mean stress
  returns σ_a unchanged (Shigley; Gerber previously penalised compression and Goodman/Soderberg gave
  an unconservative credit); the static-failure region and a non-positive strength return
  `f64::INFINITY` (was 0.0). `basquin_cycles*` return `f64::INFINITY` for zero amplitude (was 0).
  `miners_rule` counts N ≤ 0 with n > 0 as infinite damage (was ignored). Together these make a
  static overload chain into a predicted failure instead of zero damage.
- **fatigue** — `marin_size_factor` uses current Shigley Eq. 6-20 (1.24·d^−0.107 up to 51 mm,
  1.51·d^−0.157 to 254 mm, clamped above); was the 5th-edition 1.189·d^−0.097 that extrapolated
  without bound (8% non-conservative at 200 mm). `stress_ratio` returns −∞ / 1 when σ_max = 0.
- **fracture** — `paris_law_life` is evaluated in closed form; `n_steps` is ignored and kept for
  API compatibility. Δσ ≤ 0 or C ≤ 0 → `f64::INFINITY` (was 0). `ki_center_crack_finite` uses
  Tada's ~0.1%-accurate refinement of the Feddersen secant and returns ∞ once 2a ≥ W (was NaN).
  `critical_crack_length` returns ∞ for σ ≤ 0; `fracture_stress` returns ∞ for a ≤ 0.
- **thermal** — yield checks (`find_thermal_yield_1d`, `transient_thermal_stress_1d`) use the
  biaxial constrained-plate model; `max_thermal_delta_t` is now σ_y(1 − ν)/(E|α|) (72.9 K for
  steel, was 41.7 K from a hydrostatic, non-yield criterion). `constrained_thermal_stress` keeps the
  triaxial model and returns ±∞ as ν → 0.5 (was 0).
- **composite** — `Lamina::carbon_epoxy()` strengths set to the WWFE-I T300/914C values
  (Xc 900, Yt 27, Yc 200, S12 80 MPa; were 1200/50/250/70 under a "T300/914C" label).
  `hashin_failure` fiber tension applies only for σ1 > 0 (pure shear no longer reports fiber
  failure). Any zero strength makes every Hashin mode ∞ (was NaN → "not failed").
- **constitutive** — `ramberg_osgood_stress` returns `Err(InvalidParameter)` for E ≤ 0, K ≤ 0 or
  n < 1 (E = 0 returned `Ok(0.0)`); `ramberg_osgood_strain` with K ≤ 0 returns the elastic part
  (was 0). `stiffness_matrix` and `Orthotropic3D::stiffness_matrix` return zeros (with a warning)
  for inadmissible Poisson ratios instead of an indefinite matrix. `NeoHookean::strain_energy`
  returns ∞ for J ≤ 0 (was 0); `uniaxial_stress`/`uniaxial_tangent` return 0 for λ ≤ 0.
- **bridge** — `bone_density_to_yield_strength` uses Keyak's ash-density relations with
  ρ_ash = 0.6 ρ_app (cortical bone 130 MPa, was 414 MPa). `magnetic_to_magnetostrictive_strain`
  is λ_s(B/B_sat)² clamped at saturation (the 3/2 factor gave 1.5 λ_s at saturation and grew without
  bound). `mineral_fractions_to_density` returns 0 for mismatched lengths or negative/non-finite
  fractions (was silently truncated).
- **elastic** — silent 0.0 fallbacks now log `tracing::warn!`; `plane_strain_modulus` docs say it
  is C11, not the fracture-mechanics E' = E/(1 − ν²).

### Added
- **constitutive** — `plastic_strain` state on the hardening models (see Fixed).
- **composite** — `laminate_ply_stresses` (bottom/top ply stresses from N and M through the full
  ABD inverse), `progressive_failure_detailed` + `ProgressiveFailureResult` (`converged`,
  `collapsed`, per-ply fiber/matrix flags), `hashin_failure_with_alpha` (α = 0 Hashin-Rotem),
  `HashinResult::fiber_index` / `matrix_index`, `Lamina::validate`.
- **thermal** — `ThermalConstraint` (`Uniaxial` / `Biaxial` / `Triaxial`),
  `constrained_thermal_stress_with`, `max_thermal_delta_t_with`, `ThermalStepResult::signed_stress`.
- **integration/soorat** — validated `StressFieldVisualization::try_from_values`,
  `DeformationVisualization::try_new`, `FatigueDamageMap::try_from_values`.
- **benchmarks** — 10 new: bending_stress_thin_strip, temp_dependent_at_temperature,
  paris_law_life, ki_crack_at_hole, rainflow_periodic_100, extract_turning_points_1000, hashin,
  progressive_failure_4ply, kin_hardening_cycle, ramberg_osgood_stress_n20.
- **tests** — 304 → 366 unit tests (all features), including ASTM E1049 Fig. 6, Bowie/Tada limits,
  CLT force/moment equilibrium, and independent Paris-law integration.

### Fixed
- **constitutive** — hardening return mapping used σ_trial = E·ε_total, forgetting prior plastic
  strain: re-applying the same strain hardened again (285.7 → 319.7 MPa), unloading to ε = 0.004
  gave 310 MPa instead of 85.7 MPa, and kinematic hardening had no Bauschinger reverse yield.
  Trial stress is now E(ε − ε_p) with signed ε_p tracked in the state.
- **constitutive** — Ramberg-Osgood inverse started Newton at E·ε, far above the root, and failed
  to converge for large n (n = 20, ε = 0.2); it now starts from min(E|ε|, K|ε|^(1/n)), an upper
  bound on a convex residual, and converges in a few iterations.
- **fatigue** — `rainflow_count` skipped ASTM E1049 step 5 (a range containing the starting point
  is a half cycle), so it lost the history's largest range: the standard's Fig. 6 example now
  matches the published count exactly. `rainflow_count_periodic` now rotates to the largest
  |extremum|, re-extracts turning points after the rotation, and counts full cycles only (§5.4.5).
  `extract_turning_points` dropped plateau extrema (`[0,5,5,0]` → `[0,0]`) and NaN neighbours.
- **fatigue** — `sn_interpolate` returned `None` for every input when the data was sorted
  ascending.
- **fracture** — `ki_crack_at_hole` used an approximation that gave F = 1.5 for short cracks
  (should be 3.36) and grew like √(a/r) for long ones; it now uses Tada's
  F = ½(3 − s)[1 + 1.243(1 − s)³], matching Bowie's two-crack table to ~1%.
- **fracture** — `paris_law_life` Simpson integration on a uniform grid overestimated life by up to
  ~2× for large a_f/a_i and returned NaN for slow growth (an absolute 1e-12 m/cycle cutoff); the
  closed form is exact.
- **composite** — `progressive_failure` used only A⁻¹, ignoring bending-extension coupling, which
  under-predicted ply stresses up to 5× for unsymmetric layups. It now uses the full ABD inverse and
  checks both faces of each ply. Plies that failed in one mode were never re-checked, so fiber
  failure after matrix cracking went unreported.
- **composite** — `abd_inverse` docs showed the lower-left compliance block as `b`; it is `bᵀ`.
  Failure indices propagate NaN instead of `f64::max` silently discarding it.
- **thermal** — yield detection could never fire: the triaxial constrained stress is hydrostatic
  (σ_vm = 0), so `find_thermal_yield_1d`, `time_to_yield`, `peak_thermal_stress` and
  `thermal_fatigue_damage` always reported nothing. Thermal fatigue now rainflow-counts the signed
  stress, so cycles through the stress-free temperature count.
- **thermal** — `transient_thermal_stress_1d` discarded ushma 1.4's step errors (dt ≤ 0 or NaN
  produced a frozen grid with negative/NaN times); invalid dt now returns no steps and a failed
  step stops the run with a warning.
- **beam** — every degenerate-input guard compared a dimensional quantity (I, E·I, J) to an
  absolute 1e-12, so ordinary small sections returned 0: bending stress of a 10 mm × 1 mm strip,
  torsion of a 1 mm wire, MEMS cantilever deflection. Guards now trigger only on an exact zero.
- **material** — `Material::new` accepted NaN/∞ for every field (`NaN <= 0.0` is false); it now
  rejects them, including the previously unchecked thermal expansion. `TempDependentMaterial`
  rejects non-finite temperatures and no longer misorders points.
- **integration/soorat** — `from_values` min/max used `f64::MAX`/`MIN` sentinels for empty or
  all-NaN input and let ±∞ through (which serializes to JSON `null` and fails to deserialize);
  they now cover finite values only and warn on length mismatches.

### Performance
A/B in one session: HEAD (1.2.0 code) vs 1.2.1, same compiler (rustc 1.100.1), dependencies,
criterion 0.8.2 and benchmark file; criterion median. Code unchanged by this release moved within
±5% between runs, which is the noise floor.

| Benchmark | 1.2.0 | 1.2.1 | Change |
|---|---:|---:|---|
| `fracture/paris_law_life` | 19.8 µs | 36 ns | −99.8%: closed form replaces 1000-panel Simpson |
| `constitutive/ramberg_osgood_stress_n20` | 1724 ns | 118 ns | −93%: converges (was 50 iterations then `Err`) |
| `fatigue/rainflow_100` | 1365 ns | 477 ns | −65%: O(1) starting-point index, no re-push churn |
| `fracture/ki_crack_at_hole` | 4.46 ns | 3.51 ns | −21% |
| `constitutive/stress_from_strain` | 9.03 ns | 7.50 ns | −17%: explicit `#[inline]` |
| `constitutive/ramberg_osgood_stress` | 207 ns | 186 ns | −10%: better Newton start |

Costs of correctness fixes (slower by design):

| Benchmark | 1.2.0 | 1.2.1 | Why |
|---|---:|---:|---|
| `composite/progressive_failure_4ply` | 438 ns | 2.2 µs | full ABD inverse, both ply faces, extra passes to catch fiber-after-matrix failure (a stack-only 6×6 Gauss-Jordan replaces the heap-allocating inverse to keep this down) |
| `constitutive/kin_hardening_cycle` | 14.3 ns | 30.5 ns | reverse yielding on unload is now computed |
| `fatigue/extract_turning_points_1000` | 902 ns | 1092 ns | plateau/NaN detection (independent-window fast path kept) |
| `material/temp_dependent_at_temperature` | 10.5 ns | 11.2 ns | NaN guard |
| `composite/hashin` | 3.41 ns | 4.04 ns | zero-strength guard |
| `constitutive/iso_hardening` | 2.07 ns | 2.36 ns | signed plastic strain in the state |

Degenerate-input warnings go through one `#[cold]`, out-of-line helper, so they do not block
inlining of hot paths (`stiffness_matrix` went 7.8 → 15.2 ns before this, and is back to 8.0 ns).

### Security
- **material** — `TempDependentMaterial` deserialization goes through `new`, so untrusted JSON with
  an empty `points` table can no longer construct a value that panics on `at_temperature`.

## [1.2.0]

### Added
- **bridge** — bijli (piezoelectric stress, magnetostrictive strain), khanij (mineral fractions to density, grain size to toughness)
- **integration/soorat** — feature-gated `soorat-compat` module with visualization data structures: `StressFieldVisualization` (scalar heatmap), `DeformationVisualization` (displacement field with display scaling), `FractureVisualization` (crack path with SIF), `FatigueDamageMap` (damage fraction grid)

### Updated
- hisab 1.1.0 -> 1.3.0, ushma 1.0.0 -> 1.3.0, zerocopy 0.8.47 -> 0.8.48

## [1.1.0]

### Added
- **bridge** — cross-crate primitive-value bridges for sharira (bone density to Young's modulus, bone yield strength, tendon stress, tendon force, bone safety factor, impact fracture volume), impetus (collision contact stress, velocity to strain rate), ushma (thermal strain, thermal gradient to stress)

## [1.0.0] - 2026-03-26

### Performance
- **stress** — principal stresses: 860 ns -> 90 ns (9.6x faster) via closed-form Lode angle solver replacing iterative Jacobi eigenvalue decomposition with heap allocations
- **stress** — max_shear: 868 ns -> 90 ns (9.6x faster) — same improvement, propagated
- **fatigue** — rainflow: 1900 ns -> 1533 ns (19% faster) via O(1) pop/push replacing O(n) Vec::remove
- **material** — `Material::name` changed from `String` to `Cow<'static, str>`, eliminating heap allocation for presets and temperature interpolation

### Added
- **material** — `ultimate_tensile_strength` field on `Material`, convenience methods `shear_modulus()`, `bulk_modulus()`, `lame_lambda()`, `thermal_strain()`, `thermal_stress()`; `Default` and `Display` trait implementations
- **stress** — deviatoric stress tensor, stress invariants I1/I2/I3, J2 deviatoric invariant, octahedral shear stress, hydrostatic/pure_shear constructors, `Add`/`Sub`/`Mul` arithmetic, `scale()`, `Default`/`Display`/`PartialEq` traits
- **strain** — deviatoric strain, effective (von Mises equivalent) strain, `Add`/`Sub`/`Mul` arithmetic, `scale()`, `Default`/`Display`/`PartialEq` traits; documented Voigt shear convention
- **elastic** — reverse conversions: `youngs_from_shear`, `youngs_from_bulk_shear`, `poisson_from_bulk_shear`; plane stress/strain moduli; P-wave modulus; `shear_modulus` division-by-zero guard
- **beam** — distributed-load deflections (cantilever UDL, simply-supported UDL), fixed-fixed beam deflection, transverse shear stress (`VQ/Ib`), torsional stress and angle of twist, Euler critical buckling load, hollow circular/rectangular moment of inertia, polar moment of inertia, section modulus for circular sections
- **yield_criteria** — Tresca safety factor, Drucker-Prager yield check with Mohr-Coulomb parameter conversion (for concrete, rock, soil)
- **fatigue** — reversal-based Basquin form (`basquin_cycles_reversals`), Goodman/Gerber/Soderberg mean-stress corrections, stress ratio and amplitude/mean decomposition helpers; endurance limit 700 MPa cap
- **error** — `DivisionByZero` and `InvalidParameter` variants; `Clone` derive
- **constitutive** — new module: isotropic stiffness matrix C and compliance matrix S (6x6 Voigt), `stress_from_strain` / `strain_from_stress` (generalized 3D Hooke's law), elastic-perfectly-plastic uniaxial model, bilinear hardening with tangent modulus, Ramberg-Osgood nonlinear stress-strain (forward + Newton-Raphson inverse)
- **fracture** — new module: Mode I stress intensity factors (center crack infinite/finite, edge crack, penny-shaped, crack at hole/Bowie), fracture toughness check, critical crack length, fracture stress, KIc from energy release rate, Paris law crack growth rate and life prediction
- **fatigue** — Coffin-Manson low-cycle fatigue (strain-life equation, transition life), Marin endurance limit modification factors (surface finish, size, reliability, corrected endurance)
- **composite** — new module: `Lamina` type with orthotropic properties and presets (carbon/epoxy, glass/epoxy), reduced stiffness Q and transformed Q-bar matrices, Classical Laminate Theory ABD matrix and inverse, ply stress transformation, failure criteria (max stress, Tsai-Hill, Tsai-Wu with custom f* interaction parameter)
- **material** — 4 new presets: stainless steel 304, gray cast iron, brass C36000, HDPE (13 total)
- **thermal** — new module (feature-gated `thermal`): ushma coupling with `Material`-to-`ThermalMaterial` conversion, thermal strain/stress tensors, constrained thermal stress, mechanical strain extraction, 1D/2D thermal grid stress field computation, thermal yield detection, max safe temperature change
- **constitutive** — Johnson-Cook rate-dependent plasticity (with copper/4340/Ti-6Al-4V presets), Neo-Hookean hyperelasticity (strain energy, uniaxial stress/tangent), orthotropic 3D stiffness tensor (9 independent constants)
- **composite** — Hashin 2D failure criterion (4 modes: fiber/matrix tension/compression), maximum strain failure criterion, progressive failure analysis (ply discount with Hashin), ABD inverse, custom f* for Tsai-Wu
- **fatigue** — rainflow periodic variant for repeating signals, turning point extraction utility
- **benchmarks** — 12 new benchmarks: max_shear, j2, deviatoric, euler_buckling, safety_factor, basquin_cycles, miners_rule_100, goodman_correction, effective_strain, stress_from_strain, stiffness_matrix, elastic_perfectly_plastic

### Changed
- **stress** — principal stress solver: closed-form Lode angle method (zero-alloc, 9.6x faster than Jacobi); von Mises refactored through J2 invariant
- **material** — `Material::name` type changed from `String` to `Cow<'static, str>`
- **error** — `ComputationError(String)` replaced with `SolverNoConvergence { method, iterations }` (no heap allocation)
- **all modules** — epsilon guards now use `hisab::EPSILON_F64` (1e-12) instead of `f64::EPSILON`; silent 0.0 fallbacks now emit `tracing::warn!`
- **lib.rs** — expanded re-exports: 100+ items now accessible from crate root

### Fixed
- **material** — copper yield strength corrected: 210 MPa -> 62 MPa (annealed C11000); concrete yield_strength corrected: 3 MPa -> 30 MPa (compressive strength); titanium density: 4507 -> 4430 kg/m^3; carbon fiber UTS: 3500 -> 1800 MPa (composite, not bare fiber); rubber CTE: 200e-6 -> 120e-6; aluminum CTE: 23e-6 -> 23.6e-6; added alloy/condition documentation to all preset names
- **fatigue** — `basquin_cycles` now guards against negative stress amplitude (was NaN); `endurance_limit_estimate` caps at 700 MPa per standard practice
- **elastic** — `shear_modulus` now guards against v = -1.0 (division by zero)
- **logging** — `init()` uses `try_init()` to avoid panic on double-call

## [0.1.0] - 2026-03-25

### Added
- **material** — 9 engineering material presets with full mechanical properties (steel, aluminum, copper, titanium, glass, rubber, concrete, oak, carbon fiber)
- **stress** — symmetric tensor (Voigt notation), von Mises equivalent stress, Tresca max shear, principal stresses, hydrostatic stress
- **strain** — engineering strain, true (logarithmic) strain, volumetric strain tensor
- **elastic** — Hooke's law, bulk/shear modulus, Lame parameters, inverse Hooke
- **yield_criteria** — von Mises/Tresca yield checks, safety factor
- **beam** — cantilever/simply-supported deflection, bending stress, moment of inertia (rectangular, circular), section modulus
- **fatigue** — Basquin's law (cycles to failure), Miner's rule (cumulative damage), endurance limit estimation
