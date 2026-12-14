# Dravya Roadmap

## Status
**v1.2.1** — API stable. 15 modules (incl. `bridge`, `integration::soorat`), 366 unit + 10 integration tests (all features), 36 benchmarks, zero panics, `#![forbid(unsafe_code)]`. MSRV 1.100. Second P(-1) audit (1.2.1) fixed hardening return mapping, ASTM rainflow conformance, CLT coupling in progressive failure, thermal yield detection, Paris-law integration, crack-at-hole SIF, and small-section beam guards.

## Completed (P(-1) Hardening)
- Material property verification against engineering handbooks
- Stress invariants (I1, I2, I3, J2), deviatoric stress, octahedral shear
- Strain deviatoric and effective (von Mises equivalent) strain
- Elastic constant reverse conversions and plane stress/strain moduli
- Drucker-Prager yield criterion for pressure-dependent materials
- Beam distributed loads, torsion, Euler buckling, hollow sections
- Goodman/Gerber/Soderberg mean-stress corrections
- Tensor arithmetic (Add, Sub, Mul)
- Thermal strain/stress on Material
- hisab integration (eigen_symmetric for principal stresses, EPSILON_F64)

## Future Features (demand-gated)

### Plasticity
- ~~Bilinear hardening model~~ done
- ~~Power-law hardening (Ramberg-Osgood)~~ done
- ~~Isotropic/kinematic hardening~~ done (isotropic, kinematic/Prager, combined)

### Fracture Mechanics
- ~~Stress intensity factor (KI)~~ done (center/edge/penny/finite-width/hole geometries)
- ~~Fracture toughness (KIc)~~ done (check, critical crack length, energy release)
- ~~Crack growth (Paris law)~~ done (rate + life prediction)
- ~~Stress intensity factors KII, KIII (mode II/III)~~ done
- ~~J-integral~~ done (from SIFs, mode I, mixed-mode, K-from-J roundtrip)

### Composites
- ~~Classical laminate theory~~ done (ABD matrix from ply layup)
- ~~Ply failure criteria (Tsai-Hill, Tsai-Wu)~~ done (+ max stress)
- ~~Laminate stiffness matrices~~ done (Q, Q-bar, ABD)

### Thermal
- ~~ushma coupling for transient thermal analysis~~ done (feature-gated `thermal` module)

### Fatigue (advanced)
- ~~Coffin-Manson low-cycle fatigue~~ done
- ~~Rainflow cycle counting~~ done
- ~~SN curve interpolation from tabulated data~~ done (log-log interpolation)
- ~~Marin endurance limit modification factors~~ done
- ~~Neuber's rule for notch effects~~ done (product + Ramberg-Osgood solver)

### Constitutive (advanced)
- ~~Generalized 3D Hooke's law (stiffness/compliance matrices)~~ done
- ~~Stress-strain tensor conversion via constitutive law~~ done
- ~~Elastic-perfectly-plastic model~~ done
- ~~Ramberg-Osgood nonlinear stress-strain~~ done
- ~~Bilinear hardening (elastic-plastic with tangent modulus)~~ done
- ~~Temperature-dependent material properties~~ done (TempDependentMaterial with linear interpolation)

## Cross-Crate Bridges (done in 1.1.0 / 1.2.0)

- [x] `bridge.rs` module — primitive-value conversions for cross-crate material science
- [x] **sharira bridge**: bone density → E and yield (Carter-Hayes, Keyak), tendon stress/force, bone safety factor, impact fracture volume
- [x] **impetus bridge**: collision force (N), contact area (m²) → stress (Pa); impact velocity → strain rate (1/s)
- [x] **ushma bridge**: thermal strain; thermal gradient → stress scale
- [x] **bijli bridge**: E-field (V/m) → piezoelectric stress; magnetic flux (T) → magnetostrictive strain
- [x] **khanij bridge**: mineral fractions → density; grain size → toughness scale
- [ ] ushma: temperature (K) → Young's modulus scaling (thermal softening) — use `TempDependentMaterial` until demanded
- [ ] khanij: mineral composition → bulk stiffness (Voigt/Reuss/Hill bounds)

## Soorat Integration (done in 1.2.0)

- [x] `integration/soorat.rs` module — feature-gated `soorat-compat`
- [x] **Stress/strain field** heatmap data (`StressFieldVisualization`)
- [x] **Deformed geometry** (`DeformationVisualization`)
- [x] **Fracture surface** (`FractureVisualization`)
- [x] **Fatigue map** (`FatigueDamageMap`)
- [x] Validated `try_*` constructors (1.2.1)

## Backlog (from the 1.2.1 audit, demand-gated)

- **fracture** — single crack at a hole (Bowie one-crack table; current fit is the symmetric pair); geometry factor Y in `critical_crack_length` / `paris_law_life`
- **composite** — `try_abd_matrix` rejecting non-positive ply thickness; verify the WWFE-I T300/914C strengths against Soden, Hinton & Kaddour (1998) Table 1
- **constitutive** — 3D J2 radial return for the hardening models (currently uniaxial)
- **thermal** — let grid/network stress functions take a `ThermalConstraint` (they return the triaxial tensor today)

## v2.0 candidates (breaking — collect, don't ship piecemeal)

- `transient_thermal_stress_1d` → `Result<Vec<_>>` (ushma step errors are logged and stop the run today)
- `progressive_failure` → return `ProgressiveFailureResult` (the tuple form cannot report convergence)
- soorat `from_values` / `new` → make the validated `try_*` constructors the only ones
- `#[non_exhaustive]` on public data structs that are likely to grow (hardening states, `ThermalStepResult`)
- `Material::thermal_stress` → signed (−E·α·ΔT) to match the `thermal` module

## v1.0.0 Criteria — MET (historical)
- API frozen
- Zero unwrap/panic in library code
- 243 tests (233 unit + 10 integration)
- 26 golden benchmarks captured
- All cleanliness gates pass (fmt, clippy, audit, deny, doc)
