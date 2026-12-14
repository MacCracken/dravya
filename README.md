# Dravya

**Dravya** (द्रव्य — Sanskrit for "substance, matter") — material science engine for the [AGNOS](https://github.com/MacCracken/agnosticos) ecosystem.

## Features

- **Materials** — 13 handbook-verified presets (structural steel, 6061-T6 aluminum, C11000 copper, Ti-6Al-4V, soda-lime glass, rubber, C30 concrete, oak, UD carbon fiber, 304 stainless, gray cast iron, C36000 brass, HDPE) with E, ν, σ_y, σ_uts, ρ, α; validated constructor; temperature-dependent interpolation
- **Stress** — symmetric tensor (Voigt), von Mises, Tresca, closed-form principal stresses, invariants (I1/I2/I3/J2), deviatoric, octahedral shear, arithmetic ops
- **Strain** — engineering/true strain, volumetric, deviatoric, effective (equivalent) strain, arithmetic ops
- **Elasticity** — Hooke's law, bulk/shear modulus, Lamé parameters, reverse conversions (G,ν→E; K,G→E,ν), plane stress/strain moduli, P-wave modulus
- **Yield** — von Mises and Tresca yield checks and safety factors, Drucker-Prager (concrete/rock/soil) with Mohr-Coulomb conversion
- **Beams** — deflection (point load, UDL, fixed-fixed), bending/shear/torsion stress, angle of twist, Euler buckling, moment of inertia (rect, circle, hollow), polar moment, section modulus
- **Constitutive** — 6×6 isotropic stiffness/compliance, 3D Hooke's law, elastic-perfectly-plastic, bilinear, Ramberg-Osgood (forward + Newton inverse), isotropic/kinematic/combined hardening, Johnson-Cook, Neo-Hookean, orthotropic 3D
- **Composites** — lamina Q / Q̄, Classical Laminate Theory ABD matrix and inverse, ply stress transformation, max stress / max strain / Tsai-Hill / Tsai-Wu / Hashin failure, progressive ply-discount failure
- **Fracture** — Mode I/II/III stress intensity factors (center, edge, penny, finite width, crack at hole), fracture toughness checks, critical crack length, J-integral, Paris law rate and life
- **Fatigue** — Basquin (cycle and reversal forms), Miner's rule, Goodman/Gerber/Soderberg, Marin factors, Coffin-Manson, Neuber's rule, S-N interpolation, ASTM E1049 rainflow counting
- **Thermal** *(feature `thermal`)* — [ushma](https://crates.io/crates/ushma) coupling: thermal strain/stress tensors, grid and network stress fields, transient thermal stress, thermal fatigue
- **Bridges** — primitive-value conversions for sharira, impetus, ushma, bijli, and khanij
- **Soorat integration** *(feature `soorat-compat`)* — stress-field, deformation, fracture, and fatigue-damage visualization data

## Quick Start

```rust
use dravya::{material::Material, stress::StressTensor, yield_criteria};

let steel = Material::steel();
let s = StressTensor::uniaxial(200e6);
let sf = yield_criteria::safety_factor(&s, steel.yield_strength);
println!("Safety factor: {sf:.2}"); // 1.25
```

## Feature flags

| Feature | Enables |
|---|---|
| `thermal` | `thermal` module (depends on `ushma`) |
| `soorat-compat` | `integration::soorat` visualization structs |
| `logging` | `logging::init()` tracing subscriber helper |

## Dependency Stack

- [hisab](https://crates.io/crates/hisab) — numerics (matrix inverse, Newton-Raphson, `EPSILON_F64`)
- [ushma](https://crates.io/crates/ushma) — thermodynamics (optional, `thermal`)
- serde, thiserror, tracing

MSRV: Rust 1.100 (edition 2024).

## Consumers

impetus (collision materials), soorat (PBR from physical properties), kiran/joshua (destructible environments), ushma (thermal expansion), sharira (biomechanics).

## License

GPL-3.0-only
