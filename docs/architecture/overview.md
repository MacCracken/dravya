# Dravya Architecture

```
dravya
├── material.rs       — 13 engineering material presets, validated constructor, temperature-dependent interpolation
├── stress.rs         — Symmetric stress tensor, von Mises, principals (closed-form), invariants (I1/I2/I3/J2), deviatoric, arithmetic
├── strain.rs         — Engineering/true strain, volumetric, deviatoric, effective strain, arithmetic
├── elastic.rs        — Hooke's law, bulk/shear modulus, Lamé, reverse conversions, plane stress/strain
├── yield_criteria.rs — von Mises/Tresca yield, safety factors, Drucker-Prager
├── beam.rs           — Deflection (point/UDL/fixed), bending/shear/torsion stress, Euler buckling, section properties
├── composite.rs      — Lamina stiffness (Q, Q-bar), CLT ABD matrix and ply stresses, max stress/strain, Tsai-Hill/Tsai-Wu/Hashin, progressive failure
├── constitutive.rs   — Stiffness/compliance matrices, EPP, bilinear, Ramberg-Osgood, hardening, Johnson-Cook, Neo-Hookean, orthotropic
├── fracture.rs       — Stress intensity factors (modes I/II/III), fracture toughness, J-integral, Paris law crack growth
├── fatigue.rs        — Basquin, Miner, endurance limit, Marin, Goodman/Gerber/Soderberg, Coffin-Manson, Neuber, rainflow
├── thermal.rs        — Ushma coupling: thermal strain/stress (uniaxial/biaxial/triaxial constraint), grid/network bridging, transient stress (feature: thermal)
├── bridge.rs         — Primitive-value bridges for sharira, impetus, ushma, bijli, khanij
├── integration/
│   └── soorat.rs     — Visualization data for soorat rendering (feature: soorat-compat)
├── error.rs          — DravyaError enum, Result alias
└── logging.rs        — Optional tracing subscriber init (feature: logging)
```

## Dependencies

- **hisab** (`num` feature) — matrix inverse (ABD), Newton-Raphson (Ramberg-Osgood, Neuber), EPSILON_F64 constant
- **ushma** (optional, `material` + `numerical` features) — thermal grids and networks for the `thermal` module
- **serde** — serialization for Material, TempDependentMaterial (validated on deserialize), StressTensor, StrainTensor
- **thiserror** — error derive
- **tracing** — structured logging events

## Consumers

- **impetus** — collision materials, wave speeds
- **soorat** — PBR from physical properties
- **kiran/joshua** — destructible environments (Drucker-Prager for brittle materials)
- **ushma** — thermal expansion coupling
- **sharira** — bone/tendon biomechanics via `bridge`
