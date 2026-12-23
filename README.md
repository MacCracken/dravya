# Dravya

**Dravya** (द्रव्य, Sanskrit for "substance, matter") is the material science engine of the
[AGNOS](https://github.com/MacCracken/agnosticos) ecosystem, written in [Cyrius](https://github.com/MacCracken/cyrius).

**Every number it returns is the exact value of its formula, rounded once** to the nearest binary64. That one error limit holds
for every function, and the results are the same bits on x86_64, aarch64 and Windows
([ADR 002](docs/adr/002-one-error-limit.md)). It costs time: microseconds, not nanoseconds
([benchmarks](docs/benchmarks-rust-v-cyrius.md)).

dravya was a Rust crate up to 1.2.1. Since 2.0.0 it is a port of that to Cyrius, with all of its features. Where the two differ, both
values are in the [list of conflicts](docs/development/conflicts.md); the [migration guide](docs/guides/migration-from-rust.md)
says what became of each part.

## Features

- **Materials**: 13 presets with E, ν, yield and tensile strength, density and expansion; tables over temperature.
  [Where the numbers come from](docs/development/sources.md), and which sources are weak
- **Stress and strain**: tensors, invariants, principal stresses, von Mises, engineering and true strain
- **Elasticity**: Hooke's law and the moduli, in every direction
- **Yield**: von Mises, Tresca, Drucker-Prager
- **Beams**: deflection, bending, shear, torsion, Euler buckling, sections
- **Constitutive models**: elastic-perfectly-plastic, bilinear, Ramberg-Osgood and its inverse, isotropic, kinematic and
  combined hardening, Johnson-Cook, neo-Hookean, orthotropic solids
- **Composites**: laminate theory, ply stresses, maximum stress and strain, Tsai-Hill, Tsai-Wu, Hashin, progressive failure
- **Fracture**: stress intensity in modes I, II and III, toughness, J, Paris
- **Fatigue**: Basquin, Miner, Goodman, Gerber, Soderberg, Marin, Coffin-Manson, Neuber, ASTM E1049 rainflow counting
- **Bridges**: plain-number conversions for sharira, impetus, ushma, bijli and khanij; fields for soorat to draw
- **Thermal stress**, on [ushma](https://github.com/MacCracken/ushma)'s grids and networks: a bundle of its own

## Quick start

```cyrius
var steel: DravyaMaterial;
if (dravya_material_steel(&steel) != DRAVYA_ERR_NONE) { return 1; }
var s: DravyaStress;
dravya_stress_uniaxial(&s, 200000000.0);
fmt_float(dravya_safety_factor(&s, steel.yield_strength), 2);        # 1.25
```

[Getting started](docs/guides/getting-started.md) shows how to name dravya in a `cyrius.cyml`.

| Bundle | What it needs |
|---|---|
| `dist/dravya.cyr` | the Cyrius standard library |
| `dist/dravya-thermal.cyr` | `dravya.cyr`, and ushma with the hisab it brings |

## Consumers

impetus (collision materials), soorat (rendering from physical properties), kiran/joshua (destructible environments), ushma
(thermal expansion), sharira (biomechanics).

## License

GPL-3.0-only
