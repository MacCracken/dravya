# dravya roadmap

What is done is in the [changelog](../../CHANGELOG.md); how things stand is in [state.md](state.md).

## Next

- **Values without a source** ([sources.md](sources.md), *Open*): the E-glass/epoxy lamina, gray cast iron's yield strength, the
  degradation factors 0.07 and 0.14, Tada's two fits against the handbook, and the presets with typical values.
- **Benchmarks on an idle computer**, to replace the [first figures](../benchmarks-rust-v-cyrius.md).
- **Consumers**: impetus, soorat, kiran/joshua, ushma and sharira still use the Rust crate.

## Better models

These models are published simplifications. The port computes each exactly as published; what limits the result is the model.
A better one is a new function beside the old, so that nobody's numbers change silently.

| Model today | What it leaves out | A better one |
|---|---|---|
| `ki_center_crack_finite`: Tada's fit | about 0.1 % | Isida's series |
| `ki_crack_at_hole`: Tada's fit | about 1 % of Bowie's table, and only two cracks | the integral equation solved; Bowie's one-crack case |
| `critical_crack_length`, `paris_law_life`: a center crack in an infinite plate | the geometry | a factor Y, constant or of the crack length |
| `paris_law_rate`: Paris | threshold, stress ratio, toughness | Walker, Forman, NASGRO |
| `kic_from_energy_release` and J: plane strain | plane stress and what is between | a choice of state |
| `hashin_failure`: S_T = Yc / 2 (Hashin 1980) | the measured transverse shear strength | S_T as a property; Puck, LaRC05 |
| `tsai_wu_failure_index`: F12* = -1/2 | measured interaction | a biaxial test's value; `_custom` already takes one |
| `progressive_failure`: fixed factors, uncited | how damage grows | energy-based degradation |
| laminate theory (Kirchhoff) | transverse shear | first-order shear deformation (Reissner-Mindlin) |
| `marin_reliability_factor`: 1 - 0.08 z | a scatter that is always 8 % | the coefficient of variation as an argument |
| `marin_size_factor`: Shigley Eq. 6-20 | anything but rotating bending of a round bar | the effective diameter of other sections |
| `endurance_limit_estimate`: half the strength, up to 700 MPa | the material | a measured limit |
| `miners_rule` | the order of loads | Corten-Dolan, or a double linear rule |
| `rainflow_count` with Goodman | plastic mean stress | Smith-Watson-Topper, Morrow |
| `neuber_ramberg_osgood` | overestimates strain in plane strain | Glinka's energy density |
| Hardening models: uniaxial | 3D stress | J2 plasticity with radial return |
| Prager's linear kinematic hardening | the curve of a real loop | Armstrong-Frederick, Chaboche |
| `johnson_cook_flow_stress` | history, and rates past 10^4 /s | Zerilli-Armstrong, MTS |
| Neo-Hookean, incompressible in tension | large stretch | Mooney-Rivlin, Ogden |
| `euler_buckling_load` | short columns | Johnson's parabola |
| Beams: Euler-Bernoulli | shear of a short beam | Timoshenko |
| `bone_density_to_youngs_modulus`: Carter and Hayes | the site, the direction, the strain rate | Morgan's relations by site; the rate as an argument |
| `bone_density_to_yield_strength`: ash density = 0.6 of the apparent | trabecular bone, measured at 0.46 +- 0.10 | the ash density as an argument |
| `magnetic_to_magnetostrictive_strain`: (B / Bs)^2 | hysteresis, stress | Jiles-Atherton |
| `grain_size_to_toughness_scale`: d^-1/2 | the material's constants | Hall-Petch with sigma_0 and k |
| `temp_material_at`: straight lines between points | the curve between points | monotone cubics |

## New features, when someone needs them

- **thermal** - the grid and network functions take a constraint (they return the state held in all directions)
- **ushma** - Young's modulus from temperature by itself; until then `DravyaTempMaterial`
- **khanij** - stiffness of a mineral mixture: Voigt, Reuss, Hill and Hashin-Shtrikman bounds
- **composite** - an error for a ply that has no thickness

## Not to be done

Raising the error limit, or making it depend on the function ([ADR 002](../adr/002-one-error-limit.md)).
