# dravya roadmap

What is done is in the [changelog](../../CHANGELOG.md); how things stand is in [state.md](state.md). This page has only what is
left to do.

- **A minor release has one theme**, and the numbers below are an order, not a promise: whoever needs a later one first can have
  it first.
- **A better model is a new function beside the old one**, unless the old one is not what its source says. The models of today
  are published simplifications, computed exactly as published: what limits the result is the model.
- **Every new function starts with its truth** ([CONTRIBUTING](../../CONTRIBUTING.md)) and keeps the one error limit
  ([ADR 002](../adr/002-one-error-limit.md)).

| Release | Theme |
|---|---|
| [2.1.x](#21x---upkeep) | upkeep: weak sources, figures from an idle computer, real hardware |
| [2.2.x](#22x---contact-and-impact) | contact and impact, further |
| [2.3.x](#23x---cracks) | cracks |
| [2.4.x](#24x---fatigue) | fatigue |
| [2.5.x](#25x---plasticity-and-rubber) | plasticity and rubber |
| [2.6.x](#26x---composites) | composites |
| [2.7.x](#27x---beams-and-columns) | beams and columns |
| [2.8.x](#28x---heat) | heat |
| [2.9.x](#29x---bone-fields-and-rock) | bone, fields and rock |
| [2.10.x](#210x---a-better-kernel) | a better kernel |

## 2.1.x - Upkeep

- **The weak spots among the sources** ([sources.md](sources.md)): brass's Poisson's ratio, rubber's and oak's expansion.
- **Benchmarks on an idle computer**, to replace the [first figures](../benchmarks-rust-v-cyrius.md).
- **A run on real ARM and Windows hardware.** So far they are emulated, by qemu and wine.
- **The thermal bundle's false alarm**: `cyrius distlib --all` ends with 1 because it checks that bundle without the core and
  ushma. That is for Cyrius to mend, not for dravya.
- **Consumers**: kiran still names the Rust crate, 1.2. impetus, soorat, ushma, sharira, bijli and khanij are in Cyrius now, and
  none of them uses dravya yet. [ADR 004](../adr/004-who-owns-a-bridge.md) says on which side each bridge goes. dravya needs
  Cyrius 6.7.24, and all of them but khanij pin 6.7.18.

## 2.2.x - Contact and impact

2.2 has Hertz's contact of spheres with its approach, where and when it begins to yield, the greatest force and the duration of an
elastic impact, and the strip of two cylinders.

| Model today | What it leaves out | A better one |
|---|---|---|
| `hertz_yield_pressure` and what follows from it: spheres | cylinders, which yield at another pressure and, for ν below 0.194, on the surface | Green's critical values for a line contact |
| `hertz_impact_force`: an elastic impact | what a ball does that yields | a contact that is elastic and then plastic |
| Hertz's circle and strip | other curvatures: a ball in a groove, crossed cylinders | the elliptic contact |
| a flat that is thick | a pane or a sheet, which bends away | Zener's impact on a plate |
| yielding | glass and concrete, which crack at the circle's edge | the tension there, (1 - 2ν) p₀ / 3, as a function, and what it takes for a crack |
| no adhesion | small and soft bodies, rubber among them | Johnson-Kendall-Roberts, Derjaguin-Muller-Toporov |

## 2.3.x - Cracks

| Model today | What it leaves out | A better one |
|---|---|---|
| `ki_center_crack_finite`: Tada's fit | about 0.1 % | Isida's series |
| `ki_crack_at_hole`: Schijve's fit | about 0.3 %, and only two equal cracks | his Eqs. 4 and 6 for one crack, within 0.5 % |
| `critical_crack_length`, `paris_law_life`: a center crack in an infinite plate | the geometry | a factor Y, constant or of the crack length |
| `paris_law_rate`: Paris | threshold, stress ratio, toughness | Walker, Forman, NASGRO |
| `kic_from_energy_release` and J: plane strain | plane stress and what is between | a choice of state |

## 2.4.x - Fatigue

| Model today | What it leaves out | A better one |
|---|---|---|
| `rainflow_count` with Goodman | plastic mean stress | Smith-Watson-Topper, Morrow |
| `miners_rule` | the order of loads | Corten-Dolan, or a double linear rule |
| `neuber_ramberg_osgood` | overestimates strain in plane strain | Glinka's energy density |
| `marin_reliability_factor`: 1 - 0.08 z | a scatter that is always 8 % | the coefficient of variation as an argument |
| `marin_size_factor`: Shigley Eq. 6-20 | anything but rotating bending of a round bar | the effective diameter of other sections |
| `endurance_limit_estimate`: half the strength, up to 700 MPa | the material | a measured limit |

## 2.5.x - Plasticity and rubber

The largest of these: J2 plasticity comes first, and alone.

| Model today | What it leaves out | A better one |
|---|---|---|
| Hardening models: uniaxial | 3D stress | J2 plasticity with radial return |
| Prager's linear kinematic hardening | the curve of a real loop | Armstrong-Frederick, Chaboche |
| `johnson_cook_flow_stress` | history, and rates past 10^4 /s | Zerilli-Armstrong, MTS |
| Neo-Hookean, incompressible in tension | large stretch | Mooney-Rivlin, Ogden |

## 2.6.x - Composites

| Model today | What it leaves out | A better one |
|---|---|---|
| `hashin_failure`: S_T = Yc / 2 (Hashin 1980) | the measured transverse shear strength | S_T as a property; Puck, LaRC05 |
| `tsai_wu_failure_index`: F12* = -1/2 | measured interaction | a biaxial test's value; `_custom` already takes one |
| `progressive_failure`: Tan's fixed factors, from AS4/3502 | other materials, how damage grows, and Hashin's alpha | alpha as an argument; energy-based degradation |
| laminate theory (Kirchhoff) | transverse shear | first-order shear deformation (Reissner-Mindlin) |
| `ply_new`, which takes what it is given | a ply without a thickness | a constructor that refuses it |

## 2.7.x - Beams and columns

| Model today | What it leaves out | A better one |
|---|---|---|
| `euler_buckling_load` | short columns | Johnson's parabola |
| Beams: Euler-Bernoulli | shear of a short beam | Timoshenko |
| `bending_stress`, `torsional_stress`, each by itself | a shaft that is bent and twisted | their sum as a stress tensor |

## 2.8.x - Heat

2.1 lets the caller choose how a body is held, and gives a table over temperature its strain and its held stress.

| Model today | What it leaves out | A better one |
|---|---|---|
| each node of a grid is held by itself | bodies that are free, or bend | a free plate and a held bar in equilibrium: the mean and the linear part of the temperature taken off |
| grids and histories of one material | properties that change with temperature | the same functions for a `DravyaTempMaterial` |
| `temp_material_at`: straight lines between points | the curve between points | monotone cubics |
| `transient_thermal_stress_1d`: ushma's steps, one dimension | runs that a program steps itself | recording a grid as it is; two dimensions once ushma steps them |

- **Without ushma**: the functions for a single state need no grid, and could be in the core.
- **Structural steel over temperature**, a ready table from EN 1993-1-2.

## 2.9.x - Bone, fields and rock

| Model today | What it leaves out | A better one |
|---|---|---|
| bone's modulus and strength: Carter and Hayes | the site and the direction | Morgan's relations by site |
| `bone_density_to_yield_strength`: ash density = 0.6 of the apparent | trabecular bone, measured at 0.46 +- 0.10 in one of two sets of specimens | the ash density as an argument |
| no bone among the materials | strength in tension, which is lower | a cited preset |
| `magnetic_to_magnetostrictive_strain`: (B / Bs)^2 along the field | hysteresis, stress, other directions | Jiles-Atherton; the strain as a tensor |
| `e_field_to_piezo_stress`: one constant | the directions of a crystal | the piezoelectric matrix |
| `grain_size_to_toughness_scale`: d^-1/2 | the material's constants | Hall-Petch with sigma_0 and k |
| Drucker-Prager through the outer corners | rock pressed from two sides, which it takes for too strong | a safety factor by Mohr-Coulomb |

## 2.10.x - A better kernel

Today the kernel carries more bits than it needs, and ADR 002 says how close to a tie or to 0 a result may lie before that is
not enough. Better: every number carries a bound on its own error. Each rounding and each "this is 0" is then proved or refused
at run time, and a refusal computes again with more bits. That would remove the limits that ADR 002 lists.

It adds nothing that a caller sees, and changes no result that is right today, so it can move forward to any place in this order.

## Not to be done

- Raising the error limit, or making it depend on the function ([ADR 002](../adr/002-one-error-limit.md)).
- **A restitution or a friction coefficient from a material.** They belong to a pair of surfaces and to a speed, and no formula
  gives them from E, ν and a strength.
- **A color or a roughness from a material**, for the same reason: they are of its surface.
- **A bundle that needs khanij, soorat, impetus, sharira or bijli** ([ADR 004](../adr/004-who-owns-a-bridge.md)).
