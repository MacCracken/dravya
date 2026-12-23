# Migrating from 1.2.1 (Rust) to 2.0.0 (Cyrius)

Everything public in 1.2.1 has a counterpart. Results differ where 1.2.1 was not accurate:
[conflicts.md](../development/conflicts.md) has both values, and [ADR 003](../adr/003-conflicts-with-1.2.1.md) the changes that
go beyond rounding. Do not compare results with 1.2.1's for equality.

## Names

| Rust | Cyrius |
|---|---|
| a module's function, `elastic::bulk_modulus(e, nu)` | `dravya_bulk_modulus(e, nu)`: the module is not in the name |
| `StressTensor`, `StrainTensor`, `TempDependentMaterial` | `DravyaStress`, `DravyaStrain`, `DravyaTempMaterial` |
| any other type, `Material` | `DravyaMaterial`, with the same fields |
| `StressTensor::uniaxial(s)` | `dravya_stress_uniaxial(&t, s)` |
| `t.von_mises()` | `dravya_stress_von_mises(&t)` |
| `t.i1()`, `t.principal_stresses()` | `dravya_stress_i1(&t)`, `dravya_stress_principal_stresses(&t, &three)` |
| `a + b`, `a - b`, `a * k` | `dravya_stress_add(&a, &b, &out)`, `_sub`, `_scale` |
| `Material::steel()` | `dravya_material_steel(&m)`; copper's and titanium's values are new |
| `m.at_temperature(t)` of a table | `dravya_temp_material_at(&table, t, &m)` |
| `StressFieldVisualization::from_values`, `FractureVisualization` .. | `dravya_stress_field_*`, `dravya_deformation_*`, `dravya_fracture_path_*`, `dravya_damage_map_*` |
| `ThermalConstraint::Biaxial` | `DRAVYA_THERMAL_BIAXIAL` |
| `==`, `to_string()`, serde | `dravya_*_eq`, `dravya_*_display`, `dravya_*_to_json`, `dravya_*_from_json` |

## Arguments and results

| Rust | Cyrius |
|---|---|
| `&[f64]` | a pointer and a count |
| `&[(f64, f64)]`, for `miners_rule` or `sn_interpolate` | a pointer to pairs, and the count of pairs |
| `Vec<T>` as a result | a `DravyaBuf`, which is **appended to**; `dravya_buf_drop` frees it |
| `[[f64; 6]; 6]` and other matrices | an array of cells, row after row |
| ply stresses, `Vec<(bottom, top)>` | two `DravyaPlyStress` for each ply, bottom first |
| `Result<T, DravyaError>` | a code, the value by pointer, and `err: *DravyaError`, which may be 0 |
| `(f64, bool)` | two results: `var stress, yields = dravya_elastic_perfectly_plastic(...)` |
| a hardening state and `apply_uniaxial(..) -> (f64, Self)` | the stress is returned, the new state goes to `out` |

## What is gone

| Rust | Now |
|---|---|
| `tol`, `max_iter` of `ramberg_osgood_stress` and `neuber_ramberg_osgood` | the root is always found |
| `n_steps` of `paris_law_life` | it was ignored |
| `progressive_failure`, which returned a tuple | `dravya_progressive_failure` is 1.2.1's `progressive_failure_detailed` |
| features `thermal`, `soorat-compat`, `logging` | the bundle `dravya-thermal.cyr`; in the core; `-D DRAVYA_LOGGING` |

## Errors

`DravyaError::InvalidParameter { .. }` is `DRAVYA_ERR_INVALID_PARAMETER`, and the others likewise. Two are new:
`DRAVYA_ERR_OUT_OF_MEMORY`, where Rust aborts, and `DRAVYA_ERR_DESERIALIZE`, which was serde's.

## JSON

Records are written as 1.2.1 wrote them and read each other's files. Numbers are read to the nearest binary64, which 1.2.1's
reader misses by a digit in about three random 17-digit numbers of ten.
