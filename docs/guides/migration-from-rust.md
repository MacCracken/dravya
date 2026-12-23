# Migrating from 1.2.1 (Rust) to 2.0 (Cyrius)

Every public function and type of 1.2.1 has a counterpart. Results differ where 1.2.1 was not accurate:
[conflicts.md](../development/conflicts.md) has both values, and [ADR 003](../adr/003-conflicts-with-1.2.1.md) the changes that
go beyond rounding. Do not compare results with 1.2.1's for equality.

## Names

| Rust | Cyrius |
|---|---|
| a module's function, `elastic::bulk_modulus(e, nu)` | `dravya_bulk_modulus(e, nu)`: the module is not in the name |
| `StressTensor`, `StrainTensor`, `TempDependentMaterial` | `DravyaStress`, `DravyaStrain`, `DravyaTempMaterial` |
| any other type, `Material` | `DravyaMaterial`, with the same fields but for these: a name is `name`, `name_len` and `name_owned`; `dimensions` is `nx` and `ny`; `origin` is `origin_x` and `origin_y`; a tensor's `components` are `xx` to `xz` |
| `StressTensor::uniaxial(s)` | `dravya_stress_uniaxial(&t, s)` |
| `t.von_mises()` | `dravya_stress_von_mises(&t)` |
| `t.i1()`, `t.principal_stresses()` | `dravya_stress_i1(&t)`, `dravya_stress_principal_stresses(&t, &three)` |
| `a + b`, `a - b`, `a * k` | `dravya_stress_add(&a, &b, &out)`, `_sub`, `_scale` |
| `Material::steel()` | `dravya_material_steel(&m)`; the values of all but steel are new ([sources](../development/sources.md)) |
| `HashinResult`'s and `Orthotropic3D`'s methods | `dravya_hashin_*`, `dravya_orthotropic_*` |
| `logging::init()` | `dravya_log_init()` |
| `at_temperature(t)`, `temperature_range()` of a table | `dravya_temp_material_at(&table, t, &m)`, `dravya_temp_material_range(&table)` |
| `strain.effective_strain()` | `dravya_strain_effective(&strain)` |
| `StressFieldVisualization::from_values`, `FractureVisualization` .. | `dravya_stress_field_*`, `dravya_deformation_*`, `dravya_fracture_path_*`, `dravya_damage_map_*` |
| `ThermalConstraint::Biaxial` | `DRAVYA_THERMAL_BIAXIAL` |
| `==`, `to_string()`, serde | `dravya_*_eq`, `dravya_*_display`, `dravya_*_to_json`, `dravya_*_from_json` |

## Arguments and results

| Rust | Cyrius |
|---|---|
| `&[f64]` | a pointer and a count |
| `&[(f64, f64)]`, for `miners_rule` or `sn_interpolate` | a pointer to pairs, and the count of pairs |
| `Vec<T>` as a result | a `DravyaBuf`, which is **appended to**: `dravya_buf_init(&b, 0)` before, `dravya_buf_drop(&b)` after |
| `Option<T>` | 1 and the value at `out`, or 0 |
| `Option<usize>`, as in `first_yield_node` | the index, or -1 |
| `[[f64; 6]; 6]` and other matrices | an array of cells, row after row |
| ply stresses, `Vec<(bottom, top)>` | two `DravyaPlyStress` for each ply, bottom first |
| `AbdMatrix { a, b, d }` | 27 f64s: a, b and d, 3x3 each, row after row |
| `ThermalStepResult` | `DravyaThermalStep`, with the same fields; `first_yield_node` is -1 for none |
| `Result<T, DravyaError>` | a code, the value by pointer, and `err: *DravyaError`, which may be 0 |
| `(f64, bool)` | two results: `var stress, yields = dravya_elastic_perfectly_plastic(...)` |
| a hardening state and `apply_uniaxial(..) -> (f64, Self)` | the stress is returned, the new state goes to `out` |

## Degradation factors

`DegradationFactors { fiber, matrix }` has four factors now, because its source has: `fiber_tension`, `fiber_compression`,
`matrix_tension` and `matrix_compression`. A program that names the old fields does not compile. The fiber's factors apply to E1
and ν12, no longer to E2 and G12. To come near to 1.2.1, set both of the fiber's to its `fiber` and both of the matrix's to its
`matrix`:

```cyrius
var d: DravyaDegradationFactors;
dravya_degradation_factors_default(&d);            # Tan's: 0.07, 0.14, 0.2, 0.4
d.fiber_compression = 0.07;                        # 1.2.1's
d.matrix_tension = 0.14;
d.matrix_compression = 0.14;
```

## What is gone

| Rust | Now |
|---|---|
| `tol`, `max_iter` of `ramberg_osgood_stress` and `neuber_ramberg_osgood` | the root is always found |
| `n_steps` of `paris_law_life` | it was ignored |
| `progressive_failure`, which returned a tuple | `dravya_progressive_failure` is 1.2.1's `progressive_failure_detailed` |
| `==` of `HashinResult` and `AbdMatrix` | compare the numbers yourself |
| `.clone()` | `dravya_material_clone`, `dravya_temp_material_clone`; copy a record of numbers as bytes. Not so one that owns memory, such as a soorat record, a progressive failure result or a thermal step: both copies would free the same memory. Build it again |
| features `thermal`, `soorat-compat`, `logging` | the bundle `dravya-thermal.cyr`; in the core; `-D DRAVYA_LOGGING` |

## Errors

`DravyaError::InvalidParameter { .. }` is `DRAVYA_ERR_INVALID_PARAMETER`, and the others likewise. Two are new:
`DRAVYA_ERR_OUT_OF_MEMORY`, where Rust aborts, and `DRAVYA_ERR_DESERIALIZE`, which was serde's.

## JSON

Records are written as 1.2.1 wrote them and read each other's files. Numbers are read to the nearest binary64, which 1.2.1's
reader misses by a digit in about three random 17-digit numbers of ten.
