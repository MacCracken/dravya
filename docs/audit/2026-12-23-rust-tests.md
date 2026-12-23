# The 376 tests of 1.2.1, and what checks the same here

Each `#[test]` of `rust-old/` was read, and compared with the suites of 2.0.0 one by one. Proved rows are those of
`tests/golden/`, which hold a function to its exact value, bit for bit. Where 2.0.0 had no check for a test, or not for all of
it, 2.0.1 has one. Names are without `dravya_`.

| File | Tests | Checked since 2.0.0 | Checked since 2.0.1 | Differs on purpose |
|---|---|---|---|---|
| beam.rs | 17 | 17 | 0 | 0 |
| bridge.rs | 24 | 23 | 1 | 0 |
| elastic.rs | 17 | 17 | 0 | 0 |
| constitutive.rs | 68 | 62 | 5 | 1 |
| composite.rs | 46 | 30 | 16 | 0 |
| error.rs | 5 | 3 | 2 | 0 |
| strain.rs | 17 | 13 | 4 | 0 |
| yield_criteria.rs | 10 | 10 | 0 | 0 |
| stress.rs | 17 | 17 | 0 | 0 |
| fatigue.rs | 50 | 47 | 3 | 0 |
| fracture.rs | 31 | 22 | 8 | 1 |
| integration/soorat.rs | 9 | 7 | 2 | 0 |
| material.rs | 31 | 25 | 4 | 2 |
| thermal.rs | 24 | 16 | 8 | 0 |
| tests/integration.rs | 10 | 9 | 1 | 0 |
| **All** | **376** | **318** | **54** | **4** |

| File | Test | What it checks | What checks it here |
|---|---|---|---|
| beam.rs | `cantilever_basic` | a cantilever's deflection is positive and below 1 m | proved rows of `moment_of_inertia_rect`, `cantilever_deflection` |
| beam.rs | `simply_supported_less_than_cantilever` | simply supported deflects less than cantilever | proved rows of `moment_of_inertia_rect`, `simply_supported_deflection`, `cantilever_deflection` |
| beam.rs | `fixed_fixed_less_than_simply_supported` | fixed-fixed deflects less than simply supported | proved rows of `moment_of_inertia_rect`, `fixed_fixed_deflection`, `simply_supported_deflection` |
| beam.rs | `udl_deflections` | uniform loads: both positive, simply supported the lesser | proved rows of `moment_of_inertia_rect`, `cantilever_deflection_udl`, `simply_supported_deflection_udl` |
| beam.rs | `moment_of_inertia_rect_100x10mm` | I of 100 x 10 mm is 8.333e-9 m^4 | proved rows of `moment_of_inertia_rect` |
| beam.rs | `moment_of_inertia_circle_10mm` | I of a 10 mm rod is 4.909e-10 m^4 | proved rows of `moment_of_inertia_circle` |
| beam.rs | `hollow_circle_less_solid` | a ring has less I than the disc, and more than 0 | proved rows of `moment_of_inertia_hollow_circle`, `moment_of_inertia_circle` |
| beam.rs | `hollow_rect_less_solid` | a tube has less I than the solid rectangle, and more than 0 | proved rows of `moment_of_inertia_hollow_rect`, `moment_of_inertia_rect` |
| beam.rs | `polar_moment_is_2x_area_moment` | J = 2 I for a circle | proved rows of `polar_moment_circle`, `moment_of_inertia_circle` |
| beam.rs | `bending_stress_basic` | M y / I is 60 MPa | proved rows of `moment_of_inertia_rect`, `bending_stress` |
| beam.rs | `torsional_stress_basic` | T r / J is positive | proved rows of `polar_moment_circle`, `torsional_stress` |
| beam.rs | `euler_buckling_basic` | Euler's load is positive, and higher for a shorter column | proved rows of `moment_of_inertia_rect`, `euler_buckling_load` |
| beam.rs | `zero_inertia_safe` | I = 0 or J = 0 gives 0.0 (deflection, bending, torsion) | proved rows of `cantilever_deflection`, `bending_stress`, `torsional_stress` |
| beam.rs | `section_modulus_circle_basic` | the section modulus of a circle is positive | proved rows of `section_modulus_circle` |
| beam.rs | `thin_strip_bending_stress_nonzero` | I = 8.3e-13 m^4, below 1e-12, still gives 600 MPa and 1.5 MPa | proved rows of `moment_of_inertia_rect`, `bending_stress`, `shear_stress_beam` |
| beam.rs | `wire_torsion_nonzero` | a 1 mm wire twists: 16 T / (pi d^3), and an angle above 0 | proved rows of `polar_moment_circle`, `torsional_stress`, `angle_of_twist` |
| beam.rs | `mems_cantilever_deflection_nonzero` | a 100 um cantilever deflects F L^3 / (3 E I); the other five are above 0 | proved rows of `moment_of_inertia_rect`, `cantilever_deflection`, `cantilever_deflection_udl`, `simply_supported_deflection`, `simply_supported_deflection_udl`, `fixed_fixed_deflection`, `euler_buckling_load` |
| bridge.rs | `bone_youngs_cortical` | cortical bone: E between 10 and 30 GPa | proved rows of `bone_density_to_youngs_modulus` |
| bridge.rs | `bone_youngs_zero_density` | no density, no modulus | proved rows of `bone_density_to_youngs_modulus` |
| bridge.rs | `bone_yield_cortical` | cortical bone yields at 114 (1.08)^1.72 MPa, between 100 and 200 | proved rows of `bone_density_to_yield_strength` |
| bridge.rs | `tendon_stress_basic` | 1000 N on 50 mm^2 are 20 MPa | proved rows of `muscle_force_to_tendon_stress` |
| bridge.rs | `tendon_stress_zero_area` | no area gives 0.0 | proved rows of `muscle_force_to_tendon_stress` |
| bridge.rs | `tendon_force_from_strain` | E A eps is 1800 N | proved rows of `tendon_strain_to_force` |
| bridge.rs | `bone_safety_factor_safe` | cortical bone at 10 MPa: a factor above 5 | proved rows of `bone_safety_factor` |
| bridge.rs | `bone_safety_factor_zero_stress` | no stress: infinite | proved rows of `bone_safety_factor` |
| bridge.rs | `fracture_volume_basic` | 100 J at 1 MJ/m^3 break 1e-4 m^3 | proved rows of `impact_to_fracture_volume` |
| bridge.rs | `contact_stress_basic` | 1000 N on 0.01 m^2 are 100 kPa | proved rows of `collision_to_contact_stress` |
| bridge.rs | `strain_rate_basic` | 10 m/s over 1 m are 10 /s | proved rows of `velocity_to_strain_rate` |
| bridge.rs | `thermal_strain_steel` | alpha dT is 0.0012 | proved rows of `temperature_to_thermal_strain` |
| bridge.rs | `thermal_stress_basic` | E alpha G L is 24 MPa | proved rows of `thermal_gradient_to_stress` |
| bridge.rs | `piezo_stress_basic` | e E is 15 kPa | proved rows of `e_field_to_piezo_stress` |
| bridge.rs | `magnetostriction_iron` | lambda_s (B / Bs)^2 for a negative lambda_s | proved rows of `magnetic_to_magnetostrictive_strain` |
| bridge.rs | `magnetostriction_zero_saturation` | no saturation flux gives 0.0 | proved rows of `magnetic_to_magnetostrictive_strain` |
| bridge.rs | `mineral_density_quartz_feldspar` | 60 % quartz and 40 % feldspar: 2630 kg/m^3 | proved rows of `mineral_fractions_to_density` |
| bridge.rs | `mineral_density_empty` | no minerals give 0.0 | proved rows of `mineral_fractions_to_density` |
| bridge.rs | `grain_size_toughness_1mm` | 1 mm grains: a scale of 1 | proved rows of `grain_size_to_toughness_scale` |
| bridge.rs | `grain_size_toughness_finer_is_tougher` | finer grains are tougher | proved rows of `grain_size_to_toughness_scale` |
| bridge.rs | `grain_size_zero` | size 0 gives 0.0 | proved rows of `grain_size_to_toughness_scale` |
| bridge.rs | `bone_yield_keyak_branches_continuous` | Keyak's two branches meet at 15.8 MPa; 500 kg/m^3 is 137 (0.3)^1.88 MPa | proved rows of `bone_density_to_yield_strength` |
| bridge.rs | `magnetostriction_saturates_at_lambda_s` | at, above and below -(saturation) the strain is lambda_s | proved rows of `magnetic_to_magnetostrictive_strain` |
| bridge.rs | `mineral_density_rejects_bad_input` | two lengths, a negative fraction, a NaN and fractions of sum 0 give 0.0; 3 : 2 is fine | `rust_tests_laws`, *bridge: minerals*, new in 2.0.1 |
| elastic.rs | `hookes_law_steel` | 200 GPa x 0.001 is 200 MPa | proved rows of `hookes_law` |
| elastic.rs | `bulk_modulus_steel` | K of steel is 167 GPa | proved rows of `bulk_modulus` |
| elastic.rs | `shear_modulus_steel` | G of steel is 77 GPa | proved rows of `shear_modulus` |
| elastic.rs | `shear_modulus_guard` | nu = -1 gives 0.0 | proved rows of `shear_modulus` |
| elastic.rs | `lame_lambda_steel` | lambda of steel is positive | proved rows of `lame_lambda` |
| elastic.rs | `strain_roundtrip` | strain to stress and back | proved rows of `hookes_law`, `strain_from_stress` |
| elastic.rs | `incompressible_bulk_modulus` | nu = 0.5 gives K = 0.0 | proved rows of `bulk_modulus` |
| elastic.rs | `youngs_from_shear_steel` | E from G and nu is 200 GPa | proved rows of `youngs_from_shear` |
| elastic.rs | `youngs_from_bulk_shear_steel` | E from K and G is 200 GPa | proved rows of `bulk_modulus`, `shear_modulus`, `youngs_from_bulk_shear` |
| elastic.rs | `poisson_from_bulk_shear_steel` | nu from K and G is 0.30 | proved rows of `bulk_modulus`, `shear_modulus`, `poisson_from_bulk_shear` |
| elastic.rs | `plane_stress_modulus_steel` | E / (1 - nu^2) is 219.8 GPa | proved rows of `plane_stress_modulus` |
| elastic.rs | `poisson_from_youngs_shear_steel` | nu from E and G is 0.30 | proved rows of `poisson_from_youngs_shear` |
| elastic.rs | `try_bulk_modulus_incompressible` | the checked K refuses nu = 0.5 | `behaviour`, *try functions* |
| elastic.rs | `try_bulk_modulus_valid` | the checked K of steel is 167 GPa | proved rows of `bulk_modulus`; `behaviour`, *try functions* |
| elastic.rs | `try_shear_modulus_degenerate` | the checked G refuses nu = -1 | `behaviour`, *try functions* |
| elastic.rs | `try_strain_from_stress_zero_modulus` | the checked strain refuses E = 0 | `behaviour`, *try functions* |
| elastic.rs | `plane_strain_modulus_steel` | E (1 - nu) / ((1 + nu)(1 - 2 nu)) is 269.2 GPa | proved rows of `plane_strain_modulus` |
| constitutive.rs | `stiffness_matrix_symmetry` | C is symmetric | proved rows of `stiffness_matrix` |
| constitutive.rs | `compliance_matrix_symmetry` | S is symmetric | proved rows of `compliance_matrix` |
| constitutive.rs | `stiffness_compliance_inverse` | C S is the identity | proved rows of `stiffness_matrix`, `compliance_matrix` |
| constitutive.rs | `uniaxial_stress_from_strain` | eps, -nu eps, -nu eps is a tension of 200 MPa | proved rows of `stress_from_strain_3d` |
| constitutive.rs | `uniaxial_strain_from_stress` | a tension of 200 MPa is 0.001 along and -0.0003 across | proved rows of `strain_from_stress_3d` |
| constitutive.rs | `stress_strain_roundtrip` | stress to strain and back, six components | proved rows of `strain_from_stress_3d`, `stress_from_strain_3d` |
| constitutive.rs | `hydrostatic_stress_from_strain` | equal strains give 3 K eps in every direction | proved rows of `stress_from_strain_3d`, `bulk_modulus` |
| constitutive.rs | `pure_shear_stress_from_strain` | tau = G gamma | proved rows of `stress_from_strain_3d`, `shear_modulus` |
| constitutive.rs | `epp_elastic_region` | below yield: E eps, not yielded | proved rows of `elastic_perfectly_plastic` |
| constitutive.rs | `epp_plastic_region` | above yield: the yield strength, yielded | proved rows of `elastic_perfectly_plastic` |
| constitutive.rs | `epp_compression` | in compression: minus the yield strength | proved rows of `elastic_perfectly_plastic` |
| constitutive.rs | `epp_at_yield` | exactly at yield: elastic | differs on purpose: [conflicts.md](../development/conflicts.md), *Yes or no* |
| constitutive.rs | `epp_material_wrapper` | the wrapper that takes a material | `rust_tests_laws`, *constitutive: one dimension*, new in 2.0.1 |
| constitutive.rs | `incompressible_guard` | nu = 0.5 gives zeros | proved rows of `stiffness_matrix` |
| constitutive.rs | `zero_modulus_compliance_guard` | E = 0 gives zeros | proved rows of `compliance_matrix` |
| constitutive.rs | `stiffness_diagonal_positive` | C's diagonal is positive | proved rows of `stiffness_matrix` |
| constitutive.rs | `compliance_diagonal_positive` | S's diagonal is positive | proved rows of `compliance_matrix` |
| constitutive.rs | `bilinear_elastic_region` | two slopes, below yield: E eps, no plastic strain | proved rows of `bilinear_hardening` |
| constitutive.rs | `bilinear_plastic_region` | two slopes, above yield: 325 MPa, plastic strain above 0 | proved rows of `bilinear_hardening` |
| constitutive.rs | `bilinear_reduces_to_epp_at_zero_tangent` | E_t = 0 is perfect plasticity | proved rows of `bilinear_hardening`, `elastic_perfectly_plastic` |
| constitutive.rs | `bilinear_compression` | in compression both results are negative | proved rows of `bilinear_hardening` |
| constitutive.rs | `ramberg_osgood_elastic_dominates_low_stress` | at 50 MPa the strain is the elastic one within 1 % | proved rows of `ramberg_osgood_strain` |
| constitutive.rs | `ramberg_osgood_higher_stress_more_strain` | more stress, more strain | proved rows of `ramberg_osgood_strain` |
| constitutive.rs | `ramberg_osgood_symmetry` | strain(-s) = -strain(s) | proved rows of `ramberg_osgood_strain` |
| constitutive.rs | `ramberg_osgood_inverse_roundtrip` | the stress of the strain of 300 MPa | proved rows of `ramberg_osgood_strain`, `ramberg_osgood_stress` |
| constitutive.rs | `ramberg_osgood_inverse_high_strain` | the same at 800 MPa | proved rows of `ramberg_osgood_strain`, `ramberg_osgood_stress` |
| constitutive.rs | `ramberg_osgood_zero_stress` | no stress, no strain | proved rows of `ramberg_osgood_strain` |
| constitutive.rs | `ramberg_osgood_guard_zero_coeff` | K = 0: the elastic part; E = 0: 0.0 | proved rows of `ramberg_osgood_strain` |
| constitutive.rs | `iso_hardening_elastic` | isotropic, elastic: E eps, no plastic strain | proved rows of `isotropic_hardening_apply_uniaxial` |
| constitutive.rs | `iso_hardening_plastic` | isotropic, plastic: stress, plastic strain and yield stress grow | proved rows of `isotropic_hardening_apply_uniaxial`, `isotropic_hardening_current_yield` |
| constitutive.rs | `iso_hardening_yield_grows` | isotropic: the yield stress keeps growing | proved rows of `isotropic_hardening_apply_uniaxial`, `isotropic_hardening_current_yield` |
| constitutive.rs | `kin_hardening_elastic` | kinematic, elastic: no back stress | proved rows of `kinematic_hardening_apply_uniaxial` |
| constitutive.rs | `kin_hardening_plastic` | kinematic, plastic: back stress above 0 | proved rows of `kinematic_hardening_apply_uniaxial` |
| constitutive.rs | `kin_hardening_bauschinger` | kinematic: yields earlier in compression after tension | proved rows of `kinematic_hardening_apply_uniaxial`; `behaviour`, *hardening* |
| constitutive.rs | `combined_elastic` | combined, elastic: nothing moves | proved rows of `combined_hardening_apply_uniaxial` |
| constitutive.rs | `combined_plastic` | combined, plastic: everything grows | proved rows of `combined_hardening_apply_uniaxial`, `combined_hardening_current_yield` |
| constitutive.rs | `combined_reduces_to_iso_when_kin_zero` | combined with C = 0 is isotropic | `behaviour`, *hardening* |
| constitutive.rs | `combined_reduces_to_kin_when_iso_zero` | combined with H = 0 is kinematic | `behaviour`, *hardening* |
| constitutive.rs | `jc_quasi_static_room_temp` | 4340 steel at room temperature: between A and 2 A | proved rows of `johnson_cook_presets`, `johnson_cook_flow_stress` |
| constitutive.rs | `jc_rate_increases_stress` | a higher rate, more stress | proved rows of `johnson_cook_presets`, `johnson_cook_flow_stress` |
| constitutive.rs | `jc_temperature_decreases_stress` | hotter, less stress | proved rows of `johnson_cook_presets`, `johnson_cook_flow_stress` |
| constitutive.rs | `jc_at_melt_zero_stress` | nothing at the melting point | proved rows of `johnson_cook_presets`, `johnson_cook_flow_stress` |
| constitutive.rs | `jc_zero_plastic_strain` | no plastic strain: A | proved rows of `johnson_cook_presets`, `johnson_cook_flow_stress` |
| constitutive.rs | `neo_hookean_from_moduli` | C1 is half the shear modulus | proved rows of `neo_hookean_from_moduli` |
| constitutive.rs | `neo_hookean_zero_stretch_zero_stress` | stretch 1: no stress | proved rows of `neo_hookean_from_elastic`, `neo_hookean_uniaxial_stress` |
| constitutive.rs | `neo_hookean_tension` | stretch 1.5: tension | proved rows of `neo_hookean_from_elastic`, `neo_hookean_uniaxial_stress` |
| constitutive.rs | `neo_hookean_compression` | stretch 0.8: compression | proved rows of `neo_hookean_from_elastic`, `neo_hookean_uniaxial_stress` |
| constitutive.rs | `neo_hookean_energy_zero_at_reference` | no energy at I1 = 3, J = 1 | proved rows of `neo_hookean_from_elastic`, `neo_hookean_strain_energy` |
| constitutive.rs | `neo_hookean_tangent_positive` | the slope at stretch 1 is positive | proved rows of `neo_hookean_from_elastic`, `neo_hookean_uniaxial_tangent` |
| constitutive.rs | `orthotropic_isotropic_matches_standard` | an isotropic solid as orthotropic: the same C | proved rows of `orthotropic_stiffness_matrix`, `stiffness_matrix`; `behaviour`, *laws of stress and strain* |
| constitutive.rs | `orthotropic_symmetric` | the C of a carbon ply is symmetric | proved rows of `orthotropic_stiffness_matrix` |
| constitutive.rs | `orthotropic_diagonal_positive` | the diagonal is positive | proved rows of `stiffness_matrix`; `behaviour`, *laws of stress and strain* |
| constitutive.rs | `orthotropic_real_composite` | a carbon ply: C11 above 5 C22, within 20 % of E1, all positive | proved rows of `orthotropic_stiffness_matrix` |
| constitutive.rs | `iso_hardening_repeat_same_strain_is_elastic` | isotropic: the same strain again is elastic, 285.714 MPa | proved rows of `isotropic_hardening_apply_uniaxial`; `behaviour`, *hardening* |
| constitutive.rs | `iso_hardening_unload_is_elastic` | isotropic: letting go is elastic, 85.714 MPa, state unchanged | proved rows of `isotropic_hardening_apply_uniaxial`; `behaviour`, *hardening* |
| constitutive.rs | `iso_hardening_reverse_yield` | isotropic: turned round it yields at the grown surface, -353.741 MPa | proved rows of `isotropic_hardening_apply_uniaxial`, `isotropic_hardening_current_yield` |
| constitutive.rs | `kin_hardening_reverse_yield_bauschinger` | kinematic: back stress 35.71 MPa; back at strain 0 -238.1 and 11.9 MPa | proved rows of `kinematic_hardening_apply_uniaxial` |
| constitutive.rs | `kin_hardening_unload_elastic_within_surface` | kinematic: letting go is elastic, state unchanged | proved rows of `kinematic_hardening_apply_uniaxial` |
| constitutive.rs | `combined_hardening_cycle_consistent` | combined: the same strain again is elastic; reversed it is on the moved surface | proved rows of `combined_hardening_apply_uniaxial`, `combined_hardening_current_yield` |
| constitutive.rs | `combined_matches_iso_and_kin_on_reversal` | combined is isotropic, or kinematic, on reversal too | proved rows of `isotropic_hardening_apply_uniaxial`, `combined_hardening_apply_uniaxial`, `kinematic_hardening_apply_uniaxial` |
| constitutive.rs | `hardening_deserializes_without_plastic_strain_field` | JSON of 1.2.0, without plastic_strain, loads: isotropic, kinematic, combined | `rust_tests_laws`, *constitutive: JSON of 1.2.0*, new in 2.0.1 |
| constitutive.rs | `ramberg_osgood_stress_large_n_converges` | large exponents converge: n = 20, 50, 15, and 10 in compression | proved rows of `ramberg_osgood_stress`, `ramberg_osgood_strain` |
| constitutive.rs | `ramberg_osgood_stress_rejects_invalid_params` | E = 0, K = 0, n = 0.5 and K = NaN are refused; strain 0 is stress 0 | `rust_tests_laws`, *constitutive: one dimension*, new in 2.0.1 |
| constitutive.rs | `stiffness_matrix_inadmissible_poisson_is_zero` | nu = 0.6 and -1.2 give zeros | `rust_tests_laws`, *constitutive: three dimensions*, new in 2.0.1 |
| constitutive.rs | `orthotropic_inadmissible_is_zero` | impossible Poisson's ratios, or E1 = 0, give zeros | proved rows of `shear_modulus`, `orthotropic_stiffness_matrix` |
| constitutive.rs | `neo_hookean_negative_stretch_and_volume` | stretch -2 gives 0.0; J = 0 and -0.5 an infinite energy | proved rows of `neo_hookean_from_elastic`, `neo_hookean_uniaxial_stress`, `neo_hookean_uniaxial_tangent`, `neo_hookean_strain_energy` |
| constitutive.rs | `neo_hookean_incompressible_from_elastic` | nu = 0.5, or an infinite K, is D1 = 0 | proved rows of `neo_hookean_from_elastic`, `neo_hookean_from_moduli` |
| constitutive.rs | `epp_nan_not_reported_as_yielded` | a NaN strain: a NaN stress, not yielded | `rust_tests_laws`, *constitutive: one dimension*, new in 2.0.1 |
| composite.rs | `q_matrix_symmetry` | Q is symmetric | proved rows of `lamina_presets`, `lamina_stiffness_matrix` |
| composite.rs | `q_matrix_diagonal_positive` | Q's diagonal is positive | proved rows of `lamina_stiffness_matrix` |
| composite.rs | `q11_dominated_by_e1` | Q11 is within 5 % of E1 | proved rows of `lamina_stiffness_matrix` |
| composite.rs | `nu21_reciprocity` | nu21 / E2 = nu12 / E1 | proved rows of `lamina_nu21` |
| composite.rs | `qbar_at_zero_equals_q` | Qbar at 0 is Q | proved rows of `lamina_transformed_stiffness`, `lamina_stiffness_matrix` |
| composite.rs | `qbar_at_90_swaps_axes` | Qbar at 90 degrees has 11 and 22 changed places | proved rows of `lamina_stiffness_matrix`, `lamina_transformed_stiffness` |
| composite.rs | `qbar_symmetric` | Qbar at 45 degrees is symmetric | proved rows of `lamina_transformed_stiffness` |
| composite.rs | `qbar_45_has_coupling` | Qbar at 45 degrees couples: Q16 above 1 MPa | proved rows of `lamina_transformed_stiffness` |
| composite.rs | `abd_symmetric_laminate_zero_b` | [0/90/90/0]: B is 0 | proved rows of `abd_matrix`; `behaviour`, *laminates* |
| composite.rs | `abd_a_matrix_positive_diagonal` | [0/45/-45/90]: A's diagonal is positive | proved rows of `abd_matrix` |
| composite.rs | `abd_d_matrix_positive_diagonal` | [0/90]: D's diagonal is positive | proved rows of `abd_matrix` |
| composite.rs | `abd_single_ply` | one ply: A11 = Q11 t | proved rows of `abd_matrix`, `lamina_stiffness_matrix` |
| composite.rs | `abd_thicker_laminate_stiffer` | twice the thickness, more A11 | proved rows of `abd_matrix` |
| composite.rs | `max_stress_no_failure` | maximum stress: low stress holds | proved rows of `max_stress_failure_index` |
| composite.rs | `max_stress_fiber_failure` | maximum stress: 2000 MPa breaks fibers | proved rows of `max_stress_failure_index` |
| composite.rs | `max_stress_matrix_failure` | maximum stress: 100 MPa across breaks the matrix | proved rows of `max_stress_failure_index` |
| composite.rs | `tsai_hill_no_failure` | Tsai-Hill: low stress holds | proved rows of `tsai_hill_failure_index` |
| composite.rs | `tsai_hill_fiber_failure` | Tsai-Hill: 1600 MPa fails | proved rows of `tsai_hill_failure_index` |
| composite.rs | `tsai_wu_no_failure` | Tsai-Wu: low stress holds | proved rows of `tsai_wu_failure_index` |
| composite.rs | `tsai_wu_failure` | Tsai-Wu: 1600 MPa fails | proved rows of `tsai_wu_failure_index` |
| composite.rs | `tsai_wu_accounts_for_sign` | Tsai-Wu: 40 MPa across is worse in tension | proved rows of `tsai_wu_failure_index` |
| composite.rs | `transform_zero_angle_identity` | turned by 0: the same stress | proved rows of `transform_stress_to_material` |
| composite.rs | `transform_90_swaps` | turned by 90 degrees: x and y change places | proved rows of `transform_stress_to_material` |
| composite.rs | `transform_preserves_invariant` | turning keeps sigma1 + sigma2 | proved rows of `transform_stress_to_material` |
| composite.rs | `glass_epoxy_preset` | glass/epoxy: E1 above E2, strengths above 0 | proved rows of `lamina_presets` |
| composite.rs | `abd_inverse_roundtrip` | [0/90/90/0]: A times the inverse's a is the identity | proved rows of `abd_matrix`, `abd_inverse` |
| composite.rs | `max_strain_no_failure` | maximum strain: low strain holds | proved rows of `max_strain_failure_index` |
| composite.rs | `max_strain_fiber_failure` | maximum strain: 2 % breaks fibers | `rust_tests_laws`, *composite: Hashin by mode*, new in 2.0.1 |
| composite.rs | `hashin_no_failure` | Hashin: low stress has not failed | `rust_tests_laws`, *composite: Hashin by mode*, new in 2.0.1 |
| composite.rs | `hashin_fiber_tension` | Hashin: 2000 MPa is fiber tension and not compression | `rust_tests_laws`, *composite: Hashin by mode*, new in 2.0.1 |
| composite.rs | `hashin_matrix_tension` | Hashin: 100 MPa across is matrix tension | `rust_tests_laws`, *composite: Hashin by mode*, new in 2.0.1 |
| composite.rs | `hashin_fiber_compression` | Hashin: -1500 MPa is fiber compression | `rust_tests_laws`, *composite: Hashin by mode*, new in 2.0.1 |
| composite.rs | `hashin_distinguishes_modes` | Hashin: tension across is the matrix's mode only | `rust_tests_laws`, *composite: Hashin by mode*, new in 2.0.1 |
| composite.rs | `progressive_failure_low_load_no_damage` | progressive: a low load, one pass, nothing weakened | `rust_tests_laws`, *composite: laminae and laminates*, new in 2.0.1 |
| composite.rs | `progressive_failure_high_load_degrades` | progressive: 500 kN/m weakens E2 of the 90 degree plies | `rust_tests_laws`, *composite: laminae and laminates*, new in 2.0.1 |
| composite.rs | `tsai_wu_custom_f_star_zero_more_conservative` | Tsai-Wu: another f*, another index | proved rows of `tsai_wu_failure_index`, `tsai_wu_failure_index_custom` |
| composite.rs | `unsymmetric_ply_stresses_satisfy_equilibrium` | [0/90] under Nx: the stresses add up to Nx and to no moment; the faces of a ply differ | `rust_tests_laws`, *composite: laminae and laminates*, new in 2.0.1 |
| composite.rs | `unsymmetric_with_moments_satisfies_equilibrium` | [0/45/90] under forces and moments: the stresses add up to them | proved rows of `laminate_ply_stresses` |
| composite.rs | `symmetric_laminate_faces_equal` | [0/90/90/0]: both faces of a ply have the same stress; no plies: nothing | `rust_tests_laws`, *composite: laminae and laminates*, new in 2.0.1 |
| composite.rs | `progressive_failure_detects_fiber_after_matrix` | progressive: [0/90/90/0] under 400 kN/m both ways: matrix, then fibers, all plies, collapse | `rust_tests_laws`, *composite: laminae and laminates*, new in 2.0.1 |
| composite.rs | `progressive_failure_reports_non_convergence` | progressive: one pass with damage has not converged; with none it has | `rust_tests_laws`, *composite: laminae and laminates*, new in 2.0.1 |
| composite.rs | `hashin_zero_strength_is_failure_not_nan` | Hashin: no shear strength is an infinite index, and failure | `rust_tests_laws`, *composite: Hashin by mode*, new in 2.0.1 |
| composite.rs | `hashin_pure_shear_is_not_fiber_failure` | Hashin: pure shear is no fiber failure; alpha = 0 leaves shear out, alpha = 1 does not | `rust_tests_laws`, *composite: Hashin by mode*, new in 2.0.1 |
| composite.rs | `failure_indices_propagate_nan` | a NaN stress is a NaN index: maximum stress; and hashin's max_index of a NaN mode | `rust_tests_laws`, *composite: a NaN is not safe*, new in 2.0.1 |
| composite.rs | `lamina_validate_and_inadmissible_stiffness` | validate: the presets pass, nu12 = 0.5 with E2 = 10 E1 and Yt < 0 do not; that Q is 0; a cracked ply keeps Q11 | `rust_tests_laws`, *composite: laminae and laminates*, new in 2.0.1 |
| composite.rs | `carbon_epoxy_matches_wwfe_t300_914c` | carbon/epoxy has the strengths of the World-Wide Failure Exercise | proved rows of `lamina_presets` |
| error.rs | `error_display` | text of YieldExceeded | `rust_tests_records`, new in 2.0.1 |
| error.rs | `division_by_zero_display` | text of DivisionByZero | `behaviour`, *errors* |
| error.rs | `invalid_parameter_display` | text of InvalidParameter | `behaviour`, *errors* |
| error.rs | `solver_no_convergence_display` | text of SolverNoConvergence | `behaviour`, *errors* |
| error.rs | `error_is_clone` | a copy says the same | `rust_tests_records`, new in 2.0.1 |
| strain.rs | `engineering_strain_1_percent` | 100 to 101 is 0.01 | proved rows of `engineering_strain` |
| strain.rs | `true_strain_1_percent` | ln 1.01 | proved rows of `true_strain` |
| strain.rs | `true_strain_close_to_engineering_small` | the two agree for small strains | proved rows of `engineering_strain`, `true_strain` |
| strain.rs | `volumetric_strain` | sum of the normal strains | proved rows of `strain_volumetric` |
| strain.rs | `zero_length_safe` | length 0 gives 0.0 in both | proved rows of `engineering_strain`, `true_strain` |
| strain.rs | `deviatoric_trace_zero` | the deviator has no trace | proved rows of `strain_deviatoric` |
| strain.rs | `effective_strain_uniaxial` | von Mises equivalent strain | proved rows of `strain_effective` |
| strain.rs | `arithmetic_add` | a + b | `rust_tests_records`, new in 2.0.1 |
| strain.rs | `arithmetic_scale` | a * 2 | `rust_tests_records`, new in 2.0.1 |
| strain.rs | `default_is_zero` | the default is all zeros | proved rows of `strain_from_stress_3d` |
| strain.rs | `display_format` | the text names exx and gxy | `behaviour`, *tensors* |
| strain.rs | `serde_roundtrip` | to JSON and back | `json`, *records of numbers* |
| strain.rs | `try_engineering_strain_zero_length` | length 0 is an error | `behaviour`, *try functions* |
| strain.rs | `try_engineering_strain_valid` | a good length gives 0.01 | `rust_tests_records`, new in 2.0.1 |
| strain.rs | `try_true_strain_negative_original` | a length below 0 is an error | `behaviour`, *try functions* |
| strain.rs | `try_true_strain_negative_deformed` | a deformed length below 0 is an error | `behaviour`, *try functions* |
| strain.rs | `try_true_strain_valid` | good lengths are accepted | `rust_tests_records`, new in 2.0.1 |
| yield_criteria.rs | `below_yield` | 100 MPa is below 250 | proved rows of `von_mises_check` |
| yield_criteria.rs | `above_yield` | 300 MPa is above 250 | proved rows of `von_mises_check` |
| yield_criteria.rs | `tresca_uniaxial` | Tresca in tension | proved rows of `tresca_check`; `behaviour`, *tensors* |
| yield_criteria.rs | `safety_factor_basic` | von Mises factor 2.5 | proved rows of `safety_factor` |
| yield_criteria.rs | `safety_factor_zero_stress` | no stress: infinite | proved rows of `safety_factor`; `behaviour`, *tensors* |
| yield_criteria.rs | `tresca_safety_factor_uniaxial` | Tresca factor 2.5 | proved rows of `safety_factor_tresca` |
| yield_criteria.rs | `tresca_safety_factor_zero_stress` | no stress: infinite | proved rows of `safety_factor_tresca` |
| yield_criteria.rs | `von_mises_tresca_ordering` | Tresca's factor is not above von Mises' | proved rows of `safety_factor`, `safety_factor_tresca` |
| yield_criteria.rs | `drucker_prager_hydrostatic` | pressure does not yield | proved rows of `drucker_prager_check` |
| yield_criteria.rs | `drucker_prager_parameters` | alpha and k are above 0 | proved rows of `drucker_prager_from_mohr_coulomb` |
| stress.rs | `uniaxial_von_mises_equals_applied` | von Mises of a tension | proved rows of `stress_von_mises` |
| stress.rs | `hydrostatic_basic` | the mean | proved rows of `stress_hydrostatic` |
| stress.rs | `pure_shear_von_mises` | sqrt 3 times the shear | proved rows of `stress_von_mises` |
| stress.rs | `principal_stresses_uniaxial` | 100, 0, 0, sorted | proved rows of `stress_principal_stresses` |
| stress.rs | `principal_stresses_sorted_descending` | sorted; their sum is I1 | proved rows of `stress_principal_stresses`, `stress_i1` |
| stress.rs | `principal_stresses_hydrostatic` | three equal ones | proved rows of `stress_principal_stresses` |
| stress.rs | `max_shear_uniaxial` | half the tension | proved rows of `stress_max_shear` |
| stress.rs | `deviatoric_trace_is_zero` | the deviator has no trace | proved rows of `stress_deviatoric`; `behaviour`, *tensors* |
| stress.rs | `deviatoric_preserves_shear` | shears stay | proved rows of `stress_deviatoric` |
| stress.rs | `invariants_uniaxial` | I1 = 100, I2 = I3 = 0 | proved rows of `stress_i1`, `stress_i2`, `stress_i3` |
| stress.rs | `j2_von_mises_relationship` | von Mises^2 = 3 J2 | proved rows of `stress_j2`, `stress_von_mises` |
| stress.rs | `arithmetic_add` | a + b | proved rows of `stress_add` |
| stress.rs | `arithmetic_sub` | a - b | proved rows of `stress_sub` |
| stress.rs | `arithmetic_scale` | a * 2 | proved rows of `stress_scale` |
| stress.rs | `default_is_zero` | the default is all zeros | proved rows of `stress_from_strain_3d`; `behaviour`, *tensors* |
| stress.rs | `display_format` | the text names sxx and txy | `behaviour`, *tensors* |
| stress.rs | `octahedral_shear_uniaxial` | sqrt 2 / 3 of the tension | proved rows of `stress_octahedral_shear` |
| fatigue.rs | `miners_rule_basic` | 0.5 + 0.4 = 0.9 | proved rows of `miners_rule` |
| fatigue.rs | `miners_rule_failure` | 1.1 is failure | `rust_tests_records`, new in 2.0.1 |
| fatigue.rs | `miners_rule_empty` | no block, no damage | proved rows of `miners_rule` |
| fatigue.rs | `endurance_limit_steel` | half the UTS | proved rows of `endurance_limit_estimate` |
| fatigue.rs | `endurance_limit_cap` | at most 700 MPa | proved rows of `endurance_limit_estimate` |
| fatigue.rs | `basquin_higher_stress_fewer_cycles` | more stress, fewer cycles | proved rows of `basquin_cycles` |
| fatigue.rs | `basquin_negative_amplitude_safe` | amplitude below 0 gives 0 | proved rows of `basquin_cycles` |
| fatigue.rs | `zero_coefficient_safe` | coefficient 0 gives 0 | proved rows of `basquin_cycles` |
| fatigue.rs | `basquin_reversals_half_of_cycles` | reversals are twice the cycles | proved rows of `basquin_cycles_reversals` |
| fatigue.rs | `goodman_correction_basic` | 100 about 200 of 400 is 200 | proved rows of `goodman_correction` |
| fatigue.rs | `goodman_at_uts_is_static_failure` | mean = UTS: infinite | proved rows of `goodman_correction` |
| fatigue.rs | `gerber_less_conservative_than_goodman` | Gerber below Goodman | proved rows of `gerber_correction`, `goodman_correction` |
| fatigue.rs | `soderberg_more_conservative_than_goodman` | Soderberg above Goodman | proved rows of `soderberg_correction`, `goodman_correction` |
| fatigue.rs | `stress_ratio_fully_reversed` | R = -1 | proved rows of `stress_ratio` |
| fatigue.rs | `stress_amplitude_mean_decomposition` | amplitude 100, mean 50 | proved rows of `stress_amplitude_mean` |
| fatigue.rs | `coffin_manson_strain_positive` | a strain above 0 | proved rows of `coffin_manson_strain` |
| fatigue.rs | `coffin_manson_more_cycles_less_strain` | longer life, less strain | proved rows of `coffin_manson_strain` |
| fatigue.rs | `coffin_manson_transition_life_positive` | a life above 0 | proved rows of `coffin_manson_transition_life` |
| fatigue.rs | `coffin_manson_at_transition_elastic_equals_plastic` | the two halves are equal there | proved rows of `coffin_manson_transition_life`, `coffin_manson_strain` |
| fatigue.rs | `marin_surface_factor_ground` | ka of a ground surface | proved rows of `marin_surface_factor` |
| fatigue.rs | `marin_surface_factor_hot_rolled` | ka of a hot-rolled one | proved rows of `marin_surface_factor` |
| fatigue.rs | `marin_size_factor_small` | a small specimen: 1 | proved rows of `marin_size_factor` |
| fatigue.rs | `marin_size_factor_large` | 50 mm: between 0.7 and 1 | proved rows of `marin_size_factor` |
| fatigue.rs | `marin_reliability_50_percent` | z = 0: 1 | proved rows of `marin_reliability_factor` |
| fatigue.rs | `marin_reliability_99_percent` | z = 2.326: 0.814 | proved rows of `marin_reliability_factor` |
| fatigue.rs | `marin_corrected_endurance_basic` | the product of the factors | proved rows of `marin_corrected_endurance` |
| fatigue.rs | `marin_corrected_no_factors` | no factor: the base | proved rows of `marin_corrected_endurance` |
| fatigue.rs | `rainflow_simple_cycle` | two cycles of 100 | proved rows of `rainflow_count` |
| fatigue.rs | `rainflow_empty` | no point or one: no cycle | proved rows of `rainflow_count` |
| fatigue.rs | `rainflow_two_points` | half a cycle | proved rows of `rainflow_count` |
| fatigue.rs | `rainflow_preserves_damage` | some cycles come out | proved rows of `rainflow_count` |
| fatigue.rs | `sn_interpolate_basic` | at a point of the table | proved rows of `sn_interpolate` |
| fatigue.rs | `sn_interpolate_between_points` | between two | proved rows of `sn_interpolate` |
| fatigue.rs | `sn_interpolate_out_of_range` | outside: none | proved rows of `sn_interpolate` |
| fatigue.rs | `sn_interpolate_higher_stress_fewer_cycles` | more stress, fewer cycles | proved rows of `sn_interpolate` |
| fatigue.rs | `neuber_product_basic` | Kt^2 S^2 / E | proved rows of `neuber_product` |
| fatigue.rs | `neuber_product_kt1` | the same with Kt = 1 | proved rows of `neuber_product` |
| fatigue.rs | `neuber_ramberg_osgood_converges` | the root is on Neuber's hyperbola | proved rows of `neuber_ramberg_osgood`; `behaviour`, *laws of stress and strain* |
| fatigue.rs | `neuber_ramberg_osgood_notch_exceeds_nominal` | above the nominal stress | proved rows of `neuber_ramberg_osgood`; `behaviour`, *laws of stress and strain* |
| fatigue.rs | `rainflow_astm_e1049_fig6` | the standard's example | proved rows of `rainflow_count`; `behaviour`, *fatigue* |
| fatigue.rs | `rainflow_periodic_rotates_and_refilters` | whole cycles; the largest may be a valley | proved rows of `rainflow_count_periodic`; `behaviour`, *fatigue* |
| fatigue.rs | `turning_points_keep_plateau_extrema` | a plateau is an extremum | proved rows of `extract_turning_points` |
| fatigue.rs | `turning_points_drop_nan_only` | NaNs go, neighbours stay | proved rows of `extract_turning_points` |
| fatigue.rs | `static_failure_chains_to_failure` | infinite amplitude, life 0, infinite damage, failure | `rust_tests_records`, new in 2.0.1 |
| fatigue.rs | `zero_amplitude_is_infinite_life` | amplitude 0: no end; no damage | proved rows of `basquin_cycles`, `basquin_cycles_reversals`, `miners_rule` |
| fatigue.rs | `compressive_mean_stress_no_credit_no_penalty` | compression leaves the amplitude; no strength: infinite | proved rows of `goodman_correction`, `gerber_correction`, `soderberg_correction` |
| fatigue.rs | `sn_interpolate_ascending_data` | either order of the table | proved rows of `sn_interpolate` |
| fatigue.rs | `marin_size_factor_shigley_eq_6_20` | the four ranges, and the clamp | proved rows of `marin_size_factor` |
| fatigue.rs | `stress_ratio_zero_max` | max = 0: -inf, and 1 for 0/0 | proved rows of `stress_ratio` |
| fatigue.rs | `neuber_rejects_invalid_modulus` | E = 0 and K = 0 are errors | `rust_tests_records`, new in 2.0.1 |
| fracture.rs | `ki_center_crack_basic` | sigma sqrt(pi a) | proved rows of `ki_center_crack_infinite` |
| fracture.rs | `ki_finite_approaches_infinite` | a wide plate is an infinite one | proved rows of `ki_center_crack_finite` |
| fracture.rs | `ki_finite_exceeds_infinite` | a narrow one is worse | proved rows of `ki_center_crack_finite` |
| fracture.rs | `ki_edge_exceeds_center` | edge above centre | proved rows of `ki_edge_crack` |
| fracture.rs | `ki_penny_less_than_through` | penny below through | proved rows of `ki_penny_crack` |
| fracture.rs | `ki_zero_crack_is_zero` | no crack: 0 | proved rows of `ki_center_crack_infinite` |
| fracture.rs | `fracture_check_basic` | K above and below the toughness | `rust_tests_records`, new in 2.0.1 |
| fracture.rs | `critical_crack_length_basic` | (K / sigma)^2 / pi | proved rows of `critical_crack_length` |
| fracture.rs | `critical_crack_length_zero_stress` | no stress: infinite | `rust_tests_records`, new in 2.0.1 |
| fracture.rs | `fracture_stress_roundtrip` | the inverse of K | proved rows of `fracture_stress`, `ki_center_crack_infinite` |
| fracture.rs | `kic_from_energy_release_steel` | sqrt(E' G) | proved rows of `kic_from_energy_release` |
| fracture.rs | `paris_law_rate_basic` | C dK^m | proved rows of `paris_law_rate` |
| fracture.rs | `paris_law_rate_zero_delta_k` | dK = 0: 0 | proved rows of `paris_law_rate` |
| fracture.rs | `paris_law_rate_negative_delta_k` | dK < 0: 0 | proved rows of `paris_law_rate` |
| fracture.rs | `paris_law_life_positive` | 776,634 cycles | proved rows of `paris_law_life` |
| fracture.rs | `paris_law_life_longer_crack_fewer_cycles` | a longer first crack, a shorter life | proved rows of `paris_law_life` |
| fracture.rs | `paris_law_life_zero_range` | no range: infinite | proved rows of `paris_law_life` |
| fracture.rs | `ki_crack_at_hole_basic` | above an edge crack | proved rows of `ki_crack_at_hole` |
| fracture.rs | `kii_center_basic` | K_II = tau sqrt(pi a) | `rust_tests_records`, new in 2.0.1 |
| fracture.rs | `kii_edge_exceeds_center` | K_II, edge above centre | `rust_tests_records`, new in 2.0.1 |
| fracture.rs | `kiii_positive` | K_III above 0 | `rust_tests_records`, new in 2.0.1 |
| fracture.rs | `j_integral_mode_i_positive` | J above 0 | proved rows of `j_integral_mode_i` |
| fracture.rs | `j_integral_roundtrip` | K to J and back | proved rows of `j_integral_mode_i`, `k_from_j_integral` |
| fracture.rs | `j_integral_mixed_mode` | three modes above one | proved rows of `j_integral_from_sifs` |
| fracture.rs | `j_integral_zero_k` | no K: 0 | `rust_tests_records`, new in 2.0.1 |
| fracture.rs | `k_from_j_matches_gi_formula` | the same formula as K_Ic from G | proved rows of `k_from_j_integral`, `kic_from_energy_release` |
| fracture.rs | `paris_law_life_matches_independent_integration` | the closed form against quadrature | proved rows of `paris_law_life` |
| fracture.rs | `paris_law_life_edge_cases` | no growth, equal or reversed lengths, C = 0, lengths below 0 or NaN | `rust_tests_records`, new in 2.0.1 |
| fracture.rs | `ki_crack_at_hole_limits` | the limits of Tada's fit, and Bowie's table to 1 % | differs on purpose: [conflicts.md](../development/conflicts.md), *Two cracks at a hole*; `rust_tests_records` holds it to Rooke & Tweed's solution |
| fracture.rs | `ki_center_crack_finite_tada` | Tada's factor; infinite once 2a >= W | proved rows of `ki_center_crack_finite` |
| fracture.rs | `critical_crack_length_compression_is_infinite` | pressure or no crack: infinite | `rust_tests_records`, new in 2.0.1 |
| integration/soorat.rs | `stress_field_basic` | sizes, least and greatest | `json`, *fields* |
| integration/soorat.rs | `deformation_basic` | magnitudes, greatest, a deformed position | `json`, *shapes* |
| integration/soorat.rs | `deformation_out_of_bounds` | a shape of no node has no position | `rust_tests_records`, new in 2.0.1 |
| integration/soorat.rs | `fracture_serializes` | a crack to JSON | `json`, *cracks* |
| integration/soorat.rs | `fatigue_map_basic` | cycles and greatest damage | `json`, *damage* |
| integration/soorat.rs | `fatigue_map_undamaged` | greatest damage 0 | `json`, *damage* |
| integration/soorat.rs | `stress_field_serializes` | a field to JSON | `json`, *fields* |
| integration/soorat.rs | `stress_field_min_max_ignore_non_finite` | NaN and inf are not extrema; empty: 0, 0 | `json`, *fields* |
| integration/soorat.rs | `try_constructors_validate` | what the checked constructors refuse | `rust_tests_records`, new in 2.0.1 |
| material.rs | `steel_properties` | the cited values of steel | proved rows of `material_presets` |
| material.rs | `carbon_fiber_negative_thermal_expansion` | alpha below 0 | differs on purpose: +0.02e-6, [conflicts.md](../development/conflicts.md), *Material values* |
| material.rs | `rubber_nearly_incompressible` | nu above 0.48 | proved rows of `material_presets` |
| material.rs | `all_presets_positive_modulus` | E, density and UTS >= yield of all | proved rows of `material_presets`; `behaviour`, *materials* |
| material.rs | `serde_roundtrip` | to JSON and back | `json`, *materials* |
| material.rs | `derived_elastic_properties` | G and K of steel | `rust_tests_records`, new in 2.0.1 |
| material.rs | `thermal_strain_steel` | alpha dT | proved rows of `mechanical_strain` |
| material.rs | `thermal_stress_steel` | E alpha dT | proved rows of `material_thermal_stress` |
| material.rs | `default_is_steel` | `Material::default()` is steel | proved rows of `material_presets` |
| material.rs | `display_format` | the text | `behaviour`, *materials* |
| material.rs | `copper_yield_reasonable` | below 100 MPa | proved rows of `material_presets` |
| material.rs | `concrete_compressive_strength` | 20 MPa or more | differs on purpose: the strength is now the tensile one, 2.9 MPa, [conflicts.md](../development/conflicts.md), *Material values* |
| material.rs | `new_valid` | a good material | `behaviour`, *materials* |
| material.rs | `new_negative_modulus` | E below 0 is refused | `behaviour`, *materials* |
| material.rs | `new_invalid_poisson` | nu = 0.5 and nu = -1 are refused | `rust_tests_records`, new in 2.0.1 |
| material.rs | `new_uts_less_than_yield` | UTS below yield is refused | `behaviour`, *materials* |
| material.rs | `new_zero_density` | no mass is refused | `behaviour`, *materials* |
| material.rs | `new_negative_yield_ok_zero` | a yield strength of 0 is allowed | `behaviour`, *materials* |
| material.rs | `temp_dependent_single_point` | one point holds everywhere | `rust_tests_records`, new in 2.0.1 |
| material.rs | `temp_dependent_interpolation` | half way | proved rows of `material_at_temperature`; `behaviour`, *materials over temperature* |
| material.rs | `temp_dependent_clamps_low` | below the table: its first point | proved rows of `material_at_temperature`; `behaviour`, *materials over temperature* |
| material.rs | `temp_dependent_clamps_high` | above it: its last | proved rows of `material_at_temperature` |
| material.rs | `temp_dependent_empty_errors` | no point is an error | `behaviour`, *materials over temperature* |
| material.rs | `temp_dependent_range` | lowest and highest | `behaviour`, *materials over temperature* |
| material.rs | `temp_dependent_modulus_decreases` | hotter is softer | proved rows of `material_at_temperature` |
| material.rs | `new_rejects_nan_and_inf` | NaN or inf in any field | `rust_tests_records`, new in 2.0.1 |
| material.rs | `all_presets_pass_validation` | all 13 pass the checks | `behaviour`, *materials* |
| material.rs | `temp_dependent_rejects_nan_temperature` | a NaN in the table is refused | `behaviour`, *materials over temperature* |
| material.rs | `temp_dependent_nan_query_does_not_panic` | a NaN asks for the hottest | `behaviour`, *materials over temperature* |
| material.rs | `temp_dependent_deserialize_empty_is_error` | JSON without points is refused | `json`, *materials* |
| material.rs | `temp_dependent_deserialize_sorts_points` | JSON in any order | `json`, *materials* |
| thermal.rs | `thermal_strain_tensor_isotropic` | three equal strains, no shear | proved rows of `mechanical_strain` |
| thermal.rs | `constrained_thermal_stress_hydrostatic` | three equal stresses, -600 MPa | `rust_tests_records`, new in 2.0.1 |
| thermal.rs | `constrained_thermal_stress_heating_is_compressive` | the sign | `rust_tests_records`, new in 2.0.1 |
| thermal.rs | `constrained_thermal_stress_cooling_is_tensile` | the sign | `rust_tests_records`, new in 2.0.1 |
| thermal.rs | `mechanical_strain_subtracts_thermal` | total less free strain | proved rows of `mechanical_strain` |
| thermal.rs | `to_thermal_material_preserves_density` | the fields go over | `thermal`, *ushma's records* |
| thermal.rs | `max_thermal_delta_t_steel` | 72.9 K | `rust_tests_records`, new in 2.0.1 |
| thermal.rs | `max_thermal_delta_t_zero_expansion` | no expansion: infinite | `rust_tests_records`, new in 2.0.1 |
| thermal.rs | `stress_from_grid_1d_basic` | a stress a node, compressive | proved rows of `grid_1d` |
| thermal.rs | `find_thermal_yield_safe` | none yields | proved rows of `grid_1d` |
| thermal.rs | `transient_thermal_stress_runs` | records and their sizes, time grows | `thermal`, *a run* |
| thermal.rs | `transient_time_progresses` | 2.5 s and 5 s | proved rows of `steps_time`; `thermal`, *a run* |
| thermal.rs | `node_stress_history_extraction` | one value a record | `thermal`, *a run* |
| thermal.rs | `thermal_fatigue_damage_is_non_negative` | damage of a run | proved rows of `thermal_fatigue_damage` |
| thermal.rs | `peak_thermal_stress_from_snapshot` | the greatest of all | `thermal`, *a run* |
| thermal.rs | `time_to_yield_none_for_small_gradient` | a run without yield has no time | `rust_tests_records`, new in 2.0.1 |
| thermal.rs | `thermal_network_stress` | a stress a node | `thermal`, *ushma's records* |
| thermal.rs | `triaxial_constraint_is_hydrostatic_biaxial_is_not` | the three constraints; the default is biaxial | proved rows of `constrained_thermal_stress` |
| thermal.rs | `find_thermal_yield_fires_above_limit` | 1 percent above and below the limit | proved rows of `grid_1d` |
| thermal.rs | `max_thermal_delta_t_variants` | bar, body, and alpha below 0 | proved rows of `max_thermal_delta_t` |
| thermal.rs | `incompressible_triaxial_diverges` | nu = 0.5: -inf, inf, and 0 for no change | `rust_tests_records`, new in 2.0.1 |
| thermal.rs | `transient_yield_detected_under_thermal_shock` | yield, its node, time, peak and signs | `thermal`, *a run* |
| thermal.rs | `transient_invalid_dt_returns_empty` | dt < 0 or NaN: no record, the grid untouched | `rust_tests_records`, new in 2.0.1 |
| thermal.rs | `thermal_fatigue_counts_reversals_through_reference` | signed stress counts reversals | proved rows of `thermal_fatigue_damage` |
| tests/integration.rs | `steel_below_yield` | steel at 200 MPa | proved rows of `von_mises_check`, `material_presets` |
| tests/integration.rs | `steel_above_yield` | steel at 300 MPa | proved rows of `von_mises_check`, `material_presets` |
| tests/integration.rs | `hookes_law_roundtrip` | strain to stress and back | proved rows of `hookes_law`, `strain_from_stress` |
| tests/integration.rs | `cantilever_vs_simply_supported` | which bends more | proved rows of `cantilever_deflection`, `simply_supported_deflection`, `moment_of_inertia_rect` |
| tests/integration.rs | `stress_strain_3d_roundtrip` | six components and back | proved rows of `strain_from_stress_3d`, `stress_from_strain_3d` |
| tests/integration.rs | `hardening_state_evolution` | the yield strength grows | proved rows of `isotropic_hardening_apply_uniaxial`, `isotropic_hardening_current_yield`; `behaviour`, *hardening* |
| tests/integration.rs | `composite_layup_and_failure_check` | B = 0; Tsai-Wu below 1 | proved rows of `abd_matrix`, `transform_stress_to_material`, `tsai_wu_failure_index`; `behaviour`, *laminates* |
| tests/integration.rs | `fracture_assessment_workflow` | K, the check, critical length, J, life | `rust_tests_records`, new in 2.0.1 |
| tests/integration.rs | `fatigue_assessment_workflow` | endurance, factors, Goodman, rainflow, damage | proved rows of `endurance_limit_estimate`, `marin_corrected_endurance`, `goodman_correction`, `rainflow_count`, `basquin_cycles` |
| tests/integration.rs | `temp_dependent_material_workflow` | a table between two steels | proved rows of `material_at_temperature` |
