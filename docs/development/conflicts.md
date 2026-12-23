# Conflicts with 1.2.1

Where dravya 1.2.1, the Rust crate, and the accurate result differ, the port gives the accurate one ([ADR 003](../adr/003-conflicts-with-1.2.1.md)). This page lists both values. `scripts/conflicts/report.py` writes it: it replays the proved rows ([ADR 002](../adr/002-one-error-limit.md)) through 1.2.1. Do not edit it by hand.

Arguments and results are in SI units and in the order the functions take them; `[k]` is the k-th number of a result with several, counted from 0.

## By cause

The port is held to every exact value of this section by `tests/register.tcyr`.

### Yes or no, decided on rounded numbers

A state exactly at yield is at yield. 1.2.1 compares numbers that were rounded on the way, and misses it.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `tresca_check` | 2.5e8, 0.0, 0.0, 0.0, 0.0, 0.0, 2.5e8 |  | yes | no |
| `tresca_check` | 1e8, 0.0, 0.0, 0.0, 0.0, 0.0, 1e8 |  | yes | no |
| `tresca_check` | 0.0, 0.0, 0.0, 1.25e8, 0.0, 0.0, 2.5e8 |  | yes | no |
| `elastic_perfectly_plastic` | 2e11, 2.5e8, 0.00125 | [1] | yes | no |
| `elastic_perfectly_plastic` | 6.9e10, 2.76e8, 0.004 | [1] | yes | no |
| `elastic_perfectly_plastic` | 1.17e11, 6.2e7, 0.0005299145299145299 | [1] | yes | no |

### Principal stresses of simple states

The trigonometric solution of the cubic loses digits, so that a bar in plain tension has three principal stresses and a shear a little below half its stress.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `stress_principal_stresses` | 2.5e8, 0.0, 0.0, 0.0, 0.0, 0.0 | [1] | 0.0 | 2.9802322387695312e-08 |
| `stress_principal_stresses` | 2.5e8, 0.0, 0.0, 0.0, 0.0, 0.0 | [2] | 0.0 | 2.9802322387695312e-08 |
| `stress_principal_stresses` | 1e8, 5e7, 0.0, 3e7, 0.0, 0.0 | [1] | 35948751.62046673 | 35948751.62046674 |
| `stress_principal_stresses` | 1e8, 5e7, 0.0, 3e7, 0.0, 0.0 | [2] | 0.0 | 7.450580596923828e-09 |
| `stress_principal_stresses` | 1e8, 5e7, 3e7, 2e7, 1e7, 5e6 | [0] | 107853531.33480226 | 107853531.33480227 |
| `stress_principal_stresses` | 1e8, 5e7, 3e7, 2e7, 1e7, 5e6 | [1] | 46442884.95794897 | 46442884.957948975 |
| `stress_principal_stresses` | 1e8, 5e7, 3e7, 2e7, 1e7, 5e6 | [2] | 25703583.707248773 | 25703583.70724877 |
| `stress_max_shear` | 2.5e8, 0.0, 0.0, 0.0, 0.0, 0.0 |  | 125000000.0 | 124999999.99999999 |
| `stress_max_shear` | 1e8, 5e7, 0.0, 3e7, 0.0, 0.0 |  | 57025624.18976664 | 57025624.18976663 |
| `safety_factor_tresca` | 2.5e8, 0.0, 0.0, 0.0, 0.0, 0.0, 5e8 |  | 2.0 | 2.0000000000000004 |
| `safety_factor_tresca` | 1e8, 5e7, 0.0, 3e7, 0.0, 0.0, 2.5e8 |  | 2.191997050028459 | 2.1919970500284593 |
| `stress_deviatoric` | 0.1, 0.1, 0.1, 0.0, 0.0, 0.0 | [0] | 0.0 | -1.3877787807814457e-17 |
| `stress_deviatoric` | 0.1, 0.1, 0.1, 0.0, 0.0, 0.0 | [1] | 0.0 | -1.3877787807814457e-17 |
| `stress_deviatoric` | 0.1, 0.1, 0.1, 0.0, 0.0, 0.0 | [2] | 0.0 | -1.3877787807814457e-17 |
| `strain_effective` | 0.1, 0.1, 0.1, 0.0, 0.0, 0.0 |  | 0.0 | 1.962615573354719e-17 |

### Material values

Preset 2 is copper C11000, annealed, and preset 3 titanium Ti-6Al-4V, annealed. The port has the values of a cited datasheet ([sources](sources.md)). A result is E, Poisson's ratio, yield strength, tensile strength, density and expansion.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `material_presets` | 2 | [0] | 120000000000.0 | 117000000000.0 |
| `material_presets` | 2 | [2] | 69000000.0 | 62000000.0 |
| `material_presets` | 2 | [3] | 220000000.0 | 210000000.0 |
| `material_presets` | 3 | [0] | 113800000000.0 | 114000000000.0 |
| `material_presets` | 3 | [1] | 0.342 | 0.33 |

### Edge crack factor

1.2.1 has the rounded factor 1.12. The exact one for an edge crack in a half-plane is 1.12152225523... (Wigglesworth 1957, Koiter 1965): every result was 0.14 % low.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `ki_edge_crack` | 1e8, 0.005 |  | 14056196.977950443 | 14037118.337933604 |
| `ki_edge_crack` | 2.5e8, 0.001 |  | 15715305.973912152 | 15693975.4059142 |

### Energy of a nearly incompressible solid

Below D1 = 1e-12 1/Pa, a bulk modulus above 2 TPa, 1.2.1 leaves the volumetric term out.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `neo_hookean_strain_energy` | 500000.0, 5e-13, 3.0, 1.001 |  | 1999000.8325928305 | -999.1674067288958 |
| `neo_hookean_strain_energy` | 500000.0, 1e-9, 3.0, 1.001 |  | 0.8325932708614117 | 0.8325932708838764 |

### Roots that stop early

1.2.1 stops when the residual is below the caller's `tol` (1e-6 here, with 50 iterations, as its own tests have it), or gives up. The port finds the root itself and takes neither argument.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `ramberg_osgood_stress` | 2e11, 1e9, 10.0, 0.002 |  | 385502284.91112286 | 385504038.97934085 |
| `ramberg_osgood_stress` | 2e11, 1e9, 10.0, 0.01 |  | 608479513.5750076 | 608479548.7697446 |
| `ramberg_osgood_stress` | 2e11, 1e9, 50.0, 0.5 |  | 986037266.1863738 | 986037266.2085899 |
| `ramberg_osgood_stress` | 2e11, 1e9, 50.0, 1e10 | all | 1584893192.4610884 | refused |
| `neuber_ramberg_osgood` | 2.5, 1.5e8, 2e11, 1e9, 10.0 | [0] | 370196920.6156171 | 370196920.6156176 |
| `neuber_ramberg_osgood` | 2.5, 1.5e8, 2e11, 1e9, 10.0 | [1] | 0.0018993269820579324 | 0.0018993269820579354 |
| `neuber_ramberg_osgood` | 4.0, 4e8, 2e11, 1e9, 10.0 | [0] | 661496334.9811525 | 661496334.9811527 |
| `neuber_ramberg_osgood` | 4.0, 4e8, 2e11, 1e9, 10.0 | [1] | 0.01935006941552397 | 0.019350069415523995 |

### Materials that cannot exist

Constants that would give energy back (a stiffness that is not positive definite) are refused: every entry is 0. 1.2.1 looks at one determinant only and gives a matrix. Its lamina with E1 = 0 keeps a coupling term.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `orthotropic_stiffness_matrix` | 1e9, 1e9, 1e9, 1e9, 1e9, 1e9, 2.0, 2.0, -2.0 | [21] | 0.0 | 1000000000.0 |
| `orthotropic_stiffness_matrix` | 1e9, 1e9, 1e9, 1e9, 1e9, 1e9, 2.0, 2.0, -2.0 | [28] | 0.0 | 1000000000.0 |
| `orthotropic_stiffness_matrix` | 1e9, 1e9, 1e9, 1e9, 1e9, 1e9, 2.0, 2.0, -2.0 | [35] | 0.0 | 1000000000.0 |
| | | | | and 9 more of its 36 numbers |
| `orthotropic_stiffness_matrix` | 1e9, 1e9, 1e9, 1e9, -1e9, 1e9, 0.3, 0.3, 0.3 | [0] | 0.0 | 1346153846.153846 |
| `orthotropic_stiffness_matrix` | 1e9, 1e9, 1e9, 1e9, -1e9, 1e9, 0.3, 0.3, 0.3 | [7] | 0.0 | 1346153846.153846 |
| `orthotropic_stiffness_matrix` | 1e9, 1e9, 1e9, 1e9, -1e9, 1e9, 0.3, 0.3, 0.3 | [14] | 0.0 | 1346153846.153846 |
| | | | | and 9 more of its 36 numbers |
| `lamina_stiffness_matrix` | 0.0, 1e10, 1e9, 0.3, 1.5e9, 9e8, 2.7e7, 2e8, 8e7 | [1] | 0.0 | 3000000000.0 |
| `lamina_stiffness_matrix` | 0.0, 1e10, 1e9, 0.3, 1.5e9, 9e8, 2.7e7, 2e8, 8e7 | [3] | 0.0 | 3000000000.0 |

### Thin laminates

1.2.1 calls a laminate singular when a pivot is below 1e-12, whatever its units: a sound ply of 50 nm is refused.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `laminate_ply_stresses` | 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, .. (17 numbers) | all | yes, 20000000.0, 0.0, 0.0, 20000000.0, 0.0, 0.0 | refused |

### Small divisors taken for zero

1.2.1 takes any divisor below 1e-12 for zero and gives 0 or infinity. The port divides by whatever is not 0.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `bulk_modulus` | 2e11, 0.4999999999999 |  | 3.334147419856003e+23 | 0.0 |
| `shear_modulus` | 2e11, -0.9999999999999 |  | 9.996891514695885e+23 | 0.0 |
| `strain_from_stress` | 5e-13, 1e-15 |  | 0.002 | 0.0 |
| `engineering_strain` | 5e-13, 5.05e-13 |  | 0.009999999999999957 | 0.0 |
| `safety_factor` | 1e-13, 0.0, 0.0, 0.0, 0.0, 0.0, 1e-12 |  | 10.0 | inf |
| `stress_ratio` | -1e-13, 1e-13 |  | -1.0 | -inf |
| `goodman_correction` | 1e8, 399999999.9999999, 4e8 |  | 3.3554432e+23 | inf |
| `basquin_cycles` | 1e-13, 1e-13, -0.1 |  | 1.0 | 0.0 |
| `sn_interpolate` | 300000000.00000006, 3e8, 100000.0, 300000000.0000001, 10000.0 | [1] | 31622.77660168379 | 100000.0 |
| `bone_safety_factor` | 1e-16, 1800.0 |  | 1.3013487845172494e+24 | inf |
| `constrained_thermal_stress` | 1e7, 0.4999999999999, 1.5e7, 0.00012, 0.0, 10.0 | [6] | -6.0014653557408056e+16 | -inf |
| `constrained_thermal_stress` | 1e7, 0.4999999999999, 1.5e7, 0.00012, 0.0, 10.0 | [7] | -6.0014653557408056e+16 | -inf |
| `constrained_thermal_stress` | 1e7, 0.4999999999999, 1.5e7, 0.00012, 0.0, 10.0 | [8] | -6.0014653557408056e+16 | -inf |
| | | | | and 2 more of its 9 numbers |

### Digits lost to cancellation

Numbers that nearly cancel, or a sum of many rounded steps. The worst of these have few digits right, or none.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `true_strain` | 0.05, 0.0500001 |  | 1.9999979999214003e-06 | 1.9999979998381336e-06 |
| `true_strain` | 0.1, 0.1003 |  | 0.002995508979798426 | 0.002995508979798371 |
| `poisson_from_youngs_shear` | 3e10, 1.49999e10 |  | 6.6667111114074095e-06 | 6.666711111380508e-06 |
| `paris_law_life` | 1e-11, 3.0, 100.0, 0.01, 0.010000001 |  | 0.01795871085616068 | 0.01795871089113202 |
| `paris_law_life` | 1e-11, 2.0000000000005, 100.0, 0.005, 0.02 |  | 4412712.003046689 | 4412712.003041608 |
| `ki_center_crack_finite` | 1e8, 0.0499999999, 0.1 |  | 731855512641.8611 | 731855497568.4968 |
| `steps_time` | 0.1, 10 |  | 1.0 | 0.9999999999999999 |
| `steps_time` | 0.1, 1000000 |  | 100000.0 | 100000.00000133288 |
| `lamina_transformed_stiffness` | 1.38e11, 1.1e10, 5.5e9, 0.28, 1.5e9, 9e8, 2.7e7, 2e8, 8e7, 1.5707963267948966 | [0] | 11069174318.34887 | 11069174318.348871 |
| `lamina_transformed_stiffness` | 1.38e11, 1.1e10, 5.5e9, 0.28, 1.5e9, 9e8, 2.7e7, 2e8, 8e7, 1.5707963267948966 | [1] | 3099368809.137684 | 3099368809.1376843 |
| `lamina_transformed_stiffness` | 1.38e11, 1.1e10, 5.5e9, 0.28, 1.5e9, 9e8, 2.7e7, 2e8, 8e7, 1.5707963267948966 | [3] | 3099368809.137684 | 3099368809.1376843 |
| | | | | and 4 more of its 9 numbers |

### Turning points of tiny loads

1.2.1 multiplies two differences to compare their signs; the product of tiny ones is 0, and the reversal is lost.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `extract_turning_points` | 0.0, 1e-170, -1e-170, 2e-170 | all | 0.0, 1e-170, -1e-170, 2e-170 | 0.0, 2e-170 |

### Arguments that are not numbers

NaN in, NaN out. 1.2.1 gives a number in these.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `stress_ratio` | nan, 0.0 |  | nan | 1.0 |
| `marin_size_factor` | nan |  | nan | 0.6330209069064974 |

### The last digits

Everyday inputs. 1.2.1 rounds at every step and ends a last digit or a few off; the port rounds once.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `lame_lambda` | 2e11, 0.3 |  | 115384615384.61537 | 115384615384.61539 |
| `lame_lambda` | 6.9e10, 0.33 |  | 50353825740.822655 | 50353825740.82265 |
| `plane_strain_modulus` | 1.17e11, 0.34 |  | 180083955223.8806 | 180083955223.88058 |
| `poisson_from_bulk_shear` | 166666666666.66666, 76923076923.07692 |  | 0.3 | 0.30000000000000004 |
| `stress_i3` | 1e8, 5e7, 3e7, 2e7, 1e7, 5e6 |  | 1.2875e+23 | 1.2875000000000002e+23 |
| `cantilever_deflection` | 1000.0, 1.0, 2e11, 8.333333333333334e-9 |  | 0.19999999999999998 | 0.2 |
| `euler_buckling_load` | 2e11, 8.333333333333334e-9, 1.0 |  | 16449.340668482266 | 16449.340668482262 |
| `moment_of_inertia_hollow_circle` | 0.05, 0.049 |  | 3.810744034822789e-07 | 3.810744034822797e-07 |
| `drucker_prager_from_mohr_coulomb` | 0.5235987755982988, 1e6 | [0] | 0.23094010767585027 | 0.2309401076758503 |
| `drucker_prager_from_mohr_coulomb` | 0.5235987755982988, 1e6 | [1] | 1200000.0 | 1200000.0000000002 |
| `bilinear_hardening` | 2e11, 2.5e8, 1e10, 0.004 | [1] | 0.0026125000000000002 | 0.0026125 |
| `isotropic_hardening_apply_uniaxial` | 2.5e8, 1e10, 0.0, 0.0, 2e11, 0.004 | [0] | 276190476.1904762 | 276190476.19047624 |
| `johnson_cook_flow_stress` | 7.92e8, 5.1e8, 0.26, 0.014, 1.03, 1.0, 293.0, 1793.0, 0.1, 1000.0, 500.0 |  | 1023041427.7038798 | 1023041427.7038797 |
| `neo_hookean_uniaxial_stress` | 500000.0, 1e-9, 1.5 |  | 1583333.3333333333 | 1583333.3333333335 |
| `basquin_cycles` | 3e8, 1e9, -0.1 |  | 169350.87808430276 | 169350.87808430294 |
| `coffin_manson_strain` | 2e11, 9e8, -0.09, 0.5, -0.6, 10000.0 |  | 0.0031587883987196376 | 0.003158788398719638 |
| `coffin_manson_transition_life` | 2e11, 9e8, -0.09, 0.5, -0.6 |  | 5131.675682290414 | 5131.675682290411 |
| `marin_surface_factor` | 4.51, -0.265, 4e8 |  | 0.9217871384233003 | 0.9217871384233004 |
| `sn_interpolate` | 2.5e8, 4e8, 10000.0, 2e8, 1e6 | [1] | 227061.66086789736 | 227061.66086789808 |
| `paris_law_life` | 1e-11, 3.0, 100.0, 0.005, 0.02 |  | 253974.54373696388 | 253974.54373696394 |
| `bone_density_to_youngs_modulus` | 1800.0 |  | 22103280000.0 | 22103280000.000004 |
| `bone_density_to_yield_strength` | 1800.0 |  | 130134878.45172493 | 130134878.45172495 |
| `lamina_stiffness_matrix` | 1.38e11, 1.1e10, 5.5e9, 0.28, 1.5e9, 9e8, 2.7e7, 2e8, 8e7 | [1] | 3099368809.137684 | 3099368809.1376843 |
| `lamina_stiffness_matrix` | 1.38e11, 1.1e10, 5.5e9, 0.28, 1.5e9, 9e8, 2.7e7, 2e8, 8e7 | [3] | 3099368809.137684 | 3099368809.1376843 |
| `lamina_stiffness_matrix` | 1.38e11, 1.1e10, 5.5e9, 0.28, 1.5e9, 9e8, 2.7e7, 2e8, 8e7 | [4] | 11069174318.34887 | 11069174318.348871 |
| `transform_stress_to_material` | 1e8, 1e7, 5e6, 0.7853981633974483 | [0] | 60000000.0 | 60000000.00000001 |
| `transform_stress_to_material` | 1e8, 1e7, 5e6, 0.7853981633974483 | [1] | 50000000.0 | 49999999.99999999 |
| `abd_matrix` | 1.38e11, 1.1e10, 5.5e9, 0.28, 1.5e9, 9e8, .. (44 numbers) | [0] | 37484249.39622685 | 37484249.39622686 |
| `abd_matrix` | 1.38e11, 1.1e10, 5.5e9, 0.28, 1.5e9, 9e8, .. (44 numbers) | [1] | 1549684.404568842 | 1549684.4045688421 |
| `abd_matrix` | 1.38e11, 1.1e10, 5.5e9, 0.28, 1.5e9, 9e8, .. (44 numbers) | [4] | 37484249.39622685 | 37484249.39622686 |
| | | | | and 11 more of its 27 numbers |
| `max_thermal_delta_t` | 2e11, 0.3, 2.5e8, 1.2e-5, 0.0 | [0] | 104.16666666666666 | 104.16666666666667 |
| `constrained_thermal_stress` | 2e11, 0.3, 2.5e8, 1.2e-5, 0.0, 300.0 | [3] | -1028571428.5714285 | -1028571428.5714287 |
| `constrained_thermal_stress` | 2e11, 0.3, 2.5e8, 1.2e-5, 0.0, 300.0 | [4] | -1028571428.5714285 | -1028571428.5714287 |

### Numbers read from JSON

1.2.1 reads JSON through serde_json without its `float_roundtrip` feature: of 100,000 random numbers of 17 digits, 28,950 came back as a neighbour of the nearest binary64. The port reads the nearest.

| Text | Exact | 1.2.1 |
|---|---|---|
| 8.7050221232719623e0 | 8.705022123271963e0 | 8.705022123271961e0 |
| 8.8643990219609226e3 | 8.864399021960922e3 | 8.864399021960924e3 |
| 3.8785792706037058e-20 | 3.878579270603706e-20 | 3.878579270603705e-20 |

## By function

21022 rows of 147 functions; 1.2.1 gives the exact result in 13567 of them. The rows are chosen to be hard as well as everyday, so the shares say nothing about everyday use.

| Kind | Rows | What 1.2.1 gives |
|---|---|---|
| flag | 188 | yes for no, or no for yes |
| list | 116 | a list of another length, or a refusal |
| sign | 113 | the wrong sign |
| lost | 806 | 0, infinity or NaN for a number, or a number for NaN |
| noise | 141 | a number where the exact value is 0 |
| off | 5932 | a number that differs |
| zero | 159 | -0 for +0 or the reverse |

A row counts once, as the first kind above that it shows. The last columns are the number that is most off relative to the exact one, among those of kind *off*.

| Function | Rows | Differ | Kinds | Exact | 1.2.1 | Off by |
|---|---|---|---|---|---|---|
| `hookes_law` | 163 | 0 |  | | | |
| `bulk_modulus` | 190 | 55 | 15 lost, 40 off | 269977141.82093215 | 269977141.8209321 | 2.2e-16 |
| `shear_modulus` | 190 | 32 | 16 lost, 16 off | 9030020473.204357 | 9030020473.204355 | 2.1e-16 |
| `lame_lambda` | 190 | 96 | 26 lost, 70 off | -2026479444.9685624 | -2026479444.9685628 | 2.4e-16 |
| `strain_from_stress` | 165 | 21 | 21 lost | | | |
| `youngs_from_shear` | 190 | 16 | 16 off | 139784818.9222612 | 139784818.92226124 | 2.1e-16 |
| `youngs_from_bulk_shear` | 243 | 122 | 44 lost, 78 off | 13317.765397030349 | 13317.765397030355 | 4.1e-16 |
| `poisson_from_bulk_shear` | 243 | 94 | 51 lost, 43 off | 0.008886255924170592 | 0.008886255924170567 | 2.7e-15 |
| `plane_stress_modulus` | 190 | 46 | 22 lost, 24 off | 325185262.1350802 | 325185262.13508 | 7.3e-16 |
| `plane_strain_modulus` | 190 | 78 | 32 lost, 44 off, 2 zero | -1.4927151859367489e+31 | -1.4927151859367484e+31 | 3.0e-16 |
| `p_wave_modulus` | 70 | 34 | 11 lost, 22 off, 1 zero | -1016.5685332787885 | -1016.5685332787888 | 2.2e-16 |
| `poisson_from_youngs_shear` | 253 | 92 | 21 lost, 71 off | 1.324605215328747e-16 | 2.220446049250313e-16 | 68 % |
| `stress_hydrostatic` | 245 | 66 | 66 off | 3.4525357016380913e-06 | 3.4525357016380943e-06 | 8.6e-16 |
| `stress_i1` | 245 | 21 | 21 off | -34.39999999999999 | -34.39999999999998 | 4.1e-16 |
| `stress_i2` | 365 | 113 | 8 sign, 3 lost, 102 off | 6351991769.6766405 | 55640397824.0 | 7.8e+02 % |
| `stress_i3` | 365 | 121 | 9 sign, 7 lost, 91 off, 14 zero | -43803.18669136986 | -1.888946593147858e+22 | 4.3e+17 |
| `stress_j2` | 365 | 122 | 122 off | 1.5303040696685443e+31 | 1.5303040696685438e+31 | 2.9e-16 |
| `stress_von_mises` | 485 | 80 | 80 off | 269638642.59677243 | 269638642.5967725 | 2.2e-16 |
| `stress_octahedral_shear` | 365 | 115 | 115 off | 920.9610617175952 | 920.9610617175949 | 2.5e-16 |
| `stress_deviatoric` | 245 | 139 | 8 lost, 2 noise, 129 off | 4.850638409455617e-12 | 7.275957614183426e-12 | 50 % |
| `stress_principal_stresses` | 365 | 317 | 56 sign, 1 lost, 90 noise, 170 off | 5e-324 | 1.6653345369377348e-16 | 3.4e+307 |
| `stress_max_shear` | 365 | 238 | 31 lost, 207 off | 7.450580596923828e-09 | 1.4901161193847656e-08 | 1e+02 % |
| `stress_add` | 65 | 0 |  | | | |
| `stress_sub` | 65 | 0 |  | | | |
| `stress_scale` | 65 | 19 | 19 zero | | | |
| `von_mises_check` | 485 | 20 | 20 flag | | | |
| `tresca_check` | 485 | 85 | 85 flag | | | |
| `safety_factor` | 365 | 103 | 30 lost, 4 noise, 69 off | 0.9999999999999998 | 0.9999999999999996 | 2.2e-16 |
| `safety_factor_tresca` | 365 | 228 | 29 lost, 5 noise, 194 off | 1.0 | 0.5 | 50 % |
| `drucker_prager_check` | 365 | 32 | 32 flag | | | |
| `drucker_prager_from_mohr_coulomb` | 66 | 45 | 45 off | 0.5280176685688122 | 0.5280176685688124 | 4.2e-16 |
| `strain_volumetric` | 125 | 8 | 8 off | 607011042.5991782 | 607011042.5991783 | 2.0e-16 |
| `strain_deviatoric` | 125 | 76 | 4 lost, 2 noise, 70 off | -1.2126596023639042e-12 | -1.8189894035458565e-12 | 50 % |
| `strain_effective` | 365 | 150 | 7 noise, 143 off | 3.8805107275644936e-11 | 6.721241739457773e-11 | 73 % |
| `engineering_strain` | 248 | 24 | 17 lost, 7 off | 155216301062481.5 | 155216301062481.47 | 2.0e-16 |
| `true_strain` | 248 | 147 | 1 lost, 146 off | -1.5396731945696842e-16 | -1.1102230246251565e-16 | 28 % |
| `cantilever_deflection` | 103 | 38 | 3 lost, 35 off | 53299.26686948538 | 53299.266869485364 | 2.7e-16 |
| `cantilever_deflection_udl` | 103 | 49 | 4 lost, 45 off | 7.454784422732131e+57 | 7.454784422732129e+57 | 3.7e-16 |
| `simply_supported_deflection` | 103 | 47 | 3 lost, 44 off | 0.3885456654255882 | 0.3885456654255883 | 2.9e-16 |
| `simply_supported_deflection_udl` | 103 | 47 | 1 lost, 46 off | 5.2446207063462885e+135 | 5.2446207063462904e+135 | 3.7e-16 |
| `fixed_fixed_deflection` | 103 | 44 | 1 lost, 43 off | 1.2995181012841055e-42 | 1.2995314744650262e-42 | 1.0e-05 |
| `bending_stress` | 103 | 21 | 21 off | 4.95533182472242e-07 | 4.955331824722419e-07 | 2.1e-16 |
| `torsional_stress` | 103 | 21 | 21 off | 534.9315789473684 | 534.9315789473683 | 2.1e-16 |
| `shear_stress_beam` | 103 | 39 | 39 off | 4421461157416.829 | 4421461157416.83 | 2.2e-16 |
| `angle_of_twist` | 103 | 38 | 38 off | 8.528720010024171e+139 | 8.528720010024169e+139 | 2.5e-16 |
| `euler_buckling_load` | 103 | 47 | 47 off | 28.27954778841984 | 28.279547788419833 | 2.5e-16 |
| `moment_of_inertia_rect` | 103 | 30 | 1 lost, 29 off | -8.259810035981909e-41 | -8.259810035981907e-41 | 2.5e-16 |
| `moment_of_inertia_circle` | 103 | 48 | 48 off | 4987373074.034635 | 4987373074.034633 | 3.8e-16 |
| `moment_of_inertia_hollow_circle` | 103 | 57 | 1 lost, 56 off | -59636125553.867874 | -59636125553.86795 | 1.3e-15 |
| `moment_of_inertia_hollow_rect` | 103 | 42 | 1 lost, 41 off | 301845936.9599999 | 301845936.96000004 | 3.9e-16 |
| `polar_moment_circle` | 103 | 47 | 47 off | 5.373064501571633e-10 | 5.373064501571631e-10 | 3.8e-16 |
| `polar_moment_hollow_circle` | 103 | 50 | 49 off, 1 zero | 19303034257.216885 | 19303034257.21686 | 1.2e-15 |
| `section_modulus_rect` | 103 | 28 | 28 off | 33982737.06666666 | 33982737.06666667 | 2.2e-16 |
| `section_modulus_circle` | 103 | 38 | 38 off | 3.231694046e-315 | 3.23169404e-315 | 1.5e-09 |
| `material_presets` | 13 | 2 | 2 off | 69000000.0 | 62000000.0 | 10 % |
| `material_thermal_stress` | 82 | 21 | 21 off | 3.235348470823989e+60 | 3.235348470823988e+60 | 2.2e-16 |
| `material_at_temperature` | 160 | 62 | 20 sign, 42 off | 41649372631.391335 | 137207193604.85068 | 2.3e+02 % |
| `stiffness_matrix` | 61 | 26 | 13 lost, 13 off | 559005023.1105921 | 559005023.1105922 | 2.1e-16 |
| `compliance_matrix` | 61 | 18 | 11 off, 7 zero | 3.9527685107272064e-12 | 3.952768510727206e-12 | 2.0e-16 |
| `stress_from_strain_3d` | 101 | 43 | 27 lost, 16 off | -204037.2430584068 | -204037.24305840695 | 7.1e-16 |
| `strain_from_stress_3d` | 101 | 62 | 62 off | 3.948438746062784e-20 | 5.421010862427522e-20 | 37 % |
| `elastic_perfectly_plastic` | 83 | 12 | 12 flag | | | |
| `bilinear_hardening` | 83 | 42 | 16 flag, 1 lost, 21 off, 4 zero | -4.979560241539332e-19 | -8.329418978420369e-19 | 67 % |
| `ramberg_osgood_strain` | 47 | 13 | 1 lost, 12 off | 7186005729.293279 | 7186005729.293264 | 2.0e-15 |
| `ramberg_osgood_stress` | 46 | 27 | 1 list, 26 off | -486.6560118113158 | -650.8479368526183 | 34 % |
| `isotropic_hardening_apply_uniaxial` | 122 | 47 | 10 lost, 37 off | 1.0104520869643675e-06 | 1.010452086964081e-06 | 2.8e-13 |
| `kinematic_hardening_apply_uniaxial` | 122 | 65 | 24 lost, 40 off, 1 zero | 2.999211223061973e-10 | 4.959480938803576e-10 | 65 % |
| `combined_hardening_apply_uniaxial` | 122 | 49 | 12 lost, 35 off, 2 zero | 3.4565260622827344e-18 | 4.510642657361636e-18 | 30 % |
| `isotropic_hardening_current_yield` | 122 | 1 | 1 off | 265725824.03576294 | 265725824.03576297 | 1.1e-16 |
| `combined_hardening_current_yield` | 122 | 0 |  | | | |
| `johnson_cook_presets` | 3 | 0 |  | | | |
| `johnson_cook_flow_stress` | 121 | 49 | 49 off | 1.75363177090739e-08 | 1.1151735395531707e-08 | 36 % |
| `neo_hookean_from_moduli` | 62 | 0 |  | | | |
| `neo_hookean_from_elastic` | 81 | 31 | 16 lost, 15 off | 1.0938489013155978e-07 | 1.0938489013155975e-07 | 2.4e-16 |
| `neo_hookean_uniaxial_stress` | 62 | 26 | 13 lost, 13 off | -0.025626307759607732 | -0.02562671254104101 | 1.6e-05 |
| `neo_hookean_uniaxial_tangent` | 62 | 23 | 14 lost, 9 off | 3.341201991205591e+29 | 3.3412019912055905e+29 | 2.1e-16 |
| `neo_hookean_strain_energy` | 103 | 63 | 10 sign, 27 lost, 26 off | 298653572378.5099 | 1.3045830140239075e-07 | 1e+02 % |
| `orthotropic_stiffness_matrix` | 155 | 86 | 3 noise, 83 off | 1062066653247047.0 | 1062066653275149.4 | 2.6e-11 |
| `basquin_cycles` | 167 | 115 | 13 lost, 102 off | 1.6453317434189472e-208 | 1.6453317434188977e-208 | 3.0e-14 |
| `basquin_cycles_reversals` | 167 | 121 | 8 lost, 113 off | 6.272866672028393e-55 | 6.2728666720284375e-55 | 7.0e-15 |
| `miners_rule` | 67 | 24 | 19 off, 5 zero | 8.16326530612245 | 8.163265306122398 | 6.3e-15 |
| `endurance_limit_estimate` | 33 | 0 |  | | | |
| `goodman_correction` | 105 | 24 | 16 lost, 8 off | 48304057188.329094 | 48304057188.32902 | 1.6e-15 |
| `soderberg_correction` | 105 | 27 | 16 lost, 11 off | 214360932.48699462 | 214360932.48699412 | 2.4e-15 |
| `gerber_correction` | 105 | 30 | 21 lost, 9 off | 54671333.637148924 | 54671333.63714894 | 2.7e-16 |
| `stress_ratio` | 188 | 27 | 27 lost | | | |
| `stress_amplitude_mean` | 188 | 2 | 2 lost | | | |
| `coffin_manson_strain` | 87 | 29 | 29 off | 0.008263939582161928 | 0.00826393958216193 | 2.1e-16 |
| `coffin_manson_transition_life` | 87 | 63 | 1 lost, 62 off | 32791895.66311214 | 32791895.663112085 | 1.7e-15 |
| `marin_surface_factor` | 63 | 23 | 23 off | 488851.03822356305 | 1.0 | 1e+02 % |
| `marin_size_factor` | 145 | 26 | 26 off | 0.6330209069064974 | 0.6330209069064975 | 1.8e-16 |
| `marin_reliability_factor` | 69 | 10 | 10 off | 0.5000000000000001 | 0.5 | 2.2e-16 |
| `marin_corrected_endurance` | 42 | 15 | 15 off | 33766190.23854126 | 33766190.23854122 | 1.1e-15 |
| `extract_turning_points` | 246 | 56 | 56 list | | | |
| `rainflow_count` | 246 | 11 | 3 list, 4 sign, 4 off | -1.2031542898679985e-196 | -2.5511799837788236e-167 | 2.1e+29 |
| `rainflow_count_periodic` | 246 | 57 | 53 list, 3 lost, 1 off | -4.402270013069603e-163 | -8.804540026139206e-163 | 1e+02 % |
| `sn_interpolate` | 86 | 17 | 17 off | 31622.77660168379 | 100000.0 | 2.2e+02 % |
| `neuber_product` | 81 | 41 | 12 lost, 29 off | 13106.788232767582 | 13106.788232767578 | 2.8e-16 |
| `neuber_ramberg_osgood` | 33 | 27 | 1 lost, 26 off | 37037.73370336586 | 37037.733816766086 | 3.1e-09 |
| `ki_center_crack_infinite` | 102 | 24 | 24 off | -33834620.598461 | -33834620.598460995 | 2.2e-16 |
| `ki_edge_crack` | 102 | 101 | 101 off | 5.619301633796556e-16 | 5.6116744901825725e-16 | 0.14 % |
| `ki_penny_crack` | 102 | 41 | 41 off | 1717228.7076103184 | 1717228.707610319 | 2.7e-16 |
| `ki_center_crack_finite` | 154 | 63 | 63 off | -348909042307833.7 | -254955181063013.97 | 27 % |
| `ki_crack_at_hole` | 102 | 59 | 59 off | -2652062.568375963 | -2652062.5683759637 | 3.5e-16 |
| `critical_crack_length` | 102 | 27 | 27 off | 1.0479677024762191e-27 | 1.0479677024762188e-27 | 3.4e-16 |
| `fracture_stress` | 102 | 16 | 6 lost, 10 off | 9.54800394911179e-07 | 9.548003949111793e-07 | 2.2e-16 |
| `kic_from_energy_release` | 166 | 22 | 22 off | 1043598.2205174196 | 1043598.2205174207 | 1.0e-15 |
| `paris_law_rate` | 62 | 16 | 16 off | 1.5224770288211942e-08 | 1.522477028821194e-08 | 2.2e-16 |
| `paris_law_life` | 106 | 96 | 7 lost, 89 off | 3.984966027283145e-09 | 1.8545739980189004e-08 | 3.7e+02 % |
| `j_integral_from_sifs` | 83 | 37 | 1 lost, 36 off | 235.4566006398104 | 235.45660063981052 | 4.8e-16 |
| `j_integral_mode_i` | 166 | 42 | 42 off | 1124987933452.7893 | 1124987933452.7883 | 8.7e-16 |
| `k_from_j_integral` | 166 | 19 | 19 off | 7314393.584848273 | 7314393.5848482745 | 2.5e-16 |
| `bone_density_to_youngs_modulus` | 122 | 100 | 100 off | 35263035884.06815 | 35263035884.06814 | 4.3e-16 |
| `bone_density_to_yield_strength` | 122 | 77 | 77 off | 633966.49279985 | 633966.4927998503 | 5.5e-16 |
| `bone_safety_factor` | 122 | 58 | 34 lost, 1 noise, 23 off | 0.1827715976765833 | 0.18277159767658338 | 4.6e-16 |
| `muscle_force_to_tendon_stress` | 122 | 0 |  | | | |
| `collision_to_contact_stress` | 122 | 0 |  | | | |
| `velocity_to_strain_rate` | 122 | 0 |  | | | |
| `impact_to_fracture_volume` | 122 | 0 |  | | | |
| `temperature_to_thermal_strain` | 122 | 0 |  | | | |
| `e_field_to_piezo_stress` | 122 | 0 |  | | | |
| `tendon_strain_to_force` | 82 | 18 | 18 off | -1078326.975213517 | -1078326.9752135172 | 2.2e-16 |
| `thermal_gradient_to_stress` | 82 | 25 | 25 off | 1.433405375628578e+132 | 1.4334053756285783e+132 | 2.2e-16 |
| `magnetic_to_magnetostrictive_strain` | 62 | 9 | 9 off | 0.004070766157133203 | 0.004070766157133202 | 2.1e-16 |
| `mineral_fractions_to_density` | 65 | 23 | 1 lost, 22 off | 3967.6981618108184 | 3967.6981618108193 | 2.3e-16 |
| `grain_size_to_toughness_scale` | 45 | 3 | 3 off | 33.529725078410365 | 33.52972507841036 | 2.1e-16 |
| `lamina_presets` | 2 | 0 |  | | | |
| `lamina_nu21` | 71 | 9 | 1 lost, 8 off | 0.2826814307036259 | 0.28268143070362584 | 2.0e-16 |
| `lamina_stiffness_matrix` | 71 | 29 | 1 lost, 1 noise, 27 off | 3.0272452068617556e-15 | 3e-15 | 0.9 % |
| `lamina_transformed_stiffness` | 71 | 65 | 1 sign, 5 lost, 59 off | 2.52173935484274e-17 | 1.1920928955078126e-16 | 3.7e+02 % |
| `abd_matrix` | 86 | 84 | 1 sign, 21 lost, 21 noise, 41 off | 4.534905413926956e-34 | 2.433154581283238e-33 | 4.4e+02 % |
| `abd_inverse` | 82 | 76 | 2 list, 4 sign, 70 off | 1.5542264510905983e-175 | 9.101319759112823e-146 | 5.9e+29 |
| `laminate_ply_stresses` | 93 | 89 | 1 list, 5 noise, 83 off | 202244802.09963468 | 202244802.09927645 | 1.8e-12 |
| `max_stress_failure_index` | 127 | 1 | 1 lost | | | |
| `tsai_hill_failure_index` | 127 | 69 | 1 lost, 68 off | 18.168558050690457 | 18.168558050690475 | 9.8e-16 |
| `tsai_wu_failure_index` | 127 | 61 | 1 lost, 60 off | 1.0 | 0.9999999999999716 | 2.8e-14 |
| `tsai_wu_failure_index_custom` | 127 | 64 | 1 lost, 63 off | 0.08259699366084079 | 0.08259699366084101 | 2.7e-15 |
| `hashin_failure_with_alpha` | 127 | 55 | 1 lost, 54 off | 0.0017704262553666515 | 0.001770426255366651 | 2.4e-16 |
| `max_strain_failure_index` | 84 | 1 | 1 lost | | | |
| `transform_stress_to_material` | 150 | 78 | 78 off | 2.7710687929291118e-11 | 1.0048625869506612e-10 | 2.6e+02 % |
| `progressive_failure` | 41 | 0 |  | | | |
| `constrained_thermal_stress` | 201 | 124 | 23 lost, 73 off, 28 zero | -223375511.5189815 | -223375511.51898155 | 2.7e-16 |
| `mechanical_strain` | 200 | 67 | 57 off, 10 zero | 2.1082638111245585e-05 | 2.108263811124555e-05 | 1.6e-15 |
| `max_thermal_delta_t` | 201 | 86 | 86 off | 13.109680461792252 | 13.109680461792248 | 2.7e-16 |
| `grid_1d` | 201 | 177 | 23 flag, 17 lost, 100 off, 37 zero | 3232931.933920633 | 3232931.933920632 | 2.9e-16 |
| `thermal_fatigue_damage` | 153 | 145 | 117 off, 28 zero | 4.862740111802807e-42 | 4.862740111802767e-42 | 8.1e-15 |
| `steps_time` | 100 | 100 | 100 off | 12.541251748363711 | 12.541251750577741 | 1.8e-10 |
