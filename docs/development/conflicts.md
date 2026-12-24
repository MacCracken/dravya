# Conflicts with 1.2.1

Where dravya 1.2.1, the Rust crate, and the accurate result differ, the port gives the accurate one ([ADR 003](../adr/003-conflicts-with-1.2.1.md)). This page lists both values. `scripts/conflicts/report.py` writes it: it replays the proved rows ([ADR 002](../adr/002-one-error-limit.md)) through 1.2.1. Do not edit it by hand.

Arguments and results are in the units and the order that the functions document: SI, but for a grain size in mm, Paris' constants, which go with MPa sqrt(m), and the surface factor's `a`, which is for MPa; `[k]` is the k-th number of a result with several, counted from 0.

## By cause

The port is held to every exact value of this section by `tests/register.tcyr`.

### Yes or no, decided on rounded numbers

A state exactly at yield is at yield for `tresca_check`. The bars of `elastic_perfectly_plastic` are past yield, by less than rounding shows; exactly at yield a bar still is elastic, in both. 1.2.1 compares numbers that were rounded on the way, and misses both.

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

The port has the values of a cited standard, handbook or datasheet for a named product ([sources](sources.md)). A result is E, Poisson's ratio, yield strength, tensile strength, density and expansion. In order: aluminum 6061-T6, copper C11000, titanium Ti-6Al-4V, glass, rubber, concrete, oak, carbon fiber, stainless steel 304, gray cast iron, brass C36000 and HDPE. Steel's are the same in both.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `material_presets` | 1 | [0] | 68900000000.0 | 69000000000.0 |
| `material_presets` | 2 | [1] | 0.346 | 0.34 |
| `material_presets` | 2 | [2] | 69000000.0 | 62000000.0 |
| `material_presets` | 2 | [3] | 221000000.0 | 210000000.0 |
| `material_presets` | 2 | [4] | 8910.0 | 8960.0 |
| `material_presets` | 2 | [5] | 1.69e-05 | 1.7e-05 |
| `material_presets` | 3 | [0] | 113800000000.0 | 114000000000.0 |
| `material_presets` | 3 | [1] | 0.31 | 0.33 |
| `material_presets` | 4 | [1] | 0.2 | 0.22 |
| `material_presets` | 4 | [2] | 45000000.0 | 33000000.0 |
| `material_presets` | 4 | [3] | 45000000.0 | 33000000.0 |
| `material_presets` | 5 | [0] | 4450000.0 | 10000000.0 |
| `material_presets` | 5 | [1] | 0.4997 | 0.49 |
| `material_presets` | 5 | [2] | 26000000.0 | 15000000.0 |
| `material_presets` | 5 | [3] | 26000000.0 | 15000000.0 |
| `material_presets` | 5 | [4] | 1091.0 | 1100.0 |
| `material_presets` | 6 | [0] | 33000000000.0 | 30000000000.0 |
| `material_presets` | 6 | [2] | 2900000.0 | 30000000.0 |
| `material_presets` | 6 | [3] | 2900000.0 | 30000000.0 |
| `material_presets` | 6 | [4] | 2350.0 | 2400.0 |
| `material_presets` | 6 | [5] | 1e-05 | 1.2e-05 |
| `material_presets` | 7 | [0] | 12300000000.0 | 12000000000.0 |
| `material_presets` | 7 | [1] | 0.369 | 0.35 |
| `material_presets` | 7 | [2] | 51300000.0 | 40000000.0 |
| `material_presets` | 7 | [3] | 105000000.0 | 60000000.0 |
| `material_presets` | 7 | [4] | 762.0 | 600.0 |
| `material_presets` | 7 | [5] | 4.9e-06 | 5e-06 |
| `material_presets` | 8 | [1] | 0.28 | 0.27 |
| `material_presets` | 8 | [2] | 1500000000.0 | 1800000000.0 |
| `material_presets` | 8 | [3] | 1500000000.0 | 1800000000.0 |
| `material_presets` | 8 | [5] | 2e-08 | -5e-07 |
| `material_presets` | 9 | [0] | 200000000000.0 | 193000000000.0 |
| `material_presets` | 9 | [2] | 240000000.0 | 215000000.0 |
| `material_presets` | 9 | [3] | 620000000.0 | 505000000.0 |
| `material_presets` | 9 | [4] | 7900.0 | 8000.0 |
| `material_presets` | 9 | [5] | 1.66e-05 | 1.73e-05 |
| `material_presets` | 10 | [0] | 135000000000.0 | 130000000000.0 |
| `material_presets` | 10 | [2] | 195000000.0 | 276000000.0 |
| `material_presets` | 10 | [3] | 300000000.0 | 293000000.0 |
| `material_presets` | 10 | [4] | 7250.0 | 7200.0 |
| `material_presets` | 10 | [5] | 1.1e-05 | 1.08e-05 |
| `material_presets` | 11 | [0] | 96500000000.0 | 100000000000.0 |
| `material_presets` | 11 | [1] | 0.32 | 0.31 |
| `material_presets` | 11 | [2] | 124000000.0 | 140000000.0 |
| `material_presets` | 11 | [3] | 338000000.0 | 340000000.0 |
| `material_presets` | 12 | [1] | 0.45 | 0.42 |
| `material_presets` | 12 | [2] | 23000000.0 | 26000000.0 |
| `material_presets` | 12 | [4] | 960.0 | 950.0 |
| `material_presets` | 12 | [5] | 0.00018 | 0.00012 |

### Two cracks at a hole

1.2.1 has a fit of Tada's that is up to 1 % high for short cracks and 2.1 % low for long ones. The port has Schijve's (1983, Eq. 5), within 0.3 % of Rooke & Tweed's solution. The cracks here are 0.1, 0.5, 1.5 and 5 times the hole's radius.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `ki_crack_at_hole` | 1e8, 0.001, 0.01 |  | 15606160.263065413 | 15766406.547102815 |
| `ki_crack_at_hole` | 1e8, 0.005, 0.01 |  | 22964917.725661263 | 22865401.22912782 |
| `ki_crack_at_hole` | 1e8, 0.015, 0.01 |  | 28785722.50676817 | 28121946.53619193 |
| `ki_crack_at_hole` | 1e8, 0.05, 0.01 |  | 43594526.06060602 | 43183126.76496796 |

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

### Plies that have failed

1.2.1's default factors are 0.07 for a failed fiber, applied to E1, E2 and G12, and 0.14 for a failed matrix, without a source. Tan & Perez (1993), where the numbers are from, fitted 0.07 and 0.14 to E1 for fibers failed in tension and in compression, and 0.2 and 0.4 to E2 and G12 for the matrix. The port has these four. The arguments are the forces, the four factors, the passes allowed and the plies; the results are the passes, whether it holds, whether it has collapsed, a flag for each ply's fibers and matrix, and E1, E2, G12 and nu12 of each ply.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `progressive_failure` | 200000.0, 0.0, 0.0, 0.07, 0.14, 0.2, .. (52 numbers) | [16] | 2200000000.0 | 1540000000.0000002 |
| `progressive_failure` | 200000.0, 0.0, 0.0, 0.07, 0.14, 0.2, .. (52 numbers) | [17] | 1100000000.0 | 770000000.0000001 |
| `progressive_failure` | 200000.0, 0.0, 0.0, 0.07, 0.14, 0.2, .. (52 numbers) | [20] | 2200000000.0 | 1540000000.0000002 |
| | | | | and 1 more of its 27 numbers |
| `progressive_failure` | -1.5e6, 0.0, 0.0, 0.07, 0.14, 0.2, .. (52 numbers) | [11] | 19320000000.0 | 9660000000.0 |
| `progressive_failure` | -1.5e6, 0.0, 0.0, 0.07, 0.14, 0.2, .. (52 numbers) | [12] | 11000000000.0 | 770000000.0000001 |
| `progressive_failure` | -1.5e6, 0.0, 0.0, 0.07, 0.14, 0.2, .. (52 numbers) | [24] | 11000000000.0 | 770000000.0000001 |
| | | | | and 9 more of its 27 numbers |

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

NaN in, NaN out, and what is not known is not called sound. 1.2.1 gives a number, or a yes, in these.

| Function | Arguments | Result | Exact | 1.2.1 |
|---|---|---|---|---|
| `stress_ratio` | nan, 0.0 |  | nan | 1.0 |
| `marin_size_factor` | nan |  | nan | 0.6330209069064974 |
| `elastic_perfectly_plastic` | 2e11, nan, 0.001 | [0] | nan | 200000000.0 |
| `strain_from_stress` | 0.0, nan |  | nan | 0.0 |
| `safety_factor` | 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, nan |  | nan | inf |
| `ki_center_crack_finite` | 1e8, 0.01, nan |  | nan | 0.0 |
| `ki_crack_at_hole` | 1e8, nan, 0.01 |  | nan | 0.0 |
| `basquin_cycles` | nan, 1e9, -0.1 |  | nan | 0.0 |
| `goodman_correction` | 1e8, 5e7, nan |  | nan | inf |
| `impact_to_fracture_volume` | nan, 0.0001 |  | nan | 0.0 |
| `bone_safety_factor` | 1e7, nan |  | nan | 0.0 |
| `neo_hookean_uniaxial_stress` | 500000.0, 1e-9, nan |  | nan | 0.0 |
| `stiffness_matrix` | 2e11, nan | [0] | nan | 0.0 |
| `stiffness_matrix` | 2e11, nan | [1] | nan | 0.0 |
| `stiffness_matrix` | 2e11, nan | [2] | nan | 0.0 |
| | | | | and 9 more of its 36 numbers |
| `lamina_stiffness_matrix` | 1.38e11, nan, 7.1e9, 0.28, 1.5e9, 9e8, 2.7e7, 2e8, 8e7 | [0] | nan | 0.0 |
| `lamina_stiffness_matrix` | 1.38e11, nan, 7.1e9, 0.28, 1.5e9, 9e8, 2.7e7, 2e8, 8e7 | [1] | nan | 0.0 |
| `lamina_stiffness_matrix` | 1.38e11, nan, 7.1e9, 0.28, 1.5e9, 9e8, 2.7e7, 2e8, 8e7 | [3] | nan | 0.0 |
| | | | | and 2 more of its 9 numbers |
| `johnson_cook_flow_stress` | 9e7, 2.92e8, 0.31, 0.025, 1.09, 1.0, 293.0, 1356.0, nan, 1.0, 293.0 |  | nan | 90000000.0 |
| `paris_law_life` | 1e-11, 3.0, nan, 0.01, 0.02 |  | nan | inf |
| `hashin_failure_with_alpha` | nan, 0.0, 0.0, 1.38e11, 1.1e10, 5.5e9, .. (13 numbers) | [0] | nan | 0.0 |
| `hashin_failure_with_alpha` | nan, 0.0, 0.0, 1.38e11, 1.1e10, 5.5e9, .. (13 numbers) | [1] | nan | 0.0 |
| `hashin_verdicts` | 2.0, 0.0, nan, 0.0 | [3] | yes | no |
| `progressive_failure` | nan, 0.0, 0.0, 0.07, 0.14, 0.2, .. (19 numbers) | [1] | no | yes |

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

26687 rows of 148 functions, those that `scripts/truth/digests.txt` pins (`2a7474e2b565eddb`) but for `bridges` and `contact`, whose functions 1.2.1 does not have; 1.2.1 gives the exact result in 17848 of them. The rows are chosen to be hard as well as everyday, so the shares say nothing about everyday use.

| Kind | Rows | What 1.2.1 gives |
|---|---|---|
| flag | 318 | yes for no, or no for yes |
| list | 135 | a list of another length, or a refusal |
| sign | 112 | the wrong sign |
| lost | 1611 | 0, infinity or NaN for a number, or a number for NaN |
| noise | 196 | a number where the exact value is 0 |
| off | 6302 | a number that differs |
| zero | 165 | -0 for +0 or the reverse |

A row counts once, as the first kind above that it shows. The last columns are the number that is most off relative to the exact one, among those of kind *off*.

| Function | Rows | Differ | Kinds | Exact | 1.2.1 | Off by |
|---|---|---|---|---|---|---|
| `hookes_law` | 191 | 0 |  | | | |
| `bulk_modulus` | 218 | 61 | 15 lost, 46 off | 17689542.778225165 | 17689542.77822517 | 2.1e-16 |
| `shear_modulus` | 218 | 38 | 17 lost, 21 off | 585438.49862463 | 585438.4986246302 | 2.0e-16 |
| `lame_lambda` | 218 | 94 | 28 lost, 66 off | -32031969017.453384 | -32031969017.453392 | 2.4e-16 |
| `strain_from_stress` | 193 | 24 | 24 lost | | | |
| `youngs_from_shear` | 218 | 21 | 21 off | 2176955626.768138 | 2176955626.7681384 | 2.2e-16 |
| `youngs_from_bulk_shear` | 271 | 124 | 56 lost, 68 off | 40391698512.92397 | 40391698512.92396 | 3.8e-16 |
| `poisson_from_bulk_shear` | 271 | 106 | 53 lost, 53 off | 0.008886255924170592 | 0.008886255924170567 | 2.7e-15 |
| `plane_stress_modulus` | 218 | 72 | 40 lost, 32 off | 930416248092.732 | 930416248092.7324 | 3.9e-16 |
| `plane_strain_modulus` | 218 | 97 | 29 lost, 67 off, 1 zero | 115547411.21909581 | 115547411.21909578 | 2.6e-16 |
| `p_wave_modulus` | 98 | 36 | 14 lost, 21 off, 1 zero | 34749619.585758455 | 34749619.58575845 | 2.1e-16 |
| `poisson_from_youngs_shear` | 281 | 90 | 18 lost, 72 off | 1.328862185467319e-16 | 2.220446049250313e-16 | 67 % |
| `stress_hydrostatic` | 291 | 68 | 67 off, 1 zero | -32606249.200090677 | -32606249.200090688 | 3.4e-16 |
| `stress_i1` | 292 | 19 | 18 off, 1 zero | 1.0000000000000002 | 1.0 | 2.2e-16 |
| `stress_i2` | 453 | 112 | 6 sign, 5 lost, 99 off, 2 zero | -570726471.6548326 | -10994089984.0 | 1.8e+01 |
| `stress_i3` | 453 | 106 | 12 sign, 8 lost, 77 off, 9 zero | -168.84839091060712 | -3.6893488147419103e+19 | 2.2e+17 |
| `stress_j2` | 453 | 115 | 115 off | 1458885817.7268252 | 1458885817.7268257 | 3.3e-16 |
| `stress_von_mises` | 573 | 89 | 89 off | 8400556.778375246 | 8400556.778375244 | 2.2e-16 |
| `stress_octahedral_shear` | 453 | 102 | 102 off | 30219045.367328446 | 30219045.367328454 | 2.5e-16 |
| `stress_deviatoric` | 249 | 144 | 8 lost, 3 noise, 131 off, 2 zero | 2.4253192047278085e-12 | 3.637978807091713e-12 | 50 % |
| `stress_principal_stresses` | 369 | 320 | 51 sign, 1 lost, 95 noise, 173 off | 5e-324 | 1.6653345369377348e-16 | 3.4e+307 |
| `stress_max_shear` | 453 | 244 | 31 lost, 213 off | 1.1368683772161603e-13 | 2.2737367544323206e-13 | 1e+02 % |
| `stress_add` | 69 | 0 |  | | | |
| `stress_sub` | 69 | 1 | 1 zero | | | |
| `stress_scale` | 69 | 20 | 20 zero | | | |
| `von_mises_check` | 489 | 28 | 28 flag | | | |
| `tresca_check` | 489 | 74 | 74 flag | | | |
| `safety_factor` | 467 | 107 | 35 lost, 2 noise, 70 off | 1.0 | 1.0000000000000002 | 2.2e-16 |
| `safety_factor_tresca` | 467 | 225 | 35 lost, 2 noise, 188 off | 1.0000000000000002 | 0.5000000000000001 | 50 % |
| `drucker_prager_check` | 369 | 34 | 34 flag | | | |
| `drucker_prager_from_mohr_coulomb` | 70 | 51 | 51 off | 0.5280176685688122 | 0.5280176685688124 | 4.2e-16 |
| `strain_volumetric` | 171 | 7 | 6 off, 1 zero | 257.7 | 257.70000000000005 | 2.2e-16 |
| `strain_deviatoric` | 129 | 77 | 5 lost, 4 noise, 66 off, 2 zero | 4.967053731282552e-09 | 1.4901161193847656e-08 | 2e+02 % |
| `strain_effective` | 453 | 145 | 2 noise, 143 off | 7.761021455128987e-11 | 1.3442483478915545e-10 | 73 % |
| `engineering_strain` | 280 | 39 | 35 lost, 4 off | 2201.305967314443 | 2201.3059673144435 | 2.1e-16 |
| `true_strain` | 280 | 152 | 4 lost, 148 off | -5.042993992378512e-16 | -5.551115123125785e-16 | 10 % |
| `cantilever_deflection` | 159 | 52 | 3 lost, 49 off | 5.774794961751734e-22 | 5.774794961751732e-22 | 3.3e-16 |
| `cantilever_deflection_udl` | 159 | 51 | 4 lost, 47 off | -1160.6633997616736 | -1160.6633997616732 | 3.9e-16 |
| `simply_supported_deflection` | 159 | 48 | 6 lost, 42 off | -0.0001872861072243592 | -0.00018728610722435924 | 2.9e-16 |
| `simply_supported_deflection_udl` | 159 | 62 | 7 lost, 55 off | 0.007889351149199293 | 0.00788935114919929 | 4.4e-16 |
| `fixed_fixed_deflection` | 159 | 48 | 6 lost, 42 off | 6.024645838266256e-16 | 6.024645838266258e-16 | 3.3e-16 |
| `bending_stress` | 145 | 26 | 2 lost, 24 off | 1.1978405341707964e-10 | 1.1978405341707967e-10 | 2.2e-16 |
| `torsional_stress` | 145 | 22 | 2 lost, 20 off | 7.658531690982345e-152 | 7.658531690982344e-152 | 2.2e-16 |
| `shear_stress_beam` | 159 | 37 | 2 lost, 35 off | 0.4756505534643689 | 0.475650553464369 | 2.3e-16 |
| `angle_of_twist` | 159 | 38 | 2 lost, 36 off | 8975.472156574911 | 8975.47215657491 | 2.0e-16 |
| `euler_buckling_load` | 145 | 56 | 2 lost, 54 off | 1.8938207655358956e+117 | 1.893820765535895e+117 | 3.0e-16 |
| `moment_of_inertia_rect` | 131 | 27 | 3 lost, 24 off | 31770540717.549076 | 31770540717.549084 | 2.4e-16 |
| `moment_of_inertia_circle` | 117 | 48 | 48 off | 8.067604433917872e+19 | 8.067604433917868e+19 | 4.1e-16 |
| `moment_of_inertia_hollow_circle` | 131 | 48 | 1 lost, 47 off | 32649426220.94489 | 32649426220.944946 | 1.8e-15 |
| `moment_of_inertia_hollow_rect` | 159 | 34 | 2 lost, 32 off | 28926156.138446633 | 28926156.13844649 | 4.9e-15 |
| `polar_moment_circle` | 117 | 53 | 53 off | 3.376193101895486e+25 | 3.376193101895487e+25 | 2.5e-16 |
| `polar_moment_hollow_circle` | 131 | 47 | 3 lost, 42 off, 2 zero | 42334682991.99142 | 42334682991.991325 | 2.2e-15 |
| `section_modulus_rect` | 131 | 29 | 29 off | 0.06644342353777702 | 0.06644342353777703 | 2.1e-16 |
| `section_modulus_circle` | 117 | 29 | 29 off | 138639047.0690673 | 138639047.06906727 | 2.1e-16 |
| `material_presets` | 13 | 12 | 1 sign, 11 off | 2900000.0 | 30000000.0 | 9.3e+02 % |
| `material_thermal_stress` | 124 | 23 | 23 off | -274230427.2149604 | -274230427.21496034 | 2.2e-16 |
| `material_at_temperature` | 160 | 69 | 21 sign, 48 off | -3205349128.759237 | -105568230492.96208 | 3.2e+01 |
| `stiffness_matrix` | 69 | 39 | 20 lost, 19 off | 136226606.73021045 | 136226606.73021048 | 2.2e-16 |
| `compliance_matrix` | 65 | 24 | 1 lost, 16 off, 7 zero | 8.557505382042865e-06 | 8.557505382042863e-06 | 2.0e-16 |
| `stress_from_strain_3d` | 117 | 63 | 33 lost, 30 off | -0.05566249070368887 | -0.055662490703689116 | 4.4e-15 |
| `strain_from_stress_3d` | 117 | 77 | 7 lost, 70 off | -2.42192389794801e-15 | -2.220446049250313e-15 | 8.3 % |
| `elastic_perfectly_plastic` | 101 | 20 | 15 flag, 3 lost, 2 zero | | | |
| `bilinear_hardening` | 101 | 46 | 18 flag, 3 lost, 19 off, 6 zero | -4.226288732876575e-18 | -6.564227781820169e-18 | 55 % |
| `ramberg_osgood_strain` | 103 | 51 | 35 lost, 16 off | -146853.66790284775 | -146853.6679028473 | 3.2e-15 |
| `ramberg_osgood_stress` | 55 | 36 | 1 list, 35 off | 24.649661228623582 | 39.55273878668933 | 60 % |
| `isotropic_hardening_apply_uniaxial` | 158 | 59 | 12 lost, 1 noise, 46 off | 2000000000.0 | 5500000000.0 | 1.8e+02 % |
| `kinematic_hardening_apply_uniaxial` | 158 | 60 | 16 lost, 1 noise, 43 off | 2000000000.0 | 5500000000.0 | 1.8e+02 % |
| `combined_hardening_apply_uniaxial` | 166 | 65 | 26 lost, 2 noise, 36 off, 1 zero | 2000000000.0 | 5500000000.0 | 1.8e+02 % |
| `isotropic_hardening_current_yield` | 176 | 2 | 2 off | 53173165.806029074 | 53173165.80602908 | 1.4e-16 |
| `combined_hardening_current_yield` | 176 | 1 | 1 off | 95043388.95612228 | 95043388.95612226 | 1.6e-16 |
| `johnson_cook_presets` | 3 | 0 |  | | | |
| `johnson_cook_flow_stress` | 403 | 132 | 67 lost, 63 off, 2 zero | 1.0751160801639328e-08 | 6.179933808664884e-09 | 43 % |
| `neo_hookean_from_moduli` | 64 | 1 | 1 lost | | | |
| `neo_hookean_from_elastic` | 91 | 44 | 26 lost, 18 off | 9.110928713723291e-11 | 9.110928713723294e-11 | 2.8e-16 |
| `neo_hookean_uniaxial_stress` | 90 | 52 | 37 lost, 15 off | -84.00493044020185 | -84.00493043950827 | 8.3e-12 |
| `neo_hookean_uniaxial_tangent` | 90 | 41 | 34 lost, 7 off | 136002518.34526843 | 136002518.34526846 | 2.2e-16 |
| `neo_hookean_strain_energy` | 159 | 76 | 3 sign, 40 lost, 33 off | -2.6544585442737977e-12 | -6.895126412921476e-11 | 2.5e+01 |
| `orthotropic_stiffness_matrix` | 182 | 120 | 27 lost, 3 noise, 90 off | 9897664210907304.0 | 9897664210436618.0 | 4.8e-11 |
| `basquin_cycles` | 220 | 150 | 40 lost, 110 off | 2.827451553958832e+176 | 2.82745155395889e+176 | 2.0e-14 |
| `basquin_cycles_reversals` | 220 | 145 | 45 lost, 100 off | 4.746725190262191e-177 | 4.746725190262347e-177 | 3.3e-14 |
| `miners_rule` | 102 | 29 | 3 lost, 1 noise, 18 off, 7 zero | 8.16326530612245 | 8.163265306122398 | 6.3e-15 |
| `endurance_limit_estimate` | 47 | 0 |  | | | |
| `goodman_correction` | 148 | 43 | 36 lost, 7 off | 58515792.380787194 | 58515792.380787104 | 1.5e-15 |
| `soderberg_correction` | 148 | 43 | 37 lost, 6 off | 33788397.54329792 | 33788397.54329793 | 4.4e-16 |
| `gerber_correction` | 148 | 46 | 38 lost, 8 off | 10352797158.335463 | 10352797158.335474 | 1.1e-15 |
| `stress_ratio` | 216 | 39 | 39 lost | | | |
| `stress_amplitude_mean` | 188 | 2 | 2 lost | | | |
| `coffin_manson_strain` | 176 | 51 | 13 lost, 38 off | 0.06285610613605447 | 0.06285610613605448 | 2.2e-16 |
| `coffin_manson_transition_life` | 162 | 84 | 18 lost, 66 off | 3.162432489485245e+16 | 3.162432489485255e+16 | 3.3e-15 |
| `marin_surface_factor` | 106 | 37 | 6 lost, 31 off | 488851.03822356305 | 1.0 | 1e+02 % |
| `marin_size_factor` | 159 | 40 | 14 lost, 26 off | 0.6330209069064974 | 0.6330209069064975 | 1.8e-16 |
| `marin_reliability_factor` | 83 | 10 | 10 off | 0.5000000000000001 | 0.5 | 2.2e-16 |
| `marin_corrected_endurance` | 112 | 14 | 14 off | 46232892.380251996 | 46232892.38025198 | 3.2e-16 |
| `extract_turning_points` | 246 | 53 | 53 list | | | |
| `rainflow_count` | 246 | 14 | 4 list, 7 sign, 3 off | 3.63767383584696e-193 | 8.029687424715436e-163 | 2.2e+30 |
| `rainflow_count_periodic` | 246 | 57 | 56 list, 1 lost | 8.77966306915003e-172 | 1.755932613830006e-171 | 1e+02 % |
| `sn_interpolate` | 104 | 78 | 9 lost, 69 off | 31622.77660168379 | 100000.0 | 2.2e+02 % |
| `neuber_product` | 123 | 41 | 20 lost, 21 off | 16.4525911156674 | 16.452591115667403 | 2.2e-16 |
| `neuber_ramberg_osgood` | 45 | 27 | 1 lost, 26 off | 7.097014955448451e-05 | 7.097015071697123e-05 | 1.6e-08 |
| `ki_center_crack_infinite` | 130 | 31 | 31 off | -1072007.4726655013 | -1072007.4726655015 | 2.2e-16 |
| `ki_edge_crack` | 130 | 101 | 101 off | -131033614.12037778 | -130855760.66842131 | 0.14 % |
| `ki_penny_crack` | 130 | 40 | 40 off | -1832131.1900984854 | -1832131.190098486 | 2.5e-16 |
| `ki_center_crack_finite` | 201 | 91 | 24 lost, 67 off | -184453551909703.06 | -142895221232945.28 | 23 % |
| `ki_crack_at_hole` | 151 | 106 | 22 lost, 84 off | -213519.89617946994 | -208738.9848733703 | 2.2 % |
| `critical_crack_length` | 130 | 31 | 8 lost, 23 off | 2.801898672983297e-19 | 2.801898672983298e-19 | 3.4e-16 |
| `fracture_stress` | 130 | 25 | 15 lost, 10 off | 3.962275499134421e-09 | 3.962275499134422e-09 | 2.1e-16 |
| `kic_from_energy_release` | 212 | 27 | 12 lost, 14 off, 1 zero | 146061544.8710062 | 146061544.87100622 | 2.0e-16 |
| `paris_law_rate` | 106 | 26 | 8 lost, 18 off | 3.7724986619880415e-09 | 3.772498661988041e-09 | 2.2e-16 |
| `paris_law_life` | 189 | 156 | 46 lost, 110 off | 1.3281653311860331e-09 | 3.0143068816671712e-09 | 1.3e+02 % |
| `j_integral_from_sifs` | 153 | 45 | 7 lost, 38 off | 25899.678120045533 | 25899.678120045526 | 2.8e-16 |
| `j_integral_mode_i` | 212 | 33 | 3 lost, 1 noise, 29 off | 3.757367084977686e+16 | 3.757367084977688e+16 | 4.3e-16 |
| `k_from_j_integral` | 212 | 28 | 4 lost, 2 noise, 21 off, 1 zero | 42833795.06614692 | 42833795.066146895 | 5.2e-16 |
| `bone_density_to_youngs_modulus` | 136 | 101 | 101 off | 208632151.34762338 | 208632151.34762347 | 4.3e-16 |
| `bone_density_to_yield_strength` | 136 | 92 | 14 lost, 78 off | 936769.7086030568 | 936769.7086030574 | 6.2e-16 |
| `bone_safety_factor` | 150 | 70 | 52 lost, 18 off | 0.001161240246704622 | 0.0011612402467046225 | 3.7e-16 |
| `muscle_force_to_tendon_stress` | 150 | 3 | 3 lost | | | |
| `collision_to_contact_stress` | 150 | 4 | 4 lost | | | |
| `velocity_to_strain_rate` | 150 | 5 | 5 lost | | | |
| `impact_to_fracture_volume` | 150 | 14 | 14 lost | | | |
| `temperature_to_thermal_strain` | 150 | 0 |  | | | |
| `e_field_to_piezo_stress` | 150 | 0 |  | | | |
| `tendon_strain_to_force` | 124 | 20 | 20 off | -5.289421969589408e-82 | -5.289421969589407e-82 | 2.2e-16 |
| `thermal_gradient_to_stress` | 138 | 28 | 28 off | -7.662588640687601e+59 | -7.662588640687599e+59 | 2.3e-16 |
| `magnetic_to_magnetostrictive_strain` | 104 | 28 | 18 lost, 10 off | -7.891344245620787e-06 | -7.891344245620785e-06 | 2.1e-16 |
| `mineral_fractions_to_density` | 68 | 23 | 1 lost, 22 off | 3967.6981618108184 | 3967.6981618108193 | 2.3e-16 |
| `grain_size_to_toughness_scale` | 59 | 8 | 8 off | 73.50203977650571 | 73.50203977650573 | 1.9e-16 |
| `lamina_presets` | 2 | 0 |  | | | |
| `lamina_nu21` | 129 | 17 | 9 lost, 8 off | 0.03853078359573211 | 0.0385307835957321 | 1.8e-16 |
| `lamina_stiffness_matrix` | 87 | 51 | 16 lost, 1 noise, 34 off | 3.0272452068617556e-15 | 3e-15 | 0.9 % |
| `lamina_transformed_stiffness` | 89 | 75 | 19 lost, 56 off | -1.8790524409950107e-23 | -1.0587911840678754e-22 | 4.6e+02 % |
| `abd_matrix` | 92 | 87 | 1 sign, 15 lost, 20 noise, 51 off | -1.800987684147953e-30 | -1.4598927487699428e-29 | 7.1e+02 % |
| `abd_inverse` | 82 | 76 | 2 list, 7 sign, 1 lost, 66 off | -1.9014609897348706e-150 | -4.431725165805294e-64 | 2.3e+86 |
| `laminate_ply_stresses` | 195 | 163 | 19 list, 3 sign, 3 lost, 55 noise, 83 off | 1.7627865820463417e-58 | 1.0900324475663169e-44 | 6.2e+13 |
| `max_stress_failure_index` | 216 | 2 | 2 lost | | | |
| `tsai_hill_failure_index` | 216 | 70 | 1 lost, 69 off | -1.1338079463752138 | -1.1338079463752169 | 2.7e-15 |
| `tsai_wu_failure_index` | 216 | 74 | 2 lost, 72 off | 2.0 | 2.000000000000007 | 3.6e-15 |
| `tsai_wu_failure_index_custom` | 216 | 70 | 2 lost, 68 off | 3.0 | 2.999999999999993 | 2.4e-15 |
| `hashin_failure_with_alpha` | 216 | 103 | 10 lost, 93 off | 0.08785013402242264 | 0.08785013402242267 | 3.2e-16 |
| `hashin_verdicts` | 184 | 53 | 53 flag | | | |
| `max_strain_failure_index` | 93 | 2 | 2 lost | | | |
| `transform_stress_to_material` | 150 | 84 | 84 off | 1.719513199866133e-09 | 6.235408109399085e-09 | 2.6e+02 % |
| `progressive_failure` | 208 | 150 | 71 flag, 2 lost, 1 noise, 76 off | 1170000000.0 | 39000000000.0 | 3.2e+01 |
| `constrained_thermal_stress` | 201 | 132 | 27 lost, 82 off, 23 zero | -3249664.199019125 | -3249664.199019126 | 2.9e-16 |
| `mechanical_strain` | 202 | 68 | 61 off, 7 zero | -1.5252561233472576e-07 | -1.5252561233472537e-07 | 2.6e-15 |
| `max_thermal_delta_t` | 214 | 93 | 11 lost, 82 off | 1025.6263238783035 | 1025.6263238783038 | 2.2e-16 |
| `grid_1d` | 201 | 172 | 25 flag, 8 lost, 104 off, 35 zero | -1591408896.1534936 | -1591408896.1534932 | 3.0e-16 |
| `thermal_fatigue_damage` | 172 | 148 | 5 lost, 113 off, 30 zero | 3.4823639810794085e-40 | 3.482363981079424e-40 | 4.5e-15 |
| `steps_time` | 114 | 100 | 100 off | 11980130.473662602 | 11980130.475807214 | 1.8e-10 |
