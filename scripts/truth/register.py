"""register.py - the cases of the conflict register, by cause: inputs as a program would give them, answered by the other
modules' functions. scripts/conflicts/report.py puts 1.2.1's answers beside these in docs/development/conflicts.md, and
tests/register.tcyr holds the port to them."""
import base
import solids
import metals
import laminates
import thermal

base.CASES.clear()                                                 # theirs are not this module's

NAN, PI = laminates.math.nan, laminates.math.pi
STEEL = [200e9, 0.3, 250e6, 1.2e-5]
T300 = laminates.T300
TENSION = [250e6, 0.0, 0.0, 0.0, 0.0, 0.0]
PLANE = [100e6, 50e6, 0.0, 30e6, 0.0, 0.0]
SOLID = [100e6, 50e6, 30e6, 20e6, 10e6, 5e6]


def plies(t, *angles):
    return [x for a in angles for x in T300 + [a, t]]


CAUSES = [
    ("Yes or no, decided on rounded numbers",
     "A state exactly at yield is at yield for `tresca_check`. The bars of `elastic_perfectly_plastic` are past yield, by less "
     "than rounding shows; exactly at yield a bar still is elastic, in both. 1.2.1 compares numbers that were rounded on the way, and "
     "misses both.",
     {"tresca_check": [TENSION + [250e6], [100e6] + [0.0] * 5 + [100e6], [0.0, 0.0, 0.0, 125e6, 0.0, 0.0, 250e6]],
      "elastic_perfectly_plastic": [[200e9, 250e6, 0.00125], [69e9, 276e6, 0.004], [117e9, 62e6, 0.0005299145299145299]]}),
    ("Principal stresses of simple states",
     "The trigonometric solution of the cubic loses digits, so that a bar in plain tension has three principal stresses and "
     "a shear a little below half its stress.",
     {"stress_principal_stresses": [TENSION, PLANE, SOLID], "stress_max_shear": [TENSION, PLANE],
      "safety_factor_tresca": [TENSION + [500e6], PLANE + [250e6]],
      "stress_deviatoric": [[0.1, 0.1, 0.1, 0.0, 0.0, 0.0]], "strain_effective": [[0.1, 0.1, 0.1, 0.0, 0.0, 0.0]]}),
    ("Material values",
     "The port has the values of a cited standard, handbook or datasheet for a named product ([sources](sources.md)). A result "
     "is E, Poisson's ratio, yield strength, tensile strength, density and expansion. In order: aluminum 6061-T6, copper "
     "C11000, titanium Ti-6Al-4V, glass, rubber, concrete, oak, carbon fiber, stainless steel 304, gray cast iron, brass "
     "C36000 and HDPE. Steel's are the same in both.",
     {"material_presets": [[k] for k in range(1, 13)]}),
    ("Two cracks at a hole",
     "1.2.1 has a fit of Tada's that is up to 1 % high for short cracks and 2.1 % low for long ones. The port has Schijve's (1983, Eq. 5), within 0.3 % of Rooke & Tweed's "
     "solution. The cracks here are 0.1, 0.5, 1.5 and 5 times the hole's radius.",
     {"ki_crack_at_hole": [[100e6, 0.001, 0.01], [100e6, 0.005, 0.01], [100e6, 0.015, 0.01], [100e6, 0.05, 0.01]]}),
    ("Edge crack factor",
     "1.2.1 has the rounded factor 1.12. The exact one for an edge crack in a half-plane is 1.12152225523... (Wigglesworth "
     "1957, Koiter 1965): every result was 0.14 % low.",
     {"ki_edge_crack": [[100e6, 0.005], [250e6, 0.001]]}),
    ("Energy of a nearly incompressible solid",
     "Below D1 = 1e-12 1/Pa, a bulk modulus above 2 TPa, 1.2.1 leaves the volumetric term out.",
     {"neo_hookean_strain_energy": [[0.5e6, 5e-13, 3.0, 1.001], [0.5e6, 1e-9, 3.0, 1.001]]}),
    ("Roots that stop early",
     "1.2.1 stops when the residual is below the caller's `tol` (1e-6 here, with 50 iterations, as its own tests have it), "
     "or gives up. The port finds the root itself and takes neither argument.",
     {"ramberg_osgood_stress": [[200e9, 1000e6, 10.0, 0.002], [200e9, 1000e6, 10.0, 0.01], [200e9, 1000e6, 50.0, 0.5],
                                [200e9, 1000e6, 50.0, 1e10]],
      "neuber_ramberg_osgood": [[2.5, 150e6, 200e9, 1000e6, 10.0], [4.0, 400e6, 200e9, 1000e6, 10.0]]}),
    ("Materials that cannot exist",
     "Constants that would give energy back (a stiffness that is not positive definite) are refused: every entry is 0. 1.2.1 "
     "looks at one determinant only and gives a matrix. Its lamina with E1 = 0 keeps a coupling term.",
     {"orthotropic_stiffness_matrix": [[1e9] * 6 + [2.0, 2.0, -2.0], [1e9, 1e9, 1e9, 1e9, -1e9, 1e9, 0.3, 0.3, 0.3]],
      "lamina_stiffness_matrix": [[0.0, 10e9, 1e9, 0.3] + T300[4:]]}),
    ("Plies that have failed",
     "1.2.1's default factors are 0.07 for a failed fiber, applied to E1, E2 and G12, and 0.14 for a failed matrix, without a "
     "source. Tan & Perez (1993), where the numbers are from, fitted 0.07 and 0.14 to E1 for fibers failed in tension and in "
     "compression, and 0.2 and 0.4 to E2 and G12 for the matrix. The port has these four. The arguments are the forces, the "
     "four factors, the passes allowed and the plies; the results are the passes, whether it holds, whether it has "
     "collapsed, a flag for each ply's fibers and matrix, and E1, E2, G12 and nu12 of each ply.",
     {"progressive_failure": [[2e5, 0.0, 0.0, 0.07, 0.14, 0.2, 0.4, 10] + plies(0.25e-3, 0.0, PI / 2, PI / 2, 0.0),
                              [-1.5e6, 0.0, 0.0, 0.07, 0.14, 0.2, 0.4, 10] + plies(0.25e-3, 0.0, PI / 2, PI / 2, 0.0)]}),
    ("Thin laminates",
     "1.2.1 calls a laminate singular when a pivot is below 1e-12, whatever its units: a sound ply of 50 nm is refused.",
     {"laminate_ply_stresses": [[1.0, 0.0, 0.0, 0.0, 0.0, 0.0] + plies(5e-8, 0.0)]}),
    ("Small divisors taken for zero",
     "1.2.1 takes any divisor below 1e-12 for zero and gives 0 or infinity. The port divides by whatever is not 0.",
     {"bulk_modulus": [[200e9, 0.4999999999999]], "shear_modulus": [[200e9, -0.9999999999999]],
      "strain_from_stress": [[5e-13, 1e-15]], "engineering_strain": [[5e-13, 5.05e-13]],
      "safety_factor": [[1e-13] + [0.0] * 5 + [1e-12]], "stress_ratio": [[-1e-13, 1e-13]],
      "goodman_correction": [[100e6, 399999999.9999999, 400e6]], "basquin_cycles": [[1e-13, 1e-13, -0.1]],
      "sn_interpolate": [[300000000.00000006, 300e6, 1e5, 300000000.0000001, 1e4]],
      "bone_safety_factor": [[1e-16, 1800.0]],
      "constrained_thermal_stress": [[1e7, 0.4999999999999, 15e6, 1.2e-4, 0.0, 10.0]]}),
    ("Digits lost to cancellation",
     "Numbers that nearly cancel, or a sum of many rounded steps. The worst of these have few digits right, or none.",
     {"true_strain": [[0.05, 0.0500001], [0.1, 0.1003]], "poisson_from_youngs_shear": [[30e9, 14.9999e9]],
      "paris_law_life": [[1e-11, 3.0, 100.0, 0.01, 0.010000001], [1e-11, 2.0000000000005, 100.0, 0.005, 0.02]],
      "ki_center_crack_finite": [[100e6, 0.0499999999, 0.1]], "steps_time": [[0.1, 10], [0.1, 1000000]],
      "lamina_transformed_stiffness": [T300 + [PI / 2]]}),
    ("Turning points of tiny loads",
     "1.2.1 multiplies two differences to compare their signs; the product of tiny ones is 0, and the reversal is lost.",
     {"extract_turning_points": [[0.0, 1e-170, -1e-170, 2e-170]]}),
    ("Arguments that are not numbers",
     "NaN in, NaN out, and what is not known is not called sound. 1.2.1 gives a number, or a yes, in these.",
     {"stress_ratio": [[NAN, 0.0]], "marin_size_factor": [[NAN]], "elastic_perfectly_plastic": [[200e9, NAN, 0.001]],
      "strain_from_stress": [[0.0, NAN]], "safety_factor": [[0.0] * 6 + [NAN]],
      "ki_center_crack_finite": [[100e6, 0.01, NAN]], "ki_crack_at_hole": [[100e6, NAN, 0.01]],
      "basquin_cycles": [[NAN, 1000e6, -0.1]], "goodman_correction": [[100e6, 50e6, NAN]],
      "impact_to_fracture_volume": [[NAN, 1e-4]], "bone_safety_factor": [[1e7, NAN]],
      "neo_hookean_uniaxial_stress": [[0.5e6, 1e-9, NAN]], "stiffness_matrix": [[200e9, NAN]],
      "lamina_stiffness_matrix": [[138e9, NAN, 7.1e9, 0.28] + T300[4:]],
      "johnson_cook_flow_stress": [[90e6, 292e6, 0.31, 0.025, 1.09, 1.0, 293.0, 1356.0, NAN, 1.0, 293.0]],
      "paris_law_life": [[1e-11, 3.0, NAN, 0.01, 0.02]],
      "hashin_failure_with_alpha": [[NAN, 0.0, 0.0] + T300 + [0.0]], "hashin_verdicts": [[2.0, 0.0, NAN, 0.0]],
      "progressive_failure": [[NAN, 0.0, 0.0, 0.07, 0.14, 0.2, 0.4, 10] + plies(0.25e-3, 0.0)]}),
    ("The last digits",
     "Everyday inputs. 1.2.1 rounds at every step and ends a last digit or a few off; the port rounds once.",
     {"lame_lambda": [[200e9, 0.3], [69e9, 0.33]], "plane_strain_modulus": [[117e9, 0.34]],
      "poisson_from_bulk_shear": [[166.66666666666666e9, 76.92307692307692e9]], "stress_i3": [SOLID],
      "cantilever_deflection": [[1000.0, 1.0, 200e9, 8.333333333333333e-9]],
      "euler_buckling_load": [[200e9, 8.333333333333333e-9, 1.0]],
      "moment_of_inertia_hollow_circle": [[0.05, 0.049]],
      "drucker_prager_from_mohr_coulomb": [[0.5235987755982988, 1e6]],
      "bilinear_hardening": [[200e9, 250e6, 10e9, 0.004]],
      "isotropic_hardening_apply_uniaxial": [[250e6, 10e9, 0.0, 0.0, 200e9, 0.004]],
      "johnson_cook_flow_stress": [[792e6, 510e6, 0.26, 0.014, 1.03, 1.0, 293.0, 1793.0, 0.1, 1000.0, 500.0]],
      "neo_hookean_uniaxial_stress": [[0.5e6, 1e-9, 1.5]], "basquin_cycles": [[300e6, 1000e6, -0.1]],
      "coffin_manson_strain": [[200e9, 900e6, -0.09, 0.5, -0.6, 1e4]],
      "coffin_manson_transition_life": [[200e9, 900e6, -0.09, 0.5, -0.6]],
      "marin_surface_factor": [[4.51, -0.265, 400e6]], "sn_interpolate": [[250e6, 400e6, 1e4, 200e6, 1e6]],
      "paris_law_life": [[1e-11, 3.0, 100.0, 0.005, 0.02]],
      "bone_density_to_youngs_modulus": [[1800.0]], "bone_density_to_yield_strength": [[1800.0]],
      "lamina_stiffness_matrix": [T300], "transform_stress_to_material": [[100e6, 10e6, 5e6, PI / 4]],
      "abd_matrix": [plies(0.125e-3, 0.0, PI / 2, PI / 2, 0.0)],
      "max_thermal_delta_t": [STEEL + [0.0]], "constrained_thermal_stress": [STEEL + [0.0, 300.0]]}),
]


for _, _, cases in CAUSES:
    for name, rows in cases.items():
        base.truth(name, lambda rng, rows=rows: iter(rows))(base.LAWS[name])
