// Replays the proved rows through dravya 1.2.1: reads tests/golden/<module>.txt, writes build/rust_rows.txt with `@module name`
// and then a line `in .. = proved .. | 1.2.1's ..` a row. The two solvers that take a tolerance get 1e-6 and 50 iterations, as the
// crate's own tests and benchmarks have it. Last come JSON numbers that serde_json does not read as the nearest binary64.
use dravya::composite::*;
use dravya::constitutive::*;
use dravya::material::*;
use dravya::strain::*;
use dravya::stress::*;
use dravya::thermal::*;
use dravya::yield_criteria::*;
use dravya::{beam, bridge, elastic, fatigue, fracture};
use std::fmt::Write;

type O = Vec<u64>;
fn b(x: f64) -> u64 { x.to_bits() }
fn v(x: &[f64]) -> O { x.iter().map(|&x| b(x)).collect() }
fn one(x: f64) -> O { vec![b(x)] }
fn m6(m: [[f64; 6]; 6]) -> O { m.iter().flatten().map(|&x| b(x)).collect() }
fn m3(m: [[f64; 3]; 3]) -> O { m.iter().flatten().map(|&x| b(x)).collect() }
fn st(a: &[f64]) -> StressTensor { StressTensor::new(a[0], a[1], a[2], a[3], a[4], a[5]) }
fn sn(a: &[f64]) -> StrainTensor { StrainTensor::new(a[0], a[1], a[2], a[3], a[4], a[5]) }
fn mat(e: f64, nu: f64) -> Material { let mut m = Material::steel(); m.youngs_modulus = e; m.poisson_ratio = nu; m }
fn solid(a: &[f64]) -> Material { let mut m = mat(a[0], a[1]); m.yield_strength = a[2]; m.thermal_expansion = a[3]; m }
fn lam(a: &[f64]) -> Lamina { Lamina { e1: a[0], e2: a[1], g12: a[2], nu12: a[3], xt: a[4], xc: a[5], yt: a[6], yc: a[7], s12: a[8] } }
fn lv(l: &Lamina) -> O { v(&[l.e1, l.e2, l.g12, l.nu12, l.xt, l.xc, l.yt, l.yc, l.s12]) }
fn plies(a: &[f64]) -> Vec<Ply> { a.chunks(11).map(|p| Ply { lamina: lam(p), angle: p[9], thickness: p[10] }).collect() }
fn ps(a: &[f64]) -> PlyStress { PlyStress { sigma1: a[0], sigma2: a[1], tau12: a[2] } }
fn abd(m: &AbdMatrix) -> O { [m.a, m.b, m.d].iter().flat_map(|x| m3(*x)).collect() }
fn a3(a: &[f64]) -> [[f64; 3]; 3] { [[a[0], a[1], a[2]], [a[3], a[4], a[5]], [a[6], a[7], a[8]]] }
fn pairs(a: &[f64]) -> Vec<(f64, f64)> { a.chunks(2).map(|c| (c[0], c[1])).collect() }
fn cyc(c: Vec<(f64, f64, f64)>) -> O { c.iter().flat_map(|c| [b(c.0), b(c.1), b(c.2)]).collect() }

fn call(name: &str, raw: &[u64]) -> Option<O> {
    let fs: Vec<f64> = raw.iter().map(|&x| f64::from_bits(x)).collect();
    let a = &fs[..];
    macro_rules! f { ($p:path, 1) => { one($p(a[0])) }; ($p:path, 2) => { one($p(a[0], a[1])) }; ($p:path, 3) => { one($p(a[0], a[1], a[2])) };
        ($p:path, 4) => { one($p(a[0], a[1], a[2], a[3])) }; ($p:path, 5) => { one($p(a[0], a[1], a[2], a[3], a[4])) };
        ($p:path, 6) => { one($p(a[0], a[1], a[2], a[3], a[4], a[5])) }; }
    Some(match name {
        "hookes_law" => f!(elastic::hookes_law, 2), "bulk_modulus" => f!(elastic::bulk_modulus, 2),
        "shear_modulus" => f!(elastic::shear_modulus, 2), "lame_lambda" => f!(elastic::lame_lambda, 2),
        "strain_from_stress" => f!(elastic::strain_from_stress, 2), "youngs_from_shear" => f!(elastic::youngs_from_shear, 2),
        "youngs_from_bulk_shear" => f!(elastic::youngs_from_bulk_shear, 2), "poisson_from_bulk_shear" => f!(elastic::poisson_from_bulk_shear, 2),
        "plane_stress_modulus" => f!(elastic::plane_stress_modulus, 2), "plane_strain_modulus" => f!(elastic::plane_strain_modulus, 2),
        "p_wave_modulus" => f!(elastic::p_wave_modulus, 2), "poisson_from_youngs_shear" => f!(elastic::poisson_from_youngs_shear, 2),
        "engineering_strain" => f!(engineering_strain, 2), "true_strain" => f!(true_strain, 2),
        "cantilever_deflection" => f!(beam::cantilever_deflection, 4), "cantilever_deflection_udl" => f!(beam::cantilever_deflection_udl, 4),
        "simply_supported_deflection" => f!(beam::simply_supported_deflection, 4),
        "simply_supported_deflection_udl" => f!(beam::simply_supported_deflection_udl, 4),
        "fixed_fixed_deflection" => f!(beam::fixed_fixed_deflection, 4), "bending_stress" => f!(beam::bending_stress, 3),
        "torsional_stress" => f!(beam::torsional_stress, 3), "shear_stress_beam" => f!(beam::shear_stress_beam, 4),
        "angle_of_twist" => f!(beam::angle_of_twist, 4), "euler_buckling_load" => f!(beam::euler_buckling_load, 3),
        "moment_of_inertia_rect" => f!(beam::moment_of_inertia_rect, 2), "moment_of_inertia_circle" => f!(beam::moment_of_inertia_circle, 1),
        "moment_of_inertia_hollow_circle" => f!(beam::moment_of_inertia_hollow_circle, 2),
        "moment_of_inertia_hollow_rect" => f!(beam::moment_of_inertia_hollow_rect, 4),
        "polar_moment_circle" => f!(beam::polar_moment_circle, 1), "polar_moment_hollow_circle" => f!(beam::polar_moment_hollow_circle, 2),
        "section_modulus_rect" => f!(beam::section_modulus_rect, 2), "section_modulus_circle" => f!(beam::section_modulus_circle, 1),
        "drucker_prager_from_mohr_coulomb" => { let r = drucker_prager_from_mohr_coulomb(a[0], a[1]); v(&[r.0, r.1]) }
        "stress_hydrostatic" => one(st(a).hydrostatic()), "stress_i1" => one(st(a).i1()), "stress_i2" => one(st(a).i2()),
        "stress_i3" => one(st(a).i3()), "stress_j2" => one(st(a).j2()), "stress_von_mises" => one(st(a).von_mises()),
        "stress_octahedral_shear" => one(st(a).octahedral_shear()), "stress_max_shear" => one(st(a).max_shear()),
        "strain_volumetric" => one(sn(a).volumetric()), "strain_effective" => one(sn(a).effective_strain()),
        "von_mises_check" => vec![von_mises_check(&st(a), a[6]) as u64], "tresca_check" => vec![tresca_check(&st(a), a[6]) as u64],
        "safety_factor" => one(safety_factor(&st(a), a[6])), "safety_factor_tresca" => one(safety_factor_tresca(&st(a), a[6])),
        "drucker_prager_check" => vec![drucker_prager_check(&st(a), a[6], a[7]) as u64],
        "stress_deviatoric" => v(&st(a).deviatoric().components), "strain_deviatoric" => v(&sn(a).deviatoric().components),
        "stress_principal_stresses" => v(&st(a).principal_stresses()),
        "stress_add" => v(&(st(a) + st(&a[6..])).components), "stress_sub" => v(&(st(a) - st(&a[6..])).components),
        "stress_scale" => v(&st(a).scale(a[6]).components),
        "material_presets" => { let m = [Material::steel(), Material::aluminum(), Material::copper(), Material::titanium(), Material::glass(),
            Material::rubber(), Material::concrete(), Material::wood_oak(), Material::carbon_fiber(), Material::stainless_steel_304(),
            Material::cast_iron(), Material::brass(), Material::hdpe()][raw[0] as usize].clone();
            v(&[m.youngs_modulus, m.poisson_ratio, m.yield_strength, m.ultimate_tensile_strength, m.density, m.thermal_expansion]) }
        "material_thermal_stress" => { let mut m = Material::steel(); m.youngs_modulus = a[0]; m.thermal_expansion = a[1]; one(m.thermal_stress(a[2])) }
        "material_at_temperature" => one(TempDependentMaterial::new("t", vec![(a[2], mat(a[3], 0.3)), (a[0], mat(a[1], 0.3))]).ok()?.at_temperature(a[4]).youngs_modulus),
        "stiffness_matrix" => m6(stiffness_matrix(a[0], a[1])), "compliance_matrix" => m6(compliance_matrix(a[0], a[1])),
        "orthotropic_stiffness_matrix" => m6(Orthotropic3D { e1: a[0], e2: a[1], e3: a[2], g12: a[3], g23: a[4], g13: a[5], nu12: a[6], nu23: a[7], nu13: a[8] }.stiffness_matrix()),
        "stress_from_strain_3d" => v(&stress_from_strain_3d(&mat(a[0], a[1]), &sn(&a[2..])).components),
        "strain_from_stress_3d" => v(&strain_from_stress_3d(&mat(a[0], a[1]), &st(&a[2..])).components),
        "elastic_perfectly_plastic" => { let r = elastic_perfectly_plastic(a[0], a[1], a[2]); vec![b(r.0), r.1 as u64] }
        "bilinear_hardening" => { let r = bilinear_hardening(a[0], a[1], a[2], a[3]); vec![b(r.0), b(r.1), r.2 as u64] }
        "ramberg_osgood_strain" => f!(ramberg_osgood_strain, 4),
        "ramberg_osgood_stress" => match ramberg_osgood_stress(a[0], a[1], a[2], a[3], 1e-6, 50) { Ok(x) => one(x), Err(_) => vec![] },
        "isotropic_hardening_apply_uniaxial" => { let s = IsotropicHardening { initial_yield: a[0], hardening_modulus: a[1], accumulated_plastic_strain: a[2], plastic_strain: a[3] };
            let (x, s) = s.apply_uniaxial(a[4], a[5]); v(&[x, s.initial_yield, s.hardening_modulus, s.accumulated_plastic_strain, s.plastic_strain]) }
        "kinematic_hardening_apply_uniaxial" => { let s = KinematicHardening { yield_strength: a[0], hardening_modulus: a[1], back_stress: a[2], plastic_strain: a[3] };
            let (x, s) = s.apply_uniaxial(a[4], a[5]); v(&[x, s.yield_strength, s.hardening_modulus, s.back_stress, s.plastic_strain]) }
        "combined_hardening_apply_uniaxial" => { let s = CombinedHardening { initial_yield: a[0], iso_modulus: a[1], kin_modulus: a[2], accumulated_plastic_strain: a[3], back_stress: a[4], plastic_strain: a[5] };
            let (x, s) = s.apply_uniaxial(a[6], a[7]); v(&[x, s.initial_yield, s.iso_modulus, s.kin_modulus, s.accumulated_plastic_strain, s.back_stress, s.plastic_strain]) }
        "isotropic_hardening_current_yield" => one(IsotropicHardening { initial_yield: a[0], hardening_modulus: a[1], accumulated_plastic_strain: a[2], plastic_strain: a[3] }.current_yield()),
        "combined_hardening_current_yield" => one(CombinedHardening { initial_yield: a[0], iso_modulus: a[1], kin_modulus: a[2], accumulated_plastic_strain: a[3], back_stress: a[4], plastic_strain: a[5] }.current_yield()),
        "johnson_cook_presets" => { let j = [JohnsonCook::copper(), JohnsonCook::steel_4340(), JohnsonCook::titanium_ti6al4v()][raw[0] as usize]; v(&[j.a, j.b, j.n, j.c, j.m_thermal, j.strain_rate_ref, j.t_room, j.t_melt]) }
        "johnson_cook_flow_stress" => one(JohnsonCook { a: a[0], b: a[1], n: a[2], c: a[3], m_thermal: a[4], strain_rate_ref: a[5], t_room: a[6], t_melt: a[7] }.flow_stress(a[8], a[9], a[10])),
        "neo_hookean_from_moduli" => { let n = NeoHookean::from_moduli(a[0], a[1]); v(&[n.c1, n.d1]) }
        "neo_hookean_from_elastic" => { let n = NeoHookean::from_elastic(a[0], a[1]); v(&[n.c1, n.d1]) }
        "neo_hookean_uniaxial_stress" => one(NeoHookean { c1: a[0], d1: a[1] }.uniaxial_stress(a[2])),
        "neo_hookean_uniaxial_tangent" => one(NeoHookean { c1: a[0], d1: a[1] }.uniaxial_tangent(a[2])),
        "neo_hookean_strain_energy" => one(NeoHookean { c1: a[0], d1: a[1] }.strain_energy(a[2], a[3])),
        "basquin_cycles" => f!(fatigue::basquin_cycles, 3), "basquin_cycles_reversals" => f!(fatigue::basquin_cycles_reversals, 3),
        "miners_rule" => one(fatigue::miners_rule(&pairs(a))), "endurance_limit_estimate" => f!(fatigue::endurance_limit_estimate, 1),
        "goodman_correction" => f!(fatigue::goodman_correction, 3), "gerber_correction" => f!(fatigue::gerber_correction, 3),
        "soderberg_correction" => f!(fatigue::soderberg_correction, 3), "stress_ratio" => f!(fatigue::stress_ratio, 2),
        "stress_amplitude_mean" => { let r = fatigue::stress_amplitude_mean(a[0], a[1]); v(&[r.0, r.1]) }
        "coffin_manson_strain" => f!(fatigue::coffin_manson_strain, 6), "coffin_manson_transition_life" => f!(fatigue::coffin_manson_transition_life, 5),
        "marin_surface_factor" => f!(fatigue::marin_surface_factor, 3), "marin_size_factor" => f!(fatigue::marin_size_factor, 1),
        "marin_reliability_factor" => f!(fatigue::marin_reliability_factor, 1),
        "marin_corrected_endurance" => one(fatigue::marin_corrected_endurance(a[0], &a[1..])),
        "extract_turning_points" => v(&fatigue::extract_turning_points(a)), "rainflow_count" => cyc(fatigue::rainflow_count(a)),
        "rainflow_count_periodic" => cyc(fatigue::rainflow_count_periodic(a)),
        "sn_interpolate" => match fatigue::sn_interpolate(&pairs(&a[1..]), a[0]) { Some(x) => vec![1, b(x)], None => vec![0, 0] },
        "neuber_product" => f!(fatigue::neuber_product, 3),
        "neuber_ramberg_osgood" => match fatigue::neuber_ramberg_osgood(a[0], a[1], a[2], a[3], a[4], 1e-6, 50) { Ok(r) => v(&[r.0, r.1]), Err(_) => vec![] },
        "ki_center_crack_infinite" => f!(fracture::ki_center_crack_infinite, 2), "ki_edge_crack" => f!(fracture::ki_edge_crack, 2),
        "ki_penny_crack" => f!(fracture::ki_penny_crack, 2), "ki_center_crack_finite" => f!(fracture::ki_center_crack_finite, 3),
        "ki_crack_at_hole" => f!(fracture::ki_crack_at_hole, 3), "critical_crack_length" => f!(fracture::critical_crack_length, 2),
        "fracture_stress" => f!(fracture::fracture_stress, 2), "kic_from_energy_release" => f!(fracture::kic_from_energy_release, 3),
        "paris_law_rate" => f!(fracture::paris_law_rate, 3), "paris_law_life" => one(fracture::paris_law_life(a[0], a[1], a[2], a[3], a[4], 1000)),
        "j_integral_from_sifs" => f!(fracture::j_integral_from_sifs, 5), "j_integral_mode_i" => one(fracture::j_integral_mode_i(a[0], a[2], a[1])),
        "k_from_j_integral" => one(fracture::k_from_j_integral(a[2], a[0], a[1])),
        "bone_density_to_youngs_modulus" => f!(bridge::bone_density_to_youngs_modulus, 1), "bone_density_to_yield_strength" => f!(bridge::bone_density_to_yield_strength, 1),
        "bone_safety_factor" => f!(bridge::bone_safety_factor, 2), "muscle_force_to_tendon_stress" => f!(bridge::muscle_force_to_tendon_stress, 2),
        "collision_to_contact_stress" => f!(bridge::collision_to_contact_stress, 2), "velocity_to_strain_rate" => f!(bridge::velocity_to_strain_rate, 2),
        "impact_to_fracture_volume" => f!(bridge::impact_to_fracture_volume, 2), "temperature_to_thermal_strain" => f!(bridge::temperature_to_thermal_strain, 2),
        "e_field_to_piezo_stress" => f!(bridge::e_field_to_piezo_stress, 2), "tendon_strain_to_force" => f!(bridge::tendon_strain_to_force, 3),
        "thermal_gradient_to_stress" => f!(bridge::thermal_gradient_to_stress, 4), "magnetic_to_magnetostrictive_strain" => f!(bridge::magnetic_to_magnetostrictive_strain, 3),
        "grain_size_to_toughness_scale" => f!(bridge::grain_size_to_toughness_scale, 1),
        "mineral_fractions_to_density" => { let n = a.len() / 2; one(bridge::mineral_fractions_to_density(&a[..n], &a[n..])) }
        "lamina_presets" => lv(&[Lamina::carbon_epoxy(), Lamina::glass_epoxy()][raw[0] as usize]),
        "lamina_nu21" => one(lam(a).nu21()), "lamina_stiffness_matrix" => m3(lam(a).stiffness_matrix()),
        "lamina_transformed_stiffness" => m3(lam(a).transformed_stiffness(a[9])), "abd_matrix" => abd(&abd_matrix(&plies(a))),
        "abd_inverse" => match abd_inverse(&AbdMatrix { a: a3(a), b: a3(&a[9..]), d: a3(&a[18..]) }) { Some(m) => { let mut o = vec![1]; o.extend(abd(&m)); o } None => vec![0] },
        "laminate_ply_stresses" => match laminate_ply_stresses(&plies(&a[6..]), [a[0], a[1], a[2]], [a[3], a[4], a[5]]) {
            Some(l) => { let mut o = vec![1]; for (p, q) in l { o.extend(v(&[p.sigma1, p.sigma2, p.tau12, q.sigma1, q.sigma2, q.tau12])); } o } None => vec![0] },
        "max_stress_failure_index" => one(max_stress_failure_index(&ps(a), &lam(&a[3..]))), "tsai_hill_failure_index" => one(tsai_hill_failure_index(&ps(a), &lam(&a[3..]))),
        "tsai_wu_failure_index" => one(tsai_wu_failure_index(&ps(a), &lam(&a[3..]))), "tsai_wu_failure_index_custom" => one(tsai_wu_failure_index_custom(&ps(a), &lam(&a[3..]), a[12])),
        "hashin_failure_with_alpha" => { let h = hashin_failure_with_alpha(&ps(a), &lam(&a[3..]), a[12]); v(&[h.fiber_tension, h.fiber_compression, h.matrix_tension, h.matrix_compression]) }
        "max_strain_failure_index" => one(max_strain_failure_index(a[0], a[1], a[2], &StrainAllowables { eps1t: a[3], eps1c: a[4], eps2t: a[5], eps2c: a[6], gamma12_max: a[7] })),
        "transform_stress_to_material" => { let p = transform_stress_to_material(a[0], a[1], a[2], a[3]); v(&[p.sigma1, p.sigma2, p.tau12]) }
        "hashin_verdicts" => { let h = HashinResult { fiber_tension: a[0], fiber_compression: a[1], matrix_tension: a[2], matrix_compression: a[3] };
            let mut o = v(&[h.fiber_index(), h.matrix_index(), h.max_index()]); o.push(h.is_failed() as u64); o }
        "progressive_failure" => { // the port's four factors: its default against 1.2.1's, else those of tension
            let d = if a[3..7] == [0.07, 0.14, 0.2, 0.4] { DegradationFactors::default() } else { DegradationFactors { fiber: a[3], matrix: a[5] } };
            let r = progressive_failure_detailed(&plies(&a[8..]), [a[0], a[1], a[2]], &d, raw[7] as usize);
            let mut o = vec![r.iterations as u64, r.converged as u64, r.collapsed as u64]; o.extend(r.fiber_failed.iter().map(|&x| x as u64)); o.extend(r.matrix_failed.iter().map(|&x| x as u64));
            for p in &r.plies { o.extend(v(&[p.lamina.e1, p.lamina.e2, p.lamina.g12, p.lamina.nu12])); } o }
        "constrained_thermal_stress" => { let m = solid(a); [ThermalConstraint::Uniaxial, ThermalConstraint::Biaxial, ThermalConstraint::Triaxial].iter()
            .flat_map(|&c| v(&constrained_thermal_stress_with(&m, a[5], c).components[..3])).collect() }
        "mechanical_strain" => { let m = solid(&a[6..]); let mut o = v(&mechanical_strain(&sn(a), &m, a[10]).components); o.extend(v(&thermal_strain_tensor(&m, a[10]).components)); o }
        "max_thermal_delta_t" => { let m = solid(a); [ThermalConstraint::Uniaxial, ThermalConstraint::Biaxial, ThermalConstraint::Triaxial].iter().map(|&c| b(max_thermal_delta_t_with(&m, c))).collect() }
        "grid_1d" => { let m = solid(a); let bc = ushma::numerical::BoundaryCondition::Insulated; let mut g = ushma::numerical::ThermalGrid1D::new(a.len() - 5, 1.0, 1e-5, 300.0, bc.clone(), bc).ok()?;
            g.nodes = a[5..].to_vec(); let mut o = vec![find_thermal_yield_1d(&m, &g, a[4]).map_or(u64::MAX, |x| x as u64)]; o.extend(stress_from_thermal_grid_1d(&m, &g, a[4]).iter().map(|s| b(s.components[0]))); o }
        "thermal_fatigue_damage" => { let h: Vec<ThermalStepResult> = a[2..].iter().map(|&x| ThermalStepResult { temperatures: vec![], von_mises: vec![], signed_stress: vec![x], any_yielded: false, first_yield_node: None, time: 0.0 }).collect();
            one(thermal_fatigue_damage(&h, 0, a[0], a[1])) }
        "steps_time" => { let mut t = 0.0; for _ in 0..raw[1] { t += a[0]; } one(t) }
        _ => return None,
    })
}

fn main() {
    let mut out = String::new();
    for file in ["solids", "metals", "laminates", "thermal", "register"] {
        let text = std::fs::read_to_string(format!("tests/golden/{file}.txt")).unwrap();
        let mut name = "";
        for line in text.lines() {
            if let Some(n) = line.strip_prefix('@') { name = n; writeln!(out, "@{file} {n}").unwrap(); continue; }
            let (i, _) = line.split_once('=').unwrap();
            let raw: Vec<u64> = i.split_whitespace().map(|w| u64::from_str_radix(w, 16).unwrap()).collect();
            let got = match std::panic::catch_unwind(|| call(name, &raw)) { Ok(Some(g)) => g.iter().map(|w| format!("{w:016x}")).collect::<Vec<_>>().join(" "), Ok(None) => "missing".into(), Err(_) => "panic".into() };
            writeln!(out, "{line} | {got}").unwrap();
        }
    }
    writeln!(out, "@json number").unwrap();
    let (mut seed, mut read, mut wrong) = (1u64, 0, 0);
    while read < 100_000 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let text = format!("{}.{}e{}", seed >> 60, (seed >> 4) % 10u64.pow(16), (seed >> 58) as i64 - 32);
        let (near, got): (f64, f64) = (text.parse().unwrap(), serde_json::from_str(&text).unwrap());
        read += 1;
        if near.to_bits() != got.to_bits() { wrong += 1; if wrong <= 3 { writeln!(out, "{text} {near:e} {got:e}").unwrap(); } }
    }
    writeln!(out, "{read} read, {wrong} wrong").unwrap();
    std::fs::write("build/rust_rows.txt", out).unwrap();
}
