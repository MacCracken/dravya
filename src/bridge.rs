//! Cross-crate bridges — convert primitive values from other AGNOS science crates
//! into dravya material science parameters and vice versa.
//!
//! Always available — takes primitive values (f64), no science crate deps.
//!
//! # Architecture
//!
//! ```text
//! sharira (physiology)          ──┐
//! impetus (physics)               ┼──> bridge ──> dravya material parameters
//! ushma   (thermodynamics)       ┘
//! ```

// ── Sharira bridges (physiology/biomechanics) ──────────────────────────────

/// Convert bone density (kg/m³) to estimated Young's modulus (Pa).
///
/// Carter & Hayes (1977) power-law: E = 3790 × ρ³ MPa (for cancellous bone)
/// where ρ is **apparent** density in g/cm³, at a strain rate of 1/s
/// (the full relation is E = 3790 ε̇^0.06 ρ³). We convert from kg/m³.
#[must_use]
#[inline]
pub fn bone_density_to_youngs_modulus(density_kg_m3: f64) -> f64 {
    if density_kg_m3 <= 0.0 {
        return 0.0;
    }
    let density_g_cm3 = density_kg_m3 / 1000.0;
    3790.0e6 * density_g_cm3.powi(3) // Pa
}

/// Convert bone **apparent** density (kg/m³) to estimated compressive yield
/// strength (Pa).
///
/// Keyak et al. (1998) ash-density relations (σ in MPa, ρ_ash in g/cm³):
/// - ρ_ash < 0.317: σ = 137 ρ_ash^1.88
/// - ρ_ash ≥ 0.317: σ = 114 ρ_ash^1.72
///
/// with ρ_ash = 0.6 ρ_app (Schileo et al. 2008). The two branches meet at
/// 15.8 MPa. Cortical bone (1800 kg/m³) gives ≈130 MPa; trabecular bone
/// (500 kg/m³) ≈ 14 MPa.
///
/// (Before 1.2.1 the first branch was applied to apparent density directly,
/// roughly doubling the strength, e.g. 414 MPa for cortical bone.)
#[must_use]
#[inline]
pub fn bone_density_to_yield_strength(density_kg_m3: f64) -> f64 {
    if density_kg_m3.is_nan() || density_kg_m3 <= 0.0 {
        return 0.0;
    }
    let ash_g_cm3 = 0.6 * density_kg_m3 / 1000.0;
    let mpa = if ash_g_cm3 < 0.317 {
        137.0 * ash_g_cm3.powf(1.88)
    } else {
        114.0 * ash_g_cm3.powf(1.72)
    };
    mpa * 1e6 // Pa
}

/// Convert muscle force (N) and tendon cross-section area (m²)
/// to tendon stress (Pa).
///
/// σ = F / A
#[must_use]
#[inline]
pub fn muscle_force_to_tendon_stress(force_n: f64, cross_section_m2: f64) -> f64 {
    if cross_section_m2 <= 0.0 {
        return 0.0;
    }
    force_n.abs() / cross_section_m2
}

/// Convert tendon strain and stiffness to tendon force (N).
///
/// F = E × A × ε (Hooke's law for uniaxial tension)
#[must_use]
#[inline]
pub fn tendon_strain_to_force(strain: f64, youngs_modulus_pa: f64, cross_section_m2: f64) -> f64 {
    youngs_modulus_pa * cross_section_m2 * strain
}

/// Estimate bone safety factor from applied stress (Pa) and bone density (kg/m³).
///
/// SF = σ_yield / σ_applied, where σ_yield is estimated from bone density.
#[must_use]
#[inline]
pub fn bone_safety_factor(applied_stress_pa: f64, density_kg_m3: f64) -> f64 {
    if applied_stress_pa.abs() < 1e-15 {
        return f64::INFINITY;
    }
    let yield_strength = bone_density_to_yield_strength(density_kg_m3);
    yield_strength / applied_stress_pa.abs()
}

/// Convert joint impact energy (J) and bone toughness (J/m³) to
/// estimated fracture volume (m³).
///
/// V_fracture = E_impact / toughness
#[must_use]
#[inline]
pub fn impact_to_fracture_volume(impact_energy_j: f64, toughness_j_per_m3: f64) -> f64 {
    if toughness_j_per_m3 <= 0.0 {
        return 0.0;
    }
    impact_energy_j.max(0.0) / toughness_j_per_m3
}

// ── Impetus bridges (physics) ──────────────────────────────────────────────

/// Convert collision force (N) and contact area (m²) to contact stress (Pa).
///
/// σ = F / A
#[must_use]
#[inline]
pub fn collision_to_contact_stress(force_n: f64, contact_area_m2: f64) -> f64 {
    if contact_area_m2 <= 0.0 {
        return 0.0;
    }
    force_n.abs() / contact_area_m2
}

/// Convert deformation velocity (m/s) and characteristic length (m)
/// to strain rate (1/s).
///
/// ε̇ = v / L
#[must_use]
#[inline]
pub fn velocity_to_strain_rate(velocity_ms: f64, length_m: f64) -> f64 {
    if length_m <= 0.0 {
        return 0.0;
    }
    velocity_ms.abs() / length_m
}

// ── Ushma bridges (thermodynamics) ─────────────────────────────────────────

/// Convert temperature difference (K) and thermal expansion coefficient (1/K)
/// to thermal strain (dimensionless).
///
/// ε = α × ΔT
#[must_use]
#[inline]
pub fn temperature_to_thermal_strain(delta_t_k: f64, expansion_coeff_per_k: f64) -> f64 {
    expansion_coeff_per_k * delta_t_k
}

/// Convert thermal gradient (K/m) to a thermal stress scale (Pa) for a
/// constrained body.
///
/// Returns E × α × G × L, i.e. E·α·ΔT with ΔT = G·L, as a **magnitude**
/// (positive for a positive gradient) and an **upper bound**: a bar held
/// between rigid walls whose temperature rises linearly by G·L along its
/// length has a mean ΔT of G·L/2 and carries a compressive stress of
/// −E·α·G·L/2. For signed constrained stresses use the `thermal` module.
#[must_use]
#[inline]
pub fn thermal_gradient_to_stress(
    gradient_k_per_m: f64,
    youngs_modulus_pa: f64,
    expansion_coeff_per_k: f64,
    length_m: f64,
) -> f64 {
    youngs_modulus_pa * expansion_coeff_per_k * gradient_k_per_m * length_m
}

// ── Bijli bridges (electromagnetism) ───────────────────────────────────────

/// Convert electric field strength (V/m) to piezoelectric stress (Pa).
///
/// Returns e × E, where e is the piezoelectric stress constant (C/m²).
/// Typical PZT: e ≈ 5–25 C/m².
///
/// Sign convention: this is the actuation stress magnitude e·E. By the IEEE
/// 176 constitutive law T = c^E·S − eᵀ·E, a fully clamped element (S = 0)
/// carries T = −e·E; negate the result for that blocked stress.
#[must_use]
#[inline]
pub fn e_field_to_piezo_stress(e_field_v_m: f64, piezo_coeff_c_m2: f64) -> f64 {
    e_field_v_m * piezo_coeff_c_m2
}

/// Convert magnetic flux density (T) to magnetostrictive strain along the
/// field.
///
/// ε = λ_s × (B/B_sat)², with |B/B_sat| clamped to 1.
///
/// λ_s is the saturation magnetostriction measured from the demagnetized
/// (randomly oriented) state, so the strain reaches exactly λ_s at
/// saturation and stays there for stronger fields. B/B_sat approximates
/// M/M_s. (Before 1.2.1 a 3/2 factor gave 1.5 λ_s at saturation; that factor
/// applies only to a perpendicular-domain reference state.)
#[must_use]
#[inline]
pub fn magnetic_to_magnetostrictive_strain(
    flux_density_t: f64,
    saturation_magnetostriction: f64,
    saturation_flux_t: f64,
) -> f64 {
    if saturation_flux_t.is_nan() || saturation_flux_t <= 0.0 {
        return 0.0;
    }
    let ratio = (flux_density_t / saturation_flux_t).clamp(-1.0, 1.0);
    saturation_magnetostriction * ratio * ratio
}

// ── Khanij bridges (geology) ──────────────────────────────────────────────

/// Convert mineral composition to bulk material density (kg/m³).
///
/// Weighted average: ρ = Σ(f_i × ρ_i) / Σ f_i where f_i is volume fraction
/// (fractions are normalized, so they need not sum to 1).
///
/// Returns 0.0 (with a `tracing` warning) if the slices differ in length, any
/// fraction is negative or not finite, any density is not finite, or the
/// fractions sum to zero.
#[must_use]
pub fn mineral_fractions_to_density(fractions: &[f64], densities_kg_m3: &[f64]) -> f64 {
    if fractions.len() != densities_kg_m3.len() {
        tracing::warn!(
            "mineral_fractions_to_density: {} fractions vs {} densities, returning 0.0",
            fractions.len(),
            densities_kg_m3.len()
        );
        return 0.0;
    }
    let mut sum = 0.0;
    let mut frac_sum = 0.0;
    for (&f, &rho) in fractions.iter().zip(densities_kg_m3) {
        if !f.is_finite() || f < 0.0 || !rho.is_finite() {
            tracing::warn!(
                "mineral_fractions_to_density: invalid entry ({f}, {rho}), returning 0.0"
            );
            return 0.0;
        }
        sum += f * rho;
        frac_sum += f;
    }
    if frac_sum > hisab::EPSILON_F64 {
        sum / frac_sum
    } else {
        0.0
    }
}

/// Convert grain size (mm) to estimated fracture toughness scaling factor.
///
/// Hall-Petch-like: K_Ic ∝ d^(-1/2). Returns a dimensionless scale
/// relative to 1mm grain size.
#[must_use]
#[inline]
pub fn grain_size_to_toughness_scale(grain_size_mm: f64) -> f64 {
    if grain_size_mm <= 0.0 {
        return 0.0;
    }
    (1.0 / grain_size_mm).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    // ── Sharira ────────────────────────────────────────────────────────

    #[test]
    fn bone_youngs_cortical() {
        // Cortical bone: ~1800 kg/m³ → E ≈ 17-20 GPa
        let e = bone_density_to_youngs_modulus(1800.0);
        assert!(e > 10e9 && e < 30e9, "cortical bone E = {e} Pa");
    }

    #[test]
    fn bone_youngs_zero_density() {
        assert_eq!(bone_density_to_youngs_modulus(0.0), 0.0);
    }

    #[test]
    fn bone_yield_cortical() {
        // Cortical bone: 1800 kg/m³ → ρ_ash = 1.08 → 114 * 1.08^1.72 ≈ 130 MPa
        let sy = bone_density_to_yield_strength(1800.0);
        assert!(
            (sy - 114e6 * 1.08_f64.powf(1.72)).abs() < 1.0,
            "cortical σ_y = {sy}"
        );
        assert!(sy > 100e6 && sy < 200e6, "cortical bone σ_y = {sy} Pa");
    }

    #[test]
    fn tendon_stress_basic() {
        // 1000N through 50mm² → 20 MPa
        let s = muscle_force_to_tendon_stress(1000.0, 50e-6);
        assert!((s - 20e6).abs() < 1e6);
    }

    #[test]
    fn tendon_stress_zero_area() {
        assert_eq!(muscle_force_to_tendon_stress(1000.0, 0.0), 0.0);
    }

    #[test]
    fn tendon_force_from_strain() {
        // E = 1.2 GPa (tendon), A = 50mm², ε = 0.03 → F = 1800 N
        let f = tendon_strain_to_force(0.03, 1.2e9, 50e-6);
        assert!((f - 1800.0).abs() < 1.0);
    }

    #[test]
    fn bone_safety_factor_safe() {
        // 10 MPa applied, cortical bone → SF >> 1
        let sf = bone_safety_factor(10e6, 1800.0);
        assert!(sf > 5.0, "should be safe, SF = {sf}");
    }

    #[test]
    fn bone_safety_factor_zero_stress() {
        let sf = bone_safety_factor(0.0, 1800.0);
        assert!(sf.is_infinite());
    }

    #[test]
    fn fracture_volume_basic() {
        let v = impact_to_fracture_volume(100.0, 1e6);
        assert!((v - 1e-4).abs() < 1e-10);
    }

    // ── Impetus ────────────────────────────────────────────────────────

    #[test]
    fn contact_stress_basic() {
        let s = collision_to_contact_stress(1000.0, 0.01);
        assert!((s - 100_000.0).abs() < 0.1);
    }

    #[test]
    fn strain_rate_basic() {
        let sr = velocity_to_strain_rate(10.0, 1.0);
        assert!((sr - 10.0).abs() < 0.001);
    }

    // ── Ushma ──────────────────────────────────────────────────────────

    #[test]
    fn thermal_strain_steel() {
        // Steel α ≈ 12e-6, ΔT = 100K → ε = 0.0012
        let e = temperature_to_thermal_strain(100.0, 12e-6);
        assert!((e - 0.0012).abs() < 1e-6);
    }

    #[test]
    fn thermal_stress_basic() {
        let s = thermal_gradient_to_stress(10.0, 200e9, 12e-6, 1.0);
        assert!((s - 24_000_000.0).abs() < 1.0);
    }

    // ── Bijli ──────────────────────────────────────────────────────────

    #[test]
    fn piezo_stress_basic() {
        let s = e_field_to_piezo_stress(1000.0, 15.0);
        assert!((s - 15000.0).abs() < 0.1);
    }

    #[test]
    fn magnetostriction_iron() {
        // Polycrystalline iron: λ_s ≈ -7e-6 (contracts along the field).
        let e = magnetic_to_magnetostrictive_strain(1.0, -7e-6, 2.15);
        let expected = -7e-6 * (1.0 / 2.15_f64).powi(2);
        assert!((e - expected).abs() < 1e-15);
    }

    #[test]
    fn magnetostriction_zero_saturation() {
        assert_eq!(magnetic_to_magnetostrictive_strain(1.0, 35e-6, 0.0), 0.0);
    }

    // ── Khanij ─────────────────────────────────────────────────────────

    #[test]
    fn mineral_density_quartz_feldspar() {
        // 60% quartz (2650), 40% feldspar (2600) → ~2630
        let rho = mineral_fractions_to_density(&[0.6, 0.4], &[2650.0, 2600.0]);
        assert!((rho - 2630.0).abs() < 1.0);
    }

    #[test]
    fn mineral_density_empty() {
        assert_eq!(mineral_fractions_to_density(&[], &[]), 0.0);
    }

    #[test]
    fn grain_size_toughness_1mm() {
        let s = grain_size_to_toughness_scale(1.0);
        assert!((s - 1.0).abs() < 0.01);
    }

    #[test]
    fn grain_size_toughness_finer_is_tougher() {
        let fine = grain_size_to_toughness_scale(0.1);
        let coarse = grain_size_to_toughness_scale(1.0);
        assert!(fine > coarse);
    }

    #[test]
    fn grain_size_zero() {
        assert_eq!(grain_size_to_toughness_scale(0.0), 0.0);
    }

    // ── 1.2.1 audit regressions ───────────────────────────────────────

    #[test]
    fn bone_yield_keyak_branches_continuous() {
        // Branch switch at ρ_ash = 0.317 → ρ_app = 528.33 kg/m³, σ ≈ 15.8 MPa.
        let rho_switch = 0.317 / 0.6 * 1000.0;
        let below = bone_density_to_yield_strength(rho_switch * (1.0 - 1e-9));
        let above = bone_density_to_yield_strength(rho_switch * (1.0 + 1e-9));
        assert!((below - above).abs() / above < 1e-3, "{below} vs {above}");
        assert!((above - 15.8e6).abs() < 0.1e6);
        // Trabecular 500 kg/m³ ≈ 14 MPa
        let sy = bone_density_to_yield_strength(500.0);
        assert!((sy - 137e6 * 0.3_f64.powf(1.88)).abs() < 1.0, "got {sy}");
    }

    #[test]
    fn magnetostriction_saturates_at_lambda_s() {
        let ls = 35e-6;
        assert!((magnetic_to_magnetostrictive_strain(2.15, ls, 2.15) - ls).abs() < 1e-18);
        assert!((magnetic_to_magnetostrictive_strain(4.3, ls, 2.15) - ls).abs() < 1e-18);
        assert!((magnetic_to_magnetostrictive_strain(-4.3, ls, 2.15) - ls).abs() < 1e-18);
    }

    #[test]
    fn mineral_density_rejects_bad_input() {
        // Length mismatch used to silently drop 40% of the mix.
        assert_eq!(mineral_fractions_to_density(&[0.6, 0.4], &[2650.0]), 0.0);
        assert_eq!(
            mineral_fractions_to_density(&[1.5, -0.5], &[2650.0, 2600.0]),
            0.0
        );
        assert_eq!(
            mineral_fractions_to_density(&[0.5, f64::NAN], &[2650.0, 2600.0]),
            0.0
        );
        assert_eq!(
            mineral_fractions_to_density(&[0.0, 0.0], &[2650.0, 2600.0]),
            0.0
        );
        // Unnormalized fractions are fine.
        let rho = mineral_fractions_to_density(&[3.0, 2.0], &[2650.0, 2600.0]);
        assert!((rho - 2630.0).abs() < 1e-9);
    }
}
