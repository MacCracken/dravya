//! Fracture mechanics: stress intensity factors, fracture toughness,
//! and fatigue crack growth.

use std::f64::consts::PI;

// --- Stress Intensity Factors (Mode I) ---

/// Mode I stress intensity factor for a center crack in an infinite plate.
///
/// KI = σ * sqrt(π * a)
///
/// σ = remote stress (Pa), a = half-crack length (m).
#[must_use]
#[inline]
pub fn ki_center_crack_infinite(stress: f64, half_crack_length: f64) -> f64 {
    stress * (PI * half_crack_length).sqrt()
}

/// Mode I SIF for a center crack in a finite-width plate.
///
/// KI = σ * sqrt(π * a) * F(λ),  λ = 2a / W
///
/// a = half-crack length, W = **full** plate width. Uses Tada's refinement of
/// the Feddersen secant correction (Tada, Paris & Irwin, *The Stress Analysis
/// of Cracks Handbook*), accurate to ~0.1% for any λ < 1:
///
/// F = (1 − 0.025 λ² + 0.06 λ⁴) · sqrt(sec(π λ / 2))
///
/// Returns `f64::INFINITY` when the crack spans the plate (2a ≥ W) and 0.0
/// for a non-positive width.
#[must_use]
pub fn ki_center_crack_finite(stress: f64, half_crack_length: f64, width: f64) -> f64 {
    if width.is_nan() || width <= 0.0 {
        tracing::warn!("ki_center_crack_finite: non-positive width {width}, returning 0.0");
        return 0.0;
    }
    let lambda = 2.0 * half_crack_length / width;
    if lambda >= 1.0 {
        return f64::INFINITY;
    }
    let l2 = lambda * lambda;
    let polynomial = 1.0 - 0.025 * l2 + 0.06 * l2 * l2;
    let secant = (PI * lambda / 2.0).cos().recip().sqrt();
    stress * (PI * half_crack_length).sqrt() * polynomial * secant
}

/// Mode I SIF for a single edge crack in a semi-infinite plate.
///
/// KI = 1.12 * σ * sqrt(π * a)
///
/// The 1.12 factor accounts for the free-surface effect.
#[must_use]
#[inline]
pub fn ki_edge_crack(stress: f64, crack_length: f64) -> f64 {
    1.12 * stress * (PI * crack_length).sqrt()
}

/// Mode I SIF for a penny-shaped (circular) embedded crack.
///
/// KI = (2/π) * σ * sqrt(π * a)
///
/// a = crack radius.
#[must_use]
#[inline]
pub fn ki_penny_crack(stress: f64, crack_radius: f64) -> f64 {
    (2.0 / PI) * stress * (PI * crack_radius).sqrt()
}

/// Mode I SIF for two symmetric through-thickness cracks emanating from a
/// circular hole in an infinite plate under remote tension (Bowie problem).
///
/// KI = σ * sqrt(π * a) * F(s),  s = a / (a + r)
///
/// F(s) = 0.5 (3 − s) [1 + 1.243 (1 − s)³]   (Tada, Paris & Irwin)
///
/// r = hole radius, a = crack length measured from the hole edge. The fit
/// matches Bowie's tabulated values to about 1% and has the exact limits:
/// F → 3.36 (= 1.12 · K_t, an edge crack at a K_t = 3 notch) as a/r → 0, and
/// F → 1 as r → 0 (a center crack of half-length a). A **single** crack at a
/// hole has a lower factor for long cracks; this function models the
/// symmetric pair.
#[must_use]
pub fn ki_crack_at_hole(stress: f64, crack_length: f64, hole_radius: f64) -> f64 {
    let total = crack_length + hole_radius;
    if crack_length.is_nan() || crack_length <= 0.0 || hole_radius < 0.0 || total <= 0.0 {
        return 0.0;
    }
    let s = crack_length / total;
    let one_minus_s = 1.0 - s;
    let f = 0.5 * (3.0 - s) * (1.0 + 1.243 * one_minus_s * one_minus_s * one_minus_s);
    stress * (PI * crack_length).sqrt() * f
}

// --- Fracture toughness ---

/// Check if a crack will propagate (fracture check).
///
/// Returns `true` if KI >= KIc (critical stress intensity factor).
#[must_use]
#[inline]
pub fn fracture_check(ki: f64, fracture_toughness: f64) -> bool {
    ki >= fracture_toughness
}

/// Critical crack length for a given stress and fracture toughness.
///
/// a_cr = (KIc / σ)^2 / π (for center crack in infinite plate, Y = 1).
/// For another geometry with factor Y, divide the result by Y².
///
/// Returns `f64::INFINITY` for σ ≤ 0: a crack under compression does not
/// open in Mode I.
#[must_use]
#[inline]
pub fn critical_crack_length(stress: f64, fracture_toughness: f64) -> f64 {
    if stress <= 0.0 {
        return f64::INFINITY;
    }
    (fracture_toughness / stress).powi(2) / PI
}

/// Fracture stress for a given crack length and fracture toughness.
///
/// σ_cr = KIc / sqrt(π * a)
///
/// Returns `f64::INFINITY` for a non-positive crack length.
#[must_use]
#[inline]
pub fn fracture_stress(half_crack_length: f64, fracture_toughness: f64) -> f64 {
    if half_crack_length <= 0.0 {
        return f64::INFINITY;
    }
    let denom = (PI * half_crack_length).sqrt();
    if denom.abs() < hisab::EPSILON_F64 {
        return f64::INFINITY;
    }
    fracture_toughness / denom
}

/// Plane strain fracture toughness from critical energy release rate.
///
/// KIc = sqrt(E * GIc / (1 - v^2))
///
/// GIc = critical strain energy release rate (J/m^2).
#[must_use]
#[inline]
pub fn kic_from_energy_release(
    youngs_modulus: f64,
    poisson_ratio: f64,
    critical_energy_release: f64,
) -> f64 {
    if youngs_modulus <= 0.0 || critical_energy_release < 0.0 {
        return 0.0;
    }
    let denom = 1.0 - poisson_ratio * poisson_ratio;
    if denom.abs() < hisab::EPSILON_F64 {
        return 0.0;
    }
    (youngs_modulus * critical_energy_release / denom).sqrt()
}

// --- Paris law crack growth ---

/// Paris law fatigue crack growth rate.
///
/// da/dN = C * (ΔK)^m
///
/// C = material constant, m = Paris exponent (typically 2-4 for metals),
/// ΔK = stress intensity factor range.
///
/// Units: C is unit-system specific. Handbook C values are usually for ΔK in
/// MPa·√m and da/dN in m/cycle; pass ΔK in those same units (not Pa·√m).
///
/// Returns crack growth per cycle (in C's length unit, usually m/cycle).
#[must_use]
#[inline]
pub fn paris_law_rate(c: f64, m: f64, delta_k: f64) -> f64 {
    if delta_k <= 0.0 {
        return 0.0;
    }
    c * delta_k.powf(m)
}

/// Integrate Paris law for crack life prediction (constant amplitude).
///
/// Integrates da/dN = C * (ΔK)^m from initial crack a_i to final crack a_f,
/// where ΔK = Δσ * sqrt(π * a) (center crack in infinite plate, Y = 1).
///
/// The integral is evaluated in closed form, which is exact:
///
/// - m ≠ 2: N = (a_f^(1−m/2) − a_i^(1−m/2)) / (C (Δσ√π)^m (1 − m/2))
/// - m = 2: N = ln(a_f / a_i) / (C (Δσ√π)²)
///
/// `n_steps` is kept for API compatibility and is ignored (releases before
/// 1.2.1 used Simpson's rule on a uniform grid, which overestimated life by
/// up to ~2× for large a_f/a_i and returned NaN for slow growth rates).
///
/// Units must match C (see [`paris_law_rate`]): with handbook C for ΔK in
/// MPa·√m, pass Δσ in MPa and crack lengths in m.
///
/// Edge cases: a_i ≥ a_f → 0 cycles; Δσ ≤ 0 or C ≤ 0 (no growth) →
/// `f64::INFINITY`; a_i ≤ 0 or non-finite crack lengths → 0.0 with a warning.
#[must_use]
pub fn paris_law_life(
    c: f64,
    m: f64,
    stress_range: f64,
    initial_crack: f64,
    final_crack: f64,
    n_steps: usize,
) -> f64 {
    let _ = n_steps;
    if !(initial_crack.is_finite() && final_crack.is_finite()) || initial_crack <= 0.0 {
        tracing::warn!(
            "paris_law_life: invalid crack lengths a_i={initial_crack}, a_f={final_crack}, returning 0.0"
        );
        return 0.0;
    }
    if initial_crack >= final_crack {
        return 0.0;
    }
    if stress_range.is_nan() || stress_range <= 0.0 || c.is_nan() || c <= 0.0 {
        return f64::INFINITY;
    }

    // N = ∫ da / (C (Δσ √(π a))^m) = 1/K ∫ a^(-m/2) da,  K = C (Δσ √π)^m
    let k = c * (stress_range * PI.sqrt()).powf(m);
    let exponent = 1.0 - m / 2.0;
    if exponent.abs() < 1e-12 {
        (final_crack / initial_crack).ln() / k
    } else {
        (final_crack.powf(exponent) - initial_crack.powf(exponent)) / (k * exponent)
    }
}

// --- Mode II / Mode III stress intensity factors ---

/// Mode II stress intensity factor for a center crack (in-plane shear).
///
/// KII = τ * sqrt(π * a)
///
/// τ = remote shear stress, a = half-crack length.
#[must_use]
#[inline]
pub fn kii_center_crack(shear_stress: f64, half_crack_length: f64) -> f64 {
    shear_stress * (PI * half_crack_length).sqrt()
}

/// Mode II SIF for a single edge crack under shear.
///
/// KII = F * τ * sqrt(π * a)
///
/// Uses F = 1.12 (same free-surface correction as Mode I).
/// Note: Mode II corrections are highly geometry-dependent. For precision,
/// use geometry-specific solutions from Tada/Paris/Irwin.
#[must_use]
#[inline]
pub fn kii_edge_crack(shear_stress: f64, crack_length: f64) -> f64 {
    1.12 * shear_stress * (PI * crack_length).sqrt()
}

/// Mode III stress intensity factor (anti-plane shear / tearing).
///
/// KIII = τ * sqrt(π * a) for a through-thickness crack.
#[must_use]
#[inline]
pub fn kiii_through_crack(shear_stress: f64, half_crack_length: f64) -> f64 {
    shear_stress * (PI * half_crack_length).sqrt()
}

// --- J-integral ---

/// J-integral for plane strain (relates to stress intensity factors).
///
/// J = (KI² + KII²) / E' + KIII² / (2G)
///
/// where E' = E / (1 - v²) for plane strain.
///
/// This is the mixed-mode energy release rate.
#[must_use]
#[inline]
pub fn j_integral_from_sifs(
    ki: f64,
    kii: f64,
    kiii: f64,
    youngs_modulus: f64,
    poisson_ratio: f64,
) -> f64 {
    let e_prime = youngs_modulus / (1.0 - poisson_ratio * poisson_ratio);
    let g = youngs_modulus / (2.0 * (1.0 + poisson_ratio));
    if e_prime.abs() < hisab::EPSILON_F64 || g.abs() < hisab::EPSILON_F64 {
        return 0.0;
    }
    (ki * ki + kii * kii) / e_prime + kiii * kiii / (2.0 * g)
}

/// Equivalent stress intensity factor from J-integral (plane strain).
///
/// K_eq = sqrt(J * E')
///
/// where E' = E / (1 - v²).
#[must_use]
#[inline]
pub fn k_from_j_integral(j: f64, youngs_modulus: f64, poisson_ratio: f64) -> f64 {
    if j < 0.0 || youngs_modulus <= 0.0 {
        return 0.0;
    }
    let e_prime = youngs_modulus / (1.0 - poisson_ratio * poisson_ratio);
    (j * e_prime).sqrt()
}

/// J-integral for Mode I only (plane strain): J = KI² / E'
#[must_use]
#[inline]
pub fn j_integral_mode_i(ki: f64, youngs_modulus: f64, poisson_ratio: f64) -> f64 {
    j_integral_from_sifs(ki, 0.0, 0.0, youngs_modulus, poisson_ratio)
}

#[cfg(test)]
mod tests {
    use super::*;

    // --- SIF tests ---

    #[test]
    fn ki_center_crack_basic() {
        // 100 MPa, 10mm half-crack
        let ki = ki_center_crack_infinite(100e6, 0.01);
        // KI = 100e6 * sqrt(π * 0.01) = 100e6 * 0.1772 = 17.72 MPa√m
        assert!(
            (ki - 17.72e6).abs() < 0.1e6,
            "KI should be ~17.72 MPa√m, got {}",
            ki / 1e6
        );
    }

    #[test]
    fn ki_finite_approaches_infinite() {
        // Very wide plate should approach infinite plate solution
        let ki_inf = ki_center_crack_infinite(100e6, 0.01);
        let ki_fin = ki_center_crack_finite(100e6, 0.01, 10.0); // a/W = 0.001
        assert!(
            (ki_inf - ki_fin).abs() / ki_inf < 0.001,
            "finite width with large W should match infinite"
        );
    }

    #[test]
    fn ki_finite_exceeds_infinite() {
        // Finite width correction always increases KI
        let ki_inf = ki_center_crack_infinite(100e6, 0.01);
        let ki_fin = ki_center_crack_finite(100e6, 0.01, 0.05); // a/W = 0.2
        assert!(ki_fin > ki_inf, "finite width should increase KI");
    }

    #[test]
    fn ki_edge_exceeds_center() {
        // Edge crack has higher SIF than center crack (free surface effect)
        let ki_center = ki_center_crack_infinite(100e6, 0.01);
        let ki_edge = ki_edge_crack(100e6, 0.01);
        assert!(ki_edge > ki_center, "edge crack should have higher KI");
    }

    #[test]
    fn ki_penny_less_than_through() {
        // Penny crack has lower SIF than through-thickness
        let ki_through = ki_center_crack_infinite(100e6, 0.01);
        let ki_penny = ki_penny_crack(100e6, 0.01);
        assert!(ki_penny < ki_through, "penny crack should have lower KI");
    }

    #[test]
    fn ki_zero_crack_is_zero() {
        let ki = ki_center_crack_infinite(100e6, 0.0);
        assert!(ki.abs() < hisab::EPSILON_F64);
    }

    // --- Fracture toughness tests ---

    #[test]
    fn fracture_check_basic() {
        // Steel KIc ~ 50 MPa√m
        let ki = ki_center_crack_infinite(200e6, 0.02); // ~50 MPa√m
        assert!(fracture_check(ki, 40e6), "should fracture when KI > KIc");
        assert!(
            !fracture_check(ki, 100e6),
            "should not fracture when KI < KIc"
        );
    }

    #[test]
    fn critical_crack_length_basic() {
        // σ = 100 MPa, KIc = 50 MPa√m
        // a_cr = (50/100)^2 / π = 0.25/π ≈ 0.0796 m
        let a_cr = critical_crack_length(100e6, 50e6);
        assert!(
            (a_cr - 0.0796).abs() < 0.001,
            "critical crack length should be ~79.6 mm, got {:.1} mm",
            a_cr * 1000.0
        );
    }

    #[test]
    fn critical_crack_length_zero_stress() {
        let a_cr = critical_crack_length(0.0, 50e6);
        assert!(a_cr.is_infinite());
    }

    #[test]
    fn fracture_stress_roundtrip() {
        let a = 0.01;
        let kic = 50e6;
        let sigma_cr = fracture_stress(a, kic);
        let ki = ki_center_crack_infinite(sigma_cr, a);
        assert!(
            (ki - kic).abs() < 1e3,
            "fracture stress roundtrip: KI should equal KIc"
        );
    }

    #[test]
    fn kic_from_energy_release_steel() {
        // E=200 GPa, v=0.3, GIc=20000 J/m²
        let kic = kic_from_energy_release(200e9, 0.3, 20000.0);
        // KIc = sqrt(200e9 * 20000 / 0.91) ≈ 66.3 MPa√m
        assert!(
            kic > 50e6 && kic < 80e6,
            "KIc should be ~66 MPa√m, got {}",
            kic / 1e6
        );
    }

    // --- Paris law tests ---

    #[test]
    fn paris_law_rate_basic() {
        // Typical steel: C = 1e-11, m = 3
        // C in m/cycle/(MPa√m)^m, so ΔK is passed in MPa√m.
        let da_dn = paris_law_rate(1e-11, 3.0, 20.0); // ΔK = 20 MPa√m
        // 1e-11 * 20^3 = 8e-8 m/cycle
        assert!((da_dn - 8e-8).abs() < 1e-20, "got {da_dn}");
    }

    #[test]
    fn paris_law_rate_zero_delta_k() {
        let da_dn = paris_law_rate(1e-11, 3.0, 0.0);
        assert_eq!(da_dn, 0.0);
    }

    #[test]
    fn paris_law_rate_negative_delta_k() {
        let da_dn = paris_law_rate(1e-11, 3.0, -10e6);
        assert_eq!(da_dn, 0.0, "negative ΔK should give zero growth");
    }

    #[test]
    fn paris_law_life_positive() {
        // MPa units: C = 1e-11 m/cycle/(MPa√m)^3, Δσ = 100 MPa, a: 1 -> 10 mm.
        let life = paris_law_life(1e-11, 3.0, 100.0, 0.001, 0.01, 1000);
        // N = (a_f^-0.5 - a_i^-0.5) / (C (Δσ√π)^3 (-0.5)) = 776,634 cycles
        assert!((life - 776_634.0).abs() < 1.0, "got {life}");
    }

    #[test]
    fn paris_law_life_longer_crack_fewer_cycles() {
        // Starting from a larger initial crack should give fewer remaining cycles
        let life_small = paris_law_life(1e-11, 3.0, 100e6, 0.001, 0.05, 1000);
        let life_large = paris_law_life(1e-11, 3.0, 100e6, 0.01, 0.05, 1000);
        assert!(
            life_large < life_small,
            "larger initial crack should give fewer cycles"
        );
    }

    #[test]
    fn paris_law_life_zero_range() {
        // No stress range: the crack never grows (was 0.0 before 1.2.1).
        let life = paris_law_life(1e-11, 3.0, 0.0, 0.001, 0.01, 1000);
        assert_eq!(life, f64::INFINITY);
    }

    #[test]
    fn ki_crack_at_hole_basic() {
        let ki = ki_crack_at_hole(100e6, 0.005, 0.01);
        assert!(ki > 0.0);
        let ki_plain = ki_edge_crack(100e6, 0.005);
        assert!(
            ki > ki_plain,
            "crack at hole should have higher KI than plain edge"
        );
    }

    // --- Mode II / III tests ---

    #[test]
    fn kii_center_basic() {
        let kii = kii_center_crack(100e6, 0.01);
        let ki = ki_center_crack_infinite(100e6, 0.01);
        // Same formula for center crack: KII = τ*sqrt(πa), KI = σ*sqrt(πa)
        assert!(
            (kii - ki).abs() < 1.0,
            "KII center should equal KI center for same stress"
        );
    }

    #[test]
    fn kii_edge_exceeds_center() {
        let kii_c = kii_center_crack(100e6, 0.01);
        let kii_e = kii_edge_crack(100e6, 0.01);
        assert!(kii_e > kii_c, "edge should exceed center (free surface)");
    }

    #[test]
    fn kiii_positive() {
        let kiii = kiii_through_crack(100e6, 0.01);
        assert!(kiii > 0.0);
    }

    // --- J-integral tests ---

    #[test]
    fn j_integral_mode_i_positive() {
        let ki = ki_center_crack_infinite(100e6, 0.01);
        let j = j_integral_mode_i(ki, 200e9, 0.30);
        assert!(j > 0.0, "J should be positive for non-zero KI");
    }

    #[test]
    fn j_integral_roundtrip() {
        let ki_original = 50e6; // 50 MPa√m
        let j = j_integral_mode_i(ki_original, 200e9, 0.30);
        let ki_recovered = k_from_j_integral(j, 200e9, 0.30);
        assert!(
            (ki_recovered - ki_original).abs() < 1e3,
            "roundtrip: expected {ki_original}, got {ki_recovered}"
        );
    }

    #[test]
    fn j_integral_mixed_mode() {
        let ki = 30e6;
        let kii = 20e6;
        let kiii = 10e6;
        let j = j_integral_from_sifs(ki, kii, kiii, 200e9, 0.30);
        let j_mode_i = j_integral_mode_i(ki, 200e9, 0.30);
        assert!(j > j_mode_i, "mixed-mode J should exceed pure Mode I J");
    }

    #[test]
    fn j_integral_zero_k() {
        let j = j_integral_from_sifs(0.0, 0.0, 0.0, 200e9, 0.30);
        assert!(
            j.abs() < hisab::EPSILON_F64,
            "J should be zero for zero SIFs"
        );
    }

    #[test]
    fn k_from_j_matches_gi_formula() {
        // For Mode I: KIc = sqrt(E' * GIc) where GIc = J
        let gic = 5000.0; // J/m²
        let k_via_j = k_from_j_integral(gic, 200e9, 0.30);
        let k_via_gi = kic_from_energy_release(200e9, 0.30, gic);
        assert!(
            (k_via_j - k_via_gi).abs() < 1e3,
            "k_from_j should match kic_from_energy_release: {} vs {}",
            k_via_j / 1e6,
            k_via_gi / 1e6
        );
    }

    // --- 1.2.1 audit regressions ---

    /// Independent check: midpoint rule in u = ln(a), where the integrand is smooth.
    fn paris_life_numeric(c: f64, m: f64, ds: f64, ai: f64, af: f64) -> f64 {
        let n = 200_000;
        let (ui, uf) = (ai.ln(), af.ln());
        let du = (uf - ui) / n as f64;
        (0..n)
            .map(|k| {
                let a = (ui + (k as f64 + 0.5) * du).exp();
                a / (c * (ds * (PI * a).sqrt()).powf(m)) * du
            })
            .sum()
    }

    #[test]
    fn paris_law_life_matches_independent_integration() {
        for &(c, m, ds, ai, af) in &[
            (1e-11, 3.0, 100.0, 1e-5, 0.1),  // large a_f/a_i (Simpson was +110%)
            (1e-11, 3.0, 20.0, 1e-4, 0.01),  // slow growth (Simpson gave NaN)
            (1e-12, 4.0, 100.0, 1e-5, 0.05), // gave NaN before
            (5e-12, 2.0, 80.0, 1e-3, 0.02),  // m = 2 (log branch)
            (3e-11, 2.5, 60.0, 2e-3, 0.03),
        ] {
            let closed = paris_law_life(c, m, ds, ai, af, 0);
            let numeric = paris_life_numeric(c, m, ds, ai, af);
            assert!(closed.is_finite());
            assert!(
                (closed - numeric).abs() / numeric < 1e-6,
                "m={m}: closed {closed} vs numeric {numeric}"
            );
        }
    }

    #[test]
    fn paris_law_life_edge_cases() {
        assert_eq!(paris_law_life(1e-11, 3.0, 100.0, 0.01, 0.01, 10), 0.0);
        assert_eq!(paris_law_life(1e-11, 3.0, 100.0, 0.02, 0.01, 10), 0.0);
        assert_eq!(
            paris_law_life(1e-11, 3.0, -50.0, 0.001, 0.01, 10),
            f64::INFINITY
        );
        assert_eq!(
            paris_law_life(0.0, 3.0, 100.0, 0.001, 0.01, 10),
            f64::INFINITY
        );
        assert_eq!(paris_law_life(1e-11, 3.0, 100.0, -0.001, 0.01, 10), 0.0);
        assert_eq!(paris_law_life(1e-11, 3.0, 100.0, f64::NAN, 0.01, 10), 0.0);
    }

    #[test]
    fn ki_crack_at_hole_limits() {
        let sigma = 100e6;
        // Short crack: F -> 0.5 * 3 * 2.243 = 3.3645 (1.12 * Kt with Kt = 3)
        let a = 1e-9;
        let f0 = ki_crack_at_hole(sigma, a, 0.01) / (sigma * (PI * a).sqrt());
        assert!((f0 - 3.3645).abs() < 1e-3, "short-crack F = {f0}");
        // No hole: two cracks from a point = center crack of half-length a.
        let ki = ki_crack_at_hole(sigma, 0.005, 0.0);
        assert!((ki - ki_center_crack_infinite(sigma, 0.005)).abs() < 1e-6);
        // Long crack: F stays near 1 (was growing like sqrt(a/r) before 1.2.1).
        let a = 0.1;
        let f = ki_crack_at_hole(sigma, a, 0.01) / (sigma * (PI * a).sqrt());
        assert!((f - 1.0465).abs() < 1e-3, "a/r = 10: F = {f}");
        // Bowie's two-crack table: a/r = 0.5 -> 1.83, 1 -> 1.45, 2 -> 1.21 (±1%).
        for &(ratio, bowie) in &[(0.5, 1.83), (1.0, 1.45), (2.0, 1.21)] {
            let a = 0.01 * ratio;
            let f = ki_crack_at_hole(sigma, a, 0.01) / (sigma * (PI * a).sqrt());
            assert!(
                (f - bowie).abs() / bowie < 0.01,
                "a/r={ratio}: {f} vs {bowie}"
            );
        }
        assert_eq!(ki_crack_at_hole(sigma, 0.0, 0.01), 0.0);
    }

    #[test]
    fn ki_center_crack_finite_tada() {
        // λ = 2a/W = 0.5: F = (1 - 0.025*0.25 + 0.06*0.0625) * sqrt(sec(π/4)) = 1.1863
        let ki = ki_center_crack_finite(1.0, 0.025, 0.1);
        let f = ki / (PI * 0.025_f64).sqrt();
        assert!((f - 1.1863).abs() < 1e-3, "F = {f}");
        // Crack spanning the plate.
        assert_eq!(ki_center_crack_finite(100e6, 0.05, 0.1), f64::INFINITY);
        assert_eq!(ki_center_crack_finite(100e6, 0.08, 0.1), f64::INFINITY);
    }

    #[test]
    fn critical_crack_length_compression_is_infinite() {
        assert_eq!(critical_crack_length(-100e6, 50e6), f64::INFINITY);
        assert_eq!(fracture_stress(0.0, 50e6), f64::INFINITY);
        assert_eq!(fracture_stress(-0.01, 50e6), f64::INFINITY);
    }
}
