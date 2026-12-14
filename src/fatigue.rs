//! Fatigue analysis: Basquin, Coffin-Manson, Miner's rule, mean-stress corrections, and Marin factors.

/// Basquin's law: cycles to failure (high-cycle fatigue).
///
/// N = (σ_a / A)^(1/b)
///
/// σ_a = stress amplitude, A = fatigue strength coefficient
/// (cycle-based), b = fatigue exponent (negative, typically -0.05 to -0.12).
///
/// Note: if using the standard reversal-based coefficient σ_f', convert
/// via A = σ_f' * 2^b, or use [`basquin_cycles_reversals`] directly.
///
/// Zero amplitude returns `f64::INFINITY` (no damage); an infinite amplitude
/// (e.g. a mean-stress correction in the static-failure region) returns 0.
/// Invalid inputs (zero coefficient/exponent, negative or NaN amplitude)
/// return 0.0 with a `tracing` warning.
#[must_use]
pub fn basquin_cycles(
    stress_amplitude: f64,
    fatigue_strength_coeff: f64,
    fatigue_exponent: f64,
) -> f64 {
    if stress_amplitude == 0.0 {
        return f64::INFINITY;
    }
    if fatigue_strength_coeff.abs() < hisab::EPSILON_F64
        || fatigue_exponent.abs() < hisab::EPSILON_F64
        || stress_amplitude.is_nan()
        || stress_amplitude < 0.0
    {
        tracing::warn!(
            "basquin_cycles: invalid input (amplitude={stress_amplitude}), returning 0.0"
        );
        return 0.0;
    }
    (stress_amplitude / fatigue_strength_coeff).powf(1.0 / fatigue_exponent)
}

/// Basquin's law using the standard reversal-based form:
///
/// σ_a = σ_f' * (2N_f)^b
///
/// Solving for N_f: N_f = 0.5 * (σ_a / σ_f')^(1/b)
///
/// σ_f' = fatigue strength coefficient (from handbooks, reversal-based),
/// b = fatigue exponent (negative).
///
/// Edge cases follow [`basquin_cycles`]: zero amplitude → `f64::INFINITY`.
#[must_use]
pub fn basquin_cycles_reversals(
    stress_amplitude: f64,
    fatigue_strength_coeff: f64,
    fatigue_exponent: f64,
) -> f64 {
    if stress_amplitude == 0.0 {
        return f64::INFINITY;
    }
    if fatigue_strength_coeff.abs() < hisab::EPSILON_F64
        || fatigue_exponent.abs() < hisab::EPSILON_F64
        || stress_amplitude.is_nan()
        || stress_amplitude < 0.0
    {
        crate::warn_fallback(
            "basquin_cycles_reversals",
            "invalid input; 0.0",
            stress_amplitude,
        );
        return 0.0;
    }
    0.5 * (stress_amplitude / fatigue_strength_coeff).powf(1.0 / fatigue_exponent)
}

/// Miner's rule cumulative damage.
///
/// D = Σ(n_i / N_i)
///
/// Failure when D >= 1.0. Input: slice of (cycles_applied, cycles_to_failure) pairs.
///
/// A block with N_i ≤ 0 (immediate failure, e.g. static overload) and n_i > 0
/// contributes infinite damage; blocks with n_i = 0 contribute nothing;
/// N_i = ∞ (below the endurance limit) contributes nothing.
#[must_use]
pub fn miners_rule(load_cycles: &[(f64, f64)]) -> f64 {
    load_cycles
        .iter()
        .map(|&(ni, n_total)| {
            if ni == 0.0 {
                0.0
            } else if n_total <= 0.0 {
                f64::INFINITY
            } else {
                ni / n_total
            }
        })
        .sum()
}

/// Estimate endurance limit from ultimate tensile strength.
///
/// For wrought steels under rotating bending:
/// - S_e' = 0.5 * σ_uts  when σ_uts <= 1400 MPa
/// - S_e' = 700 MPa       when σ_uts > 1400 MPa
///
/// This is the unmodified endurance limit (laboratory specimen).
/// Apply Marin factors for real components.
#[must_use]
#[inline]
pub fn endurance_limit_estimate(ultimate_strength: f64) -> f64 {
    let raw = 0.5 * ultimate_strength;
    if raw > 700e6 { 700e6 } else { raw }
}

/// Check if cumulative damage exceeds threshold (failure predicted).
#[must_use]
#[inline]
pub fn is_fatigue_failure(damage: f64) -> bool {
    damage >= 1.0
}

/// Goodman mean-stress correction.
///
/// Returns the equivalent fully-reversed stress amplitude:
/// σ_ar = σ_a / (1 - σ_m / σ_uts)
///
/// σ_a = stress amplitude, σ_m = mean stress, σ_uts = ultimate tensile strength.
///
/// - σ_m ≤ 0: returns σ_a unchanged (Shigley: no credit is taken for a
///   compressive mean stress).
/// - σ_m ≥ σ_uts (static failure region) or σ_uts ≤ 0: returns
///   `f64::INFINITY`, so chained life calculations predict immediate failure.
#[must_use]
#[inline]
pub fn goodman_correction(stress_amplitude: f64, mean_stress: f64, uts: f64) -> f64 {
    linear_mean_stress_correction("goodman_correction", stress_amplitude, mean_stress, uts)
}

/// Gerber mean-stress correction (parabolic).
///
/// σ_ar = σ_a / (1 - (σ_m / σ_uts)^2)
///
/// Same edge cases as [`goodman_correction`]: compressive mean stress returns
/// σ_a (the symmetric parabola would otherwise penalise compression), and the
/// static-failure region returns `f64::INFINITY`.
#[must_use]
#[inline]
pub fn gerber_correction(stress_amplitude: f64, mean_stress: f64, uts: f64) -> f64 {
    if mean_stress <= 0.0 {
        return stress_amplitude;
    }
    if uts.is_nan() || uts <= 0.0 {
        crate::warn_fallback("gerber_correction", "non-positive uts; infinity", uts);
        return f64::INFINITY;
    }
    let ratio = mean_stress / uts;
    let denom = 1.0 - ratio * ratio;
    if denom <= hisab::EPSILON_F64 {
        return f64::INFINITY;
    }
    stress_amplitude / denom
}

/// Soderberg mean-stress correction (conservative, uses yield).
///
/// σ_ar = σ_a / (1 - σ_m / σ_y)
///
/// Same edge cases as [`goodman_correction`], with σ_y in place of σ_uts.
#[must_use]
#[inline]
pub fn soderberg_correction(stress_amplitude: f64, mean_stress: f64, yield_strength: f64) -> f64 {
    linear_mean_stress_correction(
        "soderberg_correction",
        stress_amplitude,
        mean_stress,
        yield_strength,
    )
}

/// Shared Goodman / Soderberg form σ_a / (1 − σ_m / S).
#[inline]
fn linear_mean_stress_correction(
    name: &'static str,
    stress_amplitude: f64,
    mean_stress: f64,
    strength: f64,
) -> f64 {
    if mean_stress <= 0.0 {
        return stress_amplitude;
    }
    if strength.is_nan() || strength <= 0.0 {
        crate::warn_fallback(name, "non-positive strength; infinity", strength);
        return f64::INFINITY;
    }
    let denom = 1.0 - mean_stress / strength;
    if denom <= hisab::EPSILON_F64 {
        return f64::INFINITY;
    }
    stress_amplitude / denom
}

/// Stress ratio R = σ_min / σ_max.
///
/// R = -1 is fully reversed, R = 0 is zero-to-tension, R = 1 is static.
///
/// When σ_max = 0: R = −∞ for σ_min < 0 (zero-to-compression), and R = 1 when
/// both are zero (no load, treated as static).
#[must_use]
#[inline]
pub fn stress_ratio(sigma_min: f64, sigma_max: f64) -> f64 {
    if sigma_max.abs() < hisab::EPSILON_F64 {
        return if sigma_min < 0.0 {
            f64::NEG_INFINITY
        } else if sigma_min > 0.0 {
            f64::INFINITY
        } else {
            1.0
        };
    }
    sigma_min / sigma_max
}

/// Decompose stress range into amplitude and mean.
///
/// σ_a = (σ_max - σ_min) / 2, σ_m = (σ_max + σ_min) / 2
///
/// Returns (amplitude, mean).
#[must_use]
#[inline]
pub fn stress_amplitude_mean(sigma_min: f64, sigma_max: f64) -> (f64, f64) {
    let amplitude = (sigma_max - sigma_min) / 2.0;
    let mean = (sigma_max + sigma_min) / 2.0;
    (amplitude, mean)
}

// --- Coffin-Manson (low-cycle fatigue) ---

/// Coffin-Manson total strain-life equation.
///
/// ε_a = (σ_f' / E) * (2N_f)^b + ε_f' * (2N_f)^c
///
/// Returns total strain amplitude for a given number of cycles.
/// σ_f' = fatigue strength coefficient, b = fatigue strength exponent (negative),
/// ε_f' = fatigue ductility coefficient, c = fatigue ductility exponent (negative).
#[must_use]
pub fn coffin_manson_strain(
    youngs_modulus: f64,
    fatigue_strength_coeff: f64,
    fatigue_strength_exp: f64,
    fatigue_ductility_coeff: f64,
    fatigue_ductility_exp: f64,
    cycles: f64,
) -> f64 {
    if youngs_modulus.abs() < hisab::EPSILON_F64 || cycles <= 0.0 {
        return 0.0;
    }
    let reversals = 2.0 * cycles;
    let elastic = (fatigue_strength_coeff / youngs_modulus) * reversals.powf(fatigue_strength_exp);
    let plastic = fatigue_ductility_coeff * reversals.powf(fatigue_ductility_exp);
    elastic + plastic
}

/// Transition life: number of cycles where elastic and plastic strain
/// amplitudes are equal.
///
/// 2N_t = (ε_f' * E / σ_f')^(1/(b-c))
#[must_use]
pub fn coffin_manson_transition_life(
    youngs_modulus: f64,
    fatigue_strength_coeff: f64,
    fatigue_strength_exp: f64,
    fatigue_ductility_coeff: f64,
    fatigue_ductility_exp: f64,
) -> f64 {
    let exp_diff = fatigue_strength_exp - fatigue_ductility_exp;
    if exp_diff.abs() < hisab::EPSILON_F64 || fatigue_strength_coeff.abs() < hisab::EPSILON_F64 {
        return 0.0;
    }
    let ratio = fatigue_ductility_coeff * youngs_modulus / fatigue_strength_coeff;
    let reversals = ratio.powf(1.0 / exp_diff);
    reversals / 2.0 // convert reversals to cycles
}

// --- Marin endurance limit modification factors ---

/// Surface finish factor k_a (Marin).
///
/// k_a = a * σ_uts^b
///
/// Common coefficients (a in MPa units, b dimensionless):
/// - Ground: a = 1.58, b = -0.085
/// - Machined/cold-drawn: a = 4.51, b = -0.265
/// - Hot-rolled: a = 57.7, b = -0.718
/// - As-forged: a = 272, b = -0.995
///
/// `uts` in Pa (converted to MPa internally); `a_coeff`/`b_exp` are the
/// MPa-based table values above, used as-is. The tables are fitted for steels
/// (σ_uts ≳ 300 MPa); at low strengths k_a can exceed 1.
#[must_use]
#[inline]
pub fn marin_surface_factor(a_coeff: f64, b_exp: f64, uts: f64) -> f64 {
    if uts.abs() < hisab::EPSILON_F64 {
        return 1.0;
    }
    // Convert UTS to MPa for standard Marin coefficients
    let uts_mpa = uts / 1e6;
    a_coeff * uts_mpa.powf(b_exp)
}

/// Size factor k_b (Marin) for round bars in bending or torsion
/// (Shigley, *Mechanical Engineering Design*, 9th–11th ed., Eq. 6-20):
///
/// - d <= 7.62 mm: k_b = 1.0 (the R. R. Moore specimen size; no credit is
///   taken for smaller sections)
/// - 7.62 < d <= 51 mm: k_b = 1.24 * d^(-0.107)
/// - 51 < d <= 254 mm: k_b = 1.51 * d^(-0.157)
/// - d > 254 mm: outside the fitted range; clamped to the 254 mm value
///   (≈ 0.633) with a `tracing` warning
///
/// For axial loading use k_b = 1. `diameter` in meters.
#[must_use]
#[inline]
pub fn marin_size_factor(diameter: f64) -> f64 {
    let d_mm = diameter * 1000.0;
    if d_mm <= 7.62 {
        1.0
    } else if d_mm <= 51.0 {
        1.24 * d_mm.powf(-0.107)
    } else if d_mm <= 254.0 {
        1.51 * d_mm.powf(-0.157)
    } else {
        tracing::warn!("marin_size_factor: d={d_mm} mm exceeds 254 mm, clamping");
        1.51 * 254.0_f64.powf(-0.157)
    }
}

/// Reliability factor k_e (Marin; called k_c in some older texts).
///
/// Standard values:
/// - 50% reliability: 1.000
/// - 90%: 0.897
/// - 95%: 0.868
/// - 99%: 0.814
/// - 99.9%: 0.753
/// - 99.99%: 0.702
///
/// Uses the z-score approximation: k_e = 1 - 0.08 * z
/// where z is the standard normal quantile.
#[must_use]
#[inline]
pub fn marin_reliability_factor(reliability_z: f64) -> f64 {
    (1.0 - 0.08 * reliability_z).clamp(0.5, 1.0)
}

/// Apply Marin factors to unmodified endurance limit.
///
/// S_e = k_a * k_b * k_c * k_d * k_e * S_e'
///
/// `factors` is a slice of all applicable modification factors.
#[must_use]
#[inline]
pub fn marin_corrected_endurance(base_endurance: f64, factors: &[f64]) -> f64 {
    factors.iter().product::<f64>() * base_endurance
}

// --- Rainflow cycle counting ---

/// Extract fatigue cycles from a load history using the rainflow algorithm
/// (ASTM E1049-85 §5.4.4, three-point method with the starting-point rule).
///
/// Input: slice of stress peaks/valleys (turning points only — use
/// [`extract_turning_points`] on a raw signal first).
///
/// Returns a list of (stress_range, mean_stress, count) tuples.
/// A range that contains the starting point is counted as a half cycle (0.5)
/// and the residue is counted as half cycles, as the standard requires.
/// For repeating histories use [`rainflow_count_periodic`], which counts only
/// full cycles.
#[must_use]
pub fn rainflow_count(peaks: &[f64]) -> Vec<(f64, f64, f64)> {
    rainflow_core(peaks, false)
}

/// Shared rainflow loop. `repeating` selects ASTM E1049 §5.4.5 (every range
/// counted as a full cycle) instead of §5.4.4 (starting-point half cycles).
fn rainflow_core(peaks: &[f64], repeating: bool) -> Vec<(f64, f64, f64)> {
    if peaks.len() < 2 {
        return Vec::new();
    }

    let mut cycles = Vec::new();
    let mut stack: Vec<f64> = Vec::with_capacity(peaks.len());
    // Index of the current starting point S in `stack`; points before it
    // have been discarded (O(1) instead of Vec::remove(0)).
    let mut start = 0usize;

    for &peak in peaks {
        stack.push(peak);
        while stack.len() - start >= 3 {
            let n = stack.len();
            let range_x = (stack[n - 1] - stack[n - 2]).abs();
            let range_y = (stack[n - 2] - stack[n - 3]).abs();
            if range_x < range_y {
                break;
            }
            let mean_y = (stack[n - 2] + stack[n - 3]) / 2.0;
            if !repeating && n - 3 == start {
                // Step 5: Y contains the starting point — half cycle, drop S.
                cycles.push((range_y, mean_y, 0.5));
                start += 1;
            } else {
                // Step 4: full cycle, discard both points of Y.
                cycles.push((range_y, mean_y, 1.0));
                let last = stack[n - 1];
                stack.truncate(n - 3);
                stack.push(last);
            }
        }
    }

    // Step 6: remaining ranges are half cycles (residue).
    for window in stack[start..].windows(2) {
        let range = (window[1] - window[0]).abs();
        let mean = (window[1] + window[0]) / 2.0;
        cycles.push((range, mean, 0.5));
    }

    cycles
}

/// Rainflow counting for periodic (repeating) signals.
///
/// Per ASTM E1049-85 §5.4.5: one period of the signal is rotated to start
/// (and end) at the extremum with the largest absolute value, re-reduced to
/// turning points, and counted with every range as a full cycle. Pass one
/// period; a trailing point equal to the first (a closed period) is fine.
#[must_use]
pub fn rainflow_count_periodic(peaks: &[f64]) -> Vec<(f64, f64, f64)> {
    let points = extract_turning_points(peaks);
    if points.len() < 2 {
        return Vec::new();
    }

    // Extremum with the largest |value| (most positive peak or most
    // negative valley, whichever is larger in magnitude).
    let max_idx = points
        .iter()
        .enumerate()
        .max_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs()))
        .map_or(0, |(i, _)| i);

    // Rearrange: start from the extremum, wrap around, close the loop.
    let mut rearranged = Vec::with_capacity(points.len() + 1);
    rearranged.extend_from_slice(&points[max_idx..]);
    rearranged.extend_from_slice(&points[..max_idx]);
    rearranged.push(points[max_idx]);

    // The join can leave points on a monotonic run (or repeat a value).
    let rearranged = extract_turning_points(&rearranged);
    rainflow_core(&rearranged, true)
}

/// Extract turning points (peaks and valleys) from a raw load history.
///
/// NaN samples are dropped, consecutive equal values (plateaus) are collapsed
/// to one point, and intermediate points on monotonic segments are removed,
/// keeping only local extrema. The first and last (non-NaN) points are always
/// included.
#[must_use]
pub fn extract_turning_points(signal: &[f64]) -> Vec<f64> {
    // Fast path: when every increment is non-zero and finite, each window is
    // independent (no loop-carried state), which pipelines well. A plateau or
    // NaN anywhere sends the whole signal to the general single-pass version.
    let n = signal.len();
    if n < 3 || signal[0].is_nan() {
        return turning_points_general(signal);
    }
    let mut points = Vec::with_capacity(n / 2 + 2);
    points.push(signal[0]);
    for w in signal.windows(3) {
        let p = (w[1] - w[0]) * (w[2] - w[1]);
        if p < 0.0 {
            points.push(w[1]);
        } else if p == 0.0 || p.is_nan() {
            return turning_points_general(signal); // zero increment or NaN
        }
    }
    points.push(signal[n - 1]);
    points
}

/// Plateau- and NaN-aware turning-point extraction (single pass with
/// loop-carried state). `step` is the last non-zero increment; a sign flip
/// between consecutive increments marks `prev` as an extremum.
fn turning_points_general(signal: &[f64]) -> Vec<f64> {
    let Some(start) = signal.iter().position(|x| !x.is_nan()) else {
        return Vec::new();
    };
    let mut points = Vec::with_capacity(signal.len() / 2 + 2);
    let mut prev = signal[start];
    points.push(prev);
    let mut step = 0.0_f64;
    for &x in &signal[start + 1..] {
        let d = x - prev;
        if d == 0.0 || d.is_nan() {
            continue;
        }
        if d * step < 0.0 {
            points.push(prev);
        }
        step = d;
        prev = x;
    }
    if step != 0.0 {
        points.push(prev);
    }
    points
}

// --- SN curve interpolation ---

/// Interpolate cycles to failure from tabulated SN data.
///
/// `sn_data`: slice of (stress_amplitude, cycles_to_failure) sorted by stress
/// (descending or ascending). Uses log-log linear interpolation between
/// adjacent data points.
///
/// Returns cycles to failure for the given stress amplitude, or `None`
/// if outside the data range.
#[must_use]
pub fn sn_interpolate(sn_data: &[(f64, f64)], stress_amplitude: f64) -> Option<f64> {
    if sn_data.len() < 2 || stress_amplitude <= 0.0 {
        return None;
    }

    let log_s = stress_amplitude.ln();

    // Find bracketing interval (works for either sort order; the formula
    // below is symmetric in the two endpoints).
    for window in sn_data.windows(2) {
        let (s_high, n_high) = window[0];
        let (s_low, n_low) = window[1];

        if stress_amplitude <= s_high.max(s_low) && stress_amplitude >= s_high.min(s_low) {
            if s_high <= 0.0 || s_low <= 0.0 || n_high <= 0.0 || n_low <= 0.0 {
                return None;
            }
            let log_s_high = s_high.ln();
            let log_s_low = s_low.ln();
            let log_n_high = n_high.ln();
            let log_n_low = n_low.ln();

            let denom = log_s_high - log_s_low;
            if denom.abs() < hisab::EPSILON_F64 {
                return Some(n_high);
            }
            let t = (log_s - log_s_low) / denom;
            let log_n = log_n_low + t * (log_n_high - log_n_low);
            return Some(log_n.exp());
        }
    }

    None
}

// --- Neuber's rule ---

/// Neuber's rule for elastic-plastic notch correction.
///
/// Given the elastic stress concentration factor Kt and the nominal
/// stress/strain, Neuber's rule gives:
///
/// σ_local * ε_local = Kt² * σ_nominal * ε_nominal
///
/// For the elastic case (σ = Eε):
/// σ_local * ε_local = Kt² * σ_nominal² / E
///
/// Returns the Neuber product (σ * ε at the notch root).
#[must_use]
#[inline]
pub fn neuber_product(kt: f64, nominal_stress: f64, youngs_modulus: f64) -> f64 {
    if youngs_modulus.abs() < hisab::EPSILON_F64 {
        return 0.0;
    }
    kt * kt * nominal_stress * nominal_stress / youngs_modulus
}

/// Solve Neuber's rule with Ramberg-Osgood material for notch-root stress.
///
/// Finds local stress σ satisfying:
/// σ * (σ/E + (σ/K)^n) = Kt² * S² / E
///
/// Uses [`hisab::num::newton_raphson`]. Returns (notch_stress, notch_strain).
/// `hardening_exp` is the exponent on σ/K, i.e. 1/n′ of the handbook cyclic
/// curve (see [`crate::constitutive::ramberg_osgood_strain`]).
///
/// # Errors
///
/// - [`crate::DravyaError::InvalidParameter`] if E ≤ 0 or K ≤ 0.
/// - [`crate::DravyaError::SolverNoConvergence`] if the solver fails.
pub fn neuber_ramberg_osgood(
    kt: f64,
    nominal_stress: f64,
    youngs_modulus: f64,
    strength_coeff: f64,
    hardening_exp: f64,
    tol: f64,
    max_iter: usize,
) -> crate::Result<(f64, f64)> {
    if youngs_modulus.is_nan() || youngs_modulus <= 0.0 {
        return Err(crate::DravyaError::InvalidParameter {
            name: "youngs_modulus",
            value: youngs_modulus,
            reason: "must be positive",
        });
    }
    if strength_coeff.is_nan() || strength_coeff <= 0.0 {
        return Err(crate::DravyaError::InvalidParameter {
            name: "strength_coeff",
            value: strength_coeff,
            reason: "must be positive",
        });
    }
    let target = neuber_product(kt, nominal_stress, youngs_modulus);
    if target.abs() < hisab::EPSILON_F64 {
        return Ok((0.0, 0.0));
    }

    let ro_strain = |sigma: f64| {
        crate::constitutive::ramberg_osgood_strain(
            youngs_modulus,
            strength_coeff,
            hardening_exp,
            sigma,
        )
    };

    let f = |sigma: f64| sigma * ro_strain(sigma) - target;
    let df = |sigma: f64| {
        let eps = ro_strain(sigma);
        let d_elastic = 1.0 / youngs_modulus;
        let d_plastic = if sigma.abs() < hisab::EPSILON_F64 {
            0.0
        } else {
            (hardening_exp / strength_coeff)
                * (sigma.abs() / strength_coeff).powf(hardening_exp - 1.0)
        };
        eps + sigma * (d_elastic + d_plastic)
    };

    let x0 = kt * nominal_stress;
    let sigma = hisab::num::newton_raphson(f, df, x0, tol, max_iter).map_err(|_| {
        crate::DravyaError::SolverNoConvergence {
            method: "neuber_ramberg_osgood",
            iterations: max_iter,
        }
    })?;
    let eps = ro_strain(sigma);
    Ok((sigma, eps))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn miners_rule_basic() {
        let d = miners_rule(&[(500.0, 1000.0), (400.0, 1000.0)]);
        assert!((d - 0.9).abs() < hisab::EPSILON_F64);
    }

    #[test]
    fn miners_rule_failure() {
        let d = miners_rule(&[(600.0, 1000.0), (500.0, 1000.0)]);
        assert!(is_fatigue_failure(d), "1.1 damage should indicate failure");
    }

    #[test]
    fn miners_rule_empty() {
        assert_eq!(miners_rule(&[]), 0.0);
    }

    #[test]
    fn endurance_limit_steel() {
        let se = endurance_limit_estimate(500e6);
        assert!((se - 250e6).abs() < hisab::EPSILON_F64);
    }

    #[test]
    fn endurance_limit_cap() {
        // High-strength steel: UTS = 2000 MPa -> capped at 700 MPa
        let se = endurance_limit_estimate(2000e6);
        assert!(
            (se - 700e6).abs() < hisab::EPSILON_F64,
            "endurance limit should cap at 700 MPa, got {}",
            se / 1e6
        );
    }

    #[test]
    fn basquin_higher_stress_fewer_cycles() {
        let n_low = basquin_cycles(200e6, 1000e6, -0.1);
        let n_high = basquin_cycles(400e6, 1000e6, -0.1);
        assert!(n_high < n_low, "higher stress should give fewer cycles");
    }

    #[test]
    fn basquin_negative_amplitude_safe() {
        assert_eq!(basquin_cycles(-100.0, 1000e6, -0.1), 0.0);
    }

    #[test]
    fn zero_coefficient_safe() {
        assert_eq!(basquin_cycles(100.0, 0.0, -0.1), 0.0);
    }

    #[test]
    fn basquin_reversals_half_of_cycles() {
        let n_cycles = basquin_cycles(200e6, 1000e6, -0.1);
        let n_rev = basquin_cycles_reversals(200e6, 1000e6, -0.1);
        assert!(
            (n_rev - 0.5 * n_cycles).abs() < 1.0,
            "reversal form should give half the cycles"
        );
    }

    #[test]
    fn goodman_correction_basic() {
        // σ_a = 100 MPa, σ_m = 200 MPa, σ_uts = 400 MPa
        // σ_ar = 100 / (1 - 200/400) = 100 / 0.5 = 200 MPa
        let sar = goodman_correction(100e6, 200e6, 400e6);
        assert!(
            (sar - 200e6).abs() < 1.0,
            "Goodman correction should be 200 MPa, got {}",
            sar / 1e6
        );
    }

    #[test]
    fn goodman_at_uts_is_static_failure() {
        // 1.2.1: static-failure region returns infinity (was 0.0, which chained
        // into "infinite life" downstream).
        let sar = goodman_correction(100e6, 400e6, 400e6);
        assert_eq!(sar, f64::INFINITY, "at UTS, static failure");
    }

    #[test]
    fn gerber_less_conservative_than_goodman() {
        let g = goodman_correction(100e6, 100e6, 400e6);
        let ge = gerber_correction(100e6, 100e6, 400e6);
        assert!(ge < g, "Gerber should be less conservative than Goodman");
    }

    #[test]
    fn soderberg_more_conservative_than_goodman() {
        let good = goodman_correction(100e6, 100e6, 400e6);
        let sod = soderberg_correction(100e6, 100e6, 250e6);
        assert!(
            sod > good,
            "Soderberg (using yield) should be more conservative"
        );
    }

    #[test]
    fn stress_ratio_fully_reversed() {
        let r = stress_ratio(-100e6, 100e6);
        assert!((r - (-1.0)).abs() < hisab::EPSILON_F64, "R should be -1");
    }

    #[test]
    fn stress_amplitude_mean_decomposition() {
        let (amp, mean) = stress_amplitude_mean(-50e6, 150e6);
        assert!((amp - 100e6).abs() < 1.0);
        assert!((mean - 50e6).abs() < 1.0);
    }

    // --- Coffin-Manson tests ---

    #[test]
    fn coffin_manson_strain_positive() {
        // Typical steel: σ_f'=900 MPa, b=-0.1, ε_f'=0.25, c=-0.6
        let eps = coffin_manson_strain(200e9, 900e6, -0.1, 0.25, -0.6, 1000.0);
        assert!(eps > 0.0, "strain amplitude should be positive");
    }

    #[test]
    fn coffin_manson_more_cycles_less_strain() {
        let eps_low = coffin_manson_strain(200e9, 900e6, -0.1, 0.25, -0.6, 100.0);
        let eps_high = coffin_manson_strain(200e9, 900e6, -0.1, 0.25, -0.6, 100_000.0);
        assert!(
            eps_high < eps_low,
            "more cycles should correspond to less strain amplitude"
        );
    }

    #[test]
    fn coffin_manson_transition_life_positive() {
        let nt = coffin_manson_transition_life(200e9, 900e6, -0.1, 0.25, -0.6);
        assert!(nt > 0.0, "transition life should be positive");
    }

    #[test]
    fn coffin_manson_at_transition_elastic_equals_plastic() {
        let nt = coffin_manson_transition_life(200e9, 900e6, -0.1, 0.25, -0.6);
        let reversals = 2.0 * nt;
        let elastic = (900e6 / 200e9) * reversals.powf(-0.1);
        let plastic = 0.25 * reversals.powf(-0.6);
        assert!(
            (elastic - plastic).abs() / elastic < 0.01,
            "at transition life, elastic and plastic should be equal: {elastic} vs {plastic}"
        );
    }

    // --- Marin factor tests ---

    #[test]
    fn marin_surface_factor_ground() {
        // Ground: a=1.58, b=-0.085, UTS=400 MPa
        let ka = marin_surface_factor(1.58, -0.085, 400e6);
        assert!(
            ka > 0.9 && ka < 1.0,
            "ground finish ka should be ~0.95, got {ka}"
        );
    }

    #[test]
    fn marin_surface_factor_hot_rolled() {
        // Hot-rolled: a=57.7, b=-0.718, UTS=400 MPa
        let ka = marin_surface_factor(57.7, -0.718, 400e6);
        assert!(
            ka > 0.4 && ka < 0.8,
            "hot-rolled ka should be ~0.5-0.7, got {ka}"
        );
    }

    #[test]
    fn marin_size_factor_small() {
        // 5mm diameter -> k_b = 1.0
        let kb = marin_size_factor(0.005);
        assert_eq!(kb, 1.0);
    }

    #[test]
    fn marin_size_factor_large() {
        // 50mm diameter -> k_b < 1.0
        let kb = marin_size_factor(0.050);
        assert!(kb < 1.0 && kb > 0.7, "50mm kb should be ~0.8, got {kb}");
    }

    #[test]
    fn marin_reliability_50_percent() {
        // z = 0 for 50% reliability
        let kc = marin_reliability_factor(0.0);
        assert!((kc - 1.0).abs() < hisab::EPSILON_F64);
    }

    #[test]
    fn marin_reliability_99_percent() {
        // z ≈ 2.326 for 99%
        let kc = marin_reliability_factor(2.326);
        assert!(
            (kc - 0.814).abs() < 0.01,
            "99% reliability kc should be ~0.814, got {kc}"
        );
    }

    #[test]
    fn marin_corrected_endurance_basic() {
        let se_prime = 250e6; // unmodified
        let ka = 0.9;
        let kb = 0.85;
        let kc = 0.897;
        let se = marin_corrected_endurance(se_prime, &[ka, kb, kc]);
        let expected = se_prime * ka * kb * kc;
        assert!((se - expected).abs() < 1.0);
    }

    #[test]
    fn marin_corrected_no_factors() {
        let se = marin_corrected_endurance(250e6, &[]);
        assert!((se - 250e6).abs() < hisab::EPSILON_F64);
    }

    // --- Rainflow tests ---

    #[test]
    fn rainflow_simple_cycle() {
        // 0 -> 100 -> 0 -> 100 -> 0 as a one-off (non-repeating) history:
        // ASTM E1049 counts every range here as a half cycle because each one
        // contains the moving starting point — 4 half cycles = 2 cycles of 100.
        let peaks = vec![0.0, 100.0, 0.0, 100.0, 0.0];
        let cycles = rainflow_count(&peaks);
        let total: f64 = cycles
            .iter()
            .filter(|c| (c.0 - 100.0).abs() < 1e-12)
            .map(|c| c.2)
            .sum();
        assert!((total - 2.0).abs() < 1e-12, "got {cycles:?}");
    }

    #[test]
    fn rainflow_empty() {
        assert!(rainflow_count(&[]).is_empty());
        assert!(rainflow_count(&[100.0]).is_empty());
    }

    #[test]
    fn rainflow_two_points() {
        let cycles = rainflow_count(&[0.0, 100.0]);
        assert_eq!(cycles.len(), 1);
        assert!(
            (cycles[0].0 - 100.0).abs() < hisab::EPSILON_F64,
            "range=100"
        );
        assert!((cycles[0].2 - 0.5).abs() < hisab::EPSILON_F64, "half-cycle");
    }

    #[test]
    fn rainflow_preserves_damage() {
        // Total damage should be consistent
        let peaks = vec![0.0, 200.0, 50.0, 180.0, 20.0, 150.0, 0.0];
        let cycles = rainflow_count(&peaks);
        let total_count: f64 = cycles.iter().map(|c| c.2).sum();
        assert!(total_count > 0.0, "should have positive cycle count");
    }

    // --- SN interpolation tests ---

    #[test]
    fn sn_interpolate_basic() {
        // Simple SN data (descending stress)
        let sn_data = vec![
            (300e6, 1e4), // 300 MPa -> 10^4 cycles
            (200e6, 1e5), // 200 MPa -> 10^5 cycles
            (100e6, 1e6), // 100 MPa -> 10^6 cycles
        ];
        let n = sn_interpolate(&sn_data, 200e6);
        assert!(n.is_some());
        assert!((n.unwrap() - 1e5).abs() < 1e3, "exact point should match");
    }

    #[test]
    fn sn_interpolate_between_points() {
        let sn_data = vec![(300e6, 1e4), (100e6, 1e6)];
        let n = sn_interpolate(&sn_data, 200e6);
        assert!(n.is_some());
        let cycles = n.unwrap();
        assert!(cycles > 1e4 && cycles < 1e6, "should be between bounds");
    }

    #[test]
    fn sn_interpolate_out_of_range() {
        let sn_data = vec![(300e6, 1e4), (100e6, 1e6)];
        assert!(sn_interpolate(&sn_data, 400e6).is_none());
        assert!(sn_interpolate(&sn_data, 50e6).is_none());
    }

    #[test]
    fn sn_interpolate_higher_stress_fewer_cycles() {
        let sn_data = vec![(300e6, 1e4), (200e6, 1e5), (100e6, 1e6)];
        let n_high = sn_interpolate(&sn_data, 250e6).unwrap();
        let n_low = sn_interpolate(&sn_data, 150e6).unwrap();
        assert!(n_high < n_low, "higher stress = fewer cycles");
    }

    // --- Neuber tests ---

    #[test]
    fn neuber_product_basic() {
        // Kt=2, σ_nom=100 MPa, E=200 GPa
        // Product = 4 * (100e6)^2 / 200e9 = 4e16 / 2e11 = 200000 Pa
        let np = neuber_product(2.0, 100e6, 200e9);
        assert!(
            (np - 200_000.0).abs() < 1.0,
            "Neuber product should be 200000, got {np}"
        );
    }

    #[test]
    fn neuber_product_kt1() {
        // Kt=1 (no notch): σ*ε = σ²/E (purely elastic)
        let np = neuber_product(1.0, 100e6, 200e9);
        let elastic = 100e6 * 100e6 / 200e9;
        assert!((np - elastic).abs() < hisab::EPSILON_F64);
    }

    #[test]
    fn neuber_ramberg_osgood_converges() {
        let (sigma, eps) = neuber_ramberg_osgood(2.0, 100e6, 200e9, 1000e6, 10.0, 1e-6, 50)
            .expect("should converge");
        assert!(sigma > 0.0);
        assert!(eps > 0.0);
        // Verify Neuber's rule: σ*ε ≈ Kt²*S²/E
        let target = neuber_product(2.0, 100e6, 200e9);
        let actual = sigma * eps;
        assert!(
            (actual - target).abs() / target < 0.001,
            "Neuber product mismatch: {actual} vs {target}"
        );
    }

    #[test]
    fn neuber_ramberg_osgood_notch_exceeds_nominal() {
        let (sigma, _) = neuber_ramberg_osgood(3.0, 100e6, 200e9, 1000e6, 10.0, 1e-6, 50)
            .expect("should converge");
        assert!(sigma > 100e6, "notch stress should exceed nominal");
    }

    // --- 1.2.1 audit regressions ---

    /// Sum counts per range, rounded to avoid float keys.
    fn histogram(cycles: &[(f64, f64, f64)]) -> Vec<(i64, f64)> {
        let mut h: Vec<(i64, f64)> = Vec::new();
        for &(range, _, count) in cycles {
            let key = range.round() as i64;
            match h.iter_mut().find(|(k, _)| *k == key) {
                Some(e) => e.1 += count,
                None => h.push((key, count)),
            }
        }
        h.sort_by_key(|e| e.0);
        h
    }

    #[test]
    fn rainflow_astm_e1049_fig6() {
        // ASTM E1049-85 Fig. 6 example history and its published count.
        let peaks = [-2.0, 1.0, -3.0, 5.0, -1.0, 3.0, -4.0, 4.0, -2.0];
        let h = histogram(&rainflow_count(&peaks));
        assert_eq!(h, vec![(3, 0.5), (4, 1.5), (6, 0.5), (8, 1.0), (9, 0.5)]);
    }

    #[test]
    fn rainflow_periodic_rotates_and_refilters() {
        let h = histogram(&rainflow_count_periodic(&[0.0, 100.0, -50.0, 80.0, -20.0]));
        assert_eq!(h, vec![(100, 1.0), (150, 1.0)]);
        // A closed period with a repeated endpoint: two full cycles of 100.
        let h = histogram(&rainflow_count_periodic(&[0.0, 100.0, 0.0, 100.0, 0.0]));
        assert_eq!(h, vec![(100, 2.0)]);
        // Largest |extremum| is a valley.
        let h = histogram(&rainflow_count_periodic(&[10.0, -200.0, 50.0, -20.0]));
        assert_eq!(h, vec![(30, 1.0), (250, 1.0)]); // -200<->50 and -20<->10 (wraps)
        // Periodic counting leaves no half cycles.
        assert!(
            rainflow_count_periodic(&[1.0, 7.0, -3.0, 4.0, -6.0, 2.0])
                .iter()
                .all(|c| c.2 == 1.0)
        );
    }

    #[test]
    fn turning_points_keep_plateau_extrema() {
        assert_eq!(
            extract_turning_points(&[0.0, 5.0, 5.0, 0.0]),
            vec![0.0, 5.0, 0.0]
        );
        assert_eq!(
            extract_turning_points(&[0.0, 5.0, 5.0, 5.0, 2.0, 2.0, 4.0]),
            vec![0.0, 5.0, 2.0, 4.0]
        );
    }

    #[test]
    fn turning_points_drop_nan_only() {
        assert_eq!(
            extract_turning_points(&[0.0, 5.0, f64::NAN, 0.0, 3.0]),
            vec![0.0, 5.0, 0.0, 3.0]
        );
        assert!(extract_turning_points(&[f64::NAN, f64::NAN]).is_empty());
    }

    #[test]
    fn static_failure_chains_to_failure() {
        // Mean stress above UTS: Goodman -> Basquin -> Miner must report failure.
        let sar = goodman_correction(100e6, 450e6, 400e6);
        assert_eq!(sar, f64::INFINITY);
        let n = basquin_cycles(sar, 1000e6, -0.1);
        assert_eq!(n, 0.0);
        let d = miners_rule(&[(1.0, n)]);
        assert!(
            is_fatigue_failure(d),
            "static overload must be a failure, D={d}"
        );
    }

    #[test]
    fn zero_amplitude_is_infinite_life() {
        assert_eq!(basquin_cycles(0.0, 1000e6, -0.1), f64::INFINITY);
        assert_eq!(basquin_cycles_reversals(0.0, 1000e6, -0.1), f64::INFINITY);
        // Infinite life contributes no damage.
        assert_eq!(miners_rule(&[(1e6, f64::INFINITY)]), 0.0);
        assert_eq!(miners_rule(&[(0.0, 0.0)]), 0.0);
    }

    #[test]
    fn compressive_mean_stress_no_credit_no_penalty() {
        for f in [goodman_correction, gerber_correction, soderberg_correction] {
            assert_eq!(f(100e6, -200e6, 400e6), 100e6);
            assert_eq!(f(100e6, 0.0, 400e6), 100e6);
        }
        // Invalid strength with tensile mean is treated as failure, not NaN.
        assert_eq!(goodman_correction(100e6, 50e6, 0.0), f64::INFINITY);
        assert_eq!(gerber_correction(100e6, 50e6, -1.0), f64::INFINITY);
    }

    #[test]
    fn sn_interpolate_ascending_data() {
        let desc = vec![(300e6, 1e4), (200e6, 1e5), (100e6, 1e6)];
        let asc: Vec<_> = desc.iter().rev().copied().collect();
        for s in [120e6, 200e6, 250e6, 300e6] {
            let a = sn_interpolate(&asc, s).unwrap();
            let d = sn_interpolate(&desc, s).unwrap();
            assert!((a - d).abs() / d < 1e-12, "s={s}: {a} vs {d}");
        }
    }

    #[test]
    fn marin_size_factor_shigley_eq_6_20() {
        // 25 mm: 1.24 * 25^-0.107 = 0.879
        assert!((marin_size_factor(0.025) - 1.24 * 25.0_f64.powf(-0.107)).abs() < 1e-12);
        // 200 mm: 1.51 * 200^-0.157 = 0.657
        let kb = marin_size_factor(0.2);
        assert!((kb - 0.657).abs() < 1e-3, "got {kb}");
        // Continuous at 51 mm (within 0.1%).
        let lo = 1.24 * 51.0_f64.powf(-0.107);
        let hi = 1.51 * 51.0_f64.powf(-0.157);
        assert!((lo - hi).abs() / lo < 1e-3);
        // Clamped beyond 254 mm, and never above 1.
        assert_eq!(marin_size_factor(1.0), marin_size_factor(0.254));
        assert_eq!(marin_size_factor(0.0076), 1.0);
    }

    #[test]
    fn stress_ratio_zero_max() {
        assert_eq!(stress_ratio(-100e6, 0.0), f64::NEG_INFINITY);
        assert_eq!(stress_ratio(0.0, 0.0), 1.0);
    }

    #[test]
    fn neuber_rejects_invalid_modulus() {
        assert!(neuber_ramberg_osgood(2.0, 100e6, 0.0, 1000e6, 10.0, 1e-9, 50).is_err());
        assert!(neuber_ramberg_osgood(2.0, 100e6, 200e9, 0.0, 10.0, 1e-9, 50).is_err());
    }
}
