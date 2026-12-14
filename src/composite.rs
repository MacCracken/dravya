//! Composite laminate mechanics: Classical Laminate Theory (CLT),
//! lamina stiffness, ply failure criteria.

use serde::{Deserialize, Serialize};

// ---------------------------------------------------------------------------
// Lamina (single ply) properties and stiffness
// ---------------------------------------------------------------------------

/// Unidirectional lamina mechanical properties.
///
/// Properties are in the material coordinate system (1 = fiber, 2 = transverse).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Lamina {
    /// Longitudinal modulus E1 (Pa).
    pub e1: f64,
    /// Transverse modulus E2 (Pa).
    pub e2: f64,
    /// In-plane shear modulus G12 (Pa).
    pub g12: f64,
    /// Major Poisson's ratio v12.
    pub nu12: f64,
    /// Longitudinal tensile strength (Pa).
    pub xt: f64,
    /// Longitudinal compressive strength (Pa, positive value).
    pub xc: f64,
    /// Transverse tensile strength (Pa).
    pub yt: f64,
    /// Transverse compressive strength (Pa, positive value).
    pub yc: f64,
    /// In-plane shear strength (Pa).
    pub s12: f64,
}

impl Lamina {
    /// Minor Poisson's ratio: v21 = v12 * E2 / E1.
    #[must_use]
    #[inline]
    pub fn nu21(&self) -> f64 {
        if self.e1.abs() < hisab::EPSILON_F64 {
            return 0.0;
        }
        self.nu12 * self.e2 / self.e1
    }

    /// Reduced stiffness matrix Q (3x3) in material coordinates.
    ///
    /// Maps in-plane strain to stress for plane stress conditions:
    /// {σ1, σ2, τ12} = \[Q\] {ε1, ε2, γ12}
    ///
    /// Returns an all-zero matrix (with a `tracing` warning) for negative
    /// moduli or inadmissible Poisson ratios (ν12·ν21 ≥ 1). Zero moduli are
    /// allowed so that fully discounted plies keep their remaining stiffness.
    #[must_use]
    pub fn stiffness_matrix(&self) -> [[f64; 3]; 3] {
        if self.e1 < 0.0 || self.e2 < 0.0 || self.g12 < 0.0 {
            crate::warn_fallback(
                "Lamina::stiffness_matrix",
                "negative modulus; zeros",
                self.e1.min(self.e2).min(self.g12),
            );
            return [[0.0; 3]; 3];
        }
        let nu21 = self.nu21();
        let denom = 1.0 - self.nu12 * nu21;
        if denom.is_nan() || denom <= hisab::EPSILON_F64 {
            crate::warn_fallback(
                "Lamina::stiffness_matrix",
                "inadmissible Poisson ratios (1 - v12*v21); zeros",
                denom,
            );
            return [[0.0; 3]; 3];
        }
        let q11 = self.e1 / denom;
        let q22 = self.e2 / denom;
        let q12 = self.nu12 * self.e2 / denom;
        let q66 = self.g12;

        [[q11, q12, 0.0], [q12, q22, 0.0], [0.0, 0.0, q66]]
    }

    /// Transformed stiffness matrix Q-bar (3x3) for a ply at angle `theta` (radians).
    ///
    /// Rotates the material stiffness into the laminate coordinate system.
    #[must_use]
    pub fn transformed_stiffness(&self, theta: f64) -> [[f64; 3]; 3] {
        let q = self.stiffness_matrix();
        let c = theta.cos();
        let s = theta.sin();
        let c2 = c * c;
        let s2 = s * s;
        let cs = c * s;
        let c4 = c2 * c2;
        let s4 = s2 * s2;

        let q11 = q[0][0];
        let q12 = q[0][1];
        let q22 = q[1][1];
        let q66 = q[2][2];

        let qb11 = q11 * c4 + 2.0 * (q12 + 2.0 * q66) * c2 * s2 + q22 * s4;
        let qb22 = q11 * s4 + 2.0 * (q12 + 2.0 * q66) * c2 * s2 + q22 * c4;
        let qb12 = (q11 + q22 - 4.0 * q66) * c2 * s2 + q12 * (c4 + s4);
        let qb66 = (q11 + q22 - 2.0 * q12 - 2.0 * q66) * c2 * s2 + q66 * (c4 + s4);
        let qb16 = (q11 - q12 - 2.0 * q66) * c2 * cs - (q22 - q12 - 2.0 * q66) * s2 * cs;
        let qb26 = (q11 - q12 - 2.0 * q66) * cs * s2 - (q22 - q12 - 2.0 * q66) * c2 * cs;

        [[qb11, qb12, qb16], [qb12, qb22, qb26], [qb16, qb26, qb66]]
    }

    /// Carbon/epoxy UD lamina: T300/BSL914C as specified for the World-Wide
    /// Failure Exercise (Soden, Hinton & Kaddour, *Compos. Sci. Technol.* 58,
    /// 1998): E1 = 138 GPa, E2 = 11 GPa, G12 = 5.5 GPa, ν12 = 0.28,
    /// Xt = 1500, Xc = 900, Yt = 27, Yc = 200, S12 = 80 MPa.
    #[must_use]
    pub fn carbon_epoxy() -> Self {
        Self {
            e1: 138e9,
            e2: 11e9,
            g12: 5.5e9,
            nu12: 0.28,
            xt: 1500e6,
            xc: 900e6,
            yt: 27e6,
            yc: 200e6,
            s12: 80e6,
        }
    }

    /// Check that the properties describe a physical orthotropic lamina:
    /// all moduli and strengths positive and finite, and ν12² · E2/E1 < 1.
    ///
    /// # Errors
    ///
    /// [`crate::DravyaError::InvalidParameter`] naming the first bad field.
    pub fn validate(&self) -> crate::Result<()> {
        let positive = [
            ("e1", self.e1),
            ("e2", self.e2),
            ("g12", self.g12),
            ("xt", self.xt),
            ("xc", self.xc),
            ("yt", self.yt),
            ("yc", self.yc),
            ("s12", self.s12),
        ];
        for (name, value) in positive {
            if !value.is_finite() || value <= 0.0 {
                return Err(crate::DravyaError::InvalidParameter {
                    name,
                    value,
                    reason: "must be positive and finite",
                });
            }
        }
        let product = self.nu12 * self.nu21();
        if !self.nu12.is_finite() || product >= 1.0 {
            return Err(crate::DravyaError::InvalidParameter {
                name: "nu12",
                value: self.nu12,
                reason: "requires nu12^2 * E2/E1 < 1",
            });
        }
        Ok(())
    }

    /// Typical glass/epoxy UD lamina (E-glass/epoxy class).
    #[must_use]
    pub fn glass_epoxy() -> Self {
        Self {
            e1: 39e9,
            e2: 8.6e9,
            g12: 3.8e9,
            nu12: 0.28,
            xt: 1080e6,
            xc: 620e6,
            yt: 39e6,
            yc: 128e6,
            s12: 89e6,
        }
    }
}

// ---------------------------------------------------------------------------
// Ply definition and laminate layup
// ---------------------------------------------------------------------------

/// A single ply in a laminate.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Ply {
    /// Lamina material properties.
    pub lamina: Lamina,
    /// Ply angle (radians, measured from laminate x-axis).
    pub angle: f64,
    /// Ply thickness (m).
    pub thickness: f64,
}

/// ABD stiffness matrix result from Classical Laminate Theory.
///
/// The 6x6 matrix relates mid-plane forces/moments to strains/curvatures:
/// ```text
/// {N}   [A  B] {ε⁰}
/// {M} = [B  D] {κ}
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct AbdMatrix {
    /// Extensional stiffness (3x3), units: N/m.
    pub a: [[f64; 3]; 3],
    /// Coupling stiffness (3x3), units: N.
    pub b: [[f64; 3]; 3],
    /// Bending stiffness (3x3), units: N*m.
    pub d: [[f64; 3]; 3],
}

/// Compute the ABD stiffness matrix for a symmetric or general laminate.
///
/// `plies` defines the layup from bottom to top. Each ply has material,
/// angle, and thickness. The laminate mid-plane is at z = 0.
#[must_use]
pub fn abd_matrix(plies: &[Ply]) -> AbdMatrix {
    let mut a = [[0.0; 3]; 3];
    let mut b = [[0.0; 3]; 3];
    let mut d = [[0.0; 3]; 3];

    // Compute total thickness and z-coordinates
    let total_thickness: f64 = plies.iter().map(|p| p.thickness).sum();
    let mut z_bot = -total_thickness / 2.0;

    for ply in plies {
        let z_top = z_bot + ply.thickness;
        let qbar = ply.lamina.transformed_stiffness(ply.angle);

        let dz = z_top - z_bot;
        let dz2 = z_top * z_top - z_bot * z_bot;
        let dz3 = z_top * z_top * z_top - z_bot * z_bot * z_bot;

        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += qbar[i][j] * dz;
                b[i][j] += qbar[i][j] * dz2 / 2.0;
                d[i][j] += qbar[i][j] * dz3 / 3.0;
            }
        }

        z_bot = z_top;
    }

    AbdMatrix { a, b, d }
}

/// Invert the ABD matrix to get the abd compliance (lowercase).
///
/// Assembles the full 6x6 ABD, inverts it (stack-allocated Gauss-Jordan with
/// partial pivoting; singular when a pivot falls below 1e-12, as in hisab's
/// LU), and splits back into
/// 3x3 sub-matrices. Returns the inverse such that:
/// ```text
/// {ε⁰}   [a   b] {N}
/// {κ}  = [bᵀ  d] {M}
/// ```
///
/// `b` is the **upper-right** block. The full inverse is symmetric, so its
/// lower-left block is `bᵀ`; `b` itself is generally *not* symmetric for
/// unsymmetric layups, so use `bᵀ·N` (not `b·N`) for curvature from forces.
///
/// Returns `None` if the matrix is singular.
#[must_use]
pub fn abd_inverse(abd: &AbdMatrix) -> Option<AbdMatrix> {
    // Assemble 6x6
    let mut full = [[0.0; 6]; 6];
    for i in 0..3 {
        for j in 0..3 {
            full[i][j] = abd.a[i][j];
            full[i][j + 3] = abd.b[i][j];
            full[i + 3][j] = abd.b[i][j];
            full[i + 3][j + 3] = abd.d[i][j];
        }
    }

    let inv = invert_6x6(full)?;

    let mut a = [[0.0; 3]; 3];
    let mut b = [[0.0; 3]; 3];
    let mut d = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            a[i][j] = inv[i][j];
            b[i][j] = inv[i][j + 3];
            d[i][j] = inv[i + 3][j + 3];
        }
    }
    Some(AbdMatrix { a, b, d })
}

// ---------------------------------------------------------------------------
// Ply failure criteria
// ---------------------------------------------------------------------------

/// Ply stress state in material coordinates (1-2 system).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PlyStress {
    /// Stress in fiber direction (Pa).
    pub sigma1: f64,
    /// Stress transverse to fiber (Pa).
    pub sigma2: f64,
    /// In-plane shear stress (Pa).
    pub tau12: f64,
}

/// Maximum stress failure criterion.
///
/// Checks each stress component against its respective strength.
/// Returns failure index (>= 1.0 means failure).
#[must_use]
#[inline]
pub fn max_stress_failure_index(stress: &PlyStress, lamina: &Lamina) -> f64 {
    if lamina.xt.abs() < hisab::EPSILON_F64
        || lamina.xc.abs() < hisab::EPSILON_F64
        || lamina.yt.abs() < hisab::EPSILON_F64
        || lamina.yc.abs() < hisab::EPSILON_F64
        || lamina.s12.abs() < hisab::EPSILON_F64
    {
        return f64::INFINITY;
    }
    let f1 = if stress.sigma1 >= 0.0 {
        stress.sigma1 / lamina.xt
    } else {
        stress.sigma1.abs() / lamina.xc
    };
    let f2 = if stress.sigma2 >= 0.0 {
        stress.sigma2 / lamina.yt
    } else {
        stress.sigma2.abs() / lamina.yc
    };
    let f12 = stress.tau12.abs() / lamina.s12;

    nan_max(nan_max(f1, f2), f12)
}

/// Tsai-Hill failure criterion.
///
/// Returns failure index F (>= 1.0 means failure):
/// F = (σ1/X)² - σ1σ2/X² + (σ2/Y)² + (τ12/S)²
///
/// Uses tensile or compressive strength based on stress sign.
#[must_use]
#[inline]
pub fn tsai_hill_failure_index(stress: &PlyStress, lamina: &Lamina) -> f64 {
    let x = if stress.sigma1 >= 0.0 {
        lamina.xt
    } else {
        lamina.xc
    };
    let y = if stress.sigma2 >= 0.0 {
        lamina.yt
    } else {
        lamina.yc
    };

    if x.abs() < hisab::EPSILON_F64
        || y.abs() < hisab::EPSILON_F64
        || lamina.s12.abs() < hisab::EPSILON_F64
    {
        return f64::INFINITY;
    }

    let s1 = stress.sigma1;
    let s2 = stress.sigma2;
    let t = stress.tau12;

    (s1 / x).powi(2) - (s1 * s2) / (x * x) + (s2 / y).powi(2) + (t / lamina.s12).powi(2)
}

/// Tsai-Wu failure criterion.
///
/// Returns failure index F (>= 1.0 means failure):
/// F = F1*σ1 + F2*σ2 + F11*σ1² + F22*σ2² + F66*τ12² + 2*F12*σ1*σ2
///
/// Uses the default interaction term F12 = -0.5 * sqrt(F11 * F22).
/// For custom interaction, use [`tsai_wu_failure_index_custom`].
#[must_use]
#[inline]
pub fn tsai_wu_failure_index(stress: &PlyStress, lamina: &Lamina) -> f64 {
    tsai_wu_failure_index_custom(stress, lamina, -0.5)
}

/// Tsai-Wu failure criterion with custom interaction parameter f*.
///
/// F12 = f* * sqrt(F11 * F22). Standard values:
/// - f* = -0.5 (default, most common; generalized von Mises)
/// - f* = 0.0 (no interaction). This is *not* uniformly conservative: it is
///   more critical than −0.5 only when σ1·σ2 > 0.
/// - Must satisfy |f*| < 1 (strictly) for a closed failure envelope.
#[must_use]
pub fn tsai_wu_failure_index_custom(stress: &PlyStress, lamina: &Lamina, f_star: f64) -> f64 {
    if lamina.xt.abs() < hisab::EPSILON_F64
        || lamina.xc.abs() < hisab::EPSILON_F64
        || lamina.yt.abs() < hisab::EPSILON_F64
        || lamina.yc.abs() < hisab::EPSILON_F64
        || lamina.s12.abs() < hisab::EPSILON_F64
    {
        return f64::INFINITY;
    }

    let f1 = 1.0 / lamina.xt - 1.0 / lamina.xc;
    let f2 = 1.0 / lamina.yt - 1.0 / lamina.yc;
    let f11 = 1.0 / (lamina.xt * lamina.xc);
    let f22 = 1.0 / (lamina.yt * lamina.yc);
    let f66 = 1.0 / (lamina.s12 * lamina.s12);
    let f12 = f_star * (f11 * f22).sqrt();

    let s1 = stress.sigma1;
    let s2 = stress.sigma2;
    let t = stress.tau12;

    f1 * s1 + f2 * s2 + f11 * s1 * s1 + f22 * s2 * s2 + f66 * t * t + 2.0 * f12 * s1 * s2
}

/// Transform laminate-coordinate stress to ply material coordinates.
///
/// Given stress in (x, y, xy) laminate frame and ply angle theta,
/// returns stress in (1, 2, 12) material frame.
#[must_use]
pub fn transform_stress_to_material(
    sigma_x: f64,
    sigma_y: f64,
    tau_xy: f64,
    theta: f64,
) -> PlyStress {
    let c = theta.cos();
    let s = theta.sin();
    let c2 = c * c;
    let s2 = s * s;
    let cs = c * s;

    PlyStress {
        sigma1: c2 * sigma_x + s2 * sigma_y + 2.0 * cs * tau_xy,
        sigma2: s2 * sigma_x + c2 * sigma_y - 2.0 * cs * tau_xy,
        tau12: -cs * sigma_x + cs * sigma_y + (c2 - s2) * tau_xy,
    }
}

// ---------------------------------------------------------------------------
// Additional failure criteria
// ---------------------------------------------------------------------------

/// Allowable strain limits for maximum strain criterion.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct StrainAllowables {
    /// Longitudinal tensile strain limit.
    pub eps1t: f64,
    /// Longitudinal compressive strain limit (positive value).
    pub eps1c: f64,
    /// Transverse tensile strain limit.
    pub eps2t: f64,
    /// Transverse compressive strain limit (positive value).
    pub eps2c: f64,
    /// Shear strain limit.
    pub gamma12_max: f64,
}

/// Maximum strain failure criterion.
///
/// Checks each strain component against its respective allowable.
/// Returns failure index (>= 1.0 means failure).
///
/// Strain components (ε1, ε2, γ12) are in material coordinates.
#[must_use]
#[inline]
pub fn max_strain_failure_index(
    eps1: f64,
    eps2: f64,
    gamma12: f64,
    allow: &StrainAllowables,
) -> f64 {
    let f1 = if eps1 >= 0.0 {
        if allow.eps1t.abs() < hisab::EPSILON_F64 {
            f64::INFINITY
        } else {
            eps1 / allow.eps1t
        }
    } else if allow.eps1c.abs() < hisab::EPSILON_F64 {
        f64::INFINITY
    } else {
        eps1.abs() / allow.eps1c
    };
    let f2 = if eps2 >= 0.0 {
        if allow.eps2t.abs() < hisab::EPSILON_F64 {
            f64::INFINITY
        } else {
            eps2 / allow.eps2t
        }
    } else if allow.eps2c.abs() < hisab::EPSILON_F64 {
        f64::INFINITY
    } else {
        eps2.abs() / allow.eps2c
    };
    let f12 = if allow.gamma12_max.abs() < hisab::EPSILON_F64 {
        f64::INFINITY
    } else {
        gamma12.abs() / allow.gamma12_max
    };
    nan_max(nan_max(f1, f2), f12)
}

/// `f64::max` that propagates NaN instead of discarding it, so an invalid
/// stress never reads as "safe".
#[inline]
fn nan_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

/// Hashin 2D failure criterion (Hashin 1980, α = 1).
///
/// Distinguishes four failure modes: fiber tension, fiber compression,
/// matrix tension, matrix compression. Returns per-mode failure indices
/// as `HashinResult`.
///
/// Matrix compression uses the common simplification S_T = Yc/2
/// (transverse shear strength), which reduces Hashin's form to
/// (σ2/Yc)² + (τ12/S12)².
///
/// With α = 1 the fiber-tension mode includes the shear term, so a
/// shear-dominated failure with σ1 > 0 also reports fiber failure. Use
/// [`hashin_failure_with_alpha`] with α = 0 (Hashin-Rotem) to exclude it.
///
/// Any zero strength makes every mode `f64::INFINITY`, as for the other criteria.
#[must_use]
#[inline]
pub fn hashin_failure(stress: &PlyStress, lamina: &Lamina) -> HashinResult {
    hashin_failure_with_alpha(stress, lamina, 1.0)
}

/// Hashin 2D failure criterion with shear-contribution factor α in the
/// fiber-tension mode: (σ1/Xt)² + α (τ12/S12)².
///
/// α = 1 is Hashin (1980); α = 0 is Hashin-Rotem (1973). See [`hashin_failure`].
#[must_use]
#[inline]
pub fn hashin_failure_with_alpha(stress: &PlyStress, lamina: &Lamina, alpha: f64) -> HashinResult {
    if lamina.xt.abs() < hisab::EPSILON_F64
        || lamina.xc.abs() < hisab::EPSILON_F64
        || lamina.yt.abs() < hisab::EPSILON_F64
        || lamina.yc.abs() < hisab::EPSILON_F64
        || lamina.s12.abs() < hisab::EPSILON_F64
    {
        return HashinResult {
            fiber_tension: f64::INFINITY,
            fiber_compression: f64::INFINITY,
            matrix_tension: f64::INFINITY,
            matrix_compression: f64::INFINITY,
        };
    }
    let s1 = stress.sigma1;
    let s2 = stress.sigma2;
    let t12 = stress.tau12;

    // Fiber tension (σ1 > 0): (σ1/Xt)² + α (τ12/S12)²
    let fiber_tension = if s1 > 0.0 {
        (s1 / lamina.xt).powi(2) + alpha * (t12 / lamina.s12).powi(2)
    } else {
        0.0
    };

    // Fiber compression (σ1 < 0): (σ1/Xc)²
    let fiber_compression = if s1 < 0.0 {
        (s1 / lamina.xc).powi(2)
    } else {
        0.0
    };

    // Matrix tension (σ2 >= 0): (σ2/Yt)² + (τ12/S12)²
    let matrix_tension = if s2 >= 0.0 {
        (s2 / lamina.yt).powi(2) + (t12 / lamina.s12).powi(2)
    } else {
        0.0
    };

    // Matrix compression (σ2 < 0): (σ2/(2*S_T))² + [(Yc/(2*S_T))²-1]*(σ2/Yc) + (τ12/S12)²
    // With S_T = Yc/2 the middle term vanishes: (σ2/Yc)² + (τ12/S12)²
    let matrix_compression = if s2 < 0.0 {
        (s2 / lamina.yc).powi(2) + (t12 / lamina.s12).powi(2)
    } else {
        0.0
    };

    HashinResult {
        fiber_tension,
        fiber_compression,
        matrix_tension,
        matrix_compression,
    }
}

/// Result of Hashin failure analysis with per-mode failure indices.
///
/// Each index >= 1.0 indicates failure in that mode.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HashinResult {
    /// Fiber tension failure index.
    pub fiber_tension: f64,
    /// Fiber compression failure index.
    pub fiber_compression: f64,
    /// Matrix tension failure index.
    pub matrix_tension: f64,
    /// Matrix compression failure index.
    pub matrix_compression: f64,
}

impl HashinResult {
    /// Maximum failure index across all modes (NaN if any mode is NaN).
    #[must_use]
    #[inline]
    pub fn max_index(&self) -> f64 {
        nan_max(
            nan_max(self.fiber_tension, self.fiber_compression),
            nan_max(self.matrix_tension, self.matrix_compression),
        )
    }

    /// Larger of the two fiber-mode indices.
    #[must_use]
    #[inline]
    pub fn fiber_index(&self) -> f64 {
        nan_max(self.fiber_tension, self.fiber_compression)
    }

    /// Larger of the two matrix-mode indices.
    #[must_use]
    #[inline]
    pub fn matrix_index(&self) -> f64 {
        nan_max(self.matrix_tension, self.matrix_compression)
    }

    /// Whether any mode has failed.
    #[must_use]
    #[inline]
    pub fn is_failed(&self) -> bool {
        self.max_index() >= 1.0
    }
}

// ---------------------------------------------------------------------------
// Progressive failure analysis
// ---------------------------------------------------------------------------

/// Ply degradation factors for progressive failure.
///
/// When a ply fails, its stiffness is degraded (multiplied by these factors).
#[derive(Debug, Clone, Copy)]
pub struct DegradationFactors {
    /// Factor for E1 after fiber failure (typically 0.0-0.1).
    pub fiber: f64,
    /// Factor for E2, G12 after matrix failure (typically 0.0-0.2).
    pub matrix: f64,
}

impl Default for DegradationFactors {
    fn default() -> Self {
        Self {
            fiber: 0.07,
            matrix: 0.14,
        }
    }
}

/// Ply stresses at the bottom and top face of every ply, in material
/// coordinates, for laminate force resultants `forces` = (Nx, Ny, Nxy) in N/m
/// and moment resultants `moments` = (Mx, My, Mxy) in N.
///
/// Uses the full ABD inverse, so bending-extension coupling (B ≠ 0 for
/// unsymmetric layups) is included: ε(z) = ε⁰ + z·κ with
/// ε⁰ = a·N + b·M and κ = bᵀ·N + d·M.
///
/// Returns `None` if the ABD matrix is singular (e.g. no plies).
#[must_use]
pub fn laminate_ply_stresses(
    plies: &[Ply],
    forces: [f64; 3],
    moments: [f64; 3],
) -> Option<Vec<(PlyStress, PlyStress)>> {
    let faces = laminate_face_stresses(plies, forces, moments)?;
    Some(
        plies
            .iter()
            .zip(faces)
            .map(|(ply, (bot, top))| {
                (
                    transform_stress_to_material(bot[0], bot[1], bot[2], ply.angle),
                    transform_stress_to_material(top[0], top[1], top[2], ply.angle),
                )
            })
            .collect(),
    )
}

/// Laminate-frame stresses (σx, σy, τxy) at the bottom and top of each ply.
fn laminate_face_stresses(
    plies: &[Ply],
    forces: [f64; 3],
    moments: [f64; 3],
) -> Option<Vec<([f64; 3], [f64; 3])>> {
    let abd = abd_matrix(plies);
    let inv = abd_inverse(&abd)?;
    let a_n = mat3_vec3_mul(&inv.a, &forces);
    let b_m = mat3_vec3_mul(&inv.b, &moments);
    let bt_n = mat3t_vec3_mul(&inv.b, &forces);
    let d_m = mat3_vec3_mul(&inv.d, &moments);
    let eps0 = [a_n[0] + b_m[0], a_n[1] + b_m[1], a_n[2] + b_m[2]];
    let kappa = [bt_n[0] + d_m[0], bt_n[1] + d_m[1], bt_n[2] + d_m[2]];

    let total_thickness: f64 = plies.iter().map(|p| p.thickness).sum();
    let mut z_bot = -total_thickness / 2.0;
    let mut out = Vec::with_capacity(plies.len());
    for ply in plies {
        let z_top = z_bot + ply.thickness;
        let qbar = ply.lamina.transformed_stiffness(ply.angle);
        let at = |z: f64| {
            let eps = [
                eps0[0] + z * kappa[0],
                eps0[1] + z * kappa[1],
                eps0[2] + z * kappa[2],
            ];
            mat3_vec3_mul(&qbar, &eps)
        };
        out.push((at(z_bot), at(z_top)));
        z_bot = z_top;
    }
    Some(out)
}

/// Outcome of [`progressive_failure_detailed`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ProgressiveFailureResult {
    /// Plies with degraded properties.
    pub plies: Vec<Ply>,
    /// Number of analysis passes performed.
    pub iterations: usize,
    /// `true` when a pass found no new failure before `max_iterations` was
    /// reached (the damage state is in equilibrium with the load).
    pub converged: bool,
    /// `true` when the laminate can no longer carry the load: every ply has
    /// failed in a fiber mode, or the degraded ABD matrix became singular.
    pub collapsed: bool,
    /// Per-ply fiber-mode failure flags.
    pub fiber_failed: Vec<bool>,
    /// Per-ply matrix-mode failure flags.
    pub matrix_failed: Vec<bool>,
}

/// Perform progressive failure analysis on a laminate under given stress.
///
/// Convenience wrapper around [`progressive_failure_detailed`] that returns
/// only the degraded plies and the number of iterations. Use the detailed form
/// to tell convergence apart from hitting `max_iterations` or collapse.
///
/// `laminate_stress` is (Nx, Ny, Nxy) in N/m.
#[must_use]
pub fn progressive_failure(
    plies: &[Ply],
    laminate_stress: [f64; 3],
    degradation: &DegradationFactors,
    max_iterations: usize,
) -> (Vec<Ply>, usize) {
    let r = progressive_failure_detailed(plies, laminate_stress, degradation, max_iterations);
    (r.plies, r.iterations)
}

/// Progressive (ply-discount) failure analysis with Hashin criteria.
///
/// Each pass recomputes the ABD matrix, finds ply stresses at both faces of
/// every ply (including bending-extension coupling, see
/// [`laminate_ply_stresses`]), and degrades plies whose fiber or matrix mode
/// newly reaches 1.0:
///
/// - fiber failure: E1, E2, G12 × `degradation.fiber`
/// - matrix failure: E2, G12 × `degradation.matrix`
///
/// Every ply is re-checked on every pass, so a ply that first fails in the
/// matrix can later fail in the fiber direction; each mode degrades a ply at
/// most once. The analysis stops when a pass finds no new failure, when the
/// ABD matrix becomes singular, or after `max_iterations` passes.
///
/// `laminate_stress` is (Nx, Ny, Nxy) in N/m; moments are zero.
#[must_use]
pub fn progressive_failure_detailed(
    plies: &[Ply],
    laminate_stress: [f64; 3],
    degradation: &DegradationFactors,
    max_iterations: usize,
) -> ProgressiveFailureResult {
    let n = plies.len();
    let mut current: Vec<Ply> = plies.to_vec();
    let mut fiber_failed = vec![false; n];
    let mut matrix_failed = vec![false; n];

    for iteration in 1..=max_iterations {
        let Some(faces) = laminate_ply_stresses(&current, laminate_stress, [0.0; 3]) else {
            return ProgressiveFailureResult {
                plies: current,
                iterations: iteration,
                converged: false,
                collapsed: true,
                fiber_failed,
                matrix_failed,
            };
        };

        let mut new_failure = false;
        for (i, (ply, (bot, top))) in current.iter_mut().zip(faces).enumerate() {
            let h_bot = hashin_failure(&bot, &ply.lamina);
            let h_top = hashin_failure(&top, &ply.lamina);
            let fiber = nan_max(h_bot.fiber_index(), h_top.fiber_index());
            let matrix = nan_max(h_bot.matrix_index(), h_top.matrix_index());

            if !fiber_failed[i] && fiber >= 1.0 {
                fiber_failed[i] = true;
                new_failure = true;
                ply.lamina.e1 *= degradation.fiber;
                ply.lamina.e2 *= degradation.fiber;
                ply.lamina.g12 *= degradation.fiber;
            }
            if !matrix_failed[i] && matrix >= 1.0 {
                matrix_failed[i] = true;
                new_failure = true;
                ply.lamina.e2 *= degradation.matrix;
                ply.lamina.g12 *= degradation.matrix;
            }
        }

        if !new_failure {
            let collapsed = n > 0 && fiber_failed.iter().all(|&f| f);
            return ProgressiveFailureResult {
                plies: current,
                iterations: iteration,
                converged: true,
                collapsed,
                fiber_failed,
                matrix_failed,
            };
        }
    }

    let collapsed = n > 0 && fiber_failed.iter().all(|&f| f);
    ProgressiveFailureResult {
        plies: current,
        iterations: max_iterations,
        converged: false,
        collapsed,
        fiber_failed,
        matrix_failed,
    }
}

/// Invert a 6x6 matrix by Gauss-Jordan elimination with partial pivoting.
///
/// Stack-only (no allocation). Returns `None` when the largest available
/// pivot is below `hisab::EPSILON_F64` (the same test hisab's LU uses) or
/// not finite.
fn invert_6x6(mut m: [[f64; 6]; 6]) -> Option<[[f64; 6]; 6]> {
    let mut inv = [[0.0; 6]; 6];
    for (i, row) in inv.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for col in 0..6 {
        let (pivot_row, pivot_abs) =
            (col..6)
                .map(|r| (r, m[r][col].abs()))
                .fold(
                    (col, -1.0),
                    |best, cur| if cur.1 > best.1 { cur } else { best },
                );
        if !pivot_abs.is_finite() || pivot_abs < hisab::EPSILON_F64 {
            return None;
        }
        m.swap(col, pivot_row);
        inv.swap(col, pivot_row);
        let p = 1.0 / m[col][col];
        for k in 0..6 {
            m[col][k] *= p;
            inv[col][k] *= p;
        }
        let (m_col, inv_col) = (m[col], inv[col]);
        for r in 0..6 {
            if r == col {
                continue;
            }
            let f = m[r][col];
            if f != 0.0 {
                for k in 0..6 {
                    m[r][k] -= f * m_col[k];
                    inv[r][k] -= f * inv_col[k];
                }
            }
        }
    }
    Some(inv)
}

/// Multiply 3x3 matrix by 3-vector.
fn mat3_vec3_mul(m: &[[f64; 3]; 3], v: &[f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

/// mᵀ · v for a 3x3 matrix.
fn mat3t_vec3_mul(m: &[[f64; 3]; 3], v: &[f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[1][0] * v[1] + m[2][0] * v[2],
        m[0][1] * v[0] + m[1][1] * v[1] + m[2][1] * v[2],
        m[0][2] * v[0] + m[1][2] * v[1] + m[2][2] * v[2],
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn carbon() -> Lamina {
        Lamina::carbon_epoxy()
    }

    // --- Lamina stiffness tests ---

    #[test]
    fn q_matrix_symmetry() {
        let q = carbon().stiffness_matrix();
        assert!((q[0][1] - q[1][0]).abs() < 1.0, "Q should be symmetric");
    }

    #[test]
    fn q_matrix_diagonal_positive() {
        let q = carbon().stiffness_matrix();
        for (i, row) in q.iter().enumerate() {
            assert!(row[i] > 0.0, "Q[{i}][{i}] should be positive");
        }
    }

    #[test]
    fn q11_dominated_by_e1() {
        let l = carbon();
        let q = l.stiffness_matrix();
        // Q11 ≈ E1 for small v12*v21
        assert!(
            (q[0][0] - l.e1).abs() / l.e1 < 0.05,
            "Q11 should be close to E1"
        );
    }

    #[test]
    fn nu21_reciprocity() {
        let l = carbon();
        // v21/E2 = v12/E1 (reciprocity)
        let lhs = l.nu21() / l.e2;
        let rhs = l.nu12 / l.e1;
        assert!(
            (lhs - rhs).abs() < hisab::EPSILON_F64,
            "reciprocity: v21/E2 = v12/E1"
        );
    }

    #[test]
    fn qbar_at_zero_equals_q() {
        let l = carbon();
        let q = l.stiffness_matrix();
        let qbar = l.transformed_stiffness(0.0);
        for i in 0..3 {
            for j in 0..3 {
                assert!(
                    (q[i][j] - qbar[i][j]).abs() < 1.0,
                    "Q-bar at 0° should equal Q at [{i}][{j}]"
                );
            }
        }
    }

    #[test]
    fn qbar_at_90_swaps_axes() {
        let l = carbon();
        let q = l.stiffness_matrix();
        let qbar = l.transformed_stiffness(PI / 2.0);
        // Q-bar_11 at 90° ≈ Q22 (fiber now along y)
        assert!(
            (qbar[0][0] - q[1][1]).abs() < 1e3,
            "Q-bar_11 at 90° should ≈ Q22"
        );
        assert!(
            (qbar[1][1] - q[0][0]).abs() < 1e3,
            "Q-bar_22 at 90° should ≈ Q11"
        );
    }

    #[test]
    fn qbar_symmetric() {
        let qbar = carbon().transformed_stiffness(PI / 4.0);
        for (i, row) in qbar.iter().enumerate() {
            for (j, &val) in row.iter().enumerate() {
                assert!(
                    (val - qbar[j][i]).abs() < 1.0,
                    "Q-bar should be symmetric at [{i}][{j}]"
                );
            }
        }
    }

    #[test]
    fn qbar_45_has_coupling() {
        let qbar = carbon().transformed_stiffness(PI / 4.0);
        // At 45°, Q-bar_16 and Q-bar_26 should be non-zero
        assert!(
            qbar[0][2].abs() > 1e6,
            "Q-bar_16 at 45° should be significant"
        );
    }

    // --- ABD matrix tests ---

    #[test]
    fn abd_symmetric_laminate_zero_b() {
        // Symmetric [0/90]s layup: B should be approximately zero
        let l = carbon();
        let plies = vec![
            Ply {
                lamina: l.clone(),
                angle: 0.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: PI / 2.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: PI / 2.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: 0.0,
                thickness: 0.000125,
            },
        ];
        let abd = abd_matrix(&plies);
        for (i, row) in abd.b.iter().enumerate() {
            for (j, &val) in row.iter().enumerate() {
                assert!(
                    val.abs() < 1e-3,
                    "B[{i}][{j}] should be ~0 for symmetric layup, got {val}"
                );
            }
        }
    }

    #[test]
    fn abd_a_matrix_positive_diagonal() {
        let l = carbon();
        let plies = vec![
            Ply {
                lamina: l.clone(),
                angle: 0.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: PI / 4.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: -PI / 4.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: PI / 2.0,
                thickness: 0.000125,
            },
        ];
        let abd = abd_matrix(&plies);
        for (i, row) in abd.a.iter().enumerate() {
            assert!(row[i] > 0.0, "A[{i}][{i}] should be positive");
        }
    }

    #[test]
    fn abd_d_matrix_positive_diagonal() {
        let l = carbon();
        let plies = vec![
            Ply {
                lamina: l.clone(),
                angle: 0.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: PI / 2.0,
                thickness: 0.000125,
            },
        ];
        let abd = abd_matrix(&plies);
        for (i, row) in abd.d.iter().enumerate() {
            assert!(row[i] > 0.0, "D[{i}][{i}] should be positive");
        }
    }

    #[test]
    fn abd_single_ply() {
        let l = carbon();
        let plies = vec![Ply {
            lamina: l.clone(),
            angle: 0.0,
            thickness: 0.001,
        }];
        let abd = abd_matrix(&plies);
        let q = l.stiffness_matrix();
        // A = Q * t for single ply
        assert!(
            (abd.a[0][0] - q[0][0] * 0.001).abs() < 1e3,
            "A11 should equal Q11*t for single ply"
        );
    }

    #[test]
    fn abd_thicker_laminate_stiffer() {
        let l = carbon();
        let thin = vec![Ply {
            lamina: l.clone(),
            angle: 0.0,
            thickness: 0.001,
        }];
        let thick = vec![Ply {
            lamina: l.clone(),
            angle: 0.0,
            thickness: 0.002,
        }];
        let abd_thin = abd_matrix(&thin);
        let abd_thick = abd_matrix(&thick);
        assert!(abd_thick.a[0][0] > abd_thin.a[0][0]);
    }

    // --- Failure criteria tests ---

    #[test]
    fn max_stress_no_failure() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 100e6,
            sigma2: 10e6,
            tau12: 5e6,
        };
        let fi = max_stress_failure_index(&s, &l);
        assert!(fi < 1.0, "should not fail at low stress, got {fi}");
    }

    #[test]
    fn max_stress_fiber_failure() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 2000e6,
            sigma2: 0.0,
            tau12: 0.0,
        };
        let fi = max_stress_failure_index(&s, &l);
        assert!(fi >= 1.0, "should fail in fiber tension");
    }

    #[test]
    fn max_stress_matrix_failure() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 0.0,
            sigma2: 100e6,
            tau12: 0.0,
        };
        let fi = max_stress_failure_index(&s, &l);
        assert!(fi >= 1.0, "should fail in matrix tension (Yt=50 MPa)");
    }

    #[test]
    fn tsai_hill_no_failure() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 100e6,
            sigma2: 10e6,
            tau12: 5e6,
        };
        let fi = tsai_hill_failure_index(&s, &l);
        assert!(fi < 1.0, "should not fail, got {fi}");
    }

    #[test]
    fn tsai_hill_fiber_failure() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 1600e6,
            sigma2: 0.0,
            tau12: 0.0,
        };
        let fi = tsai_hill_failure_index(&s, &l);
        assert!(fi >= 1.0, "should fail in fiber direction");
    }

    #[test]
    fn tsai_wu_no_failure() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 100e6,
            sigma2: 10e6,
            tau12: 5e6,
        };
        let fi = tsai_wu_failure_index(&s, &l);
        assert!(fi < 1.0, "should not fail, got {fi}");
    }

    #[test]
    fn tsai_wu_failure() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 1600e6,
            sigma2: 0.0,
            tau12: 0.0,
        };
        let fi = tsai_wu_failure_index(&s, &l);
        assert!(fi >= 1.0, "should fail");
    }

    #[test]
    fn tsai_wu_accounts_for_sign() {
        let l = carbon();
        // Compressive strength is higher than tensile for transverse
        let tension = PlyStress {
            sigma1: 0.0,
            sigma2: 40e6,
            tau12: 0.0,
        };
        let compression = PlyStress {
            sigma1: 0.0,
            sigma2: -40e6,
            tau12: 0.0,
        };
        let fi_t = tsai_wu_failure_index(&tension, &l);
        let fi_c = tsai_wu_failure_index(&compression, &l);
        assert!(
            fi_t > fi_c,
            "tension should be closer to failure than compression (Yt < Yc)"
        );
    }

    // --- Stress transformation tests ---

    #[test]
    fn transform_zero_angle_identity() {
        let ps = transform_stress_to_material(100e6, 50e6, 20e6, 0.0);
        assert!((ps.sigma1 - 100e6).abs() < 1.0);
        assert!((ps.sigma2 - 50e6).abs() < 1.0);
        assert!((ps.tau12 - 20e6).abs() < 1.0);
    }

    #[test]
    fn transform_90_swaps() {
        let ps = transform_stress_to_material(100e6, 50e6, 0.0, PI / 2.0);
        assert!((ps.sigma1 - 50e6).abs() < 1e3, "σ1 at 90° should be σy");
        assert!((ps.sigma2 - 100e6).abs() < 1e3, "σ2 at 90° should be σx");
    }

    #[test]
    fn transform_preserves_invariant() {
        // σ1 + σ2 = σx + σy (first invariant of 2D stress)
        let ps = transform_stress_to_material(100e6, 50e6, 30e6, PI / 6.0);
        let sum_material = ps.sigma1 + ps.sigma2;
        let sum_laminate = 100e6 + 50e6;
        assert!(
            (sum_material - sum_laminate).abs() < 1e3,
            "stress invariant should be preserved"
        );
    }

    #[test]
    fn glass_epoxy_preset() {
        let g = Lamina::glass_epoxy();
        assert!(g.e1 > g.e2);
        assert!(g.xt > 0.0);
        assert!(g.s12 > 0.0);
    }

    // --- ABD inverse test ---

    #[test]
    fn abd_inverse_roundtrip() {
        let l = carbon();
        let plies = vec![
            Ply {
                lamina: l.clone(),
                angle: 0.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: PI / 2.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: PI / 2.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: 0.0,
                thickness: 0.000125,
            },
        ];
        let abd = abd_matrix(&plies);
        let inv = abd_inverse(&abd).expect("should be invertible");
        // A * a should approximate identity (for symmetric laminate, B≈0)
        for (i, a_row) in abd.a.iter().enumerate() {
            for j in 0..3 {
                let product: f64 = a_row
                    .iter()
                    .zip(inv.a.iter())
                    .map(|(a_ik, inv_row)| a_ik * inv_row[j])
                    .sum();
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (product - expected).abs() < 0.01,
                    "A*a_inv should be identity at [{i}][{j}], got {product}"
                );
            }
        }
    }

    // --- Max strain failure test ---

    #[test]
    fn max_strain_no_failure() {
        let allow = StrainAllowables {
            eps1t: 0.01,
            eps1c: 0.008,
            eps2t: 0.005,
            eps2c: 0.02,
            gamma12_max: 0.02,
        };
        let fi = max_strain_failure_index(0.001, 0.0005, 0.001, &allow);
        assert!(fi < 1.0, "should not fail at low strain, got {fi}");
    }

    #[test]
    fn max_strain_fiber_failure() {
        let allow = StrainAllowables {
            eps1t: 0.01,
            eps1c: 0.008,
            eps2t: 0.005,
            eps2c: 0.02,
            gamma12_max: 0.02,
        };
        let fi = max_strain_failure_index(0.02, 0.0, 0.0, &allow);
        assert!(fi >= 1.0, "should fail in fiber tension");
    }

    // --- Hashin failure tests ---

    #[test]
    fn hashin_no_failure() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 100e6,
            sigma2: 10e6,
            tau12: 5e6,
        };
        let h = hashin_failure(&s, &l);
        assert!(!h.is_failed(), "should not fail at low stress");
    }

    #[test]
    fn hashin_fiber_tension() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 2000e6,
            sigma2: 0.0,
            tau12: 0.0,
        };
        let h = hashin_failure(&s, &l);
        assert!(h.fiber_tension >= 1.0, "should fail in fiber tension");
        assert!(
            h.fiber_compression < hisab::EPSILON_F64,
            "no compression failure"
        );
    }

    #[test]
    fn hashin_matrix_tension() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 0.0,
            sigma2: 100e6,
            tau12: 0.0,
        };
        let h = hashin_failure(&s, &l);
        assert!(
            h.matrix_tension >= 1.0,
            "should fail in matrix tension (Yt=50 MPa)"
        );
    }

    #[test]
    fn hashin_fiber_compression() {
        let l = carbon();
        let s = PlyStress {
            sigma1: -1500e6,
            sigma2: 0.0,
            tau12: 0.0,
        };
        let h = hashin_failure(&s, &l);
        assert!(
            h.fiber_compression >= 1.0,
            "should fail in fiber compression (Xc=1200 MPa)"
        );
    }

    #[test]
    fn hashin_distinguishes_modes() {
        let l = carbon();
        // Pure transverse tension — should fail matrix, not fiber
        let s = PlyStress {
            sigma1: 0.0,
            sigma2: 100e6,
            tau12: 0.0,
        };
        let h = hashin_failure(&s, &l);
        assert!(h.matrix_tension > h.fiber_tension);
        assert!(h.matrix_tension > h.fiber_compression);
    }

    // --- Progressive failure test ---

    #[test]
    fn progressive_failure_low_load_no_damage() {
        let l = carbon();
        let plies = vec![
            Ply {
                lamina: l.clone(),
                angle: 0.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: PI / 2.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: PI / 2.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: 0.0,
                thickness: 0.000125,
            },
        ];
        let deg = DegradationFactors::default();
        let (result, iters) = progressive_failure(&plies, [1000.0, 500.0, 0.0], &deg, 10);
        // Low load should produce no failures
        assert_eq!(iters, 1, "should converge in 1 iteration (no failures)");
        // E1 should be unchanged
        assert!(
            (result[0].lamina.e1 - l.e1).abs() < 1.0,
            "no degradation expected"
        );
    }

    #[test]
    fn progressive_failure_high_load_degrades() {
        let l = carbon();
        let plies = vec![
            Ply {
                lamina: l.clone(),
                angle: PI / 2.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: 0.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: 0.0,
                thickness: 0.000125,
            },
            Ply {
                lamina: l.clone(),
                angle: PI / 2.0,
                thickness: 0.000125,
            },
        ];
        let deg = DegradationFactors::default();
        // High Nx load — 90° plies should fail in matrix (transverse to their fiber)
        let (result, _) = progressive_failure(&plies, [500_000.0, 0.0, 0.0], &deg, 10);
        // 90° plies (index 0, 3) should have degraded E2
        assert!(
            result[0].lamina.e2 < l.e2,
            "90° ply should have degraded E2"
        );
    }

    // --- Tsai-Wu custom f* test ---

    #[test]
    fn tsai_wu_custom_f_star_zero_more_conservative() {
        let l = carbon();
        let s = PlyStress {
            sigma1: 500e6,
            sigma2: 20e6,
            tau12: 30e6,
        };
        let fi_default = tsai_wu_failure_index(&s, &l);
        let fi_zero = tsai_wu_failure_index_custom(&s, &l, 0.0);
        // f*=0 is more conservative than f*=-0.5 under biaxial tension
        assert!(
            (fi_default - fi_zero).abs() > hisab::EPSILON_F64,
            "different f* should give different results"
        );
    }

    // --- 1.2.1 audit regressions ---

    fn ply(angle: f64) -> Ply {
        Ply {
            lamina: Lamina::carbon_epoxy(),
            angle,
            thickness: 0.000125,
        }
    }

    /// ∫σ dz and ∫σ·z dz over the laminate, exact for stress linear in each ply.
    fn resultants(plies: &[Ply], faces: &[([f64; 3], [f64; 3])]) -> ([f64; 3], [f64; 3]) {
        let total: f64 = plies.iter().map(|p| p.thickness).sum();
        let mut z_b = -total / 2.0;
        let (mut n, mut m) = ([0.0; 3], [0.0; 3]);
        for (p, (bot, top)) in plies.iter().zip(faces) {
            let z_t = z_b + p.thickness;
            let t = p.thickness;
            for k in 0..3 {
                n[k] += (bot[k] + top[k]) / 2.0 * t;
                m[k] += t / 6.0 * (bot[k] * (2.0 * z_b + z_t) + top[k] * (z_b + 2.0 * z_t));
            }
            z_b = z_t;
        }
        (n, m)
    }

    #[test]
    fn unsymmetric_ply_stresses_satisfy_equilibrium() {
        // [0/90] is unsymmetric (B != 0): Nx alone also bends the laminate.
        let plies = vec![ply(0.0), ply(PI / 2.0)];
        let forces = [1e5, 0.0, 0.0];
        let faces = laminate_face_stresses(&plies, forces, [0.0; 3]).unwrap();
        let (n, m) = resultants(&plies, &faces);
        assert!((n[0] - 1e5).abs() / 1e5 < 1e-9, "Nx = {}", n[0]);
        assert!(n[1].abs() < 1e-4 && n[2].abs() < 1e-4, "{n:?}");
        for mk in m {
            assert!(mk.abs() < 1e-6, "moment must vanish, got {m:?}");
        }
        // Curvature makes the faces of a ply differ.
        let (bot, top) = faces[0];
        assert!((bot[0] - top[0]).abs() > 1e6);
    }

    #[test]
    fn unsymmetric_with_moments_satisfies_equilibrium() {
        let plies = vec![ply(0.0), ply(PI / 4.0), ply(PI / 2.0)];
        let forces = [2e4, -1e4, 5e3];
        let moments = [3.0, -1.0, 0.5];
        let faces = laminate_face_stresses(&plies, forces, moments).unwrap();
        let (n, m) = resultants(&plies, &faces);
        for k in 0..3 {
            assert!(
                (n[k] - forces[k]).abs() < 1e-6 * 2e4,
                "N{k}: {} vs {}",
                n[k],
                forces[k]
            );
            assert!(
                (m[k] - moments[k]).abs() < 1e-9 * 1e3,
                "M{k}: {} vs {}",
                m[k],
                moments[k]
            );
        }
    }

    #[test]
    fn symmetric_laminate_faces_equal() {
        let plies = vec![ply(0.0), ply(PI / 2.0), ply(PI / 2.0), ply(0.0)];
        let stresses = laminate_ply_stresses(&plies, [1e5, 2e4, 0.0], [0.0; 3]).unwrap();
        for (bot, top) in stresses {
            assert!((bot.sigma1 - top.sigma1).abs() < 1e-3 * bot.sigma1.abs().max(1.0));
            assert!((bot.sigma2 - top.sigma2).abs() < 1e-3 * bot.sigma2.abs().max(1.0));
        }
        assert!(laminate_ply_stresses(&[], [1e5, 0.0, 0.0], [0.0; 3]).is_none());
    }

    #[test]
    fn progressive_failure_detects_fiber_after_matrix() {
        // [0/90]s under equal biaxial load: every ply cracks in the matrix
        // first; after load redistribution the fibers fail as well.
        let plies = vec![ply(0.0), ply(PI / 2.0), ply(PI / 2.0), ply(0.0)];
        let r = progressive_failure_detailed(
            &plies,
            [400e3, 400e3, 0.0],
            &DegradationFactors::default(),
            20,
        );
        assert!(r.converged);
        assert!(r.matrix_failed.iter().all(|&f| f), "{:?}", r.matrix_failed);
        assert!(r.fiber_failed.iter().all(|&f| f), "{:?}", r.fiber_failed);
        assert!(r.collapsed);
        for p in &r.plies {
            assert!(
                p.lamina.e1 < 0.1 * 138e9,
                "fiber stiffness must be discounted"
            );
        }
    }

    #[test]
    fn progressive_failure_reports_non_convergence() {
        let plies = vec![ply(0.0), ply(PI / 2.0), ply(PI / 2.0), ply(0.0)];
        let r = progressive_failure_detailed(
            &plies,
            [400e3, 400e3, 0.0],
            &DegradationFactors::default(),
            1,
        );
        assert_eq!(r.iterations, 1);
        assert!(!r.converged, "one pass with new damage has not converged");
        let low = progressive_failure_detailed(
            &plies,
            [1e3, 0.0, 0.0],
            &DegradationFactors::default(),
            1,
        );
        assert!(low.converged && !low.collapsed);
        assert!(
            low.fiber_failed
                .iter()
                .chain(&low.matrix_failed)
                .all(|&f| !f)
        );
    }

    #[test]
    fn hashin_zero_strength_is_failure_not_nan() {
        let mut l = Lamina::carbon_epoxy();
        l.s12 = 0.0;
        let h = hashin_failure(
            &PlyStress {
                sigma1: 2000e6,
                sigma2: 0.0,
                tau12: 0.0,
            },
            &l,
        );
        assert_eq!(h.fiber_tension, f64::INFINITY);
        assert!(h.is_failed());
    }

    #[test]
    fn hashin_pure_shear_is_not_fiber_failure() {
        let l = Lamina::carbon_epoxy();
        let ps = PlyStress {
            sigma1: 0.0,
            sigma2: 0.0,
            tau12: l.s12,
        };
        let h = hashin_failure(&ps, &l);
        assert_eq!(h.fiber_tension, 0.0);
        assert!((h.matrix_tension - 1.0).abs() < 1e-12);
        // Hashin-Rotem excludes shear from fiber tension even with σ1 > 0.
        let ps = PlyStress {
            sigma1: 100e6,
            sigma2: 0.0,
            tau12: l.s12,
        };
        let rotem = hashin_failure_with_alpha(&ps, &l, 0.0);
        let h80 = hashin_failure(&ps, &l);
        assert!((rotem.fiber_tension - (100e6 / l.xt).powi(2)).abs() < 1e-12);
        assert!(h80.fiber_tension > 1.0);
    }

    #[test]
    fn failure_indices_propagate_nan() {
        let l = Lamina::carbon_epoxy();
        let ps = PlyStress {
            sigma1: f64::NAN,
            sigma2: 1e6,
            tau12: 1e6,
        };
        assert!(max_stress_failure_index(&ps, &l).is_nan());
        let h = HashinResult {
            fiber_tension: f64::NAN,
            fiber_compression: 0.0,
            matrix_tension: 0.5,
            matrix_compression: 0.0,
        };
        assert!(h.max_index().is_nan());
    }

    #[test]
    fn lamina_validate_and_inadmissible_stiffness() {
        assert!(Lamina::carbon_epoxy().validate().is_ok());
        assert!(Lamina::glass_epoxy().validate().is_ok());
        let mut bad = Lamina::carbon_epoxy();
        bad.e1 = 1e9;
        bad.e2 = 10e9;
        bad.nu12 = 0.5; // nu12^2 * E2/E1 = 2.5
        assert!(bad.validate().is_err());
        assert!(bad.stiffness_matrix().iter().flatten().all(|&x| x == 0.0));
        let mut neg = Lamina::carbon_epoxy();
        neg.yt = -1.0;
        assert!(neg.validate().is_err());
        // A fully matrix-discounted ply keeps its fiber stiffness.
        let mut cracked = Lamina::carbon_epoxy();
        cracked.e2 = 0.0;
        cracked.g12 = 0.0;
        let q = cracked.stiffness_matrix();
        assert!((q[0][0] - 138e9).abs() < 1.0);
    }

    #[test]
    fn carbon_epoxy_matches_wwfe_t300_914c() {
        let l = Lamina::carbon_epoxy();
        assert_eq!(
            (l.xt, l.xc, l.yt, l.yc, l.s12),
            (1500e6, 900e6, 27e6, 200e6, 80e6)
        );
    }
}
