//! Soorat integration — visualization data structures for material science analysis.
//!
//! Provides structured types that soorat can render: stress/strain field heatmaps,
//! deformed geometry, fracture surfaces, and fatigue damage maps.

use serde::{Deserialize, Serialize};

// ── Stress/strain field visualization ──────────────────────────────────────

/// A 2D scalar field of stress or strain values for heatmap rendering.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StressFieldVisualization {
    /// Scalar values at grid points (von Mises stress, principal stress, etc.).
    /// Flattened row-major: `values[y * nx + x]`.
    pub values: Vec<f64>,
    /// Grid dimensions (nx, ny).
    pub dimensions: [usize; 2],
    /// World-space origin `[x, y]` in metres.
    pub origin: [f64; 2],
    /// Grid spacing in metres.
    pub spacing: f64,
    /// Field name (e.g. "von_mises", "sigma_xx", "epsilon_eq").
    pub field_name: String,
    /// Minimum value in the field.
    pub min_value: f64,
    /// Maximum value in the field.
    pub max_value: f64,
    /// Unit label (e.g. "Pa", "MPa", "dimensionless").
    pub unit: String,
}

impl StressFieldVisualization {
    /// Create from a flat array of scalar values.
    ///
    /// `min_value`/`max_value` are taken over the finite values only (0.0 when
    /// there are none). This constructor does not validate its input: a length
    /// other than `nx * ny` is logged as a warning. Prefer
    /// [`StressFieldVisualization::try_from_values`], which rejects it.
    #[must_use]
    pub fn from_values(
        values: Vec<f64>,
        dimensions: [usize; 2],
        origin: [f64; 2],
        spacing: f64,
        field_name: &str,
        unit: &str,
    ) -> Self {
        if Some(values.len()) != dimensions[0].checked_mul(dimensions[1]) {
            tracing::warn!(
                "StressFieldVisualization::from_values: {} values for dimensions {dimensions:?}",
                values.len()
            );
        }
        let (min_value, max_value) = finite_min_max(&values);
        Self {
            values,
            dimensions,
            origin,
            spacing,
            field_name: field_name.to_string(),
            min_value,
            max_value,
            unit: unit.to_string(),
        }
    }

    /// Validated constructor: requires `values.len() == nx * ny`, every value
    /// finite (non-finite values do not survive a JSON round trip), and a
    /// positive, finite spacing.
    ///
    /// # Errors
    ///
    /// [`crate::DravyaError::InvalidParameter`] describing the first problem.
    pub fn try_from_values(
        values: Vec<f64>,
        dimensions: [usize; 2],
        origin: [f64; 2],
        spacing: f64,
        field_name: &str,
        unit: &str,
    ) -> crate::Result<Self> {
        check_grid(values.len(), dimensions)?;
        check_all_finite("values", &values)?;
        check_spacing(spacing)?;
        Ok(Self::from_values(
            values, dimensions, origin, spacing, field_name, unit,
        ))
    }
}

/// Min and max over the finite entries; (0.0, 0.0) if there are none.
fn finite_min_max(values: &[f64]) -> (f64, f64) {
    let mut it = values.iter().copied().filter(|v| v.is_finite());
    match it.next() {
        None => (0.0, 0.0),
        Some(first) => it.fold((first, first), |(lo, hi), v| (lo.min(v), hi.max(v))),
    }
}

fn check_grid(len: usize, dimensions: [usize; 2]) -> crate::Result<()> {
    if Some(len) == dimensions[0].checked_mul(dimensions[1]) {
        Ok(())
    } else {
        Err(crate::DravyaError::InvalidParameter {
            name: "values",
            value: len as f64,
            reason: "length must equal dimensions[0] * dimensions[1]",
        })
    }
}

fn check_all_finite(name: &'static str, values: &[f64]) -> crate::Result<()> {
    match values.iter().find(|v| !v.is_finite()) {
        None => Ok(()),
        Some(&value) => Err(crate::DravyaError::InvalidParameter {
            name,
            value,
            reason: "all values must be finite",
        }),
    }
}

fn check_spacing(spacing: f64) -> crate::Result<()> {
    if spacing.is_finite() && spacing > 0.0 {
        Ok(())
    } else {
        Err(crate::DravyaError::InvalidParameter {
            name: "spacing",
            value: spacing,
            reason: "must be positive and finite",
        })
    }
}

// ── Deformed geometry ──────────────────────────────────────────────────────

/// Displacement field for deformed shape rendering.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DeformationVisualization {
    /// Original node positions `[x, y, z]`.
    pub positions: Vec<[f64; 3]>,
    /// Displacement at each node `[dx, dy, dz]` in metres.
    pub displacements: Vec<[f64; 3]>,
    /// Displacement magnitude at each node (for color mapping).
    pub magnitudes: Vec<f64>,
    /// Maximum displacement magnitude.
    pub max_displacement: f64,
    /// Scale factor applied to displacements for visualization (typically > 1).
    pub display_scale: f64,
}

impl DeformationVisualization {
    /// Create from positions and displacements.
    ///
    /// `max_displacement` is taken over finite magnitudes only. This
    /// constructor does not validate its input: mismatched lengths are logged
    /// as a warning. Prefer [`DeformationVisualization::try_new`].
    #[must_use]
    pub fn new(positions: Vec<[f64; 3]>, displacements: Vec<[f64; 3]>, display_scale: f64) -> Self {
        if positions.len() != displacements.len() {
            tracing::warn!(
                "DeformationVisualization::new: {} positions vs {} displacements",
                positions.len(),
                displacements.len()
            );
        }
        let magnitudes: Vec<f64> = displacements
            .iter()
            .map(|d| (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt())
            .collect();
        let max_displacement = finite_min_max(&magnitudes).1.max(0.0);
        Self {
            positions,
            displacements,
            magnitudes,
            max_displacement,
            display_scale,
        }
    }

    /// Validated constructor: requires equal numbers of positions and
    /// displacements, all coordinates finite, and a finite display scale.
    ///
    /// # Errors
    ///
    /// [`crate::DravyaError::InvalidParameter`] describing the first problem.
    pub fn try_new(
        positions: Vec<[f64; 3]>,
        displacements: Vec<[f64; 3]>,
        display_scale: f64,
    ) -> crate::Result<Self> {
        if positions.len() != displacements.len() {
            return Err(crate::DravyaError::InvalidParameter {
                name: "displacements",
                value: displacements.len() as f64,
                reason: "must have one displacement per position",
            });
        }
        check_all_finite("positions", positions.as_flattened())?;
        check_all_finite("displacements", displacements.as_flattened())?;
        if !display_scale.is_finite() {
            return Err(crate::DravyaError::InvalidParameter {
                name: "display_scale",
                value: display_scale,
                reason: "must be finite",
            });
        }
        Ok(Self::new(positions, displacements, display_scale))
    }

    /// Get the deformed position of node `i` (with display scaling).
    #[must_use]
    pub fn deformed_position(&self, i: usize) -> Option<[f64; 3]> {
        let pos = self.positions.get(i)?;
        let disp = self.displacements.get(i)?;
        Some([
            pos[0] + disp[0] * self.display_scale,
            pos[1] + disp[1] * self.display_scale,
            pos[2] + disp[2] * self.display_scale,
        ])
    }
}

// ── Fracture surface ───────────────────────────────────────────────────────

/// Crack path data for line/surface rendering.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FractureVisualization {
    /// Crack tip positions over time `[x, y]`.
    pub crack_path: Vec<[f64; 2]>,
    /// Stress intensity factor at each point (for color mapping).
    pub stress_intensity: Vec<f64>,
    /// Critical SIF (K_Ic) for reference.
    pub k_ic: f64,
    /// Current crack length (m).
    pub crack_length: f64,
}

// ── Fatigue damage map ─────────────────────────────────────────────────────

/// Fatigue damage fraction (0–1) at grid points for color-coded surface rendering.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FatigueDamageMap {
    /// Damage fraction at each point (0 = undamaged, 1 = failed).
    /// Flattened row-major: `damage[y * nx + x]`.
    pub damage: Vec<f64>,
    /// Grid dimensions (nx, ny).
    pub dimensions: [usize; 2],
    /// Grid spacing in metres.
    pub spacing: f64,
    /// Number of cycles applied.
    pub cycles: u64,
    /// Maximum damage value in the field.
    pub max_damage: f64,
}

impl FatigueDamageMap {
    /// Create from a flat array of damage values.
    ///
    /// `max_damage` is taken over finite values only. This constructor does not
    /// validate its input: a length other than `nx * ny` is logged as a
    /// warning. Prefer [`FatigueDamageMap::try_from_values`].
    #[must_use]
    pub fn from_values(
        damage: Vec<f64>,
        dimensions: [usize; 2],
        spacing: f64,
        cycles: u64,
    ) -> Self {
        if Some(damage.len()) != dimensions[0].checked_mul(dimensions[1]) {
            tracing::warn!(
                "FatigueDamageMap::from_values: {} values for dimensions {dimensions:?}",
                damage.len()
            );
        }
        let max_damage = finite_min_max(&damage).1.max(0.0);
        Self {
            damage,
            dimensions,
            spacing,
            cycles,
            max_damage,
        }
    }

    /// Validated constructor: requires `damage.len() == nx * ny`, every value
    /// finite and non-negative, and a positive, finite spacing.
    ///
    /// # Errors
    ///
    /// [`crate::DravyaError::InvalidParameter`] describing the first problem.
    pub fn try_from_values(
        damage: Vec<f64>,
        dimensions: [usize; 2],
        spacing: f64,
        cycles: u64,
    ) -> crate::Result<Self> {
        check_grid(damage.len(), dimensions)?;
        check_all_finite("damage", &damage)?;
        if let Some(&value) = damage.iter().find(|&&d| d < 0.0) {
            return Err(crate::DravyaError::InvalidParameter {
                name: "damage",
                value,
                reason: "damage must be non-negative",
            });
        }
        check_spacing(spacing)?;
        Ok(Self::from_values(damage, dimensions, spacing, cycles))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stress_field_basic() {
        let values = vec![100.0, 200.0, 150.0, 300.0];
        let field = StressFieldVisualization::from_values(
            values,
            [2, 2],
            [0.0, 0.0],
            1.0,
            "von_mises",
            "Pa",
        );
        assert_eq!(field.dimensions, [2, 2]);
        assert!((field.min_value - 100.0).abs() < 0.01);
        assert!((field.max_value - 300.0).abs() < 0.01);
    }

    #[test]
    fn deformation_basic() {
        let positions = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let displacements = vec![[0.0, 0.001, 0.0], [0.0, 0.002, 0.0]];
        let viz = DeformationVisualization::new(positions, displacements, 100.0);
        assert_eq!(viz.magnitudes.len(), 2);
        assert!((viz.max_displacement - 0.002).abs() < 1e-6);

        let def = viz.deformed_position(0).unwrap();
        assert!((def[1] - 0.1).abs() < 1e-6); // 0.001 × 100
    }

    #[test]
    fn deformation_out_of_bounds() {
        let viz = DeformationVisualization::new(vec![], vec![], 1.0);
        assert!(viz.deformed_position(0).is_none());
    }

    #[test]
    fn fracture_serializes() {
        let frac = FractureVisualization {
            crack_path: vec![[0.0, 0.0], [0.01, 0.0], [0.02, 0.001]],
            stress_intensity: vec![10e6, 15e6, 20e6],
            k_ic: 30e6,
            crack_length: 0.02,
        };
        let json = serde_json::to_string(&frac);
        assert!(json.is_ok());
    }

    #[test]
    fn fatigue_map_basic() {
        let damage = vec![0.0, 0.1, 0.5, 0.9];
        let map = FatigueDamageMap::from_values(damage, [2, 2], 0.01, 100_000);
        assert_eq!(map.cycles, 100_000);
        assert!((map.max_damage - 0.9).abs() < 0.01);
    }

    #[test]
    fn fatigue_map_undamaged() {
        let map = FatigueDamageMap::from_values(vec![0.0; 4], [2, 2], 1.0, 0);
        assert_eq!(map.max_damage, 0.0);
    }

    #[test]
    fn stress_field_serializes() {
        let field = StressFieldVisualization::from_values(
            vec![1.0, 2.0],
            [2, 1],
            [0.0, 0.0],
            0.5,
            "sigma_xx",
            "MPa",
        );
        let json = serde_json::to_string(&field);
        assert!(json.is_ok());
    }

    // ── 1.2.1 audit regressions ───────────────────────────────────────

    #[test]
    fn stress_field_min_max_ignore_non_finite() {
        let v = StressFieldVisualization::from_values(
            vec![f64::NAN, 3.0, f64::INFINITY, -2.0],
            [2, 2],
            [0.0, 0.0],
            0.1,
            "von_mises",
            "Pa",
        );
        assert_eq!((v.min_value, v.max_value), (-2.0, 3.0));
        let empty = StressFieldVisualization::from_values(vec![], [0, 0], [0.0; 2], 0.1, "x", "Pa");
        assert_eq!((empty.min_value, empty.max_value), (0.0, 0.0));
    }

    #[test]
    fn try_constructors_validate() {
        assert!(
            StressFieldVisualization::try_from_values(
                vec![1.0; 2],
                [5, 5],
                [0.0; 2],
                0.1,
                "f",
                "Pa"
            )
            .is_err()
        );
        assert!(
            StressFieldVisualization::try_from_values(
                vec![1.0, f64::INFINITY],
                [2, 1],
                [0.0; 2],
                0.1,
                "f",
                "Pa"
            )
            .is_err()
        );
        assert!(
            StressFieldVisualization::try_from_values(
                vec![1.0; 4],
                [2, 2],
                [0.0; 2],
                0.0,
                "f",
                "Pa"
            )
            .is_err()
        );
        let ok = StressFieldVisualization::try_from_values(
            vec![1.0; 4],
            [2, 2],
            [0.0; 2],
            0.1,
            "f",
            "Pa",
        )
        .unwrap();
        let json = serde_json::to_string(&ok).unwrap();
        let back: StressFieldVisualization = serde_json::from_str(&json).unwrap();
        assert_eq!(ok, back);

        assert!(DeformationVisualization::try_new(vec![[0.0; 3]; 2], vec![[0.0; 3]], 1.0).is_err());
        assert!(
            DeformationVisualization::try_new(vec![[0.0; 3]], vec![[f64::NAN, 0.0, 0.0]], 1.0)
                .is_err()
        );
        assert!(DeformationVisualization::try_new(vec![[0.0; 3]], vec![[1.0; 3]], 10.0).is_ok());

        assert!(FatigueDamageMap::try_from_values(vec![0.1; 3], [2, 2], 0.1, 100).is_err());
        assert!(FatigueDamageMap::try_from_values(vec![-0.1; 4], [2, 2], 0.1, 100).is_err());
        assert!(FatigueDamageMap::try_from_values(vec![0.1; 4], [2, 2], 0.1, 100).is_ok());
        assert!(FatigueDamageMap::try_from_values(vec![0.1; 4], [usize::MAX, 2], 0.1, 1).is_err());
    }
}
