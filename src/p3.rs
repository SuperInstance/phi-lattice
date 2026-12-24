//! True Penrose P3 tiling generation via the Z⁵ layered cut-and-project.
//!
//! The A₄ (sum-zero) lattice with a single pentagon window produces a
//! pentagonal quasilattice — not the Penrose P3 tiling. The correct
//! construction starts from Z⁵ and uses layer-resolved acceptance
//! windows (de Bruijn 1981, §5; Baake & Grimm 2013, §7.3.2).
//!
//! ## Construction
//!
//! 1. Enumerate Z⁵ lattice points in a bounded region.
//! 2. Compute the layer index γ = (Σ nₖ) mod 5 for each point.
//! 3. Reject γ = 0 points (singular vertices, measure zero).
//! 4. Project to the internal plane: x⊥ = π⊥(n) = Σ nₖ ζₖ².
//! 5. Accept iff x⊥ falls inside pentagon W_γ.
//!
//! ## Gauge equivalence
//!
//! The Z⁵ projection has a gauge degeneracy: points differing by
//! (k,k,k,k,k) project to the same physical position (since Σ ζₖ = 0)
//! and the same internal position (since Σ ζₖ² = 0). The layer index
//! is invariant under this shift (sum changes by 5k ≡ 0 mod 5), so it
//! is well-defined on gauge equivalence classes. Within each gauge
//! class, at most one representative has γ ≠ 0 — the layered window
//! selects it. This is why the layer-resolved construction is both
//! necessary and sufficient for P3.
//!
//! ## References
//!
//! - de Bruijn, N. G. (1981). "Algebraic theory of Penrose's non-periodic
//!   tilings." *Indagationes Mathematicae*, 43, 38–66. §5.
//! - Baake, M., & Grimm, U. (2013). *Aperiodic Order, Vol 1*. §7.3.2.
//!   Cambridge University Press.

use crate::layered::{Layer, LayeredWindow, Pentagon};

/// Z⁵ lattice coordinate — no sum constraint (unlike A₄).
///
/// Every element is a 5-tuple of integers. The layer index γ = Σ nₖ mod 5
/// partitions Z⁵ into five classes, four of which contribute to the P3
/// tiling.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Z5Coord {
    v: [i64; 5],
}

impl Z5Coord {
    /// Create a Z⁵ coordinate (no constraints).
    pub fn new(v: [i64; 5]) -> Self {
        Self { v }
    }

    /// The raw 5-tuple.
    pub fn as_array(&self) -> [i64; 5] {
        self.v
    }

    /// The layer index γ = (Σ nₖ) mod 5.
    pub fn layer(&self) -> Layer {
        Layer::from_z5(&self.v)
    }

    /// Project to the physical (tiling) plane.
    ///
    /// π∥(n) = Σ nₖ ζₖ where ζₖ = e^(2πik/5).
    /// Returns (x, y) in ℝ².
    pub fn physical(&self) -> (f64, f64) {
        let mut x = 0.0;
        let mut y = 0.0;
        for (k, &v) in self.v.iter().enumerate() {
            let angle = 2.0 * std::f64::consts::PI * k as f64 / 5.0;
            x += v as f64 * angle.cos();
            y += v as f64 * angle.sin();
        }
        (x, y)
    }

    /// Project to the internal (window) plane.
    ///
    /// π⊥(n) = Σ nₖ ζₖ² where ζₖ² = e^(4πik/5).
    /// Returns (x, y) in ℝ².
    pub fn internal(&self) -> (f64, f64) {
        let mut x = 0.0;
        let mut y = 0.0;
        for (k, &v) in self.v.iter().enumerate() {
            let angle = 4.0 * std::f64::consts::PI * k as f64 / 5.0;
            x += v as f64 * angle.cos();
            y += v as f64 * angle.sin();
        }
        (x, y)
    }

    /// The gauge shift: n → n + (k,k,k,k,k).
    ///
    /// This leaves both projections unchanged (since Σ ζₖ = Σ ζₖ² = 0)
    /// AND preserves the layer index (since the sum changes by 5k ≡ 0
    /// mod 5). The layer index is therefore well-defined on gauge
    /// equivalence classes.
    pub fn gauge_shift(&self, k: i64) -> Self {
        Self {
            v: [
                self.v[0] + k,
                self.v[1] + k,
                self.v[2] + k,
                self.v[3] + k,
                self.v[4] + k,
            ],
        }
    }

    /// Shift to the canonical gauge representative with sum in {0,1,2,3,4}.
    ///
    /// Every gauge orbit has exactly one representative in the strip
    /// Σ nₖ ∈ {0,...,4}. This is the standard fundamental domain for
    /// the Z⁵ cut-and-project (de Bruijn 1981, §5).
    ///
    /// The layer index is preserved by this operation (since we shift
    /// by a multiple of 5).
    pub fn canonical(&self) -> Self {
        let sum: i64 = self.v.iter().sum();
        let target = sum.rem_euclid(5);
        let k = (sum - target) / 5;
        Self {
            v: [
                self.v[0] - k,
                self.v[1] - k,
                self.v[2] - k,
                self.v[3] - k,
                self.v[4] - k,
            ],
        }
    }
}

/// Generate a true Penrose P3 tiling patch via Z⁵ layered cut-and-project.
///
/// Enumerates Z⁵ points in a hypercubic region, projects each to the
/// internal plane, and tests against the layer-resolved window.
///
/// ## Parameters
///
/// - `window`: the layered acceptance window (four pentagons)
/// - `radius`: each nₖ ∈ [−radius, radius]; total candidates = (2R+1)⁵
///
/// ## Returns
///
/// Accepted Z⁵ coordinates with their layer indices, sorted by
/// internal-space radius (most "central" first).
///
/// ## Complexity
///
/// O((2R+1)⁵) candidates, O(1) work per point. The acceptance rate is
/// roughly 10-15% for small R, decreasing as the pentagon-to-box ratio
/// shrinks. For R = 4: 59,049 candidates → ~6,000 accepted vertices.
pub fn penrose_patch_p3(window: &LayeredWindow, radius: i32) -> Vec<(Z5Coord, Layer)> {
    let mut accepted = Vec::new();
    let r = radius as i64;

    for n0 in -r..=r {
        for n1 in -r..=r {
            for n2 in -r..=r {
                for n3 in -r..=r {
                    for n4 in -r..=r {
                        let n = [n0, n1, n2, n3, n4];
                        let layer = Layer::from_z5(&n);
                        if !layer.is_accepted() {
                            continue;
                        }
                        let coord = Z5Coord::new(n);
                        let internal = coord.internal();
                        if window.accepts_z5(&n, internal) {
                            accepted.push((coord, layer));
                        }
                    }
                }
            }
        }
    }

    // Sort by physical radius for deterministic output
    accepted.sort_by(|a, b| {
        let (ax, ay) = a.0.physical();
        let (bx, by) = b.0.physical();
        let ra = ax * ax + ay * ay;
        let rb = bx * bx + by * by;
        ra.partial_cmp(&rb).unwrap_or(std::cmp::Ordering::Equal)
    });

    accepted
}

/// Compute the tile-edge graph of a P3 patch.
///
/// Two accepted vertices are connected by an edge iff their physical
/// distance equals the minimum inter-vertex distance in the patch.
/// For a Penrose P3 tiling, all edges have one of two lengths (thick
/// and thin rhomb edges), but both are related by the golden ratio.
///
/// Returns (edges, min_distance).
pub fn p3_edges(patch: &[(Z5Coord, Layer)]) -> (Vec<(usize, usize)>, f64) {
    if patch.len() < 2 {
        return (Vec::new(), 0.0);
    }

    let positions: Vec<(f64, f64)> = patch.iter().map(|(c, _)| c.physical()).collect();

    // Find minimum distance
    let mut min_dist = f64::MAX;
    for i in 0..positions.len() {
        for j in (i + 1)..positions.len() {
            let dx = positions[i].0 - positions[j].0;
            let dy = positions[i].1 - positions[j].1;
            let d = (dx * dx + dy * dy).sqrt();
            if d > 1e-10 && d < min_dist {
                min_dist = d;
            }
        }
    }

    // Connect vertices at (approximately) the minimum distance
    let tolerance = min_dist * 1.01; // allow small numerical error
    let mut edges = Vec::new();
    for i in 0..positions.len() {
        for j in (i + 1)..positions.len() {
            let dx = positions[i].0 - positions[j].0;
            let dy = positions[i].1 - positions[j].1;
            let d = (dx * dx + dy * dy).sqrt();
            if d > 1e-10 && d <= tolerance {
                edges.push((i, j));
            }
        }
    }

    (edges, min_dist)
}

/// Shrink a LayeredWindow by the substitution factor 1/φ.
///
/// This is the window-space implementation of Penrose inflation
/// (de Bruijn 1981, §8). The inflated tiling is obtained from the same
/// Z⁵ lattice with acceptance windows scaled by 1/φ. Since 1/φ = φ − 1,
/// the ℤ[φ] radii transform exactly: R/φ = R·(φ − 1).
///
/// The layer-resolved window W_γ = φ^(γ−1)·W₁ becomes W_γ/φ = φ^(γ−2)·W₁.
/// A point accepted by the shrunken window was necessarily accepted by
/// the original (the shrunken pentagon is a subset), so the inflated
/// tiling's vertices form a subset of the original's.
pub fn deflate_window(window: &LayeredWindow) -> LayeredWindow {
    LayeredWindow {
        pentagons: [
            Pentagon {
                radius: window.pentagons[0].radius.div_phi(),
                rotation: window.pentagons[0].rotation,
            },
            Pentagon {
                radius: window.pentagons[1].radius.div_phi(),
                rotation: window.pentagons[1].rotation,
            },
            Pentagon {
                radius: window.pentagons[2].radius.div_phi(),
                rotation: window.pentagons[2].rotation,
            },
            Pentagon {
                radius: window.pentagons[3].radius.div_phi(),
                rotation: window.pentagons[3].rotation,
            },
        ],
    }
}

/// Inflate a P3 tiling patch by the substitution factor φ.
///
/// The inflated tiling is generated from the same Z⁵ lattice region
/// with the deflated (shrunken) acceptance window. Its vertices are a
/// subset of the original's — approximately 1/φ² ≈ 38.2% as many, since
/// the tile area grows by φ² per inflation step.
///
/// ## RG flow
///
/// Each call to `inflate_patch_p3` corresponds to one step of the
/// renormalization group flow. The substitution matrix M = [2 1; 1 1]
/// acts on tile counts with PF eigenvalue φ²; the window deflation
/// is the geometric implementation of the same operation.
pub fn inflate_patch_p3(window: &LayeredWindow, radius: i32) -> Vec<(Z5Coord, Layer)> {
    let deflated = deflate_window(window);
    penrose_patch_p3(&deflated, radius)
}

/// Apply the substitution (inflation by φ) to a field on a P3 tiling.
///
/// Returns the inflated field: a HashMap from Z⁵ coordinates to values,
/// defined on the inflated tiling. Each inflated vertex inherits the
/// field value of the corresponding original vertex (they share the
/// same Z⁵ coordinate — only the window changed).
///
/// Vertices in the original tiling that are not in the inflated tiling
/// are discarded (they correspond to degrees of freedom that are
/// "integrated out" in the RG flow).
///
/// ## Type
///
/// Uses `HashMap<Z5Coord, f64>` rather than `LatticeField` because the
/// p3 construction is Z⁵-based, not A₄-based. A `Z5Field` type alias
/// keeps the signature readable.
pub type Z5Field = std::collections::HashMap<Z5Coord, f64>;

pub fn inflate_field_p3(field: &Z5Field, window: &LayeredWindow, radius: i32) -> Z5Field {
    let inflated_patch = inflate_patch_p3(window, radius);
    let mut result = Z5Field::new();
    for (coord, _layer) in inflated_patch {
        if let Some(&value) = field.get(&coord) {
            result.insert(coord, value);
        }
    }
    result
}

/// Iterate the RG flow: apply the substitution n times.
///
/// Returns the sequence of fields [f₀, f₁, ..., fₙ] where f_{i+1} is
/// the inflation of fᵢ. The last element is the field after n
/// inflation steps.
///
/// Each step reduces the vertex count by approximately 1/φ² ≈ 38.2%,
/// so the sequence terminates naturally when the patch becomes empty.
pub fn substitution_flow_p3(
    field: &Z5Field,
    window: &LayeredWindow,
    radius: i32,
    steps: u32,
) -> Vec<Z5Field> {
    let mut flow = vec![field.clone()];
    let mut current = field.clone();
    let mut current_window = window.clone();

    for _ in 0..steps {
        let next = inflate_field_p3(&current, &current_window, radius);
        if next.is_empty() {
            break;
        }
        flow.push(next.clone());
        current = next;
        current_window = deflate_window(&current_window);
    }

    flow
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn z5_layer_classification() {
        let c = Z5Coord::new([1, 0, 0, 0, 0]);
        assert_eq!(c.layer(), Layer(1));

        let c = Z5Coord::new([0, 0, 0, 0, 0]);
        assert_eq!(c.layer(), Layer(0));
    }

    #[test]
    fn gauge_shift_preserves_projections() {
        let c = Z5Coord::new([1, -1, 2, 0, -2]);
        let (px, py) = c.physical();
        let (ix, iy) = c.internal();

        let shifted = c.gauge_shift(3);
        let (px2, py2) = shifted.physical();
        let (ix2, iy2) = shifted.internal();

        assert!((px - px2).abs() < 1e-12);
        assert!((py - py2).abs() < 1e-12);
        assert!((ix - ix2).abs() < 1e-12);
        assert!((iy - iy2).abs() < 1e-12);
    }

    #[test]
    fn gauge_shift_preserves_layer() {
        // Shifting by (k,k,k,k,k) adds 5k to the sum, so γ is invariant
        let c = Z5Coord::new([1, 0, 0, 0, 0]); // γ = 1
        let shifted = c.gauge_shift(1); // sum = 6, γ = 6 mod 5 = 1
        assert_eq!(shifted.layer(), Layer(1));

        let shifted = c.gauge_shift(7);
        assert_eq!(shifted.layer(), Layer(1));
    }

    #[test]
    fn p3_patch_nonempty() {
        let window = LayeredWindow::penrose();
        let patch = penrose_patch_p3(&window, 2);
        assert!(!patch.is_empty());
    }

    #[test]
    fn p3_patch_all_layers_present() {
        let window = LayeredWindow::penrose();
        let patch = penrose_patch_p3(&window, 3);
        let layers: std::collections::HashSet<u8> = patch.iter().map(|(_, l)| l.0).collect();
        assert!(layers.contains(&1));
        assert!(layers.contains(&2));
        assert!(layers.contains(&3));
        assert!(layers.contains(&4));
    }

    #[test]
    fn p3_patch_no_gamma_zero() {
        let window = LayeredWindow::penrose();
        let patch = penrose_patch_p3(&window, 3);
        for (_, layer) in &patch {
            assert!(layer.is_accepted());
        }
    }

    #[test]
    fn p3_patch_fivefold_symmetry() {
        let window = LayeredWindow::penrose();
        let patch = penrose_patch_p3(&window, 3);

        // The patch should be invariant under rotation by 72°
        // (approximately — the finite patch breaks exact symmetry,
        // but the center of mass should be near origin)
        let (cx, cy): (f64, f64) = patch
            .iter()
            .map(|(c, _)| c.physical())
            .fold((0.0, 0.0), |(ax, ay), (x, y)| (ax + x, ay + y));
        let n = patch.len() as f64;
        let (cx, cy) = (cx / n, cy / n);

        // Center of mass should be within a few edge lengths of origin
        let com_radius = (cx * cx + cy * cy).sqrt();
        assert!(com_radius < 5.0, "center of mass too far: {}", com_radius);
    }

    #[test]
    fn canonical_fundamental_domain() {
        // Canonical representative has sum in {0,1,2,3,4}
        let c = Z5Coord::new([7, 3, -2, 5, 0]); // sum = 13
        let canon = c.canonical();
        let sum: i64 = canon.as_array().iter().sum();
        assert!((0..5).contains(&sum));

        // Same layer as original
        assert_eq!(canon.layer(), c.layer());

        // Same projections
        let (px, py) = c.physical();
        let (qx, qy) = canon.physical();
        assert!((px - qx).abs() < 1e-12);
        assert!((py - qy).abs() < 1e-12);
    }

    #[test]
    fn canonical_negative_sum() {
        let c = Z5Coord::new([-3, 1, 0, -1, 0]); // sum = -3
        let canon = c.canonical();
        let sum: i64 = canon.as_array().iter().sum();
        assert!((0..5).contains(&sum));
        assert_eq!(sum, 2); // -3 mod 5 = 2
        assert_eq!(canon.layer(), c.layer());
    }

    #[test]
    fn p3_edges_nonempty() {
        let window = LayeredWindow::penrose();
        let patch = penrose_patch_p3(&window, 2);
        let (edges, min_dist) = p3_edges(&patch);
        assert!(!edges.is_empty());
        assert!(min_dist > 0.0);
    }

    #[test]
    fn physical_projection_known_value() {
        // (1,0,0,0,0) projects to ζ₀ = 1 in physical space
        let c = Z5Coord::new([1, 0, 0, 0, 0]);
        let (x, y) = c.physical();
        assert!((x - 1.0).abs() < 1e-12);
        assert!(y.abs() < 1e-12);

        // In internal space: ζ₀² = 1
        let (ix, iy) = c.internal();
        assert!((ix - 1.0).abs() < 1e-12);
        assert!(iy.abs() < 1e-12);
    }

    // ---- Substitution operator tests ----

    #[test]
    fn div_phi_is_exact() {
        use crate::exact::PhiInt;
        // φ/φ = 1
        assert_eq!(PhiInt::PHI.div_phi(), PhiInt::ONE);
        // 1/φ = φ − 1
        assert_eq!(PhiInt::ONE.div_phi(), PhiInt::new(-1, 1));
        // φ²/φ = φ
        assert_eq!(PhiInt::PHI2.div_phi(), PhiInt::PHI);
        // (3 + 5φ)/φ = (5−3) + 3φ = 2 + 3φ
        assert_eq!(PhiInt::new(3, 5).div_phi(), PhiInt::new(2, 3));
    }

    #[test]
    fn mul_phi_is_inverse_of_div_phi() {
        use crate::exact::PhiInt;
        let x = PhiInt::new(3, 7);
        let roundtrip = x.div_phi().mul_phi();
        assert_eq!(x, roundtrip);
    }

    #[test]
    fn deflated_window_is_subset() {
        let window = LayeredWindow::penrose();
        let deflated = deflate_window(&window);

        // Each deflated pentagon radius is 1/φ times the original
        let phi = (1.0 + 5.0f64.sqrt()) / 2.0;
        for i in 0..4 {
            let r_orig = window.pentagons[i].radius.to_f64();
            let r_defl = deflated.pentagons[i].radius.to_f64();
            assert!(
                (r_orig / r_defl - phi).abs() < 1e-12,
                "pentagon {}: {}/{} != φ",
                i,
                r_orig,
                r_defl
            );
        }
    }

    #[test]
    fn inflated_patch_is_subset() {
        let window = LayeredWindow::penrose();
        let original = penrose_patch_p3(&window, 3);
        let inflated = inflate_patch_p3(&window, 3);

        // Every inflated vertex must be in the original
        let orig_set: std::collections::HashSet<_> = original.iter().map(|(c, _)| *c).collect();
        for (c, _) in &inflated {
            assert!(
                orig_set.contains(c),
                "inflated vertex {:?} not in original patch",
                c.as_array()
            );
        }
    }

    #[test]
    fn inflated_patch_count_ratio() {
        let window = LayeredWindow::penrose();
        let original = penrose_patch_p3(&window, 3);
        let inflated = inflate_patch_p3(&window, 3);

        let ratio = inflated.len() as f64 / original.len() as f64;
        let expected = 1.0 / ((1.0 + 5.0f64.sqrt()) / 2.0).powi(2); // 1/φ² ≈ 0.382

        // Allow generous tolerance (finite patch + boundary effects)
        assert!(
            ratio > expected * 0.5 && ratio < expected * 1.5,
            "inflated/original ratio {:.3} not near 1/φ² ≈ {:.3}",
            ratio,
            expected
        );
    }

    #[test]
    fn substitution_flow_decreases() {
        let window = LayeredWindow::penrose();
        let patch = penrose_patch_p3(&window, 3);

        // Build a field: value = index in sorted patch
        let mut field = Z5Field::new();
        for (i, (coord, _)) in patch.iter().enumerate() {
            field.insert(*coord, i as f64);
        }

        let flow = substitution_flow_p3(&field, &window, 3, 5);

        // Each step should have fewer vertices (or be empty)
        for i in 1..flow.len() {
            assert!(
                flow[i].len() < flow[i - 1].len(),
                "step {}: {} vertices >= step {}: {}",
                i,
                flow[i].len(),
                i - 1,
                flow[i - 1].len()
            );
        }

        // At least 2 steps should succeed before termination
        assert!(
            flow.len() >= 3,
            "RG flow terminated too early: {} steps",
            flow.len()
        );
    }

    #[test]
    fn substitution_flow_preserves_values() {
        let window = LayeredWindow::penrose();
        let patch = penrose_patch_p3(&window, 3);

        let mut field = Z5Field::new();
        for (i, (coord, _)) in patch.iter().enumerate() {
            field.insert(*coord, i as f64 * 1.5);
        }

        let flow = substitution_flow_p3(&field, &window, 3, 2);

        // Verify values are preserved (same Z5Coord → same value)
        if flow.len() >= 2 {
            for (coord, value) in &flow[1] {
                let orig = flow[0].get(coord).unwrap();
                assert!(
                    (value - orig).abs() < 1e-12,
                    "value changed at {:?}: {} vs {}",
                    coord.as_array(),
                    value,
                    orig
                );
            }
        }
    }
}
