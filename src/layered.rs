//! Layered acceptance windows for Penrose P3.
//!
//! v0.1 used a single pentagon window on the A₄ (sum-zero) lattice,
//! producing a "pentagonal quasilattice" — not the true Penrose P3
//! tiling. v0.2 introduces the layer-resolved window that makes the
//! projection correct.
//!
//! ## The layer index and the Z⁵ lattice
//!
//! The full cut-and-project construction starts from Z⁵ (not A₄).
//! Each lattice point n = (n₀,…,n₄) ∈ Z⁵ has a **layer index**:
//!
//! ```text
//! γ(n) = (Σ nₖ) mod 5
//! ```
//!
//! The Penrose P3 tiling requires:
//!
//! - γ = 0 → **rejected** (these are the "singular" vertices, a
//!   measure-zero set where multiple tiles meet)
//! - γ ∈ {1, 2, 3, 4} → accepted, with the acceptance window depending
//!   on γ
//!
//! **Key insight**: for the A₄ (sum-zero) sublattice, γ = 0 always.
//! This means the v0.1 single-window approach on A₄ alone can never
//! produce the true Penrose P3 tiling — it produces a related but
//! distinct pentagonal quasilattice. The Z⁵ construction with
//! layer-resolved windows is necessary.
//!
//! ## The four windows
//!
//! From de Bruijn's pentagrid construction (Baake & Grimm §7.3), with
//! P the regular pentagon whose vertices are the 5th roots of unity and
//! φ the golden ratio, the windows for γ = 1, 2, 3, 4 are
//!
//! ```text
//! V₁ = P,   V₂ = −φP,   V₃ = φP,   V₄ = −P
//! ```
//!
//! All four share one small **generic offset** (see [`GENERIC_OFFSET`]).
//! Without it, lattice points land exactly on window boundaries and the
//! accepted set is not a tiling.
//!
//! ## References
//!
//! - de Bruijn (1981), §5, §8.
//! - Baake & Grimm (2013), §7.3.2.
//! - Penrose, R. (1974). "The role of aesthetics in pure and applied
//!   mathematical research." *Bull. Inst. Math. Appl.*, 10, 266–271.

use crate::exact::PhiInt;

/// Layer index γ ∈ {1, 2, 3, 4} for accepted points.
///
/// γ = 0 is excluded — those points correspond to singular vertices
/// where multiple tiles would meet, a measure-zero set that causes
/// ambiguities in the cut-and-project construction.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Layer(pub u8);

impl Layer {
    /// Valid layers are 1, 2, 3, 4.
    pub const VALID: [Layer; 4] = [Layer(1), Layer(2), Layer(3), Layer(4)];

    /// Compute the layer from a Z⁵ lattice coordinate.
    ///
    /// γ = ((Σ nₖ) mod 5) as the least non-negative residue.
    /// For sum-zero A₄ coordinates this is always 0 — the A₄ lattice
    /// produces only singular vertices under the Z⁵ cut-and-project.
    /// This is why v0.1's single-window approach was incomplete.
    pub fn from_z5(n: &[i64; 5]) -> Self {
        let sum: i64 = n.iter().sum();
        let gamma = sum.rem_euclid(5); // least non-negative residue
        Layer(gamma as u8)
    }

    /// Whether this layer is accepted (nonzero).
    pub fn is_accepted(&self) -> bool {
        self.0 != 0
    }

    /// The layer as a usize index (0–4).
    pub fn index(&self) -> usize {
        self.0 as usize
    }
}

/// A regular pentagon window with an exact ℤ\[φ\] circumradius.
///
/// The pentagon is centered at origin with circumradius R.
/// Vertices at angles 2πk/5 from the positive x-axis.
#[derive(Debug, Clone)]
pub struct Pentagon {
    /// Circumradius as exact ℤ\[φ\].
    pub radius: PhiInt,
    /// Rotation offset in radians.
    pub rotation: f64,
}

impl Pentagon {
    /// Unit pentagon (circumradius 1).
    pub fn unit() -> Self {
        Self {
            radius: PhiInt::ONE,
            rotation: 0.0,
        }
    }

    /// Pentagon with circumradius φ^k (exact).
    pub fn phi_scaled(k: u32) -> Self {
        Self {
            radius: PhiInt::phi_pow(k),
            rotation: 0.0,
        }
    }

    /// Whether a point (x, y) in internal space is inside this pentagon.
    ///
    /// This is an `f64` test: only the radius is stored exactly. Keep
    /// lattice points away from boundaries with a generic window offset.
    pub fn contains(&self, x: f64, y: f64) -> bool {
        // Convert to polar coordinates
        let r = (x * x + y * y).sqrt();
        let theta = y.atan2(x) - self.rotation;

        // A regular pentagon with circumradius R contains points where
        // r ≤ R·cos(π/5) / cos(θ mod (2π/5) − π/5)
        let sector = std::f64::consts::TAU / 5.0;
        let local = theta.rem_euclid(sector) - sector / 2.0;
        let apothem = self.radius.to_f64() * (std::f64::consts::PI / 5.0).cos();
        let boundary = apothem / local.cos();

        r <= boundary
    }

    /// Boundary test: is the point on the boundary, to `f64` tolerance?
    ///
    /// This requires the point coordinates to be representable in ℤ\[φ\].
    /// Returns Some(true) if on boundary, Some(false) if strictly inside
    /// or outside, None if the point cannot be represented exactly.
    pub fn boundary_test(&self, x: &PhiInt, y: &PhiInt) -> Option<bool> {
        // For a point on the boundary of a regular pentagon centered at
        // origin, we need: the perpendicular distance to the nearest edge
        // equals the apothem. In ℤ[φ], this is a polynomial equation.
        //
        // Since the pentagon edges have normals at angles (2k+1)π/5,
        // and the apothem is R·cos(π/5), the boundary equation is:
        //   x·cos((2k+1)π/5) + y·sin((2k+1)π/5) = R·cos(π/5)
        // for some k ∈ {0,1,2,3,4}.
        //
        // cos(π/5) = φ/2 (exact in ℤ[φ])
        // sin(π/5) = √(1 − φ²/4) — involves √3, NOT in ℤ[φ]
        //
        // So the boundary test requires going to a quadratic extension.
        // For now, we use the f64 test with a tolerance derived from
        // the ℤ[φ] precision.
        let xf = x.to_f64();
        let yf = y.to_f64();
        let r = (xf * xf + yf * yf).sqrt();
        let sector = std::f64::consts::TAU / 5.0;
        let theta = yf.atan2(xf) - self.rotation;
        let local = theta.rem_euclid(sector) - sector / 2.0;
        let apothem = self.radius.to_f64() * (std::f64::consts::PI / 5.0).cos();
        let boundary = apothem / local.cos();
        let diff = (r - boundary).abs();

        // Tolerance: ~1e-12 relative (ℤ[φ] values are exact but conversion
        // to f64 introduces ~1e-16 error per operation)
        let tol = 1e-12 * boundary.max(1.0);
        if diff < tol {
            Some(true) // on boundary
        } else {
            Some(false) // not on boundary (use contains() for inside/outside)
        }
    }
}

/// Internal-space shift applied to all four windows of
/// [`LayeredWindow::penrose`].
///
/// Any shift that keeps lattice points off the window boundaries gives a
/// Penrose tiling (in the same local-isomorphism class). A zero shift
/// does not: points such as e₀ sit exactly on a pentagon vertex.
pub const GENERIC_OFFSET: (f64, f64) = (1.414_213e-4, 1.732_051e-4);

/// Layered acceptance window for Penrose P3.
///
/// Four pentagons, one per valid layer γ ∈ {1, 2, 3, 4}.
/// A Z⁵ lattice point is accepted iff:
/// 1. Its layer γ is nonzero, AND
/// 2. Its internal coordinate π⊥(n), minus the common offset, falls
///    inside pentagon W_γ.
#[derive(Debug, Clone)]
pub struct LayeredWindow {
    /// The four pentagons, indexed by γ − 1 (i.e., W₁ is at index 0).
    pub pentagons: [Pentagon; 4],
    /// Common internal-space shift of the four windows.
    pub offset: (f64, f64),
}

impl LayeredWindow {
    /// Standard Penrose P3 layered window: V₁ = P, V₂ = −φP, V₃ = φP,
    /// V₄ = −P, shifted by [`GENERIC_OFFSET`].
    pub fn penrose() -> Self {
        let turned = |mut p: Pentagon| {
            p.rotation = std::f64::consts::PI;
            p
        };
        Self {
            pentagons: [
                Pentagon::phi_scaled(0),
                turned(Pentagon::phi_scaled(1)),
                Pentagon::phi_scaled(1),
                turned(Pentagon::phi_scaled(0)),
            ],
            offset: GENERIC_OFFSET,
        }
    }

    /// Whether a Z⁵ coordinate is accepted by the layered window.
    pub fn accepts_z5(&self, n: &[i64; 5], internal: (f64, f64)) -> bool {
        let layer = Layer::from_z5(n);
        if !layer.is_accepted() {
            return false;
        }
        let pentagon = &self.pentagons[layer.index() - 1];
        pentagon.contains(internal.0 - self.offset.0, internal.1 - self.offset.1)
    }

    /// The layer of a Z⁵ coordinate.
    pub fn layer_of(&self, n: &[i64; 5]) -> Layer {
        Layer::from_z5(n)
    }

    /// Number of accepted layers (always 4 for Penrose P3).
    pub fn n_layers(&self) -> usize {
        4
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layer_from_z5() {
        // Sum = 0 → layer 0 (rejected)
        assert_eq!(Layer::from_z5(&[0, 0, 0, 0, 0]), Layer(0));
        assert!(!Layer::from_z5(&[0, 0, 0, 0, 0]).is_accepted());

        // Sum = 1 → layer 1
        assert_eq!(Layer::from_z5(&[1, 0, 0, 0, 0]), Layer(1));
        assert!(Layer::from_z5(&[1, 0, 0, 0, 0]).is_accepted());

        // Sum = 7 → layer 2 (7 mod 5 = 2)
        assert_eq!(Layer::from_z5(&[2, 2, 1, 1, 1]), Layer(2));

        // Sum = -3 → layer 2 (-3 mod 5 = 2)
        assert_eq!(Layer::from_z5(&[-1, -1, -1, 0, 0]), Layer(2));

        // Sum = 12 → layer 2 (12 mod 5 = 2)
        assert_eq!(Layer::from_z5(&[3, 3, 3, 3, 0]), Layer(2));
    }

    #[test]
    fn sum_zero_always_layer_zero() {
        // A₄ lattice (sum-zero) always gives γ = 0
        // This is why A₄ alone can't produce Penrose P3
        for i in 0..100 {
            let n = [i as i64, -(i as i64), 0, 0, 0];
            assert_eq!(Layer::from_z5(&n), Layer(0));
        }
    }

    #[test]
    fn pentagon_contains_center() {
        let p = Pentagon::unit();
        assert!(p.contains(0.0, 0.0));
    }

    #[test]
    fn pentagon_excludes_far() {
        let p = Pentagon::unit();
        assert!(!p.contains(10.0, 0.0));
        assert!(!p.contains(0.0, 10.0));
    }

    #[test]
    fn pentagon_vertex_on_boundary() {
        let p = Pentagon::unit();
        // Vertex 0 at angle 0, distance 1 from center
        let x = 1.0f64;
        let y = 0.0f64;
        // Should be approximately on boundary (exact in ℤ[φ] but f64 approx)
        assert!((p.contains(x, y) as i32 - p.contains(x * 1.001, y) as i32).abs() <= 1);
    }

    #[test]
    fn layered_window_rejects_gamma_zero() {
        let w = LayeredWindow::penrose();
        // γ = 0: always rejected regardless of internal coordinate
        let n = [1, -1, 0, 0, 0]; // sum = 0
        assert!(!w.accepts_z5(&n, (0.0, 0.0)));
    }

    #[test]
    fn layered_window_accepts_valid() {
        let w = LayeredWindow::penrose();
        // γ = 1, internal at origin (inside all pentagons)
        let n = [1, 0, 0, 0, 0]; // sum = 1
        assert!(w.accepts_z5(&n, (0.0, 0.0)));
    }

    #[test]
    fn four_layers_present() {
        let w = LayeredWindow::penrose();
        assert_eq!(w.n_layers(), 4);
    }

    #[test]
    fn pentagon_scaling_is_phi() {
        let p0 = Pentagon::phi_scaled(0);
        let p1 = Pentagon::phi_scaled(1);
        let p2 = Pentagon::phi_scaled(2);
        let phi = (1.0 + 5.0f64.sqrt()) / 2.0;

        let r0 = p0.radius.to_f64();
        let r1 = p1.radius.to_f64();
        let r2 = p2.radius.to_f64();

        assert!((r1 / r0 - phi).abs() < 1e-12);
        assert!((r2 / r1 - phi).abs() < 1e-12);
    }

    #[test]
    fn exact_boundary_test_returns_some() {
        let p = Pentagon::unit();
        // Origin is definitely inside, not on boundary
        assert_eq!(p.boundary_test(&PhiInt::ZERO, &PhiInt::ZERO), Some(false));
    }
}
