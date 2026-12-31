//! A single pentagonal window on the sum-zero lattice, and its diffraction.
//!
//! **This is not the Penrose tiling.** One window on the A₄ lattice gives a
//! related pentagonal quasilattice. The Penrose P3 rhomb tiling needs four
//! windows on Z⁵: see [`crate::p3`].
//!
//! The acceptance window selects which lattice points become tile
//! vertices. For the A₄ → Penrose construction, the window is a regular
//! pentagon — the projection of the 4-simplex onto the internal plane.
//! The diffraction intensity is the squared Fourier transform of the
//! window evaluated at internal-space wavevectors.
//!
//! ## The cut-and-project construction
//!
//! Starting from the A₄ lattice L ⊂ ℝ⁴ (embedded in the hyperplane
//! Σvₖ = 0 of ℝ⁵), the cut-and-project method:
//!
//! 1. Projects each lattice point to the physical plane: x∥ = π∥(v)
//! 2. Tests the internal projection against the window: x⊥ ∈ W
//! 3. Keeps only accepted points, which form the tiling vertices
//!
//! The window W is the projection of a unit cube (or the Voronoi cell
//! of the lattice) onto the internal space. For A₄ → Penrose, W is a
//! regular pentagon whose vertices are the internal projections of the
//! standard basis vectors.
//!
//! ## Diffraction
//!
//! The diffraction measure of the resulting point set is:
//! ```text
//! ρ̂(k) = Σₕ |Ŵ(k⊥(h))|² · δ(k − k∥(h))
//! ```
//!
//! where h indexes the reciprocal lattice, k∥(h) and k⊥(h) are the
//! physical and internal components, and Ŵ is the Fourier transform
//! of the window indicator function. The Bragg peaks are at the
//! physical reciprocal lattice points, with intensities modulated by
//! |Ŵ(k⊥)|². This is the **structure factor** of the acceptance window.
//!
//! ## References
//!
//! - de Bruijn, N. G. (1981). §5.
//! - Baake, M., & Grimm, U. (2013). §7.1, §9.2.4.
//! - Steurer, W., & Deloudi, S. (2009). *Crystallography of Quasicrystals*.
//!   §3.2. Springer.

use crate::coord::{InternalCoord, LatticeCoord};
use std::f64::consts::PI;

// 5th root of unity trig values (duplicated from phi-address to keep
// this module self-contained; phi-address is the single source of
// truth for the projection math).
const COS_72: f64 = 0.309_016_994_374_947_45;
const SIN_72: f64 = 0.951_056_516_295_153_5;
const COS_144: f64 = -0.809_016_994_374_947_5;
const SIN_144: f64 = 0.587_785_252_292_473_1;

/// The acceptance window for Penrose cut-and-project: a regular pentagon
/// whose vertices are the internal projections of the standard basis.
///
/// The window's vertices are at angles 2πn/5 with circumradius R.
/// Setting R = 1 gives the standard Penrose window.
#[derive(Debug, Clone, Copy)]
pub struct PentagonWindow {
    /// Circumradius of the pentagon.
    pub radius: f64,
}

impl Default for PentagonWindow {
    fn default() -> Self {
        Self { radius: 1.0 }
    }
}

impl PentagonWindow {
    /// The standard unit-circumradius pentagon window.
    pub fn unit() -> Self {
        Self { radius: 1.0 }
    }

    /// Vertices of the pentagon, counterclockwise from angle 0.
    pub fn vertices(&self) -> Vec<(f64, f64)> {
        (0..5)
            .map(|n| {
                let angle = 2.0 * PI * n as f64 / 5.0;
                (self.radius * angle.cos(), self.radius * angle.sin())
            })
            .collect()
    }

    /// Area of the pentagon.
    ///
    /// Regular pentagon with circumradius R:
    /// A = (5/2) R² sin(2π/5) = (5/2) R² sin(72°).
    pub fn area(&self) -> f64 {
        2.5 * self.radius * self.radius * SIN_72
    }

    /// Is this internal coordinate inside the pentagon window?
    ///
    /// The window is **closed**: points on the boundary are inside.
    ///
    /// The test is a half-plane test against the five edges of the
    /// (convex) pentagon, so it does not depend on the direction of the
    /// boundary the way a ray-casting test does. A point within
    /// `1e-12 * max(1, radius)` of an edge is treated as lying on that
    /// edge and is therefore inside.
    pub fn accepts(&self, coord: InternalCoord) -> bool {
        let verts = self.vertices();
        let (x, y) = (coord.x, coord.y);
        let tol = 1e-12 * self.radius.max(1.0);

        // Half-plane test: the vertices are counterclockwise, so the
        // interior lies to the left of every directed edge, and the
        // signed distance from a point to an edge line is
        // `cross / edge_len`. A point is inside when it is on the
        // inner side of all five edges, up to the tolerance.
        //
        // Written as an acceptance test rather than a rejection test so
        // that a degenerate window (zero radius) and a non-finite
        // radius fail closed, as the previous test did.
        for i in 0..5 {
            let (x1, y1) = verts[i];
            let (x2, y2) = verts[(i + 1) % 5];
            let cross = (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1);
            let edge_len = ((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1)).sqrt();
            // `partial_cmp` returns `None` for a NaN distance, which is
            // treated as outside: a degenerate or non-finite window
            // accepts nothing, as the previous test did.
            match (cross / edge_len).partial_cmp(&-tol) {
                Some(std::cmp::Ordering::Less) | None => return false,
                _ => {}
            }
        }
        true
    }

    /// Fourier transform of the window indicator function at wavevector k.
    ///
    /// Closed form for a polygon, derived from the divergence theorem
    /// in ℝ² (Stokes' theorem applied to the indicator function):
    ///
    /// ```text
    /// Ŵ(k) = (1/(i‖k‖²)) Σⱼ (k × dⱼ) · sinc(k·dⱼ / 2) · e^{ik·mⱼ}
    /// ```
    ///
    /// where dⱼ = vⱼ₊₁ − vⱼ is edge j, mⱼ = (vⱼ + vⱼ₊₁)/2 is its
    /// midpoint, × is the 2D scalar cross product, and sinc(x) = sin(x)/x
    /// with sinc(0) = 1.
    ///
    /// The sinc form is numerically stable at grazing incidence (k·dⱼ → 0),
    /// where the equivalent edge-integral form  (e^{ik·dⱼ} − 1)/(ik·dⱼ)
    /// degenerates.  At grazing incidence the edge contribution reduces to
    /// the finite limit e^{ik·mⱼ} · (k × dⱼ), not zero.
    ///
    /// At k = 0 this equals the polygon area (verified in tests).
    /// Returns the complex result as (real, imaginary).
    ///
    /// ## References
    ///
    /// - Bracewell, R. N. (2000). *The Fourier Transform and Its
    ///   Applications* (3rd ed.). §12.3. McGraw-Hill.
    ///   (Polygon FT via Green's theorem.)
    /// - Baake & Grimm (2013), Eq. (9.12).
    pub fn fourier_transform(&self, kx: f64, ky: f64) -> (f64, f64) {
        let k_sq = kx * kx + ky * ky;
        if k_sq < 1e-30 {
            return (self.area(), 0.0);
        }

        let verts = self.vertices();
        let mut re = 0.0;
        let mut im = 0.0;

        for i in 0..5 {
            let (x1, y1) = verts[i];
            let (x2, y2) = verts[(i + 1) % 5];
            let dx = x2 - x1;
            let dy = y2 - y1;

            let k_dot_d = kx * dx + ky * dy;
            let k_cross_d = kx * dy - ky * dx;

            let mx = (x1 + x2) / 2.0;
            let my = (y1 + y2) / 2.0;
            let phase = kx * mx + ky * my;
            let (cos_p, sin_p) = phase.sin_cos();
            let snc = sinc(k_dot_d / 2.0);

            // Cⱼ = (1/(i·‖k‖²)) · (k × dⱼ) · sinc(k·dⱼ/2) · e^{ik·mⱼ}
            //    = (−i/‖k‖²) · (k × dⱼ) · sinc(k·dⱼ/2) · (cos φ + i·sin φ)
            // Multiplying by −i: (a + bi)(−i) = b − ai
            let factor = k_cross_d * snc / k_sq;
            re += factor * sin_p;
            im -= factor * cos_p;
        }

        (re, im)
    }

    /// Diffraction intensity at internal wavevector k: |Ŵ(k)|².
    pub fn diffraction_intensity(&self, kx: f64, ky: f64) -> f64 {
        let (re, im) = self.fourier_transform(kx, ky);
        re * re + im * im
    }
}

/// Generate a pentagonal quasilattice patch by cut-and-project.
///
/// Despite the name this is not the Penrose tiling; for that use
/// [`crate::p3::penrose_patch_p3`].
///
/// Enumerates A₄ lattice points in root-coordinates, selects those
/// whose internal projection falls within the window, and returns the
/// accepted coordinates.
///
/// ## Root-coordinate enumeration
///
/// Any A₄ lattice point can be written as:
/// ```text
/// v = n₁·α₁ + n₂·α₂ + n₃·α₃ + n₄·α₄
/// ```
///
/// where αᵢ are the simple roots. In 5-tuple form this gives
/// (n₁, n₂−n₁, n₃−n₂, n₄−n₃, −n₄) which automatically sums to zero.
///
/// This parametrization is efficient: it enumerates each lattice point
/// exactly once (no duplicates from the gauge direction), and the
/// sum-zero constraint is satisfied by construction.
///
/// ## Complexity
///
/// `root_radius` R enumerates (2R+1)⁴ candidate points. For R = 5
/// this is 14,641 points; the window accepts roughly 10-15%, giving
/// a patch of ~1,500 vertices. For R = 8: 83,521 candidates, ~8,000
/// accepted. The enumeration is O(R⁴) with O(1) work per point
/// (window test).
pub fn penrose_patch(window: &PentagonWindow, root_radius: i32) -> Vec<LatticeCoord> {
    let r = root_radius;
    let mut accepted = Vec::new();

    for n1 in -r..=r {
        for n2 in -r..=r {
            for n3 in -r..=r {
                for n4 in -r..=r {
                    let v = [n1, n2 - n1, n3 - n2, n4 - n3, -n4];
                    let coord = match LatticeCoord::new(v) {
                        Some(c) => c,
                        None => continue,
                    };
                    if window.accepts(coord.internal()) {
                        accepted.push(coord);
                    }
                }
            }
        }
    }
    accepted
}

/// The cardinal sine, sinc(x) = sin(x)/x, with the removable singularity
/// at x = 0 resolved to sinc(0) = 1.  Numerically stable for all x.
fn sinc(x: f64) -> f64 {
    if x.abs() < 1e-15 {
        1.0
    } else {
        x.sin() / x
    }
}

/// Map a physical-space wavevector to its internal-space conjugate.
///
/// In cut-and-project, physical wavevectors k∥ = Σ hⱼ ζⱼ have internal
/// conjugates k⊥ = Σ hⱼ ζⱼ². This is the same algebraic operation as
/// the lattice projection but applied to reciprocal-space indices.
pub fn conjugate_wavevector(h: &[i32; 5]) -> (f64, f64) {
    // Reuse the projection coefficients: the physical wavevector uses
    // ζₖ = e^(2πik/5), the internal conjugate uses ζₖ² = e^(4πik/5).
    let v: [f64; 5] = [
        h[0] as f64,
        h[1] as f64,
        h[2] as f64,
        h[3] as f64,
        h[4] as f64,
    ];
    let x = v[0] + v[1] * COS_144 + v[2] * COS_72 + v[3] * COS_72 + v[4] * COS_144;
    let y = v[1] * SIN_144 - v[2] * SIN_72 + v[3] * SIN_72 - v[4] * SIN_144;
    (x, y)
}

/// Compute the diffraction pattern of a Penrose patch at reciprocal
/// lattice points indexed by h.
///
/// This is the diffraction of the single-window set of [`penrose_patch`]
/// (for the Penrose P3 tiling see [`crate::p3::bragg_amplitude`]). The
/// reflection indexed by h lies at k∥ = (4π/5) Σ hⱼζʲ and has intensity
/// |Ŵ(k⊥)|² with k⊥ = (4π/5) · [`conjugate_wavevector`]`(h)`. Divide by
/// `area()²` to normalise h = 0 to 1.
///
/// Returns a list of (h, intensity, intensity); the value is repeated for
/// backward compatibility of the tuple shape.
pub fn diffraction_pattern(
    window: &PentagonWindow,
    h_list: &[[i32; 5]],
) -> Vec<([i32; 5], f64, f64)> {
    let scale = 4.0 * PI / 5.0;
    h_list
        .iter()
        .map(|&h| {
            let (kx, ky) = conjugate_wavevector(&h);
            let intensity = window.diffraction_intensity(scale * kx, scale * ky);
            (h, intensity, intensity)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Step one ULP toward zero.
    ///
    /// For a positive value that is one bit-pattern decrement; for a
    /// negative value the bit pattern grows as the magnitude shrinks, so
    /// it is one increment. Zero is returned unchanged.
    fn step_toward_zero(x: f64) -> f64 {
        if x > 0.0 {
            f64::from_bits(x.to_bits() - 1)
        } else if x < 0.0 {
            f64::from_bits(x.to_bits() + 1)
        } else {
            x
        }
    }

    #[test]
    fn pentagon_area_matches_formula() {
        let w = PentagonWindow::unit();
        // Area of regular pentagon with circumradius 1:
        // (5/2) sin(72°) ≈ 2.37764
        let expected = 2.5 * SIN_72;
        assert!(
            (w.area() - expected).abs() < 1e-10,
            "area {} vs expected {}",
            w.area(),
            expected
        );
    }

    #[test]
    fn pentagon_origin_inside() {
        let w = PentagonWindow::unit();
        assert!(w.accepts(InternalCoord { x: 0.0, y: 0.0 }));
    }

    /// The pentagon window is closed: a point on the boundary is inside.
    ///
    /// Every vertex and every edge midpoint of the unit pentagon lies on
    /// the boundary, and all of them must be accepted.
    #[test]
    fn pentagon_boundary_is_inside() {
        let w = PentagonWindow::unit();
        let verts = w.vertices();

        for (i, &(x, y)) in verts.iter().enumerate() {
            assert!(
                w.accepts(InternalCoord { x, y }),
                "vertex {} ({}, {}) is on the boundary and must be inside",
                i,
                x,
                y
            );
        }

        for i in 0..5 {
            let (x1, y1) = verts[i];
            let (x2, y2) = verts[(i + 1) % 5];
            let (x, y) = ((x1 + x2) / 2.0, (y1 + y2) / 2.0);
            assert!(
                w.accepts(InternalCoord { x, y }),
                "midpoint of edge {} ({}, {}) is on the boundary and must be inside",
                i,
                x,
                y
            );
        }
    }

    /// A point just inside the boundary is still inside.
    ///
    /// The pentagon is convex and contains the origin, so a vertex
    /// moved one ULP toward the origin lies strictly inside. The
    /// result must not depend on which vertex is sampled.
    #[test]
    fn pentagon_one_ulp_inside_is_inside() {
        let w = PentagonWindow::unit();
        let verts = w.vertices();

        for (i, &(x, y)) in verts.iter().enumerate() {
            let (ix, iy) = (step_toward_zero(x), step_toward_zero(y));
            assert!(
                w.accepts(InternalCoord { x: ix, y: iy }),
                "one ULP inside vertex {} ({}, {}) must be inside",
                i,
                ix,
                iy
            );
        }
    }

    /// The origin is strictly inside the window.
    #[test]
    fn pentagon_origin_is_inside() {
        let w = PentagonWindow::unit();
        assert!(w.accepts(InternalCoord { x: 0.0, y: 0.0 }));
    }

    /// A point clearly outside the boundary is outside.
    ///
    /// The closed window must not leak: a point one part in (10^9)
    /// beyond a vertex is well outside the boundary tolerance and must
    /// be rejected.
    #[test]
    fn pentagon_beyond_tolerance_is_outside() {
        let w = PentagonWindow::unit();
        let verts = w.vertices();

        for (i, &(x, y)) in verts.iter().enumerate() {
            let (ox, oy) = (x * (1.0 + 1e-9), y * (1.0 + 1e-9));
            assert!(
                !w.accepts(InternalCoord { x: ox, y: oy }),
                "vertex {} pushed out to ({}, {}) must be outside",
                i,
                ox,
                oy
            );
        }
    }

    /// The boundary tolerance is explicit and closed.
    ///
    /// A point just beyond an edge, but within the \(10^{-12}\)
    /// tolerance of it, is treated as lying on the boundary and is
    /// therefore inside. A point the same distance beyond the boundary
    /// tolerance is outside.
    #[test]
    fn pentagon_boundary_tolerance_is_closed() {
        let w = PentagonWindow::unit();
        let (vx, vy) = w.vertices()[0];

        // Just beyond vertex 0, but within the tolerance of it.
        let near = InternalCoord {
            x: vx * (1.0 + 1e-13),
            y: vy * (1.0 + 1e-13),
        };
        assert!(
            w.accepts(near),
            "a point within the boundary tolerance must be inside"
        );

        // Well beyond the tolerance.
        let far = InternalCoord {
            x: vx * (1.0 + 1e-9),
            y: vy * (1.0 + 1e-9),
        };
        assert!(
            !w.accepts(far),
            "a point beyond the boundary tolerance must be outside"
        );
    }

    /// A degenerate window accepts nothing.
    ///
    /// With a zero radius the pentagon has no interior, so no point is
    /// accepted — including the origin.
    #[test]
    fn pentagon_degenerate_window_accepts_nothing() {
        let w = PentagonWindow { radius: 0.0 };
        assert!(!w.accepts(InternalCoord { x: 0.0, y: 0.0 }));
        assert!(!w.accepts(InternalCoord { x: 1.0, y: 0.0 }));
    }

    #[test]
    fn pentagon_far_point_outside() {
        let w = PentagonWindow::unit();
        assert!(!w.accepts(InternalCoord { x: 10.0, y: 0.0 }));
        assert!(!w.accepts(InternalCoord { x: 0.0, y: 10.0 }));
        assert!(!w.accepts(InternalCoord { x: -10.0, y: -10.0 }));
    }

    #[test]
    fn fourier_at_zero_is_area() {
        let w = PentagonWindow::unit();
        let (re, im) = w.fourier_transform(0.0, 0.0);
        assert!(
            (re - w.area()).abs() < 1e-10,
            "FT(0) should equal area, got {}",
            re
        );
        assert!(im.abs() < 1e-10);
    }

    #[test]
    fn fourier_intensity_nonnegative() {
        let w = PentagonWindow::unit();
        for &kx in &[-3.0, -1.0, 0.0, 0.5, 2.0, 5.0] {
            for &ky in &[-2.0, -0.5, 0.0, 1.0, 3.0] {
                let i = w.diffraction_intensity(kx, ky);
                assert!(i >= 0.0, "intensity at ({},{}) = {}", kx, ky, i);
            }
        }
    }

    #[test]
    fn fourier_intensity_at_zero_is_area_squared() {
        let w = PentagonWindow::unit();
        let i = w.diffraction_intensity(0.0, 0.0);
        let a = w.area();
        assert!(
            (i - a * a).abs() < 1e-8,
            "I(0) = {} vs area² = {}",
            i,
            a * a
        );
    }

    #[test]
    fn penrose_patch_nonempty() {
        let w = PentagonWindow::unit();
        let patch = penrose_patch(&w, 5);
        assert!(!patch.is_empty(), "patch should be non-empty");
        // All accepted points must be valid lattice coordinates.
        for c in &patch {
            assert!(c.as_array().iter().sum::<i32>() == 0);
        }
    }

    #[test]
    fn penrose_patch_density_reasonable() {
        let w = PentagonWindow::unit();
        let patch = penrose_patch(&w, 8);
        // A Penrose tiling should have positive but not overwhelming density.
        // root_radius=8 → 17⁴ ≈ 83k candidates, accepted should be a fraction.
        assert!(patch.len() > 100, "patch too small: {}", patch.len());
        assert!(patch.len() < 50000, "patch too large: {}", patch.len());
    }

    #[test]
    fn penrose_patch_points_in_window() {
        let w = PentagonWindow::unit();
        let patch = penrose_patch(&w, 5);
        for c in &patch {
            assert!(
                w.accepts(c.internal()),
                "point {:?} accepted but not in window",
                c.as_array()
            );
        }
    }

    #[test]
    fn diffraction_pattern_matches_direct_sum() {
        let w = PentagonWindow::unit();
        let points: Vec<_> = penrose_patch(&w, 12)
            .iter()
            .map(|c| c.physical())
            .filter(|p| p.x.hypot(p.y) < 11.0)
            .collect();
        let k_scale = 4.0 * PI / 5.0;
        for h in [[1, -1, 0, 0, 0], [1, 0, -1, 0, 0], [1, 1, -1, -1, 0]] {
            let (mut re, mut im) = (0.0, 0.0);
            for p in &points {
                let (x, y) = {
                    let c = LatticeCoord::new(h).unwrap().physical();
                    (c.x, c.y)
                };
                let (s, c) = (k_scale * (x * p.x + y * p.y)).sin_cos();
                re += c;
                im += s;
            }
            let direct = (re * re + im * im) / (points.len() as f64).powi(2);
            let formula = diffraction_pattern(&w, &[h])[0].1 / w.area().powi(2);
            assert!(
                (direct - formula).abs() < 0.03,
                "h={h:?}: direct {direct:.3}, formula {formula:.3}"
            );
        }
    }

    #[test]
    fn diffraction_pattern_has_central_peak() {
        let w = PentagonWindow::unit();
        // Reciprocal lattice points: (0,0,0,0,0) is the central peak.
        let h_list: Vec<[i32; 5]> = vec![
            [0, 0, 0, 0, 0],
            [1, -1, 0, 0, 0],
            [0, 1, -1, 0, 0],
            [1, 0, -1, 0, 0],
        ];
        let pattern = diffraction_pattern(&w, &h_list);
        assert_eq!(pattern.len(), 4);

        // Central peak (h=0) must have the highest intensity.
        let central = pattern[0].1;
        for (i, (_, intensity, _)) in pattern.iter().enumerate() {
            assert!(
                *intensity <= central + 1e-10,
                "peak {} has intensity {} > central {}",
                i,
                intensity,
                central
            );
        }

        // Central peak intensity = area².
        let a = w.area();
        assert!(
            (central - a * a).abs() < 1e-8,
            "central peak {} vs area² {}",
            central,
            a * a
        );
    }

    #[test]
    fn conjugate_wavevector_matches_projection() {
        // The conjugate wavevector should use the same coefficients
        // as the internal projection.
        let h = [1i32, -1, 0, 0, 0];
        let (kx, ky) = conjugate_wavevector(&h);
        // For h = (1,−1,0,0,0): k⊥ = 1·ζ₀² − 1·ζ₁² = 1 − e^(4πi/5)
        let expected_x = 1.0 - COS_144;
        let expected_y = -SIN_144;
        assert!((kx - expected_x).abs() < 1e-10);
        assert!((ky - expected_y).abs() < 1e-10);
    }
}
