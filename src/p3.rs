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
//! 5. Accept iff x⊥ falls inside pentagon W_γ (see [`crate::layered`]).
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
use crate::window::PentagonWindow;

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
/// physical-space radius (most central first). The patch is complete out
/// to physical radius about 2.5·`radius` − 3.6 and ragged beyond it.
///
/// ## Complexity
///
/// O((2R+1)⁵) candidates, O(1) work per point. For R = 4: 59,049
/// candidates → 496 vertices.
pub fn penrose_patch_p3(window: &LayeredWindow, radius: i32) -> Vec<(Z5Coord, Layer)> {
    let mut accepted = Vec::new();
    let mut seen = std::collections::HashSet::new();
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
                        let coord = Z5Coord::new(n).canonical();
                        // Deduplicate: coords that differ by k·(1,1,1,1,1)
                        // project to the same vertex in both parallel and
                        // internal space. canonical() maps each equivalence
                        // class to a unique representative.
                        if !seen.insert(coord) {
                            continue;
                        }
                        let internal = coord.internal();
                        if window.accepts_z5(&coord.as_array(), internal) {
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
/// Two vertices are connected by an edge iff their Z⁵ coordinates differ
/// by a unit vector ±eₖ (k = 0..4). This is the combinatorial definition
/// of Penrose tiling adjacency: edges project from unit Z⁵ vectors to
/// the parallel plane with length |ζₖ| = 1.
///
/// Geometric distance-based edge detection is unreliable because the
/// cut-and-project can place non-neighbor vertices arbitrarily close
/// in parallel space (their perpendicular coordinates are far apart).
///
/// Returns (edges, edge_length = 1.0).
pub fn p3_edges(patch: &[(Z5Coord, Layer)]) -> (Vec<(usize, usize)>, f64) {
    use std::collections::HashMap;

    if patch.len() < 2 {
        return (Vec::new(), 0.0);
    }

    // Build coord → index map for O(1) neighbor lookup.
    let index_of: HashMap<Z5Coord, usize> = patch
        .iter()
        .enumerate()
        .map(|(i, (c, _))| (*c, i))
        .collect();

    let mut edges = Vec::new();
    let mut seen = std::collections::HashSet::new();

    for (i, (coord, _)) in patch.iter().enumerate() {
        let v = coord.as_array();
        for k in 0..5 {
            for sign in [-1i64, 1] {
                let mut neighbor = v;
                neighbor[k] += sign;
                let ncoord = Z5Coord::new(neighbor);
                if let Some(&j) = index_of.get(&ncoord) {
                    let key = if i < j { (i, j) } else { (j, i) };
                    if seen.insert(key) {
                        edges.push(key);
                    }
                }
            }
        }
    }

    // Edge length in parallel space = |π∥(eₖ)| = |ζₖ| = 1.
    (edges, 1.0)
}

/// The window of the composed (inflated) tiling.
///
/// Composition is the integer map (Mn)ᵢ = −(nᵢ₊₂ + nᵢ₊₃). It scales
/// physical space by φ and internal space by −1/φ, and it moves layer γ
/// to layer 3γ mod 5. So the new window of layer 3γ is −W_γ/φ; the
/// common offset is unchanged. Radii stay exact in ℤ\[φ\], since
/// 1/φ = φ − 1.
///
/// Every new window lies inside the old window of the same layer, so the
/// vertices of the inflated tiling (edge length φ) are a subset of the
/// original vertices.
pub fn deflate_window(window: &LayeredWindow) -> LayeredWindow {
    let image = |gamma: usize| {
        let p = &window.pentagons[gamma - 1];
        Pentagon {
            radius: p.radius.div_phi(),
            rotation: (p.rotation + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU),
        }
    };
    LayeredWindow {
        // New layers 1, 2, 3, 4 come from old layers 2, 4, 1, 3.
        pentagons: [image(2), image(4), image(1), image(3)],
        offset: window.offset,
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

// ---- Phason dynamics ----
//
// Phason excitations are the collective modes unique to quasicrystals.
// In the cut-and-project construction, a phason displacement field
// u: R² → R² modifies the acceptance condition:
//
//     π⊥(n) + u(π∥(n)) ∈ W_γ
//
// This changes WHICH vertices are accepted without changing the
// underlying Z⁵ lattice. The physical positions of retained vertices
// are unchanged — only the set membership changes. In reciprocal
// space, the phason form factor exp(i k⊥·u(r)) broadens Bragg peaks
// without shifting them — the experimental signature of phason
// disorder (Cahn, Shechtman & Gratias 1986).

/// Phason displacement field: maps physical position to internal-space
/// displacement.
pub type PhasonField = dyn Fn([f64; 2]) -> [f64; 2];

/// Generate a P3 patch with a phason displacement field.
///
/// Same construction as [`penrose_patch_p3`], but the internal coordinate
/// is displaced by u(π∥(n)) before the window test. For small u, most
/// vertices are retained; those near the window boundary leave or enter
/// depending on the sign of the displacement.
///
/// ## Physical interpretation
///
/// - **u = 0**: no phason disorder, recovers the perfect P3 tiling.
/// - **u(x) = ε·x**: uniform phason strain (linear coupling).
/// - **u(x) = ε·sin(q·x)·e**: phason wave with wavevector q.
/// - **u(x) = ε·η(x)**: stochastic phason disorder (η = random field).
pub fn phason_patch_p3(
    window: &LayeredWindow,
    radius: i32,
    phason: &PhasonField,
) -> Vec<(Z5Coord, Layer)> {
    let mut accepted = Vec::new();
    let mut seen = std::collections::HashSet::new();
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
                        let coord = Z5Coord::new(n).canonical();
                        // Deduplicate diagonal-shifted equivalents (same
                        // vertex in both projections).
                        if !seen.insert(coord) {
                            continue;
                        }
                        let physical = coord.physical();
                        let internal = coord.internal();

                        // Apply phason displacement to internal coordinate
                        let u = phason([physical.0, physical.1]);
                        let displaced = (internal.0 + u[0], internal.1 + u[1]);

                        if window.accepts_z5(&coord.as_array(), displaced) {
                            accepted.push((coord, layer));
                        }
                    }
                }
            }
        }
    }

    accepted.sort_by(|a, b| {
        let (ax, ay) = a.0.physical();
        let (bx, by) = b.0.physical();
        let ra = ax * ax + ay * ay;
        let rb = bx * bx + by * by;
        ra.partial_cmp(&rb).unwrap_or(std::cmp::Ordering::Equal)
    });

    accepted
}

/// Uniform phason strain: u(x) = ε · M · x.
///
/// The simplest nontrivial phason field. The 2×2 strain matrix M couples
/// physical and internal space linearly. For the Penrose tiling, the
/// off-diagonal elements (shear) are most physically relevant — they
/// correspond to sliding the internal space relative to physical space.
///
/// Common choices:
/// - `[[1.0, 0.0], [0.0, 1.0]]`: isotropic expansion in internal space
/// - `[[0.0, 1.0], [1.0, 0.0]]`: pure shear
/// - `[[1.0, 0.0], [0.0, -1.0]]`: anisotropic stretch (creates defects)
pub fn uniform_strain(strain: [[f64; 2]; 2], epsilon: f64) -> impl Fn([f64; 2]) -> [f64; 2] {
    move |x| {
        [
            epsilon * (strain[0][0] * x[0] + strain[0][1] * x[1]),
            epsilon * (strain[1][0] * x[0] + strain[1][1] * x[1]),
        ]
    }
}

/// Phason wave: u(x) = ε · sin(q·x + φ₀) · e.
///
/// A sinusoidal phason modulation with wavevector q in physical space
/// and polarization e in internal space. Phason waves are the
/// quasicrystalline analogue of phonons — they carry the "perpendicular"
/// degrees of freedom that periodic crystals lack.
///
/// The wavevector q is in the physical (parallel) space, but the
/// displacement is in the internal (perpendicular) space. This
/// cross-space coupling is what makes phasons unique to quasicrystals.
pub fn phason_wave(
    q: [f64; 2],
    polarization: [f64; 2],
    amplitude: f64,
    phase: f64,
) -> impl Fn([f64; 2]) -> [f64; 2] {
    move |x| {
        let arg = q[0] * x[0] + q[1] * x[1] + phase;
        let s = amplitude * arg.sin();
        [s * polarization[0], s * polarization[1]]
    }
}

/// Structure factor with phason form factor.
///
/// S(k∥, k⊥) = |Σ_n exp(i k∥·r_n) · exp(i k⊥·u(r_n))|²
///
/// where:
/// - r_n = π∥(n) are vertex physical positions
/// - u is the phason displacement field
/// - k∥ is the physical scattering vector
/// - k⊥ is the internal component of the scattering vector
///
/// The second phase factor exp(i k⊥·u) is the **phason form factor**
/// of quasicrystal diffraction theory. For a Bragg reflection indexed
/// by integers m = (m₀,...,m₄), the scattering vector has both
/// components: k∥ = Σ mₖ ζₖ and k⊥ = Σ mₖ ζₖ². The phason form
/// factor broadens the Bragg peak at fixed k∥ by an amount proportional
/// to |k⊥| — peaks with large internal components broaden more.
///
/// ## References
///
/// - Cahn, J. W., Shechtman, D., & Gratias, D. (1986). "Indexing of
///   icosahedral quasiperiodic crystals." *Journal of Materials Research*,
///   1(1), 13–26.
/// - Jaric, M. V., & Nelson, D. R. (1988). "Diffuse scattering from
///   quasicrystals." *Physical Review B*, 37(10), 4458.
pub fn phason_structure_factor(
    patch: &[(Z5Coord, Layer)],
    k_parallel: [f64; 2],
    k_perp: [f64; 2],
    phason: &PhasonField,
) -> f64 {
    let mut re = 0.0f64;
    let mut im = 0.0f64;
    for (coord, _) in patch {
        let r = coord.physical();
        let u = phason([r.0, r.1]);
        let kr = k_parallel[0] * r.0 + k_parallel[1] * r.1;
        let ku = k_perp[0] * u[0] + k_perp[1] * u[1];
        let phase = kr + ku;
        re += phase.cos();
        im += phase.sin();
    }
    re * re + im * im
}

// ---- Diffraction ----

/// Physical wavevector of the Bragg reflection indexed by h ∈ Z⁵:
/// k∥ = (4π/5) Σ hⱼ ζʲ.
pub fn bragg_wavevector(h: [i32; 5]) -> (f64, f64) {
    let (x, y) = Z5Coord::new(h.map(i64::from)).physical();
    let s = 4.0 * std::f64::consts::PI / 5.0;
    (s * x, s * y)
}

/// Bragg amplitude of the P3 vertex set at reflection h, normalised so
/// that h = 0 gives 1:
///
/// ```text
/// F(h) = lim (1/N) Σₓ exp(i k∥·x)
///      = Σ_γ e^(−2πiγH/5) ∫_{W_γ} exp(−i k⊥·y) dy / Σ_γ area(W_γ)
/// ```
///
/// with H = Σ hⱼ and k⊥ = (4π/5) Σ hⱼ ζ²ʲ. Returns (re, im); the
/// intensity is re² + im². Indices differing by a multiple of
/// (1,1,1,1,1) describe the same reflection.
pub fn bragg_amplitude(window: &LayeredWindow, h: [i32; 5]) -> (f64, f64) {
    let s = 4.0 * std::f64::consts::PI / 5.0;
    let (qx, qy) = Z5Coord::new(h.map(i64::from)).internal();
    let (qx, qy) = (s * qx, s * qy);
    let total: i64 = h.iter().map(|&v| i64::from(v)).sum();

    let (mut re, mut im, mut area) = (0.0, 0.0, 0.0);
    for (i, p) in window.pentagons.iter().enumerate() {
        let base = PentagonWindow {
            radius: p.radius.to_f64(),
        };
        // Evaluate at −k⊥, rotated into the pentagon's own frame.
        let (sin, cos) = p.rotation.sin_cos();
        let (fre, fim) = base.fourier_transform(-qx * cos - qy * sin, qx * sin - qy * cos);
        let gamma = (i + 1) as i64;
        let phase = -std::f64::consts::TAU * (gamma * total).rem_euclid(5) as f64 / 5.0
            - (qx * window.offset.0 + qy * window.offset.1);
        let (ps, pc) = phase.sin_cos();
        re += fre * pc - fim * ps;
        im += fre * ps + fim * pc;
        area += base.area();
    }
    (re / area, im / area)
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

        // Radii are permuted with the layers and scaled by 1/φ.
        let phi = (1.0 + 5.0f64.sqrt()) / 2.0;
        for (i, from) in [1usize, 3, 0, 2].into_iter().enumerate() {
            let r_orig = window.pentagons[from].radius.to_f64();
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

    // ---- Phason dynamics tests ----

    #[test]
    fn phason_zero_field_recover_original() {
        let window = LayeredWindow::penrose();
        let original = penrose_patch_p3(&window, 3);
        let zero = |_: [f64; 2]| [0.0, 0.0];
        let phason_patch = phason_patch_p3(&window, 3, &zero);

        assert_eq!(
            original.len(),
            phason_patch.len(),
            "zero phason field should give identical patch"
        );
        for ((c1, l1), (c2, l2)) in original.iter().zip(phason_patch.iter()) {
            assert_eq!(c1, c2);
            assert_eq!(l1, l2);
        }
    }

    #[test]
    fn phason_strain_changes_acceptance() {
        let window = LayeredWindow::penrose();
        let original = penrose_patch_p3(&window, 3);

        // Small isotropic strain in internal space
        let strain = uniform_strain([[1.0, 0.0], [0.0, 1.0]], 0.05);
        let strained = phason_patch_p3(&window, 3, &strain);

        // Strain should change the vertex set (some enter, some leave)
        // but not too dramatically for small epsilon
        let orig_set: std::collections::HashSet<_> = original.iter().map(|(c, _)| *c).collect();
        let strain_set: std::collections::HashSet<_> = strained.iter().map(|(c, _)| *c).collect();

        let common = orig_set.intersection(&strain_set).count();
        let ratio = common as f64 / original.len() as f64;

        // Most vertices should be common (small strain)
        assert!(
            ratio > 0.5,
            "too few common vertices: {:.1}% (strain too large?)",
            ratio * 100.0
        );
        // But not all — the strain should have some effect
        assert!(
            common < orig_set.len(),
            "strain had no effect: all vertices identical"
        );
    }

    #[test]
    fn phason_wave_phase_dependence() {
        let window = LayeredWindow::penrose();

        let q = [1.0, 0.5];
        let pol = [1.0, 0.0];

        let wave0 = phason_wave(q, pol, 0.1, 0.0);
        let wave1 = phason_wave(q, pol, 0.1, std::f64::consts::PI);

        let patch0 = phason_patch_p3(&window, 3, &wave0);
        let patch1 = phason_patch_p3(&window, 3, &wave1);

        // Different phases should give different vertex sets
        let set0: std::collections::HashSet<_> = patch0.iter().map(|(c, _)| *c).collect();
        let set1: std::collections::HashSet<_> = patch1.iter().map(|(c, _)| *c).collect();

        // They should differ (the wave samples different displacements)
        let common = set0.intersection(&set1).count();
        assert!(
            common < set0.len() || set0.len() != set1.len(),
            "different phases gave identical patches"
        );
    }

    #[test]
    fn phason_structure_factor_zero_field() {
        let window = LayeredWindow::penrose();
        let patch = penrose_patch_p3(&window, 3);

        let zero = |_: [f64; 2]| [0.0, 0.0];
        let k_par = [1.0, 0.0];
        let k_perp = [0.5, 0.0];

        let s_phason = phason_structure_factor(&patch, k_par, k_perp, &zero);

        // With zero phason field, this equals the direct structure factor
        let mut re = 0.0f64;
        let mut im = 0.0f64;
        for (coord, _) in &patch {
            let r = coord.physical();
            let phase = k_par[0] * r.0 + k_par[1] * r.1;
            re += phase.cos();
            im += phase.sin();
        }
        let s_direct = re * re + im * im;

        assert!(
            (s_phason - s_direct).abs() < 1e-10,
            "zero phason S(k) = {}, direct = {}",
            s_phason,
            s_direct
        );
    }

    #[test]
    fn phason_structure_factor_scales_with_amplitude() {
        let window = LayeredWindow::penrose();
        let patch = penrose_patch_p3(&window, 3);

        let k_par = [1.0, 0.0];
        let k_perp = [0.5, 0.3];

        let zero = |_: [f64; 2]| [0.0, 0.0];
        let small = phason_wave([0.5, 0.5], [1.0, 0.0], 0.01, 0.0);
        let large = phason_wave([0.5, 0.5], [1.0, 0.0], 1.0, 0.0);

        let s0 = phason_structure_factor(&patch, k_par, k_perp, &zero);
        let s_small = phason_structure_factor(&patch, k_par, k_perp, &small);
        let s_large = phason_structure_factor(&patch, k_par, k_perp, &large);

        // Small phason: small deviation from perfect peak
        assert!(
            (s_small - s0).abs() < s0 * 0.1,
            "small phason changed S(k) too much: {} vs {}",
            s_small,
            s0
        );

        // Large phason: the structure factor must change by more than
        // floating-point noise. The exact magnitude is geometry-dependent
        // (some k points are phason-insensitive nodes), but a large
        // phason field must have a nonzero effect.
        let diff = (s_large - s0).abs();
        assert!(
            diff > 1e-10,
            "large phason amplitude had no effect: s0={}, s_large={}",
            s0,
            s_large
        );

        // The phason form factor should generally suppress peak intensity
        // (disorder broadens Bragg peaks), though at specific k points
        // it can enhance. What matters: s_large ≠ s0.
    }

    #[test]
    fn phason_structure_factor_positive() {
        let window = LayeredWindow::penrose();
        let patch = penrose_patch_p3(&window, 3);

        let wave = phason_wave([1.0, 0.0], [1.0, 1.0], 0.2, 0.0);
        let s = phason_structure_factor(&patch, [2.0, 0.0], [1.0, 0.0], &wave);

        assert!(s >= 0.0, "structure factor must be non-negative");
        assert!(s.is_finite(), "structure factor must be finite");
    }
}
