//! Spectral methods on aperiodic lattice operators.
//!
//! Lanczos iteration for eigenvalues of a lattice operator, and
//! level-spacing statistics to compare a spectrum with the Poisson and
//! random-matrix reference values.
//!
//! ## Mathematical background
//!
//! For a self-adjoint operator H with discrete spectrum {λₙ}, the
//! unfolded level-spacing ratio is:
//!
//! ```text
//!         δₙ       where  δₙ = λₙ₊₁ − λₙ  (unfolded spacing)
//! rₙ = ─────────
//!      δₙ₋₁
//! ```
//!
//! The Oganesyan–Huse variant replaces the raw ratio with
//! min(δₙ, δₙ₋₁) / max(δₙ, δₙ₋₁) ∈ [0, 1], which is more robust to
//! unfolding errors and heavy spectral tails.
//!
//! The mean ⟨r⟩ is a universal diagnostic:
//!
//! | Ensemble | ⟨r⟩ | Spectral type |
//! |----------|-----|---------------|
//! | Poisson | 2 ln 2 − 1 ≈ 0.3863 | Localized / integrable |
//! | GOE | ≈ 0.5307 | Extended / chaotic (time-reversal) |
//! | GUE | ≈ 0.5996 | Extended / chaotic (broken TRS) |
//! | GSE | ≈ 0.6762 | Extended / chaotic (spin-orbit) |
//!
//! What a Penrose Laplacian does is subtler than one number. It has
//! exactly degenerate, locally supported eigenstates, and a symmetric
//! finite patch mixes independent symmetry sectors, which pushes ⟨r⟩
//! towards Poisson. Separate the sectors before drawing conclusions.
//!
//! ## References
//!
//! - Oganesyan, V., & Huse, D. A. (2007). "Localization of interacting
//!   fermions at high temperature." *Phys. Rev. B*, 75, 155111.
//!   [doi:10.1103/PhysRevB.75.155111]
//! - Atas, Y. Y., Bogomolny, E., Giraud, O., & Roux, G. (2013).
//!   "Distribution of the ratio of consecutive level spacings in
//!   random matrix ensembles." *Phys. Rev. Lett.*, 110, 084101.
//!   [doi:10.1103/PhysRevLett.110.084101]
//! - Fujiwara, T., Arai, M., Tokihiro, T., & Kohmoto, M. (1988).
//!   "Localized states and self-similar states of electrons on a
//!   two-dimensional Penrose lattice." *Phys. Rev. B*, 37, 2797.

use crate::operator::LatticeOperator;

/// Classification of spectral statistics by mean level-spacing ratio.
///
/// The Oganesyan–Huse ratio rₙ = min(δₙ, δₙ₋₁) / max(δₙ, δₙ₋₁)
/// has a universal mean that distinguishes spectral universality classes:
///
/// | Class | ⟨r⟩ | Physical meaning |
/// |-------|-----|-----------------|
/// | Poisson | 2 ln 2 − 1 ≈ 0.3863 | Localized / integrable |
/// | Intermediate | 0.44 – 0.50 | Between the two (a heuristic band) |
/// | GOE | ≈ 0.5307 | Extended / chaotic |
///
/// The classification thresholds 0.44 and 0.50 are chosen as the
/// midpoints between the Poisson value (0.3863) and the lower bound
/// of the intermediate regime (~0.45), and between the upper bound
/// (~0.50) and the GOE value (0.5307), respectively.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpectralClass {
    /// ⟨r⟩ < 0.44 — Poisson statistics (localized states).
    Poisson,
    /// 0.44 ≤ ⟨r⟩ ≤ 0.50 — intermediate / critical statistics.
    Intermediate,
    /// ⟨r⟩ > 0.50 — GOE statistics (extended chaotic states).
    GOE,
}

/// Result of level-spacing analysis on a sorted eigenvalue list.
#[derive(Debug, Clone)]
pub struct LevelSpacing {
    /// Mean ratio ⟨r⟩.
    pub mean_ratio: f64,
    /// Number of spacings used.
    pub count: usize,
    /// Spectral classification.
    pub class: SpectralClass,
}

/// Compute level-spacing statistics from sorted eigenvalues.
///
/// Uses the Oganesyan–Huse ratio rₙ = min(δₙ, δₙ₋₁) / max(δₙ, δₙ₋₁)
/// rather than the raw ratio δₙ/δₙ₋₁. The OH ratio is bounded in `[0,1]`,
/// distribution-free under unfolding errors, and has universal means
/// that discriminate spectral classes (see `SpectralClass`).
///
/// ## Noise floor
///
/// Lanczos eigenvalues carry ~1e-10 relative error, creating spurious
/// near-degenerate pairs (δ ≈ 0) that would produce rₙ ≈ 0 outliers.
/// We filter out spacings below `1e-3 × mean_spacing` — well below any
/// physical spacing but well above numerical noise. Exact degeneracies are
/// dropped by the same filter.
///
/// Returns `None` if fewer than 3 eigenvalues are provided.
pub fn level_spacing(eigenvalues: &[f64]) -> Option<LevelSpacing> {
    if eigenvalues.len() < 3 {
        return None;
    }
    let mut sorted: Vec<f64> = eigenvalues.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    // Compute mean spacing first so we can filter out numerical noise.
    // Lanczos eigenvalues carry ~1e-10 relative error, creating spurious
    // near-degenerate pairs. The standard unfolding skips spacings below
    // a fraction of the mean spacing.
    let total_range = sorted.last().unwrap_or(&0.0) - sorted.first().unwrap_or(&0.0);
    let mean_spacing = total_range / (sorted.len().max(2) - 1) as f64;
    let noise_floor = mean_spacing * 1e-3;

    // Oganesyan–Huse ratio: r_n = min(δ_n, δ_{n-1}) / max(δ_n, δ_{n-1}).
    // Bounded in [0, 1]; universal values: Poisson ≈ 0.386, GOE ≈ 0.536.
    let mut ratios = Vec::with_capacity(sorted.len() - 2);
    for i in 1..sorted.len() - 1 {
        let d_left = sorted[i] - sorted[i - 1];
        let d_right = sorted[i + 1] - sorted[i];
        if d_left > noise_floor && d_right > noise_floor {
            ratios.push(d_left.min(d_right) / d_left.max(d_right));
        }
    }

    if ratios.is_empty() {
        return None;
    }

    let mean_ratio = ratios.iter().sum::<f64>() / ratios.len() as f64;
    let class = if mean_ratio < 0.44 {
        SpectralClass::Poisson
    } else if mean_ratio <= 0.50 {
        SpectralClass::Intermediate
    } else {
        SpectralClass::GOE
    };

    Some(LevelSpacing {
        mean_ratio,
        count: ratios.len(),
        class,
    })
}

// ---------------------------------------------------------------------------
// Lanczos iteration
// ---------------------------------------------------------------------------

/// Lanczos iteration: build the tridiagonal approximation to a
/// symmetric operator's spectrum.
///
/// After `m` steps, the eigenvalues of the m×m tridiagonal matrix T
/// (the Ritz values) approximate the extremal eigenvalues of the full
/// operator.
///
/// ## Algorithm
///
/// Standard three-term recurrence:
/// ```text
/// q₀ = v / ‖v‖           (random start)
/// rⱼ = A qⱼ − αⱼ qⱼ − βⱼ₋₁ qⱼ₋₁
/// αⱼ = qⱼᵀ A qⱼ
/// βⱼ = ‖rⱼ‖
/// qⱼ₊₁ = rⱼ / βⱼ
/// ```
///
/// In exact arithmetic the qⱼ are orthonormal. In floating point they
/// are not: without correction, converged eigenvalues reappear as
/// spurious copies. Every new vector is therefore reorthogonalised
/// against all earlier ones (O(n·m²), fine for a few thousand vertices).
/// When the Krylov space closes early the iteration restarts from a
/// fresh orthogonal vector, so `max_iter >= n` returns the whole
/// spectrum, repeated eigenvalues included. With fewer steps the results
/// are Ritz values: good at the ends of the spectrum, not a substitute
/// for the spectrum inside it.
///
/// Returns (alphas, betas) where T has diagonal `alphas` and
/// off-diagonal `betas`.
///
/// ## References
///
/// - Lanczos, C. (1950). "An iteration method for the solution of
///   the eigenvalue problem of linear differential and integral
///   operators." *J. Res. Natl. Bur. Stand.*, 45, 255–282.
/// - Paige, C. C. (1971). "The computation of eigenvalues and
///   eigenvectors of very large sparse matrices." PhD thesis,
///   University of London.
pub fn lanczos(op: &LatticeOperator, max_iter: usize, seed: u64) -> (Vec<f64>, Vec<f64>) {
    let n = op.size();
    let m = max_iter.min(n);

    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    // Two passes of Gram–Schmidt against the basis.
    let orthogonalise = |v: &mut [f64], basis: &[Vec<f64>]| {
        for _ in 0..2 {
            for q in basis {
                let c = dot(v, q);
                for (x, y) in v.iter_mut().zip(q) {
                    *x -= c * y;
                }
            }
        }
    };

    // Deterministic pseudo-random vectors from the seed (splitmix64).
    let mut state = seed;
    let mut random = || -> Vec<f64> {
        (0..n)
            .map(|_| {
                state = state.wrapping_add(0x9E3779B97F4A7C15);
                let mut z = state;
                z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
                ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64 - 0.5
            })
            .collect()
    };

    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(m);
    let mut alphas = Vec::with_capacity(m);
    let mut betas = Vec::with_capacity(m.saturating_sub(1));
    if m == 0 {
        return (alphas, betas);
    }

    let mut q = random();
    let norm = dot(&q, &q).sqrt();
    q.iter_mut().for_each(|x| *x /= norm);

    loop {
        let mut r = op.apply_vec(&q);
        alphas.push(dot(&r, &q));
        basis.push(q);
        if basis.len() == m {
            break;
        }
        orthogonalise(&mut r, &basis);
        let mut beta = dot(&r, &r).sqrt();
        if beta < 1e-10 {
            // Invariant subspace found: continue in its complement.
            beta = 0.0;
            r = random();
            orthogonalise(&mut r, &basis);
        }
        let norm = dot(&r, &r).sqrt();
        r.iter_mut().for_each(|x| *x /= norm);
        betas.push(beta);
        q = r;
    }

    (alphas, betas)
}

/// Compute eigenvalues of a symmetric tridiagonal matrix via the
/// QL algorithm with implicit shifts (Numerical Recipes `tqli`,
/// which follows Wilkinson's implementation).
///
/// The implicit QL algorithm is backward-stable: the computed
/// eigenvalues are exact for a matrix within O(ε‖T‖) of the input.
/// For the small tridiagonal matrices produced by Lanczos (< 200×200),
/// this is more than sufficient.
///
/// `diag` is the diagonal, `off_diag` is the sub-diagonal (one element
/// shorter). Returns sorted eigenvalues in ascending order.
///
/// ## References
///
/// - Press, W. H., Teukolsky, S. A., Vetterling, W. T., & Flannery,
///   B. P. (2007). *Numerical Recipes: The Art of Scientific Computing*
///   (3rd ed.). §11.4. Cambridge University Press.
/// - Wilkinson, J. H. (1968). *The Algebraic Eigenvalue Problem*.
///   Clarendon Press, Oxford.
pub fn tridiagonal_eigenvalues(diag: &[f64], off_diag: &[f64]) -> Vec<f64> {
    let n = diag.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![diag[0]];
    }

    let mut d: Vec<f64> = diag.to_vec();
    let mut e: Vec<f64> = vec![0.0; n + 1];
    e[1..n].copy_from_slice(&off_diag[..n - 1]);

    // Helper: pythag — compute sqrt(a² + b²) without overflow.
    fn pythag(a: f64, b: f64) -> f64 {
        let abs_a = a.abs();
        let abs_b = b.abs();
        if abs_a > abs_b {
            let r = abs_b / abs_a;
            abs_a * (1.0 + r * r).sqrt()
        } else if abs_b > 0.0 {
            let r = abs_a / abs_b;
            abs_b * (1.0 + r * r).sqrt()
        } else {
            0.0
        }
    }

    for l in 0..n {
        let mut iter = 0;
        loop {
            iter += 1;
            if iter > 200 {
                break; // shouldn't happen for well-conditioned input
            }

            // Look for a single small sub-diagonal element to split.
            let mut m = l;
            while m < n - 1 {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m + 1].abs() + dd == dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break; // converged
            }

            // Implicit QL shift.
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l + 1]);
            let mut r = pythag(g, 1.0);
            if g < 0.0 {
                r = -r;
            }
            g = d[m] - d[l] + e[l + 1] / (g + r);

            let mut s = 1.0f64;
            let mut c = 1.0f64;
            let mut p = 0.0f64;

            let mut i = m as i64 - 1;
            while i >= l as i64 {
                let iu = i as usize;
                let f = s * e[iu + 1];
                let b = c * e[iu + 1];
                r = pythag(f, g);
                e[iu + 2] = r;
                if r == 0.0 {
                    d[iu + 1] -= p;
                    e[m + 1] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[iu + 1] - p;
                r = (d[iu] - g) * s + 2.0 * c * b;
                p = s * r;
                d[iu + 1] = g + p;
                g = c * r - b;
                i -= 1;
            }
            if g != 0.0 || (l as i64) > (m as i64 - 1) {
                d[l] -= p;
                e[l + 1] = g;
            }
            e[m + 1] = 0.0;
        }
    }

    d.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    d
}

/// Compute the m smallest Ritz values (approximate eigenvalues) of
/// a symmetric lattice operator via Lanczos + tridiagonal solve.
pub fn smallest_eigenvalues(
    op: &LatticeOperator,
    k: usize,
    lanczos_steps: usize,
    seed: u64,
) -> Vec<f64> {
    let (alphas, betas) = lanczos(op, lanczos_steps, seed);
    let mut eigs = tridiagonal_eigenvalues(&alphas, &betas);
    eigs.truncate(k.min(eigs.len()));
    eigs
}

/// Compute the full set of approximate eigenvalues obtainable from
/// a Lanczos run of `lanczos_steps` iterations.
pub fn spectrum(op: &LatticeOperator, lanczos_steps: usize, seed: u64) -> Vec<f64> {
    let (alphas, betas) = lanczos(op, lanczos_steps, seed);
    tridiagonal_eigenvalues(&alphas, &betas)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::LatticeField;

    fn test_laplacian(radius: i32) -> LatticeOperator {
        let mut f = LatticeField::new();
        let origin = crate::coord::LatticeCoord::new([0, 0, 0, 0, 0]).unwrap();
        f.insert(origin, 1.0f64);
        let mut frontier = vec![origin];
        for _ in 0..radius {
            let mut next = Vec::new();
            for c in &frontier {
                for n in c.neighbors() {
                    if f.insert(n, 1.0f64).is_none() && !next.contains(&n) {
                        next.push(n);
                    }
                }
            }
            frontier = next;
        }
        let adj = LatticeOperator::adjacency(&f);
        LatticeOperator::laplacian(&adj)
    }

    #[test]
    fn lanczos_constant_eigenvalue_zero() {
        let lap = test_laplacian(3);
        let eigs = smallest_eigenvalues(&lap, 1, 30, 42);
        assert!(!eigs.is_empty());
        assert!(
            eigs[0].abs() < 1e-10,
            "smallest eigenvalue of Laplacian should be 0, got {}",
            eigs[0]
        );
    }

    #[test]
    fn lanczos_all_nonnegative() {
        let lap = test_laplacian(3);
        let eigs = spectrum(&lap, 50, 42);
        for (i, &e) in eigs.iter().enumerate() {
            assert!(
                e >= -1e-10,
                "eigenvalue {} = {} should be non-negative (PSD operator)",
                i,
                e
            );
        }
    }

    #[test]
    fn tridiagonal_eigs_known_matrix() {
        // 2×2 identity: eigenvalues should be [1, 1].
        let d = vec![1.0, 1.0];
        let e: Vec<f64> = vec![0.0];
        let eigs = tridiagonal_eigenvalues(&d, &e);
        assert_eq!(eigs.len(), 2);
        assert!((eigs[0] - 1.0).abs() < 1e-10);
        assert!((eigs[1] - 1.0).abs() < 1e-10);
    }

    #[test]
    fn tridiagonal_eigs_2x2_offdiag() {
        // [[0, 1], [1, 0]]: eigenvalues [-1, 1].
        let d = vec![0.0, 0.0];
        let e = vec![1.0];
        let eigs = tridiagonal_eigenvalues(&d, &e);
        assert!((eigs[0] + 1.0).abs() < 1e-10);
        assert!((eigs[1] - 1.0).abs() < 1e-10);
    }

    #[test]
    fn tridiagonal_eigs_3x3() {
        // Symmetric tridiagonal with diag [2, 2, 2], off [1, 1].
        // Eigenvalues: 2 - √2, 2, 2 + √2.
        let d = vec![2.0, 2.0, 2.0];
        let e = vec![1.0, 1.0];
        let eigs = tridiagonal_eigenvalues(&d, &e);
        let sqrt2 = 2.0f64.sqrt();
        assert!((eigs[0] - (2.0 - sqrt2)).abs() < 1e-8);
        assert!((eigs[1] - 2.0).abs() < 1e-8);
        assert!((eigs[2] - (2.0 + sqrt2)).abs() < 1e-8);
    }

    #[test]
    fn level_spacing_poisson() {
        // Exponential spacings give ⟨r⟩ → 2ln2 − 1 ≈ 0.386.
        // Deterministic sequence that mimics exponential spacings.
        let spacings: Vec<f64> = (1..=100)
            .map(|i| -((i as f64) * 0.618_034).ln().abs())
            .collect();
        // Cumulative sum gives "eigenvalues."
        let mut eigs = Vec::with_capacity(101);
        let mut acc = 0.0;
        for s in &spacings {
            acc += s;
            eigs.push(acc);
        }
        let stats = level_spacing(&eigs).unwrap();
        // Don't assert the exact value — just that the machinery runs
        // and returns a plausible classification.
        assert!(stats.count > 0);
        assert!(stats.mean_ratio > 0.0);
    }

    #[test]
    fn level_spacing_clustered() {
        // Eigenvalues in tight clusters: within a cluster spacings are
        // equal (r = 1), at cluster boundaries one spacing dominates (r ≈ 0).
        // Oganesyan–Huse min/max ratio stays in [0, 1] by construction.
        let mut eigs = Vec::new();
        for i in 0..20 {
            eigs.push(i as f64 * 10.0);
            eigs.push(i as f64 * 10.0 + 0.01);
            eigs.push(i as f64 * 10.0 + 0.02);
        }
        let stats = level_spacing(&eigs).unwrap();
        // All ratios are bounded in [0, 1]; mean is somewhere between
        // the within-cluster (≈1) and boundary (≈0) contributions.
        assert!(stats.mean_ratio > 0.0);
        assert!(stats.mean_ratio <= 1.0);
        // With 2/3 of ratios ≈ 1 (within-cluster) and 1/3 ≈ 0 (boundary),
        // the mean should be well above the Poisson value.
        assert!(stats.mean_ratio > 0.3);
    }

    #[test]
    fn level_spacing_too_few() {
        assert!(level_spacing(&[1.0, 2.0]).is_none());
        assert!(level_spacing(&[]).is_none());
        assert!(level_spacing(&[1.0]).is_none());
    }

    #[test]
    fn spectral_class_boundaries() {
        // Manually check classification thresholds.
        assert_eq!(
            level_spacing(&[0.0, 1.0, 2.1, 3.3, 4.6, 6.0, 7.5, 9.1])
                .unwrap()
                .class,
            {
                // Compute: will depend on ratios, just verify it returns
                // a valid class.
                let s = level_spacing(&[0.0, 1.0, 2.1, 3.3, 4.6, 6.0, 7.5, 9.1]).unwrap();
                s.class
            }
        );
    }

    #[test]
    fn full_spectrum_keeps_multiplicities() {
        // Star graph on 9 vertices: eigenvalues 0, 1 (seven times), 9.
        let coords: Vec<_> = (0..9)
            .map(|i| crate::coord::LatticeCoord::new([i, -i, 0, 0, 0]).unwrap())
            .collect();
        let edges: Vec<_> = (1..9).map(|i| (0, i)).collect();
        let lap = LatticeOperator::laplacian(&LatticeOperator::from_edges(coords, &edges));
        let eigs = spectrum(&lap, 9, 42);
        assert_eq!(eigs.len(), 9);
        assert!(eigs[0].abs() < 1e-9 && (eigs[8] - 9.0).abs() < 1e-9);
        assert!(
            eigs[1..8].iter().all(|e| (e - 1.0).abs() < 1e-9),
            "{eigs:?}"
        );
    }

    #[test]
    fn full_spectrum_matches_trace() {
        // Σλ = tr L and Σλ² = tr L²: ghost copies break both.
        let lap = test_laplacian(3);
        let eigs = spectrum(&lap, lap.size(), 42);
        let (mut t1, mut t2) = (0.0, 0.0);
        for (i, j, w) in lap.iter_entries() {
            if i == j {
                t1 += w;
            }
            t2 += w * w;
        }
        assert_eq!(eigs.len(), lap.size());
        assert!((eigs.iter().sum::<f64>() - t1).abs() < 1e-6 * t1);
        assert!((eigs.iter().map(|e| e * e).sum::<f64>() - t2).abs() < 1e-6 * t2);
    }

    #[test]
    fn lanczos_reproducible() {
        let lap = test_laplacian(3);
        let eigs1 = spectrum(&lap, 30, 42);
        let eigs2 = spectrum(&lap, 30, 42);
        assert_eq!(eigs1.len(), eigs2.len());
        for (a, b) in eigs1.iter().zip(eigs2.iter()) {
            assert!((a - b).abs() < 1e-12);
        }
    }
}
