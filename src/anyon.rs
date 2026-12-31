//! Fibonacci anyon fusion and braiding — the golden ratio in topological
//! quantum computing.
//!
//! The Fibonacci anyon model is the simplest anyon theory with nontrivial
//! braiding. It has two particle types:
//!
//! - `1` (vacuum): the trivial anyon
//! - `τ` (Fibonacci): the nontrivial anyon
//!
//! ## Fusion rules
//!
//! ```text
//! 1 × 1 = 1
//! 1 × τ = τ
//! τ × 1 = τ
//! τ × τ = 1 + τ
//! ```
//!
//! The last rule is the golden one: fusing two τ anyons can produce
//! either vacuum or τ. The quantum dimension d_τ = φ (the golden ratio)
//! reflects this — the Hilbert space grows by φ per additional anyon.
//!
//! ## Connection to Penrose tilings
//!
//! The Fibonacci anyon model is deeply connected to aperiodic order:
//!
//! - d_τ = φ, the same ratio governing Penrose tile frequencies
//! - The fusion path Hilbert space is a Fibonacci chain (1D quasicrystal)
//!
//! ## Braiding
//!
//! The R-matrix gives the phase acquired when two anyons braid:
//!
//! ```text
//! R^{ττ}_1 = e^(−4πi/5)    (vacuum channel)
//! R^{ττ}_τ = e^(3πi/5)     (τ channel)
//! ```
//!
//! The F-matrix (recoupling) is:
//!
//! ```text
//! F^{τττ}_τ = [[φ⁻¹,    φ^(−1/2)],
//!              [φ^(−1/2),  −φ⁻¹  ]]
//! ```
//!
//! These satisfy the pentagon and hexagon equations, making the
//! Fibonacci anyon model a unitary modular tensor category — the
//! mathematical foundation of topological quantum computation.
//!
//! ## References
//!
//! - Trebst, S., Troyer, M., Wang, Z., & Ludwig, A. W. W. (2008).
//!   "A short introduction to Fibonacci anyon models." *Progress in
//!   Theoretical Physics Supplement*, 176, 384–407.
//! - Nayak, C., Simon, S. H., Stern, A., Freedman, M., & Das Sarma, S.
//!   (2008). "Non-Abelian anyons and topological quantum computation."
//!   *Reviews of Modern Physics*, 80(3), 1083.

/// Fibonacci anyon type.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FibonacciAnyon {
    /// The vacuum (trivial anyon).
    Vacuum,
    /// The Fibonacci anyon τ.
    Tau,
}

impl FibonacciAnyon {
    /// All anyon types in the theory.
    pub const ALL: [FibonacciAnyon; 2] = [FibonacciAnyon::Vacuum, FibonacciAnyon::Tau];

    /// The label used in fusion diagrams.
    pub fn label(&self) -> &'static str {
        match self {
            FibonacciAnyon::Vacuum => "1",
            FibonacciAnyon::Tau => "τ",
        }
    }

    /// Quantum dimension: d₁ = 1, d_τ = φ.
    ///
    /// The quantum dimension is the asymptotic growth rate of the
    /// fusion Hilbert space: dim(V^{τ^n}_1) ~ φⁿ. For the Fibonacci
    /// anyon, this is exactly the golden ratio.
    pub fn quantum_dimension(&self) -> f64 {
        match self {
            FibonacciAnyon::Vacuum => 1.0,
            FibonacciAnyon::Tau => PHI,
        }
    }

    /// Is this the vacuum?
    pub fn is_vacuum(&self) -> bool {
        matches!(self, FibonacciAnyon::Vacuum)
    }
}

/// The golden ratio φ = (1 + √5)/2.
///
/// Alias for `1.6180339887498948482`. This is the quantum
/// dimension of the Fibonacci anyon τ.
///
/// The value is written out rather than taken from
/// `std::f64::consts::GOLDEN_RATIO`, which is not available on this
/// crate's minimum supported Rust version.
#[allow(clippy::approx_constant, clippy::excessive_precision)]
pub const PHI: f64 = 1.6180339887498948482; // (1+sqrt(5))/2

/// Fuse two anyons: a × b → Σ_c N_{ab}^c · c.
///
/// Returns the list of possible fusion outcomes with their multiplicities.
/// For Fibonacci anyons, all multiplicities are 0 or 1.
///
/// ```text
/// 1 × 1 = 1
/// 1 × τ = τ
/// τ × 1 = τ
/// τ × τ = 1 + τ
/// ```
pub fn fuse(a: FibonacciAnyon, b: FibonacciAnyon) -> Vec<FibonacciAnyon> {
    match (a, b) {
        (FibonacciAnyon::Vacuum, x) => vec![x],
        (x, FibonacciAnyon::Vacuum) => vec![x],
        (FibonacciAnyon::Tau, FibonacciAnyon::Tau) => {
            vec![FibonacciAnyon::Vacuum, FibonacciAnyon::Tau]
        }
    }
}

/// Fusion multiplicity N_{ab}^c: 1 if c appears in a × b, 0 otherwise.
pub fn fusion_multiplicity(a: FibonacciAnyon, b: FibonacciAnyon, c: FibonacciAnyon) -> u32 {
    fuse(a, b).contains(&c) as u32
}

/// F-matrix for the Fibonacci anyon model.
///
/// The F-symbol F^{τττ}_τ recouples three τ anyons from the
/// ((ττ)τ) basis to the (τ(ττ)) basis. The two intermediate
/// channels are 1 and τ:
///
/// ```text
/// F = [[φ⁻¹,      φ^(−1/2)],
///      [φ^(−1/2),  −φ⁻¹    ]]
/// ```
///
/// This matrix is unitary and symmetric. It satisfies the pentagon
/// equation, ensuring that any sequence of recouplings gives the
/// same result.
///
/// The entries are:
/// - `F[0][0]` = φ⁻¹ = φ − 1 ≈ 0.618
/// - `F[0][1] = F[1][0]` = φ^(−1/2) ≈ 0.786
/// - `F[1][1]` = −φ⁻¹ ≈ −0.618
pub fn f_matrix() -> [[f64; 2]; 2] {
    let inv_phi = 1.0 / PHI;
    let inv_sqrt_phi = 1.0 / PHI.sqrt();
    [[inv_phi, inv_sqrt_phi], [inv_sqrt_phi, -inv_phi]]
}

/// R-matrix for the Fibonacci anyon model.
///
/// The R-symbol R^{ττ}_c gives the topological phase when two τ
/// anyons braid in the fusion channel c:
///
/// ```text
/// R^{ττ}_1 = e^(−4πi/5)   (vacuum channel)
/// R^{ττ}_τ = e^(3πi/5)    (τ channel)
/// ```
///
/// Returns (real, imaginary) pairs.
pub fn r_matrix() -> [(f64, f64); 2] {
    let angle_vacuum = -4.0 * std::f64::consts::PI / 5.0;
    let angle_tau = 3.0 * std::f64::consts::PI / 5.0;
    [
        (angle_vacuum.cos(), angle_vacuum.sin()),
        (angle_tau.cos(), angle_tau.sin()),
    ]
}

/// Verify the pentagon equation for the Fibonacci F-matrix.
///
/// Returns the largest violation over all labellings. Should be below
/// 1e-12. See [`pentagon_deviation_of`].
pub fn pentagon_deviation() -> f64 {
    pentagon_deviation_of(f_matrix())
}

/// Largest violation of the pentagon equation for a candidate F^{τττ}_τ.
///
/// All other F-symbols are 1 when the fusion rules allow them and 0
/// otherwise. The equation checked, for every labelling a…e, k, l, is
///
/// ```text
/// F(xcd;e)_{yw} F(abw;e)_{xz} = Σ_h F(abc;y)_{xh} F(ahd;e)_{yz} F(bcd;z)_{hw}
/// ```
///
/// Note that F² = I alone is not enough: every reflection satisfies it.
pub fn pentagon_deviation_of(f: [[f64; 2]; 2]) -> f64 {
    // Labels: 0 = vacuum, 1 = τ.
    let ok = |a: usize, b: usize, c: usize| {
        fusion_multiplicity(
            FibonacciAnyon::ALL[a],
            FibonacciAnyon::ALL[b],
            FibonacciAnyon::ALL[c],
        ) == 1
    };
    // F^{abc}_d from (a×b→e, e×c→d) to (b×c→g, a×g→d).
    let sym = |a: usize, b: usize, c: usize, d: usize, e: usize, g: usize| -> f64 {
        if !(ok(a, b, e) && ok(e, c, d) && ok(b, c, g) && ok(a, g, d)) {
            0.0
        } else if a == 1 && b == 1 && c == 1 && d == 1 {
            f[e][g]
        } else {
            1.0
        }
    };

    let mut max_dev = 0.0f64;
    // Nine labels, two values each: fuse (((a b) c) d) into e.
    for bits in 0..1usize << 9 {
        let [a, b, c, d, e, x, y, z, w]: [usize; 9] = std::array::from_fn(|i| (bits >> i) & 1);
        // Start tree: a×b=x, x×c=y, y×d=e. End tree: c×d=w, b×w=z, a×z=e.
        let start = ok(a, b, x) && ok(x, c, y) && ok(y, d, e);
        let end = ok(c, d, w) && ok(b, w, z) && ok(a, z, e);
        if !(start && end) {
            continue;
        }
        let short = sym(x, c, d, e, y, w) * sym(a, b, w, e, x, z);
        let long: f64 = (0..2)
            .map(|h| sym(a, b, c, y, x, h) * sym(a, h, d, e, y, z) * sym(b, c, d, z, h, w))
            .sum();
        max_dev = max_dev.max((short - long).abs());
    }
    max_dev
}

/// Count distinct fusion paths for n τ anyons fusing to vacuum.
///
/// This is the number of distinct ways to fuse n τ anyons such that
/// the total charge is vacuum. For Fibonacci anyons, this satisfies
/// the recurrence:
///
/// ```text
/// paths(n) = paths(n−1) + paths(n−2)
/// ```
///
/// with paths(0) = 1, paths(1) = 0. This is the Fibonacci sequence!
///
/// The asymptotic growth rate is φⁿ — the quantum dimension.
pub fn fusion_paths_to_vacuum(n: usize) -> usize {
    if n == 0 {
        return 1;
    }
    if n == 1 {
        return 0;
    }
    let mut a = 1usize; // paths(0)
    let mut b = 0usize; // paths(1)
    for _ in 2..=n {
        let next = a + b;
        a = b;
        b = next;
    }
    b
}

/// Count distinct fusion paths for n τ anyons fusing to τ.
///
/// Also satisfies a Fibonacci recurrence:
/// paths_to_τ(n) = paths_to_vacuum(n−1)
pub fn fusion_paths_to_tau(n: usize) -> usize {
    if n == 0 {
        return 0;
    }
    fusion_paths_to_vacuum(n - 1)
}

/// Total quantum dimension of the Fibonacci anyon model.
///
/// D = √(Σ_a d_a²) = √(1 + φ²) = √(φ + 2)
///
/// Since φ² = φ + 1, we have 1 + φ² = φ + 2.
pub fn total_quantum_dimension() -> f64 {
    (1.0 + PHI * PHI).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fusion_rules_correct() {
        assert_eq!(
            fuse(FibonacciAnyon::Vacuum, FibonacciAnyon::Vacuum),
            vec![FibonacciAnyon::Vacuum]
        );
        assert_eq!(
            fuse(FibonacciAnyon::Vacuum, FibonacciAnyon::Tau),
            vec![FibonacciAnyon::Tau]
        );
        assert_eq!(
            fuse(FibonacciAnyon::Tau, FibonacciAnyon::Vacuum),
            vec![FibonacciAnyon::Tau]
        );
        assert_eq!(
            fuse(FibonacciAnyon::Tau, FibonacciAnyon::Tau),
            vec![FibonacciAnyon::Vacuum, FibonacciAnyon::Tau]
        );
    }

    #[test]
    fn quantum_dimension_is_golden_ratio() {
        let d = FibonacciAnyon::Tau.quantum_dimension();
        let expected = (1.0 + 5.0f64.sqrt()) / 2.0;
        assert!((d - expected).abs() < 1e-15);
        assert_eq!(FibonacciAnyon::Vacuum.quantum_dimension(), 1.0);
    }

    #[test]
    fn f_matrix_is_unitary() {
        let f = f_matrix();
        // F · F^T = I
        let mut product = [[0.0f64; 2]; 2];
        for (i, row) in product.iter_mut().enumerate() {
            for (j, entry) in row.iter_mut().enumerate() {
                for (k, &fk) in f[i].iter().enumerate() {
                    *entry += fk * f[j][k]; // F · F^T
                }
            }
        }
        for (i, row) in product.iter().enumerate() {
            for (j, &entry) in row.iter().enumerate() {
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (entry - expected).abs() < 1e-12,
                    "F·F^T[{}][{}] = {}, expected {}",
                    i,
                    j,
                    entry,
                    expected
                );
            }
        }
    }

    #[test]
    fn pentagon_rejects_other_involutions() {
        assert!(pentagon_deviation() < 1e-12);
        // Both square to the identity; neither solves the pentagon.
        let h = std::f64::consts::FRAC_1_SQRT_2;
        assert!(pentagon_deviation_of([[h, h], [h, -h]]) > 0.1);
        assert!(pentagon_deviation_of([[1.0, 0.0], [0.0, 1.0]]) > 0.1);
    }

    #[test]
    fn f_matrix_is_symmetric() {
        let f = f_matrix();
        assert_eq!(f[0][1], f[1][0]);
    }

    #[test]
    fn f_matrix_golden_ratio_entries() {
        let f = f_matrix();
        let inv_phi = 1.0 / ((1.0 + 5.0f64.sqrt()) / 2.0);
        assert!((f[0][0] - inv_phi).abs() < 1e-15, "F[0][0] should be φ⁻¹");
        assert!(
            (f[0][1] - inv_phi.sqrt()).abs() < 1e-15,
            "F[0][1] should be φ^(−1/2)"
        );
        assert!((f[1][1] + inv_phi).abs() < 1e-15, "F[1][1] should be −φ⁻¹");
    }

    #[test]
    fn r_matrix_unit_modulus() {
        let r = r_matrix();
        for (i, &(re, im)) in r.iter().enumerate() {
            let modulus = (re * re + im * im).sqrt();
            assert!(
                (modulus - 1.0).abs() < 1e-12,
                "R[{}] modulus = {}, expected 1",
                i,
                modulus
            );
        }
    }

    #[test]
    fn r_matrix_angles_correct() {
        let r = r_matrix();
        // R^{ττ}_1 = e^(−4πi/5)
        let angle_vac = r[0].1.atan2(r[0].0);
        let expected_vac = -4.0 * std::f64::consts::PI / 5.0;
        assert!((angle_vac - expected_vac).abs() < 1e-12);

        // R^{ττ}_τ = e^(3πi/5)
        let angle_tau = r[1].1.atan2(r[1].0);
        let expected_tau = 3.0 * std::f64::consts::PI / 5.0;
        assert!((angle_tau - expected_tau).abs() < 1e-12);
    }

    #[test]
    fn pentagon_equation_satisfied() {
        let dev = pentagon_deviation();
        assert!(
            dev < 1e-12,
            "pentagon equation violated: max deviation = {}",
            dev
        );
    }

    #[test]
    fn fusion_paths_are_fibonacci() {
        // paths_to_vacuum(n) follows the Fibonacci sequence
        assert_eq!(fusion_paths_to_vacuum(0), 1); // trivial
        assert_eq!(fusion_paths_to_vacuum(1), 0); // τ can't fuse to vacuum
        assert_eq!(fusion_paths_to_vacuum(2), 1); // τ×τ → 1
        assert_eq!(fusion_paths_to_vacuum(3), 1); // τ×τ×τ → τ → ... wait
        assert_eq!(fusion_paths_to_vacuum(4), 2);
        assert_eq!(fusion_paths_to_vacuum(5), 3);
        assert_eq!(fusion_paths_to_vacuum(6), 5);
        assert_eq!(fusion_paths_to_vacuum(7), 8);
        // Fibonacci sequence confirmed
    }

    #[test]
    fn fusion_paths_growth_rate_is_phi() {
        // paths(n+1)/paths(n) → φ as n → ∞
        let n = 30;
        let p_n = fusion_paths_to_vacuum(n) as f64;
        let p_n1 = fusion_paths_to_vacuum(n + 1) as f64;
        let ratio = p_n1 / p_n;
        let phi = (1.0 + 5.0f64.sqrt()) / 2.0;
        assert!(
            (ratio - phi).abs() < 1e-10,
            "growth rate {} not near φ = {}",
            ratio,
            phi
        );
    }

    #[test]
    fn total_quantum_dimension() {
        let d = super::total_quantum_dimension();
        // D = √(1 + φ²) = √(φ + 2)
        let phi = (1.0 + 5.0f64.sqrt()) / 2.0;
        let expected = (phi + 2.0).sqrt();
        assert!(
            (d - expected).abs() < 1e-12,
            "D = {}, expected {}",
            d,
            expected
        );
    }

    #[test]
    fn fusion_multiplicity_correct() {
        assert_eq!(
            fusion_multiplicity(
                FibonacciAnyon::Tau,
                FibonacciAnyon::Tau,
                FibonacciAnyon::Vacuum
            ),
            1
        );
        assert_eq!(
            fusion_multiplicity(
                FibonacciAnyon::Tau,
                FibonacciAnyon::Tau,
                FibonacciAnyon::Tau
            ),
            1
        );
        assert_eq!(
            fusion_multiplicity(
                FibonacciAnyon::Vacuum,
                FibonacciAnyon::Vacuum,
                FibonacciAnyon::Tau
            ),
            0
        );
    }
}
