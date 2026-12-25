//! Penrose tile substitution — the inflation algebra.
//!
//! The Penrose rhomb tiling is self-similar under inflation by φ².
//! The substitution acts on tile counts:
//!
//! ```text
//! thick' = 2·thick + thin
//! thin'  = thick + thin
//! ```
//!
//! Matrix form: M = [2 1; 1 1], with:
//! - det(M) = 1 (unimodular — preserves the integer lattice)
//! - tr(M) = 3
//! - Eigenvalues: λ± = (3 ± √5)/2 = φ² and φ⁻² (since φ² = 1 + φ = (3+√5)/2)
//! - Perron–Frobenius eigenvalue φ² gives the inflation factor
//!
//! The ratio thick/thin converges to φ exponentially fast, because
//! the PF eigenvector of M is proportional to (φ, 1).
//!
//! ## Renormalization group interpretation
//!
//! This is a **renormalization group flow**. The substitution matrix IS
//! the RG flow of the quasicrystal. Every physical quantity computed
//! on the tiling at scale L has a counterpart at scale L/φ² via the
//! substitution. The fixed point of this flow is the infinite Penrose
//! tiling, and the approach to the fixed point is governed by the
//! subdominant eigenvalue φ⁻² ≈ 0.382.
//!
//! ## References
//!
//! - Penrose, R. (1974). "The role of aesthetics in pure and applied
//!   mathematical research." *Bulletin of the Institute of Mathematics
//!   and its Applications*, 10, 266–271.
//! - de Bruijn, N. G. (1981). §8–9.
//! - Baake & Grimm (2013). §6.2.
//! - Gähler, F., & Klitzing, R. (1997). "The diffraction pattern of
//!   self-similar tilings." In *The Mathematics of Long-Range
//!   Aperiodic Order*, NATO ASI Series C 489, 141–174.

use crate::exact::PhiInt;

/// The two Penrose rhomb prototiles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TileType {
    /// Thick rhomb (72°–144°), area ∝ sin(72°).
    Thick,
    /// Thin rhomb (36°–144°), area ∝ sin(36°).
    Thin,
}

/// Tile counts by type.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TileCounts {
    /// Number of thick rhombs.
    pub thick: u64,
    /// Number of thin rhombs.
    pub thin: u64,
}

impl TileCounts {
    /// Zero counts.
    pub fn zero() -> Self {
        Self { thick: 0, thin: 0 }
    }

    /// One thick, zero thin (the seed).
    pub fn seed() -> Self {
        Self { thick: 1, thin: 0 }
    }

    /// Total tile count.
    pub fn total(&self) -> u64 {
        self.thick + self.thin
    }

    /// Apply one inflation step.
    ///
    /// thick' = 2·thick + thin
    /// thin'  = thick + thin
    pub fn inflate(&self) -> Self {
        Self {
            thick: 2 * self.thick + self.thin,
            thin: self.thick + self.thin,
        }
    }

    /// Apply n inflation steps.
    pub fn inflate_n(&self, n: u32) -> Self {
        let mut c = *self;
        for _ in 0..n {
            c = c.inflate();
        }
        c
    }

    /// The thick:thin ratio as an exact ℤ\[φ\] pair (thick·1 + thin·φ)/thin...
    /// Actually returns thick/thin as (thick, thin) — the ratio is
    /// thick·φ⁻¹ + thin or equivalently we track the (a, b) pair such
    /// that ratio = a + bφ.
    ///
    /// After many inflations, the ratio approaches φ (the PF eigenvector).
    pub fn ratio_phi(&self) -> PhiInt {
        // thick/thin ≈ φ means thick ≈ thin·φ
        // Represent thick as PhiInt: thick = thick + 0φ
        // thin · φ = 0 + thin·φ
        // Ratio as PhiInt difference: thick − thin·φ
        // After inflation, this → 0 relative to total count
        PhiInt::new(self.thick as i64, -(self.thin as i64))
    }

    /// Deviation from the golden ratio.
    ///
    /// Returns thick − thin·φ as an exact ℤ\[φ\] element.
    /// After n inflations, |deviation| / total → 0 exponentially.
    pub fn golden_deviation(&self) -> PhiInt {
        PhiInt::new(self.thick as i64, -(self.thin as i64))
    }
}

/// The substitution matrix M = `[[2,1],[1,1]]` acting on tile count vectors.
///
/// det(M) = 1 (unimodular — preserves the integer lattice of count pairs).
/// Eigenvalues: φ² and φ⁻². PF eigenvalue φ² gives the inflation factor.
#[derive(Debug, Clone, Copy)]
pub struct SubstitutionMatrix {
    /// Row 0: [m00, m01] — thick output from [thick, thin] input.
    pub m00: u64,
    /// (0,1) entry.
    pub m01: u64,
    /// (1,0) entry.
    pub m10: u64,
    /// Row 1: [m10, m11].
    pub m11: u64,
}

impl SubstitutionMatrix {
    /// The standard Penrose substitution.
    pub fn penrose() -> Self {
        Self {
            m00: 2,
            m01: 1,
            m10: 1,
            m11: 1,
        }
    }

    /// Determinant (must be 1 for unimodularity).
    pub fn det(&self) -> i64 {
        self.m00 as i64 * self.m11 as i64 - self.m01 as i64 * self.m10 as i64
    }

    /// Apply the matrix to tile counts.
    pub fn apply(&self, counts: &TileCounts) -> TileCounts {
        TileCounts {
            thick: self.m00 * counts.thick + self.m01 * counts.thin,
            thin: self.m10 * counts.thick + self.m11 * counts.thin,
        }
    }

    /// The PF eigenvalue as an exact ℤ\[φ\] element: φ².
    ///
    /// Derived from the characteristic polynomial:
    /// ```text
    /// λ² − 3λ + 1 = 0  ⟹  λ = (3 ± √5)/2
    /// ```
    /// Since φ² = φ + 1 = (3 + √5)/2, the PF eigenvalue is φ².
    /// The subdominant eigenvalue is φ⁻² = 2 − φ = (3 − √5)/2.
    pub fn pf_eigenvalue(&self) -> PhiInt {
        PhiInt::PHI2
    }

    /// Trace.
    pub fn trace(&self) -> u64 {
        self.m00 + self.m11
    }
}

/// Compute the exact frequency of thick vs thin tiles after n substitutions,
/// returned as a (numerator, denominator) pair in ℤ\[φ\].
///
/// After n steps starting from a single thick tile, the counts are
/// M^n · (1, 0). The ratio thick/thin converges to φ.
pub fn exact_frequencies(n: u32) -> (PhiInt, PhiInt) {
    let counts = TileCounts::seed().inflate_n(n);
    // Thick frequency = thick / total, thin frequency = thin / total
    // As exact ℤ[φ] elements:
    let thick_phi = PhiInt::new(counts.thick as i64, 0);
    let thin_phi = PhiInt::new(0, counts.thin as i64); // thin · φ
    (thick_phi, thin_phi)
}

/// Verify that the thick:thin ratio converges to φ.
///
/// Returns the number of iterations needed for |thick/thin − φ| < ε.
pub fn convergence_iterations(epsilon: f64) -> u32 {
    let mut counts = TileCounts::seed();
    let phi_f64 = (1.0 + 5.0f64.sqrt()) / 2.0;
    let mut n = 0;
    loop {
        let ratio = counts.thick as f64 / counts.thin.max(1) as f64;
        let error = (ratio - phi_f64).abs();
        if error < epsilon {
            return n;
        }
        counts = counts.inflate();
        n += 1;
        if n > 100 {
            return n; // should never happen — convergence is exponential
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cmp::Ordering;

    #[test]
    fn substitution_matrix_is_unimodular() {
        let m = SubstitutionMatrix::penrose();
        assert_eq!(m.det(), 1);
    }

    #[test]
    fn first_few_inflations() {
        // Start: 1 thick
        // After 1: 2 thick + 1 thin
        // After 2: 5 thick + 3 thin
        // After 3: 13 thick + 8 thin
        // These are Fibonacci numbers!
        let c0 = TileCounts::seed();
        let c1 = c0.inflate();
        assert_eq!(c1, TileCounts { thick: 2, thin: 1 });
        let c2 = c1.inflate();
        assert_eq!(c2, TileCounts { thick: 5, thin: 3 });
        let c3 = c2.inflate();
        assert_eq!(c3, TileCounts { thick: 13, thin: 8 });
    }

    #[test]
    fn counts_are_fibonacci() {
        // After n inflations from a thick seed:
        // thick = F(2n+1), thin = F(2n)  (with F(1)=1, F(2)=1, ...)
        let mut counts = TileCounts::seed();
        // n=0: thick=1=F(1), thin=0
        assert_eq!(counts.thick, 1);
        assert_eq!(counts.thin, 0);
        counts = counts.inflate();
        // n=1: thick=2=F(3), thin=1=F(2)
        assert_eq!(counts.thick, 2);
        assert_eq!(counts.thin, 1);
        counts = counts.inflate();
        // n=2: thick=5=F(5), thin=3=F(4)
        assert_eq!(counts.thick, 5);
        assert_eq!(counts.thin, 3);
    }

    #[test]
    fn ratio_converges_to_phi() {
        let iters = convergence_iterations(1e-12);
        assert!(iters < 20, "converged in {} iterations", iters);
    }

    #[test]
    fn golden_deviation_decreases() {
        let mut counts = TileCounts::seed();
        let mut prev_dev = f64::MAX;
        for _ in 0..10 {
            counts = counts.inflate();
            let dev = counts.golden_deviation().to_f64().abs();
            let total = counts.total() as f64;
            let rel_dev = dev / total;
            assert!(rel_dev < prev_dev, "deviation should decrease");
            prev_dev = rel_dev;
        }
    }

    #[test]
    fn exact_frequencies_are_exact() {
        let (thick, thin) = exact_frequencies(5);
        // After 5 inflations: thick = F(11) = 89, thin = F(10) = 55
        assert_eq!(thick.a, 89);
        assert_eq!(thick.b, 0);
        assert_eq!(thin.a, 0);
        assert_eq!(thin.b, 55);

        // 89/55 vs φ: 89/55 ≈ 1.61818, φ ≈ 1.61803
        let ratio = 89.0 / 55.0;
        let phi = (1.0 + 5.0f64.sqrt()) / 2.0;
        assert!((ratio - phi).abs() < 0.001);
    }

    #[test]
    fn pf_eigenvalue_is_phi_squared() {
        let m = SubstitutionMatrix::penrose();
        let pf = m.pf_eigenvalue();
        // φ² = 1 + φ
        assert_eq!(pf, PhiInt::PHI2);
        // (φ²)² = φ⁴ = 3φ² − 1 (Cayley-Hamilton for M)
        let pf_sq = pf * pf;
        // φ⁴ = 3φ² − 1 = 3(1+φ) − 1 = 2 + 3φ
        assert_eq!(pf_sq, PhiInt::new(2, 3));
    }

    #[test]
    fn trace_is_3() {
        let m = SubstitutionMatrix::penrose();
        assert_eq!(m.trace(), 3);
    }

    #[test]
    fn exact_ratio_comparison() {
        // After many inflations, thick/thin → φ from above.
        // Check that the exact ℤ[φ] comparison works.
        let counts = TileCounts::seed().inflate_n(15);
        // thick = F(31) = 1346269, thin = F(30) = 832040
        // ratio = 1346269/832040 ≈ 1.61803398875...
        // φ = 1.61803398875...
        // The ratio alternates above/below φ.
        // We just verify the comparison terminates correctly.
        let dev = counts.golden_deviation();
        // dev = thick − thin·φ. Since thick/thin > φ (odd n), dev > 0.
        assert_eq!(dev.cmp_exact(&PhiInt::ZERO), Ordering::Greater);
    }
}
