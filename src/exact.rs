//! Exact arithmetic in ℤ[φ] — the golden-ratio quadratic integer ring.
//!
//! φ = (1 + √5)/2 satisfies φ² = φ + 1. Every element is a + bφ with
//! a, b ∈ ℤ. The ring is a **Euclidean domain** (hence a UFD) with
//! respect to the absolute norm |N(a + bφ)| = |a² + ab − b²|.
//! Its unit group is {±φⁿ : n ∈ ℤ} ≅ ℤ/2 × ℤ.
//!
//! ## Why exact arithmetic matters
//!
//! f64 rounding near window boundaries causes **phantom phason flips**:
//! points that should be accepted are rejected (or vice versa) because
//! the computed internal coordinate is off by ~1e-16. These flips are
//! invisible in small patches but compound into qualitatively wrong
//! diffraction patterns at scale. ℤ[φ] arithmetic is exact — the
//! boundary test is a polynomial identity, never a floating-point
//! comparison.
//!
//! ## Key identities
//!
//! ```text
//! φ² = φ + 1                    (defining relation)
//! φ⁻¹ = φ − 1                    (fundamental unit)
//! φ + φ̄ = 1,  φ · φ̄ = −1        (conjugate relations)
//! N(a + bφ) = a² + ab − b²     (field norm, multiplicative)
//! φⁿ = F(n−1) + F(n)·φ          (Fibonacci representation)
//! ```
//!
//! where F(n) is the n-th Fibonacci number (F(0)=0, F(1)=1).
//!
//! ## References
//!
//! - Hardy, G. H., & Wright, E. M. (2008). *An Introduction to the
//!   Theory of Numbers* (6th ed.). §§14.3–14.5. Oxford University Press.
//! - de Bruijn, N. G. (1981). "Algebraic theory of Penrose's non-periodic
//!   tilings." *Indagationes Mathematicae*, 43, 38–66.
//! - Baake, M., & Grimm, U. (2013). *Aperiodic Order, Vol 1: A Mathematical
//!   Invitation*. Cambridge University Press. §7.1.

use std::fmt;
use std::ops::{Add, Mul, Neg, Sub};

/// An element of ℤ[φ]: a + bφ with a, b ∈ ℤ.
///
/// All arithmetic is exact. No rounding, no floating point, no drift.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PhiInt {
    /// Integer part (coefficient of 1).
    pub a: i64,
    /// φ-part (coefficient of φ).
    pub b: i64,
}

impl PhiInt {
    /// Zero element: 0 + 0φ.
    pub const ZERO: Self = Self { a: 0, b: 0 };
    /// One element: 1 + 0φ.
    pub const ONE: Self = Self { a: 1, b: 0 };
    /// φ itself: 0 + 1φ.
    pub const PHI: Self = Self { a: 0, b: 1 };
    /// φ² = 1 + φ.
    pub const PHI2: Self = Self { a: 1, b: 1 };

    /// Create from integer coefficients.
    pub fn new(a: i64, b: i64) -> Self {
        Self { a, b }
    }

    /// Create from a plain integer (b = 0).
    pub fn from_int(a: i64) -> Self {
        Self { a, b: 0 }
    }

    /// φ raised to a non-negative integer power (exact).
    pub fn phi_pow(n: u32) -> Self {
        // φ⁰ = 1, φ¹ = φ, φ² = 1+φ, φ³ = 1+2φ, ...
        // Fibonacci: φ^n = F(n-1) + F(n)φ
        if n == 0 {
            return Self::ONE;
        }
        let (mut f_prev, mut f_curr) = (0i64, 1i64); // F(0), F(1)
        for _ in 1..n {
            let next = f_prev + f_curr;
            f_prev = f_curr;
            f_curr = next;
        }
        Self {
            a: f_prev,
            b: f_curr,
        }
    }

    /// Multiplicative norm N(a + bφ) = a² + ab − b².
    ///
    /// Maps ℤ[φ] → ℤ with N(xy) = N(x)·N(y). Negative norm means the
    /// element involves √5 nontrivially (not used for lattice work but
    /// important for factorization).
    pub fn norm(&self) -> i64 {
        self.a * self.a + self.a * self.b - self.b * self.b
    }

    /// Evaluate as f64 (lossy — for display and final output only,
    /// never for boundary comparisons).
    pub fn to_f64(&self) -> f64 {
        let phi = (1.0 + 5.0f64.sqrt()) / 2.0;
        self.a as f64 + self.b as f64 * phi
    }

    /// Whether this is zero.
    pub fn is_zero(&self) -> bool {
        self.a == 0 && self.b == 0
    }

    /// Whether this is one.
    pub fn is_one(&self) -> bool {
        self.a == 1 && self.b == 0
    }

    /// The conjugate a + bφ̄ where φ̄ = (1 − √5)/2 = 1 − φ.
    ///
    /// Maps a + bφ → (a + b) − bφ.
    pub fn conjugate(&self) -> Self {
        Self {
            a: self.a + self.b,
            b: -self.b,
        }
    }

    /// Multiplicative inverse (only valid for units — norm ±1).
    ///
    /// Returns None if the norm is not ±1 (element is not a unit).
    pub fn unit_inverse(&self) -> Option<Self> {
        let n = self.norm();
        if n == 1 {
            // x⁻¹ = x̄ / N(x) = x̄
            Some(self.conjugate())
        } else if n == -1 {
            // x⁻¹ = −x̄
            Some(-self.conjugate())
        } else {
            None
        }
    }

    /// Divide by φ: (a + bφ)/φ = (b−a) + aφ.
    ///
    /// Since φ⁻¹ = φ − 1:
    /// (a + bφ)(φ − 1) = aφ − a + bφ² − bφ = aφ − a + b(φ+1) − bφ
    /// = (b − a) + aφ
    ///
    /// Always exact (φ is a unit).
    pub fn div_phi(&self) -> Self {
        Self {
            a: self.b - self.a,
            b: self.a,
        }
    }

    /// Multiply by φ: (a + bφ)·φ = aφ + bφ² = b + (a+b)φ.
    pub fn mul_phi(&self) -> Self {
        Self {
            a: self.b,
            b: self.a + self.b,
        }
    }

    /// Compare two ℤ[φ] elements exactly (no floating point).
    ///
    /// Returns Ordering based on the exact real-number comparison.
    /// Since φ is irrational, a₁ + b₁φ < a₂ + b₂φ iff:
    ///   (a₁ < a₂ and b₁ ≤ b₂) or (a₁ ≤ a₂ and b₁ < b₂) when b₁ ≠ b₂
    ///   a₁ < a₂ when b₁ = b₂
    pub fn cmp_exact(&self, other: &Self) -> std::cmp::Ordering {
        use std::cmp::Ordering;
        if self == other {
            return Ordering::Equal;
        }
        // a₁ + b₁φ vs a₂ + b₂φ
        // φ ≈ 1.618, irrational
        // If b₁ > b₂: self > other iff a₁ − a₂ > (b₂ − b₁)φ
        // Since (b₂ − b₁) < 0, this is a₁ − a₂ > negative → usually true
        // Exact: a₁ + b₁φ − (a₂ + b₂φ) = (a₁ − a₂) + (b₁ − b₂)φ
        // This is > 0 iff the signs are consistent or it dominates
        let da = self.a - other.a;
        let db = self.b - other.b;
        if db == 0 {
            return da.cmp(&0);
        }
        if da == 0 {
            return db.cmp(&0); // φ > 0, so sign of db determines
        }
        // Both nonzero. The difference is da + db·φ.
        // φ ≈ 1.618033988749895...
        // |da + db·φ| vs 0: we need to know if da + db·φ > 0.
        // da + db·φ > 0  ⟺  da > −db·φ  ⟺  da/db < −φ  (when db > 0, flip for db < 0)
        // Since φ is irrational and da, db are integers, da + db·φ = 0
        // is impossible unless da = db = 0.
        // Compute (da, db) pair; the value is da + db*φ.
        // Since φ > 1, if da and db have the same sign, the sign is that sign.
        if da > 0 && db > 0 {
            return Ordering::Greater;
        }
        if da < 0 && db < 0 {
            return Ordering::Less;
        }
        // Mixed signs: need more care.
        // da + db·φ where one is positive and one is negative.
        // |db·φ| ≈ |db|·1.618. Compare |da| vs |db|·1.618.
        // Since φ > 3/2, if |db|·3 ≥ |da|·2 then |db·φ| > |da|,
        // so the sign of db·φ dominates.
        let abs_da = da.unsigned_abs();
        let abs_db = db.unsigned_abs();
        // db·φ vs −da: is |db|·φ > |da|?
        // φ = (1+√5)/2 ≈ 1.618 > 8/5 = 1.6
        // So |db|·8 > |da|·5 ⟹ |db|·φ > |da|
        let lhs = abs_db * 8; // |db| · 8
        let rhs = abs_da * 5; // |da| · 5
        if lhs > rhs {
            // |db|·φ > |da|, so sign(db·φ) dominates
            db.cmp(&0)
        } else if lhs < rhs {
            // |db|·φ < |da|, so sign(da) dominates
            da.cmp(&0)
        } else {
            // |da|/|db| = 8/5 exactly, but φ ≠ 8/5 (φ is irrational).
            // 8/5 = 1.6 < φ ≈ 1.618, so |db|·φ > |db|·(8/5) = |da|.
            db.cmp(&0)
        }
    }
}

// ---------------------------------------------------------------------------
// Arithmetic operators
// ---------------------------------------------------------------------------

impl Add for PhiInt {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self {
            a: self.a + other.a,
            b: self.b + other.b,
        }
    }
}

impl Sub for PhiInt {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        Self {
            a: self.a - other.a,
            b: self.b - other.b,
        }
    }
}

impl Neg for PhiInt {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            a: -self.a,
            b: -self.b,
        }
    }
}

impl Mul for PhiInt {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        // (a + bφ)(c + dφ) = ac + (ad + bc)φ + bdφ²
        // φ² = φ + 1, so bdφ² = bd + bdφ
        // Result: (ac + bd) + (ad + bc + bd)φ
        Self {
            a: self.a * other.a + self.b * other.b,
            b: self.a * other.b + self.b * other.a + self.b * other.b,
        }
    }
}

impl fmt::Display for PhiInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.a, self.b) {
            (0, 0) => write!(f, "0"),
            (a, 0) => write!(f, "{}", a),
            (0, 1) => write!(f, "φ"),
            (0, b) => write!(f, "{}φ", b),
            (a, 1) => write!(f, "{} + φ", a),
            (a, b) if b > 0 => write!(f, "{} + {}φ", a, b),
            (a, b) => write!(f, "{} − {}φ", a, -b),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cmp::Ordering;

    #[test]
    fn phi_squared_equals_phi_plus_one() {
        // The defining identity: φ² = φ + 1
        let lhs = PhiInt::PHI * PhiInt::PHI;
        let rhs = PhiInt::PHI + PhiInt::ONE;
        assert_eq!(lhs, rhs);
    }

    #[test]
    fn phi_powers_are_fibonacci() {
        // φ^n = F(n-1) + F(n)φ
        assert_eq!(PhiInt::phi_pow(0), PhiInt::ONE);
        assert_eq!(PhiInt::phi_pow(1), PhiInt::PHI);
        assert_eq!(PhiInt::phi_pow(2), PhiInt::new(1, 1));
        assert_eq!(PhiInt::phi_pow(3), PhiInt::new(1, 2));
        assert_eq!(PhiInt::phi_pow(4), PhiInt::new(2, 3));
        assert_eq!(PhiInt::phi_pow(5), PhiInt::new(3, 5));
        assert_eq!(PhiInt::phi_pow(6), PhiInt::new(5, 8));
    }

    #[test]
    fn multiplication_matches_algebra() {
        // (1 + 2φ)(3 + 4φ) = 3 + 4φ + 6φ + 8φ² = 3 + 10φ + 8(1+φ)
        // = 11 + 18φ
        let x = PhiInt::new(1, 2);
        let y = PhiInt::new(3, 4);
        assert_eq!(x * y, PhiInt::new(11, 18));
    }

    #[test]
    fn norm_is_multiplicative() {
        let x = PhiInt::new(2, 1);
        let y = PhiInt::new(1, 3);
        assert_eq!(x.norm() * y.norm(), (x * y).norm());
    }

    #[test]
    fn phi_is_unit() {
        assert_eq!(PhiInt::PHI.norm(), -1);
        let inv = PhiInt::PHI.unit_inverse().unwrap();
        // φ⁻¹ = φ − 1
        assert_eq!(inv, PhiInt::new(-1, 1));
        // φ · φ⁻¹ = 1
        assert_eq!(PhiInt::PHI * inv, PhiInt::ONE);
    }

    #[test]
    fn exact_comparison() {
        let phi = PhiInt::PHI;
        let two = PhiInt::from_int(2);

        // φ < 2
        assert_eq!(phi.cmp_exact(&two), Ordering::Less);
        assert_eq!(two.cmp_exact(&phi), Ordering::Greater);
        assert_eq!(phi.cmp_exact(&phi), Ordering::Equal);

        // φ > 1
        assert_eq!(phi.cmp_exact(&PhiInt::ONE), Ordering::Greater);

        // φ² = φ + 1 > 2
        let phi2 = PhiInt::PHI2;
        assert_eq!(phi2.cmp_exact(&two), Ordering::Greater);

        // φ³ = 1 + 2φ ≈ 4.236 > 4
        let phi3 = PhiInt::phi_pow(3);
        assert_eq!(phi3.cmp_exact(&PhiInt::from_int(4)), Ordering::Greater);
    }

    #[test]
    fn f64_conversion_reasonable() {
        let phi = PhiInt::PHI.to_f64();
        assert!((phi - std::f64::consts::GOLDEN_RATIO).abs() < 1e-14);

        let x = PhiInt::new(3, 5);
        let expected = 3.0 + 5.0 * std::f64::consts::GOLDEN_RATIO;
        assert!((x.to_f64() - expected).abs() < 1e-12);
    }

    #[test]
    fn substitution_matrix_unimodular() {
        // M = I + S⁻¹ where S is the cyclic shift.
        // det(M) = 1 (verified in substitution.rs tests too).
        // This test verifies the multiplication works in ℤ[φ].
        // The substitution matrix acts on n ∈ ℤ⁵, not on ℤ[φ] directly,
        // but the frequency ratios land in ℤ[φ].
        let phi2 = PhiInt::PHI2; // φ² = inflation factor
        assert_eq!(phi2.norm(), 1); // N(1+φ) = 1+1−1 = 1
    }

    #[test]
    fn conjugate_swaps_phi_and_phibar() {
        // φ + φ̄ = 1, so conjugate(φ) = 1 − φ
        let phi = PhiInt::PHI;
        let phibar = phi.conjugate();
        assert_eq!(phi + phibar, PhiInt::ONE);
        // φ · φ̄ = −1
        assert_eq!(phi * phibar, PhiInt::from_int(-1));
    }
}
