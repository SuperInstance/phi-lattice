//! Coordinate types with phantom-typed physical / internal separation.
//!
//! The central type-safety invariant: **physical and internal coordinates
//! are different types and cannot be mixed at compile time**. In every
//! existing cut-and-project implementation they are both `(f64, f64)`
//! tuples, and passing one where the other is expected is a silent
//! runtime error. Here it is a type error.

use phi_address as pa;

/// Phantom-typed 2D coordinate in the Penrose tiling plane (physical space).
///
/// Obtained by projecting an A₄ lattice point through the 5th roots
/// of unity π∥(v) = Σ vₖ ζₖ.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhysicalCoord {
    /// x-coordinate in the tiling plane.
    pub x: f64,
    /// y-coordinate in the tiling plane.
    pub y: f64,
}

/// Phantom-typed 2D coordinate in the window space (internal space).
///
/// Obtained by the algebraic conjugate projection π⊥(v) = Σ vₖ ζₖ².
/// Two cells with close internal coordinates are **locally isomorphic**:
/// their tile surroundings look the same.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InternalCoord {
    /// x-coordinate in the window space.
    pub x: f64,
    /// y-coordinate in the window space.
    pub y: f64,
}

/// Fractional internal coordinate in [0,1)² — the quasilattice phase.
///
/// Scale-invariant: depends only on position within the internal unit
/// cell, not on address magnitude. This is the natural domain for
/// window-space spectral and correlation operations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FracInternal {
    /// Fractional x in [0, 1).
    pub fx: f64,
    /// Fractional y in [0, 1).
    pub fy: f64,
}

/// A₄ lattice coordinate — the sum-zero constraint is enforced at
/// construction time and can never be violated.
///
/// The invariant Σvₖ = 0 eliminates the gauge direction (1,1,1,1,1)
/// which is in the kernel of both projections. Every valid lattice
/// point corresponds to a unique point in the tiling.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct LatticeCoord {
    v: [i32; 5],
}

impl LatticeCoord {
    /// Create a lattice coordinate, verifying the sum-zero invariant.
    ///
    /// Returns `None` if Σvₖ ≠ 0.
    pub fn new(v: [i32; 5]) -> Option<Self> {
        if v.iter().sum::<i32>() == 0 {
            Some(Self { v })
        } else {
            None
        }
    }

    /// Create a lattice coordinate from arbitrary content via φ-addressing.
    pub fn from_content(content: &[u8]) -> Self {
        Self {
            v: pa::content_to_5d_address(content),
        }
    }

    /// The raw 5-tuple (guaranteed sum-zero).
    pub fn as_array(&self) -> [i32; 5] {
        self.v
    }

    /// Project to the physical (tiling) plane.
    pub fn physical(&self) -> PhysicalCoord {
        let (x, y) = pa::physical_projection(&self.v);
        PhysicalCoord { x, y }
    }

    /// Project to the internal (window) space.
    pub fn internal(&self) -> InternalCoord {
        let (x, y) = pa::internal_projection(&self.v);
        InternalCoord { x, y }
    }

    /// Fractional internal coordinate in [0,1)².
    pub fn fractional(&self) -> FracInternal {
        let (fx, fy) = pa::internal_fractional(&self.v);
        FracInternal { fx, fy }
    }

    /// All 8 lattice neighbours (± each simple root).
    pub fn neighbors(&self) -> Vec<LatticeCoord> {
        pa::neighbors_in_l(&self.v)
            .into_iter()
            .map(|v| LatticeCoord { v })
            .collect()
    }

    /// Squared Euclidean distance from origin in the *lattice* metric
    /// (sum of squared integer coordinates — an integer, no rounding).
    pub fn lattice_norm_sq(&self) -> i64 {
        self.v.iter().map(|&c| (c as i64) * (c as i64)).sum()
    }
}

// ---------------------------------------------------------------------------
// Typed projection trait
// ---------------------------------------------------------------------------

/// A typed linear map between coordinate spaces.
///
/// Implementations are **total** (defined on every input of the source
/// type) and **pure** (no side effects). The type system guarantees
/// that the source and target are mathematically compatible.
pub trait Project<S> {
    /// The output coordinate type.
    type Output;
    /// Apply the projection.
    fn project(&self, source: &S) -> Self::Output;
}

/// The physical projection π∥: lattice → tiling plane.
pub struct PhysicalProjection;

impl Project<LatticeCoord> for PhysicalProjection {
    type Output = PhysicalCoord;
    fn project(&self, c: &LatticeCoord) -> PhysicalCoord {
        c.physical()
    }
}

/// The internal projection π⊥: lattice → window space.
pub struct InternalProjection;

impl Project<LatticeCoord> for InternalProjection {
    type Output = InternalCoord;
    fn project(&self, c: &LatticeCoord) -> InternalCoord {
        c.internal()
    }
}

/// Fractional part map: internal → quasilattice phase.
pub struct FractionalMap;

impl Project<InternalCoord> for FractionalMap {
    type Output = FracInternal;
    fn project(&self, c: &InternalCoord) -> FracInternal {
        FracInternal {
            fx: c.x.rem_euclid(1.0),
            fy: c.y.rem_euclid(1.0),
        }
    }
}

// ---------------------------------------------------------------------------
// Batch operations
// ---------------------------------------------------------------------------

/// Project N lattice coordinates to the physical plane in one call.
pub fn batch_physical(coords: &[LatticeCoord]) -> Vec<PhysicalCoord> {
    coords.iter().map(|c| c.physical()).collect()
}

/// Project N lattice coordinates to the internal space in one call.
pub fn batch_internal(coords: &[LatticeCoord]) -> Vec<InternalCoord> {
    coords.iter().map(|c| c.internal()).collect()
}

/// Compute N fractional internal coordinates in one call.
pub fn batch_fractional(coords: &[LatticeCoord]) -> Vec<FracInternal> {
    coords.iter().map(|c| c.fractional()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lattice_coord_enforces_sum_zero() {
        assert!(LatticeCoord::new([1, -1, 0, 0, 0]).is_some());
        assert!(LatticeCoord::new([1, 2, 3, 4, 5]).is_none());
        assert!(LatticeCoord::new([0, 0, 0, 0, 1]).is_none());
    }

    #[test]
    fn lattice_coord_from_content_is_valid() {
        for i in 0..20u32 {
            let c = LatticeCoord::from_content(&i.to_be_bytes());
            assert!(c.as_array().iter().sum::<i32>() == 0);
        }
    }

    #[test]
    fn physical_and_internal_are_different_types() {
        let c = LatticeCoord::from_content(b"test");
        let p = c.physical();
        let i = c.internal();
        // Verify they're actually different values (different spaces).
        assert!(
            (p.x - i.x).abs() > 1e-10 || (p.y - i.y).abs() > 1e-10,
            "physical and internal projections should differ for A₄ lattice"
        );
    }

    #[test]
    fn fractional_in_unit_square() {
        for i in 0..50u32 {
            let c = LatticeCoord::from_content(&i.to_be_bytes());
            let f = c.fractional();
            assert!((0.0..1.0).contains(&f.fx));
            assert!((0.0..1.0).contains(&f.fy));
        }
    }

    #[test]
    fn neighbors_preserve_sum_zero() {
        let c = LatticeCoord::from_content(b"neighbors");
        for n in c.neighbors() {
            assert!(n.as_array().iter().sum::<i32>() == 0);
        }
    }

    #[test]
    fn projection_trait_objects() {
        let coords: Vec<LatticeCoord> = (0..5u32)
            .map(|i| LatticeCoord::from_content(&i.to_be_bytes()))
            .collect();
        let phys = PhysicalProjection;
        let int_proj = InternalProjection;
        let frac = FractionalMap;

        for c in &coords {
            let p: PhysicalCoord = phys.project(c);
            let i: InternalCoord = int_proj.project(c);
            let f: FracInternal = frac.project(&i);
            assert!(p.x.is_finite() && p.y.is_finite());
            assert!(i.x.is_finite() && i.y.is_finite());
            assert!((0.0..1.0).contains(&f.fx) && (0.0..1.0).contains(&f.fy));
        }
    }

    #[test]
    fn batch_matches_individual() {
        let coords: Vec<LatticeCoord> = (0..10u32)
            .map(|i| LatticeCoord::from_content(&i.to_be_bytes()))
            .collect();
        let batch_p = batch_physical(&coords);
        let batch_i = batch_internal(&coords);
        let batch_f = batch_fractional(&coords);

        for (j, c) in coords.iter().enumerate() {
            let p = c.physical();
            let i = c.internal();
            let f = c.fractional();
            assert!((batch_p[j].x - p.x).abs() < 1e-12);
            assert!((batch_i[j].x - i.x).abs() < 1e-12);
            assert!((batch_f[j].fx - f.fx).abs() < 1e-12);
        }
    }

    #[test]
    fn lattice_norm_is_integer() {
        let c = LatticeCoord::new([3, -1, -1, 0, -1]).unwrap();
        assert_eq!(c.lattice_norm_sq(), 9 + 1 + 1 + 0 + 1);
    }
}
