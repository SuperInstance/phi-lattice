//! Sparse tensor fields over the A₄ lattice.
//!
//! A `LatticeField<T>` assigns values to lattice points. Unlike dense
//! arrays (ndarray, nalgebra), the index set is the aperiodic lattice
//! itself — no padding, no resampling, no boundary conditions.
//! The lattice **is** the index set.
//!
//! ## Mathematical framing
//!
//! Formally, a lattice field is a function f: L → T where L is the
//! A₄ lattice. The support of f is always finite (sparse), but the
//! lattice L is infinite. This is the correct data structure for
//! physical fields on quasicrystals: the field lives on the tiling
//! vertices, not on a discretized approximation of ℝ².
//!
//! The key operations are:
//! - **Pointwise**: insert, get, remove — O(1) hash map operations
//! - **Neighborhood**: populated_neighbors, populate_neighbors — O(8)
//! - **Projection**: physical_positions, internal_coords — O(n)
//! - **Algebraic**: merge_add, scale, map — O(n)
//!
//! There is no "convolution" operation because the lattice is not
//! translation-invariant. All spatial operations are expressed through
//! the neighbor structure (the graph Laplacian, §operator).

use crate::coord::{FracInternal, InternalCoord, LatticeCoord, PhysicalCoord};
use std::collections::HashMap;

/// A sparse field over the A₄ lattice: lattice point → value.
///
/// The aperiodic analogue of a dense array. Where `ndarray` indexes by
/// `(usize, usize)` on a grid, `LatticeField` indexes by `LatticeCoord`
/// on the quasicrystal. Insertion, lookup, and iteration are exact —
/// no approximation enters at any step.
#[derive(Debug, Clone)]
pub struct LatticeField<T> {
    cells: HashMap<LatticeCoord, T>,
}

impl<T> Default for LatticeField<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T> LatticeField<T> {
    /// Create an empty field.
    pub fn new() -> Self {
        Self {
            cells: HashMap::new(),
        }
    }

    /// Number of populated lattice points.
    pub fn len(&self) -> usize {
        self.cells.len()
    }

    /// Is the field empty?
    pub fn is_empty(&self) -> bool {
        self.cells.is_empty()
    }

    /// Insert a value at a lattice point.
    ///
    /// Returns the previous value if the point was already populated.
    pub fn insert(&mut self, coord: LatticeCoord, value: T) -> Option<T> {
        self.cells.insert(coord, value)
    }

    /// Read the value at a lattice point.
    pub fn get(&self, coord: &LatticeCoord) -> Option<&T> {
        self.cells.get(coord)
    }

    /// Mutable access to the value at a lattice point.
    pub fn get_mut(&mut self, coord: &LatticeCoord) -> Option<&mut T> {
        self.cells.get_mut(coord)
    }

    /// Remove the value at a lattice point.
    pub fn remove(&mut self, coord: &LatticeCoord) -> Option<T> {
        self.cells.remove(coord)
    }

    /// Does this lattice point have a value?
    pub fn contains(&self, coord: &LatticeCoord) -> bool {
        self.cells.contains_key(coord)
    }

    /// Iterate over (lattice point, value) pairs.
    pub fn iter(&self) -> impl Iterator<Item = (&LatticeCoord, &T)> {
        self.cells.iter()
    }

    /// Iterate over populated lattice points.
    pub fn coords(&self) -> impl Iterator<Item = &LatticeCoord> {
        self.cells.keys()
    }

    /// Iterate over values.
    pub fn values(&self) -> impl Iterator<Item = &T> {
        self.cells.values()
    }

    /// All 8 neighbours of `coord` that carry field values.
    ///
    /// Returns (coordinate, value) pairs. Boundary points simply have
    /// fewer populated neighbours — there is no boundary condition to
    /// impose because the lattice is infinite and aperiodic.
    pub fn populated_neighbors(&self, coord: &LatticeCoord) -> Vec<(LatticeCoord, &T)> {
        coord
            .neighbors()
            .into_iter()
            .filter_map(|n| self.cells.get(&n).map(|v| (n, v)))
            .collect()
    }

    /// Populate the 8-neighbour shell around `coord` with a default value.
    ///
    /// Returns the number of newly populated points (existing values
    /// are not overwritten).
    pub fn populate_neighbors(&mut self, coord: &LatticeCoord, default: T) -> usize
    where
        T: Clone,
    {
        let mut count = 0;
        for n in coord.neighbors() {
            match self.cells.entry(n) {
                std::collections::hash_map::Entry::Vacant(slot) => {
                    slot.insert(default.clone());
                    count += 1;
                }
                std::collections::hash_map::Entry::Occupied(_) => {}
            }
        }
        count
    }

    /// Physical positions of all populated points.
    pub fn physical_positions(&self) -> Vec<(PhysicalCoord, &T)> {
        self.cells.iter().map(|(c, v)| (c.physical(), v)).collect()
    }

    /// Internal coordinates of all populated points.
    pub fn internal_coords(&self) -> Vec<(InternalCoord, &T)> {
        self.cells.iter().map(|(c, v)| (c.internal(), v)).collect()
    }

    /// Fractional internal coordinates of all populated points.
    pub fn internal_fractions(&self) -> Vec<(FracInternal, &T)> {
        self.cells
            .iter()
            .map(|(c, v)| (c.fractional(), v))
            .collect()
    }

    /// Apply a function to every value, producing a new field.
    pub fn map<U, F>(&self, f: F) -> LatticeField<U>
    where
        F: Fn(&T) -> U,
    {
        let mut result = LatticeField::new();
        for (c, v) in &self.cells {
            result.insert(*c, f(v));
        }
        result
    }

    /// Apply a function to every value in place.
    pub fn map_inplace<F>(&mut self, f: F)
    where
        F: Fn(&T) -> T,
    {
        for v in self.cells.values_mut() {
            *v = f(v);
        }
    }
}

// ---------------------------------------------------------------------------
// Numeric field operations (T: f64-convertible)
// ---------------------------------------------------------------------------

impl LatticeField<f64> {
    /// Element-wise addition of two fields.
    ///
    /// Points present in only one field keep their value. Points in
    /// neither are absent from the result.
    pub fn merge_add(&self, other: &LatticeField<f64>) -> LatticeField<f64> {
        let mut result = self.clone();
        for (c, v) in other.iter() {
            let entry = result.cells.entry(*c).or_insert(0.0);
            *entry += *v;
        }
        result
    }

    /// Element-wise scaling.
    pub fn scale(&self, factor: f64) -> LatticeField<f64> {
        self.map(|&v| v * factor)
    }

    /// Sum of all values.
    pub fn total(&self) -> f64 {
        self.cells.values().sum()
    }

    /// Maximum absolute value.
    pub fn max_abs(&self) -> f64 {
        self.cells.values().map(|v| v.abs()).fold(0.0, f64::max)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_field(n: u32) -> LatticeField<f64> {
        let mut f = LatticeField::new();
        for i in 0..n {
            f.insert(LatticeCoord::from_content(&i.to_be_bytes()), i as f64 * 1.5);
        }
        f
    }

    #[test]
    fn insert_and_get() {
        let mut f = LatticeField::new();
        let c = LatticeCoord::from_content(b"hello");
        assert!(f.get(&c).is_none());
        f.insert(c, 42.0);
        assert_eq!(f.get(&c), Some(&42.0));
        assert_eq!(f.len(), 1);
    }

    #[test]
    fn insert_overwrites() {
        let mut f = LatticeField::new();
        let c = LatticeCoord::from_content(b"x");
        f.insert(c, 1.0);
        let old = f.insert(c, 2.0);
        assert_eq!(old, Some(1.0));
        assert_eq!(f.get(&c), Some(&2.0));
    }

    #[test]
    fn remove_works() {
        let mut f = make_field(5);
        let c = LatticeCoord::from_content(&0u32.to_be_bytes());
        assert!(f.contains(&c));
        f.remove(&c);
        assert!(!f.contains(&c));
        assert_eq!(f.len(), 4);
    }

    #[test]
    fn populated_neighbors_count() {
        let mut f = LatticeField::new();
        let center = LatticeCoord::from_content(b"center");
        f.insert(center, 0.0);
        // Populate 3 neighbors.
        let neighbors = center.neighbors();
        for n in neighbors.iter().take(3) {
            f.insert(*n, 1.0);
        }
        let found = f.populated_neighbors(&center);
        assert_eq!(found.len(), 3);
    }

    #[test]
    fn merge_add() {
        let mut a = LatticeField::new();
        let mut b = LatticeField::new();
        let c1 = LatticeCoord::from_content(b"shared");
        let c2 = LatticeCoord::from_content(b"a_only");
        let c3 = LatticeCoord::from_content(b"b_only");
        a.insert(c1, 1.0);
        a.insert(c2, 2.0);
        b.insert(c1, 10.0);
        b.insert(c3, 30.0);

        let merged = a.merge_add(&b);
        assert_eq!(merged.get(&c1), Some(&11.0));
        assert_eq!(merged.get(&c2), Some(&2.0));
        assert_eq!(merged.get(&c3), Some(&30.0));
    }

    #[test]
    fn scale_and_total() {
        let f = make_field(4);
        let total = f.total();
        let scaled = f.scale(2.0);
        assert!((scaled.total() - 2.0 * total).abs() < 1e-12);
    }

    #[test]
    fn map_transforms() {
        let f = make_field(3);
        let g = f.map(|&v| v * v);
        assert_eq!(g.len(), 3);
        for (c, v) in f.iter() {
            let expected = v * v;
            assert!((g.get(c).unwrap() - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn physical_positions_count() {
        let f = make_field(10);
        assert_eq!(f.physical_positions().len(), 10);
        assert_eq!(f.internal_coords().len(), 10);
        assert_eq!(f.internal_fractions().len(), 10);
    }
}
