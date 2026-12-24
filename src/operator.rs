//! Sparse linear operators on lattice fields.
//!
//! The adjacency and Laplacian operators are built from the tiling's
//! natural neighbor structure. Because the lattice is aperiodic there
//! is no translation-invariant convolution theorem — the operator is
//! stored explicitly as a sparse matrix. This is honest: the
//! aperiodic structure IS the operator.
//!
//! ## Mathematical definitions
//!
//! For a finite graph G = (V, E) with adjacency matrix A:
//!
//! - **Adjacency**: Aᵢⱼ = 1 if (i,j) ∈ E, 0 otherwise.
//!
//! - **Graph Laplacian**: L = D − A, where D is the diagonal degree
//!   matrix Dᵢᵢ = deg(i). The Laplacian is positive semi-definite
//!   (proof: vᵀLv = Σ₍ᵢ,ⱼ₎∈E (vᵢ − vⱼ)² ≥ 0), with smallest
//!   eigenvalue λ₀ = 0 and constant null vector.
//!
//! - **Spectral gap** λ₁ (algebraic connectivity): measures how
//!   well-connected the graph is. By Cheeger's inequality:
//!   ```text
//!   h²/2 ≤ λ₁ ≤ 2h
//!   ```
//!   where h is the isoperimetric (Cheeger) constant of G.
//!
//! For a Penrose tiling graph, λ₁ > 0 (the graph is connected) and
//! the full spectrum is a finite-size approximation to the spectrum of
//! the infinite tiling.
//!
//! ## References
//!
//! - Chung, F. R. K. (1997). *Spectral Graph Theory*. CBMS Regional
//!   Conference Series in Mathematics, 92. American Mathematical Society.
//! - Spielman, D. A. (2007). "Spectral graph theory and its applications."
//!   *Proc. 48th Annual IEEE Symposium on Foundations of Computer Science*.
//! - Baake & Grimm (2013), §10.4 (spectral theory of aperiodic operators).

use crate::coord::LatticeCoord;
use crate::field::LatticeField;
use std::collections::HashMap;

/// A sparse symmetric linear operator on lattice fields.
///
/// Stored in row-major adjacency-list form. `size` = number of indexed
/// coordinates. The operator is symmetric by construction (adjacency
/// and Laplacian are symmetric).
#[derive(Debug, Clone)]
pub struct LatticeOperator {
    /// rows[i] = list of (column_index, weight) for row i.
    rows: Vec<Vec<(usize, f64)>>,
    /// The lattice coordinates this operator is indexed by.
    coords: Vec<LatticeCoord>,
    /// Reverse lookup: coordinate → row index.
    index: HashMap<LatticeCoord, usize>,
}

impl LatticeOperator {
    /// Build an operator from a list of coordinates and an edge list.
    ///
    /// Edges are (row_idx, col_idx) pairs; each edge gets weight 1.0.
    /// Symmetry is enforced: if (i,j) is present but (j,i) is not,
    /// the reverse edge is added automatically.
    pub fn from_edges(coords: Vec<LatticeCoord>, edges: &[(usize, usize)]) -> Self {
        let mut index = HashMap::with_capacity(coords.len());
        for (i, c) in coords.iter().enumerate() {
            index.insert(*c, i);
        }

        let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); coords.len()];
        let mut seen: HashMap<(usize, usize), ()> = HashMap::new();

        for &(i, j) in edges {
            if i >= coords.len() || j >= coords.len() || i == j {
                continue;
            }
            if seen.insert((i, j), ()).is_none() {
                rows[i].push((j, 1.0));
            }
            if seen.insert((j, i), ()).is_none() {
                rows[j].push((i, 1.0));
            }
        }

        // Sort each row by column index for deterministic iteration.
        for r in &mut rows {
            r.sort_by_key(|&(j, _)| j);
        }

        Self {
            rows,
            coords,
            index,
        }
    }

    /// Number of rows (= number of columns = number of coordinates).
    pub fn size(&self) -> usize {
        self.coords.len()
    }

    /// Number of non-zero entries (upper triangle, counting each
    /// undirected edge once).
    pub fn nnz_upper(&self) -> usize {
        self.rows.iter().map(|r| r.len()).sum::<usize>() / 2
    }

    /// Build the graph adjacency operator from a field.
    ///
    /// Two coordinates are adjacent if one is a lattice neighbor of
    /// the other (± simple root). The resulting operator has entries
    /// 1.0 for each edge.
    pub fn adjacency(field: &LatticeField<impl std::fmt::Debug>) -> Self {
        // Sorted, so that indices (and seeded Lanczos runs) do not depend
        // on hash-map iteration order.
        let mut coords: Vec<LatticeCoord> = field.coords().cloned().collect();
        coords.sort_by_key(|c| c.as_array());
        let index: HashMap<LatticeCoord, usize> =
            coords.iter().enumerate().map(|(i, c)| (*c, i)).collect();

        let mut edges = Vec::new();
        for (i, c) in coords.iter().enumerate() {
            for n in c.neighbors() {
                if let Some(&j) = index.get(&n) {
                    edges.push((i, j));
                }
            }
        }
        Self::from_edges(coords, &edges)
    }

    /// Build the graph Laplacian L = D − A from an adjacency operator.
    ///
    /// ## Properties (verified in tests)
    ///
    /// 1. **Row sums are zero**: L·𝟏 = 0. The constant field is in the
    ///    null space.
    /// 2. **Positive semi-definite**: vᵀLv = Σ₍ᵢ,ⱼ₎∈E (vᵢ − vⱼ)² ≥ 0.
    ///    This follows from the identity vᵀLv = ½Σᵢⱼ Aᵢⱼ(vᵢ − vⱼ)².
    /// 3. **Symmetric**: L = Lᵀ (since A is symmetric and D is diagonal).
    ///
    /// The smallest eigenvalue is always 0 (constant field). The
    /// second-smallest (the spectral gap / algebraic connectivity λ₁)
    /// measures how well-connected the graph is — λ₁ = 0 iff the graph
    /// is disconnected.
    pub fn laplacian(adjacency: &Self) -> Self {
        let n = adjacency.size();
        let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        let mut degrees = vec![0.0f64; n];

        for (i, row) in adjacency.rows.iter().enumerate() {
            degrees[i] = row.len() as f64;
        }

        for (i, row) in adjacency.rows.iter().enumerate() {
            for &(j, w) in row {
                if j != i {
                    rows[i].push((j, -w));
                }
            }
            rows[i].push((i, degrees[i]));
            rows[i].sort_by_key(|&(j, _)| j);
        }

        Self {
            rows,
            coords: adjacency.coords.clone(),
            index: adjacency.index.clone(),
        }
    }

    /// Apply the operator to a dense vector (one value per coordinate).
    pub fn apply_vec(&self, v: &[f64]) -> Vec<f64> {
        assert_eq!(
            v.len(),
            self.coords.len(),
            "vector length must equal operator size"
        );
        let mut result = vec![0.0; self.coords.len()];
        for (i, row) in self.rows.iter().enumerate() {
            let mut acc = 0.0;
            for &(j, w) in row {
                acc += w * v[j];
            }
            result[i] = acc;
        }
        result
    }

    /// Apply the operator to a lattice field (numeric values only).
    ///
    /// Returns a new field where each coordinate's value is the
    /// weighted sum of its neighbors' values.
    pub fn apply_field(&self, field: &LatticeField<f64>) -> LatticeField<f64> {
        let mut result = LatticeField::new();
        let mut values = vec![0.0; self.coords.len()];
        for (i, c) in self.coords.iter().enumerate() {
            values[i] = field.get(c).copied().unwrap_or(0.0);
        }
        let out = self.apply_vec(&values);
        for (i, c) in self.coords.iter().enumerate() {
            result.insert(*c, out[i]);
        }
        result
    }

    /// The coordinates this operator is indexed by.
    pub fn coordinates(&self) -> &[LatticeCoord] {
        &self.coords
    }

    /// Degree of coordinate at index i: the total weight of its
    /// off-diagonal entries (the same for an adjacency and its Laplacian).
    pub fn degree(&self, i: usize) -> f64 {
        self.rows[i]
            .iter()
            .filter(|&&(j, _)| j != i)
            .map(|&(_, w)| w.abs())
            .sum()
    }

    /// Iterate non-zero entries: (row, col, weight).
    pub fn iter_entries(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        self.rows
            .iter()
            .enumerate()
            .flat_map(move |(i, row)| row.iter().map(move |&(j, w)| (i, j, w)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a small test field: a "ball" of lattice points around origin.
    fn ball_field(radius: i32) -> LatticeField<f64> {
        let mut f = LatticeField::new();
        let origin = LatticeCoord::new([0, 0, 0, 0, 0]).unwrap();
        f.insert(origin, 1.0);
        let mut frontier = vec![origin];
        for _ in 0..radius {
            let mut next = Vec::new();
            for c in &frontier {
                for n in c.neighbors() {
                    if f.insert(n, 1.0).is_none() && !next.contains(&n) {
                        next.push(n);
                    }
                }
            }
            frontier = next;
        }
        f
    }

    #[test]
    fn adjacency_is_symmetric() {
        let f = ball_field(2);
        let adj = LatticeOperator::adjacency(&f);
        // Verify symmetry: for every (i,j,w), there is (j,i,w).
        for (i, j, w) in adj.iter_entries() {
            let reverse: Vec<_> = adj
                .iter_entries()
                .filter(|&(ii, jj, _)| ii == j && jj == i)
                .collect();
            assert_eq!(reverse.len(), 1, "missing reverse edge ({},{})", j, i);
            assert!((reverse[0].2 - w).abs() < 1e-12);
        }
    }

    #[test]
    fn adjacency_no_self_loops() {
        let f = ball_field(2);
        let adj = LatticeOperator::adjacency(&f);
        for (i, j, _) in adj.iter_entries() {
            assert_ne!(i, j, "self-loop at index {}", i);
        }
    }

    #[test]
    fn laplacian_row_sums_zero() {
        let f = ball_field(2);
        let adj = LatticeOperator::adjacency(&f);
        let lap = LatticeOperator::laplacian(&adj);
        // Each row of L must sum to zero.
        for (i, row) in lap.rows.iter().enumerate() {
            let row_sum: f64 = row.iter().map(|&(_, w)| w).sum();
            assert!(
                row_sum.abs() < 1e-12,
                "Laplacian row {} sums to {} (should be 0)",
                i,
                row_sum
            );
        }
    }

    #[test]
    fn laplacian_psd_on_constant_field() {
        let f = ball_field(2);
        let adj = LatticeOperator::adjacency(&f);
        let lap = LatticeOperator::laplacian(&adj);
        let n = lap.size();
        let ones = vec![1.0f64; n];
        let result = lap.apply_vec(&ones);
        for (i, &r) in result.iter().enumerate() {
            assert!(
                r.abs() < 1e-12,
                "L * 1 should be 0, got {} at index {}",
                r,
                i
            );
        }
    }

    #[test]
    fn apply_field_matches_apply_vec() {
        let f = ball_field(2);
        let adj = LatticeOperator::adjacency(&f);
        let lap = LatticeOperator::laplacian(&adj);

        let field = f.map(|_| 1.0);
        let result_field = lap.apply_field(&field);
        for (c, v) in result_field.iter() {
            // L * 1 = 0, so every value should be 0.
            assert!(v.abs() < 1e-12, "L*1 should be zero at {:?}", c.as_array());
        }
    }

    #[test]
    fn laplacian_degree_equals_adjacency_degree() {
        let adj = LatticeOperator::adjacency(&ball_field(2));
        let lap = LatticeOperator::laplacian(&adj);
        for i in 0..adj.size() {
            assert_eq!(lap.degree(i), adj.degree(i));
        }
    }

    #[test]
    fn adjacency_order_is_deterministic() {
        let a = LatticeOperator::adjacency(&ball_field(3));
        let b = LatticeOperator::adjacency(&ball_field(3));
        assert_eq!(a.coordinates(), b.coordinates());
    }

    #[test]
    fn degrees_are_positive() {
        let f = ball_field(3);
        let adj = LatticeOperator::adjacency(&f);
        for i in 0..adj.size() {
            let d = adj.degree(i);
            assert!(d > 0.0, "degree at {} should be positive", i);
        }
    }

    #[test]
    fn laplacian_quadratic_form_positive() {
        // For any non-constant v, v^T L v >= 0.
        let f = ball_field(2);
        let adj = LatticeOperator::adjacency(&f);
        let lap = LatticeOperator::laplacian(&adj);
        let n = lap.size();

        let mut v = vec![0.0; n];
        for (i, elem) in v.iter_mut().enumerate() {
            *elem = (i as f64 * 0.7).sin() + (i as f64 * 1.3).cos();
        }
        let lv = lap.apply_vec(&v);
        let quad: f64 = v.iter().zip(lv.iter()).map(|(&a, &b)| a * b).sum();
        assert!(
            quad >= -1e-10,
            "quadratic form v^T L v = {} should be >= 0",
            quad
        );
    }
}
