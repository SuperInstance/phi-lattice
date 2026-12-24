//! # phi-lattice
//!
//! Sparse tensor algebra on the A₄ lattice — Penrose cut-and-project
//! fields, graph Laplacians, window-space spectral methods, and exact
//! diffraction.
//!
//! ## Why aperiodic lattices need their own tensor tooling
//!
//! Dense tensor libraries (ndarray, nalgebra, torch) assume a periodic
//! index set: `(usize, usize)` on a grid. Convolution theorems, FFT,
//! and Bloch's theorem all rest on that periodicity. A quasicrystal
//! has none. The Penrose tiling's adjacency structure is aperiodic,
//! and there is no Bloch momentum to label its eigenstates.
//!
//! phi-lattice embraces the aperiodicity instead of fighting it:
//!
//! - **The lattice is the index set.** No resampling, no padding, no
//!   periodic boundary conditions. `LatticeField<T>` indexes by
//!   `LatticeCoord` directly.
//!
//! - **The internal space is the spectral domain.** Where periodic
//!   systems use Fourier transforms in momentum space, quasicrystals
//!   use the fractional internal coordinate in [0,1)². The diffraction
//!   intensity is |Ŵ(k⊥)|² — the squared Fourier transform of the
//!   acceptance window.
//!
//! - **Type safety as mathematical correctness.** `PhysicalCoord` and
//!   `InternalCoord` are different types. Passing one where the other
//!   is expected is a compile error, not a silent bug.
//!
//! ## Modules
//!
//! | [`coord`] | `LatticeCoord`, `PhysicalCoord`, `InternalCoord`, `FracInternal`, `Project` trait |
//! | [`field`] | `LatticeField<T>` — sparse tensor field over A₄ |
//! | [`layered`] | `Layer`, `LayeredWindow`, `Pentagon` — Z⁵ layer-resolved windows |
//! | [`operator`] | `LatticeOperator` — adjacency, graph Laplacian |
//! | [`p3`] | `Z5Coord`, `penrose_patch_p3()`, `p3_edges()` — true Penrose P3 generation |
//! | [`spectrum`] | Lanczos iteration, level-spacing statistics, spectral classification |
//! | [`substitution`] | `TileCounts`, `SubstitutionMatrix` — inflation algebra |
//! | [`window`] | `PentagonWindow`, `penrose_patch()` (single-window quasilattice), diffraction |
//!
//! ## Quick start
//!
//! ```
//! use phi_lattice::coord::LatticeCoord;
//! use phi_lattice::field::LatticeField;
//! use phi_lattice::operator::LatticeOperator;
//! use phi_lattice::window::{PentagonWindow, penrose_patch};
//!
//! // A pentagonal quasilattice patch: one window on the sum-zero lattice.
//! // (For the Penrose P3 tiling use `p3::penrose_patch_p3`.)
//! let window = PentagonWindow::unit();
//! let patch = penrose_patch(&window, 5);
//! assert!(!patch.is_empty());
//!
//! // Build a field on the patch
//! let mut field = LatticeField::new();
//! for (i, c) in patch.iter().enumerate() {
//!     field.insert(*c, i as f64);
//! }
//!
//! // Compute the graph Laplacian
//! let adjacency = LatticeOperator::adjacency(&field);
//! let laplacian = LatticeOperator::laplacian(&adjacency);
//!
//! // Smallest eigenvalue of any graph Laplacian is always 0
//! let eigs = phi_lattice::spectrum::smallest_eigenvalues(&laplacian, 1, 30, 42);
//! assert!(eigs[0].abs() < 1e-10);
//! ```

pub mod anyon;
pub mod coord;
pub mod exact;
pub mod field;
pub mod layered;
pub mod operator;
pub mod p3;
pub mod spectrum;
pub mod substitution;
pub mod window;

// Convenience re-exports.
pub use anyon::{
    f_matrix, fuse, fusion_multiplicity, fusion_paths_to_tau, fusion_paths_to_vacuum,
    pentagon_deviation, pentagon_deviation_of, r_matrix, total_quantum_dimension, FibonacciAnyon,
};
pub use coord::{
    FracInternal, InternalCoord, InternalProjection, LatticeCoord, PhysicalCoord,
    PhysicalProjection, Project,
};
pub use exact::PhiInt;
pub use field::LatticeField;
pub use layered::{Layer, LayeredWindow, Pentagon};
pub use operator::LatticeOperator;
pub use p3::{
    bragg_amplitude, bragg_wavevector, deflate_window, inflate_field_p3, inflate_patch_p3,
    p3_edges, penrose_patch_p3, phason_patch_p3, phason_structure_factor, phason_wave,
    substitution_flow_p3, uniform_strain, Z5Coord, Z5Field,
};
pub use spectrum::{level_spacing, LevelSpacing, SpectralClass};
pub use substitution::{SubstitutionMatrix, TileCounts, TileType};
pub use window::{penrose_patch, PentagonWindow};
