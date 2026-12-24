# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-24

### Added

- `LatticeCoord` — A₄ lattice coordinate with sum-zero invariant enforced at construction
- `PhysicalCoord`, `InternalCoord`, `FracInternal` — phantom-typed coordinates (physical and internal cannot mix at compile time)
- `Project` trait — typed linear maps between coordinate spaces
- Batch projections: `batch_physical`, `batch_internal`, `batch_fractional`
- `LatticeField<T>` — sparse tensor field over the A₄ lattice
  - Full CRUD, iteration, neighbor queries
  - `merge_add`, `scale`, `total`, `max_abs` for numeric fields
  - `map`, `map_inplace` for functional transforms
- `LatticeOperator` — sparse symmetric linear operator
  - `adjacency` — from tiling neighbor structure
  - `laplacian` — L = D − A, positive semi-definite
  - `apply_vec`, `apply_field` — sparse matrix-vector multiply
- `spectrum` — spectral methods
  - Lanczos iteration for extremal eigenvalues
  - Tridiagonal eigenvalue solver (QL with implicit shifts)
  - Level-spacing statistics with spectral classification (Poisson / Intermediate / GOE)
- `window` — acceptance windows and diffraction
  - `PentagonWindow` — regular pentagon with closed-form Fourier transform
  - `penrose_patch()` — generate Penrose tiling patches by cut-and-project
  - `diffraction_pattern()` — exact diffraction intensities at reciprocal lattice points
  - `conjugate_wavevector()` — map physical wavevectors to internal conjugates
- Property-based tests encoding mathematical invariants (projection linearity, PSD of Laplacian, window FT at k=0 = area)
- Parity tests against phi-address v0.2

[0.1.0]: https://github.com/SuperInstance/phi-lattice/releases/tag/v0.1.0
