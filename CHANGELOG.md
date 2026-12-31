# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.6.4] - 2026-12-31

### Fixed

- **The pentagon window was not closed, though the docs said it was.**
  `PentagonWindow::accepts` used a winding-number / ray-casting test whose
  strict `x_cross > x` comparison, together with vertex degeneracy at the
  ray's own height, rejected some boundary points and accepted others.
  The result depended on the direction of the boundary rather than on the
  point: of the ten reference boundary samples (five vertices, five edge
  midpoints) the published 0.6.3 accepted six and rejected four, and a
  one-ULP perturbation flipped the verdict at several of them
  (boundary-behavior probe 2026-12-30).

  `accepts` now tests the point against each of the five edge half-planes,
  so the boundary is handled uniformly, and it accepts the boundary
  explicitly, with a tolerance of `1e-12 * max(1, radius)` measured as
  distance to the edge. A point on the boundary is inside; a point further
  outside than the tolerance is outside. A degenerate window (zero radius)
  still accepts nothing.

  The accepted set is unchanged away from the boundary: over a 4,000,000
  point random sample and a 401x401 grid the new and old predicates agree
  everywhere, and over the 1,182,285 A4 lattice points enumerated at
  radius 12 they agree on every point, since no A4 lattice point lands
  within 1.7e-2 of the boundary. The generated patches are therefore
  byte-identical to 0.6.3 at root radii 4, 5, 8 and 12.

### Documentation

- README: the acceptance window is described as closed, and the install
  snippet and version history point at the current release.

## [0.6.3] - 2026-12-27

### Fixed

- The golden-ratio constant is inlined instead of taken from
  `std::f64::consts::GOLDEN_RATIO`, which is not available on Rust 1.70.

## [0.6.2] - 2026-12-25

### Documentation

- README: one install section pointing at the current version, and a version history.

## [0.6.1] - 2026-12-25

### Documentation

- README: install instructions, the latest version, and a version history.

## [0.6.0] - unreleased

### Fixed

- **`LayeredWindow::penrose()` did not give the Penrose tiling.** Its windows
  were P, φP, φ²P, φ³P. They are now V₁ = P, V₂ = −φP, V₃ = φP, V₄ = −P with a
  small generic offset. Vertex sets change.
- `deflate_window` / `inflate_patch_p3` now produce the composed Penrose
  tiling (the windows are permuted between layers, not just shrunk).
- `diffraction_pattern` evaluated the window transform without the 4π/5 factor
  of the reciprocal lattice, so intensities were wrong.
- `PhiInt::cmp_exact` returned the wrong order when |a/b| lay between 1.6 and φ.
- `lanczos` produced spurious repeated eigenvalues (no reorthogonalisation) and
  `adjacency` numbered vertices in hash order, so results varied between runs.
- `LatticeOperator::degree` returned twice the degree on a Laplacian.
- `pentagon_deviation` checked F² = I, which is not the pentagon equation.
- The examples used the single-window A₄ set and called it Penrose.

### Added

- `LayeredWindow::offset`, `GENERIC_OFFSET` (breaks struct-literal construction)
- `bragg_amplitude`, `bragg_wavevector`, `pentagon_deviation_of`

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
