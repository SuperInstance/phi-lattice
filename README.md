# phi-lattice

Sparse tensor algebra on quasilattices — Penrose cut-and-project tilings, graph Laplacians, spectral methods, and closed-form diffraction.

## Install

```sh
cargo add phi-lattice
```

or in Cargo.toml:

```toml
[dependencies]
phi-lattice = "0.6.4"
```

Latest release: **0.6.4** — [docs.rs](https://docs.rs/phi-lattice) · [source](https://github.com/SuperInstance/phi-lattice) · [CHANGELOG](CHANGELOG.md)

## Version history

| Version | Released | What changed |
|---|---|---|
| 0.6.4 | 2026-12-31 | The pentagon window is closed: points on the boundary are inside. |
| 0.6.3 | 2026-12-27 | Golden-ratio constant inlined, so the crate builds on Rust 1.70. |
| 0.6.2 | 2026-12-25 | Released 2026-12-25. |
| 0.6.1 | 2026-12-25 | README: install instructions, the latest version, and a version history. |
| 0.6.0 | 2026-12-25 | **`LayeredWindow::penrose()` did not give the Penrose tiling.** Its windows were P, φP, φ²P, φ³P. They are now V₁ = P, V₂ = −φP, V₃ = φP, V₄ |
| 0.5.2 | 2026-12-24 | Released 2026-12-24. |
| 0.5.1 | 2026-12-24 | Released 2026-12-24. |
| 0.5.0 | 2026-12-24 | Released 2026-12-24. |
| 0.4.0 | 2026-12-24 | Released 2026-12-24. |
| 0.3.0 | 2026-12-24 | Released 2026-12-24. |
| 0.2.2 | 2026-12-24 | Released 2026-12-24. |
| 0.2.1 | 2026-12-24 | Released 2026-12-24. |
| 0.2.0 | 2026-12-24 | Released 2026-12-24. |
| 0.1.0 | 2026-12-24 | `LatticeCoord` — A₄ lattice coordinate with sum-zero invariant enforced at construction `PhysicalCoord`, `InternalCoord`, `FracInternal` — p |



## Why

Dense tensor libraries (ndarray, nalgebra, torch) assume a periodic index set. Convolution theorems, FFT, and Bloch's theorem all rest on periodicity. A quasicrystal has none. The Penrose tiling's adjacency structure is aperiodic, and there is no Bloch momentum to label its eigenstates.

phi-lattice embraces the aperiodicity instead of fighting it.

## The paradigm

| Periodic (traditional) | Aperiodic (phi-lattice) |
|---|---|
| Index: `(usize, usize)` grid | Index: `LatticeCoord` on A₄ |
| Momentum space (Fourier) | Internal space (window fractional coordinate) |
| Bloch's theorem | Cut-and-project diffraction |
| Band structure | Cantor-set spectrum |
| Boundary conditions | None needed — the lattice is infinite |

**Type safety as mathematical correctness.** `PhysicalCoord` and `InternalCoord` are different types. Passing one where the other is expected is a compile error, not a silent runtime bug.

**The lattice is the index set.** No resampling, no padding, no periodic boundary conditions. `LatticeField<T>` indexes by `LatticeCoord` directly.

**The internal space is the spectral domain.** Diffraction amplitudes are Fourier transforms of the acceptance windows, evaluated at internal-space wavevectors.

## Quick start

```rust
use phi_lattice::coord::LatticeCoord;
use phi_lattice::field::LatticeField;
use phi_lattice::operator::LatticeOperator;
use phi_lattice::window::{PentagonWindow, penrose_patch};

// A pentagonal quasilattice: one window on the sum-zero (A₄) lattice
let window = PentagonWindow::unit();
let patch = penrose_patch(&window, 5);

// Build a field on the patch
let mut field = LatticeField::new();
for (i, c) in patch.iter().enumerate() {
    field.insert(*c, i as f64);
}

// Compute the graph Laplacian
let adjacency = LatticeOperator::adjacency(&field);
let laplacian = LatticeOperator::laplacian(&adjacency);

// Smallest eigenvalue is always 0
let eigs = phi_lattice::spectrum::smallest_eigenvalues(&laplacian, 1, 30, 42);
assert!(eigs[0].abs() < 1e-10);
```

## The Penrose tiling itself

The quick start uses a single window on A₄. The Penrose P3 rhomb tiling needs
four windows on Z⁵ (de Bruijn): `P`, `−φP`, `φP`, `−P`.

```rust
use phi_lattice::layered::LayeredWindow;
use phi_lattice::p3::{bragg_amplitude, inflate_patch_p3, p3_edges, penrose_patch_p3};

let window = LayeredWindow::penrose();
let vertices = penrose_patch_p3(&window, 4);
let (edges, edge_length) = p3_edges(&vertices);
assert_eq!(edge_length, 1.0);
assert!(!edges.is_empty());

// Inflation: the tiling with edge length φ, on a subset of the vertices.
let coarse = inflate_patch_p3(&window, 4);
assert!(coarse.len() < vertices.len());

// Bragg amplitude, normalised to 1 at h = 0.
let (re, im) = bragg_amplitude(&window, [0; 5]);
assert!((re - 1.0).abs() < 1e-12 && im.abs() < 1e-12);
```

## See it work

```bash
# Penrose P3 Bragg peaks
cargo run --release --example diffraction_peaks

# Level-spacing statistics: Penrose disc vs. square grid
cargo run --release --example spectral_compare
```

### Diffraction peaks

Evaluates 9,031 reflections and draws the 791 with intensity at least 0.001
and |k| ≤ 16 at their physical wavevectors. All 81 peaks above 0.01 have an
equal partner after a 36° turn (10-fold symmetry). The closed form is checked
in the tests against a direct sum over the vertices.

![Diffraction pattern of the Penrose P3 tiling](assets/diffraction_peaks.svg)

### Spectral statistics comparison

The full Laplacian spectrum of a 466-vertex disc of the P3 tiling and of a
19 × 26 grid, with the Oganesyan–Huse mean level-spacing ratio ⟨r⟩.

| System | ⟨r⟩ |
|--------|-----|
| Penrose P3 disc (466 vertices) | 0.321 |
| Square grid (19 × 26) | 0.396 |
| Poisson reference | 0.386 |
| GOE reference | 0.531 |

These numbers do **not** classify the Penrose spectrum: the disc is nearly
five-fold symmetric and the sectors are not separated, which pushes ⟨r⟩ down.
Versions up to 0.5.2 reported 0.456 ("intermediate"); that was measured on the
single-window A₄ set, from Ritz values rather than the spectrum.

![Spectral staircase comparison](assets/spectral_compare.svg)

## Modules

| Module | Contents |
|--------|----------|
| `coord` | `LatticeCoord`, `PhysicalCoord`, `InternalCoord`, `FracInternal`, `Project` trait |
| `field` | `LatticeField<T>` — sparse tensor field over A₄ |
| `operator` | `LatticeOperator` — adjacency, graph Laplacian, sparse apply |
| `spectrum` | Lanczos iteration, level-spacing statistics, spectral classification |
| `window` | `PentagonWindow`, `penrose_patch()` (single-window quasilattice), its diffraction |
| `p3`, `layered` | Penrose P3 patches, edges, inflation, phasons, Bragg amplitudes |
| `exact` | `PhiInt` — arithmetic in ℤ[φ] |
| `substitution`, `anyon` | Inflation matrix; Fibonacci fusion, F/R matrices, pentagon check |

## Scientific background

- **Cut-and-project**: Z⁵ points with index Σn mod 5 = γ ∈ {1,2,3,4} whose internal projection lies in window V_γ (shifted slightly off the singular position) are the vertices of a Penrose P3 rhomb tiling.
- **Acceptance window**: the single pentagon window is closed — a point on its boundary is inside — with a tolerance of 1e-12 relative to the window radius.
- **Graph Laplacian spectrum**: The Penrose Laplacian has highly degenerate, locally supported eigenstates and fractal-looking wavefunctions. The fine structure of its spectrum in the infinite-volume limit is not something this crate establishes.
- **Diffraction**: The diffraction of a model set is supported on the projection of the reciprocal lattice. Amplitudes are Fourier transforms of the windows; the polygon transform is closed-form, no numerical integration.

## Research frontier

This crate provides computational infrastructure for:

- **Quasicrystal spectral theory**: eigenvalue statistics and integrated density of states
- **Phason dynamics**: diffusion in the internal space as a model for aperiodic structural transitions
- **Aperiodic tensor networks**: sparse tensor contraction on non-periodic index sets
- **Cut-and-project generalization**: the same framework applies to any model set ( Ammann-Beenker, shield, etc.)

## License

MIT
