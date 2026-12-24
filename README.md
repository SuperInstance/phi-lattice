# phi-lattice

Sparse tensor algebra on the A₄ lattice — Penrose cut-and-project fields, graph Laplacians, window-space spectral methods, and exact diffraction.

[![Crates.io](https://img.shields.io/crates/v/phi-lattice.svg)](https://crates.io/crates/phi-lattice)
[![Docs.rs](https://img.shields.io/docsrs/phi-lattice.svg)](https://docs.rs/phi-lattice)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

## Why

Dense tensor libraries (ndarray, nalgebra, torch) assume a periodic index set. Convolution theorems, FFT, and Bloch's theorem all rest on periodicity. A quasicrystal has none. The Penrose tiling's adjacency structure is aperiodic, its Laplacian spectrum is a Cantor set, and there is no momentum space.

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

**The internal space is the spectral domain.** The diffraction intensity is |Ŵ(k⊥)|² — the squared Fourier transform of the acceptance window evaluated at internal-space wavevectors.

## Quick start

```rust
use phi_lattice::coord::LatticeCoord;
use phi_lattice::field::LatticeField;
use phi_lattice::operator::LatticeOperator;
use phi_lattice::window::{PentagonWindow, penrose_patch};

// Generate a Penrose tiling patch by cut-and-project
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

## See it work

Two examples showcase the crate's flagship capabilities — run them with:

```bash
# Exact Penrose diffraction pattern in the window Fourier space
cargo run --example diffraction_peaks

# Spectral statistics: Penrose tiling vs. square grid
cargo run --example spectral_compare
```

### Diffraction peaks

Generates 1,451 reciprocal-lattice vectors, computes exact intensities via the
acceptance-window Fourier transform, and renders a heat-map SVG. The pattern
exhibits 10-fold dihedral symmetry and golden-ratio scaling between intensity
ring hierarchies.

![Diffraction pattern of a Penrose P3 patch](assets/diffraction_peaks.svg)

### Spectral statistics comparison

Builds the graph Laplacian of a Penrose P3 patch (358 vertices) and a
comparable square grid, runs Lanczos iteration, and classifies each system's
spectral type via the Oganesyan–Huse mean level-spacing ratio ⟨r⟩.

| System | ⟨r⟩ | Classification |
|--------|-----|----------------|
| Penrose P3 (358 verts) | 0.456 | **Intermediate** (fractal / critical) |
| Square grid (13 × 17) | 0.359 | Poisson (localized / integrable) |
| Poisson reference | 0.386 | Localized |
| GOE reference | 0.536 | Extended / chaotic |

![Spectral staircase comparison](assets/spectral_compare.svg)

## Modules

| Module | Contents |
|--------|----------|
| `coord` | `LatticeCoord`, `PhysicalCoord`, `InternalCoord`, `FracInternal`, `Project` trait |
| `field` | `LatticeField<T>` — sparse tensor field over A₄ |
| `operator` | `LatticeOperator` — adjacency, graph Laplacian, sparse apply |
| `spectrum` | Lanczos iteration, level-spacing statistics, spectral classification |
| `window` | `PentagonWindow`, `penrose_patch()`, exact diffraction patterns |

## Scientific background

- **Cut-and-project**: A₄ lattice points in the sum-zero hyperplane of ℝ⁵ project to a Penrose P3 rhomb tiling when filtered by a pentagonal acceptance window.
- **Graph Laplacian spectrum**: The Penrose tiling's Laplacian has a Cantor-set spectrum — eigenvalues cluster into a fractal hierarchy of gaps. Level-spacing statistics classify the spectral type: Poisson (⟨r⟩≈0.386, localized), intermediate (0.44–0.50, critical), or GOE (⟨r⟩≈0.536, extended).
- **Diffraction**: The diffraction pattern of a model set is supported on the projection of the reciprocal lattice module. Peak intensities are |Ŵ(k⊥)|² where Ŵ is the Fourier transform of the acceptance window. The closed-form polygon FT is exact — no numerical integration.

## Research frontier

This crate provides computational infrastructure for:

- **Quasicrystal spectral theory**: eigenvalue statistics, gap labeling, integrated density of states
- **Phason dynamics**: diffusion in the internal space as a model for aperiodic structural transitions
- **Aperiodic tensor networks**: sparse tensor contraction on non-periodic index sets
- **Cut-and-project generalization**: the same framework applies to any model set ( Ammann-Beenker, shield, etc.)

## License

MIT
