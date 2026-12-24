//! Spectral statistics: Penrose tiling vs. square grid.
//!
//! Computes the graph-Laplacian spectrum of a Penrose P3 patch and a
//! comparable-size square grid via Lanczos iteration, then applies
//! level-spacing analysis to classify each system's spectral type.
//!
//! The adjacency is built by **physical proximity** (edges between
//! vertices closer than a threshold in physical space), which is the
//! correct tiling adjacency — not the lattice-neighbor adjacency, which
//! gives sparse, poorly connected graphs on cut-and-project patches.
//!
//! The mean level-spacing ratio <r> is a universal classifier:
//!
//! | Class | <r> | Physics |
//! |-------|-----|---------|
//! | Poisson | ~0.386 | Localized / integrable |
//! | Intermediate | 0.44-0.50 | Fractal / critical |
//! | GOE | ~0.536 | Extended / chaotic |
//!
//! Quasicrystal Laplacians are expected to show **intermediate**
//! statistics — neither Poisson (too ordered) nor GOE (too chaotic),
//! reflecting their fractal eigenstate structure on the Cantor-set
//! spectrum.
//!
//! Run with:
//! ```bash
//! cargo run --example spectral_compare
//! ```

use phi_lattice::operator::LatticeOperator;
use phi_lattice::spectrum::{level_spacing, spectrum, SpectralClass};
use phi_lattice::window::{penrose_patch, PentagonWindow};
use std::fmt::Write as _;

fn main() {
    // ── Build the Penrose P3 patch ──────────────────────────────────────
    let window = PentagonWindow::unit();
    let patch = penrose_patch(&window, 12);
    println!("Penrose P3 patch (radius 12): {} vertices", patch.len());

    // Build edges by physical proximity: connect each vertex to all
    // vertices within the nearest-neighbor distance (with tolerance).
    let positions: Vec<(f64, f64)> = patch
        .iter()
        .map(|c| {
            let p = c.physical();
            (p.x, p.y)
        })
        .collect();
    let penrose_edges = proximity_edges(&positions);
    let penrose_lap = LatticeOperator::from_edges(patch.to_vec(), &penrose_edges);
    // Build the Laplacian: L = D - A
    let penrose_lap = laplacian_from_adjacency(&penrose_lap);
    println!(
        "  Adjacency: {} vertices, {} edges",
        penrose_lap.size(),
        penrose_edges.len()
    );

    // ── Analytical square grid eigenvalues ─────────────────────────────
    // Use coprime dimensions to avoid (i,j)↔(j,i) exact degeneracies.
    let n_side = 13usize;
    let m_side = 17usize;
    let mut square_eigs: Vec<f64> = Vec::new();
    for i in 0..n_side {
        for j in 0..m_side {
            let lambda = 4.0
                - 2.0 * (std::f64::consts::PI * i as f64 / n_side as f64).cos()
                - 2.0 * (std::f64::consts::PI * j as f64 / m_side as f64).cos();
            square_eigs.push(lambda);
        }
    }
    square_eigs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    println!(
        "Square grid ({} x {}): {} vertices (analytical eigenvalues)",
        n_side,
        m_side,
        square_eigs.len()
    );

    // ── Lanczos spectra ───────────────────────────────────────────────────
    let lanczos_steps = 200;
    let seed = 42u64;

    println!(
        "\nRunning Lanczos ({} steps, seed={})...",
        lanczos_steps, seed
    );
    let penrose_eigs = spectrum(&penrose_lap, lanczos_steps, seed);
    println!(
        "  Penrose: {} eigenvalues  [{:.4}, {:.4}]",
        penrose_eigs.len(),
        penrose_eigs.first().unwrap_or(&0.0),
        penrose_eigs.last().unwrap_or(&0.0)
    );
    println!(
        "  Square:  {} eigenvalues  [{:.4}, {:.4}]",
        square_eigs.len(),
        square_eigs.first().unwrap_or(&0.0),
        square_eigs.last().unwrap_or(&0.0)
    );

    // ── Level-spacing statistics ────────────────────────────────────────
    let penrose_stats = level_spacing(&penrose_eigs).expect("need at least 3 eigenvalues");
    let square_stats = level_spacing(&square_eigs).expect("need at least 3 eigenvalues");

    println!("\n{}", "=".repeat(64));
    println!("  Spectral Statistics Comparison");
    println!("{}", "=".repeat(64));
    println!();
    println!(
        "  {:<28} {:>10} {:>10} {:>10}",
        "System", "<r>", "n", "Class"
    );
    println!("  {}", "-".repeat(60));
    println!(
        "  {:<28} {:>10.4} {:>10} {:>10}",
        format!("Penrose P3 ({} verts)", patch.len()),
        penrose_stats.mean_ratio,
        penrose_stats.count,
        class_name(penrose_stats.class)
    );
    println!(
        "  {:<28} {:>10.4} {:>10} {:>10}",
        format!("Square grid ({} x {})", n_side, m_side),
        square_stats.mean_ratio,
        square_stats.count,
        class_name(square_stats.class)
    );
    println!();
    println!("  Reference values:");
    println!("    Poisson      <r> = 0.386     (localized / integrable)");
    println!("    Intermediate <r> = 0.44-0.50 (fractal / critical)");
    println!("    GOE          <r> = 0.536     (extended / chaotic)");
    println!();

    // Interpretation.
    println!("  Interpretation:");
    match penrose_stats.class {
        SpectralClass::Intermediate => {
            println!(
                "    Penrose: <r> = {:.4} -> INTERMEDIATE statistics.",
                penrose_stats.mean_ratio
            );
            println!("    The quasicrystal Laplacian shows critical spectral");
            println!("    statistics — neither integrable nor chaotic. This is");
            println!("    the signature of eigenstates living on a Cantor set.");
        }
        SpectralClass::Poisson => {
            println!(
                "    Penrose: <r> = {:.4} -> Poisson statistics (localized).",
                penrose_stats.mean_ratio
            );
            println!("    Note: finite-size Lanczos on a small patch may not");
            println!("    capture the true quasicrystal spectral class.");
        }
        SpectralClass::GOE => {
            println!(
                "    Penrose: <r> = {:.4} -> GOE statistics (extended).",
                penrose_stats.mean_ratio
            );
            println!("    Note: finite-size Lanczos on a small patch may not");
            println!("    capture the true quasicrystal spectral class.");
        }
    }
    match square_stats.class {
        SpectralClass::Intermediate => {
            println!(
                "    Square:  <r> = {:.4} -> INTERMEDIATE statistics.",
                square_stats.mean_ratio
            );
        }
        SpectralClass::Poisson => {
            println!(
                "    Square:  <r> = {:.4} -> Poisson statistics.",
                square_stats.mean_ratio
            );
            println!("    The periodic grid has uncorrelated spacings in the");
            println!("    integrable / separable regime.");
        }
        SpectralClass::GOE => {
            println!(
                "    Square:  <r> = {:.4} -> GOE statistics.",
                square_stats.mean_ratio
            );
        }
    }
    println!("{}", "=".repeat(64));

    // ── Generate SVG staircase plot ─────────────────────────────────────
    let svg = render_staircase_svg(&penrose_eigs, &square_eigs);
    std::fs::create_dir_all("assets").expect("failed to create assets dir");
    std::fs::write("assets/spectral_compare.svg", &svg).expect("failed to write SVG");
    println!("\nSVG written to assets/spectral_compare.svg");
}

fn class_name(c: SpectralClass) -> &'static str {
    match c {
        SpectralClass::Poisson => "Poisson",
        SpectralClass::Intermediate => "Intermediate",
        SpectralClass::GOE => "GOE",
    }
}

/// Build edges by connecting vertices within the nearest-neighbor distance.
fn proximity_edges(positions: &[(f64, f64)]) -> Vec<(usize, usize)> {
    let n = positions.len();
    let mut min_dist = f64::INFINITY;

    // Find minimum non-zero distance.
    for i in 0..n.min(100) {
        for j in (i + 1)..n.min(100) {
            let dx = positions[i].0 - positions[j].0;
            let dy = positions[i].1 - positions[j].1;
            let d = (dx * dx + dy * dy).sqrt();
            if d > 1e-10 && d < min_dist {
                min_dist = d;
            }
        }
    }

    // Connect all pairs within 1.1× the minimum distance.
    let threshold = min_dist * 1.1;
    let mut edges = Vec::new();
    for i in 0..n {
        for j in (i + 1)..n {
            let dx = positions[i].0 - positions[j].0;
            let dy = positions[i].1 - positions[j].1;
            let d = (dx * dx + dy * dy).sqrt();
            if d < threshold {
                edges.push((i, j));
            }
        }
    }
    edges
}

/// Convert an adjacency operator to a graph Laplacian by computing L = D - A.
///
/// Since `LatticeOperator` stores only non-zero entries, we construct
/// the Laplacian by iterating over all stored edges.
fn laplacian_from_adjacency(adj: &LatticeOperator) -> LatticeOperator {
    // The LatticeOperator API provides `laplacian()` — delegate to it.
    LatticeOperator::laplacian(adj)
}

/// Render side-by-side eigenvalue staircase plots as SVG.
fn render_staircase_svg(penrose_eigs: &[f64], square_eigs: &[f64]) -> String {
    let panel_w = 360.0f64;
    let panel_h = 400.0f64;
    let margin = 50.0f64;
    let total_w = margin * 3.0 + panel_w * 2.0;
    let total_h = margin * 2.0 + panel_h + 60.0;

    let mut svg = String::new();
    writeln!(
        svg,
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {total_w:.0} {total_h:.0}" width="{total_w:.0}" height="{total_h:.0}">"##
    )
    .unwrap();
    writeln!(
        svg,
        r##"  <rect width="100%" height="100%" fill="#fafafa"/>"##
    )
    .unwrap();

    let title_y = 25.0;
    writeln!(
        svg,
        r##"  <text x="{:.0}" y="{title_y}" text-anchor="middle" fill="#333" font-family="monospace" font-size="16" font-weight="bold">Spectral Staircase: Penrose vs. Square</text>"##,
        total_w / 2.0
    )
    .unwrap();

    let panels = [
        ("Penrose P3", penrose_eigs, "#2196F3", margin),
        (
            "Square Grid",
            square_eigs,
            "#FF5722",
            margin * 2.0 + panel_w,
        ),
    ];

    for (label, eigs, color, x_off) in &panels {
        render_panel(
            &mut svg,
            label,
            eigs,
            color,
            *x_off,
            margin + 30.0,
            panel_w,
            panel_h,
        );
    }

    writeln!(svg, r##"</svg>"##).unwrap();
    svg
}

#[allow(clippy::too_many_arguments)]
fn render_panel(
    svg: &mut String,
    label: &str,
    eigs: &[f64],
    color: &str,
    x_off: f64,
    y_off: f64,
    w: f64,
    h: f64,
) {
    if eigs.len() < 2 {
        return;
    }

    let max_eig = eigs.last().unwrap_or(&1.0).abs().max(1e-10);
    let n = eigs.len() as f64;

    writeln!(
        svg,
        r##"  <rect x="{x_off:.0}" y="{y_off:.0}" width="{w:.0}" height="{h:.0}" fill="white" stroke="#ddd" stroke-width="1" rx="4"/>"##
    )
    .unwrap();

    writeln!(
        svg,
        r##"  <text x="{:.0}" y="{:.0}" text-anchor="middle" fill="#333" font-family="monospace" font-size="13">{label}</text>"##,
        x_off + w / 2.0,
        y_off - 8.0
    )
    .unwrap();

    writeln!(
        svg,
        r##"  <text x="{:.0}" y="{:.0}" text-anchor="middle" fill="#666" font-family="monospace" font-size="10" transform="rotate(-90 {:.0} {:.0})">eigenvalue</text>"##,
        x_off - 30.0,
        y_off + h / 2.0,
        x_off - 30.0,
        y_off + h / 2.0
    )
    .unwrap();

    writeln!(
        svg,
        r##"  <text x="{:.0}" y="{:.0}" text-anchor="middle" fill="#666" font-family="monospace" font-size="10">eigenvalue index n</text>"##,
        x_off + w / 2.0,
        y_off + h + 18.0
    )
    .unwrap();

    for i in 0..=4 {
        let frac = i as f64 / 4.0;
        let y_val = max_eig * frac;
        let y_px = y_off + h - frac * h;
        writeln!(
            svg,
            r##"  <line x1="{x_off:.0}" y1="{y_px:.1}" x2="{:.0}" y2="{y_px:.1}" stroke="#eee" stroke-width="0.5"/>"##,
            x_off + w
        )
        .unwrap();
        writeln!(
            svg,
            r##"  <text x="{:.0}" y="{y_px:.1}" text-anchor="end" fill="#999" font-family="monospace" font-size="9">{y_val:.1}</text>"##,
            x_off - 4.0
        )
        .unwrap();
    }

    let mut points = String::new();
    for (i, &eig) in eigs.iter().enumerate() {
        let x = x_off + (i as f64 / (n - 1.0)) * w;
        let y = y_off + h - (eig / max_eig) * h;
        write!(points, "{x:.1},{y:.1} ").expect("write to string");
    }

    writeln!(
        svg,
        r##"  <polyline points="{points}" fill="none" stroke="{color}" stroke-width="1.5"/>"##
    )
    .unwrap();

    writeln!(
        svg,
        r##"  <line x1="{x_off:.0}" y1="{y_off:.0}" x2="{x_off:.0}" y2="{:.0}" stroke="#333" stroke-width="1"/>"##,
        y_off + h
    )
    .unwrap();
    writeln!(
        svg,
        r##"  <line x1="{x_off:.0}" y1="{:.0}" x2="{:.0}" y2="{:.0}" stroke="#333" stroke-width="1"/>"##,
        y_off + h,
        x_off + w,
        y_off + h
    )
    .unwrap();
}
