//! Spectral statistics: Penrose P3 tiling vs. square grid.
//!
//! Computes the full graph-Laplacian spectrum of a disc cut from a Penrose
//! P3 tiling and of a square grid of similar size, then the mean
//! level-spacing ratio <r> of each.
//!
//! | Reference | <r> |
//! |-----------|-----|
//! | Poisson | ~0.386 |
//! | GOE | ~0.531 |
//!
//! Read the result with care: a finite disc of a few hundred vertices is
//! nearly five-fold symmetric, and mixing symmetry sectors pushes <r>
//! towards Poisson whatever the sectors do. This example does not separate
//! them, so it does not classify the infinite tiling.
//!
//! Run with:
//! ```bash
//! cargo run --release --example spectral_compare
//! ```

use phi_lattice::coord::LatticeCoord;
use phi_lattice::layered::LayeredWindow;
use phi_lattice::operator::LatticeOperator;
use phi_lattice::p3::{p3_edges, penrose_patch_p3};
use phi_lattice::spectrum::{level_spacing, spectrum};
use std::fmt::Write as _;

fn main() {
    // ── A disc of the Penrose P3 tiling ─────────────────────────────────
    let patch: Vec<_> = penrose_patch_p3(&LayeredWindow::penrose(), 6)
        .into_iter()
        .filter(|(c, _)| {
            let (x, y) = c.physical();
            x.hypot(y) < 11.0
        })
        .collect();
    let (edges, _) = p3_edges(&patch);
    // `LatticeOperator` wants one distinct label per vertex; only the
    // edge list matters for the spectrum.
    let labels: Vec<LatticeCoord> = (0..patch.len() as i32)
        .map(|i| LatticeCoord::new([i, -i, 0, 0, 0]).expect("sum zero"))
        .collect();
    let penrose_lap = LatticeOperator::laplacian(&LatticeOperator::from_edges(labels, &edges));
    println!(
        "Penrose P3 disc: {} vertices, {} edges",
        patch.len(),
        edges.len()
    );

    // ── Analytical square grid eigenvalues (open boundaries) ───────────
    // Coprime side lengths avoid (i,j)↔(j,i) exact degeneracies.
    let n_side = 19usize;
    let m_side = 26usize;
    let mut square_eigs: Vec<f64> = Vec::new();
    for i in 0..n_side {
        for j in 0..m_side {
            let lambda = 4.0
                - 2.0 * (std::f64::consts::PI * i as f64 / n_side as f64).cos()
                - 2.0 * (std::f64::consts::PI * j as f64 / m_side as f64).cos();
            square_eigs.push(lambda);
        }
    }
    square_eigs.sort_by(f64::total_cmp);
    println!(
        "Square grid ({} x {}): {} vertices (analytical eigenvalues)",
        n_side,
        m_side,
        square_eigs.len()
    );

    // As many Lanczos steps as vertices: the whole spectrum.
    let penrose_eigs = spectrum(&penrose_lap, penrose_lap.size(), 42);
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
    let repeated = penrose_eigs
        .windows(2)
        .filter(|w| w[1] - w[0] < 1e-8)
        .count();
    println!("  Penrose eigenvalues repeating their neighbour: {repeated}");

    // ── Level-spacing statistics ────────────────────────────────────────
    let penrose_stats = level_spacing(&penrose_eigs).expect("need at least 3 eigenvalues");
    let square_stats = level_spacing(&square_eigs).expect("need at least 3 eigenvalues");

    println!("\n{}", "=".repeat(64));
    println!("  Spectral Statistics Comparison");
    println!("{}", "=".repeat(64));
    println!();
    println!("  {:<28} {:>10} {:>10}", "System", "<r>", "ratios");
    println!("  {}", "-".repeat(50));
    println!(
        "  {:<28} {:>10.4} {:>10}",
        format!("Penrose P3 ({} verts)", patch.len()),
        penrose_stats.mean_ratio,
        penrose_stats.count
    );
    println!(
        "  {:<28} {:>10.4} {:>10}",
        format!("Square grid ({} x {})", n_side, m_side),
        square_stats.mean_ratio,
        square_stats.count
    );
    println!();
    println!("  Reference values: Poisson 0.386, GOE 0.531.");
    println!("  Symmetry sectors are not separated, so neither number");
    println!("  classifies the infinite system.");
    println!("{}", "=".repeat(64));

    // ── Generate SVG staircase plot ─────────────────────────────────────
    let svg = render_staircase_svg(&penrose_eigs, &square_eigs);
    std::fs::create_dir_all("assets").expect("failed to create assets dir");
    std::fs::write("assets/spectral_compare.svg", &svg).expect("failed to write SVG");
    println!("\nSVG written to assets/spectral_compare.svg");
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
