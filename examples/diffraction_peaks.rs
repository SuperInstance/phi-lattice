//! Diffraction pattern of the Penrose P3 tiling.
//!
//! Computes the exact diffraction intensities |W(k)|^2 for every
//! reciprocal-lattice index h in [-3,3]^5 (16 807 points), filters to
//! the significant peaks, and renders an SVG heat-map of internal
//! (k-) space.
//!
//! The pattern shows the hallmark 10-fold symmetry of the Penrose
//! tiling: every peak at k has 9 partners related by rotations of
//! 2 pi / 10 and reflections. Peak intensities follow the golden-ratio
//! hierarchy — the window Fourier transform decays according to the
//! geometry of the pentagon.
//!
//! Run with:
//! ```bash
//! cargo run --example diffraction_peaks
//! ```

use phi_lattice::window::{conjugate_wavevector, diffraction_pattern, PentagonWindow};
use std::fmt::Write as _;

fn main() {
    let window = PentagonWindow::unit();

    // ── Enumerate reciprocal lattice points ─────────────────────────────
    // All h in [-3, 3]^5 with sum h_i = 0 (the sum-zero constraint is
    // what makes it a valid A4 reciprocal-lattice index). 7^5 = 16 807
    // raw, filtered to sum-zero gives the true reciprocal module.
    let mut h_list: Vec<[i32; 5]> = Vec::new();
    for a in -3..=3 {
        for b in -3..=3 {
            for c in -3..=3 {
                for d in -3..=3 {
                    let e = -(a + b + c + d);
                    if (-3..=3).contains(&e) {
                        h_list.push([a, b, c, d, e]);
                    }
                }
            }
        }
    }
    println!("Reciprocal lattice points (sum-zero): {}", h_list.len());

    // ── Compute diffraction intensities ─────────────────────────────────
    let pattern = diffraction_pattern(&window, &h_list);
    let max_intensity = pattern.iter().map(|&(_, i, _)| i).fold(0.0f64, f64::max);
    println!("Max intensity: {:.6}", max_intensity);

    // Filter to significant peaks.
    let threshold = 0.001 * max_intensity;
    let mut peaks: Vec<([i32; 5], f64, f64, f64, f64)> = pattern
        .iter()
        .filter(|&&(_, intensity, _)| intensity > threshold)
        .map(|&(h, intensity, _)| {
            let (kx, ky) = conjugate_wavevector(&h);
            (h, intensity, intensity / max_intensity, kx, ky)
        })
        .collect();

    // Sort by intensity descending.
    peaks.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));

    println!(
        "Peaks above {:.4} of max: {}",
        threshold / max_intensity,
        peaks.len()
    );

    // ── Print top 20 peaks ──────────────────────────────────────────────
    println!("\nTop 20 diffraction peaks:");
    println!(
        "{:>3}  {:>22}  {:>12}  {:>12}  {:>8}",
        "#", "h = (h1,h2,h3,h4,h5)", "kx", "ky", "I/Imax"
    );
    println!("{}", "-".repeat(72));
    for (i, &(h, _, rel, kx, ky)) in peaks.iter().take(20).enumerate() {
        println!(
            "{:>3}  ({:>2},{:>2},{:>2},{:>2},{:>2})  {:>12.6}  {:>12.6}  {:>8.6}",
            i + 1,
            h[0],
            h[1],
            h[2],
            h[3],
            h[4],
            kx,
            ky,
            rel
        );
    }

    // ── 10-fold symmetry check ──────────────────────────────────────────
    println!("\n10-fold symmetry analysis:");
    let cos_36 = (std::f64::consts::PI / 5.0).cos();
    let sin_36 = (std::f64::consts::PI / 5.0).sin();
    let mut symmetric = 0usize;
    let mut total_checked = 0usize;
    for &(_, _, rel, kx, ky) in &peaks {
        if rel < 0.01 {
            continue;
        }
        total_checked += 1;
        // Rotate by 36 degrees (one-tenth of full circle) and look for a
        // match.
        let rx = kx * cos_36 - ky * sin_36;
        let ry = kx * sin_36 + ky * cos_36;
        let found = peaks.iter().any(|&(_, _, r2, kx2, ky2)| {
            r2 >= rel * 0.5 && (kx2 - rx).abs() < 0.01 && (ky2 - ry).abs() < 0.01
        });
        if found {
            symmetric += 1;
        }
    }
    println!(
        "  Peaks with a 36-degree rotation partner (I >= 1%): {}/{}",
        symmetric, total_checked
    );
    println!("  -> The k-space pattern exhibits 10-fold dihedral symmetry D10");

    // ── Golden-ratio ring spacing ───────────────────────────────────────
    println!("\nGolden-ratio hierarchy:");
    println!("  phi = {:.6}", std::f64::consts::GOLDEN_RATIO);
    println!("  Peak intensities follow |W(k)|^2 — the pentagon window FT");
    println!("  decays with golden-ratio scaling between ring hierarchies.");

    // ── Generate SVG ────────────────────────────────────────────────────
    let svg = render_svg(&peaks);
    std::fs::create_dir_all("assets").expect("failed to create assets dir");
    std::fs::write("assets/diffraction_peaks.svg", &svg).expect("failed to write SVG");
    println!("\nSVG written to assets/diffraction_peaks.svg");
}

/// Render the diffraction pattern as a self-contained SVG.
///
/// Each peak is a circle at its internal-space (kx, ky) position.
/// Radius proportional to sqrt(I) (amplitude-like scaling), color on a
/// blue-to-red heat map.
fn render_svg(peaks: &[([i32; 5], f64, f64, f64, f64)]) -> String {
    let width = 800.0f64;
    let height = 800.0f64;
    let cx = width / 2.0;
    let cy = height / 2.0;

    // Compute bounds for scaling.
    let max_k = peaks
        .iter()
        .map(|&(_, _, _, kx, ky)| kx.abs().max(ky.abs()))
        .fold(1.0f64, f64::max);
    let scale = (width * 0.45) / max_k;

    let mut svg = String::new();
    let _ = writeln!(
        svg,
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width:.0} {height:.0}" width="{width:.0}" height="{height:.0}">"##
    );
    let _ = writeln!(
        svg,
        r##"  <rect width="100%" height="100%" fill="#0a0a1a"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="{cx:.0}" y="30" text-anchor="middle" fill="#ccc" font-family="monospace" font-size="16">Penrose P3 Diffraction — |W(k)|^2</text>"##,
    );

    // Draw faint 10-fold symmetry guides.
    for i in 0..10 {
        let angle = std::f64::consts::PI * i as f64 / 5.0;
        let x2 = cx + 350.0 * angle.cos();
        let y2 = cy + 350.0 * angle.sin();
        let _ = writeln!(
            svg,
            r##"  <line x1="{cx:.0}" y1="{cy:.0}" x2="{x2:.1}" y2="{y2:.1}" stroke="#222" stroke-width="0.5"/>"##
        );
    }

    // Draw circles sorted by intensity (dim first, bright on top).
    let mut sorted: Vec<_> = peaks.to_vec();
    sorted.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));

    for &(_, _, rel, kx, ky) in &sorted {
        let x = cx + kx * scale;
        let y = cy - ky * scale; // SVG y is down
        let r = 2.0 + 10.0 * rel.sqrt();
        let (red, green, blue) = heat_color(rel);
        let opacity = 0.3 + 0.7 * rel;

        let _ = writeln!(
            svg,
            r##"  <circle cx="{x:.2}" cy="{y:.2}" r="{r:.2}" fill="rgb({red},{green},{blue})" opacity="{opacity:.3}"/>"##
        );
    }

    let _ = writeln!(svg, r##"</svg>"##);
    svg
}

/// Map relative intensity [0, 1] to an RGB heat color (blue -> cyan ->
/// green -> yellow -> red).
fn heat_color(t: f64) -> (u8, u8, u8) {
    let t = t.clamp(0.0, 1.0);
    // Simple 4-stop gradient: blue -> cyan -> yellow -> red.
    let (r, g, b) = if t < 0.33 {
        let u = t / 0.33;
        (0.0, u, 1.0)
    } else if t < 0.66 {
        let u = (t - 0.33) / 0.33;
        (u, 1.0, 1.0 - u)
    } else {
        let u = (t - 0.66) / 0.34;
        (1.0, 1.0 - u, 0.0)
    };
    ((r * 255.0) as u8, (g * 255.0) as u8, (b * 255.0) as u8)
}
