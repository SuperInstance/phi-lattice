//! Diffraction pattern of the Penrose P3 tiling.
//!
//! Evaluates the closed-form Bragg amplitude for every index h in
//! [-3,3]^5 (one per reflection), keeps the strong peaks near the origin,
//! and draws them at their physical wavevectors k∥.
//!
//! Run with:
//! ```bash
//! cargo run --release --example diffraction_peaks
//! ```

use phi_lattice::layered::LayeredWindow;
use phi_lattice::p3::{bragg_amplitude, bragg_wavevector};
use std::collections::BTreeSet;
use std::fmt::Write as _;

/// Largest |k∥| drawn.
const K_MAX: f64 = 16.0;

fn main() {
    let window = LayeredWindow::penrose();

    // h and h + (1,1,1,1,1) are the same reflection; keep one of each.
    let mut reflections = BTreeSet::new();
    for code in 0..7i32.pow(5) {
        let h: [i32; 5] = std::array::from_fn(|i| code / 7i32.pow(i as u32) % 7 - 3);
        reflections.insert(h.map(|v| v - h[4]));
    }
    println!("Reflections examined: {}", reflections.len());

    let mut peaks: Vec<([i32; 5], f64, f64, f64, f64)> = reflections
        .iter()
        .filter_map(|&h| {
            let (kx, ky) = bragg_wavevector(h);
            if kx.hypot(ky) > K_MAX {
                return None;
            }
            let (re, im) = bragg_amplitude(&window, h);
            let intensity = re * re + im * im;
            (intensity > 0.001).then_some((h, intensity, intensity, kx, ky))
        })
        .collect();
    peaks.sort_by(|a, b| b.1.total_cmp(&a.1));
    println!("Peaks with I >= 0.001 and |k| <= {K_MAX}: {}", peaks.len());

    println!(
        "\n{:>3}  {:>22}  {:>12}  {:>12}  {:>8}",
        "#", "h", "kx", "ky", "I/I0"
    );
    println!("{}", "-".repeat(72));
    for (i, &(h, intensity, _, kx, ky)) in peaks.iter().take(21).enumerate() {
        println!(
            "{:>3}  {:>22}  {kx:>12.6}  {ky:>12.6}  {intensity:>8.6}",
            i + 1,
            format!("{h:?}")
        );
    }

    // ── 10-fold symmetry check ──────────────────────────────────────────
    let (sin, cos) = (std::f64::consts::PI / 5.0).sin_cos();
    let strong: Vec<_> = peaks.iter().filter(|p| p.1 >= 0.01).collect();
    let partnered = strong
        .iter()
        .filter(|&&&(_, i1, _, kx, ky)| {
            let (rx, ry) = (kx * cos - ky * sin, kx * sin + ky * cos);
            peaks
                .iter()
                .any(|&(_, i2, _, x, y)| (x - rx).hypot(y - ry) < 1e-6 && (i2 - i1).abs() < 0.01)
        })
        .count();
    println!(
        "\nPeaks (I >= 0.01) with an equal partner after a 36-degree turn: {partnered}/{}",
        strong.len()
    );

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
        r##"  <text x="{cx:.0}" y="30" text-anchor="middle" fill="#ccc" font-family="monospace" font-size="16">Penrose P3 diffraction — intensity at k</text>"##,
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
