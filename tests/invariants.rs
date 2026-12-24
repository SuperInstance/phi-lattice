//! Mathematical invariants that must hold for any valid construction.
//!
//! These tests encode theorems, not examples. If any of them fails,
//! the mathematics is wrong — not just the implementation.

use phi_lattice::coord::{FractionalMap, InternalCoord, LatticeCoord, Project};
use phi_lattice::field::LatticeField;
use phi_lattice::operator::LatticeOperator;
use phi_lattice::window::PentagonWindow;

/// Theorem: the sum-zero lattice is closed under neighbor generation.
/// (Every lattice neighbor of a sum-zero point is also sum-zero.)
#[test]
fn lattice_closed_under_neighbors() {
    let origin = LatticeCoord::new([0, 0, 0, 0, 0]).unwrap();
    let mut frontier = vec![origin];
    let mut all = vec![origin];
    for _ in 0..4 {
        let mut next = Vec::new();
        for c in &frontier {
            for n in c.neighbors() {
                if !all.contains(&n) {
                    assert!(
                        n.as_array().iter().sum::<i32>() == 0,
                        "neighbor {:?} not sum-zero",
                        n.as_array()
                    );
                    all.push(n);
                    next.push(n);
                }
            }
        }
        frontier = next;
    }
}

/// Theorem: physical projection is linear.
/// π(a + b) = π(a) + π(b) for lattice vectors a, b.
#[test]
fn projection_is_linear() {
    for i in 0..20u32 {
        let a = LatticeCoord::from_content(&i.to_be_bytes());
        for j in (i + 1)..(i + 5).min(20) {
            let b = LatticeCoord::from_content(&j.to_be_bytes());
            let sum: [i32; 5] = std::array::from_fn(|k| a.as_array()[k] + b.as_array()[k]);

            // Project the sum directly (not necessarily sum-zero, but
            // the projection is still defined).
            let pa_sum = phi_address::physical_projection(&sum);
            let pa_a = a.physical();
            let pa_b = b.physical();

            // Tolerance scales with coordinate magnitude: ~2^28 values
            // with trig coefficients accumulate ~1e-8 absolute error.
            let mag = sum.iter().map(|&c| (c as f64).abs()).sum::<f64>();
            let tol = 1e-10 * mag.max(1.0);
            assert!(
                (pa_sum.0 - (pa_a.x + pa_b.x)).abs() < tol,
                "linearity x: π({:?}+{:?}) ≠ π({:?})+π({:?})",
                a.as_array(),
                b.as_array(),
                a.as_array(),
                b.as_array()
            );
            assert!(
                (pa_sum.1 - (pa_a.y + pa_b.y)).abs() < tol,
                "linearity y failed"
            );
        }
    }
}

/// Theorem: the fractional map is idempotent.
/// Applying it twice gives the same result as applying it once.
#[test]
fn fractional_map_idempotent() {
    let frac = FractionalMap;
    for i in 0..50u32 {
        let c = LatticeCoord::from_content(&i.to_be_bytes());
        let internal = c.internal();
        let f1 = frac.project(&internal);
        let f2 = frac.project(&InternalCoord { x: f1.fx, y: f1.fy });
        assert!((f1.fx - f2.fx).abs() < 1e-12);
        assert!((f1.fy - f2.fy).abs() < 1e-12);
    }
}

/// Theorem: the graph Laplacian is symmetric positive semi-definite.
/// Verified by: L·1 = 0 and vᵀLv ≥ 0 for all v (tested on random vectors).
#[test]
fn laplacian_is_psd() {
    let mut field = LatticeField::new();
    let origin = LatticeCoord::new([0, 0, 0, 0, 0]).unwrap();
    field.insert(origin, 1.0f64);
    let mut frontier = vec![origin];
    for _ in 0..3 {
        let mut next = Vec::new();
        for c in &frontier {
            for n in c.neighbors() {
                if field.insert(n, 1.0f64).is_none() && !next.contains(&n) {
                    next.push(n);
                }
            }
        }
        frontier = next;
    }

    let adj = LatticeOperator::adjacency(&field);
    let lap = LatticeOperator::laplacian(&adj);
    let n = lap.size();

    // L·1 = 0
    let ones = vec![1.0f64; n];
    let l1 = lap.apply_vec(&ones);
    for (i, &v) in l1.iter().enumerate() {
        assert!(v.abs() < 1e-12, "L·1 at {} = {} (should be 0)", i, v);
    }

    // vᵀLv ≥ 0 for pseudo-random v
    for seed in 0..10u64 {
        let v: Vec<f64> = (0..n)
            .map(|i| {
                let x =
                    ((i as u64) ^ (seed.wrapping_mul(0x9E3779B97F4A7C15))).wrapping_mul(0xDEADBEEF);
                ((x >> 33) as f64 / (1u64 << 31) as f64) - 0.5
            })
            .collect();
        let lv = lap.apply_vec(&v);
        let quad: f64 = v.iter().zip(lv.iter()).map(|(&a, &b)| a * b).sum();
        assert!(
            quad >= -1e-10,
            "vᵀLv = {} for seed {} (should be ≥ 0)",
            quad,
            seed
        );
    }
}

/// Theorem: window acceptance is consistent with patch generation.
/// Every point in a penrose_patch must pass window.accepts().
#[test]
fn patch_window_consistency() {
    let w = PentagonWindow::unit();
    let patch = phi_lattice::penrose_patch(&w, 4);
    for c in &patch {
        assert!(
            w.accepts(c.internal()),
            "patch point {:?} not in window",
            c.as_array()
        );
    }
}

/// Theorem: the Fourier transform of the window at k=0 equals the area.
/// This is the limit of the closed-form polygon FT as k → 0.
#[test]
fn window_ft_at_zero_is_area() {
    for &r in &[0.5, 1.0, 2.0, 3.7] {
        let w = PentagonWindow { radius: r };
        let (re, im) = w.fourier_transform(0.0, 0.0);
        assert!(
            (re - w.area()).abs() < 1e-10,
            "FT(0) = {} vs area {} for R={}",
            re,
            w.area(),
            r
        );
        assert!(im.abs() < 1e-10);
    }
}
