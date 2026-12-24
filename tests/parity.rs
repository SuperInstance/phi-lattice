//! Parity tests: verify phi-lattice agrees with phi-address on
//! every quantity they both compute.

use phi_address as pa;
use phi_lattice::coord::LatticeCoord;

#[test]
fn physical_projection_parity() {
    for i in 0..100u32 {
        let content = i.to_be_bytes();
        let addr = pa::make_phi_address(&content);
        let coord = LatticeCoord::from_content(&content);

        let (px, py) = pa::physical_projection(&coord.as_array());
        assert!(
            (px - addr.physical.0).abs() < 1e-12,
            "physical x mismatch at i={}",
            i
        );
        assert!(
            (py - addr.physical.1).abs() < 1e-12,
            "physical y mismatch at i={}",
            i
        );
    }
}

#[test]
fn internal_fractional_parity() {
    for i in 0..100u32 {
        let content = i.to_be_bytes();
        let addr = pa::make_phi_address(&content);
        let coord = LatticeCoord::from_content(&content);

        let frac = coord.fractional();
        assert!(
            (frac.fx - addr.internal_frac.0).abs() < 1e-12,
            "fractional x mismatch at i={}",
            i
        );
        assert!(
            (frac.fy - addr.internal_frac.1).abs() < 1e-12,
            "fractional y mismatch at i={}",
            i
        );
    }
}

#[test]
fn neighbor_parity() {
    for i in 0..50u32 {
        let content = i.to_be_bytes();
        let pa_neighbors = pa::neighbors_in_l(&pa::content_to_5d_address(&content));
        let pl_neighbors = LatticeCoord::from_content(&content).neighbors();

        assert_eq!(pa_neighbors.len(), pl_neighbors.len());
        for (a, b) in pa_neighbors.iter().zip(pl_neighbors.iter()) {
            assert_eq!(a, &b.as_array());
        }
    }
}

#[test]
fn lattice_coord_from_content_matches_address() {
    for i in 0..50u32 {
        let content = i.to_be_bytes();
        let addr = pa::make_phi_address(&content);
        let coord = LatticeCoord::from_content(&content);
        assert_eq!(coord.as_array(), addr.address_5d);
    }
}
