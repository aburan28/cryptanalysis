//! Hamming-weight factor-base survey at ECC2K-130: how many Frobenius
//! orbits / signed points does weight <= k buy, and what does it cost
//! to build? `cargo run --release --example koblitz_hw_base_survey -- [k]`
//! (default 3). k=2 is pinned by a unit test against the fixed profile.

use cryptanalysis_suite::cryptanalysis::ecc2k130_index_calculus::{
    curve, hamming_weight_factor_base,
};
use serde_json::json;
use std::time::Instant;

fn main() {
    let max_weight: usize = std::env::args()
        .nth(1)
        .and_then(|a| a.parse().ok())
        .unwrap_or(3);
    let kc = curve().expect("ECC2K-130 curve");
    let t = Instant::now();
    let base = hamming_weight_factor_base(&kc, max_weight).expect("Hamming base");
    println!(
        "{}",
        json!({
            "max_weight": max_weight,
            "orbits_unknowns": base.unknowns(),
            "signed_points": base.points.len(),
            "build_seconds": t.elapsed().as_secs_f64(),
        })
    );
}
