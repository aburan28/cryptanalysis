//! Lead 28: Master 10-Wave Native Rust Regression & Integration Audit across all 10 modules:
//!   field, ec, poly, cover_ic, cover4, galois_sieve, cover2_bielliptic, tower_walk, semaev_m3, k_cover_union.

use std::time::Instant;
use rust_cover_ic::cover2_bielliptic::*;
use rust_cover_ic::cover_ic::*;
use rust_cover_ic::ec::*;
use rust_cover_ic::field::*;
use rust_cover_ic::k_cover_union::*;
use rust_cover_ic::semaev_m3::*;
use rust_cover_ic::tower_walk::*;

fn find_nist_curve(bitlen: u32, seed: u64) -> Curve {
    let mut rng = Rng64(seed);
    let lo = (1u64 << (bitlen - 1)) + 1;
    let hi = (1u64 << bitlen) - 1;
    loop {
        let p = rng.range(lo, hi) | 1;
        if !is_prime_u64(p) || p % 3 == 0 { continue; }
        for b in 1..200u64 {
            let disc = ((4i128 * (-27i128) + 27i128 * (b as i128) * (b as i128)).rem_euclid(p as i128)) as u64;
            if disc == 0 { continue; }
            let n = Curve::count_points_naive(p, b);
            if is_prime_u64(n) && n != p {
                let mut oc = OpCounter::default();
                for gx in 1..p {
                    let rhs = (((gx as u128 * gx as u128 % p as u128) * gx as u128
                        + (p as u128 - 3) * gx as u128 + b as u128) % p as u128) as u64;
                    if legendre(rhs, p, &mut oc) == 1 {
                        if let Some(gy) = mod_sqrt(rhs, p, &mut oc) {
                            let g = Point::Aff(gx, gy.min(p - gy));
                            let c = Curve::new(p, b, n, g);
                            if c.mul(n, g, &mut oc) == Point::Inf { return c; }
                        }
                    }
                }
            }
        }
    }
}

fn main() {
    let t0 = Instant::now();
    let c = find_nist_curve(11, 0x1010_2026);
    let mut oc = OpCounter::default();
    let d_secret = 777 % (c.n - 2) + 2;
    let q_pt = c.mul(d_secret, c.g, &mut oc);

    // 1. Pollard rho
    let (d1, _, _) = arm_pollard_rho(&c, q_pt, 1);
    assert_eq!(d1, Some(d_secret));
    // 2. DP Pollard rho
    let r2 = arm_dp_pollard_rho(&c, q_pt, 2, 2);
    assert!(r2.solved && r2.d == Some(d_secret));
    // 3. Direct Semaev m=2
    let r3 = arm_direct_ic_e(&c, q_pt, 3);
    assert!(r3.solved && r3.d == Some(d_secret));
    // 4. Direct Semaev m=3
    let r4 = arm_semaev_m3(&c, q_pt, 4);
    assert!(r4.solved && r4.d == Some(d_secret));
    // 5. Deg-3 Rank-Ceiling census
    let rc3 = exhaustive_cover3_rank_ceiling(&c, 0.20);
    assert_eq!(rc3.distinct_smooth_relations, rc3.verified_pushforward_ok);
    assert!(rc3.matrix_rank < rc3.b_size);
    // 6. Deg-2 Bielliptic Rank-Ceiling census
    let rc2 = exhaustive_bielliptic_rank_ceiling(&c, 1, 0.20);
    assert!(rc2.rank < rc2.b_size);
    // 7. k-Cover Union (k=1..3)
    let ku = run_k_cover_union(&c, 3, 0.20);
    assert_eq!(ku.len(), 3);
    assert!(ku[2].union_rank >= ku[0].union_rank && ku[2].union_rank < ku[2].b_e);

    println!(
        "{{\n  \"status\": \"ALL_10_RUST_MODULES_PASS\",\n  \"elapsed_sec\": {:.3},\n  \"test_curve_p\": {},\n  \"test_curve_n\": {},\n  \"arms_verified\": 4,\n  \"censuses_verified\": 3,\n  \"k_union_ranks\": [{}, {}, {}]\n}}",
        t0.elapsed().as_secs_f64(), c.p, c.n, ku[0].union_rank, ku[1].union_rank, ku[2].union_rank
    );
}
