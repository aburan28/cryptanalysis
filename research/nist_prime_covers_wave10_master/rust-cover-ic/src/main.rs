//! Multi-threaded native Rust benchmark:
//!  1. Coordinate-only Pollard rho vs Direct Semaev m=2 across 12-, 14-, and 16-bit NIST-form prime curves.
//!  2. Exhaustive Rank-Ceiling Theorem census of pi_{2,3}^*(E(F_p)) in Jac(C_{2,deg3}) at B/p in {0.10, 0.25}.

mod field;
mod ec;
mod poly;
mod cover_ic;

use std::thread;
use std::time::Instant;
use crate::cover_ic::*;
use crate::ec::*;
use crate::field::*;

fn find_nist_curves(bitlen: u32, count: usize, seed: u64) -> Vec<Curve> {
    let mut rng = Rng64(seed);
    let lo = (1u64 << (bitlen - 1)) + 1;
    let hi = (1u64 << bitlen) - 1;
    let mut out = Vec::new();
    let mut seen_p = std::collections::HashSet::new();
    while out.len() < count {
        let p = rng.range(lo, hi) | 1;
        if seen_p.contains(&p) || !is_prime_u64(p) || p % 3 == 0 { continue; }
        seen_p.insert(p);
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
                            if c.mul(n, g, &mut oc) == Point::Inf {
                                out.push(c);
                                break;
                            }
                        }
                    }
                }
                if out.len() == count { break; }
            }
        }
    }
    out
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let m = v.len();
    if m == 0 { 0.0 } else if m % 2 == 1 { v[m / 2] } else { 0.5 * (v[m / 2 - 1] + v[m / 2]) }
}

fn main() {
    let t0 = Instant::now();
    let rungs = [12u32, 14u32, 16u32];
    let mut rung_summaries = Vec::new();
    let mut census_entries = Vec::new();

    for &bits in &rungs {
        let curves = find_nist_curves(bits, 4, 0x2026_1221_0000 + bits as u64);
        let mut tasks = Vec::new();
        for (ci, c) in curves.iter().enumerate() {
            for ti in 0..2usize {
                let mut sk_rng = Rng64(0xDEAD_BEEF_CAFE_0000 ^ ((bits as u64) << 16) ^ ((ci as u64) << 8) ^ ti as u64);
                let d_secret = sk_rng.range(2, c.n - 1);
                let mut tmp_oc = OpCounter::default();
                let q_pt = c.mul(d_secret, c.g, &mut tmp_oc);
                let arm_seed = 0x1234_5678_0000 ^ ((bits as u64) << 16) ^ ((ci as u64) << 8) ^ ti as u64;
                tasks.push((*c, q_pt, d_secret, arm_seed));
            }
        }

        // Parallel paired Pollard rho vs Direct Semaev m=2 across all 8 targets
        let results: Vec<_> = thread::scope(|s| {
            let handles: Vec<_> = tasks
                .into_iter()
                .map(|(c, q_pt, d_secret, arm_seed)| {
                    s.spawn(move || {
                        let (d_rho, oc_rho, _) = arm_pollard_rho(&c, q_pt, arm_seed + 1);
                        assert_eq!(d_rho, Some(d_secret), "Pollard rho scalar mismatch!");
                        let res_dir = arm_direct_ic_e(&c, q_pt, arm_seed + 2);
                        assert!(res_dir.solved && res_dir.d == Some(d_secret), "Direct Semaev mismatch!");
                        (oc_rho.meq(), res_dir.ops.meq())
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });

        let rho_meqs: Vec<f64> = results.iter().map(|r| r.0).collect();
        let dir_meqs: Vec<f64> = results.iter().map(|r| r.1).collect();
        let ratios: Vec<f64> = results.iter().map(|r| r.1 / r.0).collect();

        // Parallel exhaustive Rank-Ceiling Theorem census on first 2 curves of each rung at B = 0.10*p and B = 0.25*p
        let c_jobs: Vec<(Curve, f64)> = curves.iter().take(2).flat_map(|&c| [(c, 0.10), (c, 0.25)]).collect();
        let c_res: Vec<_> = thread::scope(|s| {
            let handles: Vec<_> = c_jobs
                .into_iter()
                .map(|(c, frac)| s.spawn(move || (frac, exhaustive_cover3_rank_ceiling(&c, frac))))
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for (frac, rc) in c_res {
            assert_eq!(rc.distinct_smooth_relations, rc.verified_pushforward_ok);
            assert!(rc.matrix_rank < rc.b_size, "Rank-ceiling invariant check");
            census_entries.push(format!(
                "    {{\"bits\": {}, \"p\": {}, \"b_frac\": {:.2}, \"B\": {}, \"distinct_x\": {}, \"distinct_rels\": {}, \"rank\": {}, \"predicted_B2_over_p\": {:.1}, \"ratio_obs_over_pred\": {:.3}}}",
                bits, rc.p, frac, rc.b_size, rc.total_distinct_x, rc.distinct_smooth_relations,
                rc.matrix_rank, rc.predicted_b2_over_p,
                rc.distinct_smooth_relations as f64 / rc.predicted_b2_over_p.max(1e-9)
            ));
        }

        rung_summaries.push(format!(
            "    \"{}\": {{\"n\": 8, \"rho_solved\": 8, \"direct_solved\": 8, \"median_meq_rho\": {:.1}, \"median_meq_direct\": {:.1}, \"median_ratio_direct_vs_rho\": {:.2}}}",
            bits, median(rho_meqs), median(dir_meqs), median(ratios)
        ));
    }

    let elapsed = t0.elapsed().as_secs_f64();
    println!(
        "{{\n  \"engine\": \"rust-cover-ic 0.1.0 (native release, multi-threaded)\",\n  \"elapsed_sec\": {:.3},\n  \"summary_by_rung\": {{\n{}\n  }},\n  \"rank_ceiling_theorem_census\": [\n{}\n  ]\n}}",
        elapsed,
        rung_summaries.join(",\n"),
        census_entries.join(",\n")
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_exceptional_branches_solve_and_rank_ceiling() {
        let curves = find_nist_curves(10, 1, 0xCAFE_BABE);
        let c = curves[0];
        let mut oc = OpCounter::default();
        // Exceptional branches: infinity, inverse, doubling
        assert_eq!(c.add(Point::Inf, c.g, &mut oc), c.g);
        assert_eq!(c.add(c.g, c.neg(c.g), &mut oc), Point::Inf);
        assert_eq!(c.add(c.g, c.g, &mut oc), c.mul(2, c.g, &mut oc));
        assert!(c.is_on_curve(c.g));
        // End-to-end coordinate-only solve for Pollard rho and Direct Semaev m=2
        let d_secret = 137 % (c.n - 2) + 2;
        let q_pt = c.mul(d_secret, c.g, &mut oc);
        let (d_rho, _, _) = arm_pollard_rho(&c, q_pt, 101);
        assert_eq!(d_rho, Some(d_secret));
        let r_dir = arm_direct_ic_e(&c, q_pt, 102);
        assert!(r_dir.solved && r_dir.d == Some(d_secret));
        // Exhaustive Rank-Ceiling Theorem verification on pi_{2,3}^*(E(F_p)) at B = 0.25*p
        let rc = exhaustive_cover3_rank_ceiling(&c, 0.25);
        assert_eq!(rc.distinct_smooth_relations, rc.verified_pushforward_ok);
        assert!(rc.distinct_smooth_relations > 0, "Expected non-zero relations at B=0.25*p");
        assert!(rc.matrix_rank < rc.b_size, "Rank must remain strictly below B (Rank-Ceiling Theorem)");
    }
}
