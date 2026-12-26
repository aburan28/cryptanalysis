#![forbid(unsafe_code)]

mod ec;
mod fp;
mod poly;
mod solvers;

use std::fs;
use std::path::Path;

use ec::{Curve, Point};
use fp::{OpCounts, Rng};
use poly::{s3_direct, s3_full_sym_eval, s3_pair_sym_coeffs, s3_pair_sym_eval, sylvester_det4x4, sylvester_res_quad};
use solvers::{
    solve_cyclefree_pollard_rho, solve_m3_mitm_join, solve_m4_mitm_join, solve_sym_resultant_s4,
    solve_sym_s3_quad,
};

fn median_u64(vals: &mut [u64]) -> u64 {
    vals.sort_unstable();
    let n = vals.len();
    if n == 0 {
        return 0;
    }
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        (vals[n / 2 - 1] + vals[n / 2]) / 2
    }
}

fn mean_f64(vals: &[u64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.iter().map(|&v| v as f64).sum::<f64>() / (vals.len() as f64)
}

#[derive(Clone, Debug)]
struct ArmSummary {
    name: String,
    solves: usize,
    verified: usize,
    median_ops30: u64,
    mean_ops30: f64,
    median_wall_ns: u64,
    mean_wall_ns: f64,
    mean_effective_b: f64,
    mean_candidates: f64,
}

#[allow(clippy::too_many_arguments)]
fn run_stream(
    stream_name: &str,
    bits: u32,
    seed_base: u64,
    curve_stride: u64,
    target_stride: u64,
    curves_per_bit: usize,
    targets_per_curve: usize,
    consistency_samples: usize,
    b4: usize,
    b3: usize,
    rho_part: usize,
    rho_max_factor: u64,
) -> (Vec<ArmSummary>, usize, usize, usize, usize, usize, usize) {
    let mut s3_id_ok = 0usize;
    let mut s3_id_total = 0usize;
    let mut res_det_ok = 0usize;
    let mut res_det_total = 0usize;
    let mut s4_zero_ok = 0usize;
    let mut s4_zero_total = 0usize;

    let arm_names = [
        "cyclefree_pollard_rho",
        "m3_mitm_join",
        "m4_mitm_join",
        "sym_s3_quad",
        "sym_resultant_s4",
    ];
    let mut ops_buckets: Vec<Vec<u64>> = vec![Vec::new(); 5];
    let mut wall_buckets: Vec<Vec<u64>> = vec![Vec::new(); 5];
    let mut b_buckets: Vec<Vec<u64>> = vec![Vec::new(); 5];
    let mut cand_buckets: Vec<Vec<u64>> = vec![Vec::new(); 5];
    let mut ver_counts: Vec<usize> = vec![0; 5];

    for ci in 0..curves_per_bit {
        let cseed = seed_base
            .wrapping_add((bits as u64) * 100_003)
            .wrapping_add((ci as u64) * curve_stride);
        let curve = Curve::generate(bits, cseed);
        let mut rng = Rng::new(cseed ^ 0xA5A5_5A5A_1234_5678);
        let mut dummy = OpCounts::default();

        // 1. Exact algebraic identity & resultant consistency checks
        for _ in 0..consistency_samples {
            let k1 = 1 + rng.next_range(curve.n - 1);
            let k2 = 1 + rng.next_range(curve.n - 1);
            let k3 = 1 + rng.next_range(curve.n - 1);
            let p1 = curve.scalar_mul(k1, curve.g, &mut dummy);
            let p2 = curve.scalar_mul(k2, curve.g, &mut dummy);
            let p3 = curve.scalar_mul(k3, curve.g, &mut dummy);
            let (Point::Aff { x: x1, .. }, Point::Aff { x: x2, .. }, Point::Aff { x: x3, .. }) =
                (p1, p2, p3)
            else {
                continue;
            };
            let e1 = curve.fp.add_raw(x1, x2);
            let e2 = curve.fp.mul_raw(x1, x2);
            let v_dir = s3_direct(curve.fp, curve.a, curve.b, x1, x2, x3, &mut dummy);
            let v_pair = s3_pair_sym_eval(curve.fp, curve.a, curve.b, e1, e2, x3, &mut dummy);
            let v_full = s3_full_sym_eval(curve.fp, curve.a, curve.b, x1, x2, x3, &mut dummy);
            s3_id_total += 1;
            if v_dir == v_pair && v_pair == v_full {
                s3_id_ok += 1;
            }

            // Random 4th point for Sylvester determinant == Bezout formula
            let k4 = 1 + rng.next_range(curve.n - 1);
            let p4 = curve.scalar_mul(k4, curve.g, &mut dummy);
            if let Point::Aff { x: x4, .. } = p4 {
                let e34 = curve.fp.add_raw(x3, x4);
                let e44 = curve.fp.mul_raw(x3, x4);
                let f = s3_pair_sym_coeffs(curve.fp, curve.a, curve.b, e1, e2, &mut dummy);
                let g = s3_pair_sym_coeffs(curve.fp, curve.a, curve.b, e34, e44, &mut dummy);
                let r_bez = sylvester_res_quad(curve.fp, f, g, &mut dummy);
                let r_det = sylvester_det4x4(curve.fp, f, g);
                res_det_total += 1;
                if r_bez == r_det {
                    res_det_ok += 1;
                }
            }

            // Valid 4-point zero sum: P1 + P2 + P3 + P4 = Inf
            let p4z = curve.neg(curve.add(curve.add(p1, p2, &mut dummy), p3, &mut dummy));
            if let Point::Aff { x: x4z, .. } = p4z {
                let e34z = curve.fp.add_raw(x3, x4z);
                let e44z = curve.fp.mul_raw(x3, x4z);
                let f = s3_pair_sym_coeffs(curve.fp, curve.a, curve.b, e1, e2, &mut dummy);
                let g = s3_pair_sym_coeffs(curve.fp, curve.a, curve.b, e34z, e44z, &mut dummy);
                let r_zero = sylvester_res_quad(curve.fp, f, g, &mut dummy);
                s4_zero_total += 1;
                if r_zero == 0 {
                    s4_zero_ok += 1;
                }
            }
        }

        // 2. Blind ECDLP solves across all 5 arms
        for ti in 0..targets_per_curve {
            let tseed = cseed.wrapping_add(((ti + 1) as u64) * target_stride);
            let mut trng = Rng::new(tseed);
            let secret = 1 + trng.next_range(curve.n - 1);
            let q = curve.scalar_mul(secret, curve.g, &mut dummy);

            let res_rho = solve_cyclefree_pollard_rho(&curve, q, tseed ^ 0x1111, rho_part, rho_max_factor);
            let res_m3 = solve_m3_mitm_join(&curve, q, b3);
            let res_m4 = solve_m4_mitm_join(&curve, q, b4);
            let res_sym3 = solve_sym_s3_quad(&curve, q, b3);
            let res_sym4 = solve_sym_resultant_s4(&curve, q, b4);

            let results = [res_rho, res_m3, res_m4, res_sym3, res_sym4];
            for (idx, r) in results.into_iter().enumerate() {
                if !r.verified {
                    panic!(
                        "UNVERIFIED solve in stream={} bits={} curve={} target={} arm={}",
                        stream_name, bits, ci, ti, arm_names[idx]
                    );
                }
                ver_counts[idx] += 1;
                ops_buckets[idx].push(r.ops.ops30());
                wall_buckets[idx].push(r.wall_ns);
                b_buckets[idx].push(r.effective_b as u64);
                cand_buckets[idx].push(r.candidates_checked);
            }
        }
    }

    let mut summaries = Vec::with_capacity(5);
    for idx in 0..5 {
        let mut o = ops_buckets[idx].clone();
        let mut w = wall_buckets[idx].clone();
        summaries.push(ArmSummary {
            name: arm_names[idx].to_string(),
            solves: ops_buckets[idx].len(),
            verified: ver_counts[idx],
            median_ops30: median_u64(&mut o),
            mean_ops30: mean_f64(&ops_buckets[idx]),
            median_wall_ns: median_u64(&mut w),
            mean_wall_ns: mean_f64(&wall_buckets[idx]),
            mean_effective_b: mean_f64(&b_buckets[idx]),
            mean_candidates: mean_f64(&cand_buckets[idx]),
        });
    }

    (
        summaries,
        s3_id_ok,
        s3_id_total,
        res_det_ok,
        res_det_total,
        s4_zero_ok,
        s4_zero_total,
    )
}

fn main() {
    let total_t0 = std::time::Instant::now();
    // Frozen parameters from SEEDS.json
    let bit_sizes = [14u32, 16, 18];
    let curves_per_bit = 4usize;
    let targets_per_curve = 2usize;
    let consistency_samples = 16usize;
    let b4_for = |b: u32| match b {
        14 => 14,
        16 => 20,
        18 => 30,
        _ => unreachable!(),
    };
    let b3_for = |b: u32| match b {
        14 => 32,
        16 => 64,
        18 => 128,
        _ => unreachable!(),
    };
    let streams = [
        ("A", 2026122201u64, 1009u64, 7919u64),
        ("A_prime", 2026122299u64, 2029u64, 104729u64),
    ];

    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"SYMMETRIC-SEMAEV-RESULTANT-20261222\",\n");
    json.push_str("  \"streams\": {\n");

    let mut total_s3_ok = 0usize;
    let mut total_s3_all = 0usize;
    let mut total_det_ok = 0usize;
    let mut total_det_all = 0usize;
    let mut total_z_ok = 0usize;
    let mut total_z_all = 0usize;

    let mut sym4_ops_18_a = 0u64;
    let mut m4_ops_18_a = 0u64;
    let mut rho_ops_18_a = 0u64;
    let mut sym4_wall_18_a = 0u64;
    let mut m4_wall_18_a = 0u64;
    let mut rho_wall_18_a = 0u64;

    for (si, &(sname, sbase, cstride, tstride)) in streams.iter().enumerate() {
        json.push_str(&format!("    \"{}\": {{\n", sname));
        for (bi, &bits) in bit_sizes.iter().enumerate() {
            let (sums, s3ok, s3tot, detok, dettot, zok, ztot) = run_stream(
                sname,
                bits,
                sbase,
                cstride,
                tstride,
                curves_per_bit,
                targets_per_curve,
                consistency_samples,
                b4_for(bits),
                b3_for(bits),
                16,
                64,
            );
            total_s3_ok += s3ok;
            total_s3_all += s3tot;
            total_det_ok += detok;
            total_det_all += dettot;
            total_z_ok += zok;
            total_z_all += ztot;

            println!("=== stream={} bits={} ===", sname, bits);
            for s in &sums {
                println!(
                    "  {:22} solves={}/{} med_ops30={:>10} med_wall_ns={:>12} mean_B={:>5.1} mean_cand={:>9.1}",
                    s.name, s.verified, s.solves, s.median_ops30, s.median_wall_ns, s.mean_effective_b, s.mean_candidates
                );
                if sname == "A" && bits == 18 {
                    match s.name.as_str() {
                        "sym_resultant_s4" => {
                            sym4_ops_18_a = s.median_ops30;
                            sym4_wall_18_a = s.median_wall_ns;
                        }
                        "m4_mitm_join" => {
                            m4_ops_18_a = s.median_ops30;
                            m4_wall_18_a = s.median_wall_ns;
                        }
                        "cyclefree_pollard_rho" => {
                            rho_ops_18_a = s.median_ops30;
                            rho_wall_18_a = s.median_wall_ns;
                        }
                        _ => {}
                    }
                }
            }

            json.push_str(&format!("      \"{}\": {{\n", bits));
            json.push_str(&format!(
                "        \"consistency\": {{ \"s3_id_ok\": {}, \"s3_id_total\": {}, \"res_det_ok\": {}, \"res_det_total\": {}, \"s4_zero_ok\": {}, \"s4_zero_total\": {} }},\n",
                s3ok, s3tot, detok, dettot, zok, ztot
            ));
            json.push_str("        \"arms\": {\n");
            for (ai, s) in sums.iter().enumerate() {
                json.push_str(&format!(
                    "          \"{}\": {{ \"solves\": {}, \"verified\": {}, \"median_ops30\": {}, \"mean_ops30\": {:.2}, \"median_wall_ns\": {}, \"mean_wall_ns\": {:.2}, \"mean_effective_b\": {:.2}, \"mean_candidates\": {:.2} }}{}\n",
                    s.name,
                    s.solves,
                    s.verified,
                    s.median_ops30,
                    s.mean_ops30,
                    s.median_wall_ns,
                    s.mean_wall_ns,
                    s.mean_effective_b,
                    s.mean_candidates,
                    if ai + 1 < sums.len() { "," } else { "" }
                ));
            }
            json.push_str("        }\n");
            json.push_str(&format!("      }}{}\n", if bi + 1 < bit_sizes.len() { "," } else { "" }));
        }
        json.push_str(&format!("    }}{}\n", if si + 1 < streams.len() { "," } else { "" }));
    }

    let beats_m4 = sym4_ops_18_a < m4_ops_18_a && sym4_wall_18_a < m4_wall_18_a;
    let beats_rho = sym4_ops_18_a < rho_ops_18_a && sym4_wall_18_a < rho_wall_18_a;
    let verdict = if beats_m4 || beats_rho {
        "CONFIRMED"
    } else {
        "FALSIFIED"
    };
    let elapsed_s = total_t0.elapsed().as_secs_f64();

    json.push_str("  },\n");
    json.push_str(&format!(
        "  \"consistency_totals\": {{ \"s3_id_ok\": {}, \"s3_id_total\": {}, \"res_det_ok\": {}, \"res_det_total\": {}, \"s4_zero_ok\": {}, \"s4_zero_total\": {} }},\n",
        total_s3_ok, total_s3_all, total_det_ok, total_det_all, total_z_ok, total_z_all
    ));
    json.push_str(&format!(
        "  \"falsifier\": {{ \"beats_m4_18b\": {}, \"beats_rho_18b\": {}, \"verdict\": \"{}\", \"ratio_sym4_vs_m4_ops30_18b\": {:.4}, \"ratio_sym4_vs_m4_wall_18b\": {:.4}, \"ratio_sym4_vs_rho_ops30_18b\": {:.4}, \"ratio_sym4_vs_rho_wall_18b\": {:.4} }},\n",
        beats_m4,
        beats_rho,
        verdict,
        (sym4_ops_18_a as f64) / (m4_ops_18_a.max(1) as f64),
        (sym4_wall_18_a as f64) / (m4_wall_18_a.max(1) as f64),
        (sym4_ops_18_a as f64) / (rho_ops_18_a.max(1) as f64),
        (sym4_wall_18_a as f64) / (rho_wall_18_a.max(1) as f64),
    ));
    json.push_str(&format!("  \"total_wall_s\": {:.3}\n", elapsed_s));
    json.push_str("}\n");

    let out_dir = Path::new("../results");
    let _ = fs::create_dir_all(out_dir);
    let out_path = out_dir.join("measurements.json");
    fs::write(&out_path, json).expect("write measurements.json");
    println!(
        "Wrote {} in {:.3}s | consistency s3={}/{} det={}/{} s4_zero={}/{} | verdict={}",
        out_path.display(),
        elapsed_s,
        total_s3_ok,
        total_s3_all,
        total_det_ok,
        total_det_all,
        total_z_ok,
        total_z_all,
        verdict
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_s3_symmetric_and_sylvester_consistency() {
        let curve = Curve::generate(14, 42);
        let mut dummy = OpCounts::default();
        let mut rng = Rng::new(999);
        for _ in 0..32 {
            let p1 = curve.scalar_mul(1 + rng.next_range(curve.n - 1), curve.g, &mut dummy);
            let p2 = curve.scalar_mul(1 + rng.next_range(curve.n - 1), curve.g, &mut dummy);
            let p3 = curve.scalar_mul(1 + rng.next_range(curve.n - 1), curve.g, &mut dummy);
            let p4 = curve.neg(curve.add(curve.add(p1, p2, &mut dummy), p3, &mut dummy));
            let (
                Point::Aff { x: x1, .. },
                Point::Aff { x: x2, .. },
                Point::Aff { x: x3, .. },
                Point::Aff { x: x4, .. },
            ) = (p1, p2, p3, p4)
            else {
                continue;
            };
            let e12 = curve.fp.add_raw(x1, x2);
            let e22 = curve.fp.mul_raw(x1, x2);
            let e34 = curve.fp.add_raw(x3, x4);
            let e44 = curve.fp.mul_raw(x3, x4);
            assert_eq!(
                s3_direct(curve.fp, curve.a, curve.b, x1, x2, x3, &mut dummy),
                s3_pair_sym_eval(curve.fp, curve.a, curve.b, e12, e22, x3, &mut dummy)
            );
            assert_eq!(
                s3_direct(curve.fp, curve.a, curve.b, x1, x2, x3, &mut dummy),
                s3_full_sym_eval(curve.fp, curve.a, curve.b, x1, x2, x3, &mut dummy)
            );
            let f = s3_pair_sym_coeffs(curve.fp, curve.a, curve.b, e12, e22, &mut dummy);
            let g = s3_pair_sym_coeffs(curve.fp, curve.a, curve.b, e34, e44, &mut dummy);
            let r_bez = sylvester_res_quad(curve.fp, f, g, &mut dummy);
            let r_det = sylvester_det4x4(curve.fp, f, g);
            assert_eq!(r_bez, r_det);
            assert_eq!(r_bez, 0);
        }
    }

    #[test]
    fn test_all_five_solvers_verify_14b() {
        let curve = Curve::generate(14, 20261222);
        let mut dummy = OpCounts::default();
        let q = curve.scalar_mul(1234 % curve.n, curve.g, &mut dummy);
        assert!(solve_cyclefree_pollard_rho(&curve, q, 7, 16, 64).verified);
        assert!(solve_m3_mitm_join(&curve, q, 32).verified);
        assert!(solve_m4_mitm_join(&curve, q, 14).verified);
        assert!(solve_sym_s3_quad(&curve, q, 32).verified);
        assert!(solve_sym_resultant_s4(&curve, q, 14).verified);
    }
}
