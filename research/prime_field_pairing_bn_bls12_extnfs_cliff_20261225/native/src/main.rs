#![forbid(unsafe_code)]

//! Wave 74A (`PRIME-PAIRING-BN-BLS12-EXTNFS-CLIFF-20261225`):
//! Zero-dependency Rust harness for live Miller-loop Tate pairings & MOV DLP transfer (`k in {2, 3, 4, 6}`),
//! explicit `BN(u)` & `BLS12(u)` `k = 12` verification and `exTNFS` vs Pollard rho critical cliff,
//! and cold prime-order `E(F_p)` embedding-degree tail audit + `W = 16` Pollard rho baseline.

mod arith;
mod ec;
mod pairing;
mod panels;
mod prng;
mod tower;

use std::env;
use std::fs;
use std::path::PathBuf;

use crate::panels::{run_all_panels, FullRunOutput};
use crate::prng::SeedsManifest;

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        if v.abs() >= 1e12 {
            format!("{v:.6e}")
        } else {
            format!("{v:.6}")
        }
    } else {
        "null".to_string()
    }
}

fn serialize_results_json(seeds: &SeedsManifest, out: &FullRunOutput) -> String {
    let p1 = &out.panel1;
    let p2 = &out.panel2;
    let p3 = &out.panel3;

    let mut s = String::with_capacity(64 * 1024);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{}\",\n", seeds.study_id));
    s.push_str(&format!("  \"master_seed\": {},\n", seeds.master_seed));
    s.push_str(&format!("  \"wall_s\": {},\n", fmt_f64(out.wall_s)));

    // ---- Panel 1 summary & rows ----
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"curves_total\": {},\n", p1.curves_total));
    s.push_str(&format!("    \"curves_exact_k\": {},\n", p1.curves_exact_k));
    s.push_str(&format!(
        "    \"curves_non_degenerate\": {},\n",
        p1.curves_non_degenerate
    ));
    s.push_str(&format!(
        "    \"bilinearity_total\": {},\n",
        p1.bilinearity_total
    ));
    s.push_str(&format!(
        "    \"bilinearity_passed\": {},\n",
        p1.bilinearity_passed
    ));
    s.push_str(&format!("    \"mov_total\": {},\n", p1.mov_total));
    s.push_str(&format!("    \"mov_verified\": {},\n", p1.mov_verified));
    s.push_str(&format!(
        "    \"k2_zi_ic_total\": {},\n",
        p1.k2_zi_ic_total
    ));
    s.push_str(&format!(
        "    \"k2_zi_ic_verified\": {}\n",
        p1.k2_zi_ic_verified
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel1_curves\": [\n");
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"k\": {}, \"family\": \"{}\", \"target_bits\": {}, \"p\": {}, \"r\": {}, \"trace\": {}, \"a\": {}, \"b\": {}, \"exact_k_verified\": {}, \"non_degenerate\": {}, \"order_r_in_gt\": {}, \"bilinearity_checked\": {}, \"bilinearity_passed\": {}, \"mov_targets\": {}, \"mov_verified\": {}, \"mov_solver\": \"{}\", \"mean_mov_ops\": {}, \"mean_mov_wall_us\": {}}}{}\n",
            r.k, r.family, r.target_bits, r.p, r.r, r.trace, r.a, r.b,
            r.exact_k_verified, r.non_degenerate, r.order_r_in_gt,
            r.bilinearity_checked, r.bilinearity_passed,
            r.mov_targets, r.mov_verified, r.mov_solver,
            fmt_f64(r.mean_mov_ops), fmt_f64(r.mean_mov_wall_us), comma
        ));
    }
    s.push_str("  ],\n");

    // ---- Panel 2 summary & rows ----
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"bn_total\": {},\n", p2.bn_rows.len()));
    s.push_str(&format!("    \"bn_exact_k12\": {},\n", p2.bn_exact_k12));
    s.push_str(&format!("    \"bls12_total\": {},\n", p2.bls12_rows.len()));
    s.push_str(&format!(
        "    \"bls12_exact_k12\": {},\n",
        p2.bls12_exact_k12
    ));
    s.push_str(&format!(
        "    \"total_proper_divisor_checks\": {},\n",
        p2.total_proper_divisor_checks
    ));
    s.push_str(&format!(
        "    \"total_proper_divisor_hits\": {},\n",
        p2.total_proper_divisor_hits
    ));
    s.push_str(&format!(
        "    \"k_crit_256_extnfs\": {},\n",
        fmt_f64(p2.k_crit_256_extnfs)
    ));
    s.push_str(&format!(
        "    \"k_crit_256_sextnfs\": {},\n",
        fmt_f64(p2.k_crit_256_sextnfs)
    ));
    s.push_str(&format!(
        "    \"k_crit_256_nfs\": {}\n",
        fmt_f64(p2.k_crit_256_nfs)
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel2_bn_curves\": [\n");
    for (i, r) in p2.bn_rows.iter().enumerate() {
        let comma = if i + 1 < p2.bn_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"family\": \"{}\", \"target_bits\": {}, \"u\": {}, \"p\": {}, \"r\": {}, \"cofactor\": {}, \"trace\": {}, \"b_curve\": {}, \"p_bits\": {}, \"r_bits\": {}, \"rho_val\": {}, \"phi12_divides\": {}, \"proper_divisor_hits\": {}, \"exact_k12\": {}, \"generator_verified\": {}}}{}\n",
            r.family, r.target_bits, r.u_param, r.p, r.r, r.cofactor, r.trace, r.b_curve,
            r.p_bits, r.r_bits, fmt_f64(r.rho_val), r.phi12_divides,
            r.proper_divisor_hits, r.exact_k12, r.generator_verified, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel2_bls12_curves\": [\n");
    for (i, r) in p2.bls12_rows.iter().enumerate() {
        let comma = if i + 1 < p2.bls12_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"family\": \"{}\", \"target_bits\": {}, \"u\": {}, \"p\": {}, \"r\": {}, \"cofactor\": {}, \"trace\": {}, \"b_curve\": {}, \"p_bits\": {}, \"r_bits\": {}, \"rho_val\": {}, \"phi12_divides\": {}, \"proper_divisor_hits\": {}, \"exact_k12\": {}, \"generator_verified\": {}}}{}\n",
            r.family, r.target_bits, r.u_param, r.p, r.r, r.cofactor, r.trace, r.b_curve,
            r.p_bits, r.r_bits, fmt_f64(r.rho_val), r.phi12_divides,
            r.proper_divisor_hits, r.exact_k12, r.generator_verified, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel2_cliff_kcrit\": [\n");
    for (i, r) in p2.cliff_rows.iter().enumerate() {
        let comma = if i + 1 < p2.cliff_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"log2_p\": {}, \"rho_bits\": {}, \"k_crit_extnfs\": {}, \"k_crit_sextnfs\": {}, \"k_crit_nfs\": {}}}{}\n",
            r.log2_p, fmt_f64(r.rho_bits), fmt_f64(r.k_crit_extnfs),
            fmt_f64(r.k_crit_sextnfs), fmt_f64(r.k_crit_nfs), comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel2_cliff_grid\": [\n");
    for (i, c) in p2.cliff_grid.iter().enumerate() {
        let comma = if i + 1 < p2.cliff_grid.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"log2_p\": {}, \"k\": {}, \"rho_bits\": {}, \"extnfs_bits\": {}, \"sextnfs_bits\": {}, \"nfs_bits\": {}, \"extnfs_beats_rho\": {}, \"sextnfs_beats_rho\": {}}}{}\n",
            c.log2_p, c.k, fmt_f64(c.rho_bits), fmt_f64(c.extnfs_bits),
            fmt_f64(c.sextnfs_bits), fmt_f64(c.nfs_bits),
            c.extnfs_beats_rho, c.sextnfs_beats_rho, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel2_named_curves\": [\n");
    for (i, c) in p2.named_curves.iter().enumerate() {
        let comma = if i + 1 < p2.named_curves.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"name\": \"{}\", \"log2_p\": {}, \"log2_r\": {}, \"k_desc\": \"{}\", \"rho_bits\": {}, \"extnfs_bits\": {}, \"sextnfs_bits\": {}, \"nfs_bits\": {}, \"extnfs_beats_rho\": {}, \"sextnfs_beats_rho\": {}}}{}\n",
            c.name, fmt_f64(c.log2_p), fmt_f64(c.log2_r), c.k_desc,
            fmt_f64(c.rho_bits), fmt_f64(c.extnfs_bits), fmt_f64(c.sextnfs_bits),
            fmt_f64(c.nfs_bits), c.extnfs_beats_rho, c.sextnfs_beats_rho, comma
        ));
    }
    s.push_str("  ],\n");

    // ---- Panel 3 summary & rows ----
    s.push_str("  \"panel3_summary\": {\n");
    s.push_str(&format!("    \"curves_total\": {},\n", p3.curves_total));
    s.push_str(&format!("    \"hits_k_le_12\": {},\n", p3.hits_k_le_12));
    s.push_str(&format!("    \"curves_ge_18b\": {},\n", p3.curves_ge_18b));
    s.push_str(&format!(
        "    \"hits_k_le_24_ge_18b\": {},\n",
        p3.hits_k_le_24_ge_18b
    ));
    s.push_str(&format!(
        "    \"hits_k_le_24_all\": {},\n",
        p3.hits_k_le_24_all
    ));
    s.push_str(&format!("    \"min_k_overall\": {},\n", p3.min_k_overall));
    s.push_str(&format!("    \"max_k_overall\": {},\n", p3.max_k_overall));
    s.push_str(&format!(
        "    \"median_k_over_nm1\": {},\n",
        fmt_f64(p3.median_k_over_nm1)
    ));
    s.push_str(&format!(
        "    \"mean_k_over_nm1\": {},\n",
        fmt_f64(p3.mean_k_over_nm1)
    ));
    s.push_str(&format!(
        "    \"ols_log2k_slope\": {},\n",
        fmt_f64(p3.ols_log2k_vs_log2n.slope)
    ));
    s.push_str(&format!(
        "    \"ols_log2k_slope_se\": {},\n",
        fmt_f64(p3.ols_log2k_vs_log2n.slope_se)
    ));
    s.push_str(&format!(
        "    \"ols_log2k_intercept\": {},\n",
        fmt_f64(p3.ols_log2k_vs_log2n.intercept)
    ));
    s.push_str(&format!(
        "    \"ols_log2k_r2\": {},\n",
        fmt_f64(p3.ols_log2k_vs_log2n.r2)
    ));
    s.push_str(&format!("    \"rho_total\": {},\n", p3.rho_total));
    s.push_str(&format!("    \"rho_verified\": {},\n", p3.rho_verified));
    s.push_str(&format!(
        "    \"rho_slope_gops\": {},\n",
        fmt_f64(p3.rho_ols_gops.slope)
    ));
    s.push_str(&format!(
        "    \"rho_slope_gops_se\": {},\n",
        fmt_f64(p3.rho_ols_gops.slope_se)
    ));
    s.push_str(&format!(
        "    \"rho_slope_ops30\": {},\n",
        fmt_f64(p3.rho_ols_ops30.slope)
    ));
    s.push_str(&format!(
        "    \"rho_slope_ops30_se\": {},\n",
        fmt_f64(p3.rho_ols_ops30.slope_se)
    ));
    s.push_str(&format!(
        "    \"rho_mean_s\": {},\n",
        fmt_f64(p3.rho_mean_s)
    ));
    s.push_str(&format!(
        "    \"rho_walk_ram_bytes\": {},\n",
        p3.rho_walk_ram_bytes
    ));
    s.push_str(&format!(
        "    \"rho_total_restarts\": {}\n",
        p3.rho_total_restarts
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel3_by_bit\": [\n");
    for (i, r) in p3.bit_rows.iter().enumerate() {
        let comma = if i + 1 < p3.bit_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"hits_k_le_12\": {}, \"hits_k_le_24\": {}, \"min_k\": {}, \"median_k\": {}, \"max_k\": {}, \"median_k_over_nm1\": {}, \"rho_targets\": {}, \"rho_verified\": {}, \"rho_mean_gops\": {}, \"rho_mean_ops30\": {}, \"rho_mean_s\": {}, \"rho_mean_wall_us\": {}}}{}\n",
            r.bits, r.curves, r.hits_k_le_12, r.hits_k_le_24,
            r.min_k, r.median_k, r.max_k, fmt_f64(r.median_k_over_nm1),
            r.rho_targets, r.rho_verified, fmt_f64(r.rho_mean_gops),
            fmt_f64(r.rho_mean_ops30), fmt_f64(r.rho_mean_s), fmt_f64(r.rho_mean_wall_us), comma
        ));
    }
    s.push_str("  ],\n");

    // Compact scatter array for Panel 3 figure (256 points)
    s.push_str("  \"panel3_scatter\": [\n");
    for (i, (&x, &y)) in p3
        .scatter_log2_n
        .iter()
        .zip(p3.scatter_log2_k.iter())
        .enumerate()
    {
        let comma = if i + 1 < p3.scatter_log2_n.len() {
            ","
        } else {
            ""
        };
        s.push_str(&format!("    [{:.4}, {:.4}]{}\n", x, y, comma));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds <path>");
    let out_path = out_path.expect("missing --out <path>");

    let raw = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let seeds = SeedsManifest::parse(&raw).expect("failed to parse SEEDS.json");
    let out = run_all_panels(&seeds);

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    let json = serialize_results_json(&seeds, &out);
    fs::write(&out_path, json).expect("failed to write results.json");

    println!(
        "Wave 74A complete in {:.3}s | P1: {}/{} exact k, {}/{} bilinearity, {}/{} MOV ({}/{} k=2 Z[i] IC) | P2: {}/{} BN + {}/{} BLS12 exact k=12, k_crit(256) exTNFS={:.2} SexTNFS={:.2} | P3: {}/{} cold k<=12, med k/(N-1)={:.4}, slope={:.4}, {}/{} rho (alpha={:.4})",
        out.wall_s,
        out.panel1.curves_exact_k,
        out.panel1.curves_total,
        out.panel1.bilinearity_passed,
        out.panel1.bilinearity_total,
        out.panel1.mov_verified,
        out.panel1.mov_total,
        out.panel1.k2_zi_ic_verified,
        out.panel1.k2_zi_ic_total,
        out.panel2.bn_exact_k12,
        out.panel2.bn_rows.len(),
        out.panel2.bls12_exact_k12,
        out.panel2.bls12_rows.len(),
        out.panel2.k_crit_256_extnfs,
        out.panel2.k_crit_256_sextnfs,
        out.panel3.hits_k_le_12,
        out.panel3.curves_total,
        out.panel3.median_k_over_nm1,
        out.panel3.ols_log2k_vs_log2n.slope,
        out.panel3.rho_verified,
        out.panel3.rho_total,
        out.panel3.rho_ols_gops.slope,
    );
}

#[cfg(test)]
mod tests {
    use crate::arith::{is_prime_u64, ord_mod_prime, verify_exact_embedding_degree};
    use crate::ec::{CurveFp, PtFp};
    use crate::pairing::{
        distortion_k2, ec_fp3_mul, ec_fp4_mul, ec_fp6_mul, sample_g2_k3, sample_g2_k4,
        sample_g2_k6, solve_mov_k2_zi_ic, solve_mov_k3_bsgs, solve_mov_k4_bsgs, solve_mov_k6_bsgs,
        tate_pairing_k2, tate_pairing_k3, tate_pairing_k4, tate_pairing_k6,
    };
    use crate::prng::SplitMix64;
    use crate::tower::{Fp2, Fp2Ctx, Fp3, Fp3Ctx, Fp4Ctx, Fp6Ctx};

    #[test]
    fn test_tower_field_inverses_and_sqrts() {
        let p = 1019u64; // 3 mod 4
        let fp2 = Fp2Ctx::new(p);
        let a = Fp2 { c0: 123, c1: 456 };
        let a_inv = fp2.inv(a).unwrap();
        assert_eq!(fp2.mul(a, a_inv), fp2.one());
        let a2 = fp2.sq(a);
        let rt = fp2.sqrt(a2).unwrap();
        assert_eq!(fp2.sq(rt), a2);

        let fp3 = Fp3Ctx::new(p);
        let x = Fp3 {
            c0: 17,
            c1: 89,
            c2: 311,
        };
        let x_inv = fp3.inv(x).unwrap();
        assert_eq!(fp3.mul(x, x_inv), fp3.one());
        let x2 = fp3.sq(x);
        let xrt = fp3.sqrt(x2).unwrap();
        assert_eq!(fp3.sq(xrt), x2);

        let fp4 = Fp4Ctx::new(p);
        let y = crate::tower::Fp4 {
            c0: a,
            c1: Fp2 { c0: 7, c1: 91 },
        };
        assert_eq!(fp4.mul(y, fp4.inv(y).unwrap()), fp4.one());

        let fp6 = Fp6Ctx::new(p);
        let z = crate::tower::Fp6 {
            c0: x,
            c1: Fp3 {
                c0: 5,
                c1: 42,
                c2: 19,
            },
        };
        assert_eq!(fp6.mul(z, fp6.inv(z).unwrap()), fp6.one());
    }

    #[test]
    fn test_miller_k2_bilinearity_and_zi_ic() {
        // p = 4*4099 - 1 = 16395 (not prime); find first small p = 4*r - 1
        let r = 4099u64;
        let mut rr = r;
        while !(is_prime_u64(rr) && is_prime_u64(4 * rr - 1)) {
            rr += 2;
        }
        let p = 4 * rr - 1;
        let curve = CurveFp::new(p, 1, 0).unwrap();
        let mut rng = SplitMix64::new(42);
        let g = loop {
            let pt = curve.random_point(&mut rng);
            let q = curve.mul(pt, 4);
            if q != PtFp::Inf && curve.mul(q, rr) == PtFp::Inf {
                break q;
            }
        };
        let ctx = Fp2Ctx::new(p);
        let q_g2 = distortion_k2(p, g);
        let e_base = tate_pairing_k2(&curve, &ctx, rr, g, q_g2);
        assert_ne!(e_base, ctx.one());
        assert_eq!(ctx.pow(e_base, u128::from(rr)), ctx.one());

        for (a, b) in [(7u64, 13u64), (191, 883), (rr - 1, rr - 2)] {
            let lhs = tate_pairing_k2(&curve, &ctx, rr, curve.mul(g, a), distortion_k2(p, curve.mul(g, b)));
            let rhs = ctx.pow(e_base, u128::from((a * b) % rr));
            assert_eq!(lhs, rhs);
        }

        let secret = 1337u64 % rr;
        let q_tgt = curve.mul(g, secret);
        let h_mu = tate_pairing_k2(&curve, &ctx, rr, q_tgt, q_g2);
        let res = solve_mov_k2_zi_ic(&ctx, rr, e_base, h_mu, &mut rng);
        assert!(res.verified_fpk);
        assert_eq!(res.k_rec, secret);
        assert_eq!(curve.mul(g, res.k_rec), q_tgt);
    }

    #[test]
    fn test_miller_k3_k4_k6_bilinearity_and_mov() {
        let mut rng = SplitMix64::new(777);

        // k = 3: MNT3 l = 6 -> p = 431, r = 397 (both prime!), t = 35
        let (p3, r3, t3) = (431u64, 397u64, 35i64);
        assert!(verify_exact_embedding_degree(p3, r3, 3).0);
        let (c3, g3) = loop {
            let a = rng.gen_range(1, p3);
            let b = rng.gen_range(1, p3);
            if let Some(c) = CurveFp::new(p3, a, b) {
                let pt = c.random_point(&mut rng);
                if pt != PtFp::Inf && c.mul(pt, r3) == PtFp::Inf && c.order_bsgs(&mut rng) == r3 {
                    break (c, pt);
                }
            }
        };
        let ctx3 = Fp3Ctx::new(p3);
        let q3 = sample_g2_k3(&c3, &ctx3, r3, t3, &mut rng);
        let e3 = tate_pairing_k3(&c3, &ctx3, r3, g3, q3);
        assert_ne!(e3, ctx3.one());
        assert_eq!(ctx3.pow(e3, u128::from(r3)), ctx3.one());
        let lhs3 = tate_pairing_k3(&c3, &ctx3, r3, c3.mul(g3, 19), ec_fp3_mul(&ctx3, ctx3.embed_fp(c3.a), q3, 29));
        assert_eq!(lhs3, ctx3.pow(e3, u128::from((19 * 29) % r3)));
        let h3 = tate_pairing_k3(&c3, &ctx3, r3, c3.mul(g3, 123), q3);
        assert_eq!(solve_mov_k3_bsgs(&ctx3, r3, e3, h3).k_rec, 123);

        // k = 4: MNT4 l = 16 -> p = 273 (no), l = 20 -> p = 421, r = 401 (both prime!), t = 21
        let (p4, r4, t4) = (421u64, 401u64, 21i64);
        assert!(verify_exact_embedding_degree(p4, r4, 4).0);
        let (c4, g4) = loop {
            let a = rng.gen_range(1, p4);
            let b = rng.gen_range(1, p4);
            if let Some(c) = CurveFp::new(p4, a, b) {
                let pt = c.random_point(&mut rng);
                if pt != PtFp::Inf && c.mul(pt, r4) == PtFp::Inf && c.order_bsgs(&mut rng) == r4 {
                    break (c, pt);
                }
            }
        };
        let ctx4 = Fp4Ctx::new(p4);
        let q4 = sample_g2_k4(&c4, &ctx4, r4, t4, &mut rng);
        let e4 = tate_pairing_k4(&c4, &ctx4, r4, g4, q4);
        assert_ne!(e4, ctx4.one());
        assert_eq!(ctx4.pow(e4, u128::from(r4)), ctx4.one());
        let lhs4 = tate_pairing_k4(&c4, &ctx4, r4, c4.mul(g4, 17), ec_fp4_mul(&ctx4, c4.a, q4, 31));
        assert_eq!(lhs4, ctx4.pow(e4, u128::from((17 * 31) % r4)));
        let h4 = tate_pairing_k4(&c4, &ctx4, r4, c4.mul(g4, 211), q4);
        assert_eq!(solve_mov_k4_bsgs(&ctx4, r4, e4, h4).k_rec, 211);

        // k = 6: MNT6 l = 9 -> p = 325 (no), l = 10 -> p = 401, r = 381 (no), l = 12 -> p = 577, r = 553 (no), l = 15 -> p = 901, l = 18 -> p = 1297, r = 1261 (no), l = 11 -> p = 485, l = 6 -> p = 145, l = 14 -> p = 785, l = 8 -> p = 257, r = 241 (BOTH PRIME!), t = 17!
        let (p6, r6, t6) = (257u64, 241u64, 17i64);
        assert!(verify_exact_embedding_degree(p6, r6, 6).0);
        let (c6, g6) = loop {
            let a = rng.gen_range(1, p6);
            let b = rng.gen_range(1, p6);
            if let Some(c) = CurveFp::new(p6, a, b) {
                let pt = c.random_point(&mut rng);
                if pt != PtFp::Inf && c.mul(pt, r6) == PtFp::Inf && c.order_bsgs(&mut rng) == r6 {
                    break (c, pt);
                }
            }
        };
        let ctx6 = Fp6Ctx::new(p6);
        let q6 = sample_g2_k6(&c6, &ctx6, r6, t6, &mut rng);
        let e6 = tate_pairing_k6(&c6, &ctx6, r6, g6, q6);
        assert_ne!(e6, ctx6.one());
        assert_eq!(ctx6.pow(e6, u128::from(r6)), ctx6.one());
        let lhs6 = tate_pairing_k6(&c6, &ctx6, r6, c6.mul(g6, 13), ec_fp6_mul(&ctx6, c6.a, q6, 23));
        assert_eq!(lhs6, ctx6.pow(e6, u128::from((13 * 23) % r6)));
        let h6 = tate_pairing_k6(&c6, &ctx6, r6, c6.mul(g6, 179), q6);
        assert_eq!(solve_mov_k6_bsgs(&ctx6, r6, e6, h6).k_rec, 179);
    }

    #[test]
    fn test_bn_bls12_exact_k12_and_ord() {
        // BN(u = 1): p = 103, r = 97 (both prime!)
        assert_eq!(ord_mod_prime(103, 97), 12);
        assert!(verify_exact_embedding_degree(103, 97, 12).0);
        // BLS12(v = 1, u = 4): r = 241 (prime), p = 3*241 + 4 = 727 (prime)!
        assert!(is_prime_u64(241));
        assert!(is_prime_u64(727));
        assert_eq!(ord_mod_prime(727, 241), 12);
        assert!(verify_exact_embedding_degree(727, 241, 12).0);
    }
}
