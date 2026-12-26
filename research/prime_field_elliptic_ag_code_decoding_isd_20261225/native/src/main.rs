#![forbid(unsafe_code)]

mod ag_code;
mod curve;
mod field;
mod panels;
mod rng;
mod solvers;
mod stats;

use crate::panels::run_all_panels;
use crate::rng::parse_json;
use std::env;
use std::fs;
use std::path::Path;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(args[i].clone());
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    let seeds_file = seeds_path.expect("--seeds <path> required");
    let out_file = out_path.expect("--out <path> required");

    let src = fs::read_to_string(&seeds_file).expect("read SEEDS.json");
    let seeds = parse_json(&src);
    let report_json = run_all_panels(&seeds);

    if let Some(parent) = Path::new(&out_file).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_file, &report_json).expect("write measurements.json");
    println!("Wrote {out_file} ({} bytes)", report_json.len());
}

#[cfg(test)]
mod tests {
    use crate::ag_code::{
        berlekamp_welch_decode, certify_exact_near_mds_distance, check_abel_jacobi_equivalence,
        hamming_weight, rr_basis, AgCode,
    };
    use crate::curve::{generate_prime_order_curves, Point};
    use crate::field::{add_mod, batch_inv_c, inv_mod, mul_mod, OpCounter};
    use crate::rng::Rng;
    use crate::solvers::{
        solve_ag_prange_isd_ic, solve_ag_stern_isd_ic, solve_direct_s3_m2_ic,
        solve_pollard_rho_neg_w16,
    };

    #[test]
    fn test_field_and_batch_inv() {
        let p = 65537u64;
        let vals = vec![0u64, 3, 17, 0, 12345, 65536];
        let mut ops = OpCounter::default();
        let invs = batch_inv_c(&vals, p, &mut ops);
        assert_eq!(ops.invs, 1);
        for (&v, &iv) in vals.iter().zip(invs.iter()) {
            if v == 0 {
                assert_eq!(iv, 0);
            } else {
                assert_eq!(mul_mod(v, iv, p), 1);
                assert_eq!(Some(iv), inv_mod(v, p));
            }
        }
    }

    #[test]
    fn test_rr_basis_and_ag_code_orthogonality_and_distance() {
        let b = rr_basis(7);
        assert_eq!(b.len(), 7);
        let poles: Vec<usize> = b.iter().map(|m| m.pole_order).collect();
        assert_eq!(poles, vec![0, 2, 3, 4, 5, 6, 7]);

        let mut rng = Rng::new(123456);
        let curves = generate_prime_order_curves(12, 2, &mut rng);
        for curve in &curves {
            assert!(curve.is_on_curve(curve.g));
            assert_eq!(curve.scalar_mul(curve.n, curve.g), Point::Inf);
            let pts = curve.collect_distinct_points(12, 5);
            let mut ops = OpCounter::default();
            let code = AgCode::new(curve, &pts, 3, &mut ops);
            assert!(code.check_orthogonality());
            let (d, _, ok) = certify_exact_near_mds_distance(curve, &code);
            assert!(ok);
            assert!(d == 9 || d == 10);
        }
    }

    #[test]
    fn test_berlekamp_welch_even_and_odd_redundancy_and_r_zero() {
        let mut rng = Rng::new(777777);
        let curve = &generate_prime_order_curves(14, 1, &mut rng)[0];
        // Test both even (n-k = 12, t_max = 5) and odd (n-k = 15, t_max = 7) redundancy.
        for &(n, k) in &[(18usize, 6usize), (21, 6)] {
            let pts = curve.collect_distinct_points(n, 13);
            let mut ops = OpCounter::default();
            let code = AgCode::new(curve, &pts, k, &mut ops);
            let t_max = (n - k - 1) / 2;

            // r = 0 returns zero codeword (0 nonzero codewords).
            let r_zero = vec![0u64; n];
            let (_, cw0) = berlekamp_welch_decode(&code, &r_zero, t_max, &mut ops).expect("decode 0");
            assert_eq!(hamming_weight(&cw0), 0);

            // Random messages and error weights t = 0..=t_max recover 100%.
            for t in 0..=t_max {
                let msg: Vec<u64> = (0..k).map(|_| rng.range(curve.p)).collect();
                let cw = code.encode(&msg, &mut ops);
                let mut rec = cw.clone();
                let mut pos: Vec<usize> = (0..n).collect();
                rng.shuffle(&mut pos);
                for &idx in pos.iter().take(t) {
                    rec[idx] = add_mod(rec[idx], rng.range_inclusive(1, curve.p - 1), curve.p);
                }
                let (rm, rc) =
                    berlekamp_welch_decode(&code, &rec, t_max, &mut ops).expect("BW decode must succeed");
                assert_eq!(rm, msg);
                assert_eq!(rc, cw);
            }
        }
    }

    #[test]
    fn test_abel_jacobi_w2_and_w3_primal_and_dual() {
        let mut rng = Rng::new(987654);
        let curve = &generate_prime_order_curves(13, 1, &mut rng)[0];
        let half = curve.collect_half_factor_base(16);
        let base_pts: Vec<Point> = half.iter().map(|&(x, y)| Point::Aff(x, y)).collect();
        let mut ops = OpCounter::default();

        // w = 2 positive & negative
        let q2 = curve.add(base_pts[1], base_pts[4]);
        let mut ext2 = base_pts.clone();
        ext2.push(curve.neg(q2));
        let code2 = AgCode::new(curve, &ext2, 3, &mut ops);
        let c_pos = check_abel_jacobi_equivalence(curve, &code2, &[1, 4], q2, &mut ops);
        assert!(c_pos.is_group_relation && c_pos.primal_min_weight_match && c_pos.dual_zero_syndrome_match);
        let c_neg = check_abel_jacobi_equivalence(curve, &code2, &[2, 5], q2, &mut ops);
        assert!(!c_neg.is_group_relation && c_neg.primal_min_weight_match && c_neg.dual_zero_syndrome_match);

        // w = 3 positive & negative
        let q3 = curve.add(curve.add(base_pts[0], base_pts[3]), base_pts[7]);
        let mut ext3 = base_pts.clone();
        ext3.push(curve.neg(q3));
        let code3 = AgCode::new(curve, &ext3, 4, &mut ops);
        let c3_pos = check_abel_jacobi_equivalence(curve, &code3, &[0, 3, 7], q3, &mut ops);
        assert!(c3_pos.is_group_relation && c3_pos.primal_min_weight_match && c3_pos.dual_zero_syndrome_match);
        let c3_neg = check_abel_jacobi_equivalence(curve, &code3, &[1, 2, 6], q3, &mut ops);
        assert!(!c3_neg.is_group_relation && c3_neg.primal_min_weight_match && c3_neg.dual_zero_syndrome_match);
    }

    #[test]
    fn test_live_solvers_rho_prange_stern_s3() {
        let mut rng = Rng::new(424242);
        let curve = &generate_prime_order_curves(12, 1, &mut rng)[0];
        let k = rng.range_inclusive(2, curve.n - 2);
        let q = curve.scalar_mul(k, curve.g);

        let r_rho = solve_pollard_rho_neg_w16(curve, q, 16, &mut Rng::new(11));
        assert!(r_rho.verified && r_rho.recovered_k == k);

        let r_prange = solve_ag_prange_isd_ic(curve, q, &mut Rng::new(22));
        assert!(r_prange.verified && r_prange.recovered_k == k);

        let r_stern = solve_ag_stern_isd_ic(curve, q, &mut Rng::new(33));
        assert!(r_stern.verified && r_stern.recovered_k == k);

        let r_s3 = solve_direct_s3_m2_ic(curve, q, &mut Rng::new(44));
        assert!(r_s3.verified && r_s3.recovered_k == k);
    }
}
