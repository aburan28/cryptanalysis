#![forbid(unsafe_code)]

use bin_prime_orbit_flat_decomp::panels::run_all_panels;
use bin_prime_orbit_flat_decomp::parse_json;
use std::env;
use std::fs;
use std::path::Path;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    let seeds_file = seeds_path.expect("missing --seeds <path>");
    let out_file = out_path.expect("missing --out <path>");

    let raw = fs::read_to_string(&seeds_file).expect("failed to read seeds file");
    let seeds = parse_json(&raw);
    let result_json = run_all_panels(&seeds);

    if let Some(parent) = Path::new(&out_file).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_file, &result_json).expect("failed to write output json");
    println!("Wrote {out_file} ({} bytes)", result_json.len());
}

#[cfg(test)]
mod tests {
    use bin_prime_orbit_flat_decomp::SplitMix64;
    use bin_prime_orbit_flat_decomp::fp_ec::{CurveFamily, FpCurve, FpPoint};
    use bin_prime_orbit_flat_decomp::gf2n::{BinPoint, Gf2n, KoblitzCurve};
    use bin_prime_orbit_flat_decomp::la::{matrix_rank_mod, mod_mul, solve_linear_system_mod};
    use bin_prime_orbit_flat_decomp::sat::{SatOutcome, solve_flat_sat_cadical, solve_pool_sat_cadical};

    #[test]
    fn test_gf2n_field_and_koblitz_group_law() {
        let c = KoblitzCurve::new(13, 0x201b, 0, 8012, 4, 2003);
        assert!(c.is_on_curve(c.generator));
        assert_eq!(c.scalar_mul(c.r, c.generator), BinPoint::Inf);
        assert_eq!(c.tau(c.generator), c.scalar_mul(c.lambda_tau, c.generator));
        let p = c.scalar_mul(37, c.generator);
        let q = c.scalar_mul(91, c.generator);
        let pq = c.add(p, q);
        assert_eq!(pq, c.scalar_mul(128, c.generator));
        if let (BinPoint::Affine(x1, _), BinPoint::Affine(x2, _), BinPoint::Affine(x3, _)) =
            (p, q, pq)
        {
            assert_eq!(c.eval_s3(x1, x2, x3), 0);
        }
    }

    #[test]
    fn test_koblitz_n29_crt_eigenvalue() {
        let c = KoblitzCurve::new(29, 0x2000_0005, 1, 536_911_222, 2, 268_455_611);
        assert_eq!(c.scalar_mul(c.r, c.generator), BinPoint::Inf);
        assert_eq!(c.tau(c.generator), c.scalar_mul(c.lambda_tau, c.generator));
        let q = c.scalar_mul(123_456_789, c.generator);
        assert_eq!(c.tau(q), c.scalar_mul(c.lambda_tau, q));
    }

    #[test]
    fn test_cadical_flat_sat_and_unsound_tau_breaking() {
        let c = KoblitzCurve::new(13, 0x201b, 0, 8012, 4, 2003);
        let f = &c.field;
        // Find 4 pure E_0 affine 2-flats (16 points)
        let mut flats = Vec::new();
        let mut pts = Vec::new();
        for k in 1u32..512 {
            let rep = k << 2;
            let xs = [rep, rep ^ 1, rep ^ 2, rep ^ 3];
            if xs.iter().all(|&x| c.is_valid_x(x)) {
                flats.push(rep);
                for &x in &xs {
                    if let Some(BinPoint::Affine(px, py)) = c.lift_x(x) {
                        pts.push((px, py));
                    }
                }
                if flats.len() == 4 {
                    break;
                }
            }
        }
        assert_eq!(flats.len(), 4);
        let p1 = BinPoint::Affine(pts[0].0, pts[0].1);
        let p2 = BinPoint::Affine(pts[5].0, pts[5].1);
        let q = c.add(p1, p2);
        let BinPoint::Affine(xq, _) = q else { panic!() };
        let res = solve_flat_sat_cadical(f, &flats, 1, 2, xq, 2000);
        match res.outcome {
            SatOutcome::Sat(sx1, sx2) => {
                assert_eq!(c.eval_s3(sx1, sx2, xq), 0);
            }
            other => panic!("expected SAT, got {other:?}"),
        }

        // Verify pool SAT works cleanly
        let pool: Vec<u32> = pts.iter().map(|&(x, _)| x).collect();
        let r_unfilt = solve_pool_sat_cadical(f, &pool, xq, false, 2000);
        assert!(matches!(r_unfilt.outcome, SatOutcome::Sat(_, _)));
    }

    #[test]
    fn test_fp_cm_automorphisms_and_rho() {
        let mut rng = SplitMix64::new(42);
        // j = 0 (|Aut| = 6)
        let c0 = FpCurve::new(
            "TEST_J0".to_string(),
            12,
            CurveFamily::J0,
            2593,
            0,
            11,
            2521,
            1,
            2521,
            6,
            1137,
            36,
            12,
        );
        let q0 = c0.scalar_mul(777, c0.generator);
        let (k0, _) = c0.pollard_rho(q0, true, 16, &mut rng);
        assert_eq!(k0, 777);
        assert_eq!(c0.scalar_mul(k0, c0.generator), q0);

        // j = 1728 (|Aut| = 4, cofactor 2)
        let c1 = FpCurve::new(
            "TEST_J1728".to_string(),
            12,
            CurveFamily::J1728,
            2593,
            13,
            0,
            2498,
            2,
            1249,
            4,
            1675,
            36,
            18,
        );
        let q1 = c1.scalar_mul(555, c1.generator);
        let (k1, _) = c1.pollard_rho(q1, true, 16, &mut rng);
        assert_eq!(k1, 555);
        assert_eq!(c1.scalar_mul(k1, c1.generator), q1);
        // (0, 0) is exact 2-torsion on j=1728
        assert!(c1.is_on_curve(FpPoint::Affine(0, 0)));
        assert_eq!(c1.double(FpPoint::Affine(0, 0)), FpPoint::Inf);
    }

    #[test]
    fn test_la_solver_and_conjugate_row_collapse() {
        let r = 2003u64;
        let lam = 47u64;
        let rows = vec![vec![3, 5, 7], vec![11, 2, 13], vec![17, 19, 23]];
        let rhs = vec![100, 200, 300];
        let (sol, _) = solve_linear_system_mod(&rows, &rhs, 3, r);
        let x = sol.expect("invertible 3x3");
        for i in 0..3 {
            let lhs = (mod_mul(rows[i][0], x[0], r)
                + mod_mul(rows[i][1], x[1], r)
                + mod_mul(rows[i][2], x[2], r))
                % r;
            assert_eq!(lhs, rhs[i]);
        }
        // Adding scalar multiple (conjugate row) adds 0 rank
        let r0 = matrix_rank_mod(&rows, 3, r);
        let mut aug = rows.clone();
        aug.push(rows[0].iter().map(|&v| mod_mul(v, lam, r)).collect());
        assert_eq!(matrix_rank_mod(&aug, 3, r), r0);
    }

    #[test]
    fn test_batch_inv_gf2n() {
        let f = Gf2n::new(17, 0x20009);
        let inputs: Vec<u32> = (1..100).map(|i| i * 37).collect();
        let mut out = Vec::new();
        f.batch_inv(&inputs, &mut out);
        for (&a, &inv) in inputs.iter().zip(out.iter()) {
            assert_eq!(f.mul(a, inv), 1);
        }
    }
}
