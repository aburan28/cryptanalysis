#![forbid(unsafe_code)]

mod curve;
mod field;
mod panels;
mod rng;
mod rr;
mod solvers;
mod stats;

use std::env;
use std::fs;
use std::path::Path;

use crate::panels::run_all_panels;
use crate::rng::JsonVal;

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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds <path>");
    let out_path = out_path.expect("missing --out <path>");

    let raw = fs::read_to_string(&seeds_path).expect("failed to read seeds file");
    let seeds = JsonVal::parse(&raw).expect("failed to parse SEEDS.json");
    let json_out = run_all_panels(&seeds);

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &json_out).expect("failed to write measurements.json");
}

#[cfg(test)]
mod tests {
    use crate::curve::{
        generate_planted_conic_subgroup, generate_planted_subgroup_curve,
        generate_prime_order_curve, Point,
    };
    use crate::field::{CostCounter, Fp, Poly};
    use crate::rng::Rng;
    use crate::rr::{
        combine_funcs, conic_rr_split_r1, extract_residual_divisor, rr_basis, rr_kernel,
        vanishing_order_at,
    };
    use crate::solvers::{
        solve_ecdlp_pollard_rho_w16, solve_ecdlp_rr_r1, solve_ecdlp_rr_r2_pencil,
    };

    #[test]
    fn test_rr_basis_dimensions() {
        for d in [2, 3, 4, 5, 6, 8, 12, 15] {
            let b = rr_basis(d);
            assert_eq!(b.len(), d);
            assert_eq!(b[0].pole_order, 0);
            for (idx, m) in b.iter().enumerate().skip(1) {
                assert_eq!(m.pole_order, idx + 1);
                assert_eq!(2 * m.x_pow + 3 * m.y_pow, m.pole_order);
            }
        }
    }

    #[test]
    fn test_cantor_zassenhaus_exact_roots() {
        let f = Fp::new(1009);
        let mut rng = Rng::new(42);
        let mut c = CostCounter::default();
        // (x - 7)^2 * (x - 31) * (x - 500)
        let mut poly = Poly::from_coeffs(vec![1]);
        for r in [7u64, 7, 31, 500] {
            poly = poly.mul(&Poly::from_coeffs(vec![f.neg(r), 1]), f, &mut c);
        }
        let (mut roots, ok) = poly.roots_with_multiplicity(f, &mut rng, &mut c);
        assert!(ok);
        roots.sort();
        assert_eq!(roots, vec![(7, 2), (31, 1), (500, 1)]);
    }

    #[test]
    fn test_abel_jacobi_and_osculating_jets_all_degrees() {
        let mut rng = Rng::new(12345);
        let curve = generate_prime_order_curve(12, &mut rng);
        let canon = curve.list_canonical_points();
        let mut c = CostCounter::default();

        for d in [3usize, 4, 5, 6, 8, 12] {
            // Distinct points, r = 1
            let prescribed: Vec<(Point, usize)> =
                canon.iter().take(d - 1).map(|&p| (p, 1)).collect();
            let ker = rr_kernel(&curve, d, &prescribed, &[], &mut c);
            assert!(!ker.is_empty());
            let ext = extract_residual_divisor(&curve, &ker[0], &prescribed, &mut rng, &mut c);
            assert!(ext.rem_is_zero);
            assert!(ext.splits_completely);
            assert!(ext.all_f_zero);
            assert!(ext.abel_jacobi_ok);

            // Osculating tangency ord_P(f) >= min(3, d - 1)
            let m_ord = 3usize.min(d - 1);
            let mut osc_pres = vec![(canon[0], m_ord)];
            for &pt in canon.iter().skip(1).take(d - 1 - m_ord) {
                osc_pres.push((pt, 1));
            }
            let ker_osc = rr_kernel(&curve, d, &osc_pres, &[], &mut c);
            assert!(!ker_osc.is_empty());
            if let Point::Aff(x0, y0) = canon[0] {
                let ord = vanishing_order_at(&curve, &ker_osc[0], x0, y0, m_ord + 1, &mut c);
                assert!(ord >= m_ord, "expected ord >= {m_ord}, got {ord}");
            }
            let ext_osc =
                extract_residual_divisor(&curve, &ker_osc[0], &osc_pres, &mut rng, &mut c);
            assert!(ext_osc.rem_is_zero && ext_osc.splits_completely && ext_osc.abel_jacobi_ok);

            // Multi-residual r = 2 for d >= 4
            if d >= 4 {
                let pres2: Vec<(Point, usize)> =
                    canon.iter().take(d - 2).map(|&p| (p, 1)).collect();
                let ker2 = rr_kernel(&curve, d, &pres2, &[], &mut c);
                assert!(ker2.len() >= 2);
                let mut found_split = false;
                for lam in 1..40u64 {
                    let f_lam = combine_funcs(d, &ker2[..2], &[1, lam], curve.f, &mut c);
                    let ext2 =
                        extract_residual_divisor(&curve, &f_lam, &pres2, &mut rng, &mut c);
                    assert!(ext2.rem_is_zero);
                    if ext2.splits_completely {
                        assert!(ext2.all_f_zero && ext2.abel_jacobi_ok);
                        found_split = true;
                        break;
                    }
                }
                assert!(found_split);
            }
        }
    }

    #[test]
    fn test_planted_subgroup_and_conic_controls() {
        let mut rng = Rng::new(777);
        let (curve, sub_pts, _) = generate_planted_subgroup_curve(12, &mut rng);
        let mut c = CostCounter::default();
        let pres: Vec<(Point, usize)> = sub_pts.iter().take(5).map(|&p| (p, 1)).collect();
        let ker = rr_kernel(&curve, 6, &pres, &[], &mut c);
        let ext = extract_residual_divisor(&curve, &ker[0], &pres, &mut rng, &mut c);
        assert!(ext.splits_completely && ext.abel_jacobi_ok);
        assert!(ext.residual_points.is_empty() || sub_pts.contains(&ext.residual_points[0]));

        let (conic, c_pts, _) = generate_planted_conic_subgroup(12, &mut rng);
        let q_res = conic_rr_split_r1(&conic, 6, &c_pts[..5], &mut c).expect("conic split");
        assert!(conic.is_on(q_res));
        assert!(q_res == (1, 0) || c_pts.contains(&q_res));
    }

    #[test]
    fn test_live_e2e_ecdlp_solvers() {
        let mut rng = Rng::new(9999);
        let curve = generate_prime_order_curve(10, &mut rng);
        let k_true = 317 % (curve.order - 2) + 2;
        let q = curve.scalar_mul_raw(k_true, curve.gen);

        let r3 = solve_ecdlp_rr_r1(&curve, q, 3, 56, &mut rng);
        assert!(r3.verified && r3.k_rec == k_true);

        let r6 = solve_ecdlp_rr_r1(&curve, q, 6, 56, &mut rng);
        assert!(r6.verified && r6.k_rec == k_true);
        assert!(r6.ops30_total > r3.ops30_total);

        let r6_2 = solve_ecdlp_rr_r2_pencil(&curve, q, 6, 48, &mut rng);
        assert!(r6_2.verified && r6_2.k_rec == k_true);

        let rho = solve_ecdlp_pollard_rho_w16(&curve, q, 16, &mut rng);
        assert!(rho.verified && rho.k_rec == k_true);
    }
}
