#![forbid(unsafe_code)]

pub mod ec;
pub mod field;
pub mod fp_mul;
pub mod stats;
pub mod wiedemann;

use crate::field::{add_mod, mul_mod, sub_mod, SplitMix64};
use crate::wiedemann::RelRow;

/// Generate a deterministic weight-`arity` relation stream over F_n with planted discrete logs
/// `z_0..z_{|B|-1}` and target `k` such that every row satisfies:
///   c_G * 1 - c_Q * k + sum_{j=1}^arity e_j * z_{i_j} == 0 (mod n).
pub fn generate_planted_stream(
    num_fb: usize,
    arity: usize,
    stream_len: usize,
    n: u64,
    seed: u64,
) -> (Vec<RelRow>, Vec<u64>, u64) {
    let mut rng = SplitMix64::new(seed);
    let z: Vec<u64> = (0..num_fb).map(|_| rng.next_mod(n)).collect();
    let true_k = rng.next_nonzero_mod(n);

    let mut rows = Vec::with_capacity(stream_len);
    let mut chosen = Vec::with_capacity(arity);
    for _ in 0..stream_len {
        chosen.clear();
        while chosen.len() < arity {
            let c = rng.next_usize(num_fb);
            if !chosen.contains(&c) {
                chosen.push(c);
            }
        }
        chosen.sort_unstable();
        let mut fb = Vec::with_capacity(arity);
        let mut fb_dot = 0u64;
        for &c in &chosen {
            let e = if (rng.next_u64() & 1) == 0 { 1 } else { n - 1 };
            fb.push((c, e));
            fb_dot = add_mod(fb_dot, mul_mod(e, z[c], n), n);
        }
        let cq = rng.next_nonzero_mod(n);
        let cq_k = mul_mod(cq, true_k, n);
        let cg = sub_mod(cq_k, fb_dot, n);
        rows.push(RelRow { fb, cg, cq });
    }
    (rows, z, true_k)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{
        build_ec_factor_base, generate_prime_order_curves, run_ec_paired_ic, solve_ec_pollard_rho,
        EcPairTable,
    };
    use crate::field::{inv_mod, is_prime_u64, mul_m31, pow_mod, sqrt_mod_prime, M31};
    use crate::fp_mul::{generate_safe_primes, run_fp_mul_paired_ic, solve_fp_mul_pollard_rho};
    use crate::wiedemann::{
        berlekamp_massey, build_submatrix, extract_minimal_solvable_component, peel_twocore,
        recover_k_from_right_kernel, solve_full_saturation_streaming,
        solve_left_colg_pivot_wiedemann, solve_twocore_streaming, verify_right_kernel,
        wiedemann_right_kernel,
    };

    #[test]
    fn test_m31_fast_mul_and_inv() {
        let mut rng = SplitMix64::new(42);
        for _ in 0..5000 {
            let a = rng.next_mod(M31);
            let b = rng.next_mod(M31);
            let fast = mul_m31(a, b);
            let exact = (((a as u128) * (b as u128)) % (M31 as u128)) as u64;
            assert_eq!(fast, exact);
            if a != 0 {
                let inv = inv_mod(a, M31).unwrap();
                assert_eq!(mul_m31(a, inv), 1);
            }
        }
    }

    #[test]
    fn test_primality_and_sqrt() {
        assert!(is_prime_u64(M31));
        assert!(is_prime_u64(1_000_000_007));
        assert!(!is_prime_u64(561)); // Carmichael number
        assert!(!is_prime_u64(341_550_071_728_321));
        for &p in &[17u64, 97, 1009, 65537, M31] {
            for x in [2u64, 5, 13, 12345 % p] {
                let sq = mul_mod(x, x, p);
                let r = sqrt_mod_prime(sq, p).unwrap();
                assert_eq!(mul_mod(r, r, p), sq);
            }
        }
    }

    #[test]
    fn test_berlekamp_massey_linear_recurrence() {
        // Recurrence s_t = 3*s_{t-1} + 5*s_{t-2} (mod M31) => C(X) = 1 - 3X - 5X^2.
        let mut seq = vec![1u64, 2u64];
        for t in 2..20 {
            let v = add_mod(
                mul_mod(3, seq[t - 1], M31),
                mul_mod(5, seq[t - 2], M31),
                M31,
            );
            seq.push(v);
        }
        let mut ops = 0u64;
        let c = berlekamp_massey(&seq, M31, &mut ops);
        assert_eq!(c.len(), 3);
        assert_eq!(c[0], 1);
        assert_eq!(c[1], M31 - 3);
        assert_eq!(c[2], M31 - 5);
    }

    #[test]
    fn test_twocore_and_full_sat_m2_paired() {
        let num_fb = 128;
        let (stream, _z, true_k) = generate_planted_stream(num_fb, 2, num_fb * 10, M31, 9001);
        let tw = solve_twocore_streaming(&stream, num_fb, 2, M31, true_k, 101, true).unwrap();
        let fs = solve_full_saturation_streaming(&stream, num_fb, M31, true_k, 202).unwrap();
        assert!(tw.kernel_verified && tw.dlog_verified && tw.left_pivot_verified);
        assert!(fs.kernel_verified && fs.dlog_verified);
        assert_eq!(tw.recovered_k, true_k);
        assert_eq!(fs.recovered_k, true_k);
        assert!(tw.stop_relations < fs.stop_relations);
        assert!(tw.active_fb_cols < fs.active_fb_cols);
    }

    #[test]
    fn test_twocore_and_full_sat_m3_paired() {
        let num_fb = 128;
        let (stream, _z, true_k) = generate_planted_stream(num_fb, 3, num_fb * 8, M31, 9002);
        let tw = solve_twocore_streaming(&stream, num_fb, 3, M31, true_k, 303, true).unwrap();
        let fs = solve_full_saturation_streaming(&stream, num_fb, M31, true_k, 404).unwrap();
        assert!(tw.kernel_verified && tw.dlog_verified && tw.left_pivot_verified);
        assert!(fs.kernel_verified && fs.dlog_verified);
        assert_eq!(tw.recovered_k, true_k);
        assert_eq!(fs.recovered_k, true_k);
        assert!(tw.stop_relations < fs.stop_relations);
    }

    #[test]
    fn test_peeling_preserves_colg_pivot_exactness() {
        let num_fb = 64;
        let (stream, _z, true_k) = generate_planted_stream(num_fb, 3, num_fb * 2, M31, 7777);
        let peel = peel_twocore(&stream, num_fb);
        let (core_cols, core_rows) =
            extract_minimal_solvable_component(&stream, &peel, num_fb, false).unwrap();
        let (sub_rows, col_g, col_q, dim) =
            build_submatrix(&stream, &core_rows, &core_cols, num_fb);
        let w = wiedemann_right_kernel(&sub_rows, dim, M31, 8888).unwrap();
        assert!(verify_right_kernel(&sub_rows, &w.kernel_vec, M31));
        assert_eq!(
            recover_k_from_right_kernel(&w.kernel_vec, col_g, col_q, M31).unwrap(),
            true_k
        );
        let (lk, _, _, _) =
            solve_left_colg_pivot_wiedemann(&stream, &core_rows, &core_cols, num_fb, M31, 9999)
                .unwrap();
        assert_eq!(lk, true_k);
    }

    #[test]
    fn test_ec_curve_generation_ic_and_rho() {
        let curves = generate_prime_order_curves(14, 1, 123456);
        let c = curves[0];
        assert!(is_prime_u64(c.p));
        assert!(is_prime_u64(c.order));
        assert_ne!(c.p, c.order);
        assert_ne!(c.a, 0);
        assert_ne!(c.b, 0);
        assert!(c.is_on_curve(c.gen));
        let k = 4321 % (c.order - 1) + 1;
        let q_pt = c.scalar_mul(c.gen, k);

        let fb = build_ec_factor_base(&c, 24);
        let table = EcPairTable::build(&c, fb);
        let p2 = run_ec_paired_ic(&c, &table, q_pt, k, 2, 1111).unwrap();
        assert!(p2.twocore.verified_on_curve && p2.full_sat.verified_on_curve);
        assert_eq!(p2.twocore.recovered_k, k);
        assert_eq!(p2.full_sat.recovered_k, k);

        let p3 = run_ec_paired_ic(&c, &table, q_pt, k, 3, 2222).unwrap();
        assert!(p3.twocore.verified_on_curve && p3.full_sat.verified_on_curve);
        assert_eq!(p3.twocore.recovered_k, k);

        let rho = solve_ec_pollard_rho(&c, q_pt, 16, 3333).unwrap();
        assert!(rho.verified_on_curve);
        assert_eq!(rho.recovered_k, k);
    }

    #[test]
    fn test_fp_mul_safe_prime_ic_and_rho() {
        let grps = generate_safe_primes(24, 1, 55555);
        let g = grps[0];
        assert_eq!(g.p, 2 * g.q + 1);
        assert!(is_prime_u64(g.p) && is_prime_u64(g.q));
        assert_eq!(pow_mod(g.g, g.q, g.p), 1);

        let k = 123456 % (g.q - 1) + 1;
        let h = pow_mod(g.g, k, g.p);
        let res = run_fp_mul_paired_ic(&g, 40, h, k, 6666).unwrap();
        assert!(res.twocore.verified && res.full_sat.verified);
        assert_eq!(res.twocore.recovered_k, k);
        assert_eq!(res.full_sat.recovered_k, k);

        let rho = solve_fp_mul_pollard_rho(&g, h, 16, 7777).unwrap();
        assert!(rho.verified && rho.recovered_k == k);
    }
}
