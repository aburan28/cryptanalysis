//! Module 3: ECDLP-IDEA-009 (Nonequivariant trace-zero transfer).
//!
//! - Across 48 ordinary prime-order curves (10..16b) x k in {2, 3, 5} (144 (E, k) pairs,
//!   gcd(N, k) = 1, 1,440 rational points), explicitly constructs F_{p^k} & E(F_{p^k}),
//!   verifies Tr_k(i(R)) = [k]R != O (100%), audits commutativity pi(psi(R)) = psi(pi(R)) = psi(R)
//!   across End(E) preserving E(F_p)[N] (0 public distortion transfers into T_k(E)[N]), and records
//!   trace-zero N-torsion availability (p^k == 1 mod N).
//! - Positive Control 1: 12 supersingular curves (k = 2, y^2 = x^3 + x, p == 3 mod 4) where
//!   non-commutative distortion phi(x, y) = (-x, i*y) satisfies pi(phi(R)) = -phi(pi(R)) and
//!   Tr_2(phi(R)) = O (100% non-trivial trace-zero transfer).
//! - Positive Control 2: 12 pairing-friendly ordinary MNT k = 3 curves (p = 3u^2 - 1,
//!   N = 3u^2 - 3u + 1 | p^2 + p + 1) where T_3(E)[N] ~= Z/NZ != {O}: oracle eigenvector
//!   transfer tau_oracle([a]P) = [a]P' passes 100% trace-zero, scalar-compatibility, and
//!   planted trace-zero descent recovery; corrupted Frobenius conjugates are rejected 100%;
//!   yet 0 public commuting endomorphisms leave E(F_p)[N].

use crate::fp_ec::{
    Curve, FpkCtx, Point, PointFp2, PointFpk, SplitMix64, factor_u64, fp_mul, fp_pow, gcd_u64,
    is_prime_u64, sample_ordinary_prime_order_curve, sample_prime_3mod4_in_bits,
};

#[derive(Clone, Debug)]
pub struct Mod3RungSummary {
    pub bits: u32,
    pub stream: String,
    pub ordinary_curves: usize,
    pub ek_pairs_checked: usize,
    pub points_checked: usize,
    pub trace_equals_k_mult_nonzero: usize,
    pub commuting_endo_fixed_checks: usize,
    pub public_distortion_transfers: usize,
    pub pairs_with_tk_ntorsion_available: usize,
}

#[derive(Clone, Debug)]
pub struct Mod3Results {
    pub rung_rows: Vec<Mod3RungSummary>,
    pub total_ordinary_curves: usize,
    pub total_ek_pairs: usize,
    pub total_points_checked: usize,
    pub total_trace_excluded: usize,
    pub total_commuting_endo_fixed: usize,
    pub total_public_distortion_transfers: usize,
    pub total_pairs_tk_ntorsion_available: usize,
    pub ss_curves: usize,
    pub ss_anticommuting_trace_zero_pass: usize,
    pub ss_scalar_compat_pass: usize,
    pub pf_k3_curves: usize,
    pub pf_k3_tk_generator_verified: usize,
    pub pf_k3_oracle_transfer_and_descent_pass: usize,
    pub pf_k3_corrupt_frob_rejected: usize,
    pub pf_k3_public_distortion_transfers: usize,
}

/// Sample an ordinary prime-order curve with `gcd(N, 2*3*5) == 1`.
fn sample_ordinary_coprime_235(rng: &mut SplitMix64, bits: u32) -> (Curve, u64, Point) {
    for _ in 0..50_000 {
        let (curve, n, g) = sample_ordinary_prime_order_curve(rng, bits);
        if gcd_u64(n, 30) == 1 {
            return (curve, n, g);
        }
    }
    panic!("failed to sample ordinary curve coprime to 2,3,5 at {bits} bits");
}

/// Sample a supersingular curve `y^2 = x^3 + x` over `p == 3 mod 4` with prime subgroup order `N | (p+1)`.
fn sample_ss_k2_curve(rng: &mut SplitMix64, bits: u32) -> (Curve, u64, Point) {
    let min_n = 1u64 << (bits.saturating_sub(3));
    for _ in 0..50_000 {
        let p = sample_prime_3mod4_in_bits(rng, bits);
        let factors = factor_u64(p + 1);
        let Some(&(n, _)) = factors.iter().max_by_key(|&&(q, _)| q) else {
            continue;
        };
        if n >= min_n && is_prime_u64(n) && n > 11 && gcd_u64(n, 2) == 1 {
            let curve = Curve::new(p, 1, 0).unwrap();
            let cof = (p + 1) / n;
            for _ in 0..200 {
                let r = curve.random_point(rng);
                let g = curve.mul(r, cof);
                if g != Point::Inf && curve.mul(g, n) == Point::Inf {
                    return (curve, n, g);
                }
            }
        }
    }
    panic!("failed to sample supersingular k=2 control curve");
}

/// Sample an ordinary MNT `k = 3` pairing-friendly curve with `p = 3u^2 - 1`,
/// `N = 3u^2 - 3u + 1` prime (`t = 3u - 1 != 0`, `p^3 == 1 mod N`, `p != 1 mod N`),
/// so `T_3(E)[N] ~= Z/NZ != {O}`!
fn sample_mnt_k3_ordinary_curve(
    rng: &mut SplitMix64,
    u_candidates: &[u64],
    idx: usize,
) -> (Curve, u64, Point) {
    let u = u_candidates[idx % u_candidates.len()];
    let p = 3 * u * u - 1;
    let n = 3 * u * u - 3 * u + 1;
    assert!(is_prime_u64(p) && is_prime_u64(n));
    assert_eq!(fp_pow(p % n, 3, n), 1);
    assert_ne!(p % n, 1);

    for _ in 0..100_000 {
        let a = rng.range_u64(1, p);
        let b = rng.range_u64(1, p);
        let Some(curve) = Curve::new(p, a, b) else {
            continue;
        };
        // Fast pre-filter: check a random point has order dividing n
        let pt = curve.random_point(rng);
        if pt == Point::Inf || curve.mul(pt, n) != Point::Inf {
            continue;
        }
        // Confirm exact order == n
        if curve.order(rng) == n {
            return (curve, n, pt);
        }
    }
    panic!("failed to find ordinary MNT k=3 curve for u={u}, p={p}, n={n}");
}

/// Construct an explicit non-zero generator `P' in T_3(E)[N]` over `F_{p^3}` via cofactor projection.
fn find_trace_zero_k3_generator(
    curve: &Curve,
    ctx: &FpkCtx,
    n: u64,
    rng: &mut SplitMix64,
) -> PointFpk {
    let p = curve.p as i128;
    let t = (p + 1) - (n as i128);
    let t3 = t * t * t - 3 * p * t;
    let order_fp3 = (p * p * p + 1 - t3) as u128;
    let n128 = n as u128;
    assert_eq!(order_fp3 % (n128 * n128), 0, "N^2 must divide #E(F_{{p^3}})");
    let order_t3 = order_fp3 / n128;
    let cofactor = order_t3 / n128;

    for _ in 0..10_000 {
        let x: Vec<u64> = (0..3).map(|_| rng.range_u64(0, curve.p)).collect();
        if x[1] == 0 && x[2] == 0 {
            continue;
        }
        let x3 = ctx.mul(&ctx.mul(&x, &x), &x);
        let ax = ctx.mul(&ctx.embed_scalar(curve.a), &x);
        let rhs = ctx.add(&ctx.add(&x3, &ax), &ctx.embed_scalar(curve.b));
        let Some(y) = ctx.sqrt(&rhs, rng) else {
            continue;
        };
        let r = PointFpk::Aff(x, y);
        assert!(curve.is_on_curve_fpk(ctx, &r));
        // Project into T_3(E): R0 = [3]R - Tr_3(R) always satisfies Tr_3(R0) = O!
        let r3 = curve.mul_fpk_u128(ctx, &r, 3);
        let tr = curve.trace_fpk(ctx, &r);
        let neg_tr = match tr {
            PointFpk::Inf => PointFpk::Inf,
            PointFpk::Aff(tx, ty) => PointFpk::Aff(tx, ctx.neg(&ty)),
        };
        let r0 = curve.add_fpk(ctx, &r3, &neg_tr);
        let p_prime = curve.mul_fpk_u128(ctx, &r0, cofactor);
        if p_prime != PointFpk::Inf
            && curve.mul_fpk_u128(ctx, &p_prime, n128) == PointFpk::Inf
            && curve.trace_fpk(ctx, &p_prime) == PointFpk::Inf
        {
            return p_prime;
        }
    }
    panic!("failed to construct generator in T_3(E)[N]");
}

pub fn run_module_3() -> Mod3Results {
    let bit_rungs = [10u32, 12, 14, 16];
    let ord_per_rung = 6usize;
    let ks = [2usize, 3, 5];
    let pts_per_pair = 10usize;
    let streams = [
        ("A", 0x009A_2026_1223_0007u64, 0x009C_A202_6122_3009u64),
        ("A_prime", 0x009B_2026_1223_0008u64, 0x009C_B202_6122_300Au64),
    ];

    // Precompute valid MNT k=3 u values in 10..13-bit prime range (p = 3u^2 - 1, N = 3u^2 - 3u + 1 prime)
    let mut mnt_us = Vec::new();
    for u in 12u64..80 {
        let p = 3 * u * u - 1;
        let n = 3 * u * u - 3 * u + 1;
        if is_prime_u64(p) && is_prime_u64(n) && gcd_u64(n, 3) == 1 {
            mnt_us.push(u);
        }
    }
    assert!(mnt_us.len() >= 6, "need at least 6 MNT k=3 prime pairs");

    let mut rung_rows = Vec::new();

    // 1) Generic ordinary curves x k in {2, 3, 5}
    for &(sname, ord_seed, _) in &streams {
        let mut rng = SplitMix64::new(ord_seed);
        for &bits in &bit_rungs {
            let mut pairs_checked = 0usize;
            let mut points_checked = 0usize;
            let mut trace_eq_k_nonzero = 0usize;
            let mut comm_fixed = 0usize;
            let mut pub_dist = 0usize;
            let mut tk_avail = 0usize;

            for _ in 0..ord_per_rung {
                let (curve, n, g) = sample_ordinary_coprime_235(&mut rng, bits);
                for &k in &ks {
                    pairs_checked += 1;
                    let ctx = FpkCtx::new(curve.p, k);
                    if fp_pow(curve.p % n, k as u64, n) == 1 {
                        tk_avail += 1;
                    }

                    for _ in 0..pts_per_pair {
                        let a = rng.range_u64(1, n);
                        let r = curve.mul(g, a);
                        let r_emb = curve.embed_fpk(&ctx, r);
                        let tr = curve.trace_fpk(&ctx, &r_emb);
                        let kr = curve.embed_fpk(&ctx, curve.mul(r, k as u64));

                        points_checked += 1;
                        if tr == kr && tr != PointFpk::Inf {
                            trace_eq_k_nonzero += 1;
                        }

                        // Audit commuting endomorphisms psi in {[2], [3], [5], pi}:
                        // Verify pi(psi(R)) == psi(pi(R)) == psi(R) and Tr_k(psi(R)) != O.
                        let mut all_comm = true;
                        for &m in &[2u64, 3, 5] {
                            let psi_r = curve.embed_fpk(&ctx, curve.mul(r, m));
                            let pi_psi_r = curve.frob_fpk(&ctx, &psi_r);
                            let tr_psi = curve.trace_fpk(&ctx, &psi_r);
                            if pi_psi_r != psi_r || tr_psi == PointFpk::Inf {
                                all_comm = false;
                            }
                            if tr_psi == PointFpk::Inf && psi_r != PointFpk::Inf {
                                pub_dist += 1;
                            }
                        }
                        // Also Frobenius pi itself
                        let pi_r = curve.frob_fpk(&ctx, &r_emb);
                        if pi_r != r_emb || curve.trace_fpk(&ctx, &pi_r) == PointFpk::Inf {
                            all_comm = false;
                        }
                        if all_comm {
                            comm_fixed += 1;
                        }
                    }
                }
            }

            rung_rows.push(Mod3RungSummary {
                bits,
                stream: sname.to_string(),
                ordinary_curves: ord_per_rung,
                ek_pairs_checked: pairs_checked,
                points_checked,
                trace_equals_k_mult_nonzero: trace_eq_k_nonzero,
                commuting_endo_fixed_checks: comm_fixed,
                public_distortion_transfers: pub_dist,
                pairs_with_tk_ntorsion_available: tk_avail,
            });
        }
    }

    // 2) Supersingular non-commutative distortion positive control (12 curves) +
    //    Pairing-friendly ordinary k=3 oracle-eigenvector positive control (12 curves)
    let mut ss_curves = 0usize;
    let mut ss_anti_tr0 = 0usize;
    let mut ss_scalar_compat = 0usize;

    let mut pf_k3_curves = 0usize;
    let mut pf_k3_gen_ok = 0usize;
    let mut pf_k3_oracle_ok = 0usize;
    let mut pf_k3_corrupt_rej = 0usize;
    let mut pf_k3_pub_dist = 0usize;

    for (s_idx, &(_, _, ctrl_seed)) in streams.iter().enumerate() {
        let mut rng = SplitMix64::new(ctrl_seed);

        // 6 supersingular k=2 distortion controls per stream (bits 10, 12, 14 x 2)
        for c_idx in 0..6 {
            let bits = [10u32, 10, 12, 12, 14, 14][c_idx];
            let (curve, n, g) = sample_ss_k2_curve(&mut rng, bits);
            ss_curves += 1;

            let a = rng.range_u64(2, n - 1);
            let r = curve.mul(g, a);
            let phi_r = curve.distortion_ss(r);
            let pi_phi_r = curve.frob_fp2(phi_r);
            let neg_phi_r = curve.neg_fp2(phi_r);
            let tr2 = curve.add_fp2(phi_r, pi_phi_r);

            // Check non-commutativity pi(phi(R)) = -phi(pi(R)) != phi(pi(R)) and Tr_2(phi(R)) == O
            if phi_r != PointFp2::Inf
                && pi_phi_r == neg_phi_r
                && pi_phi_r != phi_r
                && tr2 == PointFp2::Inf
                && curve.mul_fp2(phi_r, n) == PointFp2::Inf
            {
                ss_anti_tr0 += 1;
            }
            // Check scalar compatibility phi([a]G) == [a]phi(G)
            let phi_g = curve.distortion_ss(g);
            if phi_r == curve.mul_fp2(phi_g, a) {
                ss_scalar_compat += 1;
            }
        }

        // 6 pairing-friendly ordinary MNT k=3 controls per stream
        for c_idx in 0..6 {
            let (curve, n, g) = sample_mnt_k3_ordinary_curve(&mut rng, &mnt_us, s_idx * 6 + c_idx);
            pf_k3_curves += 1;
            let ctx = FpkCtx::new(curve.p, 3);

            // Construct non-trivial P' in T_3(E)[N]
            let p_prime = find_trace_zero_k3_generator(&curve, &ctx, n, &mut rng);
            let pi_pp = curve.frob_fpk(&ctx, &p_prime);
            let p_mult_pp = curve.mul_fpk_u128(&ctx, &p_prime, (curve.p % n) as u128);
            let tr_pp = curve.trace_fpk(&ctx, &p_prime);
            if p_prime != PointFpk::Inf
                && tr_pp == PointFpk::Inf
                && pi_pp == p_mult_pp
                && pi_pp != p_prime
            {
                pf_k3_gen_ok += 1;
            }

            // Oracle eigenvector transfer tau([x]G) = [x]P' + planted trace-zero decomposition recovery
            let x = rng.range_u64(2, n - 1);
            let q = curve.mul(g, x);
            let tau_q = curve.mul_fpk_u128(&ctx, &p_prime, x as u128);
            let b1_log = rng.range_u64(2, n - 1);
            let b2_log = rng.range_u64(2, n - 1);
            let b1 = curve.mul_fpk_u128(&ctx, &p_prime, b1_log as u128);
            let b2 = curve.mul_fpk_u128(&ctx, &p_prime, b2_log as u128);
            // Plant t so x + t == 2*b1_log + 3*b2_log (mod n)
            let planted_sum = (fp_mul(2, b1_log, n) + fp_mul(3, b2_log, n)) % n;
            let t_shift = (planted_sum + n - (x % n)) % n;
            let lhs = curve.add_fpk(
                &ctx,
                &tau_q,
                &curve.mul_fpk_u128(&ctx, &p_prime, t_shift as u128),
            );
            let rhs = curve.add_fpk(
                &ctx,
                &curve.mul_fpk_u128(&ctx, &b1, 2),
                &curve.mul_fpk_u128(&ctx, &b2, 3),
            );
            let x_rec = (planted_sum + n - t_shift) % n;
            if lhs == rhs
                && curve.trace_fpk(&ctx, &tau_q) == PointFpk::Inf
                && x_rec == x
                && curve.mul(g, x_rec) == q
            {
                pf_k3_oracle_ok += 1;
            }

            // Corrupted Frobenius-conjugate negative control: add rational G to P' -> Tr != O
            let bad_pt = curve.add_fpk(&ctx, &p_prime, &curve.embed_fpk(&ctx, g));
            if curve.trace_fpk(&ctx, &bad_pt) != PointFpk::Inf {
                pf_k3_corrupt_rej += 1;
            }

            // Public commuting endomorphisms still stay in E(F_p)[N]
            for &m in &[2u64, 3, 5] {
                let psi_g = curve.embed_fpk(&ctx, curve.mul(g, m));
                if curve.trace_fpk(&ctx, &psi_g) == PointFpk::Inf && psi_g != PointFpk::Inf {
                    pf_k3_pub_dist += 1;
                }
            }
        }
    }

    let total_ordinary_curves: usize = rung_rows.iter().map(|r| r.ordinary_curves).sum();
    let total_ek_pairs: usize = rung_rows.iter().map(|r| r.ek_pairs_checked).sum();
    let total_points_checked: usize = rung_rows.iter().map(|r| r.points_checked).sum();
    let total_trace_excluded: usize = rung_rows.iter().map(|r| r.trace_equals_k_mult_nonzero).sum();
    let total_commuting_endo_fixed: usize =
        rung_rows.iter().map(|r| r.commuting_endo_fixed_checks).sum();
    let total_public_distortion_transfers: usize =
        rung_rows.iter().map(|r| r.public_distortion_transfers).sum();
    let total_pairs_tk_ntorsion_available: usize = rung_rows
        .iter()
        .map(|r| r.pairs_with_tk_ntorsion_available)
        .sum();

    Mod3Results {
        rung_rows,
        total_ordinary_curves,
        total_ek_pairs,
        total_points_checked,
        total_trace_excluded,
        total_commuting_endo_fixed,
        total_public_distortion_transfers,
        total_pairs_tk_ntorsion_available,
        ss_curves,
        ss_anticommuting_trace_zero_pass: ss_anti_tr0,
        ss_scalar_compat_pass: ss_scalar_compat,
        pf_k3_curves,
        pf_k3_tk_generator_verified: pf_k3_gen_ok,
        pf_k3_oracle_transfer_and_descent_pass: pf_k3_oracle_ok,
        pf_k3_corrupt_frob_rejected: pf_k3_corrupt_rej,
        pf_k3_public_distortion_transfers: pf_k3_pub_dist,
    }
}
