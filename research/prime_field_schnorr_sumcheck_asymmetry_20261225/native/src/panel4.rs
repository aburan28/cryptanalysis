//! Panel 4 — End-to-End Live ECDLP Benchmarks across 28 cold prime-order E(F_p) curves (12b..18b):
//! 1. hnp_biased_nonce_lll_control (leaky-nonce positive control, OLS < 0.20)
//! 2. pollard_rho_w16_neg (cold W=16 <-1>-rho incumbent, OLS ~ 0.50)
//! 3. schnorr_sim_collision_rho (cold simulated Schnorr commitment collision rho, OLS ~ 0.50, >1.0x overhead)
//! 4. bulletproof_folded_rho (cold 4-round Bulletproofs random-challenge folded rho, OLS ~ 0.50, >1.0x overhead)

use crate::ec::{add_mod, inv_mod, mul_mod, sub_mod, Curve, OpCounter, Point};
use crate::lll::{solve_biased_schnorr_hnp, HnpSignature};
use crate::prng::SplitMix64;
use crate::stats::{ols_log_log_bootstrap, OlsFit};
use std::time::Instant;

const MAX_RHO_RESTARTS: u64 = 128;

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub recovered_k: u64,
    pub steps: u64,
    pub fmul_eq: u64,
    pub restarts: u64,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

#[inline]
fn canonical_neg_flag(curve: &Curve, pt: Point, a: u64, b: u64) -> (WalkState, bool) {
    match pt {
        Point::Inf => (WalkState { pt: Point::Inf, a, b }, false),
        Point::Aff(x, y) => {
            if y > curve.p - y {
                let na = if a == 0 { 0 } else { curve.n - a };
                let nb = if b == 0 { 0 } else { curve.n - b };
                (
                    WalkState {
                        pt: Point::Aff(x, curve.p - y),
                        a: na,
                        b: nb,
                    },
                    true,
                )
            } else {
                (WalkState { pt, a, b }, false)
            }
        }
    }
}

#[inline]
fn canonical_neg(curve: &Curve, pt: Point, a: u64, b: u64) -> WalkState {
    canonical_neg_flag(curve, pt, a, b).0
}

#[inline]
fn partition_idx(pt: Point, salt: u64) -> usize {
    let x = match pt {
        Point::Inf => 0u64,
        Point::Aff(x, _) => x,
    };
    let h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ salt;
    ((h >> 60) as usize) & 15
}

/// Build a W = 16 Teske-style doubling-chain table in O(1) EC ops (~24 ops, no full scalar mults)
/// with exponentially growing `(a_j, b_j)` coefficients to eliminate short additive relations.
fn build_w16_table(
    curve: &Curve,
    q_pub: Point,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
) -> (Vec<Point>, Vec<u64>, Vec<u64>) {
    let mut pts = Vec::with_capacity(16);
    let mut aa = Vec::with_capacity(16);
    let mut bb = Vec::with_capacity(16);

    let mut cur_p = curve.add_counted(curve.g, q_pub, ops);
    let mut cur_a = 1u64;
    let mut cur_b = 1u64;

    // 4 quick warmup doublings with random G/Q injection so even T[0] has non-trivial coefficients
    for _ in 0..4 {
        cur_p = curve.add_counted(cur_p, cur_p, ops);
        cur_a = add_mod(cur_a, cur_a, curve.n);
        cur_b = add_mod(cur_b, cur_b, curve.n);
        let bits = rng.next_u64() & 3;
        if bits & 1 != 0 {
            cur_p = curve.add_counted(cur_p, curve.g, ops);
            cur_a = add_mod(cur_a, 1, curve.n);
        }
        if bits & 2 != 0 {
            cur_p = curve.add_counted(cur_p, q_pub, ops);
            cur_b = add_mod(cur_b, 1, curve.n);
        }
    }

    for _ in 0..16 {
        cur_p = curve.add_counted(cur_p, cur_p, ops);
        cur_a = add_mod(cur_a, cur_a, curve.n);
        cur_b = add_mod(cur_b, cur_b, curve.n);
        let bits = rng.next_u64() & 3;
        if bits & 1 != 0 {
            cur_p = curve.add_counted(cur_p, curve.g, ops);
            cur_a = add_mod(cur_a, 1, curve.n);
        }
        if bits & 2 != 0 {
            cur_p = curve.add_counted(cur_p, q_pub, ops);
            cur_b = add_mod(cur_b, 1, curve.n);
        }
        pts.push(cur_p);
        aa.push(cur_a);
        bb.push(cur_b);
    }
    (pts, aa, bb)
}

fn random_start_from_table(
    curve: &Curve,
    t_pts: &[Point],
    t_a: &[u64],
    t_b: &[u64],
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
) -> WalkState {
    let mut pt = Point::Inf;
    let mut a = 0u64;
    let mut b = 0u64;
    for _ in 0..3 {
        let j = rng.gen_range(t_pts.len() as u64) as usize;
        pt = curve.add_counted(pt, t_pts[j], ops);
        a = add_mod(a, t_a[j], curve.n);
        b = add_mod(b, t_b[j], curve.n);
    }
    canonical_neg(curve, pt, a, b)
}

#[inline]
fn step_w16_neg(
    curve: &Curve,
    st: WalkState,
    t_pts: &[Point],
    t_a: &[u64],
    t_b: &[u64],
    salt: u64,
    ops: &mut OpCounter,
) -> WalkState {
    let idx = partition_idx(st.pt, salt);
    let np = curve.add_counted(st.pt, t_pts[idx], ops);
    let na = add_mod(st.a, t_a[idx], curve.n);
    let nb = add_mod(st.b, t_b[idx], curve.n);
    let (c1, was_neg) = canonical_neg_flag(curve, np, na, nb);
    // Exact 100% Markovian <-1>-rho 2-cycle escape (zero extra EC ops on 31/32 of steps):
    // If np was negated AND lands in the same bucket idx, then c1 + t_pts[idx] == -st.pt
    // would immediately cycle back to st.pt; escape deterministically via doubling c1.
    if was_neg && partition_idx(c1.pt, salt) == idx {
        let dp = curve.add_counted(c1.pt, c1.pt, ops);
        let da = add_mod(c1.a, c1.a, curve.n);
        let db = add_mod(c1.b, c1.b, curve.n);
        canonical_neg(curve, dp, da, db)
    } else {
        c1
    }
}

/// Cold W = 16 <-1>-Pollard rho (purely Markovian Floyd cycle detection) returning exact verified `k`.
pub fn solve_pollard_rho_w16_neg(curve: &Curve, q_pub: Point, seed: u64) -> RhoSolveResult {
    let mut rng = SplitMix64::new(seed);
    let mut ops = OpCounter::default();
    let (mut t_pts, mut t_a, mut t_b) = build_w16_table(curve, q_pub, &mut rng, &mut ops);
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    while restarts < MAX_RHO_RESTARTS {
        if restarts > 0 && restarts.is_multiple_of(4) {
            let rebuilt = build_w16_table(curve, q_pub, &mut rng, &mut ops);
            t_pts = rebuilt.0;
            t_a = rebuilt.1;
            t_b = rebuilt.2;
        }
        let salt = rng.next_u64();
        let mut tort = random_start_from_table(curve, &t_pts, &t_a, &t_b, &mut rng, &mut ops);
        let mut hare = tort;
        let max_iter = 16 * ((curve.n as f64).sqrt().ceil() as u64) + 128;

        for _ in 0..max_iter {
            tort = step_w16_neg(curve, tort, &t_pts, &t_a, &t_b, salt, &mut ops);
            hare = step_w16_neg(curve, hare, &t_pts, &t_a, &t_b, salt, &mut ops);
            hare = step_w16_neg(curve, hare, &t_pts, &t_a, &t_b, salt, &mut ops);
            total_steps += 3;

            if tort.pt == hare.pt {
                let db = sub_mod(hare.b, tort.b, curve.n);
                let da = sub_mod(tort.a, hare.a, curve.n);
                if let Some(inv_db) = inv_mod(db, curve.n) {
                    let k = mul_mod(da, inv_db, curve.n);
                    if curve.scalar_mul_counted(k, curve.g, &mut ops) == q_pub {
                        return RhoSolveResult {
                            recovered_k: k,
                            steps: total_steps,
                            fmul_eq: ops.fmul_eq(),
                            restarts,
                        };
                    }
                }
                break;
            }
        }
        restarts += 1;
    }
    panic!("pollard_rho_w16_neg exceeded MAX_RHO_RESTARTS on {}", curve.id);
}

/// Build paired W = 16 separate Schnorr transcript step tables matching the exact `(a_j, b_j)`
/// step scalars of `build_w16_table` (`s_pts[j] = [ds_j]G`, `neg_cq_pts[j] = -[dc_j]Q = [b_j]Q`
/// where `dc_j = -b_j mod n`), so `R + s_pts[j] + neg_cq_pts[j] == R + t_pts[j]` identically
/// while paying the separate simulated-Schnorr prover/verifier update cost (`2` EC adds/step).
fn build_schnorr_tables(
    curve: &Curve,
    q_pub: Point,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
) -> (Vec<Point>, Vec<Point>, Vec<u64>, Vec<u64>) {
    let mut s_pts = Vec::with_capacity(16);
    let mut neg_cq_pts = Vec::with_capacity(16);
    let mut ds_tab = Vec::with_capacity(16);
    let mut dc_tab = Vec::with_capacity(16);

    let mut cur_s_pt = curve.g;
    let mut cur_ds = 1u64;
    let mut cur_c_pt = q_pub; // represents -[-1]Q = [1]Q
    let mut cur_b = 1u64;

    for _ in 0..4 {
        cur_s_pt = curve.add_counted(cur_s_pt, cur_s_pt, ops);
        cur_ds = add_mod(cur_ds, cur_ds, curve.n);
        cur_c_pt = curve.add_counted(cur_c_pt, cur_c_pt, ops);
        cur_b = add_mod(cur_b, cur_b, curve.n);
        let bits = rng.next_u64() & 3;
        if bits & 1 != 0 {
            cur_s_pt = curve.add_counted(cur_s_pt, curve.g, ops);
            cur_ds = add_mod(cur_ds, 1, curve.n);
        }
        if bits & 2 != 0 {
            cur_c_pt = curve.add_counted(cur_c_pt, q_pub, ops);
            cur_b = add_mod(cur_b, 1, curve.n);
        }
    }

    for _ in 0..16 {
        cur_s_pt = curve.add_counted(cur_s_pt, cur_s_pt, ops);
        cur_ds = add_mod(cur_ds, cur_ds, curve.n);
        cur_c_pt = curve.add_counted(cur_c_pt, cur_c_pt, ops);
        cur_b = add_mod(cur_b, cur_b, curve.n);
        let bits = rng.next_u64() & 3;
        if bits & 1 != 0 {
            cur_s_pt = curve.add_counted(cur_s_pt, curve.g, ops);
            cur_ds = add_mod(cur_ds, 1, curve.n);
        }
        if bits & 2 != 0 {
            cur_c_pt = curve.add_counted(cur_c_pt, q_pub, ops);
            cur_b = add_mod(cur_b, 1, curve.n);
        }
        let cur_dc = if cur_b == 0 { 0 } else { curve.n - cur_b };
        s_pts.push(cur_s_pt);
        ds_tab.push(cur_ds);
        neg_cq_pts.push(cur_c_pt);
        dc_tab.push(cur_dc);
    }
    (s_pts, neg_cq_pts, ds_tab, dc_tab)
}

/// Cold Simulated-Schnorr Commitment Collision Rho:
/// Walks over valid secret-free simulated Schnorr transcripts `(R, c, s)` where `R = [s]G - [c]Q`.
/// Each step executes separate prover/verifier updates `R' = (R + [ds_j]G) - [dc_j]Q` (`2` EC adds/step)
/// and extracts `k = (s1 - s2) * (c1 - c2)^{-1} mod N` upon finding a collision `R1 == R2`.
pub fn solve_schnorr_sim_collision_rho(curve: &Curve, q_pub: Point, seed: u64) -> RhoSolveResult {
    let mut rng = SplitMix64::new(seed);
    let mut ops = OpCounter::default();
    let (mut s_pts, mut neg_cq_pts, mut ds_tab, mut dc_tab) =
        build_schnorr_tables(curve, q_pub, &mut rng, &mut ops);

    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    while restarts < MAX_RHO_RESTARTS {
        if restarts > 0 && restarts.is_multiple_of(4) {
            let rebuilt = build_schnorr_tables(curve, q_pub, &mut rng, &mut ops);
            s_pts = rebuilt.0;
            neg_cq_pts = rebuilt.1;
            ds_tab = rebuilt.2;
            dc_tab = rebuilt.3;
        }
        let salt = rng.next_u64();
        let mut r0 = Point::Inf;
        let mut s0 = 0u64;
        let mut c0 = 0u64;
        for _ in 0..3 {
            let j = rng.gen_range(16) as usize;
            let tmp = curve.add_counted(r0, s_pts[j], &mut ops);
            r0 = curve.add_counted(tmp, neg_cq_pts[j], &mut ops);
            s0 = add_mod(s0, ds_tab[j], curve.n);
            c0 = add_mod(c0, dc_tab[j], curve.n);
        }
        let mut tort = canonical_neg(curve, r0, s0, c0);
        let mut hare = tort;
        let max_iter = 16 * ((curve.n as f64).sqrt().ceil() as u64) + 128;

        for _ in 0..max_iter {
            for (iters, st_ref) in [(1usize, &mut tort), (2usize, &mut hare)] {
                for _ in 0..iters {
                    let idx = partition_idx(st_ref.pt, salt);
                    let tmp = curve.add_counted(st_ref.pt, s_pts[idx], &mut ops);
                    let nr = curve.add_counted(tmp, neg_cq_pts[idx], &mut ops);
                    let ns = add_mod(st_ref.a, ds_tab[idx], curve.n);
                    let nc = add_mod(st_ref.b, dc_tab[idx], curve.n);
                    let (c1, was_neg) = canonical_neg_flag(curve, nr, ns, nc);
                    if was_neg && partition_idx(c1.pt, salt) == idx {
                        let dp = curve.add_counted(c1.pt, c1.pt, &mut ops);
                        *st_ref = canonical_neg(
                            curve,
                            dp,
                            add_mod(c1.a, c1.a, curve.n),
                            add_mod(c1.b, c1.b, curve.n),
                        );
                    } else {
                        *st_ref = c1;
                    }
                }
            }
            total_steps += 3;

            if tort.pt == hare.pt {
                let ds = sub_mod(tort.a, hare.a, curve.n);
                let dc = sub_mod(tort.b, hare.b, curve.n);
                if let Some(inv_dc) = inv_mod(dc, curve.n) {
                    let k = mul_mod(ds, inv_dc, curve.n);
                    if curve.scalar_mul_counted(k, curve.g, &mut ops) == q_pub {
                        return RhoSolveResult {
                            recovered_k: k,
                            steps: total_steps,
                            fmul_eq: ops.fmul_eq(),
                            restarts,
                        };
                    }
                }
                break;
            }
        }
        restarts += 1;
    }
    panic!("schnorr_sim_collision_rho exceeded MAX_RHO_RESTARTS on {}", curve.id);
}

/// Apply 4-round Bulletproofs random challenge folding to `(G, Q)`:
/// `Q_0 = Q`, `Q_{j+1} = [u_j^{-1}]G + [u_j]Q_j` for `j = 0..4`,
/// returning `(Q_fold, alpha, beta, setup_ops)` where `Q_fold = [alpha]G + [beta]Q`.
pub fn bulletproof_fold_4_rounds(
    curve: &Curve,
    q_pub: Point,
    rng: &mut SplitMix64,
) -> (Point, u64, u64, OpCounter) {
    let mut ops = OpCounter::default();
    let mut q_cur = q_pub;
    let mut alpha = 0u64;
    let mut beta = 1u64;
    for _ in 0..4 {
        let u = rng.gen_nonzero(curve.n);
        let u_inv = inv_mod(u, curve.n).expect("nonzero u");
        q_cur = curve.add_counted(
            curve.scalar_mul_counted(u_inv, curve.g, &mut ops),
            curve.scalar_mul_counted(u, q_cur, &mut ops),
            &mut ops,
        );
        alpha = add_mod(u_inv, mul_mod(u, alpha, curve.n), curve.n);
        beta = mul_mod(u, beta, curve.n);
    }
    (q_cur, alpha, beta, ops)
}

/// Cold Bulletproofs-Folded Rho:
/// Runs `W = 16` `<-1>`-rho on the 4-round folded commitment `(Q_fold, H_fold, U_fold)`,
/// maintaining all 3 folded IPA commitment components (`3` EC ops/step), then unfolds
/// `k = (k_fold - alpha) * beta^{-1} mod N` and verifies `[k]G == Q`.
pub fn solve_bulletproof_folded_rho_on_folded(
    curve: &Curve,
    q_pub: Point,
    q_fold: Point,
    alpha: u64,
    beta: u64,
    seed: u64,
) -> RhoSolveResult {
    let mut rng = SplitMix64::new(seed);
    let mut ops = OpCounter::default();
    let (mut t_pts, mut t_a, mut t_b) = build_w16_table(curve, q_fold, &mut rng, &mut ops);
    let h_blind = curve.add_counted(curve.g, q_fold, &mut ops);
    let u_blind = curve.add_counted(h_blind, q_fold, &mut ops);
    let mut h_tab: Vec<Point> = t_pts
        .iter()
        .map(|&pt| curve.add_counted(pt, h_blind, &mut ops))
        .collect();
    let mut u_tab: Vec<Point> = t_pts
        .iter()
        .map(|&pt| curve.add_counted(pt, u_blind, &mut ops))
        .collect();

    let inv_beta = inv_mod(beta, curve.n).expect("nonzero beta");
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    while restarts < MAX_RHO_RESTARTS {
        if restarts > 0 && restarts.is_multiple_of(4) {
            let rebuilt = build_w16_table(curve, q_fold, &mut rng, &mut ops);
            t_pts = rebuilt.0;
            t_a = rebuilt.1;
            t_b = rebuilt.2;
            h_tab = t_pts
                .iter()
                .map(|&pt| curve.add_counted(pt, h_blind, &mut ops))
                .collect();
            u_tab = t_pts
                .iter()
                .map(|&pt| curve.add_counted(pt, u_blind, &mut ops))
                .collect();
        }
        let salt = rng.next_u64();
        let mut tort = random_start_from_table(curve, &t_pts, &t_a, &t_b, &mut rng, &mut ops);
        let mut hare = tort;
        let mut h_tort = h_blind;
        let mut h_hare = h_blind;
        let mut u_tort = u_blind;
        let mut u_hare = u_blind;
        let max_iter = 16 * ((curve.n as f64).sqrt().ceil() as u64) + 128;

        for _ in 0..max_iter {
            // Tortoise: 1 folded commitment step
            let idx_t = partition_idx(tort.pt, salt);
            let np_t = curve.add_counted(tort.pt, t_pts[idx_t], &mut ops);
            h_tort = curve.add_counted(h_tort, h_tab[idx_t], &mut ops);
            u_tort = curve.add_counted(u_tort, u_tab[idx_t], &mut ops);
            let (c1_t, neg_t) = canonical_neg_flag(
                curve,
                np_t,
                add_mod(tort.a, t_a[idx_t], curve.n),
                add_mod(tort.b, t_b[idx_t], curve.n),
            );
            if neg_t && partition_idx(c1_t.pt, salt) == idx_t {
                let dp = curve.add_counted(c1_t.pt, c1_t.pt, &mut ops);
                h_tort = curve.add_counted(h_tort, h_tort, &mut ops);
                u_tort = curve.add_counted(u_tort, u_tort, &mut ops);
                tort = canonical_neg(
                    curve,
                    dp,
                    add_mod(c1_t.a, c1_t.a, curve.n),
                    add_mod(c1_t.b, c1_t.b, curve.n),
                );
            } else {
                tort = c1_t;
            }

            // Hare: 2 folded commitment steps
            for _ in 0..2 {
                let idx_h = partition_idx(hare.pt, salt);
                let np_h = curve.add_counted(hare.pt, t_pts[idx_h], &mut ops);
                h_hare = curve.add_counted(h_hare, h_tab[idx_h], &mut ops);
                u_hare = curve.add_counted(u_hare, u_tab[idx_h], &mut ops);
                let (c1_h, neg_h) = canonical_neg_flag(
                    curve,
                    np_h,
                    add_mod(hare.a, t_a[idx_h], curve.n),
                    add_mod(hare.b, t_b[idx_h], curve.n),
                );
                if neg_h && partition_idx(c1_h.pt, salt) == idx_h {
                    let dp = curve.add_counted(c1_h.pt, c1_h.pt, &mut ops);
                    h_hare = curve.add_counted(h_hare, h_hare, &mut ops);
                    u_hare = curve.add_counted(u_hare, u_hare, &mut ops);
                    hare = canonical_neg(
                        curve,
                        dp,
                        add_mod(c1_h.a, c1_h.a, curve.n),
                        add_mod(c1_h.b, c1_h.b, curve.n),
                    );
                } else {
                    hare = c1_h;
                }
            }
            total_steps += 3;

            if tort.pt == hare.pt {
                let db = sub_mod(hare.b, tort.b, curve.n);
                let da = sub_mod(tort.a, hare.a, curve.n);
                if let Some(inv_db) = inv_mod(db, curve.n) {
                    let k_fold = mul_mod(da, inv_db, curve.n);
                    let k = mul_mod(sub_mod(k_fold, alpha, curve.n), inv_beta, curve.n);
                    if curve.scalar_mul_counted(k, curve.g, &mut ops) == q_pub {
                        return RhoSolveResult {
                            recovered_k: k,
                            steps: total_steps,
                            fmul_eq: ops.fmul_eq(),
                            restarts,
                        };
                    }
                }
                break;
            }
        }
        restarts += 1;
    }
    panic!("bulletproof_folded_rho exceeded MAX_RHO_RESTARTS on {}", curve.id);
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub curve_id: String,
    pub bits: u32,
    pub n: u64,
    pub hnp_fmul_eq: f64,
    pub hnp_wall_us: f64,
    pub hnp_verified: usize,
    pub rho_steps: f64,
    pub rho_fmul_eq: f64,
    pub rho_wall_us: f64,
    pub rho_verified: usize,
    pub schnorr_steps: f64,
    pub schnorr_fmul_eq: f64,
    pub schnorr_wall_us: f64,
    pub schnorr_verified: usize,
    pub schnorr_ratio_fmul: f64,
    pub schnorr_ratio_wall: f64,
    pub bp_steps: f64,
    pub bp_fmul_eq: f64,
    pub bp_wall_us: f64,
    pub bp_verified: usize,
    pub bp_ratio_fmul: f64,
    pub bp_ratio_wall: f64,
    pub rho_beats_all_cold_ip_fmul: bool,
    pub rho_beats_all_cold_ip_wall: bool,
}

#[derive(Clone, Debug)]
pub struct Panel4Report {
    pub rows: Vec<Panel4CurveRow>,
    pub solves_per_arm: usize,
    pub hnp_verified_total: usize,
    pub rho_verified_total: usize,
    pub schnorr_verified_total: usize,
    pub bp_verified_total: usize,
    pub hnp_ols_fmul: OlsFit,
    pub rho_ols_fmul: OlsFit,
    pub rho_ols_steps: OlsFit,
    pub schnorr_ols_fmul: OlsFit,
    pub schnorr_ols_steps: OlsFit,
    pub bp_ols_fmul: OlsFit,
    pub bp_ols_steps: OlsFit,
    pub rho_wins_vs_schnorr_fmul: usize,
    pub rho_wins_vs_bp_fmul: usize,
    pub rho_wins_all_cold_ip_fmul: usize,
    pub rho_wins_all_cold_ip_wall: usize,
    pub min_schnorr_overhead_fmul: f64,
    pub mean_schnorr_overhead_fmul: f64,
    pub min_bp_overhead_fmul: f64,
    pub mean_bp_overhead_fmul: f64,
}

pub fn run_panel4(
    core_curves: &[Curve],
    rng_targets: &mut SplitMix64,
    rng_walks: &mut SplitMix64,
    rng_boot: &mut SplitMix64,
) -> Panel4Report {
    let seeds_per_curve = 4usize;
    let leak_bits_l = 6u32;
    let sig_m = 10usize;
    let max_swaps = 20_000u64;

    let mut rows = Vec::with_capacity(core_curves.len());
    let mut hnp_ver_tot = 0usize;
    let mut rho_ver_tot = 0usize;
    let mut sch_ver_tot = 0usize;
    let mut bp_ver_tot = 0usize;

    let mut xs_n = Vec::with_capacity(core_curves.len());
    let mut ys_hnp = Vec::with_capacity(core_curves.len());
    let mut ys_rho_f = Vec::with_capacity(core_curves.len());
    let mut ys_rho_s = Vec::with_capacity(core_curves.len());
    let mut ys_sch_f = Vec::with_capacity(core_curves.len());
    let mut ys_sch_s = Vec::with_capacity(core_curves.len());
    let mut ys_bp_f = Vec::with_capacity(core_curves.len());
    let mut ys_bp_s = Vec::with_capacity(core_curves.len());

    let mut rho_wins_sch_f = 0usize;
    let mut rho_wins_bp_f = 0usize;
    let mut rho_wins_all_f = 0usize;
    let mut rho_wins_all_w = 0usize;

    for curve in core_curves {
        let k_true = rng_targets.gen_nonzero(curve.n);
        let q_pub = curve.scalar_mul(k_true, curve.g);
        let b_bound = (curve.n >> leak_bits_l).max(2);

        // 4-round Bulletproofs folding performed once for this curve's target Q
        let t_fold0 = Instant::now();
        let (q_fold, alpha, beta, fold_ops) = bulletproof_fold_4_rounds(curve, q_pub, rng_walks);
        let fold_wall_us = t_fold0.elapsed().as_secs_f64() * 1e6;

        let mut hnp_f_sum = 0u64;
        let mut hnp_w_sum = 0.0f64;
        let mut hnp_ok = 0usize;

        let mut rho_s_sum = 0u64;
        let mut rho_f_sum = 0u64;
        let mut rho_w_sum = 0.0f64;
        let mut rho_ok = 0usize;

        let mut sch_s_sum = 0u64;
        let mut sch_f_sum = 0u64;
        let mut sch_w_sum = 0.0f64;
        let mut sch_ok = 0usize;

        let mut bp_s_sum = 0u64;
        let mut bp_f_sum = fold_ops.fmul_eq();
        let mut bp_w_sum = fold_wall_us;
        let mut bp_ok = 0usize;

        for _ in 0..seeds_per_curve {
            let walk_seed = rng_walks.next_u64();

            // Arm 1: Biased-nonce HNP LLL/Babai positive control
            let mut sigs = Vec::with_capacity(sig_m);
            for _ in 0..sig_m {
                let r = rng_targets.gen_range(b_bound);
                let c = rng_targets.gen_nonzero(curve.n);
                let r_pt = curve.scalar_mul(r, curve.g);
                let s = add_mod(r, mul_mod(c, k_true, curve.n), curve.n);
                sigs.push(HnpSignature { r_point: r_pt, c, s });
            }
            let t0 = Instant::now();
            let hres = solve_biased_schnorr_hnp(curve, q_pub, &sigs, leak_bits_l, 0.99, max_swaps);
            let h_us = t0.elapsed().as_secs_f64() * 1e6;
            if hres.recovered_k == Some(k_true) && curve.scalar_mul(k_true, curve.g) == q_pub {
                hnp_ok += 1;
                hnp_ver_tot += 1;
            }
            hnp_f_sum += hres.total_fmul_eq;
            hnp_w_sum += h_us;

            // Arm 2: Cold W=16 <-1>-Pollard rho
            let t1 = Instant::now();
            let rres = solve_pollard_rho_w16_neg(curve, q_pub, walk_seed);
            let r_us = t1.elapsed().as_secs_f64() * 1e6;
            if rres.recovered_k == k_true && curve.scalar_mul(rres.recovered_k, curve.g) == q_pub {
                rho_ok += 1;
                rho_ver_tot += 1;
            }
            rho_s_sum += rres.steps;
            rho_f_sum += rres.fmul_eq;
            rho_w_sum += r_us;

            // Arm 3: Cold Simulated-Schnorr Commitment Collision Rho (matched seed)
            let t2 = Instant::now();
            let sres = solve_schnorr_sim_collision_rho(curve, q_pub, walk_seed);
            let s_us = t2.elapsed().as_secs_f64() * 1e6;
            if sres.recovered_k == k_true && curve.scalar_mul(sres.recovered_k, curve.g) == q_pub {
                sch_ok += 1;
                sch_ver_tot += 1;
            }
            sch_s_sum += sres.steps;
            sch_f_sum += sres.fmul_eq;
            sch_w_sum += s_us;

            // Arm 4: Cold 4-Round Bulletproofs-Folded Rho (matched seed)
            let t3 = Instant::now();
            let bres = solve_bulletproof_folded_rho_on_folded(
                curve, q_pub, q_fold, alpha, beta, walk_seed,
            );
            let b_us = t3.elapsed().as_secs_f64() * 1e6;
            if bres.recovered_k == k_true && curve.scalar_mul(bres.recovered_k, curve.g) == q_pub {
                bp_ok += 1;
                bp_ver_tot += 1;
            }
            bp_s_sum += bres.steps;
            bp_f_sum += bres.fmul_eq;
            bp_w_sum += b_us;
        }

        let d = seeds_per_curve as f64;
        let hnp_f = (hnp_f_sum as f64) / d;
        let hnp_w = hnp_w_sum / d;
        let rho_s = (rho_s_sum as f64) / d;
        let rho_f = (rho_f_sum as f64) / d;
        let rho_w = rho_w_sum / d;
        let sch_s = (sch_s_sum as f64) / d;
        let sch_f = (sch_f_sum as f64) / d;
        let sch_w = sch_w_sum / d;
        let bp_s = (bp_s_sum as f64) / d;
        let bp_f = (bp_f_sum as f64) / d;
        let bp_w = bp_w_sum / d;

        let sch_rf = sch_f / rho_f;
        let sch_rw = sch_w / rho_w;
        let bp_rf = bp_f / rho_f;
        let bp_rw = bp_w / rho_w;

        if sch_f > rho_f {
            rho_wins_sch_f += 1;
        }
        if bp_f > rho_f {
            rho_wins_bp_f += 1;
        }
        let beats_f = sch_f > rho_f && bp_f > rho_f;
        let beats_w = sch_w > rho_w && bp_w > rho_w;
        if beats_f {
            rho_wins_all_f += 1;
        }
        if beats_w {
            rho_wins_all_w += 1;
        }

        xs_n.push(curve.n as f64);
        ys_hnp.push(hnp_f);
        ys_rho_f.push(rho_f);
        ys_rho_s.push(rho_s);
        ys_sch_f.push(sch_f);
        ys_sch_s.push(sch_s);
        ys_bp_f.push(bp_f);
        ys_bp_s.push(bp_s);

        rows.push(Panel4CurveRow {
            curve_id: curve.id.clone(),
            bits: curve.bits,
            n: curve.n,
            hnp_fmul_eq: hnp_f,
            hnp_wall_us: hnp_w,
            hnp_verified: hnp_ok,
            rho_steps: rho_s,
            rho_fmul_eq: rho_f,
            rho_wall_us: rho_w,
            rho_verified: rho_ok,
            schnorr_steps: sch_s,
            schnorr_fmul_eq: sch_f,
            schnorr_wall_us: sch_w,
            schnorr_verified: sch_ok,
            schnorr_ratio_fmul: sch_rf,
            schnorr_ratio_wall: sch_rw,
            bp_steps: bp_s,
            bp_fmul_eq: bp_f,
            bp_wall_us: bp_w,
            bp_verified: bp_ok,
            bp_ratio_fmul: bp_rf,
            bp_ratio_wall: bp_rw,
            rho_beats_all_cold_ip_fmul: beats_f,
            rho_beats_all_cold_ip_wall: beats_w,
        });
    }

    let min_schnorr_overhead_fmul = rows
        .iter()
        .map(|r| r.schnorr_ratio_fmul)
        .fold(f64::INFINITY, f64::min);
    let mean_schnorr_overhead_fmul =
        rows.iter().map(|r| r.schnorr_ratio_fmul).sum::<f64>() / (rows.len() as f64);
    let min_bp_overhead_fmul = rows
        .iter()
        .map(|r| r.bp_ratio_fmul)
        .fold(f64::INFINITY, f64::min);
    let mean_bp_overhead_fmul =
        rows.iter().map(|r| r.bp_ratio_fmul).sum::<f64>() / (rows.len() as f64);

    Panel4Report {
        rows,
        solves_per_arm: core_curves.len() * seeds_per_curve,
        hnp_verified_total: hnp_ver_tot,
        rho_verified_total: rho_ver_tot,
        schnorr_verified_total: sch_ver_tot,
        bp_verified_total: bp_ver_tot,
        hnp_ols_fmul: ols_log_log_bootstrap(&xs_n, &ys_hnp, 1000, rng_boot),
        rho_ols_fmul: ols_log_log_bootstrap(&xs_n, &ys_rho_f, 1000, rng_boot),
        rho_ols_steps: ols_log_log_bootstrap(&xs_n, &ys_rho_s, 1000, rng_boot),
        schnorr_ols_fmul: ols_log_log_bootstrap(&xs_n, &ys_sch_f, 1000, rng_boot),
        schnorr_ols_steps: ols_log_log_bootstrap(&xs_n, &ys_sch_s, 1000, rng_boot),
        bp_ols_fmul: ols_log_log_bootstrap(&xs_n, &ys_bp_f, 1000, rng_boot),
        bp_ols_steps: ols_log_log_bootstrap(&xs_n, &ys_bp_s, 1000, rng_boot),
        rho_wins_vs_schnorr_fmul: rho_wins_sch_f,
        rho_wins_vs_bp_fmul: rho_wins_bp_f,
        rho_wins_all_cold_ip_fmul: rho_wins_all_f,
        rho_wins_all_cold_ip_wall: rho_wins_all_w,
        min_schnorr_overhead_fmul,
        mean_schnorr_overhead_fmul,
        min_bp_overhead_fmul,
        mean_bp_overhead_fmul,
    }
}
