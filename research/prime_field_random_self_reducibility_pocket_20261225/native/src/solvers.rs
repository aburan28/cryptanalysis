//! Exact `RSR` rerandomizers, planted `O(1)` pocket oracle, `W = 16` `<-1>`-negation-map
//! Brent Pollard rho, and bounded scalar-blind short-interval Pollard Kangaroo.

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{Curve, JacPoint, Point};
use crate::fp::{
    isqrt_ceil, mix64, mod_add, mod_inv, mod_mul, mod_sub, FieldCounter, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct SolveReport {
    pub k_rec: u64,
    pub verified: bool,
    pub trials: u64,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub fmul_eq: u64,
    pub wall_us: f64,
    pub peak_bytes: usize,
    pub walk_steps: u64,
    pub prefilter_fmul_eq: u64,
    pub censored: bool,
}

/// Exact fresh independent `RSR` solve against a planted `O(1)` interval pocket `[0, w_pocket)`.
/// Note: The solver never sees `k_secret`; `k_secret` is passed ONLY to simulate the black-box
/// oracle `O_pocket(Q') -> Some(k') iff k' in [0, w_pocket)`.
pub fn rsr_fresh_planted_pocket_solve(
    curve: &Curve,
    q: Point,
    k_secret: u64,
    w_pocket: u64,
    rng: &mut SplitMix64,
    max_trials: u64,
) -> SolveReport {
    let t0 = Instant::now();
    let n = curve.order;
    let mut c = FieldCounter::default();
    for trial in 1..=max_trials {
        let a = rng.gen_inclusive(1, n - 1);
        let b = rng.gen_range(n);
        let q_prime = curve.shamir_affine(q, a, b, &mut c);
        // Black-box O(1) pocket oracle on Q': returns k' iff k' < w_pocket.
        let k_prime = mod_add(mod_mul(a, k_secret, n), b, n);
        if k_prime < w_pocket {
            debug_assert_eq!(curve.mul_verify(curve.generator, k_prime), q_prime);
            let a_inv = mod_inv(a, n).expect("prime order invertible");
            let k_rec = mod_mul(mod_sub(k_prime, b, n), a_inv, n);
            let verified = curve.mul_verify(curve.generator, k_rec) == q;
            return SolveReport {
                k_rec,
                verified,
                trials: trial,
                steps: trial,
                fmul: c.fmul,
                finv: c.finv,
                fmul_eq: c.fmul_eq(),
                wall_us: t0.elapsed().as_secs_f64() * 1e6,
                peak_bytes: 256,
                walk_steps: trial,
                prefilter_fmul_eq: 0,
                censored: false,
            };
        }
    }
    SolveReport {
        k_rec: 0,
        verified: false,
        trials: max_trials,
        steps: max_trials,
        fmul: c.fmul,
        finv: c.finv,
        fmul_eq: c.fmul_eq(),
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
        peak_bytes: 256,
        walk_steps: max_trials,
        prefilter_fmul_eq: 0,
        censored: true,
    }
}

/// 1-EC-add randomized-step `RSR` engine against a planted `O(1)` pocket `[0, w_pocket)`.
/// Starts at fresh `Q'_0 = [a_0]Q + [b_0]G`, builds `5` randomized step points
/// `S_j = [m_j * u_0]Q + [m_j * v_0]G` using 1 batch inversion, and advances by 1 affine EC add
/// per trial while preserving the exact invariant `Q'_t = [a_t]Q + [b_t]G` (`a_t in F_N^*`).
pub fn rsr_fast_planted_pocket_solve(
    curve: &Curve,
    q: Point,
    k_secret: u64,
    w_pocket: u64,
    rng: &mut SplitMix64,
    max_trials: u64,
) -> SolveReport {
    let t0 = Instant::now();
    let n = curve.order;
    let mut c = FieldCounter::default();

    let mut a = rng.gen_inclusive(1, n - 1);
    let mut b = rng.gen_range(n);
    let lo_step = (n / 5).max(1);
    let hi_step = ((4 * n) / 5).max(lo_step);
    let u0 = rng.gen_inclusive(lo_step, hi_step);
    let v0 = rng.gen_inclusive(lo_step, hi_step);

    let q0_j = curve.shamir_jac(q, a, b, &mut c);
    let s0_j = curve.shamir_jac(q, u0, v0, &mut c);
    let s1_j = curve.jac_dbl(s0_j, &mut c); // 2 S0
    let s2_j = curve.jac_add(s1_j, s0_j, &mut c); // 3 S0
    let s3_j = curve.jac_add(s2_j, s1_j, &mut c); // 5 S0
    let s4_j = curve.jac_add(s3_j, s1_j, &mut c); // 7 S0

    let batch = curve.batch_jac_to_affine(&[q0_j, s0_j, s1_j, s2_j, s3_j, s4_j], &mut c);
    let mut cur_pt = batch[0];
    let step_pts = [batch[1], batch[2], batch[3], batch[4], batch[5]];
    let mults = [1u64, 2, 3, 5, 7];
    let step_u: [u64; 5] = [
        mod_mul(mults[0], u0, n),
        mod_mul(mults[1], u0, n),
        mod_mul(mults[2], u0, n),
        mod_mul(mults[3], u0, n),
        mod_mul(mults[4], u0, n),
    ];
    let step_v: [u64; 5] = [
        mod_mul(mults[0], v0, n),
        mod_mul(mults[1], v0, n),
        mod_mul(mults[2], v0, n),
        mod_mul(mults[3], v0, n),
        mod_mul(mults[4], v0, n),
    ];

    for trial in 1..=max_trials {
        // Black-box O(1) pocket oracle on cur_pt = [a]Q + [b]G.
        let k_prime = mod_add(mod_mul(a, k_secret, n), b, n);
        if k_prime < w_pocket {
            debug_assert_eq!(curve.mul_verify(curve.generator, k_prime), cur_pt);
            let a_inv = mod_inv(a, n).expect("prime order invertible");
            let k_rec = mod_mul(mod_sub(k_prime, b, n), a_inv, n);
            let verified = curve.mul_verify(curve.generator, k_rec) == q;
            return SolveReport {
                k_rec,
                verified,
                trials: trial,
                steps: trial,
                fmul: c.fmul,
                finv: c.finv,
                fmul_eq: c.fmul_eq(),
                wall_us: t0.elapsed().as_secs_f64() * 1e6,
                peak_bytes: 384,
                walk_steps: trial,
                prefilter_fmul_eq: 0,
                censored: false,
            };
        }
        let j = (rng.next_u64() % 5) as usize;
        cur_pt = curve.add(cur_pt, step_pts[j], &mut c);
        a = mod_add(a, step_u[j], n);
        b = mod_add(b, step_v[j], n);
        if a == 0 {
            cur_pt = curve.add(cur_pt, step_pts[0], &mut c);
            a = mod_add(a, step_u[0], n);
            b = mod_add(b, step_v[0], n);
        }
    }

    SolveReport {
        k_rec: 0,
        verified: false,
        trials: max_trials,
        steps: max_trials,
        fmul: c.fmul,
        finv: c.finv,
        fmul_eq: c.fmul_eq(),
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
        peak_bytes: 384,
        walk_steps: max_trials,
        prefilter_fmul_eq: 0,
        censored: true,
    }
}

/// Canonical `<-1>`-negation-map normalization (`y <= p/2`), adjusting `(u, v) -> (-u, -v)` on flip.
#[inline]
fn normalize_neg(curve: &Curve, pt: Point, u: u64, v: u64) -> (Point, u64, u64, bool) {
    match pt {
        Point::Inf => (Point::Inf, u, v, false),
        Point::Affine(x, y) => {
            if y > (curve.p >> 1) {
                let nu = if u == 0 { 0 } else { curve.order - u };
                let nv = if v == 0 { 0 } else { curve.order - v };
                (Point::Affine(x, curve.p - y), nu, nv, true)
            } else {
                (Point::Affine(x, y), u, v, false)
            }
        }
    }
}

/// `W = 16` `<-1>`-negation-map Brent Pollard rho with deterministic 2-cycle escape (`O(1)` RAM).
pub fn pollard_rho_w16_neg(curve: &Curve, q: Point, seed: u64) -> SolveReport {
    let t0 = Instant::now();
    let n = curve.order;
    let mut c = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;

    const W: usize = 16;
    let max_restarts = 32u64;
    let per_restart_cap = (isqrt_ceil(n) * 40).max(2048);

    for restart in 0..max_restarts {
        let salt = rng.next_u64() ^ (restart.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let mut alphas = [0u64; W];
        let mut betas = [0u64; W];
        let mut step_jac = Vec::with_capacity(W);
        // Generate W=16 independent full-range step vectors via precomputed binary-power tables
        // of G and Q (4 random bits each -> O(b) total setup, full Teske independence).
        let bit_len = (64 - n.leading_zeros()).max(4) as usize;
        let mut g_pows = Vec::with_capacity(bit_len);
        let mut q_pows = Vec::with_capacity(bit_len);
        let mut gp = JacPoint::from_affine(curve.generator);
        let mut qp = JacPoint::from_affine(q);
        for _ in 0..bit_len {
            g_pows.push(gp);
            q_pows.push(qp);
            gp = curve.jac_dbl(gp, &mut c);
            qp = curve.jac_dbl(qp, &mut c);
        }
        let sample_sparse = |r: &mut SplitMix64,
                                 pows: &[JacPoint],
                                 cnt: &mut FieldCounter|
         -> (u64, JacPoint) {
            let mut scalar = 0u64;
            let mut acc = JacPoint::inf();
            for _ in 0..4 {
                let bit = r.gen_range(bit_len as u64) as usize;
                let term = (1u64 << bit) % n;
                scalar = mod_add(scalar, term, n);
                acc = curve.jac_add(acc, pows[bit], cnt);
            }
            if scalar == 0 {
                scalar = 1;
                acc = pows[0];
            }
            (scalar, acc)
        };
        for j in 0..W {
            let (al, ga) = sample_sparse(&mut rng, &g_pows, &mut c);
            let (be, qb) = sample_sparse(&mut rng, &q_pows, &mut c);
            alphas[j] = al;
            betas[j] = be;
            step_jac.push(curve.jac_add(ga, qb, &mut c));
        }
        let step_pts = curve.batch_jac_to_affine(&step_jac, &mut c);

        let part = |pt: Point| -> usize {
            match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => (mix64(x ^ salt) & 15) as usize,
            }
        };

        let advance = |pt: Point,
                       u: u64,
                       v: u64,
                       c: &mut FieldCounter,
                       steps: &mut u64|
         -> (Point, u64, u64) {
            let mut j = part(pt);
            let raw = curve.add(pt, step_pts[j], c);
            *steps += 1;
            let mut nu = mod_add(u, alphas[j], n);
            let mut nv = mod_add(v, betas[j], n);
            let (mut npt, mut cu, mut cv, mut flipped) = normalize_neg(curve, raw, nu, nv);
            // Pure-function 2-cycle escape under <-1> negation: if negation flipped AND
            // the new partition hits the same step `j`, add `S_{(j+1)&15}` deterministically.
            let mut escapes = 0u32;
            while flipped && part(npt) == j && escapes < 4 {
                j = (j + 1) & 15;
                let raw2 = curve.add(npt, step_pts[j], c);
                *steps += 1;
                nu = mod_add(cu, alphas[j], n);
                nv = mod_add(cv, betas[j], n);
                let res = normalize_neg(curve, raw2, nu, nv);
                npt = res.0;
                cu = res.1;
                cv = res.2;
                flipped = res.3;
                escapes += 1;
            }
            (npt, cu, cv)
        };

        let u0 = rng.gen_inclusive(1, n - 1);
        let v0 = rng.gen_inclusive(1, n - 1);
        let p0_raw = curve.shamir_affine(q, v0, u0, &mut c);
        let (mut tort_p, mut tort_u, mut tort_v, _) = normalize_neg(curve, p0_raw, u0, v0);
        let (mut hare_p, mut hare_u, mut hare_v) =
            advance(tort_p, tort_u, tort_v, &mut c, &mut total_steps);

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut local_steps = 1u64;

        while local_steps < per_restart_cap {
            if tort_p == hare_p {
                // Check `[tort_u]G + [tort_v]Q == ±([hare_u]G + [hare_v]Q)`.
                // Since both are normalized (`y <= p/2`), equality means exact point equality.
                let dv = mod_sub(hare_v, tort_v, n);
                if dv != 0 {
                    let du = mod_sub(tort_u, hare_u, n);
                    if let Some(dv_inv) = mod_inv(dv, n) {
                        let k_rec = mod_mul(du, dv_inv, n);
                        if curve.mul_verify(curve.generator, k_rec) == q {
                            return SolveReport {
                                k_rec,
                                verified: true,
                                trials: restart + 1,
                                steps: total_steps,
                                fmul: c.fmul,
                                finv: c.finv,
                                fmul_eq: c.fmul_eq(),
                                wall_us: t0.elapsed().as_secs_f64() * 1e6,
                                peak_bytes: W * 32 + 128,
                                walk_steps: total_steps,
                                prefilter_fmul_eq: 0,
                                censored: false,
                            };
                        }
                    }
                }
                // Degenerate collision: restart with fresh walk table.
                break;
            }
            if power == lam {
                tort_p = hare_p;
                tort_u = hare_u;
                tort_v = hare_v;
                power <<= 1;
                lam = 0;
            }
            let next = advance(hare_p, hare_u, hare_v, &mut c, &mut total_steps);
            hare_p = next.0;
            hare_u = next.1;
            hare_v = next.2;
            lam += 1;
            local_steps += 1;
        }
    }

    SolveReport {
        k_rec: 0,
        verified: false,
        trials: max_restarts,
        steps: total_steps,
        fmul: c.fmul,
        finv: c.finv,
        fmul_eq: c.fmul_eq(),
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
        peak_bytes: W * 32 + 128,
        walk_steps: total_steps,
        prefilter_fmul_eq: 0,
        censored: true,
    }
}

/// Rerandomize `Q' = [a]Q + [b]G` until `Q'` lands in the `delta = 1/inv_delta` small-`x` pocket
/// (`x(Q') < floor(p / inv_delta)`), then solve `Q'` with identical `W = 16` `<-1>`-Pollard rho
/// and map `k_rec = (k' - b) * a^{-1} mod N`. Charges full pre-filter cost!
pub fn rsr_small_x_pocket_then_rho(
    curve: &Curve,
    q: Point,
    inv_delta: u64,
    seed: u64,
) -> SolveReport {
    let t0 = Instant::now();
    let n = curve.order;
    let x_thresh = (curve.p / inv_delta).max(1);
    let mut rng = SplitMix64::new(seed);
    let mut pre_c = FieldCounter::default();
    let max_pre_trials = (inv_delta * 32).max(256);

    let mut chosen = None;
    let mut pre_trials = 0u64;
    for t in 1..=max_pre_trials {
        let a = rng.gen_inclusive(1, n - 1);
        let b = rng.gen_range(n);
        let qp = curve.shamir_affine(q, a, b, &mut pre_c);
        if let Point::Affine(x, _) = qp {
            if x < x_thresh {
                chosen = Some((a, b, qp));
                pre_trials = t;
                break;
            }
        }
    }

    let Some((a, b, qp)) = chosen else {
        return SolveReport {
            k_rec: 0,
            verified: false,
            trials: max_pre_trials,
            steps: max_pre_trials,
            fmul: pre_c.fmul,
            finv: pre_c.finv,
            fmul_eq: pre_c.fmul_eq(),
            wall_us: t0.elapsed().as_secs_f64() * 1e6,
            peak_bytes: 640,
            walk_steps: 0,
            prefilter_fmul_eq: pre_c.fmul_eq(),
            censored: true,
        };
    };

    let rho_seed = rng.next_u64();
    let rho_rep = pollard_rho_w16_neg(curve, qp, rho_seed);
    let a_inv = mod_inv(a, n).expect("prime order invertible");
    let k_rec = mod_mul(mod_sub(rho_rep.k_rec, b, n), a_inv, n);
    let verified = rho_rep.verified && curve.mul_verify(curve.generator, k_rec) == q;

    let total_fmul = pre_c.fmul + rho_rep.fmul;
    let total_finv = pre_c.finv + rho_rep.finv;
    SolveReport {
        k_rec,
        verified,
        trials: pre_trials,
        steps: pre_trials + rho_rep.steps,
        fmul: total_fmul,
        finv: total_finv,
        fmul_eq: total_fmul + 30 * total_finv,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
        peak_bytes: rho_rep.peak_bytes,
        walk_steps: rho_rep.steps,
        prefilter_fmul_eq: pre_c.fmul_eq(),
        censored: rho_rep.censored,
    }
}

/// Scalar-blind short-interval `RSR` rerandomization + bounded Pollard Kangaroo on `[0, W)`
/// where `W = ceil(N / inv_delta)` and each Kangaroo trial is capped at `<= 4 * sqrt(W)` EC steps
/// (`L_tame = ceil(1.8 * sqrt(W))`, `L_wild = ceil(2.2 * sqrt(W))`, Tame reused across trials).
pub fn rsr_short_interval_kangaroo(
    curve: &Curve,
    q: Point,
    inv_delta: u64,
    seed: u64,
) -> SolveReport {
    let t0 = Instant::now();
    let n = curve.order;
    let mut c = FieldCounter::default();
    let mut rng = SplitMix64::new(seed);

    let w = n.div_ceil(inv_delta).max(16);
    let sw = isqrt_ceil(w).max(4);
    // Strict <= 4 * sqrt(W) step cap per trial: L_tame = 1.0*sqrt(W), L_wild = 2.0*sqrt(W),
    // mean_jump = 0.35*sqrt(W) -> Tame spans 0.35*W, Wild spans 0.70*W (exact capture width ~1.0*W).
    // Coprime jump table (gcd = 1) prevents residue-class trapping!
    let l_tame = ((1.0 * (sw as f64)).ceil() as u64).max(6);
    let l_wild = ((2.0 * (sw as f64)).ceil() as u64).max(8);
    let mean_jump = (0.35 * (sw as f64)).max(1.0);

    // Precompute 16 coprime jump vectors averaging ~ mean_jump via binary power table of G.
    const J: usize = 16;
    let mut jumps = [1u64; J];
    let mut g_pows = Vec::with_capacity(20);
    let mut gp = JacPoint::from_affine(curve.generator);
    for _ in 0..16 {
        g_pows.push(gp);
        gp = curve.jac_dbl(gp, &mut c);
    }
    let mut jump_jac = Vec::with_capacity(J);
    for (j, slot) in jumps.iter_mut().enumerate() {
        let s = if j == 0 {
            1
        } else {
            (((j as f64 + 1.0) * 2.0 * mean_jump) / 17.0).round().max(1.0) as u64
        };
        *slot = s;
        let mut acc = JacPoint::inf();
        let mut rem = s;
        let mut bit = 0usize;
        while rem > 0 {
            if (rem & 1) == 1 {
                acc = curve.jac_add(acc, g_pows[bit], &mut c);
            }
            rem >>= 1;
            bit += 1;
        }
        jump_jac.push(acc);
    }
    let jump_pts = curve.batch_jac_to_affine(&jump_jac, &mut c);
    let salt = rng.next_u64();

    // Build Tame trail starting at W (or N/2 when W >= N) for L_tame steps (reused across trials).
    let tame_start = if w >= n { n / 2 } else { w % n };
    let mut tame_pt =
        curve.jac_to_affine(curve.shamir_jac(Point::Inf, 0, tame_start, &mut c), &mut c);
    let mut tame_pos = tame_start;
    let mut tame_map: HashMap<(u64, u64), u64> = HashMap::with_capacity(l_tame as usize + 4);
    let mut total_steps = 0u64;

    for _ in 0..l_tame {
        if let Point::Affine(tx, ty) = tame_pt {
            tame_map.entry((tx, ty)).or_insert(tame_pos);
            let j = (mix64(tx ^ salt) & 15) as usize;
            tame_pt = curve.add(tame_pt, jump_pts[j], &mut c);
            tame_pos = (tame_pos + jumps[j]) % n;
            total_steps += 1;
        } else {
            tame_pt = curve.add(tame_pt, jump_pts[0], &mut c);
            tame_pos = (tame_pos + jumps[0]) % n;
            total_steps += 1;
        }
    }

    let max_trials = (inv_delta * 40).max(256);
    let peak_bytes = tame_map.len() * 32 + J * 24 + 128;

    for trial in 1..=max_trials {
        let (a, b, qp) = if inv_delta == 1 && trial == 1 {
            (1u64, 0u64, q)
        } else {
            let a = rng.gen_inclusive(1, n - 1);
            let b = rng.gen_range(n);
            let qp = curve.shamir_affine(q, a, b, &mut c);
            (a, b, qp)
        };

        let mut wild_pt = qp;
        let mut wild_dist = 0u64;
        for _ in 0..l_wild {
            if let Point::Affine(wx, wy) = wild_pt {
                if let Some(&t_pos) = tame_map.get(&(wx, wy)) {
                    let k_prime = mod_sub(t_pos, wild_dist % n, n);
                    let a_inv = mod_inv(a, n).expect("prime order invertible");
                    let k_rec = mod_mul(mod_sub(k_prime, b, n), a_inv, n);
                    if curve.mul_verify(curve.generator, k_rec) == q {
                        return SolveReport {
                            k_rec,
                            verified: true,
                            trials: trial,
                            steps: total_steps,
                            fmul: c.fmul,
                            finv: c.finv,
                            fmul_eq: c.fmul_eq(),
                            wall_us: t0.elapsed().as_secs_f64() * 1e6,
                            peak_bytes,
                            walk_steps: total_steps,
                            prefilter_fmul_eq: 0,
                            censored: false,
                        };
                    }
                }
                let j = (mix64(wx ^ salt) & 15) as usize;
                wild_pt = curve.add(wild_pt, jump_pts[j], &mut c);
                wild_dist += jumps[j];
                total_steps += 1;
            } else {
                let k_prime = mod_sub(0, wild_dist % n, n);
                let a_inv = mod_inv(a, n).expect("prime order invertible");
                let k_rec = mod_mul(mod_sub(k_prime, b, n), a_inv, n);
                if curve.mul_verify(curve.generator, k_rec) == q {
                    return SolveReport {
                        k_rec,
                        verified: true,
                        trials: trial,
                        steps: total_steps,
                        fmul: c.fmul,
                        finv: c.finv,
                        fmul_eq: c.fmul_eq(),
                        wall_us: t0.elapsed().as_secs_f64() * 1e6,
                        peak_bytes,
                        walk_steps: total_steps,
                        prefilter_fmul_eq: 0,
                        censored: false,
                    };
                }
                wild_pt = curve.add(wild_pt, jump_pts[0], &mut c);
                wild_dist += jumps[0];
                total_steps += 1;
            }
        }
    }

    SolveReport {
        k_rec: 0,
        verified: false,
        trials: max_trials,
        steps: total_steps,
        fmul: c.fmul,
        finv: c.finv,
        fmul_eq: c.fmul_eq(),
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
        peak_bytes,
        walk_steps: total_steps,
        prefilter_fmul_eq: 0,
        censored: true,
    }
}

/// Helper to create a `JacPoint` from nothing — keep `JacPoint` import clean.
#[allow(dead_code)]
pub fn _touch_jac(_j: JacPoint) {}
