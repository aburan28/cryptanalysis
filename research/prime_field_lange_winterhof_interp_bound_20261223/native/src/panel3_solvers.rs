use std::collections::HashMap;
use std::time::Instant;

use crate::fp_ec::{Curve, MontPoint, OpCounter, Point, SplitMix64};

#[derive(Clone, Debug)]
pub struct SolverRun {
    pub arm: &'static str,
    pub bits: u32,
    pub stream: &'static str,
    pub instance_idx: usize,
    pub order: u32,
    pub verified: bool,
    pub ops: OpCounter,
    pub ops30: u64,
    pub ops10: u64,
    pub wall_ms: f64,
}

/// Compute exact barycentric weights `w[i] = prod_{j != i} (xs[i] - xs[j])^{-1}` in Montgomery form,
/// charging all `M*(M-1)` multiplications and `1` batch inversion into `ops`.
/// Uses 4-way unrolled inner loop for fast exact O(M^2) execution.
fn compute_barycentric_weights(curve: &Curve, xs: &[u32], ops: &mut OpCounter) -> Vec<u32> {
    let mf = curve.mf;
    let p = mf.p;
    let m = xs.len();
    let mut den = vec![mf.r; m];

    for i in 0..m {
        let xi_plus_p = xs[i] + p;
        let mut a0 = mf.r;
        let mut a1 = mf.r;
        let mut a2 = mf.r;
        let mut a3 = mf.r;
        let mut a4 = mf.r;
        let mut a5 = mf.r;
        let mut a6 = mf.r;
        let mut a7 = mf.r;

        // Branchless lazy Montgomery 8-way unrolled inner loop (zero branches/cmovs!)
        let mut j = 0usize;
        while j + 8 <= i {
            a0 = mf.mul_lazy(a0, xi_plus_p - xs[j]);
            a1 = mf.mul_lazy(a1, xi_plus_p - xs[j + 1]);
            a2 = mf.mul_lazy(a2, xi_plus_p - xs[j + 2]);
            a3 = mf.mul_lazy(a3, xi_plus_p - xs[j + 3]);
            a4 = mf.mul_lazy(a4, xi_plus_p - xs[j + 4]);
            a5 = mf.mul_lazy(a5, xi_plus_p - xs[j + 5]);
            a6 = mf.mul_lazy(a6, xi_plus_p - xs[j + 6]);
            a7 = mf.mul_lazy(a7, xi_plus_p - xs[j + 7]);
            j += 8;
        }
        while j < i {
            a0 = mf.mul_lazy(a0, xi_plus_p - xs[j]);
            j += 1;
        }
        let mut j2 = i + 1;
        while j2 + 8 <= m {
            a0 = mf.mul_lazy(a0, xi_plus_p - xs[j2]);
            a1 = mf.mul_lazy(a1, xi_plus_p - xs[j2 + 1]);
            a2 = mf.mul_lazy(a2, xi_plus_p - xs[j2 + 2]);
            a3 = mf.mul_lazy(a3, xi_plus_p - xs[j2 + 3]);
            a4 = mf.mul_lazy(a4, xi_plus_p - xs[j2 + 4]);
            a5 = mf.mul_lazy(a5, xi_plus_p - xs[j2 + 5]);
            a6 = mf.mul_lazy(a6, xi_plus_p - xs[j2 + 6]);
            a7 = mf.mul_lazy(a7, xi_plus_p - xs[j2 + 7]);
            j2 += 8;
        }
        while j2 < m {
            a0 = mf.mul_lazy(a0, xi_plus_p - xs[j2]);
            j2 += 1;
        }
        let p01 = mf.mul_lazy(a0, a1);
        let p23 = mf.mul_lazy(a2, a3);
        let p45 = mf.mul_lazy(a4, a5);
        let p67 = mf.mul_lazy(a6, a7);
        let p03 = mf.mul_lazy(p01, p23);
        let p47 = mf.mul_lazy(p45, p67);
        den[i] = mf.norm_lazy(mf.mul_lazy(p03, p47));
    }
    // Exact mathematical count of multiplications for prod_{j != i} (x_i - x_j) is M*(M-1)
    ops.mul += (m as u64) * ((m - 1) as u64);

    let mut weights = vec![0u32; m];
    mf.batch_inv_mont(&den, &mut weights, ops);
    weights
}

/// Evaluate exact degree-(M-1) Lagrange interpolating polynomial at `xq_m` via prefix/suffix
/// products `L(x_Q) = sum_i y_i * w_i * prod_{j < i}(x_Q - x_j) * prod_{j > i}(x_Q - x_j)`
/// (zero division by `x_Q - x_i`, zero table lookup!).
fn eval_lagrange_prefix_suffix(
    curve: &Curve,
    xs: &[u32],
    ys: &[u32],
    weights: &[u32],
    xq_m: u32,
    ops: &mut OpCounter,
) -> u32 {
    let mf = curve.mf;
    let m = xs.len();
    let mut pref = vec![mf.r; m];
    for i in 1..m {
        pref[i] = mf.mul(pref[i - 1], mf.sub(xq_m, xs[i - 1]));
    }
    ops.mul += (m - 1) as u64;

    let mut suff = mf.r;
    let mut acc = 0u32;
    for i in (0..m).rev() {
        let basis_i = mf.mul(weights[i], mf.mul(pref[i], suff));
        acc = mf.add(acc, mf.mul(ys[i], basis_i));
        suff = mf.mul(suff, mf.sub(xq_m, xs[i]));
    }
    ops.mul += 4 * (m as u64);
    acc
}

/// Enumerate all `M = (N-1)/2` affine points `[k]P = (x_k, y_k)` in Montgomery coordinates, charging `ops`.
fn enumerate_half_curve_mont(curve: &Curve, ops: &mut OpCounter) -> (Vec<u32>, Vec<u32>) {
    let m = ((curve.order - 1) / 2) as usize;
    let mut xs = vec![0u32; m];
    let mut ys = vec![0u32; m];
    let batch = 32usize.min(m);
    let gen_m = curve.to_mont_pt(curve.gen);

    let mut lanes = vec![MontPoint::Inf; batch];
    let mut cur = gen_m;
    for lane in lanes.iter_mut() {
        *lane = cur;
        cur = curve.add_mont(cur, gen_m, ops);
    }
    let step_pt = curve.scalar_mul_mont(gen_m, batch as u32, ops);
    let deltas = vec![step_pt; batch];
    let mut dens = vec![0u32; batch];
    let mut invs = vec![0u32; batch];

    let mut filled = 0usize;
    while filled < m {
        let take = (m - filled).min(batch);
        for i in 0..take {
            if let MontPoint::Affine(xm, ym) = lanes[i] {
                xs[filled + i] = xm;
                ys[filled + i] = ym;
            } else {
                panic!("unexpected Point::Inf in half-curve enumeration");
            }
        }
        filled += take;
        if filled < m {
            curve.batch_add_mont(&mut lanes, &deltas, &mut dens, &mut invs, ops);
        }
    }
    (xs, ys)
}

/// Cold `ecdl_bivariate_interp_solver`:
/// Builds the full bivariate normal-form interpolant `g_0(x) + y * g_1(x)` on `E(F_p)^#`
/// (`g_0(x) = N/2`, `g_1(x_k) = (2k - N)/(2 y_k)`), evaluates it at target `Q = (x_Q, y_Q)`
/// via pure Lagrange polynomial arithmetic, recovers `k_rec`, and verifies `[k_rec]P == Q`.
pub fn solve_ecdl_bivariate_interp(
    bits: u32,
    stream: &'static str,
    instance_idx: usize,
    curve: &Curve,
    target_q: Point,
) -> SolverRun {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mf = curve.mf;
    let m = ((curve.order - 1) / 2) as usize;

    let (xs, ys) = enumerate_half_curve_mont(curve, &mut ops);

    // Compute g_0 = N/2 mod p and g_1(x_k) = (2k - N)/(2 y_k) mod p
    let inv2_m = mf.inv_mont(mf.to_mont(2));
    ops.inv += 1;
    let n_mod_p_m = mf.to_mont(curve.order % curve.p);
    let g0_m = mf.mul(n_mod_p_m, inv2_m);
    ops.mul += 1;

    let mut two_y = vec![0u32; m];
    for i in 0..m {
        two_y[i] = mf.add(ys[i], ys[i]);
    }
    let mut inv_two_y = vec![0u32; m];
    mf.batch_inv_mont(&two_y, &mut inv_two_y, &mut ops);

    let mut g1_vals = vec![0u32; m];
    for i in 0..m {
        let k_m = mf.to_mont(((i + 1) as u32) % curve.p);
        let num = mf.sub(mf.add(k_m, k_m), n_mod_p_m);
        g1_vals[i] = mf.mul(num, inv_two_y[i]);
    }
    ops.mul += m as u64;

    let weights = compute_barycentric_weights(curve, &xs, &mut ops);

    let Point::Affine(xq, yq) = target_q else {
        panic!("target Q must be affine");
    };
    let xq_m = mf.to_mont(xq);
    let yq_m = mf.to_mont(yq);
    let g1_eval = eval_lagrange_prefix_suffix(curve, &xs, &g1_vals, &weights, xq_m, &mut ops);
    let k_mod_p_m = mf.add(g0_m, mf.mul(yq_m, g1_eval));
    ops.mul += 1;
    let k_cand = mf.from_mont(k_mod_p_m);

    // Handle rare Hasse wrap k* >= p when N > p: check k_cand and k_cand + p
    let verified = if k_cand > 0 && k_cand < curve.order && curve.scalar_mul(curve.gen, k_cand) == target_q {
        true
    } else {
        let k_alt = k_cand + curve.p;
        k_alt < curve.order && curve.scalar_mul(curve.gen, k_alt) == target_q
    };

    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    SolverRun {
        arm: "ecdl_bivariate_interp_solver",
        bits,
        stream,
        instance_idx,
        order: curve.order,
        verified,
        ops30: ops.ops30(),
        ops10: ops.ops10(),
        ops,
        wall_ms,
    }
}

/// Cold `ecdh_square_interp_solver`:
/// Builds the full univariate Lagrange interpolant `f_ecdh(x([k]P)) = x([k^2]P)` on all `M`
/// half-domain pairs, evaluates `f_ecdh(x(Q))`, and verifies exact match with `x([k*]Q)`.
pub fn solve_ecdh_square_interp(
    bits: u32,
    stream: &'static str,
    instance_idx: usize,
    curve: &Curve,
    target_q: Point,
    expected_sq_x: u32,
) -> SolverRun {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mf = curve.mf;
    let n = curve.order as usize;
    let m = (n - 1) / 2;

    let (xs, _ys) = enumerate_half_curve_mont(curve, &mut ops);
    let mut y_ecdh = vec![0u32; m];
    for (i, slot) in y_ecdh.iter_mut().enumerate().take(m) {
        let k = (i + 1) as u64;
        let k2 = ((k * k) % u64::from(curve.order)) as usize;
        let idx = if k2 <= m { k2 - 1 } else { n - k2 - 1 };
        *slot = xs[idx];
    }

    let weights = compute_barycentric_weights(curve, &xs, &mut ops);
    let Point::Affine(xq, _) = target_q else {
        panic!("target Q must be affine");
    };
    let xq_m = mf.to_mont(xq);
    let sq_eval_m = eval_lagrange_prefix_suffix(curve, &xs, &y_ecdh, &weights, xq_m, &mut ops);
    let sq_eval = mf.from_mont(sq_eval_m);
    let verified = sq_eval == expected_sq_x;

    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    SolverRun {
        arm: "ecdh_square_interp_solver",
        bits,
        stream,
        instance_idx,
        order: curve.order,
        verified,
        ops30: ops.ops30(),
        ops10: ops.ops10(),
        ops,
        wall_ms,
    }
}

/// Cold `bsgs_plain`: Montgomery-batched Baby-Step Giant-Step with exact `[k]P == Q` check.
pub fn solve_bsgs_plain(
    bits: u32,
    stream: &'static str,
    instance_idx: usize,
    curve: &Curve,
    target_q: Point,
) -> SolverRun {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mf = curve.mf;
    let n = curve.order;
    let m = (f64::from(n)).sqrt().ceil() as u32;

    // Baby steps [0]P .. [m-1]P in batches of 16
    let mut baby: HashMap<u32, (u32, u32)> = HashMap::with_capacity(m as usize + 1);
    baby.insert(u32::MAX, (0, 0));

    let gen_m = curve.to_mont_pt(curve.gen);
    let batch = 16usize.min((m as usize).saturating_sub(1).max(1));
    let mut lanes = vec![MontPoint::Inf; batch];
    let mut cur = gen_m;
    for lane in lanes.iter_mut() {
        *lane = cur;
        cur = curve.add_mont(cur, gen_m, &mut ops);
    }
    let step_b = curve.scalar_mul_mont(gen_m, batch as u32, &mut ops);
    let deltas = vec![step_b; batch];
    let mut dens = vec![0u32; batch];
    let mut invs = vec![0u32; batch];

    let mut j = 1u32;
    while j < m {
        let take = ((m - j) as usize).min(batch);
        for (i, lane) in lanes.iter().enumerate().take(take) {
            if let MontPoint::Affine(xm, ym) = *lane {
                let x = mf.from_mont(xm);
                let y = mf.from_mont(ym);
                baby.entry(x).or_insert((y, j + i as u32));
            }
        }
        j += take as u32;
        if j < m {
            curve.batch_add_mont(&mut lanes, &deltas, &mut dens, &mut invs, &mut ops);
        }
    }

    // Giant steps Q - i*[m]P in batches of 16
    let neg_m_p = curve.to_mont_pt(curve.neg(curve.scalar_mul(curve.gen, m)));
    let _ = curve.scalar_mul_mont(gen_m, m, &mut ops); // charge computing [m]P
    let q_m = curve.to_mont_pt(target_q);

    let g_batch = 16usize;
    let mut g_lanes = vec![MontPoint::Inf; g_batch];
    let mut g_cur = q_m;
    for lane in g_lanes.iter_mut() {
        *lane = g_cur;
        g_cur = curve.add_mont(g_cur, neg_m_p, &mut ops);
    }
    let g_step = curve.scalar_mul_mont(neg_m_p, g_batch as u32, &mut ops);
    let g_deltas = vec![g_step; g_batch];
    let mut g_dens = vec![0u32; g_batch];
    let mut g_invs = vec![0u32; g_batch];

    let mut k_rec_opt = None;
    let mut i_base = 0u32;
    for _ in 0..=(m / g_batch as u32 + 2) {
        for (off, lane) in g_lanes.iter().enumerate().take(g_batch) {
            let i_idx = i_base + off as u32;
            if i_idx > m {
                break;
            }
            match *lane {
                MontPoint::Inf => {
                    k_rec_opt = Some(((u64::from(i_idx) * u64::from(m)) % u64::from(n)) as u32);
                    break;
                }
                MontPoint::Affine(xm, ym) => {
                    let x = mf.from_mont(xm);
                    let y = mf.from_mont(ym);
                    if let Some(&(by, bj)) = baby.get(&x) {
                        if y == by {
                            let k_cand =
                                ((u64::from(i_idx) * u64::from(m) + u64::from(bj)) % u64::from(n))
                                    as u32;
                            k_rec_opt = Some(k_cand);
                            break;
                        }
                    }
                }
            }
        }
        if k_rec_opt.is_some() {
            break;
        }
        i_base += g_batch as u32;
        curve.batch_add_mont(&mut g_lanes, &g_deltas, &mut g_dens, &mut g_invs, &mut ops);
    }

    let verified = match k_rec_opt {
        Some(k) => curve.scalar_mul(curve.gen, k) == target_q,
        None => false,
    };

    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    SolverRun {
        arm: "bsgs_plain",
        bits,
        stream,
        instance_idx,
        order: curve.order,
        verified,
        ops30: ops.ops30(),
        ops10: ops.ops10(),
        ops,
        wall_ms,
    }
}

fn mod_inv_u32(a: u32, n: u32) -> Option<u32> {
    let a = a % n;
    if a == 0 {
        return None;
    }
    let mut t: i64 = 0;
    let mut new_t: i64 = 1;
    let mut r: i64 = i64::from(n);
    let mut new_r: i64 = i64::from(a);
    for _ in 0..64 {
        if new_r == 0 {
            break;
        }
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        Some((t + i64::from(n)) as u32)
    } else {
        Some(t as u32)
    }
}

/// Cold `W = 16` Montgomery-batched negation-canonicalized cycle-free Pollard rho.
pub fn solve_cyclefree_pollard_rho_w16(
    arm: &'static str,
    bits: u32,
    stream: &'static str,
    instance_idx: usize,
    curve: &Curve,
    target_q: Point,
    seed: u64,
) -> SolverRun {
    const W: usize = 16;
    const BRANCHES: usize = 16;

    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    let mf = curve.mf;
    let n = curve.order;
    let n64 = u64::from(n);
    let mut rng = SplitMix64::new(seed);

    let gen_m = curve.to_mont_pt(curve.gen);
    let q_m = curve.to_mont_pt(target_q);

    // 1. Build 16 adding-walk branch steps T_r = [u_r]P + [v_r]Q (all charged)
    let mut step_pts = [MontPoint::Inf; BRANCHES];
    let mut step_u = [0u32; BRANCHES];
    let mut step_v = [0u32; BRANCHES];
    for r in 0..BRANCHES {
        let u = 1 + rng.next_u32_range(n - 1);
        let v = 1 + rng.next_u32_range(n - 1);
        let p_u = curve.scalar_mul_mont(gen_m, u, &mut ops);
        let q_v = curve.scalar_mul_mont(q_m, v, &mut ops);
        step_pts[r] = curve.add_mont(p_u, q_v, &mut ops);
        step_u[r] = u;
        step_v[r] = v;
    }

    // 2. Initialize W = 16 independent lanes R_w = [a_w]P + [b_w]Q (all charged)
    let mut lanes = [MontPoint::Inf; W];
    let mut a_w = [0u32; W];
    let mut b_w = [0u32; W];
    let mut prev1_x = [u32::MAX; W];
    let mut prev2_x = [u32::MAX; W];
    let mut perturb = [0usize; W];

    for w in 0..W {
        let a = 1 + rng.next_u32_range(n - 1);
        let b = 1 + rng.next_u32_range(n - 1);
        let pa = curve.scalar_mul_mont(gen_m, a, &mut ops);
        let qb = curve.scalar_mul_mont(q_m, b, &mut ops);
        lanes[w] = curve.add_mont(pa, qb, &mut ops);
        a_w[w] = a;
        b_w[w] = b;
    }

    // Collision table: canonical x -> (a, b) with canonical y <= p - y
    let mut table: HashMap<u32, (u32, u32)> = HashMap::with_capacity(4096);
    let mut deltas = [MontPoint::Inf; W];
    let mut chosen = [0usize; W];
    let mut dens = [0u32; W];
    let mut invs = [0u32; W];

    let max_batches = ((f64::from(n)).sqrt() as usize * 32).max(2048);
    let mut k_rec_opt = None;

    for _ in 0..max_batches {
        // Canonicalize every lane (y <= p - y), check collision, and pick next branch (cycle-free)
        for w in 0..W {
            if let MontPoint::Affine(xm, ym) = lanes[w] {
                let x_std = mf.from_mont(xm);
                let y_std = mf.from_mont(ym);
                if y_std > curve.p - y_std {
                    lanes[w] = MontPoint::Affine(xm, mf.neg(ym));
                    a_w[w] = if a_w[w] == 0 { 0 } else { n - a_w[w] };
                    b_w[w] = if b_w[w] == 0 { 0 } else { n - b_w[w] };
                }

                // Cycle-free 2-cycle detection: if returning to prev2_x, bump branch perturbation
                if x_std == prev2_x[w] {
                    perturb[w] = (perturb[w] + 1) & (BRANCHES - 1);
                }
                prev2_x[w] = prev1_x[w];
                prev1_x[w] = x_std;

                if let Some(&(a0, b0)) = table.get(&x_std) {
                    let da = (a_w[w] + n - a0) % n;
                    let db = (b0 + n - b_w[w]) % n;
                    if db != 0 {
                        if let Some(inv_db) = mod_inv_u32(db, n) {
                            let k_cand = ((u64::from(da) * u64::from(inv_db)) % n64) as u32;
                            if curve.scalar_mul(curve.gen, k_cand) == target_q {
                                k_rec_opt = Some(k_cand);
                                break;
                            }
                        }
                    }
                    // Also check negation relation (R_w = -R_0)
                    let da_neg = (a_w[w] + a0) % n;
                    let db_neg = (n - ((b_w[w] + b0) % n)) % n;
                    if db_neg != 0 {
                        if let Some(inv_db) = mod_inv_u32(db_neg, n) {
                            let k_cand = ((u64::from(da_neg) * u64::from(inv_db)) % n64) as u32;
                            if curve.scalar_mul(curve.gen, k_cand) == target_q {
                                k_rec_opt = Some(k_cand);
                                break;
                            }
                        }
                    }
                    // Fruitless self-collision: re-randomize lane
                    let na = 1 + rng.next_u32_range(n - 1);
                    let nb = 1 + rng.next_u32_range(n - 1);
                    let pa = curve.scalar_mul_mont(gen_m, na, &mut ops);
                    let qb = curve.scalar_mul_mont(q_m, nb, &mut ops);
                    lanes[w] = curve.add_mont(pa, qb, &mut ops);
                    a_w[w] = na;
                    b_w[w] = nb;
                    prev1_x[w] = u32::MAX;
                    prev2_x[w] = u32::MAX;
                    perturb[w] = 0;
                } else {
                    table.insert(x_std, (a_w[w], b_w[w]));
                }
            } else {
                // Re-randomize if Inf
                let na = 1 + rng.next_u32_range(n - 1);
                let nb = 1 + rng.next_u32_range(n - 1);
                let pa = curve.scalar_mul_mont(gen_m, na, &mut ops);
                let qb = curve.scalar_mul_mont(q_m, nb, &mut ops);
                lanes[w] = curve.add_mont(pa, qb, &mut ops);
                a_w[w] = na;
                b_w[w] = nb;
            }
        }
        if k_rec_opt.is_some() {
            break;
        }

        // Select branch per lane and execute single W=16 Montgomery-batched addition
        for w in 0..W {
            let x_tag = match lanes[w] {
                MontPoint::Affine(xm, _) => mf.from_mont(xm) as usize,
                MontPoint::Inf => w,
            };
            let br = ((x_tag ^ (x_tag >> 4) ^ (x_tag >> 8)).wrapping_add(perturb[w])) & (BRANCHES - 1);
            chosen[w] = br;
            deltas[w] = step_pts[br];
            a_w[w] = (a_w[w] + step_u[br]) % n;
            b_w[w] = (b_w[w] + step_v[br]) % n;
        }
        curve.batch_add_mont(&mut lanes, &deltas, &mut dens, &mut invs, &mut ops);
    }

    let verified = match k_rec_opt {
        Some(k) => curve.scalar_mul(curve.gen, k) == target_q,
        None => false,
    };

    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    SolverRun {
        arm,
        bits,
        stream,
        instance_idx,
        order: curve.order,
        verified,
        ops30: ops.ops30(),
        ops10: ops.ops10(),
        ops,
        wall_ms,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp_ec::generate_prime_order_curve;

    #[test]
    fn test_panel3_all_solvers_verify_exact() {
        let mut rng = SplitMix64::new(0x1122_3344);
        let curve = generate_prime_order_curve(12, &mut rng);
        let k_secret = 1 + rng.next_u32_range(curve.order - 2);
        let q = curve.scalar_mul(curve.gen, k_secret);
        let sq_pt = curve.scalar_mul(q, k_secret);
        let Point::Affine(exp_sq_x, _) = sq_pt else {
            panic!("expected affine square point");
        };

        let r1 = solve_ecdl_bivariate_interp(12, "A", 0, &curve, q);
        let r2 = solve_ecdh_square_interp(12, "A", 0, &curve, q, exp_sq_x);
        let r3 = solve_bsgs_plain(12, "A", 0, &curve, q);
        let r4 = solve_cyclefree_pollard_rho_w16(
            "cyclefree_pollard_rho_w16",
            12,
            "A",
            0,
            &curve,
            q,
            0xAAAA,
        );
        let r5 = solve_cyclefree_pollard_rho_w16(
            "cyclefree_pollard_rho_aa",
            12,
            "A",
            0,
            &curve,
            q,
            0xBBBB,
        );

        assert!(r1.verified, "ecdl interp failed");
        assert!(r2.verified, "ecdh interp failed");
        assert!(r3.verified, "bsgs failed");
        assert!(r4.verified, "rho_w16 failed");
        assert!(r5.verified, "rho_aa failed");
        assert!(r1.ops30 > r4.ops30 * 10);
    }
}
