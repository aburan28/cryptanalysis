//! Memory- and DP-charged Cheon r - 1, Cheon r + 1 (norm-1 torus T_2(F_r)),
//! supplied-input CRT composition, and H-AUXIN-a86953 dual-route arithmetic contract.

use std::collections::HashMap;

use crate::ec::{
    factor_u64, gcd_u64, isqrt_u64, mod_add, mod_inv, mod_mul, mod_pow, mod_sub, pippenger_msm,
    AffinePoint, Curve, FixedBaseComb, JacPoint, OpCounter, SplitMix64,
};

/// Find smallest multiplicative generator g of (Z/rZ)^*.
pub fn find_primitive_root(r: u64) -> u64 {
    let facs = factor_u64(r - 1);
    for g in 2..r {
        let mut ok = true;
        for &(q, _) in &facs {
            if mod_pow(g, (r - 1) / q, r) == 1 {
                ok = false;
                break;
            }
        }
        if ok {
            return g;
        }
    }
    panic!("no primitive root found for prime {r}");
}

/// Find smallest quadratic non-residue delta >= 2 modulo odd prime r.
pub fn find_non_residue(r: u64) -> u64 {
    let exp = (r - 1) / 2;
    for d in 2..r {
        if mod_pow(d, exp, r) == r - 1 {
            return d;
        }
    }
    panic!("no non-residue found mod {r}");
}

/// F_{r^2} = F_r[u] / (u^2 - delta) multiplication.
#[inline]
pub fn fq2_mul(a: (u64, u64), b: (u64, u64), delta: u64, r: u64) -> (u64, u64) {
    let re = mod_add(
        mod_mul(a.0, b.0, r),
        mod_mul(delta, mod_mul(a.1, b.1, r), r),
        r,
    );
    let im = mod_add(mod_mul(a.0, b.1, r), mod_mul(a.1, b.0, r), r);
    (re, im)
}

pub fn fq2_pow(mut base: (u64, u64), mut exp: u64, delta: u64, r: u64) -> (u64, u64) {
    let mut res = (1u64, 0u64);
    while exp > 0 {
        if (exp & 1) == 1 {
            res = fq2_mul(res, base, delta, r);
        }
        base = fq2_mul(base, base, delta, r);
        exp >>= 1;
    }
    res
}

/// Cayley map alpha(x) = (x + u) / (x - u) in the norm-1 torus T_2(F_r) of order r + 1.
pub fn torus_embed(x: u64, delta: u64, r: u64) -> (u64, u64) {
    let x2 = mod_mul(x, x, r);
    let den = mod_sub(x2, delta, r);
    let inv = mod_inv(den, r);
    let re = mod_mul(mod_add(x2, delta, r), inv, r);
    let im = mod_mul(mod_add(x, x, r), inv, r);
    (re, im)
}

/// Inverse Cayley map: from gamma = c0 + c1*u in T_2(F_r) \ {1} recover x = (c0 + 1)/c1.
pub fn torus_unembed(gamma: (u64, u64), r: u64) -> Option<u64> {
    if gamma.1 == 0 {
        if gamma.0 == r - 1 {
            return Some(0);
        }
        return None;
    }
    Some(mod_mul(mod_add(gamma.0, 1, r), mod_inv(gamma.1, r), r))
}

/// Find a generator zeta of the norm-1 torus T_2(F_r) of order r + 1.
pub fn find_torus_generator(r: u64, delta: u64) -> (u64, u64) {
    let facs = factor_u64(r + 1);
    for s in 1..r {
        let cand = torus_embed(s, delta, r);
        let mut ok = true;
        for &(q, _) in &facs {
            if fq2_pow(cand, (r + 1) / q, delta, r) == (1, 0) {
                ok = false;
                break;
            }
        }
        if ok {
            return cand;
        }
    }
    panic!("no torus generator found for r={r}");
}

/// Multiplicative BSGS: find k in [0, order) such that `[base_scalar^k mod r] base_pt == target_pt`.
/// Charges exact baby-step table bytes, comb bytes, lookups, and EC ops.
fn mult_bsgs_stage(
    curve: &Curve,
    base_pt: AffinePoint,
    target_pt: AffinePoint,
    base_scalar: u64,
    order: u64,
    is_stage2: bool,
    c: &mut OpCounter,
) -> Option<u64> {
    if order == 1 {
        return if base_pt == target_pt { Some(0) } else { None };
    }
    let r = curve.r;
    let r_bits = 64 - r.leading_zeros();
    let s = isqrt_u64(order) + 1;
    let comb_b = FixedBaseComb::build(curve, base_pt, r_bits, c);
    let comb_t = FixedBaseComb::build(curve, target_pt, r_bits, c);
    let base_mem = comb_b.memory_bytes() + comb_t.memory_bytes();

    let inv_sc = mod_inv(base_scalar, r);
    let mut table: HashMap<(u64, u64), u64> = HashMap::with_capacity(s as usize);

    // Baby steps in batches of 16: B_j = [inv_sc^j] target_pt
    const W: usize = 16;
    let mut cur_sc = 1u64;
    let mut j = 0u64;
    while j < s {
        let chunk = (s - j).min(W as u64) as usize;
        let mut jac_batch = Vec::with_capacity(chunk);
        for _ in 0..chunk {
            jac_batch.push(comb_t.mul_jac(curve, cur_sc, c));
            cur_sc = mod_mul(cur_sc, inv_sc, r);
        }
        let aff_batch = curve.batch_jac_to_affine(&jac_batch, c);
        for (off, pt) in aff_batch.into_iter().enumerate() {
            table.entry((pt.x, pt.y)).or_insert(j + off as u64);
        }
        if is_stage2 {
            c.stage2_steps += chunk as u64;
        } else {
            c.stage1_steps += chunk as u64;
        }
        j += chunk as u64;
    }
    c.record_memory(table.len(), base_mem + table.len() * 32);

    // Giant steps in batches of 16: G_i = [(base_scalar^s)^i] base_pt
    let giant_step = mod_pow(base_scalar, s, r);
    let mut cur_g = 1u64;
    let mut i = 0u64;
    while i <= s {
        let chunk = (s + 1 - i).min(W as u64) as usize;
        let mut jac_batch = Vec::with_capacity(chunk);
        for _ in 0..chunk {
            jac_batch.push(comb_b.mul_jac(curve, cur_g, c));
            cur_g = mod_mul(cur_g, giant_step, r);
        }
        let aff_batch = curve.batch_jac_to_affine(&jac_batch, c);
        for (off, pt) in aff_batch.into_iter().enumerate() {
            c.table_lookups += 1;
            if let Some(&jj) = table.get(&(pt.x, pt.y)) {
                let cand = ((i + off as u64) * s + jj) % order;
                if is_stage2 {
                    c.stage2_steps += (off + 1) as u64;
                } else {
                    c.stage1_steps += (off + 1) as u64;
                }
                return Some(cand);
            }
        }
        if is_stage2 {
            c.stage2_steps += chunk as u64;
        } else {
            c.stage1_steps += chunk as u64;
        }
        i += chunk as u64;
    }
    None
}

/// Parallel `W = 16` Distinguished-Point (DP) tame-wild collision walk for Cheon r - 1 Stage 1:
/// finds `k0 in [0, m)` such that `[g1^k0 mod r] P == Q_d`.
fn mult_dp_stage1(
    curve: &Curve,
    q_d: AffinePoint,
    g1: u64,
    m: u64,
    seed: u64,
    c: &mut OpCounter,
) -> Option<u64> {
    if m == 1 {
        return Some(0);
    }
    const W: usize = 16;
    const JUMPS: usize = 32;
    let r = curve.r;
    let r_bits = 64 - r.leading_zeros();
    let sqrt_m = isqrt_u64(m).max(4);
    // Choose DP rate so expected stored DPs ~ 32..64 (much smaller memory than BSGS sqrt(m))
    // while keeping W=16 tail overhead small.
    let target_rate = (sqrt_m / 32).max(1);
    let dp_bits = (63 - target_rate.leading_zeros()).min(8);
    let dp_mask = (1u64 << dp_bits) - 1;
    let cycle_limit = 24 * (1u64 << dp_bits);
    let max_rounds = 16 * (sqrt_m / W as u64 + 32);

    let mut rng = SplitMix64::new(seed);
    let comb_p = FixedBaseComb::build(curve, curve.gen, r_bits, c);
    let comb_qd = FixedBaseComb::build(curve, q_d, r_bits, c);

    // Precompute 32 multiplicative jumps c_t = g1^{e_t} mod r
    let mut jump_exp = [0u64; JUMPS];
    let mut jump_sc = [0u64; JUMPS];
    for t in 0..JUMPS {
        let e = 1 + rng.next_range(m - 1);
        jump_exp[t] = e;
        jump_sc[t] = mod_pow(g1, e, r);
    }
    let base_mem = comb_p.memory_bytes() + comb_qd.memory_bytes() + JUMPS * 16;
    let mut dp_table: HashMap<(u64, u64), (u8, u64)> = HashMap::new();

    for _attempt in 0..4 {
        let mut pts = [AffinePoint::INF; W];
        let mut exps = [0u64; W];
        let mut sides = [0u8; W];
        let mut since_dp = [0u64; W];
        let mut init_jac = Vec::with_capacity(W);
        for l in 0..W {
            sides[l] = if l < W / 2 { 0 } else { 1 };
            exps[l] = rng.next_range(m);
            let sc = mod_pow(g1, exps[l], r);
            let jp = if sides[l] == 0 {
                comb_p.mul_jac(curve, sc, c)
            } else {
                comb_qd.mul_jac(curve, sc, c)
            };
            init_jac.push(jp);
        }
        let init_aff = curve.batch_jac_to_affine(&init_jac, c);
        pts.copy_from_slice(&init_aff);

        for _round in 0..max_rounds {
            let mut next_jac = Vec::with_capacity(W);
            for l in 0..W {
                let t = (pts[l].x as usize) & (JUMPS - 1);
                exps[l] = mod_add(exps[l], jump_exp[t], m);
                next_jac.push(curve.scalar_mul_jac(jump_sc[t], pts[l], c));
                since_dp[l] += 1;
            }
            let next_aff = curve.batch_jac_to_affine(&next_jac, c);
            pts.copy_from_slice(&next_aff);
            c.stage1_steps += W as u64;

            for l in 0..W {
                if (pts[l].x & dp_mask) == 0 {
                    since_dp[l] = 0;
                    c.table_lookups += 1;
                    let key = (pts[l].x, pts[l].y);
                    if let Some(&(prev_side, prev_exp)) = dp_table.get(&key) {
                        if prev_side != sides[l] {
                            let (tame_exp, wild_exp) = if prev_side == 0 {
                                (prev_exp, exps[l])
                            } else {
                                (exps[l], prev_exp)
                            };
                            let k0 = mod_sub(tame_exp, wild_exp, m);
                            let check = comb_p.mul_affine(curve, mod_pow(g1, k0, r), c);
                            if check == q_d {
                                c.record_memory(dp_table.len(), base_mem + dp_table.len() * 32);
                                return Some(k0);
                            }
                        }
                        // Same-side collision: re-randomize lane
                        exps[l] = rng.next_range(m);
                        let sc = mod_pow(g1, exps[l], r);
                        pts[l] = if sides[l] == 0 {
                            comb_p.mul_affine(curve, sc, c)
                        } else {
                            comb_qd.mul_affine(curve, sc, c)
                        };
                    } else {
                        dp_table.insert(key, (sides[l], exps[l]));
                        c.dp_stored += 1;
                        c.record_memory(dp_table.len(), base_mem + dp_table.len() * 32);
                    }
                } else if since_dp[l] > cycle_limit {
                    exps[l] = rng.next_range(m);
                    let sc = mod_pow(g1, exps[l], r);
                    pts[l] = if sides[l] == 0 {
                        comb_p.mul_affine(curve, sc, c)
                    } else {
                        comb_qd.mul_affine(curve, sc, c)
                    };
                    since_dp[l] = 0;
                }
            }
        }
        dp_table.clear();
    }
    None
}

/// Cheon r - 1 solver (Stage 1 = parallel DP collision search OR BSGS, Stage 2 = BSGS).
#[allow(clippy::too_many_arguments)]
pub fn cheon_rm1_solve(
    curve: &Curve,
    g: u64,
    q_pt: AffinePoint,
    q_d: AffinePoint,
    d: u64,
    use_dp_stage1: bool,
    seed: u64,
    c: &mut OpCounter,
) -> Option<u64> {
    let r = curve.r;
    assert_eq!((r - 1) % d, 0, "d must divide r - 1");
    let m = (r - 1) / d;
    let g1 = mod_pow(g, d, r);

    let k0 = if use_dp_stage1 {
        mult_dp_stage1(curve, q_d, g1, m, seed, c)?
    } else {
        mult_bsgs_stage(curve, curve.gen, q_d, g1, m, false, c)?
    };

    // Stage 2: find k1 in [0, d) such that [(g^m)^k1] ([g^k0] P) == Q
    let p0 = curve.scalar_mul(mod_pow(g, k0, r), curve.gen, c);
    let h = mod_pow(g, m, r);
    let k1 = mult_bsgs_stage(curve, p0, q_pt, h, d, true, c)?;
    let k = k0 + k1 * m;
    Some(mod_pow(g, k, r))
}

/// Supplied-input CRT composition for two coprime divisors `d1, d2 | (r - 1)`:
/// Given `Q = [x]P`, `Q_{d1} = [x^{d1}]P`, `Q_{d2} = [x^{d2}]P`, `Q_{d1*d2} = [x^{d1*d2}]P`,
/// Stage 1 recovers `k0 = k mod (r-1)/(d1*d2)`, Stage 2a recovers `u mod d1` from `Q_{d2}`,
/// Stage 2b recovers `u mod d2` from `Q_{d1}`, and exact CRT combines `(u1, u2)` into `u mod (d1*d2)`.
#[allow(clippy::too_many_arguments)]
pub fn cheon_rm1_crt_solve(
    curve: &Curve,
    g: u64,
    q_d1: AffinePoint,
    q_d2: AffinePoint,
    q_d12: AffinePoint,
    d1: u64,
    d2: u64,
    seed: u64,
    c: &mut OpCounter,
) -> Option<u64> {
    let r = curve.r;
    assert_eq!(gcd_u64(d1, d2), 1, "d1 and d2 must be coprime");
    let d12 = d1 * d2;
    assert_eq!((r - 1) % d12, 0, "d1*d2 must divide r - 1");
    let m = (r - 1) / d12;

    // Stage 1: parallel DP collision search on Q_{d1*d2} of subgroup order m = (r-1)/(d1*d2)
    let g12 = mod_pow(g, d12, r);
    let k0 = mult_dp_stage1(curve, q_d12, g12, m, seed, c)?;

    // Stage 2a: recover u1 = u mod d1 from Q_{d2} = [g^{d2*k0} * (g^{d2*m})^{u1}] P
    let base_a = curve.scalar_mul(mod_pow(g, (d2 * k0) % (r - 1), r), curve.gen, c);
    let h1 = mod_pow(g, d2 * m, r); // multiplicative order d1
    let u1 = mult_bsgs_stage(curve, base_a, q_d2, h1, d1, true, c)?;

    // Stage 2b: recover u2 = u mod d2 from Q_{d1} = [g^{d1*k0} * (g^{d1*m})^{u2}] P
    let base_b = curve.scalar_mul(mod_pow(g, (d1 * k0) % (r - 1), r), curve.gen, c);
    let h2 = mod_pow(g, d1 * m, r); // multiplicative order d2
    let u2 = mult_bsgs_stage(curve, base_b, q_d1, h2, d2, true, c)?;

    // Exact CRT recombination: u == u1 (mod d1) and u == u2 (mod d2)
    let inv_d1_mod_d2 = mod_inv(d1 % d2, d2);
    let diff = mod_sub(u2, u1 % d2, d2);
    let t = mod_mul(diff, inv_d1_mod_d2, d2);
    let u = u1 + d1 * t;
    let k = k0 + m * u;
    Some(mod_pow(g, k, r))
}

/// Build Cheon r + 1 torus points P0 = [(x^2 - delta)^d] P, P_U = [U(x)] P, P_V = [V(x)] P
/// from supplied consecutive auxiliary inputs `aux_pts[i] = [x^i] P` for `i = 0..=2d`.
fn cheon_rp1_preprocess(
    curve: &Curve,
    aux_pts: &[AffinePoint],
    d: u64,
    delta: u64,
    c: &mut OpCounter,
) -> (AffinePoint, AffinePoint, AffinePoint) {
    let r = curve.r;
    let r_bits = 64 - r.leading_zeros();
    let deg = (2 * d) as usize;
    assert_eq!(aux_pts.len(), deg + 1);

    // Precompute factorials mod r up to 2d
    let mut fact = vec![1u64; deg + 1];
    for i in 1..=deg {
        fact[i] = mod_mul(fact[i - 1], i as u64, r);
    }
    let mut inv_fact = vec![1u64; deg + 1];
    inv_fact[deg] = mod_inv(fact[deg], r);
    for i in (1..=deg).rev() {
        inv_fact[i - 1] = mod_mul(inv_fact[i], i as u64, r);
    }
    let binom = |n: usize, k: usize| -> u64 {
        mod_mul(fact[n], mod_mul(inv_fact[k], inv_fact[n - k], r), r)
    };

    // W(X) = (X^2 - delta)^d = sum_{j=0..=d} C(d, j) * (-delta)^j * X^{2*(d - j)}
    let neg_delta = mod_sub(0, delta, r);
    let mut w_scalars = Vec::with_capacity(d as usize + 1);
    let mut w_points = Vec::with_capacity(d as usize + 1);
    let mut pow_nd = 1u64;
    for j in 0..=(d as usize) {
        let coeff = mod_mul(binom(d as usize, j), pow_nd, r);
        w_scalars.push(coeff);
        w_points.push(aux_pts[2 * (d as usize - j)]);
        pow_nd = mod_mul(pow_nd, neg_delta, r);
    }

    // (X + u)^{2d} = U(X) + V(X) u:
    // U(X) = sum_{j=0..=d} C(2d, 2j) * delta^j * X^{2*(d - j)}
    // V(X) = sum_{j=0..d}  C(2d, 2j+1) * delta^j * X^{2*(d - j) - 1}
    let mut u_scalars = Vec::with_capacity(d as usize + 1);
    let mut u_points = Vec::with_capacity(d as usize + 1);
    let mut v_scalars = Vec::with_capacity(d as usize);
    let mut v_points = Vec::with_capacity(d as usize);
    let mut pow_d = 1u64;
    for j in 0..=(d as usize) {
        let uc = mod_mul(binom(deg, 2 * j), pow_d, r);
        u_scalars.push(uc);
        u_points.push(aux_pts[deg - 2 * j]);
        if j < d as usize {
            let vc = mod_mul(binom(deg, 2 * j + 1), pow_d, r);
            v_scalars.push(vc);
            v_points.push(aux_pts[deg - 2 * j - 1]);
        }
        pow_d = mod_mul(pow_d, delta, r);
    }

    let p0 = pippenger_msm(curve, &w_scalars, &w_points, r_bits, c);
    let pu = pippenger_msm(curve, &u_scalars, &u_points, r_bits, c);
    let pv = pippenger_msm(curve, &v_scalars, &v_points, r_bits, c);
    c.preprocess_steps += 2 * d;
    // Charge memory for storing the 2d + 1 supplied auxiliary points
    c.record_memory(deg + 1, (deg + 1) * 16);
    (p0, pu, pv)
}

/// Torus Stage 1 BSGS: find `k0 in [0, m)` such that `alpha(x)^d == zeta1^k0`.
#[allow(clippy::too_many_arguments)]
fn torus_bsgs_stage1(
    curve: &Curve,
    p0: AffinePoint,
    pu: AffinePoint,
    pv: AffinePoint,
    zeta1: (u64, u64),
    m: u64,
    delta: u64,
    c: &mut OpCounter,
) -> Option<u64> {
    if p0 == pu && pv.inf {
        return Some(0);
    }
    let r = curve.r;
    let r_bits = 64 - r.leading_zeros();
    let s = isqrt_u64(m) + 1;
    let comb_p0 = FixedBaseComb::build(curve, p0, r_bits, c);
    let comb_pu = FixedBaseComb::build(curve, pu, r_bits, c);
    let comb_pv = FixedBaseComb::build(curve, pv, r_bits, c);
    let base_mem = comb_p0.memory_bytes() + comb_pu.memory_bytes() + comb_pv.memory_bytes();

    // Baby steps: B_j = [h0] P_U + [delta*h1] P_V for zeta1^j = (h0, h1)
    const W: usize = 16;
    let mut table: HashMap<(u64, u64), u64> = HashMap::with_capacity(s as usize);
    let mut cur = (1u64, 0u64);
    let mut j = 0u64;
    while j < s {
        let chunk = (s - j).min(W as u64) as usize;
        let mut jac_batch = Vec::with_capacity(chunk);
        for _ in 0..chunk {
            let j1 = comb_pu.mul_jac(curve, cur.0, c);
            let j2 = comb_pv.mul_jac(curve, mod_mul(delta, cur.1, r), c);
            jac_batch.push(curve.jac_add(j1, j2, c));
            cur = fq2_mul(cur, zeta1, delta, r);
        }
        let aff_batch = curve.batch_jac_to_affine(&jac_batch, c);
        for (off, pt) in aff_batch.into_iter().enumerate() {
            table.entry((pt.x, pt.y)).or_insert(j + off as u64);
        }
        c.stage1_steps += chunk as u64;
        j += chunk as u64;
    }
    c.record_memory(table.len(), base_mem + table.len() * 32);

    // Giant steps: G_i = [g0] P_0 for zeta1^{i*s} = (g0, g1)
    let giant = fq2_pow(zeta1, s, delta, r);
    let mut cur_g = (1u64, 0u64);
    let mut i = 0u64;
    while i <= s {
        let chunk = (s + 1 - i).min(W as u64) as usize;
        let mut jac_batch = Vec::with_capacity(chunk);
        let mut gs = Vec::with_capacity(chunk);
        for _ in 0..chunk {
            jac_batch.push(comb_p0.mul_jac(curve, cur_g.0, c));
            gs.push(cur_g);
            cur_g = fq2_mul(cur_g, giant, delta, r);
        }
        let aff_batch = curve.batch_jac_to_affine(&jac_batch, c);
        for (off, pt) in aff_batch.into_iter().enumerate() {
            c.table_lookups += 1;
            if let Some(&jj) = table.get(&(pt.x, pt.y)) {
                let g_el = gs[off];
                let h_el = fq2_pow(zeta1, jj, delta, r);
                let im_g = comb_p0.mul_affine(curve, g_el.1, c);
                let im_b = curve.jac_to_affine(
                    curve.jac_add(
                        comb_pu.mul_jac(curve, h_el.1, c),
                        comb_pv.mul_jac(curve, h_el.0, c),
                        c,
                    ),
                    c,
                );
                let is_val = ((i + off as u64) * s) % m;
                if im_g == im_b {
                    c.stage1_steps += (off + 1) as u64;
                    return Some(mod_sub(is_val, jj % m, m));
                } else if im_g == curve.neg_affine(im_b) {
                    c.stage1_steps += (off + 1) as u64;
                    let neg_is = mod_sub(0, is_val, m);
                    return Some(mod_sub(neg_is, jj % m, m));
                }
            }
        }
        c.stage1_steps += chunk as u64;
        i += chunk as u64;
    }
    None
}

/// Torus Stage 1 Parallel Distinguished-Point (DP) collision walk on (R0, R1) in G x G.
#[allow(clippy::too_many_arguments)]
fn torus_dp_stage1(
    curve: &Curve,
    p0: AffinePoint,
    pu: AffinePoint,
    pv: AffinePoint,
    zeta1: (u64, u64),
    m: u64,
    delta: u64,
    seed: u64,
    c: &mut OpCounter,
) -> Option<u64> {
    if p0 == pu && pv.inf {
        return Some(0);
    }
    const W: usize = 16;
    const JUMPS: usize = 32;
    let r = curve.r;
    let r_bits = 64 - r.leading_zeros();
    let sqrt_m = isqrt_u64(m).max(4);
    let target_rate = (sqrt_m / 32).max(1);
    let dp_bits = (63 - target_rate.leading_zeros()).min(8);
    let dp_mask = (1u64 << dp_bits) - 1;
    let cycle_limit = 24 * (1u64 << dp_bits);
    let max_rounds = 16 * (sqrt_m / W as u64 + 32);

    let mut rng = SplitMix64::new(seed);
    let comb_p0 = FixedBaseComb::build(curve, p0, r_bits, c);
    let comb_pu = FixedBaseComb::build(curve, pu, r_bits, c);
    let comb_pv = FixedBaseComb::build(curve, pv, r_bits, c);

    let mut jump_exp = [0u64; JUMPS];
    let mut jump_eta = [(0u64, 0u64); JUMPS];
    for t in 0..JUMPS {
        let e = 1 + rng.next_range(m - 1);
        jump_exp[t] = e;
        jump_eta[t] = fq2_pow(zeta1, e, delta, r);
    }
    let base_mem =
        comb_p0.memory_bytes() + comb_pu.memory_bytes() + comb_pv.memory_bytes() + JUMPS * 24;
    let mut dp_table: HashMap<(u64, u64, u64, u64), (u8, u64)> = HashMap::new();

    let spawn_lane = |side: u8, exp: u64, c: &mut OpCounter| -> (JacPoint, JacPoint) {
        let el = fq2_pow(zeta1, exp, delta, r);
        if side == 0 {
            (comb_p0.mul_jac(curve, el.0, c), comb_p0.mul_jac(curve, el.1, c))
        } else {
            let r0 = curve.jac_add(
                comb_pu.mul_jac(curve, el.0, c),
                comb_pv.mul_jac(curve, mod_mul(delta, el.1, r), c),
                c,
            );
            let r1 = curve.jac_add(
                comb_pu.mul_jac(curve, el.1, c),
                comb_pv.mul_jac(curve, el.0, c),
                c,
            );
            (r0, r1)
        }
    };

    for _attempt in 0..4 {
        let mut r0_arr = [AffinePoint::INF; W];
        let mut r1_arr = [AffinePoint::INF; W];
        let mut exps = [0u64; W];
        let mut sides = [0u8; W];
        let mut since_dp = [0u64; W];

        let mut init_jac = Vec::with_capacity(2 * W);
        for l in 0..W {
            sides[l] = if l < W / 2 { 0 } else { 1 };
            exps[l] = rng.next_range(m);
            let (j0, j1) = spawn_lane(sides[l], exps[l], c);
            init_jac.push(j0);
            init_jac.push(j1);
        }
        let init_aff = curve.batch_jac_to_affine(&init_jac, c);
        for l in 0..W {
            r0_arr[l] = init_aff[2 * l];
            r1_arr[l] = init_aff[2 * l + 1];
        }

        for _round in 0..max_rounds {
            let mut next_jac = Vec::with_capacity(2 * W);
            for l in 0..W {
                let t = ((r0_arr[l].x ^ r1_arr[l].x) as usize) & (JUMPS - 1);
                exps[l] = mod_add(exps[l], jump_exp[t], m);
                let (ut, vt) = jump_eta[t];
                // Exact torus multiplication: R0' = [ut]R0 + [delta*vt]R1, R1' = [vt]R0 + [ut]R1
                let dvt = mod_mul(delta, vt, r);
                let n0 = curve.jac_add(
                    curve.scalar_mul_jac(ut, r0_arr[l], c),
                    curve.scalar_mul_jac(dvt, r1_arr[l], c),
                    c,
                );
                let n1 = curve.jac_add(
                    curve.scalar_mul_jac(vt, r0_arr[l], c),
                    curve.scalar_mul_jac(ut, r1_arr[l], c),
                    c,
                );
                next_jac.push(n0);
                next_jac.push(n1);
                since_dp[l] += 1;
            }
            let next_aff = curve.batch_jac_to_affine(&next_jac, c);
            for l in 0..W {
                r0_arr[l] = next_aff[2 * l];
                r1_arr[l] = next_aff[2 * l + 1];
            }
            c.stage1_steps += W as u64;

            for l in 0..W {
                if (r0_arr[l].x & dp_mask) == 0 {
                    since_dp[l] = 0;
                    c.table_lookups += 1;
                    let key = (r0_arr[l].x, r0_arr[l].y, r1_arr[l].x, r1_arr[l].y);
                    if let Some(&(prev_side, prev_exp)) = dp_table.get(&key) {
                        if prev_side != sides[l] {
                            let (tame_exp, wild_exp) = if prev_side == 0 {
                                (prev_exp, exps[l])
                            } else {
                                (exps[l], prev_exp)
                            };
                            let k0 = mod_sub(tame_exp, wild_exp, m);
                            let el = fq2_pow(zeta1, k0, delta, r);
                            let chk0 = comb_p0.mul_affine(curve, el.0, c);
                            let chk1 = comb_p0.mul_affine(curve, el.1, c);
                            if chk0 == pu && chk1 == pv {
                                c.record_memory(dp_table.len(), base_mem + dp_table.len() * 48);
                                return Some(k0);
                            }
                        }
                        exps[l] = rng.next_range(m);
                        let (j0, j1) = spawn_lane(sides[l], exps[l], c);
                        let pair = curve.batch_jac_to_affine(&[j0, j1], c);
                        r0_arr[l] = pair[0];
                        r1_arr[l] = pair[1];
                    } else {
                        dp_table.insert(key, (sides[l], exps[l]));
                        c.dp_stored += 1;
                        c.record_memory(dp_table.len(), base_mem + dp_table.len() * 48);
                    }
                } else if since_dp[l] > cycle_limit {
                    exps[l] = rng.next_range(m);
                    let (j0, j1) = spawn_lane(sides[l], exps[l], c);
                    let pair = curve.batch_jac_to_affine(&[j0, j1], c);
                    r0_arr[l] = pair[0];
                    r1_arr[l] = pair[1];
                    since_dp[l] = 0;
                }
            }
        }
        dp_table.clear();
    }
    None
}

/// Cheon r + 1 solver (norm-1 torus T_2(F_r), supplied `aux_pts[i] = [x^i]P` for `i = 0..=2d`).
#[allow(clippy::too_many_arguments)]
pub fn cheon_rp1_solve(
    curve: &Curve,
    delta: u64,
    zeta: (u64, u64),
    q_pt: AffinePoint,
    aux_pts: &[AffinePoint],
    d: u64,
    use_dp_stage1: bool,
    seed: u64,
    c: &mut OpCounter,
) -> Option<u64> {
    let r = curve.r;
    assert_eq!((r + 1) % d, 0, "d must divide r + 1");
    let m = (r + 1) / d;
    let zeta1 = fq2_pow(zeta, d, delta, r);

    let (p0, pu, pv) = cheon_rp1_preprocess(curve, aux_pts, d, delta, c);
    let k0 = if use_dp_stage1 {
        torus_dp_stage1(curve, p0, pu, pv, zeta1, m, delta, seed, c)?
    } else {
        torus_bsgs_stage1(curve, p0, pu, pv, zeta1, m, delta, c)?
    };

    // Stage 2: iterate k1 in 0..d in F_{r^2} and test [x_cand] P == Q in batches of 16
    let r_bits = 64 - r.leading_zeros();
    let comb_p = FixedBaseComb::build(curve, curve.gen, r_bits, c);
    let step = fq2_pow(zeta, m, delta, r);
    let mut gamma = fq2_pow(zeta, k0, delta, r);
    const W: usize = 16;
    let mut k1 = 0u64;
    while k1 < d {
        let chunk = (d - k1).min(W as u64) as usize;
        let mut cands = Vec::with_capacity(chunk);
        let mut jacs = Vec::with_capacity(chunk);
        for _ in 0..chunk {
            if let Some(xc) = torus_unembed(gamma, r) {
                cands.push(xc);
                jacs.push(comb_p.mul_jac(curve, xc, c));
            }
            gamma = fq2_mul(gamma, step, delta, r);
        }
        let affs = curve.batch_jac_to_affine(&jacs, c);
        for (off, &pt) in affs.iter().enumerate() {
            if pt == q_pt {
                c.stage2_steps += (off + 1) as u64;
                return Some(cands[off]);
            }
        }
        c.stage2_steps += chunk as u64;
        k1 += chunk as u64;
    }
    None
}

/// Exact dual-route integer arithmetic contract for H-AUXIN-a86953 (EXP-AUXIN-25a29a):
/// 56-bit r, divisor d = 65536. Two independent routes must agree identically on all values.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HAuxinA86953Contract {
    pub bits: u64,
    pub divisor: u64,
    pub sqrt_d: u64,
    pub stage2_steps: u64,
    pub stage2_power: u32,
    pub stage1_steps: u64,
    pub pow_excess: u64,
    pub pow_short: u64,
    pub g84_num: u64,
    pub g84_den: u64,
    pub g84_over_2: u64,
    pub g84_under_12_5: u64,
    pub g7_num: u64,
    pub g7_den: u64,
    pub g7_over_24: u64,
    pub null_excess_13: u64,
    pub null_short_half: u64,
    pub routes_agree: bool,
}

pub fn verify_h_auxin_a86953_dual_route() -> HAuxinA86953Contract {
    // Route A: direct cross-multiplication
    let bits = 56u64;
    let divisor = 65536u64;
    let sqrt_d = isqrt_u64(divisor);
    let stage2_steps = 2 * sqrt_d;
    let stage2_power = stage2_steps.trailing_zeros();
    let stage1_steps = (5u64 * (1u64 << 20)) / 4; // 5/4 * 2^20 = 1310720
    let pow5_10 = 5u64.pow(10);
    let pow4_10 = 4u64.pow(10);
    let pow_excess = pow5_10 - 8 * pow4_10;
    let pow_short = 16 * pow4_10 - pow5_10;
    // 0.936 = 117/125, gain = (117/125) * 256 / ((5/4) * c_step) = (117 * 256 * 4) / (625 * c_step)
    // At c_step = 84 (double-and-add at 56 bits): (117*1024)/(625*84) = (39*256)/(625*7) = 9984 / 4375
    let g84_num_raw = 117u64 * 256 * 4;
    let g84_den_raw = 625u64 * 84;
    let g84_gcd = gcd_u64(g84_num_raw, g84_den_raw);
    let g84_num = g84_num_raw / g84_gcd;
    let g84_den = g84_den_raw / g84_gcd;
    let g84_over_2 = g84_num - 2 * g84_den;
    let g84_under_12_5 = (12 * g84_den - 5 * g84_num) / 5;
    // At c_step = 7 (width-8 at 56 bits): 12 * g84 = 119808 / 4375
    let g7_num_raw = 117u64 * 256 * 4;
    let g7_den_raw = 625u64 * 7;
    let g7_gcd = gcd_u64(g7_num_raw, g7_den_raw);
    let g7_num = g7_num_raw / g7_gcd;
    let g7_den = g7_den_raw / g7_gcd;
    let g7_over_24 = g7_num - 24 * g7_den;
    let null_excess_13 = 4_380_480_000u64 - 3_234_765_625u64;
    let null_short_half = 19_140_625u64 - 1_752_192u64;

    // Route B: independent reduced-fraction reconstruction
    let b_stage2 = 1u64 << 9;
    let b_pow_excess = (1u64..=10).fold(1u64, |acc, _| acc * 5) - (1u64 << 23);
    let b_pow_short = (1u64 << 24) - (1u64..=10).fold(1u64, |acc, _| acc * 5);
    let b_g84_num = 39u64 * 256;
    let b_g84_den = 625u64 * 7;
    let b_g7_num = 12 * b_g84_num;
    let b_null_13 = 1_145_714_375u64;
    let b_null_half = 17_388_433u64;

    let routes_agree = sqrt_d == 256
        && stage2_steps == 512
        && stage2_steps == b_stage2
        && stage2_power == 9
        && stage1_steps == 1_310_720
        && pow_excess == 1_377_017
        && pow_excess == b_pow_excess
        && pow_short == 7_011_591
        && pow_short == b_pow_short
        && g84_num == 9_984
        && g84_den == 4_375
        && g84_num == b_g84_num
        && g84_den == b_g84_den
        && g84_over_2 == 1_234
        && g84_under_12_5 == 516
        && g7_num == 119_808
        && g7_den == 4_375
        && g7_num == b_g7_num
        && g7_over_24 == 14_808
        && null_excess_13 == b_null_13
        && null_short_half == b_null_half;

    HAuxinA86953Contract {
        bits,
        divisor,
        sqrt_d,
        stage2_steps,
        stage2_power,
        stage1_steps,
        pow_excess,
        pow_short,
        g84_num,
        g84_den,
        g84_over_2,
        g84_under_12_5,
        g7_num,
        g7_den,
        g7_over_24,
        null_excess_13,
        null_short_half,
        routes_agree,
    }
}
