//! Live sub-rho L_p[1/2] index-calculus solvers and matched W = 16 Pollard rho
//! baselines for both genus-0 Ritt classes:
//!   1. Chebyshev / Dickson D_k(x, 1) -> T_2(F_p) Z[i] Gauss-lattice index calculus
//!   2. Power maps x^k -> F_p^* rational index calculus

use crate::arith::{
    dickson_d1, gauss_reduce_torus_lattice, is_prime_u64, mod_add, mod_inv, mod_mul, mod_neg,
    mod_pow, mod_sqrt, mod_sub, Fp2, SplitMix64,
};

/// Sparse row over F_n: sorted (col_idx, coeff_mod_n) pairs + rhs_mod_n.
#[derive(Clone, Debug)]
struct SparseRow {
    entries: Vec<(usize, u64)>,
    rhs: u64,
}

fn sparse_elim_solve(n_cols: usize, rows: &[SparseRow], modulus: u64) -> Option<(Vec<u64>, u64)> {
    let mut ordered: Vec<&SparseRow> = rows.iter().collect();
    ordered.sort_by_key(|r| r.entries.len());
    let mut pivots: Vec<Option<SparseRow>> = vec![None; n_cols];
    let mut rank = 0usize;
    let mut la_ops = 0u64;

    for orig in ordered {
        let mut cur = orig.entries.clone();
        let mut rhs = orig.rhs % modulus;
        while let Some(&(col, coeff)) = cur.first() {
            if let Some(ref piv) = pivots[col] {
                // piv has leading coeff 1 at `col`.
                let factor = coeff;
                rhs = mod_sub(rhs, mod_mul(factor, piv.rhs, modulus), modulus);
                la_ops += 1;
                let mut merged: Vec<(usize, u64)> = Vec::with_capacity(cur.len() + piv.entries.len());
                let mut i = 0usize;
                let mut j = 0usize;
                while i < cur.len() && j < piv.entries.len() {
                    let (ci, vi) = cur[i];
                    let (cj, vj) = piv.entries[j];
                    if ci < cj {
                        merged.push((ci, vi));
                        i += 1;
                    } else if cj < ci {
                        let nv = mod_neg(mod_mul(factor, vj, modulus), modulus);
                        la_ops += 1;
                        if nv != 0 {
                            merged.push((cj, nv));
                        }
                        j += 1;
                    } else {
                        let nv = mod_sub(vi, mod_mul(factor, vj, modulus), modulus);
                        la_ops += 1;
                        if nv != 0 {
                            merged.push((ci, nv));
                        }
                        i += 1;
                        j += 1;
                    }
                }
                while i < cur.len() {
                    merged.push(cur[i]);
                    i += 1;
                }
                while j < piv.entries.len() {
                    let (cj, vj) = piv.entries[j];
                    let nv = mod_neg(mod_mul(factor, vj, modulus), modulus);
                    la_ops += 1;
                    if nv != 0 {
                        merged.push((cj, nv));
                    }
                    j += 1;
                }
                cur = merged;
            } else {
                let inv_c = mod_inv(coeff, modulus)?;
                for (_, v) in &mut cur {
                    *v = mod_mul(*v, inv_c, modulus);
                    la_ops += 1;
                }
                rhs = mod_mul(rhs, inv_c, modulus);
                la_ops += 1;
                pivots[col] = Some(SparseRow { entries: cur, rhs });
                rank += 1;
                break;
            }
        }
        if rank == n_cols {
            break;
        }
    }

    if rank < n_cols {
        return None;
    }

    // Back-substitution
    let mut sol = vec![0u64; n_cols];
    for col in (0..n_cols).rev() {
        let piv = pivots[col].as_ref()?;
        let mut val = piv.rhs;
        for &(c2, v2) in piv.entries.iter().skip(1) {
            val = mod_sub(val, mod_mul(v2, sol[c2], modulus), modulus);
            la_ops += 1;
        }
        sol[col] = val;
    }
    Some((sol, la_ops))
}

/// Gaussian split prime q == 1 (mod 4) with pi_q = x_q + y_q*i, y_q == x_q*r_q (mod q).
#[derive(Clone, Copy, Debug)]
struct GaussianFbPrime {
    q: u64,
    r_q: u64,
    phi4: Fp2,
}

fn build_gaussian_fb(bound: u64, p: u64) -> Vec<GaussianFbPrime> {
    let mut fb = Vec::new();
    for q in 5..=bound {
        if q % 4 != 1 || !is_prime_u64(q) {
            continue;
        }
        let r_q = mod_sqrt(q - 1, q).expect("sqrt(-1) exists mod q == 1 (mod 4)");
        let r_q = r_q.min(q - r_q);
        // Find x_q^2 + y_q^2 = q with y_q == x_q * r_q (mod q).
        let mut pi = None;
        let lim = (q as f64).sqrt() as u64;
        for x in 1..=lim {
            let rem = q - x * x;
            let y = (rem as f64).sqrt().round() as u64;
            if y > 0 && y * y == rem {
                if mod_mul(x, r_q, q) == y % q {
                    pi = Some((x, y));
                } else {
                    pi = Some((x, q - y)); // represents x - y*i -> use mod p directly below
                }
                break;
            }
        }
        let (x_q, y_q_mod_q) = pi.expect("Fermat two-square representation exists");
        let y_signed_p = if y_q_mod_q <= lim {
            y_q_mod_q % p
        } else {
            mod_neg((q - y_q_mod_q) % p, p)
        };
        let z = Fp2::new(x_q % p, y_signed_p, p);
        if let Some(phi) = z.torus_phi(p) {
            let phi2 = phi.mul(phi, p);
            let phi4 = phi2.mul(phi2, p);
            fb.push(GaussianFbPrime { q, r_q, phi4 });
        }
    }
    fb
}

/// Factor a primitive Gaussian integer (c, d) over the split Gaussian factor base.
/// Returns sparse (col, signed_exp_mod_n) entries if c^2 + d^2 (stripped of 2) is B-smooth.
fn factor_gaussian_primitive(
    c: i64,
    d: i64,
    fb: &[GaussianFbPrime],
    order: u64,
) -> Option<Vec<(usize, u64)>> {
    let mut m = (i128::from(c) * i128::from(c) + i128::from(d) * i128::from(d)) as u64;
    if m == 0 {
        return None;
    }
    while m.is_multiple_of(2) {
        m >>= 1;
    }
    let mut entries: Vec<(usize, u64)> = Vec::new();
    for (idx, gfp) in fb.iter().enumerate() {
        if m == 1 {
            break;
        }
        let q = gfp.q;
        if !m.is_multiple_of(q) {
            continue;
        }
        let mut e = 0u64;
        while m.is_multiple_of(q) {
            m /= q;
            e += 1;
        }
        let c_mod = c.rem_euclid(q as i64) as u64;
        let d_mod = d.rem_euclid(q as i64) as u64;
        let cr = mod_mul(c_mod, gfp.r_q, q);
        let coeff = if cr == d_mod {
            e % order
        } else if mod_add(cr, d_mod, q) == 0 {
            mod_neg(e % order, order)
        } else {
            return None;
        };
        if coeff != 0 {
            entries.push((idx, coeff));
        }
    }
    if m == 1 {
        Some(entries)
    } else {
        None
    }
}

/// Lift x in F_p to u in F_{p^2} solving u^2 - x*u + 1 = 0 (mod p),
/// where p == 3 (mod 4) and x^2 - 4 is a QNR mod p (so u in T_2(F_p)).
pub fn bergamo_lift_to_t2(x: u64, p: u64) -> Option<Fp2> {
    let inv2 = mod_inv(2, p)?;
    let a = mod_mul(x, inv2, p);
    let one_minus_a2 = mod_sub(1, mod_mul(a, a, p), p);
    let b = mod_sqrt(one_minus_a2, p)?;
    Some(Fp2::new(a, b, p))
}

#[derive(Clone, Debug)]
pub struct T2IcResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub rel_trials: u64,
    pub indiv_trials: u64,
    pub la_ops: u64,
    pub total_ops: u64,
}

/// Live Bergamo-D'Arco-De Santis-Kocarev / T_2(F_p) Z[i] Gauss-lattice index-calculus
/// break of Chebyshev/Dickson D_k(x, 1) == y (mod p) in prime-order subgroup N = (p+1)/4.
pub fn chebyshev_dickson_t2_ic_break(
    p: u64,
    order: u64,
    x: u64,
    y: u64,
    rng: &mut SplitMix64,
) -> T2IcResult {
    let u = bergamo_lift_to_t2(x, p).expect("x in T_2(F_p) trace image");
    let v = bergamo_lift_to_t2(y, p).expect("y in T_2(F_p) trace image");
    let ln_p = (p as f64).ln();
    let base_bound = (14.5 * (0.45 * (ln_p * ln_p.ln()).sqrt()).exp()).round() as u64;
    let bound = base_bound.clamp(70, 360);
    let fb = build_gaussian_fb(bound, p);
    let n_cols = fb.len();
    let target_rels = n_cols + 14;

    let mut rel_trials = 0u64;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels + 8);

    // Incremental walk w <- w * u avoids full exponentiation per trial.
    let mut cur_r = rng.gen_range(1, order);
    let mut cur_w = u.pow(cur_r, p);
    let step_r = rng.gen_range(1, order);
    let step_w = u.pow(step_r, p);

    let (fb_logs, la_ops) = loop {
        while rows.len() < target_rels {
            rel_trials += 1;
            cur_r = mod_add(cur_r, step_r, order);
            cur_w = cur_w.mul(step_w, p);
            let denom = mod_add(1, cur_w.re, p);
            if denom == 0 {
                continue;
            }
            let t = mod_mul(cur_w.im, mod_inv(denom, p).unwrap(), p);
            let (c, d) = gauss_reduce_torus_lattice(t, p);
            if let Some(entries) = factor_gaussian_primitive(c, d, &fb, order) {
                if !entries.is_empty() {
                    let rhs = mod_mul(4, cur_r, order);
                    rows.push(SparseRow { entries, rhs });
                }
            }
        }
        if let Some((sol, ops)) = sparse_elim_solve(n_cols, &rows, order) {
            break (sol, ops);
        }
        // Collect 4 extra relations if rank was deficient.
        for _ in 0..4 {
            loop {
                rel_trials += 1;
                cur_r = mod_add(cur_r, step_r, order);
                cur_w = cur_w.mul(step_w, p);
                let denom = mod_add(1, cur_w.re, p);
                if denom == 0 {
                    continue;
                }
                let t = mod_mul(cur_w.im, mod_inv(denom, p).unwrap(), p);
                let (c, d) = gauss_reduce_torus_lattice(t, p);
                if let Some(entries) = factor_gaussian_primitive(c, d, &fb, order) {
                    if !entries.is_empty() {
                        let rhs = mod_mul(4, cur_r, order);
                        rows.push(SparseRow { entries, rhs });
                        break;
                    }
                }
            }
        }
    };

    // Verify every recovered factor-base discrete log directly on T_2(F_p):
    for (j, gfp) in fb.iter().enumerate() {
        assert_eq!(u.pow(fb_logs[j], p), gfp.phi4);
    }

    // Individual log: find r' such that w = v * u^{r'} has B-smooth Gauss-reduced lift.
    let inv4 = mod_inv(4, order).expect("N is odd prime");
    let mut indiv_trials = 0u64;
    let mut cur_r2 = rng.gen_range(1, order);
    let mut cur_w2 = v.mul(u.pow(cur_r2, p), p);
    let k_rec = loop {
        indiv_trials += 1;
        cur_r2 = mod_add(cur_r2, step_r, order);
        cur_w2 = cur_w2.mul(step_w, p);
        let denom = mod_add(1, cur_w2.re, p);
        if denom == 0 {
            continue;
        }
        let t = mod_mul(cur_w2.im, mod_inv(denom, p).unwrap(), p);
        let (c, d) = gauss_reduce_torus_lattice(t, p);
        if let Some(entries) = factor_gaussian_primitive(c, d, &fb, order) {
            let mut sum_log = 0u64;
            for (idx, coeff) in entries {
                sum_log = mod_add(sum_log, mod_mul(coeff, fb_logs[idx], order), order);
            }
            // sum_log == 4 * (k + cur_r2) mod order  (or 4 * (-k + cur_r2) mod order)
            let k_plus = mod_sub(mod_mul(sum_log, inv4, order), cur_r2, order);
            if dickson_d1(k_plus, x, p) == y {
                break k_plus;
            }
            let k_minus = mod_neg(k_plus, order);
            if dickson_d1(k_minus, x, p) == y {
                break k_minus;
            }
        }
    };

    let verified = dickson_d1(k_rec, x, p) == y;
    let total_ops = rel_trials + indiv_trials + la_ops;
    T2IcResult {
        k_recovered: k_rec,
        verified,
        fb_size: n_cols,
        rel_trials,
        indiv_trials,
        la_ops,
        total_ops,
    }
}

/// Matched W = 16 negation-aware Brent Pollard rho on T_2(F_p) subgroup of prime order N.
pub fn t2_pollard_rho_w16_neg(
    p: u64,
    order: u64,
    u: Fp2,
    v: Fp2,
    x: u64,
    y: u64,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    let mut total_ops = 0u64;
    loop {
        let mut step_w = [Fp2::ONE; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        for i in 0..16 {
            let sa = rng.gen_range(1, order);
            let sb = rng.gen_range(1, order);
            step_a[i] = sa;
            step_b[i] = sb;
            step_w[i] = u.pow(sa, p).mul(v.pow(sb, p), p);
        }

        let canon = |w: Fp2, ca: u64, cb: u64| -> (Fp2, u64, u64) {
            let neg_im = mod_neg(w.im, p);
            if neg_im < w.im {
                (
                    Fp2 {
                        re: w.re,
                        im: neg_im,
                    },
                    mod_neg(ca, order),
                    mod_neg(cb, order),
                )
            } else {
                (w, ca, cb)
            }
        };

        let walk = |w: Fp2, ca: u64, cb: u64, ops: &mut u64| -> (Fp2, u64, u64) {
            let idx = ((w.re.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize) & 15;
            if idx >= 14 {
                let nxt = w.mul(w, p);
                *ops += 1;
                return canon(nxt, mod_add(ca, ca, order), mod_add(cb, cb, order));
            }
            let nxt = w.mul(step_w[idx], p);
            *ops += 1;
            let (cw, na, nb) = canon(
                nxt,
                mod_add(ca, step_a[idx], order),
                mod_add(cb, step_b[idx], order),
            );
            let next_idx = ((cw.re.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize) & 15;
            if next_idx == idx {
                let alt = (idx + 1) % 14;
                let esc = cw.mul(step_w[alt], p);
                *ops += 1;
                canon(
                    esc,
                    mod_add(na, step_a[alt], order),
                    mod_add(nb, step_b[alt], order),
                )
            } else {
                (cw, na, nb)
            }
        };

        let a0 = rng.gen_range(1, order);
        let b0 = rng.gen_range(1, order);
        let w0 = u.pow(a0, p).mul(v.pow(b0, p), p);
        let (mut tw, mut ta, mut tb) = canon(w0, a0, b0);
        let (mut hw, mut ha, mut hb) = walk(tw, ta, tb, &mut total_ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 12 * ((order as f64).sqrt().ceil() as u64).max(16);
        let mut steps = 0u64;
        while tw != hw && steps < max_steps {
            if power == lam {
                tw = hw;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let (nw, na, nb) = walk(hw, ha, hb, &mut total_ops);
            hw = nw;
            ha = na;
            hb = nb;
            lam += 1;
            steps += 1;
        }
        if tw == hw {
            for sign in [true, false] {
                let da = if sign {
                    mod_sub(ta, ha, order)
                } else {
                    mod_add(ta, ha, order)
                };
                let db = if sign {
                    mod_sub(hb, tb, order)
                } else {
                    mod_neg(mod_add(tb, hb, order), order)
                };
                if let Some(inv_db) = mod_inv(db, order) {
                    let k_cand = mod_mul(da, inv_db, order);
                    if dickson_d1(k_cand, x, p) == y {
                        return (k_cand, total_ops);
                    }
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct FpStarIcResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub rel_trials: u64,
    pub indiv_trials: u64,
    pub la_ops: u64,
    pub total_ops: u64,
}

fn factor_rational_fraction_fb(
    num: u64,
    den: u64,
    fb: &[u64],
    order: u64,
) -> Option<Vec<(usize, u64)>> {
    if num == 0 || den == 0 {
        return None;
    }
    let mut vn = num;
    let mut vd = den;
    let mut entries = Vec::new();
    for (idx, &ell) in fb.iter().enumerate() {
        if vn == 1 && vd == 1 {
            break;
        }
        let mut en = 0u64;
        while vn.is_multiple_of(ell) {
            vn /= ell;
            en += 1;
        }
        let mut ed = 0u64;
        while vd.is_multiple_of(ell) {
            vd /= ell;
            ed += 1;
        }
        let coeff = mod_sub(en % order, ed % order, order);
        if coeff != 0 {
            entries.push((idx, coeff));
        }
    }
    if vn == 1 && vd == 1 {
        Some(entries)
    } else {
        None
    }
}

/// Live F_p^* L_p[1/2] rational-reconstruction index-calculus break of g^k == y (mod p)
/// in prime-order subgroup q = (p-1)/2 using 2D Gauss reduction d == c * w (mod p)
/// with |c|, |d| <= O(sqrt(p)).
pub fn fp_star_power_ic_break(
    p: u64,
    q: u64,
    g: u64,
    y: u64,
    rng: &mut SplitMix64,
) -> FpStarIcResult {
    let ln_p = (p as f64).ln();
    let base_bound = (5.0 * (0.42 * (ln_p * ln_p.ln()).sqrt()).exp()).round() as u64;
    let bound = base_bound.clamp(29, 97);
    let fb: Vec<u64> = (2..=bound).filter(|&x| is_prime_u64(x)).collect();
    let n_cols = fb.len();
    let target_rels = n_cols + 14;

    let mut rel_trials = 0u64;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels + 8);

    let mut cur_r = rng.gen_range(1, q);
    let mut cur_w = mod_pow(g, cur_r, p);
    let step_r = rng.gen_range(1, q);
    let step_w = mod_pow(g, step_r, p);

    // Since d == c * w (mod p), squaring gives w^2 == (|d| / |c|)^2 (mod p), eliminating signs:
    // 2*r == sum (e_d - e_c) * log_g(ell_i^2) (mod q).
    let (fb_logs, la_ops) = loop {
        while rows.len() < target_rels {
            rel_trials += 1;
            cur_r = mod_add(cur_r, step_r, q);
            cur_w = mod_mul(cur_w, step_w, p);
            let (c, d) = gauss_reduce_torus_lattice(cur_w, p);
            if let Some(entries) =
                factor_rational_fraction_fb(d.unsigned_abs(), c.unsigned_abs(), &fb, q)
            {
                if !entries.is_empty() {
                    let rhs = mod_mul(2, cur_r, q);
                    rows.push(SparseRow { entries, rhs });
                }
            }
        }
        if let Some((sol, ops)) = sparse_elim_solve(n_cols, &rows, q) {
            break (sol, ops);
        }
        for _ in 0..4 {
            loop {
                rel_trials += 1;
                cur_r = mod_add(cur_r, step_r, q);
                cur_w = mod_mul(cur_w, step_w, p);
                let (c, d) = gauss_reduce_torus_lattice(cur_w, p);
                if let Some(entries) =
                    factor_rational_fraction_fb(d.unsigned_abs(), c.unsigned_abs(), &fb, q)
                {
                    if !entries.is_empty() {
                        let rhs = mod_mul(2, cur_r, q);
                        rows.push(SparseRow { entries, rhs });
                        break;
                    }
                }
            }
        }
    };

    let inv2 = mod_inv(2, q).expect("q is odd prime");
    let mut indiv_trials = 0u64;
    let mut cur_r2 = rng.gen_range(1, q);
    let mut cur_w2 = mod_mul(y, mod_pow(g, cur_r2, p), p);
    let k_rec = loop {
        indiv_trials += 1;
        cur_r2 = mod_add(cur_r2, step_r, q);
        cur_w2 = mod_mul(cur_w2, step_w, p);
        let (c, d) = gauss_reduce_torus_lattice(cur_w2, p);
        if let Some(entries) =
            factor_rational_fraction_fb(d.unsigned_abs(), c.unsigned_abs(), &fb, q)
        {
            let mut sum_log = 0u64;
            for (idx, coeff) in entries {
                sum_log = mod_add(sum_log, mod_mul(coeff, fb_logs[idx], q), q);
            }
            let k_cand = mod_sub(mod_mul(sum_log, inv2, q), cur_r2, q);
            if mod_pow(g, k_cand, p) == y {
                break k_cand;
            }
        }
    };

    let verified = mod_pow(g, k_rec, p) == y;
    let total_ops = rel_trials + indiv_trials + la_ops;
    FpStarIcResult {
        k_recovered: k_rec,
        verified,
        fb_size: n_cols,
        rel_trials,
        indiv_trials,
        la_ops,
        total_ops,
    }
}

/// Matched W = 16 Brent Pollard rho on prime-order subgroup G_q <= F_p^*.
pub fn fp_star_pollard_rho_w16(
    p: u64,
    q: u64,
    g: u64,
    y: u64,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    let mut total_ops = 0u64;
    loop {
        let mut step_w = [1u64; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        for i in 0..16 {
            let sa = rng.gen_range(1, q);
            let sb = rng.gen_range(1, q);
            step_a[i] = sa;
            step_b[i] = sb;
            step_w[i] = mod_mul(mod_pow(g, sa, p), mod_pow(y, sb, p), p);
        }

        let walk = |w: u64, ca: u64, cb: u64, ops: &mut u64| -> (u64, u64, u64) {
            let idx = (w as usize) & 15;
            let nw = mod_mul(w, step_w[idx], p);
            *ops += 1;
            (nw, mod_add(ca, step_a[idx], q), mod_add(cb, step_b[idx], q))
        };

        let a0 = rng.gen_range(1, q);
        let b0 = rng.gen_range(1, q);
        let w0 = mod_mul(mod_pow(g, a0, p), mod_pow(y, b0, p), p);
        let (mut tw, mut ta, mut tb) = (w0, a0, b0);
        let (mut hw, mut ha, mut hb) = walk(tw, ta, tb, &mut total_ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 12 * ((q as f64).sqrt().ceil() as u64).max(16);
        let mut steps = 0u64;
        while tw != hw && steps < max_steps {
            if power == lam {
                tw = hw;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let (nw, na, nb) = walk(hw, ha, hb, &mut total_ops);
            hw = nw;
            ha = na;
            hb = nb;
            lam += 1;
            steps += 1;
        }
        if tw == hw {
            let da = mod_sub(ta, ha, q);
            let db = mod_sub(hb, tb, q);
            if let Some(inv_db) = mod_inv(db, q) {
                let k_cand = mod_mul(da, inv_db, q);
                if mod_pow(g, k_cand, p) == y {
                    return (k_cand, total_ops);
                }
            }
        }
    }
}
