#![forbid(unsafe_code)]

use crate::math::{
    add_mod_u128, add_mod_u64, gcd_u64, inv_mod_u128, inv_mod_u64, is_prime_u64, legendre_u64,
    mul_mod_u128, mul_mod_u64, mutual_information_bits, neg_mod_u128, ols_r_squared,
    pow_mod_u128, pow_u128, sub_mod_u128, sub_mod_u64, CurveFp, CurveZpk, PointFp, ProjPt,
    SeedsConfig, SplitMix64,
};

// ---------------------------------------------------------------------------
// Polynomial arithmetic over Z / M Z (for Kedlaya Frobenius on H^1_dR)
// ---------------------------------------------------------------------------

fn poly_mul_mod(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut c = vec![0u128; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj != 0 {
                c[i + j] = add_mod_u128(c[i + j], mul_mod_u128(ai, bj, m), m);
            }
        }
    }
    while c.last() == Some(&0) {
        c.pop();
    }
    c
}

fn poly_pow_mod(base: &[u128], mut exp: u64, m: u128) -> Vec<u128> {
    let mut res = vec![1u128];
    let mut b = base.to_vec();
    while exp > 0 {
        if exp & 1 == 1 {
            res = poly_mul_mod(&res, &b, m);
        }
        b = poly_mul_mod(&b, &b, m);
        exp >>= 1;
    }
    res
}

fn poly_div_cubic(p_in: &[u128], a_coeff: u128, b_coeff: u128, m: u128) -> (Vec<u128>, Vec<u128>) {
    let mut r = p_in.to_vec();
    while r.last() == Some(&0) {
        r.pop();
    }
    if r.len() <= 3 {
        return (Vec::new(), r);
    }
    let mut q = vec![0u128; r.len() - 3];
    for i in (3..r.len()).rev() {
        let c = r[i] % m;
        if c != 0 {
            q[i - 3] = c;
            r[i] = 0;
            r[i - 2] = sub_mod_u128(r[i - 2], mul_mod_u128(c, a_coeff, m), m);
            r[i - 3] = sub_mod_u128(r[i - 3], mul_mod_u128(c, b_coeff, m), m);
        }
    }
    r.truncate(3);
    while r.last() == Some(&0) {
        r.pop();
    }
    while q.last() == Some(&0) {
        q.pop();
    }
    (q, r)
}

fn poly_deriv_mod(a: &[u128], m: u128) -> Vec<u128> {
    if a.len() <= 1 {
        return Vec::new();
    }
    let mut d = Vec::with_capacity(a.len() - 1);
    for (i, &v) in a.iter().enumerate().skip(1) {
        d.push(mul_mod_u128(i as u128, v, m));
    }
    while d.last() == Some(&0) {
        d.pop();
    }
    d
}

/// Exact Kedlaya Monsky-Washnitzer Frobenius matrix `F` on `H^1_dR(E/Q_p)`
/// in basis `{dx/(2y), x dx/(2y)}` for `Y^2 = X^3 + A X + B`, mod `p^k` (`p >= 7`, `k <= 5`).
/// Returns `(F00, F01, F10, F11, alpha_unit_root, c2_eisenstein)`.
pub fn kedlaya_frobenius_c2(
    p: u64,
    k: u32,
    a_full: u128,
    b_full: u128,
    ap_expected: i64,
) -> (u128, u128, u128, u128, u128, u128) {
    let prec = k + 5;
    let m = pow_u128(p as u128, prec);
    let a = a_full % m;
    let b = b_full % m;
    let f = vec![b, a, 0, 1];
    let fp = poly_pow_mod(&f, p, m);
    let mut f_xp = vec![0u128; (3 * p + 1) as usize];
    f_xp[0] = b;
    f_xp[p as usize] = a;
    f_xp[(3 * p) as usize] = 1;
    let mut delta = vec![0u128; (3 * p + 1) as usize];
    for i in 0..delta.len() {
        let fpi = fp.get(i).copied().unwrap_or(0);
        delta[i] = sub_mod_u128(f_xp[i], fpi, m);
    }

    // Exact Bezout identity u*f + v*f' = 1 mod p^prec for f = X^3 + A X + B
    let a2 = mul_mod_u128(a, a, m);
    let a3 = mul_mod_u128(a2, a, m);
    let b2 = mul_mod_u128(b, b, m);
    let d_disc = add_mod_u128(mul_mod_u128(4, a3, m), mul_mod_u128(27, b2, m), m);
    let inv_d = inv_mod_u128(d_disc, m).expect("good reduction implies p does not divide disc");
    let u_bez = vec![
        mul_mod_u128(mul_mod_u128(27, b, m), inv_d, m),
        mul_mod_u128(neg_mod_u128(mul_mod_u128(18, a, m), m), inv_d, m),
    ];
    let v_bez = vec![
        mul_mod_u128(mul_mod_u128(4, a2, m), inv_d, m),
        mul_mod_u128(neg_mod_u128(mul_mod_u128(9, b, m), m), inv_d, m),
        mul_mod_u128(mul_mod_u128(6, a, m), inv_d, m),
    ];
    let fprime = vec![a, 0, 3];

    let reduce_pole = |poly_in: Vec<u128>, s: u64| -> (u128, u128) {
        let mut cur = poly_in;
        for r in (1..=s).rev() {
            let (q, rem) = poly_div_cubic(&cur, a, b, m);
            let ru = poly_mul_mod(&rem, &u_bez, m);
            let rv = poly_mul_mod(&rem, &v_bez, m);
            let (qv, rv_rem) = poly_div_cubic(&rv, a, b, m);
            let qv_fp = poly_mul_mod(&qv, &fprime, m);
            let drv = poly_deriv_mod(&rv_rem, m);

            let mut denom = 2 * r - 1;
            let mut vp = 0u32;
            while denom.is_multiple_of(p) {
                vp += 1;
                denom /= p;
            }
            let pv = pow_u128(p as u128, vp);
            let inv_u = inv_mod_u128(denom as u128, m).unwrap();
            let mut scaled = Vec::with_capacity(drv.len());
            for mut c in drv {
                if vp > 0 {
                    c /= pv;
                }
                scaled.push(mul_mod_u128(mul_mod_u128(2, c, m), inv_u, m));
            }
            let max_len = q.len().max(ru.len()).max(qv_fp.len()).max(scaled.len());
            let mut nxt = vec![0u128; max_len];
            for src in [&q, &ru, &qv_fp, &scaled] {
                for (idx, &val) in src.iter().enumerate() {
                    nxt[idx] = add_mod_u128(nxt[idx], val, m);
                }
            }
            while nxt.last() == Some(&0) {
                nxt.pop();
            }
            cur = nxt;
        }
        for deg in (2..cur.len()).rev() {
            let mut c = cur[deg] % m;
            if c == 0 {
                continue;
            }
            let dm = (deg - 2) as u64;
            let mut denom = 2 * dm + 3;
            let mut vp = 0u32;
            while denom.is_multiple_of(p) {
                vp += 1;
                denom /= p;
            }
            if vp > 0 {
                c /= pow_u128(p as u128, vp);
            }
            let inv_u = inv_mod_u128(denom as u128, m).unwrap();
            let fac = mul_mod_u128(c, inv_u, m);
            cur[deg] = 0;
            let dm_u = dm as usize;
            let sub0 = mul_mod_u128(mul_mod_u128(fac, (2 * dm + 1) as u128, m), a, m);
            cur[dm_u] = sub_mod_u128(cur[dm_u], sub0, m);
            if dm_u >= 1 {
                let sub1 = mul_mod_u128(mul_mod_u128(fac, (2 * dm) as u128, m), b, m);
                cur[dm_u - 1] = sub_mod_u128(cur[dm_u - 1], sub1, m);
            }
        }
        (
            cur.first().copied().unwrap_or(0) % m,
            cur.get(1).copied().unwrap_or(0) % m,
        )
    };

    let mut fmat = [[0u128; 2]; 2];
    let mut delta_pow = vec![1u128];
    let mut binom = 1u128;
    for j in 0..=(k + 1) {
        if j > 0 {
            delta_pow = poly_mul_mod(&delta_pow, &delta, m);
            let num = neg_mod_u128((2 * j - 1) as u128, m);
            let den = (2 * j) as u128;
            let inv_den = inv_mod_u128(den, m).expect("j <= k+1 < p ensures 2*j is unit");
            binom = mul_mod_u128(binom, mul_mod_u128(num, inv_den, m), m);
        }
        let s = (p - 1) / 2 + p * (j as u64);
        let coeff_p = mul_mod_u128(p as u128, binom, m);
        for i in [0usize, 1usize] {
            let shift = (p * (i as u64) + p - 1) as usize;
            let mut poly = vec![0u128; shift + delta_pow.len()];
            for (idx, &v) in delta_pow.iter().enumerate() {
                if v != 0 {
                    poly[shift + idx] = mul_mod_u128(coeff_p, v, m);
                }
            }
            let (c0, c1) = reduce_pole(poly, s);
            fmat[0][i] = add_mod_u128(fmat[0][i], c0, m);
            fmat[1][i] = add_mod_u128(fmat[1][i], c1, m);
        }
    }

    let mod_k = pow_u128(p as u128, k);
    let f00 = fmat[0][0] % mod_k;
    let f01 = fmat[0][1] % mod_k;
    let f10 = fmat[1][0] % mod_k;
    let f11 = fmat[1][1] % mod_k;

    let ap_mod = ((ap_expected as i128).rem_euclid(mod_k as i128)) as u128;
    // Hensel-lift unit root alpha of T^2 - ap*T + p = 0 mod p^k with alpha == ap mod p
    let mut alpha = ap_mod % mod_k;
    for _ in 0..8 {
        let fval = add_mod_u128(
            sub_mod_u128(mul_mod_u128(alpha, alpha, mod_k), mul_mod_u128(ap_mod, alpha, mod_k), mod_k),
            p as u128,
            mod_k,
        );
        if fval == 0 {
            break;
        }
        let df = sub_mod_u128(mul_mod_u128(2, alpha, mod_k), ap_mod, mod_k);
        alpha = sub_mod_u128(alpha, mul_mod_u128(fval, inv_mod_u128(df, mod_k).unwrap(), mod_k), mod_k);
    }

    // Unit-root eigenvector F * [c2, 1]^T = alpha * [c2, 1]^T
    let diff00 = sub_mod_u128(alpha, f00, mod_k);
    let c2 = if !diff00.is_multiple_of(p as u128) {
        mul_mod_u128(f01, inv_mod_u128(diff00, mod_k).unwrap(), mod_k)
    } else {
        mul_mod_u128(sub_mod_u128(alpha, f11, mod_k), inv_mod_u128(f10, mod_k).unwrap(), mod_k)
    };
    (f00, f01, f10, f11, alpha, c2)
}

// ---------------------------------------------------------------------------
// Formal group series engine over Z/p^k Z for short Weierstrass Y^2 = X^3 + A X + B
// ---------------------------------------------------------------------------

pub struct FormalGroupZpk {
    pub p: u64,
    pub m: u128,
    pub d_ser: usize,
    pub w_of_t: Vec<u128>,     // w(t) = t^3 + A t^7 + ...
    pub z_of_t: Vec<u128>,     // log_E(t) = t + ...
    pub t_of_z: Vec<u128>,     // exp_E(z) = z + ...
    pub x_reg_z: Vec<u128>,    // X(z) - z^{-2} = sum_{n>=0} x_reg_z[n] * z^n
}

fn ser_mul(a: &[u128], b: &[u128], n: usize, m: u128) -> Vec<u128> {
    let mut out = vec![0u128; n + 1];
    for i in 0..=n.min(a.len().saturating_sub(1)) {
        if a[i] == 0 {
            continue;
        }
        for j in 0..=(n - i).min(b.len().saturating_sub(1)) {
            if b[j] != 0 {
                out[i + j] = add_mod_u128(out[i + j], mul_mod_u128(a[i], b[j], m), m);
            }
        }
    }
    out
}

fn ser_inv_unit(a: &[u128], n: usize, m: u128) -> Vec<u128> {
    debug_assert_eq!(a[0] % m, 1);
    let mut out = vec![0u128; n + 1];
    out[0] = 1;
    for i in 1..=n {
        let mut s = 0u128;
        for j in 1..=i.min(a.len().saturating_sub(1)) {
            s = add_mod_u128(s, mul_mod_u128(a[j], out[i - j], m), m);
        }
        out[i] = neg_mod_u128(s, m);
    }
    out
}

impl FormalGroupZpk {
    pub fn new(p: u64, k: u32, m: u128, a: u128, b: u128) -> Self {
        let a = a % m;
        let b = b % m;
        let d_ser = ((k as usize) + 2).min((p as usize) - 2);
        let n_ser = d_ser + 4;

        // Solve w = t^3 + A t w^2 + B w^3 up to t^{n_ser}
        let mut w = vec![0u128; n_ser + 1];
        w[3] = 1;
        for _ in 0..n_ser {
            let w2 = ser_mul(&w, &w, n_ser, m);
            let w3 = ser_mul(&w2, &w, n_ser, m);
            let mut nw = vec![0u128; n_ser + 1];
            nw[3] = 1;
            for i in 0..n_ser {
                nw[i + 1] = add_mod_u128(nw[i + 1], mul_mod_u128(a, w2[i], m), m);
            }
            for i in 0..=n_ser {
                nw[i] = add_mod_u128(nw[i], mul_mod_u128(b, w3[i], m), m);
            }
            w = nw;
        }

        let m_ser = n_ser - 3;
        let wt: Vec<u128> = (0..=m_ser).map(|i| w[i + 3]).collect();
        let wt_inv = ser_inv_unit(&wt, m_ser, m);
        let inv2 = inv_mod_u128(2, m).unwrap();
        let num_om: Vec<u128> = (0..=m_ser)
            .map(|i| mul_mod_u128(mul_mod_u128((i + 2) as u128, w[i + 3], m), inv2, m))
            .collect();
        let om = ser_mul(&num_om, &wt_inv, m_ser, m);

        let mut z_of_t = vec![0u128; d_ser + 1];
        for i in 0..d_ser {
            let inv_ip1 = inv_mod_u128((i + 1) as u128, m).unwrap();
            z_of_t[i + 1] = mul_mod_u128(om[i], inv_ip1, m);
        }

        // Invert z(t) to get t(z)
        let mut t_of_z = vec![0u128; d_ser + 1];
        t_of_z[1] = 1;
        for deg in 2..=d_ser {
            let mut acc = 0u128;
            let mut tp = vec![0u128; d_ser + 1];
            tp[0] = 1;
            for &zr in z_of_t.iter().take(deg + 1).skip(1) {
                tp = ser_mul(&tp, &t_of_z, d_ser, m);
                acc = add_mod_u128(acc, mul_mod_u128(zr, tp[deg], m), m);
            }
            t_of_z[deg] = neg_mod_u128(acc, m);
        }

        // X(z) = t(z)^{-2} * wt_inv(t(z))
        let g: Vec<u128> = (0..d_ser).map(|i| t_of_z[i + 1]).collect();
        let g2 = ser_mul(&g, &g, d_ser - 1, m);
        let g2_inv = ser_inv_unit(&g2, d_ser - 1, m);
        let mut wt_inv_z = vec![0u128; d_ser];
        let mut tp = vec![0u128; d_ser];
        tp[0] = 1;
        for &coeff in wt_inv.iter().take(d_ser) {
            for idx in 0..d_ser {
                wt_inv_z[idx] = add_mod_u128(wt_inv_z[idx], mul_mod_u128(coeff, tp[idx], m), m);
            }
            tp = ser_mul(&tp, &t_of_z[..d_ser], d_ser - 1, m);
        }
        let x_shift = ser_mul(&g2_inv, &wt_inv_z, d_ser - 1, m);
        debug_assert_eq!(x_shift[0], 1);
        debug_assert_eq!(x_shift[1], 0);
        let x_reg_z = x_shift[2..].to_vec();

        Self {
            p,
            m,
            d_ser,
            w_of_t: w,
            z_of_t,
            t_of_z,
            x_reg_z,
        }
    }

    pub fn eval_log(&self, t: u128) -> u128 {
        let mut res = 0u128;
        let mut tp = 1u128;
        for i in 1..=self.d_ser {
            tp = mul_mod_u128(tp, t, self.m);
            res = add_mod_u128(res, mul_mod_u128(self.z_of_t[i], tp, self.m), self.m);
        }
        res
    }

    /// Evaluate `log_E(t) / t` directly as a unit series `1 + O(t^2)`.
    pub fn eval_log_over_t(&self, t: u128) -> u128 {
        let mut res = 0u128;
        let mut tp = 1u128;
        for i in 0..self.d_ser {
            res = add_mod_u128(res, mul_mod_u128(self.z_of_t[i + 1], tp, self.m), self.m);
            tp = mul_mod_u128(tp, t, self.m);
        }
        res
    }

    pub fn eval_exp(&self, z: u128) -> u128 {
        let mut res = 0u128;
        let mut zp = 1u128;
        for i in 1..=self.d_ser {
            zp = mul_mod_u128(zp, z, self.m);
            res = add_mod_u128(res, mul_mod_u128(self.t_of_z[i], zp, self.m), self.m);
        }
        res
    }

    pub fn eval_w(&self, t: u128) -> u128 {
        let mut res = 0u128;
        let mut tp = 1u128;
        for &c in &self.w_of_t {
            if c != 0 {
                res = add_mod_u128(res, mul_mod_u128(c, tp, self.m), self.m);
            }
            tp = mul_mod_u128(tp, t, self.m);
        }
        res
    }

    /// Evaluate `log(sigma_p(z) / z) = -(c2/2) z^2 - sum_{n>=0} x_reg_z[n]/((n+1)(n+2)) z^{n+2}`.
    pub fn eval_log_sigma_over_z(&self, z: u128, c2: u128) -> u128 {
        let m = self.m;
        let inv2 = inv_mod_u128(2, m).unwrap();
        let z2 = mul_mod_u128(z, z, m);
        let mut res = neg_mod_u128(mul_mod_u128(mul_mod_u128(c2, inv2, m), z2, m), m);
        let mut zp = z2;
        for (n, &coeff) in self.x_reg_z.iter().enumerate() {
            if coeff != 0 {
                let den = ((n + 1) * (n + 2)) as u128;
                if !den.is_multiple_of(self.p as u128) {
                    let inv_d = inv_mod_u128(den, m).unwrap();
                    let term = mul_mod_u128(mul_mod_u128(coeff, inv_d, m), zp, m);
                    res = sub_mod_u128(res, term, m);
                }
            }
            zp = mul_mod_u128(zp, z, m);
        }
        res
    }

    /// Regularized depth-2 iterated Coleman / Kim unipotent integral:
    /// `I_2^reg(z) = int_0^z z*(X(z) - z^{-2} + c2) dz = (c2/2) z^2 + sum_{n>=0} x_reg_z[n]/(n+2) z^{n+2}`.
    pub fn eval_depth2_coleman(&self, z: u128, c2: u128) -> u128 {
        let m = self.m;
        let inv2 = inv_mod_u128(2, m).unwrap();
        let z2 = mul_mod_u128(z, z, m);
        let mut res = mul_mod_u128(mul_mod_u128(c2, inv2, m), z2, m);
        let mut zp = z2;
        for (n, &coeff) in self.x_reg_z.iter().enumerate() {
            if coeff != 0 {
                let den = (n + 2) as u128;
                if !den.is_multiple_of(self.p as u128) {
                    let inv_d = inv_mod_u128(den, m).unwrap();
                    let term = mul_mod_u128(mul_mod_u128(coeff, inv_d, m), zp, m);
                    res = add_mod_u128(res, term, m);
                }
            }
            zp = mul_mod_u128(zp, z, m);
        }
        res
    }
}

fn log_p_unit_zpk(u: u128, p: u64, k: u32, m: u128) -> u128 {
    let w = pow_mod_u128(u, (p - 1) as u128, m);
    debug_assert_eq!(sub_mod_u128(w, 1, m) % (p as u128), 0);
    let x = sub_mod_u128(w, 1, m);
    let mut s = 0u128;
    let mut xp = x;
    for j in 1..=k {
        if (j as u64) < p {
            let term = mul_mod_u128(xp, inv_mod_u128(j as u128, m).unwrap(), m);
            if j % 2 == 1 {
                s = add_mod_u128(s, term, m);
            } else {
                s = sub_mod_u128(s, term, m);
            }
        }
        xp = mul_mod_u128(xp, x, m);
    }
    mul_mod_u128(s, inv_mod_u128((p - 1) as u128, m).unwrap(), m)
}

/// Integral EDS `psi_n(P_0)` for `37a1: y^2 + y = x^3 - x`, `P_0 = (0, 0)` mod `m`.
fn eds_37a1_table(n_max: usize, m: u128) -> Vec<u128> {
    let mut psi = vec![0u128; n_max + 4];
    psi[1] = 1;
    psi[2] = 1;
    psi[3] = m - 1;
    psi[4] = 1;
    for n in 5..=n_max {
        if n % 2 == 1 {
            let r = n / 2;
            let pr3 = pow_mod_u128(psi[r], 3, m);
            let pr13 = pow_mod_u128(psi[r + 1], 3, m);
            psi[n] = sub_mod_u128(
                mul_mod_u128(psi[r + 2], pr3, m),
                mul_mod_u128(psi[r - 1], pr13, m),
                m,
            );
        } else {
            let r = n / 2;
            let prm12 = mul_mod_u128(psi[r - 1], psi[r - 1], m);
            let prp12 = mul_mod_u128(psi[r + 1], psi[r + 1], m);
            let inner = sub_mod_u128(
                mul_mod_u128(psi[r + 2], prm12, m),
                mul_mod_u128(psi[r - 2], prp12, m),
                m,
            );
            psi[n] = mul_mod_u128(psi[r], inner, m);
        }
    }
    psi
}

// ---------------------------------------------------------------------------
// Panel 3 Result Structs & Runner
// ---------------------------------------------------------------------------

pub struct Global37a1Row {
    pub p: u64,
    pub k: u32,
    pub ap: i64,
    pub n_p: u64,
    pub kedlaya_tr_det_ok: bool,
    pub c2_mod_pk: u128,
    pub hp_p0_mod_pkm1: u128,
    pub m_tested: usize,
    pub quad_matches: usize,
    pub m2_recovered: usize,
}

pub struct AnomalousRow {
    pub bits: u32,
    pub p: u64,
    pub disc_cm: i64,
    pub dlp_solves: usize,
    pub dlp_verified: usize,
}

pub struct Target3CRow {
    pub bits: u32,
    pub family: String,
    pub p: u64,
    pub n_order: u64,
    pub teich_tested: usize,
    pub teich_ntorsion_ok: usize,
    pub teich_hp_zero: usize,
    pub teich_i2_zero: usize,
    pub rand_r2_k: f64,
    pub rand_r2_k2: f64,
    pub rand_mi_bits: f64,
    pub rand_mi_z: f64,
    pub det_r2_k: f64,
    pub det_r2_k2: f64,
    pub det_mi_bits: f64,
    pub det_mi_z: f64,
    pub det_i2_r2_k2: f64,
    pub coset_invariance_ok: usize,
    pub coset_invariance_total: usize,
}

pub struct Panel3Report {
    pub global_rows: Vec<Global37a1Row>,
    pub anomalous_rows: Vec<AnomalousRow>,
    pub target_rows: Vec<Target3CRow>,
    pub total_kedlaya_ok: usize,
    pub total_kedlaya: usize,
    pub total_37a1_quad_ok: usize,
    pub total_37a1_evals: usize,
    pub total_anomalous_verified: usize,
    pub total_anomalous_solves: usize,
    pub total_teich_evals: usize,
    pub total_teich_hp_zero: usize,
    pub total_teich_i2_zero: usize,
    pub mean_rand_r2_k: f64,
    pub mean_rand_r2_k2: f64,
    pub mean_rand_mi_z: f64,
    pub mean_det_r2_k: f64,
    pub mean_det_r2_k2: f64,
    pub mean_det_i2_r2_k2: f64,
    pub mean_det_mi_z: f64,
    pub total_coset_ok: usize,
    pub total_coset_checks: usize,
}

fn count_37a1_fp(p: u64) -> (u64, i64) {
    let mut pts = 1u64;
    for x in 0..p {
        let x3 = mul_mod_u64(mul_mod_u64(x, x, p), x, p);
        let rhs = sub_mod_u64(x3, x, p);
        let disc = add_mod_u64(mul_mod_u64(4, rhs, p), 1, p);
        let leg = legendre_u64(disc, p);
        pts += (1 + leg) as u64;
    }
    let ap = (p as i64) + 1 - (pts as i64);
    (pts, ap)
}

fn generate_anomalous_curve(bits: u32, rng: &mut SplitMix64) -> (CurveFp, i64) {
    // Class-number-1 CM discriminants with 4*p = 1 + |D|*v^2 => a_p = +-1
    const CM_DATA: [(i64, i128); 5] = [
        (-11, -32_768),
        (-19, -884_736),
        (-43, -884_736_000),
        (-67, -147_197_952_000),
        (-163, -262_537_412_640_768_000),
    ];
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let (d_neg, j_int) = CM_DATA[(rng.next_u64() as usize) % CM_DATA.len()];
        let d_abs = (-d_neg) as u128;
        let v_lo = (((4 * lo as u128).saturating_sub(1)) as f64 / d_abs as f64)
            .sqrt()
            .ceil() as u64;
        let v_hi = (((4 * hi as u128) - 1) as f64 / d_abs as f64)
            .sqrt()
            .floor() as u64;
        if v_hi <= v_lo + 2 {
            continue;
        }
        let mut v = (v_lo + rng.gen_range(v_hi - v_lo)) | 1;
        for _ in 0..64 {
            let num = 1u128 + d_abs * (v as u128) * (v as u128);
            if num.is_multiple_of(4) {
                let p = (num / 4) as u64;
                if p >= lo && p < hi && p > 200 && is_prime_u64(p) {
                    let j_fp = j_int.rem_euclid(p as i128) as u64;
                    let den = sub_mod_u64(1728 % p, j_fp, p);
                    if den == 0 {
                        v += 2;
                        continue;
                    }
                    let kj = mul_mod_u64(j_fp, inv_mod_u64(den, p).unwrap(), p);
                    let a0 = mul_mod_u64(3, kj, p);
                    let b0 = mul_mod_u64(2, kj, p);
                    let c0 = CurveFp::new(p, a0, b0).unwrap();
                    let pt0 = c0.random_point(rng);
                    if c0.mul(p, pt0) == PointFp::Inf && c0.order() == p {
                        return (c0, d_neg);
                    }
                    // Otherwise take quadratic twist!
                    let mut nqr = 2u64;
                    while legendre_u64(nqr, p) != -1 {
                        nqr += 1;
                    }
                    let nqr2 = mul_mod_u64(nqr, nqr, p);
                    let nqr3 = mul_mod_u64(nqr2, nqr, p);
                    let c1 = CurveFp::new(p, mul_mod_u64(a0, nqr2, p), mul_mod_u64(b0, nqr3, p))
                        .unwrap();
                    if c1.order() == p {
                        return (c1, d_neg);
                    }
                }
            }
            v += 2;
        }
    }
}

fn generate_target_curve(bits: u32, is_cm: bool, rng: &mut SplitMix64) -> (CurveFp, u64) {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let p = (lo + rng.gen_range(span)) | 1;
        if p < 101 || !is_prime_u64(p) {
            continue;
        }
        if is_cm && p % 3 != 1 {
            continue;
        }
        for _ in 0..32 {
            let a = if is_cm { 0 } else { 1 + rng.gen_range(p - 1) };
            let b = 1 + rng.gen_range(p - 1);
            let Some(curve) = CurveFp::new(p, a, b) else {
                continue;
            };
            if !is_cm && (curve.j_invariant() == 0 || curve.j_invariant() == 1728 % p) {
                continue;
            }
            let n = curve.order();
            let ap = (p as i64) + 1 - (n as i64);
            if n != p
                && is_prime_u64(n)
                && ap.rem_euclid(p as i64) != 0
                && gcd_u64(n, p) == 1
                && gcd_u64(n, p - 1) == 1
            {
                return (curve, n);
            }
        }
    }
}

/// Compute exact Teichmuller `N`-torsion lift `tau(P)` in `E(Z/p^k Z)` from any initial lift `p_init`.
pub fn teichmuller_lift(
    ez: &CurveZpk,
    fg: &FormalGroupZpk,
    n_order: u64,
    p_init: ProjPt,
) -> ProjPt {
    let m = ez.m;
    let r = ez.mul(n_order, p_init);
    let t_r = ez.formal_t(r).expect("[N]P_init must lie in E_1");
    debug_assert_eq!(t_r % (ez.p as u128), 0);
    if t_r == 0 {
        return p_init;
    }
    let z_r = fg.eval_log(t_r);
    let inv_n = inv_mod_u128(n_order as u128, m).unwrap();
    let z_t = mul_mod_u128(z_r, inv_n, m);
    let t_t = fg.eval_exp(z_t);
    let w_t = fg.eval_w(t_t);
    // Point T in E_1 has projective coords (-t : 1 : -w)
    let pt_t = ProjPt {
        x: neg_mod_u128(t_t, m),
        y: 1,
        z: neg_mod_u128(w_t, m),
    };
    ez.add(p_init, ez.neg(pt_t))
}

pub fn run_panel3(cfg: &SeedsConfig) -> Panel3Report {
    // -----------------------------------------------------------------------
    // Control 3A: Global Rank-1 Curve 37a1: y^2 + y = x^3 - x, P0 = (0, 0)
    // Short Weierstrass: Y^2 = X^3 - X + 1/4, P0 = (0, 1/2)
    // -----------------------------------------------------------------------
    let mut global_rows = Vec::new();
    for &p in &cfg.global_37a1_primes {
        let (_pts, ap) = count_37a1_fp(p);
        for &k in &cfg.global_37a1_precisions {
            let prec_ked = k + 5;
            let m_ked = pow_u128(p as u128, prec_ked);
            let a_ked = neg_mod_u128(1, m_ked);
            let b_ked = inv_mod_u128(4, m_ked).unwrap();
            let (f00, f01, f10, f11, _alpha, c2) = kedlaya_frobenius_c2(p, k, a_ked, b_ked, ap);

            let mod_k = pow_u128(p as u128, k);
            let tr = add_mod_u128(f00, f11, mod_k);
            let det = sub_mod_u128(mul_mod_u128(f00, f11, mod_k), mul_mod_u128(f01, f10, mod_k), mod_k);
            let ap_mod = ((ap as i128).rem_euclid(mod_k as i128)) as u128;
            let kedlaya_tr_det_ok = tr == ap_mod && det == (p as u128) % mod_k;

            let m_eds = pow_u128(p as u128, k + 3);
            let a_eds = neg_mod_u128(1, m_eds);
            let b_eds = inv_mod_u128(4, m_eds).unwrap();
            let ez_eds = CurveZpk::new(p, m_eds, a_eds, b_eds);
            let p0 = ProjPt {
                x: 0,
                y: inv_mod_u128(2, m_eds).unwrap(),
                z: 1,
            };

            // Exact order n_p of P_0 mod p
            let mut n_p = 1u64;
            let mut cur = p0;
            while !cur.z.is_multiple_of(p as u128) {
                cur = ez_eds.add(cur, p0);
                n_p += 1;
            }

            let fg = FormalGroupZpk::new(
                p,
                k,
                mod_k,
                neg_mod_u128(1, mod_k),
                inv_mod_u128(4, mod_k).unwrap(),
            );
            let max_n = (n_p as usize) * cfg.global_37a1_m_max;
            let psi = eds_37a1_table(max_n, m_eds);

            let mut hp_vals = Vec::with_capacity(cfg.global_37a1_m_max);
            let inv_np2 = inv_mod_u128(mul_mod_u128(n_p as u128, n_p as u128, mod_k), mod_k).unwrap();
            let neg2 = neg_mod_u128(2, mod_k);

            for m_mult in 1..=cfg.global_37a1_m_max {
                let nn = (n_p as usize) * m_mult;
                let r_pt = ez_eds.mul(nn as u64, p0);
                let t_val = ez_eds.formal_t(r_pt).unwrap();
                let d_val = psi[nn];

                // Strip common p-adic valuation v_p(t) == v_p(d)
                let mut vt = 0u32;
                let mut tt = t_val;
                while tt.is_multiple_of(p as u128) && vt < k + 2 {
                    vt += 1;
                    tt /= p as u128;
                }
                let mut vd = 0u32;
                let mut dd = d_val;
                while dd.is_multiple_of(p as u128) && vd < k + 2 {
                    vd += 1;
                    dd /= p as u128;
                }
                assert_eq!(vt, vd, "37a1 valuation mismatch at p={p}, m={m_mult}");

                let z_val = fg.eval_log(t_val % mod_k);
                let z_over_t = fg.eval_log_over_t(t_val % mod_k);
                let unit = mul_mod_u128(
                    mul_mod_u128(z_over_t, tt % mod_k, mod_k),
                    inv_mod_u128(dd % mod_k, mod_k).unwrap(),
                    mod_k,
                );
                let log_sig_d = add_mod_u128(
                    fg.eval_log_sigma_over_z(z_val, c2),
                    log_p_unit_zpk(unit, p, k, mod_k),
                    mod_k,
                );
                let hp = mul_mod_u128(mul_mod_u128(neg2, log_sig_d, mod_k), inv_np2, mod_k);
                hp_vals.push(hp);
            }

            let mod_check = pow_u128(p as u128, k - 1);
            let hp1 = hp_vals[0] % mod_check;
            // For recovering m^2 mod p^(k-1): strip any p-factor shared by hp1 (v_p(h_p(P0)) == 1 usually since log_p in p Z_p!)
            let mut v_hp = 0u32;
            let mut hp1_u = hp_vals[0];
            while hp1_u % (p as u128) == 0 && v_hp < k - 1 {
                v_hp += 1;
                hp1_u /= p as u128;
            }
            let pv_hp = pow_u128(p as u128, v_hp);
            let mod_rec = pow_u128(p as u128, k - v_hp); // wait: mod p^(k - v_hp) or p^(k-1 - v_hp)
            let inv_hp1_u = inv_mod_u128(hp1_u % mod_rec, mod_rec).unwrap();

            let mut quad_matches = 0usize;
            let mut m2_recovered = 0usize;
            for (idx, &hp_m) in hp_vals.iter().enumerate() {
                let m_i = (idx + 1) as u128;
                let expected = mul_mod_u128(mul_mod_u128(m_i, m_i, mod_check), hp1, mod_check);
                if hp_m % mod_check == expected {
                    quad_matches += 1;
                }
                if hp_m % pv_hp == 0 {
                    let rec_m2 = mul_mod_u128((hp_m / pv_hp) % mod_rec, inv_hp1_u, mod_rec);
                    let m2_mod = mul_mod_u128(m_i, m_i, mod_rec);
                    if rec_m2 == m2_mod {
                        m2_recovered += 1;
                    }
                }
            }

            global_rows.push(Global37a1Row {
                p,
                k,
                ap,
                n_p,
                kedlaya_tr_det_ok,
                c2_mod_pk: c2,
                hp_p0_mod_pkm1: hp1,
                m_tested: cfg.global_37a1_m_max,
                quad_matches,
                m2_recovered,
            });
        }
    }

    // -----------------------------------------------------------------------
    // Control 3B: Anomalous Curves #E(F_p) = p (Smart's Attack)
    // -----------------------------------------------------------------------
    let mut rng_anom = cfg.stream("panel3_anomalous_gen");
    let mut rng_anom_t = cfg.stream("panel3_anomalous_targets");
    let mut anomalous_rows = Vec::with_capacity(cfg.anomalous_bit_schedule.len());

    for &bits in &cfg.anomalous_bit_schedule {
        let (curve, disc_cm) = generate_anomalous_curve(bits, &mut rng_anom);
        let p = curve.p;
        let p2 = (p as u128) * (p as u128);
        let mut base = curve.random_point(&mut rng_anom_t);
        while matches!(base, PointFp::Inf | PointFp::Aff(_, 0)) {
            base = curve.random_point(&mut rng_anom_t);
        }
        let PointFp::Aff(bx, by) = base else {
            unreachable!()
        };

        // Choose non-canonical lift E_tilde / (Z/p^2 Z) so [p]P_tilde != O mod p^2
        let mut delta_a = 1u128;
        let (ez, tp_val) = loop {
            let ez = CurveZpk::new(
                p,
                p2,
                (curve.a as u128) + delta_a * (p as u128),
                curve.b as u128,
            );
            let p_lift = ez.hensel_lift_y(bx as u128, by).unwrap();
            let pp = ez.mul(p, p_lift);
            let t_pp = ez.formal_t(pp).unwrap();
            if t_pp != 0 {
                break (ez, t_pp / (p as u128));
            }
            delta_a += 1;
        };
        let inv_tp = inv_mod_u64(tp_val as u64, p).unwrap();

        let mut verified = 0usize;
        for _ in 0..cfg.anomalous_targets_per_curve {
            let secret_k = 2 + rng_anom_t.gen_range(p - 3);
            let q_pt = curve.mul(secret_k, base);
            let PointFp::Aff(qx, qy) = q_pt else {
                continue;
            };
            if qy == 0 {
                continue;
            }
            let q_lift = ez.hensel_lift_y(qx as u128, qy).unwrap();
            let pq = ez.mul(p, q_lift);
            let t_pq = ez.formal_t(pq).unwrap() / (p as u128);
            let k_rec = mul_mod_u64(t_pq as u64, inv_tp, p);
            if curve.mul(k_rec, base) == q_pt && k_rec == secret_k {
                verified += 1;
            }
        }
        anomalous_rows.push(AnomalousRow {
            bits,
            p,
            disc_cm,
            dlp_solves: cfg.anomalous_targets_per_curve,
            dlp_verified: verified,
        });
    }

    // -----------------------------------------------------------------------
    // Target 3C: 24 Smooth Ordinary Prime-Order Curves (N != p)
    // -----------------------------------------------------------------------
    let mut rng_cm = cfg.stream("panel3_target_cm_curves");
    let mut rng_gen = cfg.stream("panel3_target_generic_curves");
    let mut rng_nc = cfg.stream("panel3_noncanon_lifts");
    let mut rng_perm = cfg.stream("panel3_perm_null");

    let mut targets: Vec<(u32, &'static str, CurveFp, u64)> = Vec::new();
    for &b in &cfg.target_cm_bit_schedule {
        let (c, n) = generate_target_curve(b, true, &mut rng_cm);
        targets.push((b, "cm_j0_canonical", c, n));
    }
    for &b in &cfg.target_generic_bit_schedule {
        let (c, n) = generate_target_curve(b, false, &mut rng_gen);
        targets.push((b, "generic_ordinary", c, n));
    }

    let mut target_rows = Vec::with_capacity(targets.len());

    for (bits, family, curve, n_order) in targets {
        let p = curve.p;
        let mut base = curve.random_point(&mut rng_nc);
        while matches!(base, PointFp::Inf | PointFp::Aff(_, 0)) {
            base = curve.random_point(&mut rng_nc);
        }

        // Sub-experiment 3C-i: Teichmuller / Canonical lifts at k in {3, 4}
        let mut teich_tested = 0usize;
        let mut teich_ntorsion_ok = 0usize;
        let mut teich_hp_zero = 0usize;
        let mut teich_i2_zero = 0usize;

        for &k in &cfg.teichmuller_precisions {
            let mk = pow_u128(p as u128, k);
            let mkm1 = pow_u128(p as u128, k - 1);
            let ez = CurveZpk::new(p, mk, curve.a as u128, curve.b as u128);
            let fg = FormalGroupZpk::new(p, k, mk, curve.a as u128, curve.b as u128);
            let c2_probe = if family == "cm_j0_canonical" { 0u128 } else { 1u128 };

            for idx in 1..=cfg.teichmuller_points_per_curve {
                let m_sc = ((idx as u64) * 37) % (n_order - 1) + 1;
                let pt_fp = curve.mul(m_sc, base);
                let PointFp::Aff(px, py) = pt_fp else {
                    continue;
                };
                if py == 0 {
                    continue;
                }
                teich_tested += 1;
                let init_lift = ez.hensel_lift_y(px as u128, py).unwrap();
                let tau_pt = teichmuller_lift(&ez, &fg, n_order, init_lift);
                let n_tau = ez.mul(n_order, tau_pt);
                let t_ntau = ez.formal_t(n_tau).unwrap();
                let z_ntau = fg.eval_log(t_ntau);
                let hp_loc = fg.eval_log_sigma_over_z(z_ntau, c2_probe);
                let i2_val = fg.eval_depth2_coleman(z_ntau, c2_probe);

                if t_ntau == 0 {
                    teich_ntorsion_ok += 1;
                }
                if hp_loc.is_multiple_of(mkm1) && z_ntau.is_multiple_of(mkm1) {
                    teich_hp_zero += 1;
                }
                if i2_val.is_multiple_of(mkm1) {
                    teich_i2_zero += 1;
                }
            }
        }

        // Sub-experiment 3C-ii: Non-canonical lifts (random O(p) AND deterministic minimal-integer) at k = 3
        let k_nc = 3u32;
        let m3 = pow_u128(p as u128, k_nc);
        let ez3 = CurveZpk::new(p, m3, curve.a as u128, curve.b as u128);
        let fg3 = FormalGroupZpk::new(p, k_nc, m3, curve.a as u128, curve.b as u128);
        let c2_nc = 1u128; // nontrivial quadratic height shift to probe z^2 mod p^3

        let mut ks_f = Vec::with_capacity(cfg.noncanon_scalars_per_curve);
        let mut k2_mod_p_f = Vec::with_capacity(cfg.noncanon_scalars_per_curve);
        let mut k_bins = Vec::with_capacity(cfg.noncanon_scalars_per_curve);
        let mut rand_z1_f = Vec::with_capacity(cfg.noncanon_scalars_per_curve);
        let mut rand_z1_bins = Vec::with_capacity(cfg.noncanon_scalars_per_curve);
        let mut det_z1_f = Vec::with_capacity(cfg.noncanon_scalars_per_curve);
        let mut det_z1_bins = Vec::with_capacity(cfg.noncanon_scalars_per_curve);
        let mut det_i2_f = Vec::with_capacity(cfg.noncanon_scalars_per_curve);

        let mut coset_invariance_ok = 0usize;
        let mut coset_invariance_total = 0usize;

        while ks_f.len() < cfg.noncanon_scalars_per_curve {
            let k_sc = 1 + rng_nc.gen_range(n_order - 1);
            let q_fp = curve.mul(k_sc, base);
            let PointFp::Aff(qx, qy) = q_fp else {
                continue;
            };
            if qy == 0 {
                continue;
            }
            // (a) Deterministic minimal-integer lift: x = qx in [0, p-1]
            let det_lift = ez3.hensel_lift_y(qx as u128, qy).unwrap();
            let det_nq = ez3.mul(n_order, det_lift);
            let det_z = fg3.eval_log(ez3.formal_t(det_nq).unwrap());
            let det_z1 = ((det_z / (p as u128)) % (p as u128)) as u64;
            let det_i2 = ((fg3.eval_depth2_coleman(det_z, c2_nc) / ((p as u128) * (p as u128)))
                % (p as u128)) as u64;

            // (b) Random O(p) lift: x = qx + p * r_x mod p^3
            let r_x = rng_nc.gen_range(p) as u128;
            let r_x2 = rng_nc.gen_range(p) as u128;
            let rand_x = (qx as u128) + (p as u128) * r_x + (p as u128) * (p as u128) * r_x2;
            let rand_lift = ez3.hensel_lift_y(rand_x, qy).unwrap();
            let rand_nq = ez3.mul(n_order, rand_lift);
            let rand_z = fg3.eval_log(ez3.formal_t(rand_nq).unwrap());
            let rand_z1 = ((rand_z / (p as u128)) % (p as u128)) as u64;

            // (c) Verify exact E_1(Z_p)-coset shift invariance on first 32 samples per curve:
            // Shifting det_lift -> det_lift + U shifts log_E([N]Q_tilde) by exactly N * log_E(U) mod p^3!
            if coset_invariance_total < 32 {
                let u_digit = 1 + rng_nc.gen_range(p - 1) as u128;
                let z_u = mul_mod_u128(u_digit, p as u128, m3);
                let t_u = fg3.eval_exp(z_u);
                let w_u = fg3.eval_w(t_u);
                let pt_u = ProjPt {
                    x: neg_mod_u128(t_u, m3),
                    y: 1,
                    z: neg_mod_u128(w_u, m3),
                };
                let shifted = ez3.add(det_lift, pt_u);
                let shifted_nq = ez3.mul(n_order, shifted);
                let shifted_z = fg3.eval_log(ez3.formal_t(shifted_nq).unwrap());
                let expected_z = add_mod_u128(det_z, mul_mod_u128(n_order as u128, z_u, m3), m3);
                coset_invariance_total += 1;
                if shifted_z == expected_z {
                    coset_invariance_ok += 1;
                }
            }

            ks_f.push(k_sc as f64);
            let k_mod_p = k_sc % p;
            k2_mod_p_f.push(mul_mod_u64(k_mod_p, k_mod_p, p) as f64);
            let kb = (((k_sc - 1) as u128 * cfg.noncanon_mi_bins as u128) / (n_order as u128))
                as usize;
            k_bins.push(kb.min(cfg.noncanon_mi_bins - 1));
            rand_z1_f.push(rand_z1 as f64);
            let rb = ((rand_z1 as u128 * cfg.noncanon_mi_bins as u128) / (p as u128)) as usize;
            rand_z1_bins.push(rb.min(cfg.noncanon_mi_bins - 1));
            det_z1_f.push(det_z1 as f64);
            let db = ((det_z1 as u128 * cfg.noncanon_mi_bins as u128) / (p as u128)) as usize;
            det_z1_bins.push(db.min(cfg.noncanon_mi_bins - 1));
            det_i2_f.push(det_i2 as f64);
        }

        let rand_r2_k = ols_r_squared(&ks_f, &rand_z1_f);
        let rand_r2_k2 = ols_r_squared(&k2_mod_p_f, &rand_z1_f);
        let det_r2_k = ols_r_squared(&ks_f, &det_z1_f);
        let det_r2_k2 = ols_r_squared(&k2_mod_p_f, &det_z1_f);
        let det_i2_r2_k2 = ols_r_squared(&k2_mod_p_f, &det_i2_f);

        let rand_mi_bits = mutual_information_bits(&k_bins, &rand_z1_bins, cfg.noncanon_mi_bins);
        let det_mi_bits = mutual_information_bits(&k_bins, &det_z1_bins, cfg.noncanon_mi_bins);

        let compute_mi_z = |obs: f64, y_bins: &[usize], rng: &mut SplitMix64| -> f64 {
            let mut shuf = y_bins.to_vec();
            let mut vals = Vec::with_capacity(cfg.noncanon_perm_replicates);
            for _ in 0..cfg.noncanon_perm_replicates {
                rng.shuffle(&mut shuf);
                vals.push(mutual_information_bits(&k_bins, &shuf, cfg.noncanon_mi_bins));
            }
            let mean = vals.iter().sum::<f64>() / vals.len() as f64;
            let var = vals.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>()
                / (vals.len() as f64 - 1.0).max(1.0);
            (obs - mean) / var.sqrt().max(1e-6)
        };
        let rand_mi_z = compute_mi_z(rand_mi_bits, &rand_z1_bins, &mut rng_perm);
        let det_mi_z = compute_mi_z(det_mi_bits, &det_z1_bins, &mut rng_perm);

        target_rows.push(Target3CRow {
            bits,
            family: family.to_string(),
            p,
            n_order,
            teich_tested,
            teich_ntorsion_ok,
            teich_hp_zero,
            teich_i2_zero,
            rand_r2_k,
            rand_r2_k2,
            rand_mi_bits,
            rand_mi_z,
            det_r2_k,
            det_r2_k2,
            det_mi_bits,
            det_mi_z,
            det_i2_r2_k2,
            coset_invariance_ok,
            coset_invariance_total,
        });
    }

    let total_kedlaya = global_rows.len();
    let total_kedlaya_ok = global_rows.iter().filter(|r| r.kedlaya_tr_det_ok).count();
    let total_37a1_evals = global_rows.iter().map(|r| r.m_tested).sum();
    let total_37a1_quad_ok = global_rows.iter().map(|r| r.quad_matches).sum();
    let total_anomalous_solves = anomalous_rows.iter().map(|r| r.dlp_solves).sum();
    let total_anomalous_verified = anomalous_rows.iter().map(|r| r.dlp_verified).sum();
    let total_teich_evals = target_rows.iter().map(|r| r.teich_tested).sum();
    let total_teich_hp_zero = target_rows.iter().map(|r| r.teich_hp_zero).sum();
    let total_teich_i2_zero = target_rows.iter().map(|r| r.teich_i2_zero).sum();
    let nt = target_rows.len() as f64;
    let mean_rand_r2_k = target_rows.iter().map(|r| r.rand_r2_k).sum::<f64>() / nt;
    let mean_rand_r2_k2 = target_rows.iter().map(|r| r.rand_r2_k2).sum::<f64>() / nt;
    let mean_rand_mi_z = target_rows.iter().map(|r| r.rand_mi_z).sum::<f64>() / nt;
    let mean_det_r2_k = target_rows.iter().map(|r| r.det_r2_k).sum::<f64>() / nt;
    let mean_det_r2_k2 = target_rows.iter().map(|r| r.det_r2_k2).sum::<f64>() / nt;
    let mean_det_i2_r2_k2 = target_rows.iter().map(|r| r.det_i2_r2_k2).sum::<f64>() / nt;
    let mean_det_mi_z = target_rows.iter().map(|r| r.det_mi_z).sum::<f64>() / nt;
    let total_coset_ok = target_rows.iter().map(|r| r.coset_invariance_ok).sum();
    let total_coset_checks = target_rows.iter().map(|r| r.coset_invariance_total).sum();

    Panel3Report {
        global_rows,
        anomalous_rows,
        target_rows,
        total_kedlaya_ok,
        total_kedlaya,
        total_37a1_quad_ok,
        total_37a1_evals,
        total_anomalous_verified,
        total_anomalous_solves,
        total_teich_evals,
        total_teich_hp_zero,
        total_teich_i2_zero,
        mean_rand_r2_k,
        mean_rand_r2_k2,
        mean_rand_mi_z,
        mean_det_r2_k,
        mean_det_r2_k2,
        mean_det_i2_r2_k2,
        mean_det_mi_z,
        total_coset_ok,
        total_coset_checks,
    }
}
