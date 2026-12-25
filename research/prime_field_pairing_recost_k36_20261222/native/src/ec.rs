#![forbid(unsafe_code)]

//! Elliptic curves y^2 = x^3 + ax + b over F_p and F_{p^k}, plus exact reduced Tate pairing.

use crate::fp::{fp_add, fp_inv, fp_mul, fp_neg, fp_pow_raw, fp_sqr, fp_sub, OpCounter};
use crate::fpk::{Fpk, FpkParams};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub name: &'static str,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64, // #E(F_p)
    pub r: u64, // prime subgroup order
    pub k: usize,
    pub f_c: u64, // modulus x^k - f_c irreducible mod p
    pub g: (u64, u64),
    pub small_control: bool,
}

impl CurveFp {
    pub fn fpk_params(&self) -> FpkParams {
        FpkParams {
            p: self.p,
            k: self.k,
            c: self.f_c,
        }
    }

    pub fn is_on_curve_fp(&self, pt: Option<(u64, u64)>) -> bool {
        let Some((x, y)) = pt else {
            return true;
        };
        let mut ops = OpCounter::default();
        let lhs = fp_sqr(y, self.p, &mut ops);
        let x2 = fp_sqr(x, self.p, &mut ops);
        let x3 = fp_mul(x2, x, self.p, &mut ops);
        let ax = fp_mul(self.a, x, self.p, &mut ops);
        let rhs = fp_add(fp_add(x3, ax, self.p, &mut ops), self.b, self.p, &mut ops);
        lhs == rhs
    }

    pub fn add_fp(
        &self,
        p1: Option<(u64, u64)>,
        p2: Option<(u64, u64)>,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        let Some((x1, y1)) = p1 else {
            return p2;
        };
        let Some((x2, y2)) = p2 else {
            return p1;
        };
        let p = self.p;
        if x1 == x2 {
            if fp_add(y1, y2, p, ops) == 0 {
                return None;
            }
            let x1_2 = fp_sqr(x1, p, ops);
            let three_x1_2 = fp_add(fp_add(x1_2, x1_2, p, ops), x1_2, p, ops);
            let num = fp_add(three_x1_2, self.a, p, ops);
            let den = fp_add(y1, y1, p, ops);
            let lam = fp_mul(num, fp_inv(den, p, ops), p, ops);
            let x3 = fp_sub(fp_sub(fp_sqr(lam, p, ops), x1, p, ops), x2, p, ops);
            let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p, ops), p, ops), y1, p, ops);
            Some((x3, y3))
        } else {
            let num = fp_sub(y2, y1, p, ops);
            let den = fp_sub(x2, x1, p, ops);
            let lam = fp_mul(num, fp_inv(den, p, ops), p, ops);
            let x3 = fp_sub(fp_sub(fp_sqr(lam, p, ops), x1, p, ops), x2, p, ops);
            let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p, ops), p, ops), y1, p, ops);
            Some((x3, y3))
        }
    }

    pub fn mul_fp(
        &self,
        pt: Option<(u64, u64)>,
        mut scalar: u64,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        let mut res = None;
        let mut base = pt;
        while scalar > 0 {
            if (scalar & 1) == 1 {
                res = self.add_fp(res, base, ops);
            }
            scalar >>= 1;
            if scalar > 0 {
                base = self.add_fp(base, base, ops);
            }
        }
        res
    }

    pub fn is_on_curve_fpk(&self, pt: (Fpk, Fpk)) -> bool {
        let params = self.fpk_params();
        let mut ops = OpCounter::default();
        let lhs = pt.1.sqr(&params, &mut ops);
        let x2 = pt.0.sqr(&params, &mut ops);
        let x3 = x2.mul(&pt.0, &params, &mut ops);
        let ax = pt.0.mul(&Fpk::from_fp(self.a, self.p), &params, &mut ops);
        let rhs = x3.add(&ax, &params, &mut ops).add(&Fpk::from_fp(self.b, self.p), &params, &mut ops);
        lhs == rhs
    }

    /// Evaluate line function through P1 and P2 at S in E(F_{p^k}) \ E(F_p).
    /// Also returns vertical line (x_S - x_{P1+P2}).
    /// Since P1, P2 are in E(F_p) and S has x_S not in F_p, neither line vanishes!
    fn miller_step_dbl(
        &self,
        t: (u64, u64),
        s: &(Fpk, Fpk),
        f_num: &mut Fpk,
        f_den: &mut Fpk,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        let p = self.p;
        let params = self.fpk_params();
        let (x1, y1) = t;
        *f_num = f_num.sqr(&params, ops);
        *f_den = f_den.sqr(&params, ops);
        if y1 == 0 {
            let lx = s.0.sub(&Fpk::from_fp(x1, p), &params, ops);
            *f_num = f_num.mul(&lx, &params, ops);
            return None;
        }
        let x1_2 = fp_sqr(x1, p, ops);
        let three_x1_2 = fp_add(fp_add(x1_2, x1_2, p, ops), x1_2, p, ops);
        let num = fp_add(three_x1_2, self.a, p, ops);
        let den = fp_add(y1, y1, p, ops);
        let lam = fp_mul(num, fp_inv(den, p, ops), p, ops);
        let x3 = fp_sub(fp_sub(fp_sqr(lam, p, ops), x1, p, ops), x1, p, ops);
        let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p, ops), p, ops), y1, p, ops);

        // line: (y_S - y1) - lam * (x_S - x1)
        let dx = s.0.sub(&Fpk::from_fp(x1, p), &params, ops);
        let dy = s.1.sub(&Fpk::from_fp(y1, p), &params, ops);
        let l_val = dy.sub(&dx.mul(&Fpk::from_fp(lam, p), &params, ops), &params, ops);
        let v_val = s.0.sub(&Fpk::from_fp(x3, p), &params, ops);
        *f_num = f_num.mul(&l_val, &params, ops);
        *f_den = f_den.mul(&v_val, &params, ops);
        Some((x3, y3))
    }

    fn miller_step_add(
        &self,
        t: (u64, u64),
        q: (u64, u64),
        s: &(Fpk, Fpk),
        f_num: &mut Fpk,
        f_den: &mut Fpk,
        ops: &mut OpCounter,
    ) -> Option<(u64, u64)> {
        let p = self.p;
        let params = self.fpk_params();
        let (x1, y1) = t;
        let (x2, y2) = q;
        if x1 == x2 && fp_add(y1, y2, p, ops) == 0 {
            let v_val = s.0.sub(&Fpk::from_fp(x1, p), &params, ops);
            *f_num = f_num.mul(&v_val, &params, ops);
            return None;
        }
        let lam = if x1 == x2 {
            let x1_2 = fp_sqr(x1, p, ops);
            let three_x1_2 = fp_add(fp_add(x1_2, x1_2, p, ops), x1_2, p, ops);
            let num = fp_add(three_x1_2, self.a, p, ops);
            let den = fp_add(y1, y1, p, ops);
            fp_mul(num, fp_inv(den, p, ops), p, ops)
        } else {
            let num = fp_sub(y2, y1, p, ops);
            let den = fp_sub(x2, x1, p, ops);
            fp_mul(num, fp_inv(den, p, ops), p, ops)
        };
        let x3 = fp_sub(fp_sub(fp_sqr(lam, p, ops), x1, p, ops), x2, p, ops);
        let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p, ops), p, ops), y1, p, ops);

        let dx = s.0.sub(&Fpk::from_fp(x1, p), &params, ops);
        let dy = s.1.sub(&Fpk::from_fp(y1, p), &params, ops);
        let l_val = dy.sub(&dx.mul(&Fpk::from_fp(lam, p), &params, ops), &params, ops);
        let v_val = s.0.sub(&Fpk::from_fp(x3, p), &params, ops);
        *f_num = f_num.mul(&l_val, &params, ops);
        *f_den = f_den.mul(&v_val, &params, ops);
        Some((x3, y3))
    }

    /// Exact reduced Tate pairing e_T(P, S) = f_{r, P}(S)^((p^k - 1)/r) in mu_r subset F_{p^k}^*.
    /// Charges Miller loop and final exponentiation separately.
    pub fn tate_pairing(
        &self,
        pt: (u64, u64),
        s: &(Fpk, Fpk),
    ) -> (Fpk, OpCounter, OpCounter) {
        let params = self.fpk_params();
        let mut miller_ops = OpCounter::default();
        let mut final_ops = OpCounter::default();

        let mut f_num = Fpk::one();
        let mut f_den = Fpk::one();
        let mut t = Some(pt);

        let top_bit = 63 - self.r.leading_zeros();
        for bit in (0..top_bit).rev() {
            if let Some(cur) = t {
                t = self.miller_step_dbl(cur, s, &mut f_num, &mut f_den, &mut miller_ops);
            }
            if ((self.r >> bit) & 1) == 1 {
                if let Some(cur) = t {
                    t = self.miller_step_add(cur, pt, s, &mut f_num, &mut f_den, &mut miller_ops);
                } else {
                    t = Some(pt);
                }
            }
        }
        assert!(t.is_none(), "Miller loop did not end at O");
        let f_val = f_num.mul(&f_den.inv(&params, &mut miller_ops), &params, &mut miller_ops);

        // Final exponentiation: raise f_val to (p^k - 1) / r via binary powering with big-int exponent.
        let exp = compute_pk_minus_1_div_r(self.p, self.k, self.r);
        let res = pow_fpk_big(&f_val, &exp, &params, &mut final_ops);
        (res, miller_ops, final_ops)
    }

    /// Deterministically find a point S in E(F_{p^k}) \ E(F_p) with non-degenerate e_T(G, S) != 1.
    /// Uses square root in F_{p^k} via Tonelli-like helper or x_S = c0 + x with simple search.
    pub fn find_independent_point_s(&self) -> (Fpk, Fpk) {
        let params = self.fpk_params();
        let mut dummy = OpCounter::default();
        // We compute sqrt(rhs) in F_{p^k} by Tonelli-Shanks in F_{p^k}^*!
        // Group order is p^k - 1 (computed as exact big integer in Vec<u64> LE limbs).
        let pk_minus_1 = sub_one_big(&pow_big(self.p, self.k));
        let mut q = pk_minus_1.clone();
        let mut s_val = 0usize;
        while (q[0] & 1) == 0 {
            shr1_big(&mut q);
            s_val += 1;
        }
        // Find a quadratic non-residue z in F_{p^k}
        let exp_half = {
            let mut h = pk_minus_1.clone();
            shr1_big(&mut h);
            h
        };
        let mut z = Fpk::zero();
        for c0 in 1..200u64 {
            for c1 in 1..50u64 {
                let mut cand = Fpk::zero();
                cand.c[0] = c0 % self.p;
                cand.c[1] = c1 % self.p;
                let leg = pow_fpk_big(&cand, &exp_half, &params, &mut dummy);
                if leg != Fpk::one() && !leg.is_zero(self.k) {
                    z = cand;
                    break;
                }
            }
            if !z.is_zero(self.k) {
                break;
            }
        }
        assert!(!z.is_zero(self.k), "failed to find QNR in F_p^k");

        let q_plus_1_half = {
            let mut qp1 = q.clone();
            add_one_big(&mut qp1);
            shr1_big(&mut qp1);
            qp1
        };

        for c0 in 1..500u64 {
            let mut xs = Fpk::zero();
            xs.c[0] = c0 % self.p;
            xs.c[1] = 1; // guaranteed not in F_p
            let x2 = xs.sqr(&params, &mut dummy);
            let x3 = x2.mul(&xs, &params, &mut dummy);
            let ax = xs.mul(&Fpk::from_fp(self.a, self.p), &params, &mut dummy);
            let rhs = x3.add(&ax, &params, &mut dummy).add(&Fpk::from_fp(self.b, self.p), &params, &mut dummy);
            if rhs.is_zero(self.k) {
                continue;
            }
            let leg = pow_fpk_big(&rhs, &exp_half, &params, &mut dummy);
            if leg != Fpk::one() {
                continue;
            }
            // Tonelli-Shanks in F_{p^k}
            let mut m = s_val;
            let mut c_ts = pow_fpk_big(&z, &q, &params, &mut dummy);
            let mut t_ts = pow_fpk_big(&rhs, &q, &params, &mut dummy);
            let mut r_ts = pow_fpk_big(&rhs, &q_plus_1_half, &params, &mut dummy);
            while !t_ts.is_one(self.k) {
                let mut i = 1usize;
                let mut tmp = t_ts.sqr(&params, &mut dummy);
                while !tmp.is_one(self.k) {
                    tmp = tmp.sqr(&params, &mut dummy);
                    i += 1;
                }
                let mut b_ts = c_ts;
                for _ in 0..(m - i - 1) {
                    b_ts = b_ts.sqr(&params, &mut dummy);
                }
                m = i;
                c_ts = b_ts.sqr(&params, &mut dummy);
                t_ts = t_ts.mul(&c_ts, &params, &mut dummy);
                r_ts = r_ts.mul(&b_ts, &params, &mut dummy);
            }
            let pt = (xs, r_ts);
            debug_assert!(self.is_on_curve_fpk(pt));
            let (ev, _, _) = self.tate_pairing(self.g, &pt);
            if !ev.is_one(self.k) {
                let chk = ev.pow_u64(self.r, &params, &mut dummy);
                if chk.is_one(self.k) {
                    return pt;
                }
            }
        }
        panic!("failed to find independent point S in E(F_p^k)");
    }

    #[allow(dead_code)]
    pub fn neg_fp(&self, pt: (u64, u64)) -> (u64, u64) {
        (pt.0, fp_neg(pt.1, self.p))
    }

    pub fn check_curve_order_sanity(&self) -> bool {
        let mut ops = OpCounter::default();
        self.is_on_curve_fp(Some(self.g))
            && self.mul_fp(Some(self.g), self.r, &mut ops).is_none()
            && fp_pow_raw(self.p % self.r, self.k as u64, self.r) == 1
    }
}

/// Big-integer helpers (little-endian u64 limbs) for (p^k - 1)/r with p < 2^32, k <= 6.
fn mul_big_u64(a: &[u64], b: u64) -> Vec<u64> {
    let mut out = Vec::with_capacity(a.len() + 1);
    let mut carry = 0u128;
    for &limb in a {
        let cur = (limb as u128) * (b as u128) + carry;
        out.push(cur as u64);
        carry = cur >> 64;
    }
    if carry > 0 {
        out.push(carry as u64);
    }
    while out.len() > 1 && out.last() == Some(&0) {
        out.pop();
    }
    out
}

fn pow_big(base: u64, exp: usize) -> Vec<u64> {
    let mut res = vec![1u64];
    for _ in 0..exp {
        res = mul_big_u64(&res, base);
    }
    res
}

fn sub_one_big(a: &[u64]) -> Vec<u64> {
    let mut out = a.to_vec();
    for limb in &mut out {
        if *limb > 0 {
            *limb -= 1;
            break;
        }
        *limb = u64::MAX;
    }
    while out.len() > 1 && out.last() == Some(&0) {
        out.pop();
    }
    out
}

fn add_one_big(a: &mut Vec<u64>) {
    let mut carry = 1u64;
    for limb in a.iter_mut() {
        let (v, ov) = limb.overflowing_add(carry);
        *limb = v;
        carry = if ov { 1 } else { 0 };
        if carry == 0 {
            break;
        }
    }
    if carry > 0 {
        a.push(carry);
    }
}

fn shr1_big(a: &mut Vec<u64>) {
    let mut carry = 0u64;
    for limb in a.iter_mut().rev() {
        let next_carry = *limb & 1;
        *limb = (*limb >> 1) | (carry << 63);
        carry = next_carry;
    }
    while a.len() > 1 && a.last() == Some(&0) {
        a.pop();
    }
}

pub fn div_big_u64(a: &[u64], d: u64) -> (Vec<u64>, u64) {
    let mut q = vec![0u64; a.len()];
    let mut rem = 0u128;
    for i in (0..a.len()).rev() {
        let cur = (rem << 64) | (a[i] as u128);
        q[i] = (cur / (d as u128)) as u64;
        rem = cur % (d as u128);
    }
    while q.len() > 1 && q.last() == Some(&0) {
        q.pop();
    }
    (q, rem as u64)
}

pub fn compute_pk_minus_1_div_r(p: u64, k: usize, r: u64) -> Vec<u64> {
    let pm1 = sub_one_big(&pow_big(p, k));
    let (q, rem) = div_big_u64(&pm1, r);
    assert_eq!(rem, 0, "r does not divide p^k - 1");
    q
}

pub fn pow_fpk_big(base: &Fpk, exp: &[u64], params: &FpkParams, ops: &mut OpCounter) -> Fpk {
    let mut res = Fpk::one();
    let mut started = false;
    for &limb in exp.iter().rev() {
        for bit in (0..64).rev() {
            if started {
                res = res.sqr(params, ops);
            }
            if ((limb >> bit) & 1) == 1 {
                res = res.mul(base, params, ops);
                started = true;
            }
        }
    }
    res
}
