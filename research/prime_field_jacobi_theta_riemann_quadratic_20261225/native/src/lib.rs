#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

// ---------------------------------------------------------------------------
// Deterministic PRNG: splitmix64-v1
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo < hi);
        lo + (self.next_u64() % (hi - lo))
    }
}

// ---------------------------------------------------------------------------
// Prime Field F_p & Operation Counter
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
    pub group_ops: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    (if s >= p as u128 { s - p as u128 } else { s }) as u64
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, cnt: &mut OpCounter) -> u64 {
    cnt.fmul += 1;
    fp_mul(a, b, p)
}

#[inline]
pub fn fp_sqr_c(a: u64, p: u64, cnt: &mut OpCounter) -> u64 {
    cnt.fmul += 1;
    fp_mul(a, a, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    // Extended Euclidean algorithm over i128
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 {
        (t + p as i128) as u64
    } else {
        t as u64
    }
}

#[inline]
pub fn fp_inv_c(a: u64, p: u64, cnt: &mut OpCounter) -> u64 {
    cnt.finv += 1;
    fp_inv(a, p)
}

pub fn legendre_sym(a: u64, p: u64) -> i8 {
    let x = a % p;
    if x == 0 {
        return 0;
    }
    if fp_pow(x, (p - 1) >> 1, p) == 1 {
        1
    } else {
        -1
    }
}

pub fn fp_sqrt(a: u64, p: u64) -> Option<u64> {
    let x = a % p;
    if x == 0 {
        return Some(0);
    }
    if legendre_sym(x, p) != 1 {
        return None;
    }
    if p & 3 == 3 {
        return Some(fp_pow(x, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_sym(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(x, q, p);
    let mut r = fp_pow(x, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul(t, t, p);
        while tt != 1 {
            tt = fp_mul(tt, tt, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for d in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == d {
            return true;
        }
        if n.is_multiple_of(d) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 0..(s - 1) {
            x = fp_mul(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

// ---------------------------------------------------------------------------
// Hadamard H_4 & H_2 Transforms
// ---------------------------------------------------------------------------

#[inline]
pub fn hadamard_h4(v: [u64; 4], p: u64) -> [u64; 4] {
    let a = fp_add(v[0], v[1], p);
    let b = fp_sub(v[0], v[1], p);
    let c = fp_add(v[2], v[3], p);
    let d = fp_sub(v[2], v[3], p);
    [
        fp_add(a, c, p),
        fp_add(b, d, p),
        fp_sub(a, c, p),
        fp_sub(b, d, p),
    ]
}

#[inline]
pub fn sum_of_squares_4(v: [u64; 4], p: u64) -> u64 {
    let mut s = 0u64;
    for x in v {
        s = fp_add(s, fp_mul(x, x, p), p);
    }
    s
}

// ---------------------------------------------------------------------------
// Curve Models: Short Weierstrass, Jacobi Intersection P^3, Jacobi Theta P^3,
// Level-2 Theta P^1, and Exact 2-Isogeny Codomain
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum WeierPt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct JacWeierPt {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct JacobiPt {
    pub x: u64,
    pub y: u64,
    pub z: u64,
    pub t: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct ThetaPt {
    pub t0: u64,
    pub t1: u64,
    pub t2: u64,
    pub t3: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Lvl2Pt {
    pub u: u64,
    pub v: u64,
}

#[derive(Clone, Debug)]
pub struct ThetaCurve {
    pub id: usize,
    pub bits: u32,
    pub p: u64,
    pub cofactor: u64,
    pub order: u64,
    pub r: u64,
    pub has_theta: bool,
    // Nullwerte on E_theta: a0^4 = b0^4 + c0^4
    pub a0: u64,
    pub b0: u64,
    pub c0: u64,
    // 2-isogenous nullwerte on E'_theta: ap^4 = bp^4 + cp^4
    pub ap: u64,
    pub bp: u64,
    pub cp: u64,
    // Precomputed constants for E and E'
    pub a0_sq: u64,
    pub b0_sq: u64,
    pub c0_sq: u64,
    pub ap_sq: u64,
    pub bp_sq: u64,
    pub cp_sq: u64,
    pub inv_2ap: u64,
    pub inv_2cp: u64,
    pub inv_bp: u64,
    pub inv_a0b0: u64,
    pub inv_a0c0: u64,
    pub inv_b0c0: u64,
    pub inv_a0_sq: u64,
    pub inv_apbp: u64,
    pub inv_apcp: u64,
    pub inv_bpcp: u64,
    pub inv_ap_sq: u64,
    // Level-2 Kummer dual nullwerte A0 = ap^2 + cp^2, B0 = ap^2 - cp^2
    pub l2_a0: u64,
    pub l2_b0: u64,
    pub l2_a_over_b: u64,
    pub l2_ap_over_cp: u64,
    // Jacobi intersection k^2 = c0^4 / a0^4 (and codomain kp^2 = cp^4 / ap^4)
    pub k2: u64,
    pub kp2: u64,
    // Short Weierstrass y^2 = x^3 + a_w x + b_w (x_W = x_L - shift)
    pub shift: u64,
    pub a_w: u64,
    pub b_w: u64,
    // Generators in Jacobi intersection and Short Weierstrass
    pub gen_full_j: JacobiPt,
    pub gen_full_order: u64,
    pub gen_prime_j: JacobiPt,
    pub gen_prime_w: WeierPt,
}

impl ThetaCurve {
    #[allow(clippy::too_many_arguments)]
    pub fn from_theta_nullwerte(
        id: usize,
        bits: u32,
        p: u64,
        cofactor: u64,
        order: u64,
        a0: u64,
        b0: u64,
        c0: u64,
        ap: u64,
        bp: u64,
        cp: u64,
        gen_full_j: JacobiPt,
        gen_full_order: u64,
    ) -> Self {
        let a0_sq = fp_mul(a0, a0, p);
        let b0_sq = fp_mul(b0, b0, p);
        let c0_sq = fp_mul(c0, c0, p);
        let ap_sq = fp_mul(ap, ap, p);
        let bp_sq = fp_mul(bp, bp, p);
        let cp_sq = fp_mul(cp, cp, p);
        let k2 = fp_mul(fp_mul(c0_sq, c0_sq, p), fp_inv(fp_mul(a0_sq, a0_sq, p), p), p);
        let kp2 = fp_mul(fp_mul(cp_sq, cp_sq, p), fp_inv(fp_mul(ap_sq, ap_sq, p), p), p);
        let (shift, a_w, b_w) = legendre_to_weier_params(k2, p);
        let mut curve = Self {
            id,
            bits,
            p,
            cofactor,
            order,
            r: order / cofactor,
            has_theta: true,
            a0,
            b0,
            c0,
            ap,
            bp,
            cp,
            a0_sq,
            b0_sq,
            c0_sq,
            ap_sq,
            bp_sq,
            cp_sq,
            inv_2ap: fp_inv(fp_add(ap, ap, p), p),
            inv_2cp: fp_inv(fp_add(cp, cp, p), p),
            inv_bp: fp_inv(bp, p),
            inv_a0b0: fp_inv(fp_mul(a0, b0, p), p),
            inv_a0c0: fp_inv(fp_mul(a0, c0, p), p),
            inv_b0c0: fp_inv(fp_mul(b0, c0, p), p),
            inv_a0_sq: fp_inv(a0_sq, p),
            inv_apbp: fp_inv(fp_mul(ap, bp, p), p),
            inv_apcp: fp_inv(fp_mul(ap, cp, p), p),
            inv_bpcp: fp_inv(fp_mul(bp, cp, p), p),
            inv_ap_sq: fp_inv(ap_sq, p),
            l2_a0: fp_add(ap_sq, cp_sq, p),
            l2_b0: fp_sub(ap_sq, cp_sq, p),
            l2_a_over_b: fp_mul(fp_add(ap_sq, cp_sq, p), fp_inv(fp_sub(ap_sq, cp_sq, p), p), p),
            l2_ap_over_cp: fp_mul(ap, fp_inv(cp, p), p),
            k2,
            kp2,
            shift,
            a_w,
            b_w,
            gen_full_j,
            gen_full_order,
            gen_prime_j: JacobiPt {
                x: 0,
                y: 1,
                z: 1,
                t: 1,
            },
            gen_prime_w: WeierPt::Inf,
        };
        let mut dummy = OpCounter::default();
        let gp_j = curve.j_mul(gen_full_j, cofactor, &mut dummy);
        let gp_j = curve.j_normalize(gp_j);
        curve.gen_prime_j = gp_j;
        curve.gen_prime_w = curve.j_to_w(gp_j);
        curve
    }

    pub fn from_jacobi_h4(
        id: usize,
        bits: u32,
        p: u64,
        order: u64,
        k2: u64,
        gen_full_j: JacobiPt,
        gen_full_order: u64,
    ) -> Self {
        let (shift, a_w, b_w) = legendre_to_weier_params(k2, p);
        let mut curve = Self {
            id,
            bits,
            p,
            cofactor: 4,
            order,
            r: order / 4,
            has_theta: false,
            a0: 0,
            b0: 0,
            c0: 0,
            ap: 0,
            bp: 0,
            cp: 0,
            a0_sq: 0,
            b0_sq: 0,
            c0_sq: 0,
            ap_sq: 0,
            bp_sq: 0,
            cp_sq: 0,
            inv_2ap: 0,
            inv_2cp: 0,
            inv_bp: 0,
            inv_a0b0: 0,
            inv_a0c0: 0,
            inv_b0c0: 0,
            inv_a0_sq: 0,
            inv_apbp: 0,
            inv_apcp: 0,
            inv_bpcp: 0,
            inv_ap_sq: 0,
            l2_a0: 0,
            l2_b0: 0,
            l2_a_over_b: 0,
            l2_ap_over_cp: 0,
            k2,
            kp2: 0,
            shift,
            a_w,
            b_w,
            gen_full_j,
            gen_full_order,
            gen_prime_j: JacobiPt {
                x: 0,
                y: 1,
                z: 1,
                t: 1,
            },
            gen_prime_w: WeierPt::Inf,
        };
        let mut dummy = OpCounter::default();
        let gp_j = curve.j_mul(gen_full_j, 4, &mut dummy);
        let gp_j = curve.j_normalize(gp_j);
        curve.gen_prime_j = gp_j;
        curve.gen_prime_w = curve.j_to_w(gp_j);
        curve
    }

    // --- Short Weierstrass Affine Arithmetic ---

    pub fn w_is_on_curve(&self, pt: WeierPt) -> bool {
        let p = self.p;
        match pt {
            WeierPt::Inf => true,
            WeierPt::Aff(x, y) => {
                let lhs = fp_mul(y, y, p);
                let x2 = fp_mul(x, x, p);
                let rhs = fp_add(fp_add(fp_mul(x2, x, p), fp_mul(self.a_w, x, p), p), self.b_w, p);
                lhs == rhs
            }
        }
    }

    pub fn w_neg(&self, pt: WeierPt) -> WeierPt {
        match pt {
            WeierPt::Inf => WeierPt::Inf,
            WeierPt::Aff(x, y) => WeierPt::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn w_add(&self, p1: WeierPt, p2: WeierPt, cnt: &mut OpCounter) -> WeierPt {
        cnt.group_ops += 1;
        let p = self.p;
        match (p1, p2) {
            (WeierPt::Inf, q) => q,
            (q, WeierPt::Inf) => q,
            (WeierPt::Aff(x1, y1), WeierPt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return WeierPt::Inf;
                    }
                    let x1_2 = fp_sqr_c(x1, p, cnt);
                    let num = fp_add(fp_add(fp_add(x1_2, x1_2, p), x1_2, p), self.a_w, p);
                    let den = fp_add(y1, y1, p);
                    let lam = fp_mul_c(num, fp_inv_c(den, p, cnt), p, cnt);
                    let x3 = fp_sub(fp_sub(fp_sqr_c(lam, p, cnt), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, cnt), y1, p);
                    WeierPt::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = fp_sub(x2, x1, p);
                    let lam = fp_mul_c(num, fp_inv_c(den, p, cnt), p, cnt);
                    let x3 = fp_sub(fp_sub(fp_sqr_c(lam, p, cnt), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, cnt), y1, p);
                    WeierPt::Aff(x3, y3)
                }
            }
        }
    }

    pub fn w_mul_affine(&self, base: WeierPt, k: u64, cnt: &mut OpCounter) -> WeierPt {
        let mut res = WeierPt::Inf;
        let mut acc = base;
        let mut n = k;
        while n > 0 {
            if n & 1 == 1 {
                res = self.w_add(res, acc, cnt);
            }
            n >>= 1;
            if n > 0 {
                acc = self.w_add(acc, acc, cnt);
            }
        }
        res
    }

    // --- Short Weierstrass Jacobian Projective Arithmetic (dbl-2007-bl / add-2007-bl) ---

    pub fn w_to_jac(&self, pt: WeierPt) -> JacWeierPt {
        match pt {
            WeierPt::Inf => JacWeierPt { x: 1, y: 1, z: 0 },
            WeierPt::Aff(x, y) => JacWeierPt { x, y, z: 1 },
        }
    }

    pub fn jac_to_w(&self, pt: JacWeierPt, cnt: &mut OpCounter) -> WeierPt {
        if pt.z == 0 {
            return WeierPt::Inf;
        }
        let p = self.p;
        let zinv = fp_inv_c(pt.z, p, cnt);
        let zinv2 = fp_sqr_c(zinv, p, cnt);
        let zinv3 = fp_mul_c(zinv2, zinv, p, cnt);
        let x = fp_mul_c(pt.x, zinv2, p, cnt);
        let y = fp_mul_c(pt.y, zinv3, p, cnt);
        WeierPt::Aff(x, y)
    }

    pub fn jac_dbl(&self, q: JacWeierPt, cnt: &mut OpCounter) -> JacWeierPt {
        cnt.group_ops += 1;
        let p = self.p;
        if q.z == 0 || q.y == 0 {
            return JacWeierPt { x: 1, y: 1, z: 0 };
        }
        let xx = fp_sqr_c(q.x, p, cnt);
        let yy = fp_sqr_c(q.y, p, cnt);
        let yyyy = fp_sqr_c(yy, p, cnt);
        let zz = fp_sqr_c(q.z, p, cnt);
        let s = {
            let t = fp_add(q.x, yy, p);
            let t2 = fp_sqr_c(t, p, cnt);
            let d = fp_sub(fp_sub(t2, xx, p), yyyy, p);
            fp_add(d, d, p)
        };
        let zzzz = fp_sqr_c(zz, p, cnt);
        let m = fp_add(
            fp_add(fp_add(xx, xx, p), xx, p),
            fp_mul_c(self.a_w, zzzz, p, cnt),
            p,
        );
        let x3 = fp_sub(fp_sqr_c(m, p, cnt), fp_add(s, s, p), p);
        let eight_y4 = {
            let y2 = fp_add(yyyy, yyyy, p);
            let y4 = fp_add(y2, y2, p);
            fp_add(y4, y4, p)
        };
        let y3 = fp_sub(fp_mul_c(m, fp_sub(s, x3, p), p, cnt), eight_y4, p);
        let yz = fp_mul_c(q.y, q.z, p, cnt);
        let z3 = fp_add(yz, yz, p);
        JacWeierPt {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn jac_add(&self, p1: JacWeierPt, p2: JacWeierPt, cnt: &mut OpCounter) -> JacWeierPt {
        if p1.z == 0 {
            return p2;
        }
        if p2.z == 0 {
            return p1;
        }
        let p = self.p;
        let z1z1 = fp_sqr_c(p1.z, p, cnt);
        let z2z2 = fp_sqr_c(p2.z, p, cnt);
        let u1 = fp_mul_c(p1.x, z2z2, p, cnt);
        let u2 = fp_mul_c(p2.x, z1z1, p, cnt);
        let s1 = fp_mul_c(p1.y, fp_mul_c(p2.z, z2z2, p, cnt), p, cnt);
        let s2 = fp_mul_c(p2.y, fp_mul_c(p1.z, z1z1, p, cnt), p, cnt);
        if u1 == u2 {
            if s1 == s2 {
                return self.jac_dbl(p1, cnt);
            }
            return JacWeierPt { x: 1, y: 1, z: 0 };
        }
        cnt.group_ops += 1;
        let h = fp_sub(u2, u1, p);
        let i = {
            let h2 = fp_add(h, h, p);
            fp_sqr_c(h2, p, cnt)
        };
        let j = fp_mul_c(h, i, p, cnt);
        let r = {
            let d = fp_sub(s2, s1, p);
            fp_add(d, d, p)
        };
        let v = fp_mul_c(u1, i, p, cnt);
        let x3 = fp_sub(fp_sub(fp_sqr_c(r, p, cnt), j, p), fp_add(v, v, p), p);
        let s1j = fp_mul_c(s1, j, p, cnt);
        let y3 = fp_sub(
            fp_mul_c(r, fp_sub(v, x3, p), p, cnt),
            fp_add(s1j, s1j, p),
            p,
        );
        let z1pz2 = fp_add(p1.z, p2.z, p);
        let z3 = fp_mul_c(
            fp_sub(fp_sub(fp_sqr_c(z1pz2, p, cnt), z1z1, p), z2z2, p),
            h,
            p,
            cnt,
        );
        JacWeierPt {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn w_mul_projective(&self, base: WeierPt, k: u64, cnt: &mut OpCounter) -> WeierPt {
        let mut res = JacWeierPt { x: 1, y: 1, z: 0 };
        let mut acc = self.w_to_jac(base);
        let mut n = k;
        while n > 0 {
            if n & 1 == 1 {
                res = self.jac_add(res, acc, cnt);
            }
            n >>= 1;
            if n > 0 {
                acc = self.jac_dbl(acc, cnt);
            }
        }
        self.jac_to_w(res, cnt)
    }

    // --- Jacobi Intersection P^3 Arithmetic ---

    pub fn j_id() -> JacobiPt {
        JacobiPt {
            x: 0,
            y: 1,
            z: 1,
            t: 1,
        }
    }

    pub fn j_is_on_curve(&self, pt: JacobiPt, kk2: u64) -> bool {
        let p = self.p;
        if pt.x == 0 && pt.y == 0 && pt.z == 0 && pt.t == 0 {
            return false;
        }
        let x2 = fp_mul(pt.x, pt.x, p);
        let y2 = fp_mul(pt.y, pt.y, p);
        let z2 = fp_mul(pt.z, pt.z, p);
        let t2 = fp_mul(pt.t, pt.t, p);
        fp_add(x2, y2, p) == z2 && fp_add(fp_mul(kk2, x2, p), t2, p) == z2
    }

    pub fn j_neg(&self, pt: JacobiPt) -> JacobiPt {
        JacobiPt {
            x: fp_neg(pt.x, self.p),
            y: pt.y,
            z: pt.z,
            t: pt.t,
        }
    }

    pub fn j_proj_eq(&self, a: JacobiPt, b: JacobiPt) -> bool {
        let p = self.p;
        let va = [a.x, a.y, a.z, a.t];
        let vb = [b.x, b.y, b.z, b.t];
        if va.iter().all(|&x| x == 0) || vb.iter().all(|&x| x == 0) {
            return false;
        }
        for i in 0..4 {
            for j in (i + 1)..4 {
                if fp_mul(va[i], vb[j], p) != fp_mul(va[j], vb[i], p) {
                    return false;
                }
            }
        }
        true
    }

    pub fn j_normalize(&self, pt: JacobiPt) -> JacobiPt {
        let p = self.p;
        if pt.z != 0 {
            let iz = fp_inv(pt.z, p);
            JacobiPt {
                x: fp_mul(pt.x, iz, p),
                y: fp_mul(pt.y, iz, p),
                z: 1,
                t: fp_mul(pt.t, iz, p),
            }
        } else if pt.x != 0 {
            let ix = fp_inv(pt.x, p);
            JacobiPt {
                x: 1,
                y: fp_mul(pt.y, ix, p),
                z: 0,
                t: fp_mul(pt.t, ix, p),
            }
        } else {
            pt
        }
    }

    pub fn j_add_kk2(
        &self,
        p1: JacobiPt,
        p2: JacobiPt,
        kk2: u64,
        cnt: &mut OpCounter,
    ) -> JacobiPt {
        cnt.group_ops += 1;
        let p = self.p;
        let x1z1 = fp_mul_c(p1.x, p1.z, p, cnt);
        let y1t1 = fp_mul_c(p1.y, p1.t, p, cnt);
        let x2z2 = fp_mul_c(p2.x, p2.z, p, cnt);
        let y2t2 = fp_mul_c(p2.y, p2.t, p, cnt);
        let y1z1 = fp_mul_c(p1.y, p1.z, p, cnt);
        let y2z2 = fp_mul_c(p2.y, p2.z, p, cnt);
        let x1t1 = fp_mul_c(p1.x, p1.t, p, cnt);
        let x2t2 = fp_mul_c(p2.x, p2.t, p, cnt);
        let t1z1 = fp_mul_c(p1.t, p1.z, p, cnt);
        let t2z2 = fp_mul_c(p2.t, p2.z, p, cnt);
        let x1y1 = fp_mul_c(p1.x, p1.y, p, cnt);
        let x2y2 = fp_mul_c(p2.x, p2.y, p, cnt);
        let z1z2 = fp_mul_c(p1.z, p2.z, p, cnt);
        let x1x2 = fp_mul_c(p1.x, p2.x, p, cnt);

        let x3 = fp_add(fp_mul_c(x1z1, y2t2, p, cnt), fp_mul_c(y1t1, x2z2, p, cnt), p);
        let y3 = fp_sub(fp_mul_c(y1z1, y2z2, p, cnt), fp_mul_c(x1t1, x2t2, p, cnt), p);
        let t3 = fp_sub(
            fp_mul_c(t1z1, t2z2, p, cnt),
            fp_mul_c(kk2, fp_mul_c(x1y1, x2y2, p, cnt), p, cnt),
            p,
        );
        let z3 = fp_sub(
            fp_sqr_c(z1z2, p, cnt),
            fp_mul_c(kk2, fp_sqr_c(x1x2, p, cnt), p, cnt),
            p,
        );
        if x3 != 0 || y3 != 0 || z3 != 0 || t3 != 0 {
            return JacobiPt {
                x: x3,
                y: y3,
                z: z3,
                t: t3,
            };
        }
        // Bosma-Lenstra dual chart
        let x1z2 = fp_mul_c(p1.x, p2.z, p, cnt);
        let x2z1 = fp_mul_c(p2.x, p1.z, p, cnt);
        let dx3 = fp_sub(fp_sqr_c(x1z2, p, cnt), fp_sqr_c(x2z1, p, cnt), p);
        let dy3 = fp_sub(fp_mul_c(x1y1, t2z2, p, cnt), fp_mul_c(x2y2, t1z1, p, cnt), p);
        let dt3 = fp_sub(fp_mul_c(x1t1, y2z2, p, cnt), fp_mul_c(x2t2, y1z1, p, cnt), p);
        let dz3 = fp_sub(fp_mul_c(x1z1, y2t2, p, cnt), fp_mul_c(y1t1, x2z2, p, cnt), p);
        if dx3 != 0 || dy3 != 0 || dz3 != 0 || dt3 != 0 {
            return JacobiPt {
                x: dx3,
                y: dy3,
                z: dz3,
                t: dt3,
            };
        }
        // If P == -Q on 4-torsion exceptional locus
        Self::j_id()
    }

    pub fn j_add(&self, p1: JacobiPt, p2: JacobiPt, cnt: &mut OpCounter) -> JacobiPt {
        self.j_add_kk2(p1, p2, self.k2, cnt)
    }

    pub fn j_mul(&self, base: JacobiPt, k: u64, cnt: &mut OpCounter) -> JacobiPt {
        let mut res = Self::j_id();
        let mut acc = base;
        let mut n = k;
        while n > 0 {
            if n & 1 == 1 {
                res = self.j_add(res, acc, cnt);
            }
            n >>= 1;
            if n > 0 {
                acc = self.j_add(acc, acc, cnt);
            }
        }
        res
    }

    // --- Exact Birational Isomorphism E_J <-> Short Weierstrass ---

    pub fn j_to_w(&self, pt: JacobiPt) -> WeierPt {
        let p = self.p;
        if pt.x == 0 {
            if pt.y == pt.z && pt.t == pt.z {
                return WeierPt::Inf;
            }
            let x_l = if fp_add(pt.y, pt.z, p) == 0 && pt.t == pt.z {
                1
            } else if pt.y == pt.z && fp_add(pt.t, pt.z, p) == 0 {
                self.k2
            } else {
                0
            };
            return WeierPt::Aff(fp_sub(x_l, self.shift, p), 0);
        }
        let den = fp_sub(pt.z, pt.y, p);
        let inv_den = fp_inv(den, p);
        let zpt = fp_add(pt.z, pt.t, p);
        let x_l = fp_mul(zpt, inv_den, p);
        let y_l = fp_mul(
            fp_mul(zpt, fp_add(pt.t, pt.y, p), p),
            fp_inv(fp_mul(pt.x, den, p), p),
            p,
        );
        WeierPt::Aff(fp_sub(x_l, self.shift, p), y_l)
    }

    pub fn w_to_j(&self, pt: WeierPt) -> JacobiPt {
        let p = self.p;
        match pt {
            WeierPt::Inf => Self::j_id(),
            WeierPt::Aff(xw, yw) => {
                let x_l = fp_add(xw, self.shift, p);
                if yw == 0 {
                    if x_l == 1 {
                        return JacobiPt {
                            x: 0,
                            y: p - 1,
                            z: 1,
                            t: 1,
                        };
                    } else if x_l == self.k2 {
                        return JacobiPt {
                            x: 0,
                            y: 1,
                            z: 1,
                            t: p - 1,
                        };
                    } else {
                        return JacobiPt {
                            x: 0,
                            y: p - 1,
                            z: 1,
                            t: p - 1,
                        };
                    }
                }
                let v = fp_mul(fp_mul(x_l, fp_sub(x_l, 1, p), p), fp_inv(yw, p), p);
                let v2 = fp_mul(v, v, p);
                let x = fp_add(v, v, p);
                let y = fp_sub(v2, 1, p);
                let z = fp_add(v2, 1, p);
                let t = fp_sub(fp_add(x_l, x_l, p), z, p);
                JacobiPt { x, y, z, t }
            }
        }
    }

    // --- Jacobi Theta P^3 (theta_00 : theta_01 : theta_10 : theta_11) ---

    pub fn j_to_theta(&self, pt: JacobiPt) -> ThetaPt {
        let p = self.p;
        ThetaPt {
            t0: fp_mul(self.a0_sq, pt.t, p),
            t1: fp_mul(fp_mul(self.a0, self.b0, p), pt.z, p),
            t2: fp_mul(fp_mul(self.a0, self.c0, p), pt.y, p),
            t3: fp_mul(fp_mul(self.b0, self.c0, p), pt.x, p),
        }
    }

    pub fn theta_to_j(&self, th: ThetaPt) -> JacobiPt {
        let p = self.p;
        JacobiPt {
            x: fp_mul(th.t3, self.inv_b0c0, p),
            y: fp_mul(th.t2, self.inv_a0c0, p),
            z: fp_mul(th.t1, self.inv_a0b0, p),
            t: fp_mul(th.t0, self.inv_a0_sq, p),
        }
    }

    pub fn theta_to_j_prime(&self, th: ThetaPt) -> JacobiPt {
        let p = self.p;
        JacobiPt {
            x: fp_mul(th.t3, self.inv_bpcp, p),
            y: fp_mul(th.t2, self.inv_apcp, p),
            z: fp_mul(th.t1, self.inv_apbp, p),
            t: fp_mul(th.t0, self.inv_ap_sq, p),
        }
    }

    pub fn theta_is_on_curve(&self, th: ThetaPt) -> bool {
        let p = self.p;
        if th.t0 == 0 && th.t1 == 0 && th.t2 == 0 && th.t3 == 0 {
            return false;
        }
        let s0 = fp_mul(th.t0, th.t0, p);
        let s1 = fp_mul(th.t1, th.t1, p);
        let s2 = fp_mul(th.t2, th.t2, p);
        let s3 = fp_mul(th.t3, th.t3, p);
        let eq1 = fp_add(fp_mul(self.c0_sq, s3, p), fp_mul(self.b0_sq, s0, p), p)
            == fp_mul(self.a0_sq, s1, p);
        let eq2 = fp_add(fp_mul(self.a0_sq, s3, p), fp_mul(self.b0_sq, s2, p), p)
            == fp_mul(self.c0_sq, s1, p);
        eq1 && eq2
    }

    pub fn theta_is_on_codomain(&self, th: ThetaPt) -> bool {
        let p = self.p;
        if th.t0 == 0 && th.t1 == 0 && th.t2 == 0 && th.t3 == 0 {
            return false;
        }
        let s0 = fp_mul(th.t0, th.t0, p);
        let s1 = fp_mul(th.t1, th.t1, p);
        let s2 = fp_mul(th.t2, th.t2, p);
        let s3 = fp_mul(th.t3, th.t3, p);
        let eq1 = fp_add(fp_mul(self.cp_sq, s3, p), fp_mul(self.bp_sq, s0, p), p)
            == fp_mul(self.ap_sq, s1, p);
        let eq2 = fp_add(fp_mul(self.ap_sq, s3, p), fp_mul(self.bp_sq, s2, p), p)
            == fp_mul(self.cp_sq, s1, p);
        eq1 && eq2
    }

    pub fn theta_proj_eq(&self, a: ThetaPt, b: ThetaPt) -> bool {
        let p = self.p;
        let va = [a.t0, a.t1, a.t2, a.t3];
        let vb = [b.t0, b.t1, b.t2, b.t3];
        if va.iter().all(|&x| x == 0) || vb.iter().all(|&x| x == 0) {
            return false;
        }
        for i in 0..4 {
            for j in (i + 1)..4 {
                if fp_mul(va[i], vb[j], p) != fp_mul(va[j], vb[i], p) {
                    return false;
                }
            }
        }
        true
    }

    /// Exact P^3 Riemann quadratic differential addition (DLMF 20.7.1-20.7.4):
    /// Given P, Q, P - Q on E_theta with nonzero coordinates in P - Q, returns P + Q.
    pub fn riemann_p3_diff_add(
        &self,
        pt_p: ThetaPt,
        pt_q: ThetaPt,
        pt_d: ThetaPt,
    ) -> Option<ThetaPt> {
        let p = self.p;
        if pt_d.t0 == 0 || pt_d.t1 == 0 || pt_d.t2 == 0 || pt_d.t3 == 0 {
            return None;
        }
        let p0 = fp_mul(pt_p.t0, pt_p.t0, p);
        let p1 = fp_mul(pt_p.t1, pt_p.t1, p);
        let p2 = fp_mul(pt_p.t2, pt_p.t2, p);
        let p3 = fp_mul(pt_p.t3, pt_p.t3, p);
        let q0 = fp_mul(pt_q.t0, pt_q.t0, p);
        let q1 = fp_mul(pt_q.t1, pt_q.t1, p);
        let q2 = fp_mul(pt_q.t2, pt_q.t2, p);
        let q3 = fp_mul(pt_q.t3, pt_q.t3, p);
        let p3q3 = fp_mul(p3, q3, p);

        let n0 = fp_add(fp_mul(p0, q0, p), p3q3, p);
        let n1 = fp_sub(fp_mul(p1, q1, p), p3q3, p);
        let n2 = fp_sub(fp_mul(p2, q2, p), p3q3, p);
        let n3 = fp_sub(fp_mul(p3, q1, p), fp_mul(p1, q3, p), p);

        let t0 = fp_mul(n0, fp_inv(fp_mul(self.a0_sq, pt_d.t0, p), p), p);
        let t1 = fp_mul(n1, fp_inv(fp_mul(self.b0_sq, pt_d.t1, p), p), p);
        let t2 = fp_mul(n2, fp_inv(fp_mul(self.c0_sq, pt_d.t2, p), p), p);
        let t3 = fp_mul(n3, fp_inv(fp_mul(self.b0_sq, pt_d.t3, p), p), p);
        Some(ThetaPt { t0, t1, t2, t3 })
    }

    /// Exact O(1) Lubicz-Robert / Landen Hadamard-squaring 2-isogeny phi_2: E_theta -> E'_theta.
    /// Zero Velu loops, zero inversions, 8 F_p multiplications total.
    pub fn phi2_isogeny(&self, th: ThetaPt, cnt: &mut OpCounter) -> ThetaPt {
        let p = self.p;
        let s0 = fp_sqr_c(th.t0, p, cnt);
        let s1 = fp_sqr_c(th.t1, p, cnt);
        // Hadamard H_2 butterfly on (s0, s1)
        let h_plus = fp_add(s0, s1, p);
        let h_minus = fp_sub(s0, s1, p);
        let tp0 = fp_mul_c(h_plus, self.inv_2ap, p, cnt);
        let tp1 = fp_mul_c(fp_mul_c(th.t0, th.t1, p, cnt), self.inv_bp, p, cnt);
        let tp2 = fp_mul_c(h_minus, self.inv_2cp, p, cnt);
        let tp3 = fp_mul_c(fp_mul_c(th.t2, th.t3, p, cnt), self.inv_bp, p, cnt);
        ThetaPt {
            t0: tp0,
            t1: tp1,
            t2: tp2,
            t3: tp3,
        }
    }

    // --- Level-2 Theta Kummer Line P^1 & Inversion-Free Hadamard Ladder ---

    pub fn theta_to_lvl2(&self, th: ThetaPt) -> Lvl2Pt {
        let p = self.p;
        let s0 = fp_mul(th.t0, th.t0, p);
        let s1 = fp_mul(th.t1, th.t1, p);
        Lvl2Pt {
            u: fp_mul(fp_add(s0, s1, p), self.inv_2ap, p),
            v: fp_mul(fp_sub(s0, s1, p), self.inv_2cp, p),
        }
    }

    pub fn lvl2_null(&self) -> Lvl2Pt {
        Lvl2Pt {
            u: self.ap,
            v: self.cp,
        }
    }

    pub fn lvl2_proj_eq(&self, a: Lvl2Pt, b: Lvl2Pt) -> bool {
        let p = self.p;
        (a.u != 0 || a.v != 0)
            && (b.u != 0 || b.v != 0)
            && fp_mul(a.u, b.v, p) == fp_mul(a.v, b.u, p)
    }

    /// Inversion-free Level-2 Hadamard H_2 Riemann differential addition (10 fmul, 0 finv).
    pub fn lvl2_diff_add(
        &self,
        pt_p: Lvl2Pt,
        pt_q: Lvl2Pt,
        pt_d: Lvl2Pt,
        cnt: &mut OpCounter,
    ) -> Lvl2Pt {
        cnt.group_ops += 1;
        let p = self.p;
        let pu2 = fp_sqr_c(pt_p.u, p, cnt);
        let pv2 = fp_sqr_c(pt_p.v, p, cnt);
        let hp0 = fp_add(pu2, pv2, p);
        let hp1 = fp_sub(pu2, pv2, p);

        let qu2 = fp_sqr_c(pt_q.u, p, cnt);
        let qv2 = fp_sqr_c(pt_q.v, p, cnt);
        let hq0 = fp_add(qu2, qv2, p);
        let hq1 = fp_sub(qu2, qv2, p);

        let r0 = fp_mul_c(self.l2_b0, fp_mul_c(hp0, hq0, p, cnt), p, cnt);
        let r1 = fp_mul_c(self.l2_a0, fp_mul_c(hp1, hq1, p, cnt), p, cnt);
        let us = fp_mul_c(fp_add(r0, r1, p), pt_d.v, p, cnt);
        let vs = fp_mul_c(fp_sub(r0, r1, p), pt_d.u, p, cnt);
        Lvl2Pt { u: us, v: vs }
    }

    /// Inversion-free Level-2 Hadamard H_2 doubling (8 fmul, 0 finv).
    pub fn lvl2_dbl(&self, pt_p: Lvl2Pt, cnt: &mut OpCounter) -> Lvl2Pt {
        cnt.group_ops += 1;
        let p = self.p;
        let pu2 = fp_sqr_c(pt_p.u, p, cnt);
        let pv2 = fp_sqr_c(pt_p.v, p, cnt);
        let hp0 = fp_add(pu2, pv2, p);
        let hp1 = fp_sub(pu2, pv2, p);
        let r0 = fp_mul_c(self.l2_b0, fp_sqr_c(hp0, p, cnt), p, cnt);
        let r1 = fp_mul_c(self.l2_a0, fp_sqr_c(hp1, p, cnt), p, cnt);
        let us = fp_mul_c(fp_add(r0, r1, p), self.cp, p, cnt);
        let vs = fp_mul_c(fp_sub(r0, r1, p), self.ap, p, cnt);
        Lvl2Pt { u: us, v: vs }
    }

    /// Joint Montgomery-style Level-2 Theta Hadamard Differential Ladder (11 fmul/bit, 0 finv when normalized).
    pub fn lvl2_ladder(&self, base: Lvl2Pt, k: u64, cnt: &mut OpCounter) -> Lvl2Pt {
        if k == 0 {
            return self.lvl2_null();
        }
        if k == 1 {
            return base;
        }
        let p = self.p;
        let base_u_over_v = if base.v == 1 {
            base.u
        } else {
            fp_mul_c(base.u, fp_inv_c(base.v, p, cnt), p, cnt)
        };
        let mut r0 = self.lvl2_null();
        let mut r1 = base;
        let top = 63 - k.leading_zeros();
        for bit_idx in (0..=top).rev() {
            let bit = (k >> bit_idx) & 1;
            // 4 squarings shared across differential add and doubling
            let r0u2 = fp_sqr_c(r0.u, p, cnt);
            let r0v2 = fp_sqr_c(r0.v, p, cnt);
            let h0p = fp_add(r0u2, r0v2, p);
            let h0m = fp_sub(r0u2, r0v2, p);

            let r1u2 = fp_sqr_c(r1.u, p, cnt);
            let r1v2 = fp_sqr_c(r1.v, p, cnt);
            let h1p = fp_add(r1u2, r1v2, p);
            let h1m = fp_sub(r1u2, r1v2, p);

            let da0 = fp_mul_c(h0p, h1p, p, cnt);
            cnt.group_ops += 2;
            if bit == 0 {
                // Scale h0m ONCE by A0/B0 and reuse in BOTH diff-add and doubling!
                let h0m_s = fp_mul_c(self.l2_a_over_b, h0m, p, cnt);
                let da1 = fp_mul_c(h0m_s, h1m, p, cnt);
                let sum = Lvl2Pt {
                    u: fp_add(da0, da1, p),
                    v: fp_mul_c(fp_sub(da0, da1, p), base_u_over_v, p, cnt),
                };
                let d0 = fp_sqr_c(h0p, p, cnt);
                let d1 = fp_mul_c(h0m_s, h0m, p, cnt);
                r0 = Lvl2Pt {
                    u: fp_add(d0, d1, p),
                    v: fp_mul_c(fp_sub(d0, d1, p), self.l2_ap_over_cp, p, cnt),
                };
                r1 = sum;
            } else {
                // Scale h1m ONCE by A0/B0 and reuse in BOTH diff-add and doubling!
                let h1m_s = fp_mul_c(self.l2_a_over_b, h1m, p, cnt);
                let da1 = fp_mul_c(h1m_s, h0m, p, cnt);
                let sum = Lvl2Pt {
                    u: fp_add(da0, da1, p),
                    v: fp_mul_c(fp_sub(da0, da1, p), base_u_over_v, p, cnt),
                };
                let d0 = fp_sqr_c(h1p, p, cnt);
                let d1 = fp_mul_c(h1m_s, h1m, p, cnt);
                r0 = sum;
                r1 = Lvl2Pt {
                    u: fp_add(d0, d1, p),
                    v: fp_mul_c(fp_sub(d0, d1, p), self.l2_ap_over_cp, p, cnt),
                };
            }
        }
        r0
    }

    // --- Semaev S_3 & Eliminated Jacobi S_{3,J} Evaluation ---

    pub fn semaev_s3_eval(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let d12 = fp_sub(x1, x2, p);
        let t1 = fp_mul(fp_mul(d12, d12, p), fp_mul(x3, x3, p), p);
        let s12 = fp_add(x1, x2, p);
        let p12 = fp_mul(x1, x2, p);
        let mid_inner = fp_add(
            fp_mul(s12, fp_add(p12, self.a_w, p), p),
            fp_add(self.b_w, self.b_w, p),
            p,
        );
        let t2 = fp_mul(fp_add(mid_inner, mid_inner, p), x3, p);
        let pm_a = fp_sub(p12, self.a_w, p);
        let four_b = fp_mul(4, self.b_w, p);
        let t3 = fp_sub(fp_mul(pm_a, pm_a, p), fp_mul(four_b, s12, p), p);
        fp_add(fp_sub(t1, t2, p), t3, p)
    }

    /// Exact eliminated symmetric bi-degree (2,2,2) polynomial in u_i = (X_i/Z_i)^2
    /// obtained by eliminating (y_i, t_i) from the 9-variable P^3 Jacobi quadric system.
    pub fn eliminated_jacobi_s3_eval(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let u1 = fp_mul(x1, x1, p);
        let u2 = fp_mul(x2, x2, p);
        let u3 = fp_mul(x3, x3, p);
        let k2u1u2 = fp_mul(self.k2, fp_mul(u1, u2, p), p);
        let dm = fp_sub(1, k2u1u2, p);
        let t1 = fp_mul(fp_mul(u3, u3, p), fp_mul(dm, dm, p), p);
        let s12 = fp_add(u1, u2, p);
        let dp = fp_add(1, k2u1u2, p);
        let one_pk2 = fp_add(1, self.k2, p);
        let mid_inner = fp_sub(
            fp_mul(s12, dp, p),
            fp_mul(fp_add(one_pk2, one_pk2, p), fp_mul(u1, u2, p), p),
            p,
        );
        let t2 = fp_mul(fp_add(mid_inner, mid_inner, p), u3, p);
        let diff = fp_sub(u1, u2, p);
        let t3 = fp_mul(diff, diff, p);
        fp_add(fp_sub(t1, t2, p), t3, p)
    }
}

pub fn legendre_to_weier_params(k2: u64, p: u64) -> (u64, u64, u64) {
    let s1 = fp_add(1, k2, p);
    let inv3 = fp_inv(3, p);
    let inv9 = fp_mul(inv3, inv3, p);
    let shift = fp_mul(s1, inv3, p);
    let s1_sq = fp_mul(s1, s1, p);
    let a_w = fp_sub(k2, fp_mul(s1_sq, inv3, p), p);
    let two_s1_sq_div9 = fp_mul(fp_add(s1_sq, s1_sq, p), inv9, p);
    let b_w = fp_mul(shift, fp_sub(k2, two_s1_sq_div9, p), p);
    (shift, a_w, b_w)
}

// ---------------------------------------------------------------------------
// Fast Exact Point Counting (Shanks-Mestre BSGS with 4|N known!)
// ---------------------------------------------------------------------------

fn weier_add_raw(p1: WeierPt, p2: WeierPt, a_w: u64, p: u64) -> WeierPt {
    match (p1, p2) {
        (WeierPt::Inf, q) => q,
        (q, WeierPt::Inf) => q,
        (WeierPt::Aff(x1, y1), WeierPt::Aff(x2, y2)) => {
            if x1 == x2 {
                if fp_add(y1, y2, p) == 0 {
                    return WeierPt::Inf;
                }
                let x1_2 = fp_mul(x1, x1, p);
                let num = fp_add(fp_add(fp_add(x1_2, x1_2, p), x1_2, p), a_w, p);
                let lam = fp_mul(num, fp_inv(fp_add(y1, y1, p), p), p);
                let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                WeierPt::Aff(x3, y3)
            } else {
                let lam = fp_mul(fp_sub(y2, y1, p), fp_inv(fp_sub(x2, x1, p), p), p);
                let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                WeierPt::Aff(x3, y3)
            }
        }
    }
}

fn weier_mul_raw(base: WeierPt, mut k: u64, a_w: u64, p: u64) -> WeierPt {
    let mut res = WeierPt::Inf;
    let mut acc = base;
    while k > 0 {
        if k & 1 == 1 {
            res = weier_add_raw(res, acc, a_w, p);
        }
        k >>= 1;
        if k > 0 {
            acc = weier_add_raw(acc, acc, a_w, p);
        }
    }
    res
}

fn exact_order_from_multiple(pt: WeierPt, mult: u64, a_w: u64, p: u64) -> u64 {
    let mut ord = mult;
    let mut tmp = mult;
    let mut d = 2u64;
    while d * d <= tmp {
        if tmp.is_multiple_of(d) {
            while tmp.is_multiple_of(d) {
                tmp /= d;
            }
            while ord.is_multiple_of(d)
                && weier_mul_raw(pt, ord / d, a_w, p) == WeierPt::Inf
            {
                ord /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if tmp > 1 && ord.is_multiple_of(tmp) && weier_mul_raw(pt, ord / tmp, a_w, p) == WeierPt::Inf {
        ord /= tmp;
    }
    ord
}

/// Exact order #E(F_p) for Legendre curve y^2 = x(x-1)(x-k^2) using direct count for p <= 32768
/// and exact Shanks-Mestre BSGS (with guaranteed 4 | #E(F_p)) for larger p.
pub fn count_legendre_order(p: u64, k2: u64) -> u64 {
    if p <= 20_000 {
        let mut cnt = 1u64;
        for x in 0..p {
            let rhs = fp_mul(fp_mul(x, fp_sub(x, 1, p), p), fp_sub(x, k2, p), p);
            let ls = legendre_sym(rhs, p);
            if ls == 0 {
                cnt += 1;
            } else if ls == 1 {
                cnt += 2;
            }
        }
        return cnt;
    }
    let (_, a_w, b_w) = legendre_to_weier_params(k2, p);
    let hasse_bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 4;
    let lo = (p + 1).saturating_sub(hasse_bound);
    let hi = p + 1 + hasse_bound;
    // Candidate orders in [lo, hi] that are multiples of 4
    let mut rng = SplitMix64::new(p.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ k2);
    let mut candidates: Vec<u64> = Vec::new();
    let step = ((hasse_bound as f64).sqrt().ceil() as u64).max(4);
    let mut initialized = false;

    for _attempt in 0..64 {
        let x = rng.gen_range(0, p);
        let rhs = fp_add(
            fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(a_w, x, p), p),
            b_w,
            p,
        );
        let Some(y) = fp_sqrt(rhs, p) else {
            continue;
        };
        if y == 0 {
            continue;
        }
        let pt = WeierPt::Aff(x, y);
        if !initialized {
            // BSGS for all m in [lo, hi] with [m]pt = Inf
            let mut baby: HashMap<u64, Vec<u64>> = HashMap::new();
            let mut cur = WeierPt::Inf;
            for j in 0..step {
                let key = match cur {
                    WeierPt::Inf => u64::MAX,
                    WeierPt::Aff(cx, _) => cx,
                };
                baby.entry(key).or_default().push(j);
                cur = weier_add_raw(cur, pt, a_w, p);
            }
            let giant_step = cur; // [step]pt
            let neg_giant = match giant_step {
                WeierPt::Inf => WeierPt::Inf,
                WeierPt::Aff(gx, gy) => WeierPt::Aff(gx, fp_neg(gy, p)),
            };
            let mut base_m = lo;
            let mut cur_g = weier_mul_raw(pt, base_m, a_w, p);
            let mut hits: HashSet<u64> = HashSet::new();
            while base_m <= hi + step {
                let key = match cur_g {
                    WeierPt::Inf => u64::MAX,
                    WeierPt::Aff(cx, _) => cx,
                };
                if let Some(js) = baby.get(&key) {
                    for &j in js {
                        let m_plus = base_m + j;
                        if m_plus >= lo
                            && m_plus <= hi
                            && m_plus.is_multiple_of(4)
                            && weier_mul_raw(pt, m_plus, a_w, p) == WeierPt::Inf
                        {
                            hits.insert(m_plus);
                        }
                        if base_m >= j {
                            let m_minus = base_m - j;
                            if m_minus >= lo
                                && m_minus <= hi
                                && m_minus.is_multiple_of(4)
                                && weier_mul_raw(pt, m_minus, a_w, p) == WeierPt::Inf
                            {
                                hits.insert(m_minus);
                            }
                        }
                    }
                }
                cur_g = weier_add_raw(cur_g, neg_giant, a_w, p);
                base_m += step;
            }
            // Refine using exact order of pt
            let mut valid: Vec<u64> = hits.into_iter().collect();
            valid.sort_unstable();
            if !valid.is_empty() {
                // Keep multiples of exact order of pt
                let ord_pt = exact_order_from_multiple(pt, valid[0], a_w, p);
                let first_mult = lo.div_ceil(ord_pt) * ord_pt;
                candidates.clear();
                let mut m = first_mult;
                while m <= hi {
                    if m.is_multiple_of(4) {
                        candidates.push(m);
                    }
                    m += ord_pt;
                }
                initialized = true;
            }
        } else {
            candidates.retain(|&m| weier_mul_raw(pt, m, a_w, p) == WeierPt::Inf);
        }
        if initialized && candidates.len() == 1 {
            return candidates[0];
        }
    }
    // Fallback direct count if ever ambiguous
    let mut cnt = 1u64;
    for x in 0..p {
        let rhs = fp_mul(fp_mul(x, fp_sub(x, 1, p), p), fp_sub(x, k2, p), p);
        let ls = legendre_sym(rhs, p);
        if ls == 0 {
            cnt += 1;
        } else if ls == 1 {
            cnt += 2;
        }
    }
    cnt
}

fn find_maximal_generator_j(
    p: u64,
    k2: u64,
    cofactor: u64,
    order: u64,
    rng: &mut SplitMix64,
) -> (JacobiPt, u64) {
    let r = order / cofactor;
    let (_, a_w, b_w) = legendre_to_weier_params(k2, p);
    let target_ord = if cofactor == 8 { 4 * r } else { 2 * r };
    let (shift, _, _) = legendre_to_weier_params(k2, p);
    loop {
        let xw = rng.gen_range(0, p);
        let rhs = fp_add(
            fp_add(fp_mul(fp_mul(xw, xw, p), xw, p), fp_mul(a_w, xw, p), p),
            b_w,
            p,
        );
        let Some(yw) = fp_sqrt(rhs, p) else {
            continue;
        };
        if yw == 0 {
            continue;
        }
        let pt_w = WeierPt::Aff(xw, yw);
        if weier_mul_raw(pt_w, target_ord, a_w, p) != WeierPt::Inf {
            continue;
        }
        let ord = exact_order_from_multiple(pt_w, target_ord, a_w, p);
        if ord == target_ord {
            // Convert WeierPt to JacobiPt
            let x_l = fp_add(xw, shift, p);
            let v = fp_mul(fp_mul(x_l, fp_sub(x_l, 1, p), p), fp_inv(yw, p), p);
            let v2 = fp_mul(v, v, p);
            let x = fp_add(v, v, p);
            let y = fp_sub(v2, 1, p);
            let z = fp_add(v2, 1, p);
            let t = fp_sub(fp_add(x_l, x_l, p), z, p);
            let iz = fp_inv(z, p);
            let jpt = JacobiPt {
                x: fp_mul(x, iz, p),
                y: fp_mul(y, iz, p),
                z: 1,
                t: fp_mul(t, iz, p),
            };
            return (jpt, ord);
        }
    }
}

// ---------------------------------------------------------------------------
// Deterministic Curve Family Constructors (12b..20b)
// ---------------------------------------------------------------------------

pub fn generate_h8_theta_curves(bits_list: &[u32], seed: u64) -> Vec<ThetaCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut curves = Vec::with_capacity(bits_list.len());
    let mut used_primes: HashSet<u64> = HashSet::new();

    for (idx, &bits) in bits_list.iter().enumerate() {
        let lo = 1u64 << (bits - 1);
        let hi = 1u64 << bits;
        let mut built = None;
        for _p_try in 0..500 {
            // Sample prime p == 3 (mod 8) in [lo, hi)
            let mut p = rng.gen_range(lo, hi);
            p = (p & !7) | 3;
            while p < hi && (!is_prime_u64(p) || used_primes.contains(&p)) {
                p += 8;
            }
            if p >= hi {
                continue;
            }
            // Search Pythagorean nullwerte (u, v): a0^2 = u^2+v^2, b0^2 = u^2-v^2, c0^2 = 2uv
            let mut found_curve = None;
            for _uv_try in 0..160 {
                let u = rng.gen_range(2, p.min(2000));
                let v = rng.gen_range(1, u);
                let u2 = fp_mul(u, u, p);
                let v2 = fp_mul(v, v, p);
                let a2 = fp_add(u2, v2, p);
                let b2 = fp_sub(u2, v2, p);
                let c2 = fp_mul(2, fp_mul(u, v, p), p);
                if a2 == 0 || b2 == 0 || c2 == 0 {
                    continue;
                }
                let (Some(a0), Some(b0), Some(c0)) =
                    (fp_sqrt(a2, p), fp_sqrt(b2, p), fp_sqrt(c2, p))
                else {
                    continue;
                };
                let Some(bp) = fp_sqrt(fp_mul(a0, b0, p), p) else {
                    continue;
                };
                if bp == 0 {
                    continue;
                }
                let k2 = fp_mul(fp_mul(c2, c2, p), fp_inv(fp_mul(a2, a2, p), p), p);
                if k2 == 0 || k2 == 1 {
                    continue;
                }
                let order = count_legendre_order(p, k2);
                if order.is_multiple_of(8) && is_prime_u64(order / 8) && (order / 8) > 32 {
                    let (gen_full_j, gen_full_ord) =
                        find_maximal_generator_j(p, k2, 8, order, &mut rng);
                    let curve = ThetaCurve::from_theta_nullwerte(
                        idx,
                        bits,
                        p,
                        8,
                        order,
                        a0,
                        b0,
                        c0,
                        u,
                        bp,
                        v,
                        gen_full_j,
                        gen_full_ord,
                    );
                    found_curve = Some(curve);
                    break;
                }
            }
            if let Some(c) = found_curve {
                used_primes.insert(p);
                built = Some(c);
                break;
            }
        }
        curves.push(built.expect("failed to generate h=8 theta curve"));
    }
    curves
}

pub fn generate_h4_jacobi_curves(bits_list: &[u32], seed: u64) -> Vec<ThetaCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut curves = Vec::with_capacity(bits_list.len());
    let mut used_primes: HashSet<u64> = HashSet::new();

    for (idx, &bits) in bits_list.iter().enumerate() {
        let lo = 1u64 << (bits - 1);
        let hi = 1u64 << bits;
        let mut built = None;
        for _p_try in 0..500 {
            // Exact cofactor h=4 (no rational 4-torsion on Jacobi intersection) requires p == 3 (mod 4)
            let mut p = rng.gen_range(lo, hi);
            p = (p & !3) | 3;
            while p < hi && (!is_prime_u64(p) || used_primes.contains(&p)) {
                p += 4;
            }
            if p >= hi {
                continue;
            }
            let mut found_curve = None;
            for _k_try in 0..160 {
                // By 2-descent on y^2 = x(x-1)(x-lambda) with p == 3 (mod 4),
                // exact cofactor h = 4 (no rational 4-torsion) requires BOTH lambda and 1 - lambda
                // to be quadratic non-residues in F_p!
                let k2 = rng.gen_range(2, p - 1);
                if legendre_sym(k2, p) != -1 || legendre_sym(fp_sub(1, k2, p), p) != -1 {
                    continue;
                }
                let order = count_legendre_order(p, k2);
                if order.is_multiple_of(4)
                    && !order.is_multiple_of(8)
                    && is_prime_u64(order / 4)
                    && (order / 4) > 32
                {
                    let (gen_full_j, gen_full_ord) =
                        find_maximal_generator_j(p, k2, 4, order, &mut rng);
                    found_curve = Some(ThetaCurve::from_jacobi_h4(
                        idx,
                        bits,
                        p,
                        order,
                        k2,
                        gen_full_j,
                        gen_full_ord,
                    ));
                    break;
                }
            }
            if let Some(c) = found_curve {
                used_primes.insert(p);
                built = Some(c);
                break;
            }
        }
        curves.push(built.expect("failed to generate h=4 jacobi curve"));
    }
    curves
}

// ---------------------------------------------------------------------------
// OLS Regression with Exact 95% Confidence Intervals
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        _ => 1.9600,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 3 && n == ys.len());
    let mx = xs.iter().sum::<f64>() / n as f64;
    let my = ys.iter().sum::<f64>() / n as f64;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ys[i] - (intercept + slope * xs[i]);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / df as f64 / sxx).sqrt();
    let half = t_crit_95(df) * se_slope;
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - half,
        ci95_hi: slope + half,
    }
}

// ---------------------------------------------------------------------------
// Panel 1: Positive Control A — Exact Theta/Jacobi/H_4 & Ladder Speedup
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel1CurveRow {
    pub id: usize,
    pub bits: u32,
    pub p: u64,
    pub cofactor: u64,
    pub r: u64,
    pub riemann_p3_ok: u64,
    pub riemann_p3_total: u64,
    pub lvl2_diff_ok: u64,
    pub lvl2_diff_total: u64,
    pub lvl2_dbl_ok: u64,
    pub lvl2_dbl_total: u64,
    pub h4_ok: u64,
    pub h4_total: u64,
    pub iso_hom_ok: u64,
    pub iso_hom_total: u64,
    pub ladder_ok: u64,
    pub ladder_total: u64,
    pub theta_ladder_mean_fmul: f64,
    pub proj_weier_mean_fmul: f64,
    pub aff_weier_mean_ops30: f64,
    pub theta_ladder_mean_ns: f64,
    pub proj_weier_mean_ns: f64,
    pub aff_weier_mean_ns: f64,
    pub fmul_speedup_vs_proj: f64,
    pub ops30_speedup_vs_aff: f64,
}

pub fn run_panel1_curve(
    curve: &ThetaCurve,
    pairs_per_curve: usize,
    doublings_per_curve: usize,
    ladder_scalars: usize,
    pair_seed: u64,
    ladder_seed: u64,
) -> Panel1CurveRow {
    let mut rng_p = SplitMix64::new(pair_seed);
    let mut rng_l = SplitMix64::new(ladder_seed);
    let mut dummy = OpCounter::default();

    let mut riemann_p3_ok = 0u64;
    let mut riemann_p3_total = 0u64;
    let mut lvl2_diff_ok = 0u64;
    let mut lvl2_diff_total = 0u64;
    let mut lvl2_dbl_ok = 0u64;
    let mut lvl2_dbl_total = 0u64;
    let mut h4_ok = 0u64;
    let mut h4_total = 0u64;
    let mut iso_hom_ok = 0u64;
    let mut iso_hom_total = 0u64;

    while iso_hom_total < pairs_per_curve as u64 {
        let a = rng_p.gen_range(2, curve.r - 1);
        let b = rng_p.gen_range(1, curve.r - 1);
        if a == b || a + b == curve.r {
            continue;
        }
        let pj = curve.j_normalize(curve.j_mul(curve.gen_prime_j, a, &mut dummy));
        let qj = curve.j_normalize(curve.j_mul(curve.gen_prime_j, b, &mut dummy));
        let sum_j = curve.j_add(pj, qj, &mut dummy);
        let diff_j = curve.j_add(pj, curve.j_neg(qj), &mut dummy);

        // Birational group isomorphism phi(P + Q) == phi(P) + phi(Q)
        iso_hom_total += 1;
        let pw = curve.j_to_w(pj);
        let qw = curve.j_to_w(qj);
        let sw_via_j = curve.j_to_w(sum_j);
        let sw_direct = curve.w_add(pw, qw, &mut dummy);
        let rt_j = curve.w_to_j(sw_direct);
        if curve.j_is_on_curve(sum_j, curve.k2)
            && curve.w_is_on_curve(sw_direct)
            && sw_via_j == sw_direct
            && curve.j_proj_eq(rt_j, sum_j)
        {
            iso_hom_ok += 1;
        }

        if curve.has_theta {
            let p_th = curve.j_to_theta(pj);
            let q_th = curve.j_to_theta(qj);
            let s_th = curve.j_to_theta(sum_j);
            let d_th = curve.j_to_theta(diff_j);

            // H_4 involution and Parseval check
            h4_total += 1;
            let v = [p_th.t0, p_th.t1, p_th.t2, p_th.t3];
            let hv = hadamard_h4(v, curve.p);
            let hhv = hadamard_h4(hv, curve.p);
            let inv_ok = (0..4).all(|i| hhv[i] == fp_mul(4, v[i], curve.p));
            let pars_ok =
                sum_of_squares_4(hv, curve.p) == fp_mul(4, sum_of_squares_4(v, curve.p), curve.p);
            if inv_ok && pars_ok && curve.theta_is_on_curve(p_th) && curve.theta_is_on_curve(s_th) {
                h4_ok += 1;
            }

            // P^3 Riemann quadratic diff-add
            if let Some(calc_s) = curve.riemann_p3_diff_add(p_th, q_th, d_th) {
                riemann_p3_total += 1;
                if curve.theta_proj_eq(calc_s, s_th) {
                    riemann_p3_ok += 1;
                }
            }

            // Level-2 H_2 diff-add (zero inversions)
            lvl2_diff_total += 1;
            let p2 = curve.theta_to_lvl2(p_th);
            let q2 = curve.theta_to_lvl2(q_th);
            let d2 = curve.theta_to_lvl2(d_th);
            let s2_exp = curve.theta_to_lvl2(s_th);
            let s2_got = curve.lvl2_diff_add(p2, q2, d2, &mut dummy);
            if curve.lvl2_proj_eq(s2_got, s2_exp) {
                lvl2_diff_ok += 1;
            }
        }
    }

    if curve.has_theta {
        for _ in 0..doublings_per_curve {
            let a = rng_p.gen_range(1, curve.r - 1);
            let pj = curve.j_normalize(curve.j_mul(curve.gen_prime_j, a, &mut dummy));
            let p2j = curve.j_add(pj, pj, &mut dummy);
            let p2 = curve.theta_to_lvl2(curve.j_to_theta(pj));
            let dbl_exp = curve.theta_to_lvl2(curve.j_to_theta(p2j));
            let dbl_got = curve.lvl2_dbl(p2, &mut dummy);
            lvl2_dbl_total += 1;
            if curve.lvl2_proj_eq(dbl_got, dbl_exp) {
                lvl2_dbl_ok += 1;
            }
        }
    }

    // Live Differential Ladder Benchmark (on h=8 theta curves)
    let mut ladder_ok = 0u64;
    let mut ladder_total = 0u64;
    let mut th_fmul_sum = 0u64;
    let mut pw_fmul_sum = 0u64;
    let mut aw_ops30_sum = 0u64;
    let mut th_ns_sum = 0u128;
    let mut pw_ns_sum = 0u128;
    let mut aw_ns_sum = 0u128;

    if curve.has_theta {
        let raw_l2 = curve.theta_to_lvl2(curve.j_to_theta(curve.gen_prime_j));
        // Normalize generator once on the Kummer line (u/v : 1) so the ladder is 100% inversion-free!
        let base_l2 = Lvl2Pt {
            u: fp_mul(raw_l2.u, fp_inv(raw_l2.v, curve.p), curve.p),
            v: 1,
        };
        let base_w = curve.gen_prime_w;
        for _ in 0..ladder_scalars {
            let k = rng_l.gen_range(2, curve.r - 1);
            ladder_total += 1;

            let mut c_th = OpCounter::default();
            let t0 = Instant::now();
            let res_l2 = curve.lvl2_ladder(base_l2, k, &mut c_th);
            th_ns_sum += t0.elapsed().as_nanos();
            th_fmul_sum += c_th.fmul;

            let mut c_pw = OpCounter::default();
            let t1 = Instant::now();
            let res_pw = curve.w_mul_projective(base_w, k, &mut c_pw);
            pw_ns_sum += t1.elapsed().as_nanos();
            pw_fmul_sum += c_pw.fmul;

            let mut c_aw = OpCounter::default();
            let t2 = Instant::now();
            let res_aw = curve.w_mul_affine(base_w, k, &mut c_aw);
            aw_ns_sum += t2.elapsed().as_nanos();
            aw_ops30_sum += c_aw.ops30();

            let exp_l2 = curve.theta_to_lvl2(curve.j_to_theta(curve.w_to_j(res_pw)));
            if res_pw == res_aw && curve.lvl2_proj_eq(res_l2, exp_l2) && c_th.finv == 0 {
                ladder_ok += 1;
            }
        }
    }

    let denom = ladder_total.max(1) as f64;
    let th_fmul = th_fmul_sum as f64 / denom;
    let pw_fmul = pw_fmul_sum as f64 / denom;
    let aw_ops30 = aw_ops30_sum as f64 / denom;

    Panel1CurveRow {
        id: curve.id,
        bits: curve.bits,
        p: curve.p,
        cofactor: curve.cofactor,
        r: curve.r,
        riemann_p3_ok,
        riemann_p3_total,
        lvl2_diff_ok,
        lvl2_diff_total,
        lvl2_dbl_ok,
        lvl2_dbl_total,
        h4_ok,
        h4_total,
        iso_hom_ok,
        iso_hom_total,
        ladder_ok,
        ladder_total,
        theta_ladder_mean_fmul: th_fmul,
        proj_weier_mean_fmul: pw_fmul,
        aff_weier_mean_ops30: aw_ops30,
        theta_ladder_mean_ns: th_ns_sum as f64 / denom,
        proj_weier_mean_ns: pw_ns_sum as f64 / denom,
        aff_weier_mean_ns: aw_ns_sum as f64 / denom,
        fmul_speedup_vs_proj: if th_fmul > 0.0 { pw_fmul / th_fmul } else { 0.0 },
        ops30_speedup_vs_aff: if th_fmul > 0.0 { aw_ops30 / th_fmul } else { 0.0 },
    }
}

// ---------------------------------------------------------------------------
// Panel 2: Positive Control B — Exact O(1) 2-Isogeny phi_2 & Cofactor Controls
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub id: usize,
    pub bits: u32,
    pub p: u64,
    pub cofactor: u64,
    pub r: u64,
    pub phi2_curve_ok: u64,
    pub phi2_curve_total: u64,
    pub phi2_hom_ok: u64,
    pub phi2_hom_total: u64,
    pub phi2_fmul_per_pt: u64,
    pub phi2_finv_per_pt: u64,
    pub codomain_order_match: bool,
    pub kernel_size: u64,
    pub prime_subgroup_iso_ok: bool,
    pub full_curve_leak_ok: u64,
    pub full_curve_leak_total: u64,
    pub full_curve_bits_leaked: f64,
    pub cleared_subgroup_leak_bits: f64,
    pub cleared_subgroup_zero_ok: u64,
}

pub fn run_panel2_curve(
    curve: &ThetaCurve,
    iso_pts: usize,
    cofactor_trials: usize,
    iso_seed: u64,
    cof_seed: u64,
) -> Panel2CurveRow {
    let mut rng_i = SplitMix64::new(iso_seed);
    let mut rng_c = SplitMix64::new(cof_seed);
    let mut dummy = OpCounter::default();

    let mut phi2_curve_ok = 0u64;
    let mut phi2_curve_total = 0u64;
    let mut phi2_hom_ok = 0u64;
    let mut phi2_hom_total = 0u64;
    let mut phi2_fmul_per_pt = 0u64;
    let mut phi2_finv_per_pt = 0u64;
    let mut codomain_order_match = false;
    let mut kernel_size = 0u64;
    let mut prime_subgroup_iso_ok = false;

    if curve.has_theta {
        let mut iso_cnt = OpCounter::default();
        for _ in 0..iso_pts {
            let a = rng_i.gen_range(1, curve.gen_full_order);
            let b = rng_i.gen_range(1, curve.gen_full_order);
            let pj = curve.j_mul(curve.gen_full_j, a, &mut dummy);
            let qj = curve.j_mul(curve.gen_full_j, b, &mut dummy);
            let pqj = curve.j_add(pj, qj, &mut dummy);

            let th_p = curve.j_to_theta(pj);
            let th_q = curve.j_to_theta(qj);
            let th_pq = curve.j_to_theta(pqj);

            let im_p = curve.phi2_isogeny(th_p, &mut iso_cnt);
            let im_q = curve.phi2_isogeny(th_q, &mut dummy);
            let im_pq = curve.phi2_isogeny(th_pq, &mut dummy);

            phi2_curve_total += 1;
            if curve.theta_is_on_codomain(im_p) {
                phi2_curve_ok += 1;
            }

            phi2_hom_total += 1;
            let jp_p = curve.theta_to_j_prime(im_p);
            let jp_q = curve.theta_to_j_prime(im_q);
            let jp_pq = curve.theta_to_j_prime(im_pq);
            let jp_sum = curve.j_add_kk2(jp_p, jp_q, curve.kp2, &mut dummy);
            if curve.j_proj_eq(jp_pq, jp_sum) {
                phi2_hom_ok += 1;
            }
        }
        phi2_fmul_per_pt = iso_cnt.fmul / iso_pts as u64;
        phi2_finv_per_pt = iso_cnt.finv / iso_pts as u64;

        // Exact order preservation #E'(F_p) == #E(F_p)
        let codomain_ord = count_legendre_order(curve.p, curve.kp2);
        codomain_order_match = codomain_ord == curve.order;

        // Exact 2-torsion kernel annihilation check on all 4 points of E[2]
        let p = curve.p;
        let e2 = [
            JacobiPt { x: 0, y: 1, z: 1, t: 1 },
            JacobiPt { x: 0, y: p - 1, z: 1, t: 1 },
            JacobiPt { x: 0, y: 1, z: 1, t: p - 1 },
            JacobiPt { x: 0, y: p - 1, z: 1, t: p - 1 },
        ];
        let id_prime = ThetaPt {
            t0: curve.ap,
            t1: curve.bp,
            t2: curve.cp,
            t3: 0,
        };
        for pt in e2 {
            let im = curve.phi2_isogeny(curve.j_to_theta(pt), &mut dummy);
            if curve.theta_proj_eq(im, id_prime) {
                kernel_size += 1;
            }
        }

        // Prime-order subgroup G isomorphism check: phi_2(G) != O' and [r]phi_2(G) == O'
        let im_g = curve.phi2_isogeny(curve.j_to_theta(curve.gen_prime_j), &mut dummy);
        let im_g_j = curve.theta_to_j_prime(im_g);
        let mut cur = JacobiPt { x: 0, y: 1, z: 1, t: 1 };
        let mut acc = im_g_j;
        let mut n = curve.r;
        while n > 0 {
            if n & 1 == 1 {
                cur = curve.j_add_kk2(cur, acc, curve.kp2, &mut dummy);
            }
            n >>= 1;
            if n > 0 {
                acc = curve.j_add_kk2(acc, acc, curve.kp2, &mut dummy);
            }
        }
        prime_subgroup_iso_ok =
            !curve.theta_proj_eq(im_g, id_prime) && curve.j_proj_eq(cur, ThetaCurve::j_id());
    }

    // Live Small-Subgroup Cofactor Leakage Control: full curve vs cleared prime subgroup G
    let cyc_2_ord = curve.gen_full_order / curve.r; // 4 for h=8, 2 for h=4
    let bits_expected = (cyc_2_ord as f64).log2();
    let base_tors = curve.j_normalize(curve.j_mul(curve.gen_full_j, curve.r, &mut dummy));
    let mut tors_table = Vec::with_capacity(cyc_2_ord as usize);
    for t in 0..cyc_2_ord {
        tors_table.push(curve.j_normalize(curve.j_mul(base_tors, t, &mut dummy)));
    }

    let mut full_curve_leak_ok = 0u64;
    let mut cleared_subgroup_zero_ok = 0u64;

    for _ in 0..cofactor_trials {
        let k_secret = rng_c.gen_range(1, curve.gen_full_order);
        // Full-curve target Q_full = [k_secret] gen_full
        let q_full = curve.j_mul(curve.gen_full_j, k_secret, &mut dummy);
        // O(1) torsion projection: [r] Q_full == [k_secret mod cyc_2_ord] base_tors
        let proj = curve.j_normalize(curve.j_mul(q_full, curve.r, &mut dummy));
        let mut recovered = None;
        for (t, &tp) in tors_table.iter().enumerate() {
            if curve.j_proj_eq(proj, tp) {
                recovered = Some(t as u64);
                break;
            }
        }
        if recovered == Some(k_secret % cyc_2_ord) {
            full_curve_leak_ok += 1;
        }

        // Cleared prime-order subgroup target Q_prime = [k_secret] gen_prime
        let q_prime = curve.j_mul(curve.gen_prime_j, k_secret, &mut dummy);
        let proj_prime = curve.j_mul(q_prime, curve.r, &mut dummy);
        if curve.j_proj_eq(proj_prime, ThetaCurve::j_id()) {
            cleared_subgroup_zero_ok += 1;
        }
    }

    Panel2CurveRow {
        id: curve.id,
        bits: curve.bits,
        p: curve.p,
        cofactor: curve.cofactor,
        r: curve.r,
        phi2_curve_ok,
        phi2_curve_total,
        phi2_hom_ok,
        phi2_hom_total,
        phi2_fmul_per_pt,
        phi2_finv_per_pt,
        codomain_order_match,
        kernel_size,
        prime_subgroup_iso_ok,
        full_curve_leak_ok,
        full_curve_leak_total: cofactor_trials as u64,
        full_curve_bits_leaked: if full_curve_leak_ok == cofactor_trials as u64 {
            bits_expected
        } else {
            0.0
        },
        cleared_subgroup_leak_bits: 0.0,
        cleared_subgroup_zero_ok,
    }
}

// ---------------------------------------------------------------------------
// Panel 3A: Riemann P^3 Quadric System vs Semaev S_3 Elimination Audit
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel3aRow {
    pub id: usize,
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub triples_tested: u64,
    pub p3_quadrics_ok: u64,
    pub eliminated_jacobi_s3_ok: u64,
    pub weierstrass_s3_ok: u64,
}

pub fn run_panel3a_curve(curve: &ThetaCurve, triples: usize, seed: u64) -> Panel3aRow {
    let mut rng = SplitMix64::new(seed);
    let mut dummy = OpCounter::default();
    let p = curve.p;
    let mut tested = 0u64;
    let mut p3_ok = 0u64;
    let mut jac_s3_ok = 0u64;
    let mut w_s3_ok = 0u64;

    while tested < triples as u64 {
        let a = rng.gen_range(1, curve.r - 1);
        let b = rng.gen_range(1, curve.r - 1);
        let c = (curve.r + curve.r - a - b) % curve.r;
        if c == 0 || a == b || b == c || a == c {
            continue;
        }
        let p1 = curve.j_normalize(curve.j_mul(curve.gen_prime_j, a, &mut dummy));
        let p2 = curve.j_normalize(curve.j_mul(curve.gen_prime_j, b, &mut dummy));
        let p3 = curve.j_normalize(curve.j_mul(curve.gen_prime_j, c, &mut dummy));
        if p1.z != 1 || p2.z != 1 || p3.z != 1 {
            continue;
        }
        tested += 1;

        // 6 curve quadrics + 3 affine addition equations (P1 + P2 = -P3)
        let q_ok = curve.j_is_on_curve(p1, curve.k2)
            && curve.j_is_on_curve(p2, curve.k2)
            && curve.j_is_on_curve(p3, curve.k2);
        let denom = fp_sub(
            1,
            fp_mul(
                curve.k2,
                fp_mul(fp_mul(p1.x, p1.x, p), fp_mul(p2.x, p2.x, p), p),
                p,
            ),
            p,
        );
        let eq_x = fp_mul(fp_neg(p3.x, p), denom, p)
            == fp_add(
                fp_mul(p1.x, fp_mul(p2.y, p2.t, p), p),
                fp_mul(p2.x, fp_mul(p1.y, p1.t, p), p),
                p,
            );
        let eq_y = fp_mul(p3.y, denom, p)
            == fp_sub(
                fp_mul(p1.y, p2.y, p),
                fp_mul(fp_mul(p1.x, p1.t, p), fp_mul(p2.x, p2.t, p), p),
                p,
            );
        let eq_t = fp_mul(p3.t, denom, p)
            == fp_sub(
                fp_mul(p1.t, p2.t, p),
                fp_mul(curve.k2, fp_mul(fp_mul(p1.x, p1.y, p), fp_mul(p2.x, p2.y, p), p), p),
                p,
            );
        if q_ok && eq_x && eq_y && eq_t {
            p3_ok += 1;
        }

        if curve.eliminated_jacobi_s3_eval(p1.x, p2.x, p3.x) == 0 {
            jac_s3_ok += 1;
        }

        if let (WeierPt::Aff(w1, _), WeierPt::Aff(w2, _), WeierPt::Aff(w3, _)) =
            (curve.j_to_w(p1), curve.j_to_w(p2), curve.j_to_w(p3))
        {
            if curve.semaev_s3_eval(w1, w2, w3) == 0 {
                w_s3_ok += 1;
            }
        }
    }

    Panel3aRow {
        id: curve.id,
        bits: curve.bits,
        p,
        r: curve.r,
        triples_tested: tested,
        p3_quadrics_ok: p3_ok,
        eliminated_jacobi_s3_ok: jac_s3_ok,
        weierstrass_s3_ok: w_s3_ok,
    }
}

pub fn binom(n: u64, k: u64) -> u64 {
    let k = k.min(n - k);
    let mut num = 1u128;
    let mut den = 1u128;
    for i in 0..k {
        num *= (n - i) as u128;
        den *= (i + 1) as u128;
    }
    (num / den) as u64
}

// ---------------------------------------------------------------------------
// Panel 3B: Theta & Hadamard-Dual Factor-Base Smoothness, Energy & S_3 Yield
// ---------------------------------------------------------------------------

pub const PROJ_NAMES: [&str; 5] = [
    "weierstrass_x",
    "jacobi_x",
    "jacobi_y",
    "theta_0_over_3",
    "hadamard_h4_0_over_3",
];

#[derive(Clone, Debug)]
pub struct ProjAuditStats {
    pub name: &'static str,
    pub total_pts: u64,
    pub fb_hits: u64,
    pub expected_hits: f64,
    pub z_score: f64,
    pub mean_energy_ratio: f64,
    pub s3_yield_rate: f64,
    pub s3_yield_ratio_vs_weier: f64,
}

fn project_all_5(curve: &ThetaCurve, jpt: JacobiPt) -> Option<[u64; 5]> {
    let p = curve.p;
    let norm = curve.j_normalize(jpt);
    if norm.z != 1 || norm.x == 0 {
        return None;
    }
    let WeierPt::Aff(xw, _) = curve.j_to_w(norm) else {
        return None;
    };
    let th = curve.j_to_theta(norm);
    if th.t3 == 0 {
        return None;
    }
    let th_ratio = fp_mul(th.t0, fp_inv(th.t3, p), p);
    let hv = hadamard_h4([th.t0, th.t1, th.t2, th.t3], p);
    if hv[3] == 0 {
        return None;
    }
    let h4_ratio = fp_mul(hv[0], fp_inv(hv[3], p), p);
    Some([xw, norm.x, norm.y, th_ratio, h4_ratio])
}

pub fn run_panel3b_audit(
    curves: &[ThetaCurve],
    pts_per_curve: usize,
    fb_density: f64,
    energy_cap: usize,
    s3_yield_trials: usize,
    smooth_seed: u64,
    energy_seed: u64,
) -> Vec<ProjAuditStats> {
    let mut rng_s = SplitMix64::new(smooth_seed);
    let mut rng_e = SplitMix64::new(energy_seed);
    let mut dummy = OpCounter::default();

    let mut total_pts = [0u64; 5];
    let mut fb_hits = [0u64; 5];
    let mut expected_hits = [0.0f64; 5];
    let mut expected_var = [0.0f64; 5];
    let mut energy_ratios: [Vec<f64>; 5] = Default::default();
    let mut yield_hits = [0u64; 5];
    let mut yield_trials = [0u64; 5];

    for curve in curves {
        let b_bound = ((curve.p as f64) * fb_density).ceil() as u64;
        let q_prob = b_bound as f64 / curve.p as f64;
        let target_n = (pts_per_curve as u64).min(curve.r - 1) as usize;

        // 1. Distinct prime-subgroup points smoothness audit (ZERO with-replacement inflation!)
        //    Track distinct <-1>-orbits (with their actual signed scalar k in 1..r-1) for
        //    unbiased additive energy & S_3 yield across even vs odd coordinate projections.
        let mut fb_signed_orbits: [Vec<u64>; 5] = Default::default();
        let mut seen_fb_orb: [HashSet<u64>; 5] = Default::default();
        let mut seen_k: HashSet<u64> = HashSet::with_capacity(target_n * 2);
        let mut collected = 0usize;
        if target_n as u64 == curve.r - 1 {
            for k in 1..curve.r {
                let jpt = curve.j_mul(curve.gen_prime_j, k, &mut dummy);
                let Some(coords) = project_all_5(curve, jpt) else {
                    continue;
                };
                collected += 1;
                let k_orb = k.min(curve.r - k);
                for i in 0..5 {
                    total_pts[i] += 1;
                    if coords[i] < b_bound {
                        fb_hits[i] += 1;
                        if seen_fb_orb[i].insert(k_orb) {
                            fb_signed_orbits[i].push(k);
                        }
                    }
                }
            }
        } else {
            while collected < target_n {
                let k = rng_s.gen_range(1, curve.r);
                if !seen_k.insert(k) {
                    continue;
                }
                let jpt = curve.j_mul(curve.gen_prime_j, k, &mut dummy);
                let Some(coords) = project_all_5(curve, jpt) else {
                    continue;
                };
                collected += 1;
                let k_orb = k.min(curve.r - k);
                for i in 0..5 {
                    total_pts[i] += 1;
                    if coords[i] < b_bound {
                        fb_hits[i] += 1;
                        if seen_fb_orb[i].insert(k_orb) {
                            fb_signed_orbits[i].push(k);
                        }
                    }
                }
            }
        }
        // For even projections (0: weierstrass_x, 2: jacobi_y), P and -P share the same value,
        // so when both k and r-k appear in the sample the variance factor is (1 + p_pair).
        let p_pair = (collected as f64) / ((curve.r - 1) as f64);
        for i in 0..5 {
            expected_hits[i] += collected as f64 * q_prob;
            let corr = if i == 0 || i == 2 { 1.0 + p_pair } else { 1.0 };
            expected_var[i] += collected as f64 * q_prob * (1.0 - q_prob) * corr;
        }

        // 2. Additive energy E(B) / E_null and m=2 / S_3 relation yield on equal-sized
        //    distinct <-1>-orbit factor bases with full Z/rZ signed representatives!
        let min_avail = fb_signed_orbits.iter().map(|v| v.len()).min().unwrap_or(0);
        let m_fb = min_avail.min(energy_cap).min(((curve.r as f64).sqrt() as usize).max(16));
        if m_fb >= 16 {
            let r = curve.r;
            let mf = m_fb as f64;
            let e_null = 2.0 * mf * mf - mf + (mf * (mf - 1.0)).powi(2) / (r as f64);

            let mut targets = Vec::with_capacity(s3_yield_trials);
            for _ in 0..s3_yield_trials {
                targets.push(rng_e.gen_range(1, r));
            }

            for i in 0..5 {
                let slice = &fb_signed_orbits[i][..m_fb];
                let mut sum_counts: HashMap<u64, u64> = HashMap::with_capacity(m_fb * m_fb / 2);
                let mut signed_sums: HashSet<u64> = HashSet::with_capacity(m_fb * m_fb);
                for &a in slice {
                    for &b in slice {
                        let s = (a + b) % r;
                        *sum_counts.entry(s).or_insert(0) += 1;
                        signed_sums.insert(s);
                        signed_sums.insert((a + r - b) % r);
                        signed_sums.insert((b + r - a) % r);
                        signed_sums.insert((r + r - a - b) % r);
                    }
                }
                let energy: u64 = sum_counts.values().map(|&c| c * c).sum();
                energy_ratios[i].push(energy as f64 / e_null);

                for &t in &targets {
                    yield_trials[i] += 1;
                    if signed_sums.contains(&t) {
                        yield_hits[i] += 1;
                    }
                }
            }
        }
    }

    let base_yield = if yield_trials[0] > 0 {
        yield_hits[0] as f64 / yield_trials[0] as f64
    } else {
        1.0
    };

    (0..5)
        .map(|i| {
            let z = (fb_hits[i] as f64 - expected_hits[i]) / expected_var[i].sqrt().max(1e-9);
            let mean_e = energy_ratios[i].iter().sum::<f64>()
                / energy_ratios[i].len().max(1) as f64;
            let yr = yield_hits[i] as f64 / yield_trials[i].max(1) as f64;
            ProjAuditStats {
                name: PROJ_NAMES[i],
                total_pts: total_pts[i],
                fb_hits: fb_hits[i],
                expected_hits: expected_hits[i],
                z_score: z,
                mean_energy_ratio: mean_e,
                s3_yield_rate: yr,
                s3_yield_ratio_vs_weier: yr / base_yield.max(1e-12),
            }
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Panel 3C: Live ECDLP Benchmarks (12b..18b)
// 1. Weierstrass <-1>-rho (W=16)
// 2. Theta/Jacobi <-1>-rho (W=16)
// 3. Weierstrass m=2 Index Calculus (2-core + Sparse Wiedemann mod r)
// 4. Theta m=2 Index Calculus (2-core + Sparse Wiedemann mod r)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SolveMetrics {
    pub verified: bool,
    pub k_rec: u64,
    pub group_ops: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub wall_ns: u64,
    pub extra_info: u64, // restarts for rho, core_cols for IC
}

/// Canonical <-1>-quotient Weierstrass point: enforces y <= p/2, returning sign (+1 or -1).
#[inline]
fn canon_weier(pt: WeierPt, p: u64) -> (WeierPt, i8) {
    match pt {
        WeierPt::Inf => (WeierPt::Inf, 1),
        WeierPt::Aff(x, y) => {
            if y <= p / 2 {
                (WeierPt::Aff(x, y), 1)
            } else {
                (WeierPt::Aff(x, p - y), -1)
            }
        }
    }
}

/// Canonical <-1>-quotient Jacobi point: normalizes Z=1 and enforces X <= p/2.
#[inline]
fn canon_jacobi(pt: JacobiPt, p: u64, cnt: &mut OpCounter) -> (JacobiPt, i8) {
    if pt.z == 0 {
        return (pt, 1);
    }
    let iz = if pt.z == 1 { 1 } else { fp_inv_c(pt.z, p, cnt) };
    let x = if pt.z == 1 { pt.x } else { fp_mul_c(pt.x, iz, p, cnt) };
    let y = if pt.z == 1 { pt.y } else { fp_mul_c(pt.y, iz, p, cnt) };
    let t = if pt.z == 1 { pt.t } else { fp_mul_c(pt.t, iz, p, cnt) };
    if x <= p / 2 {
        (JacobiPt { x, y, z: 1, t }, 1)
    } else {
        (JacobiPt { x: fp_neg(x, p), y, z: 1, t }, -1)
    }
}

pub fn solve_weier_neg_rho_w16(
    curve: &ThetaCurve,
    q_target: WeierPt,
    seed: u64,
) -> SolveMetrics {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let r = curve.r;
    let p = curve.p;
    let g = curve.gen_prime_w;
    let w = 16usize;

    // Precompute W=16 exponentially-separated step table ONCE (14 doublings + 14 adds, O(W) setup,
    // kept out of per-step walk counter so OLS measures true walk scaling without constant-floor bias).
    let mut setup_cnt = OpCounter::default();
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_p = [WeierPt::Inf; 16];
    step_a[0] = 1;
    step_b[0] = 0;
    step_p[0] = g;
    step_a[1] = 0;
    step_b[1] = 1;
    step_p[1] = q_target;
    for i in 2..w {
        let dbl_p = curve.w_add(step_p[i - 1], step_p[i - 1], &mut setup_cnt);
        let dbl_a = (step_a[i - 1] * 2) % r;
        let dbl_b = (step_b[i - 1] * 2) % r;
        let pick = (rng.next_u64() & 1) as usize;
        step_p[i] = curve.w_add(dbl_p, step_p[pick], &mut setup_cnt);
        step_a[i] = (dbl_a + step_a[pick]) % r;
        step_b[i] = (dbl_b + step_b[pick]) % r;
    }

    let mut restarts = 0u64;
    for attempt in 0..64u64 {
        restarts = attempt;

        let hash_x = |x: u64| -> usize {
            let h = (x ^ attempt.wrapping_mul(0xbf58_476d_1ce4_e5b9))
                .wrapping_mul(0x9e37_79b9_7f4a_7c15);
            ((h ^ (h >> 32)) >> 28) as usize & 15
        };
        let step_fn = |pt: WeierPt, a: u64, b: u64, c: &mut OpCounter| -> (WeierPt, u64, u64) {
            let base_idx = match pt {
                WeierPt::Inf => 1,
                WeierPt::Aff(x, _) => hash_x(x),
            };
            // Bucket 0 is a doubling step (breaks <-1>-quotient fruitless cycles!)
            if base_idx == 0 {
                let nxt = curve.w_add(pt, pt, c);
                let (cn, sgn) = canon_weier(nxt, p);
                let na = (a * 2) % r;
                let nb = (b * 2) % r;
                return if sgn == 1 {
                    (cn, na, nb)
                } else {
                    (cn, (r - na) % r, (r - nb) % r)
                };
            }
            // Stateless Wiener-Zuccherato 2-cycle escape on adding buckets 1..15
            for off in 0..15usize {
                let idx = 1 + ((base_idx - 1 + off) % 15);
                let nxt = curve.w_add(pt, step_p[idx], c);
                let (cn, sgn) = canon_weier(nxt, p);
                let cn_idx = match cn {
                    WeierPt::Inf => 1,
                    WeierPt::Aff(x, _) => hash_x(x),
                };
                if sgn == -1 && cn_idx == idx && off < 14 {
                    continue;
                }
                let na = (a + step_a[idx]) % r;
                let nb = (b + step_b[idx]) % r;
                return if sgn == 1 {
                    (cn, na, nb)
                } else {
                    (cn, (r - na) % r, (r - nb) % r)
                };
            }
            (pt, a, b)
        };

        // Initialize walk from a fresh random sum of 3 table entries (2 additions, O(1)!)
        let s1 = 1 + (rng.next_u64() as usize) % (w - 1);
        let s2 = 1 + (rng.next_u64() as usize) % (w - 1);
        let s3 = 1 + (rng.next_u64() as usize) % (w - 1);
        let p_init = curve.w_add(curve.w_add(step_p[s1], step_p[s2], &mut cnt), step_p[s3], &mut cnt);
        let a0 = (step_a[s1] + step_a[s2] + step_a[s3]) % r;
        let b0 = (step_b[s1] + step_b[s2] + step_b[s3]) % r;
        let (c0, s0) = canon_weier(p_init, p);
        let (mut ta, mut tb) = if s0 == 1 {
            (a0, b0)
        } else {
            ((r - a0) % r, (r - b0) % r)
        };
        let mut tort = c0;
        let (mut hare, mut ha, mut hb) = step_fn(tort, ta, tb, &mut cnt);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (16.0 * (r as f64).sqrt()).max(1000.0) as u64;
        let mut found = None;

        for _ in 0..max_steps {
            if tort == hare {
                // Collision in <-1>-quotient: tort == ±hare
                let da = (ta + r - ha) % r;
                let db = (hb + r - tb) % r;
                if db != 0 {
                    let k1 = fp_mul(da, fp_inv(db, r), r);
                    let mut vcnt = OpCounter::default();
                    if curve.w_mul_affine(g, k1, &mut vcnt) == q_target {
                        found = Some(k1);
                        break;
                    }
                }
                let da2 = (ta + ha) % r;
                let db2 = (r + r - tb - hb) % r;
                if db2 != 0 {
                    let k2 = fp_mul(da2, fp_inv(db2, r), r);
                    let mut vcnt = OpCounter::default();
                    if curve.w_mul_affine(g, k2, &mut vcnt) == q_target {
                        found = Some(k2);
                        break;
                    }
                }
                // Short fruitless 2-cycle trap in <-1>-quotient: restart cleanly!
                break;
            }
            if lam == power {
                tort = hare;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let (nh, nha, nhb) = step_fn(hare, ha, hb, &mut cnt);
            hare = nh;
            ha = nha;
            hb = nhb;
            lam += 1;
        }
        if let Some(k_rec) = found {
            let mut vcnt = OpCounter::default();
            let verified = curve.w_mul_affine(g, k_rec, &mut vcnt) == q_target;
            return SolveMetrics {
                verified,
                k_rec,
                group_ops: cnt.group_ops,
                fmul: cnt.fmul,
                finv: cnt.finv,
                ops30: cnt.ops30(),
                wall_ns: t0.elapsed().as_nanos() as u64,
                extra_info: restarts,
            };
        }
    }

    SolveMetrics {
        verified: false,
        k_rec: 0,
        group_ops: cnt.group_ops,
        fmul: cnt.fmul,
        finv: cnt.finv,
        ops30: cnt.ops30(),
        wall_ns: t0.elapsed().as_nanos() as u64,
        extra_info: restarts,
    }
}

pub fn solve_theta_jacobi_neg_rho_w16(
    curve: &ThetaCurve,
    q_target_j: JacobiPt,
    seed: u64,
) -> SolveMetrics {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let r = curve.r;
    let p = curve.p;
    let g = curve.gen_prime_j;
    let w = 16usize;

    // Precompute W=16 exponentially-separated step table ONCE (O(W) setup, kept out of walk counter).
    let mut setup_cnt = OpCounter::default();
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_p = [ThetaCurve::j_id(); 16];
    step_a[0] = 1;
    step_b[0] = 0;
    step_p[0] = g;
    step_a[1] = 0;
    step_b[1] = 1;
    step_p[1] = q_target_j;
    for i in 2..w {
        let dbl_p = curve.j_add(step_p[i - 1], step_p[i - 1], &mut setup_cnt);
        let dbl_a = (step_a[i - 1] * 2) % r;
        let dbl_b = (step_b[i - 1] * 2) % r;
        let pick = (rng.next_u64() & 1) as usize;
        let sum = curve.j_add(dbl_p, step_p[pick], &mut setup_cnt);
        let (cn, _) = canon_jacobi(sum, p, &mut setup_cnt);
        step_p[i] = if curve.j_proj_eq(cn, sum) {
            cn
        } else {
            curve.j_neg(cn)
        };
        step_a[i] = (dbl_a + step_a[pick]) % r;
        step_b[i] = (dbl_b + step_b[pick]) % r;
    }

    let mut restarts = 0u64;
    for attempt in 0..64u64 {
        restarts = attempt;

        let hash_x = |x: u64| -> usize {
            let h = (x ^ attempt.wrapping_mul(0xbf58_476d_1ce4_e5b9))
                .wrapping_mul(0x9e37_79b9_7f4a_7c15);
            ((h ^ (h >> 32)) >> 28) as usize & 15
        };
        let step_fn = |pt: JacobiPt, a: u64, b: u64, c: &mut OpCounter| -> (JacobiPt, u64, u64) {
            let base_idx = hash_x(pt.x);
            // Bucket 0 is a doubling step (breaks <-1>-quotient fruitless cycles!)
            if base_idx == 0 {
                let nxt = curve.j_add(pt, pt, c);
                let (cn, sgn) = canon_jacobi(nxt, p, c);
                let na = (a * 2) % r;
                let nb = (b * 2) % r;
                return if sgn == 1 {
                    (cn, na, nb)
                } else {
                    (cn, (r - na) % r, (r - nb) % r)
                };
            }
            // Stateless Wiener-Zuccherato 2-cycle escape on adding buckets 1..15
            for off in 0..15usize {
                let idx = 1 + ((base_idx - 1 + off) % 15);
                let nxt = curve.j_add(pt, step_p[idx], c);
                let (cn, sgn) = canon_jacobi(nxt, p, c);
                let cn_idx = hash_x(cn.x);
                if sgn == -1 && cn_idx == idx && off < 14 {
                    continue;
                }
                let na = (a + step_a[idx]) % r;
                let nb = (b + step_b[idx]) % r;
                return if sgn == 1 {
                    (cn, na, nb)
                } else {
                    (cn, (r - na) % r, (r - nb) % r)
                };
            }
            (pt, a, b)
        };

        let s1 = 1 + (rng.next_u64() as usize) % (w - 1);
        let s2 = 1 + (rng.next_u64() as usize) % (w - 1);
        let s3 = 1 + (rng.next_u64() as usize) % (w - 1);
        let raw_init = curve.j_add(curve.j_add(step_p[s1], step_p[s2], &mut cnt), step_p[s3], &mut cnt);
        let a0 = (step_a[s1] + step_a[s2] + step_a[s3]) % r;
        let b0 = (step_b[s1] + step_b[s2] + step_b[s3]) % r;
        let (tort_init, s0) = canon_jacobi(raw_init, p, &mut cnt);
        let (mut ta, mut tb) = if s0 == 1 {
            (a0, b0)
        } else {
            ((r - a0) % r, (r - b0) % r)
        };
        let mut tort = tort_init;
        let (mut hare, mut ha, mut hb) = step_fn(tort, ta, tb, &mut cnt);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (16.0 * (r as f64).sqrt()).max(1000.0) as u64;
        let mut found = None;

        for _ in 0..max_steps {
            if tort == hare {
                let da = (ta + r - ha) % r;
                let db = (hb + r - tb) % r;
                if db != 0 {
                    let k1 = fp_mul(da, fp_inv(db, r), r);
                    let mut vcnt = OpCounter::default();
                    let chk = curve.j_mul(g, k1, &mut vcnt);
                    if curve.j_proj_eq(chk, q_target_j) {
                        found = Some(k1);
                        break;
                    }
                }
                let da2 = (ta + ha) % r;
                let db2 = (r + r - tb - hb) % r;
                if db2 != 0 {
                    let k2 = fp_mul(da2, fp_inv(db2, r), r);
                    let mut vcnt = OpCounter::default();
                    let chk = curve.j_mul(g, k2, &mut vcnt);
                    if curve.j_proj_eq(chk, q_target_j) {
                        found = Some(k2);
                        break;
                    }
                }
                break;
            }
            if lam == power {
                tort = hare;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let (nh, nha, nhb) = step_fn(hare, ha, hb, &mut cnt);
            hare = nh;
            ha = nha;
            hb = nhb;
            lam += 1;
        }
        if let Some(k_rec) = found {
            let mut vcnt = OpCounter::default();
            let verified = curve.j_proj_eq(curve.j_mul(g, k_rec, &mut vcnt), q_target_j);
            return SolveMetrics {
                verified,
                k_rec,
                group_ops: cnt.group_ops,
                fmul: cnt.fmul,
                finv: cnt.finv,
                ops30: cnt.ops30(),
                wall_ns: t0.elapsed().as_nanos() as u64,
                extra_info: restarts,
            };
        }
    }

    SolveMetrics {
        verified: false,
        k_rec: 0,
        group_ops: cnt.group_ops,
        fmul: cnt.fmul,
        finv: cnt.finv,
        ops30: cnt.ops30(),
        wall_ns: t0.elapsed().as_nanos() as u64,
        extra_info: restarts,
    }
}

// --- Live m=2 Index Calculus: 2-Core Pruning + Sparse Wiedemann mod r ---

#[derive(Clone, Debug)]
struct SparseRel {
    // s1 * B[i1] + s2 * B[i2] = u * G + v * Q (mod r)
    cols: Vec<(usize, u64)>, // (col_idx, coeff mod r)
    u: u64,
    v: u64,
}

/// Berlekamp-Massey over prime field F_r.
/// Returns minimal connection polynomial C(x) = [1, c_1, ..., c_L] such that
/// sum_{j=0}^L C[j] * seq[k - j] == 0 (mod r) for all k >= L.
fn berlekamp_massey(seq: &[u64], r: u64, cnt: &mut OpCounter) -> Vec<u64> {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for n in 0..seq.len() {
        let mut d = seq[n] % r;
        for i in 1..=l {
            d = fp_add(d, fp_mul_c(c[i], seq[n - i], r, cnt), r);
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let coef = fp_mul_c(d, fp_inv_c(bb, r, cnt), r, cnt);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for (i, &bi) in b.iter().enumerate() {
                c[i + m] = fp_sub(c[i + m], fp_mul_c(coef, bi, r, cnt), r);
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    c
}

/// Sparse Wiedemann solver over F_r for left-kernel vector c != 0 with c^T A = 0 (mod r),
/// where A has `nrows > ncols` sparse rows of weight <= 2.
fn sparse_wiedemann_left_kernel(
    rows: &[Vec<(usize, u64)>],
    ncols: usize,
    r: u64,
    rng: &mut SplitMix64,
    cnt: &mut OpCounter,
) -> Option<Vec<u64>> {
    let nrows = rows.len();
    if nrows <= ncols {
        return None;
    }

    // Apply M_D(w) = A * (D * (A^T * w)) mod r for random diagonal D (eliminates isotropic traps)
    let apply_at = |w: &[u64], c: &mut OpCounter| -> Vec<u64> {
        let mut y = vec![0u64; ncols];
        for (ri, row) in rows.iter().enumerate() {
            let wi = w[ri];
            if wi == 0 {
                continue;
            }
            for &(col, val) in row {
                y[col] = fp_add(y[col], fp_mul_c(wi, val, r, c), r);
            }
        }
        y
    };

    let apply_a = |y: &[u64], c: &mut OpCounter| -> Vec<u64> {
        let mut z = vec![0u64; nrows];
        for (ri, row) in rows.iter().enumerate() {
            let mut acc = 0u64;
            for &(col, val) in row {
                let yc = y[col];
                if yc != 0 {
                    acc = fp_add(acc, fp_mul_c(val, yc, r, c), r);
                }
            }
            z[ri] = acc;
        }
        z
    };

    for _trial in 0..16 {
        let diag: Vec<u64> = (0..ncols).map(|_| rng.gen_range(1, r)).collect();
        let u: Vec<u64> = (0..nrows).map(|_| rng.gen_range(1, r)).collect();
        let v0: Vec<u64> = (0..nrows).map(|_| rng.gen_range(1, r)).collect();

        // Krylov sequence s_k = u^T M^k v0 for k = 0 .. 2*nrows + 1
        let seq_len = 2 * nrows + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = v0.clone();
        for _k in 0..seq_len {
            let mut dot = 0u64;
            for i in 0..nrows {
                dot = fp_add(dot, fp_mul_c(u[i], cur[i], r, cnt), r);
            }
            seq.push(dot);
            let mut y = apply_at(&cur, cnt);
            for j in 0..ncols {
                y[j] = fp_mul_c(y[j], diag[j], r, cnt);
            }
            cur = apply_a(&y, cnt);
        }

        let c_poly = berlekamp_massey(&seq, r, cnt);
        // Minimal polynomial is P(x) = sum_{j=0}^L c_poly[L - j] x^j.
        // Since M has rank <= ncols < nrows, P(0) = c_poly[L] == 0.
        let deg = c_poly.len() - 1;
        if deg == 0 {
            continue;
        }
        // Strip trailing zero powers x^z (leading zeroes of P(x) from x=0)
        let mut z_pow = 0usize;
        while z_pow < deg && c_poly[deg - z_pow] == 0 {
            z_pow += 1;
        }
        if z_pow == 0 {
            continue;
        }
        // Compute w = (P(M) / M^{z_pow}) * v0 = sum_{j=z_pow}^deg c_poly[deg - j] M^{j - z_pow} v0
        // Then M^{z_pow} w = 0; apply M repeatedly until next M*w == 0!
        let mut w = vec![0u64; nrows];
        let mut mk_v = v0.clone();
        for j in z_pow..=deg {
            let coeff = c_poly[deg - j];
            if coeff != 0 {
                for i in 0..nrows {
                    w[i] = fp_add(w[i], fp_mul_c(coeff, mk_v[i], r, cnt), r);
                }
            }
            if j < deg {
                let mut y = apply_at(&mk_v, cnt);
                for jj in 0..ncols {
                    y[jj] = fp_mul_c(y[jj], diag[jj], r, cnt);
                }
                mk_v = apply_a(&y, cnt);
            }
        }

        for _ in 0..=z_pow {
            if w.iter().all(|&x| x == 0) {
                break;
            }
            let at_w = apply_at(&w, cnt);
            if at_w.iter().all(|&x| x == 0) {
                return Some(w);
            }
            let mut y = at_w;
            for jj in 0..ncols {
                y[jj] = fp_mul_c(y[jj], diag[jj], r, cnt);
            }
            w = apply_a(&y, cnt);
        }
    }
    None
}

type TwoCoreResult = (Vec<usize>, Vec<Vec<(usize, u64)>>, usize);

/// 2-core pruning on the factor-base relation graph: iteratively removes any column of
/// degree <= 1 and its incident row until every surviving column has degree >= 2.
fn prune_two_core(rels: &[SparseRel], num_cols: usize) -> TwoCoreResult {
    let mut active_row = vec![true; rels.len()];
    let mut col_deg = vec![0usize; num_cols];
    for rel in rels {
        for &(c, _) in &rel.cols {
            col_deg[c] += 1;
        }
    }
    loop {
        let mut changed = false;
        for (ri, rel) in rels.iter().enumerate() {
            if !active_row[ri] {
                continue;
            }
            if rel.cols.iter().any(|&(c, _)| col_deg[c] <= 1) {
                active_row[ri] = false;
                for &(c, _) in &rel.cols {
                    col_deg[c] = col_deg[c].saturating_sub(1);
                }
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let mut col_remap = vec![usize::MAX; num_cols];
    let mut core_cols = 0usize;
    for (c, &d) in col_deg.iter().enumerate() {
        if d >= 2 {
            col_remap[c] = core_cols;
            core_cols += 1;
        }
    }
    let mut kept_indices = Vec::new();
    let mut core_rows = Vec::new();
    for (ri, rel) in rels.iter().enumerate() {
        if active_row[ri] {
            kept_indices.push(ri);
            let mapped: Vec<(usize, u64)> = rel
                .cols
                .iter()
                .map(|&(c, v)| (col_remap[c], v))
                .collect();
            core_rows.push(mapped);
        }
    }
    (kept_indices, core_rows, core_cols)
}

fn solve_m2_ic_core(
    curve: &ThetaCurve,
    q_target_w: WeierPt,
    use_theta_fb: bool,
    seed: u64,
) -> SolveMetrics {
    let t0 = Instant::now();
    let mut cnt = OpCounter::default();
    let mut rng = SplitMix64::new(seed);
    let p = curve.p;
    let r = curve.r;
    let g_w = curve.gen_prime_w;

    // Target factor-base size B ~ 1.4 * r^(1/3) (min 14)
    let target_b = (((r as f64).cbrt() * 1.4).ceil() as usize).clamp(14, 48);

    // 1. Build coordinate-native factor base B <= G (zero discrete-log oracle!)
    let mut fb_pts: Vec<WeierPt> = Vec::with_capacity(target_b);
    let mut fb_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(target_b * 2); // x_W -> (idx, y_W)
    let mut seen_x: HashSet<u64> = HashSet::with_capacity(target_b * 2);

    if !use_theta_fb {
        // Scan Weierstrass x_W = 1, 2, 3, ...
        for xw in 1..p {
            if fb_pts.len() >= target_b {
                break;
            }
            let rhs = fp_add(
                fp_add(
                    fp_mul_c(fp_sqr_c(xw, p, &mut cnt), xw, p, &mut cnt),
                    fp_mul_c(curve.a_w, xw, p, &mut cnt),
                    p,
                ),
                curve.b_w,
                p,
            );
            let Some(yw) = fp_sqrt(rhs, p) else {
                continue;
            };
            if yw == 0 {
                continue;
            }
            let cand = WeierPt::Aff(xw, yw.min(p - yw));
            // Check prime-subgroup membership: [r]cand == Inf
            let mut mcnt = OpCounter::default();
            if curve.w_mul_affine(cand, r, &mut mcnt) == WeierPt::Inf && seen_x.insert(xw) {
                let idx = fb_pts.len();
                fb_pts.push(cand);
                if let WeierPt::Aff(cx, cy) = cand {
                    fb_map.insert(cx, (idx, cy));
                }
            }
        }
    } else {
        // Scan native P^3 Jacobi-theta ratio tau = theta_00 / theta_11 = 1, 2, 3, ...
        let inv_a0_sq = curve.inv_a0_sq;
        let inv_b0_sq = fp_inv(curve.b0_sq, p);
        for tau in 1..p {
            if fb_pts.len() >= target_b {
                break;
            }
            // Eq 1: a0^2 t1^2 = c0^2 + b0^2 tau^2 (with t3 = 1)
            let tau2 = fp_sqr_c(tau, p, &mut cnt);
            let t1_sq = fp_mul_c(
                fp_add(curve.c0_sq, fp_mul_c(curve.b0_sq, tau2, p, &mut cnt), p),
                inv_a0_sq,
                p,
                &mut cnt,
            );
            let Some(t1) = fp_sqrt(t1_sq, p) else {
                continue;
            };
            if t1 == 0 {
                continue;
            }
            // Eq 2: b0^2 t2^2 = c0^2 t1^2 - a0^2
            let t2_sq = fp_mul_c(
                fp_sub(fp_mul_c(curve.c0_sq, t1_sq, p, &mut cnt), curve.a0_sq, p),
                inv_b0_sq,
                p,
                &mut cnt,
            );
            let Some(t2) = fp_sqrt(t2_sq, p) else {
                continue;
            };
            if t2 == 0 {
                continue;
            }
            // Test signs (±t1, ±t2) for membership in prime-order subgroup G
            let mut added = false;
            for s1 in [t1, p - t1] {
                if added {
                    break;
                }
                for s2 in [t2, p - t2] {
                    let th = ThetaPt {
                        t0: tau,
                        t1: s1,
                        t2: s2,
                        t3: 1,
                    };
                    let wpt = curve.j_to_w(curve.theta_to_j(th));
                    let WeierPt::Aff(wx, wy) = wpt else {
                        continue;
                    };
                    let cand = WeierPt::Aff(wx, wy.min(p - wy));
                    let mut mcnt = OpCounter::default();
                    if curve.w_mul_affine(cand, r, &mut mcnt) == WeierPt::Inf && seen_x.insert(wx) {
                        let idx = fb_pts.len();
                        fb_pts.push(cand);
                        if let WeierPt::Aff(cx, cy) = cand {
                            fb_map.insert(cx, (idx, cy));
                        }
                        added = true;
                        break;
                    }
                }
            }
        }
    }

    let b_sz = fb_pts.len();
    let fb_neg: Vec<WeierPt> = fb_pts.iter().map(|&pt| curve.w_neg(pt)).collect();

    // 2. Collect m=2 relations: [u]G + [v]Q = s1*B[i] + s2*B[j] via factor-base probing
    //    (using theta/Jacobi arithmetic if use_theta_fb, Weierstrass arithmetic otherwise!)
    let fb_pts_j: Vec<JacobiPt> = fb_pts.iter().map(|&pt| curve.w_to_j(pt)).collect();
    let fb_neg_j: Vec<JacobiPt> = fb_pts_j.iter().map(|&pt| curve.j_neg(pt)).collect();
    let fb_map_j: HashMap<u64, (usize, JacobiPt)> = fb_pts_j
        .iter()
        .enumerate()
        .map(|(i, &jp)| {
            let n = curve.j_normalize(jp);
            let cx = n.x.min(p - n.x);
            (cx, (i, n))
        })
        .collect();
    let g_j = curve.gen_prime_j;
    let q_j = curve.w_to_j(q_target_w);

    let mut rels: Vec<SparseRel> = Vec::with_capacity(b_sz * 3);
    let mut core_cols_final = 0usize;

    let mut round = 0u64;
    while round < 400_000 {
        round += 1;
        let u = rng.gen_range(1, r);
        let v = rng.gen_range(1, r);

        if !use_theta_fb {
            let pt_r = curve.w_add(
                curve.w_mul_affine(g_w, u, &mut cnt),
                curve.w_mul_affine(q_target_w, v, &mut cnt),
                &mut cnt,
            );
            // Probe R - B[i] in FB (and R + B[i] in FB)
            'probe_w: for i in 0..b_sz {
                for &(sgn_i, sub_pt) in &[(1u64, fb_neg[i]), (r - 1, fb_pts[i])] {
                    let rem = curve.w_add(pt_r, sub_pt, &mut cnt);
                    if let WeierPt::Aff(rx, ry) = rem {
                        if let Some(&(j, by)) = fb_map.get(&rx) {
                            let sgn_j = if ry == by { 1u64 } else { r - 1 };
                            let cols = if i == j {
                                let sum_c = (sgn_i + sgn_j) % r;
                                if sum_c == 0 {
                                    continue;
                                }
                                vec![(i, sum_c)]
                            } else {
                                vec![(i, sgn_i), (j, sgn_j)]
                            };
                            rels.push(SparseRel { cols, u, v });
                            break 'probe_w;
                        }
                    }
                }
            }
        } else {
            let pt_r = curve.j_add(
                curve.j_mul(g_j, u, &mut cnt),
                curve.j_mul(q_j, v, &mut cnt),
                &mut cnt,
            );
            'probe_t: for i in 0..b_sz {
                for &(sgn_i, sub_pt) in &[(1u64, fb_neg_j[i]), (r - 1, fb_pts_j[i])] {
                    let rem = curve.j_add(pt_r, sub_pt, &mut cnt);
                    let (cn, _) = canon_jacobi(rem, p, &mut cnt);
                    if let Some(&(j, bj)) = fb_map_j.get(&cn.x) {
                        if curve.j_proj_eq(rem, bj) || curve.j_proj_eq(rem, curve.j_neg(bj)) {
                            let sgn_j = if curve.j_proj_eq(rem, bj) { 1u64 } else { r - 1 };
                            let cols = if i == j {
                                let sum_c = (sgn_i + sgn_j) % r;
                                if sum_c == 0 {
                                    continue;
                                }
                                vec![(i, sum_c)]
                            } else {
                                vec![(i, sgn_i), (j, sgn_j)]
                            };
                            rels.push(SparseRel { cols, u, v });
                            break 'probe_t;
                        }
                    }
                }
            }
        }

        // Periodically check 2-core surplus and invoke Sparse Wiedemann mod r
        if rels.len() >= b_sz + 4 && rels.len().is_multiple_of(4) {
            let (kept_idx, core_rows, core_cols) = prune_two_core(&rels, b_sz);
            if core_cols > 0 && core_rows.len() >= core_cols + 2 {
                core_cols_final = core_cols;
                if let Some(kern) =
                    sparse_wiedemann_left_kernel(&core_rows, core_cols, r, &mut rng, &mut cnt)
                {
                    let mut sum_u = 0u64;
                    let mut sum_v = 0u64;
                    for (ki, &coeff) in kern.iter().enumerate() {
                        if coeff != 0 {
                            let rel = &rels[kept_idx[ki]];
                            sum_u = fp_add(sum_u, fp_mul_c(coeff, rel.u, r, &mut cnt), r);
                            sum_v = fp_add(sum_v, fp_mul_c(coeff, rel.v, r, &mut cnt), r);
                        }
                    }
                    if sum_v != 0 {
                        let k_rec = fp_mul_c(fp_neg(sum_u, r), fp_inv_c(sum_v, r, &mut cnt), r, &mut cnt);
                        let mut vcnt = OpCounter::default();
                        if curve.w_mul_affine(g_w, k_rec, &mut vcnt) == q_target_w {
                            return SolveMetrics {
                                verified: true,
                                k_rec,
                                group_ops: cnt.group_ops,
                                fmul: cnt.fmul,
                                finv: cnt.finv,
                                ops30: cnt.ops30(),
                                wall_ns: t0.elapsed().as_nanos() as u64,
                                extra_info: core_cols_final as u64,
                            };
                        }
                    }
                }
            }
        }
    }

    SolveMetrics {
        verified: false,
        k_rec: 0,
        group_ops: cnt.group_ops,
        fmul: cnt.fmul,
        finv: cnt.finv,
        ops30: cnt.ops30(),
        wall_ns: t0.elapsed().as_nanos() as u64,
        extra_info: core_cols_final as u64,
    }
}

pub fn solve_weier_m2_ic(curve: &ThetaCurve, q_target: WeierPt, seed: u64) -> SolveMetrics {
    solve_m2_ic_core(curve, q_target, false, seed)
}

pub fn solve_theta_m2_ic(curve: &ThetaCurve, q_target: WeierPt, seed: u64) -> SolveMetrics {
    solve_m2_ic_core(curve, q_target, true, seed)
}

// ---------------------------------------------------------------------------
// Comprehensive Release Unit Tests (< 2 s)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hadamard_h4_involution_and_parseval() {
        let p = 4093u64;
        let mut rng = SplitMix64::new(12345);
        for _ in 0..500 {
            let v = [
                rng.gen_range(0, p),
                rng.gen_range(0, p),
                rng.gen_range(0, p),
                rng.gen_range(0, p),
            ];
            let hv = hadamard_h4(v, p);
            let hhv = hadamard_h4(hv, p);
            for i in 0..4 {
                assert_eq!(hhv[i], fp_mul(4, v[i], p));
            }
            assert_eq!(
                sum_of_squares_4(hv, p),
                fp_mul(4, sum_of_squares_4(v, p), p)
            );
        }
    }

    #[test]
    fn test_h8_theta_curve_embedding_riemann_ladder_and_phi2() {
        let curves = generate_h8_theta_curves(&[12, 14], 202612259001);
        assert_eq!(curves.len(), 2);
        for c in &curves {
            assert_eq!(c.cofactor, 8);
            assert!(is_prime_u64(c.r));
            let p1 = run_panel1_curve(c, 60, 40, 10, 1001 + c.id as u64, 2001 + c.id as u64);
            assert_eq!(p1.iso_hom_ok, p1.iso_hom_total);
            assert_eq!(p1.h4_ok, p1.h4_total);
            assert_eq!(p1.riemann_p3_ok, p1.riemann_p3_total);
            assert_eq!(p1.lvl2_diff_ok, p1.lvl2_diff_total);
            assert_eq!(p1.lvl2_dbl_ok, p1.lvl2_dbl_total);
            assert_eq!(p1.ladder_ok, p1.ladder_total);
            assert!(p1.fmul_speedup_vs_proj > 1.25);

            let p2 = run_panel2_curve(c, 60, 16, 3001 + c.id as u64, 4001 + c.id as u64);
            assert_eq!(p2.phi2_curve_ok, p2.phi2_curve_total);
            assert_eq!(p2.phi2_hom_ok, p2.phi2_hom_total);
            assert!(p2.codomain_order_match);
            assert_eq!(p2.kernel_size, 2);
            assert!(p2.prime_subgroup_iso_ok);
            assert_eq!(p2.full_curve_leak_ok, p2.full_curve_leak_total);
            assert_eq!(p2.cleared_subgroup_zero_ok, p2.full_curve_leak_total);
        }
    }

    #[test]
    fn test_h4_jacobi_curve_and_s3_elimination() {
        let curves = generate_h4_jacobi_curves(&[12, 13], 202612259002);
        assert_eq!(curves.len(), 2);
        for c in &curves {
            assert_eq!(c.cofactor, 4);
            assert!(is_prime_u64(c.r));
            let p1 = run_panel1_curve(c, 50, 0, 0, 5001 + c.id as u64, 6001);
            assert_eq!(p1.iso_hom_ok, p1.iso_hom_total);
            let p3a = run_panel3a_curve(c, 50, 7001 + c.id as u64);
            assert_eq!(p3a.p3_quadrics_ok, p3a.triples_tested);
            assert_eq!(p3a.eliminated_jacobi_s3_ok, p3a.triples_tested);
            assert_eq!(p3a.weierstrass_s3_ok, p3a.triples_tested);
        }
    }

    #[test]
    fn test_live_ecdlp_rho_and_m2_wiedemann_ic_both_coords() {
        let curves = generate_h8_theta_curves(&[12, 13], 202612259003);
        let mut dummy = OpCounter::default();
        for c in &curves {
            let k_secret = (c.r / 3).max(7);
            let q_w = c.w_mul_affine(c.gen_prime_w, k_secret, &mut dummy);
            let q_j = c.j_mul(c.gen_prime_j, k_secret, &mut dummy);

            let rw = solve_weier_neg_rho_w16(c, q_w, 8001 + c.id as u64);
            assert!(rw.verified && rw.k_rec == k_secret);

            let rt = solve_theta_jacobi_neg_rho_w16(c, q_j, 8101 + c.id as u64);
            assert!(rt.verified && rt.k_rec == k_secret);

            let icw = solve_weier_m2_ic(c, q_w, 8201 + c.id as u64);
            assert!(icw.verified && icw.k_rec == k_secret);

            let ict = solve_theta_m2_ic(c, q_w, 8301 + c.id as u64);
            assert!(ict.verified && ict.k_rec == k_secret);
        }
    }

    #[test]
    fn test_bezout_and_macaulay_inflation_counts() {
        assert_eq!(1u64 << 9, 512);
        assert_eq!(binom(9 + 4, 4), 715);
        assert_eq!(binom(3 + 4, 4), 35);
        assert_eq!(binom(9 + 5, 5), 2002);
        assert_eq!(binom(3 + 5, 5), 56);
    }
}
