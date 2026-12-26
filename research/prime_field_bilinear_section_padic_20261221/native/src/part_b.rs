#![forbid(unsafe_code)]

//! Part B: Zero-Sage exact `p`-adic height (`IDEA-20261109-65e19e`), `E^nat(Z_p)` torsion cocycle
//! vs Kedlaya-Monsky-Washnitzer formal Coleman integral of `x dx / y` (`IDEA-20261109-e2592b`),
//! and algebraic `F_p` third-kind Cartier defect `delta([k]G)` (`IDEA-20261109-0b50ea`) across 20
//! prime-order non-anomalous curves (`10` generic + `10` `j = 0`) plus Smart anomalous control.

use crate::fp::{
    cartier_defect_direct_poly, cartier_defect_fast, exact_lagrange_degree_fp, inv_mod, is_prime,
    mul_mod, neg_mod, precompute_curve_f_half, AffinePoint, FpCurve,
};
use crate::rng::SplitMix64;
use crate::u256_mod::{
    add_mod_u128, inv_mod_u128, mul_mod_u128, neg_mod_u128, pow_mod_u128, sub_mod_u128, U256,
};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct ProjPoint {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

#[derive(Clone, Copy, Debug)]
pub struct PadicCurve8 {
    pub p: u64,
    pub p5: u128,
    pub p6: u128,
    pub p7: u128,
    pub p8: u128,
    pub a: u128,
    pub b: u128,
    pub order: u64,
}

impl PadicCurve8 {
    pub fn from_fp_curve(c: &FpCurve) -> Self {
        let p = c.p as u128;
        let p2 = p * p;
        let p4 = p2 * p2;
        let p5 = p4 * p;
        let p6 = p5 * p;
        let p7 = p6 * p;
        let p8 = p7 * p;
        Self {
            p: c.p,
            p5,
            p6,
            p7,
            p8,
            a: c.a as u128,
            b: c.b as u128,
            order: c.order,
        }
    }

    pub fn infinity(&self) -> ProjPoint {
        ProjPoint { x: 0, y: 1, z: 0 }
    }

    pub fn is_infinity_mod_p8(&self, pt: ProjPoint) -> bool {
        pt.x.is_multiple_of(self.p8)
            && pt.z.is_multiple_of(self.p8)
            && !pt.y.is_multiple_of(self.p as u128)
    }

    pub fn is_in_formal_group(&self, pt: ProjPoint) -> bool {
        let p = self.p as u128;
        pt.x.is_multiple_of(p) && pt.z.is_multiple_of(p) && !pt.y.is_multiple_of(p)
    }

    pub fn normalize(&self, pt: ProjPoint) -> ProjPoint {
        let p = self.p as u128;
        let m = self.p8;
        if !pt.z.is_multiple_of(p) {
            let inv_z = inv_mod_u128(pt.z, m);
            ProjPoint {
                x: mul_mod_u128(pt.x, inv_z, m),
                y: mul_mod_u128(pt.y, inv_z, m),
                z: 1,
            }
        } else {
            assert!(!pt.y.is_multiple_of(p), "invalid projective point mod p");
            let inv_y = inv_mod_u128(pt.y, m);
            ProjPoint {
                x: mul_mod_u128(pt.x, inv_y, m),
                y: 1,
                z: mul_mod_u128(pt.z, inv_y, m),
            }
        }
    }

    pub fn neg(&self, pt: ProjPoint) -> ProjPoint {
        ProjPoint {
            x: pt.x,
            y: neg_mod_u128(pt.y, self.p8),
            z: pt.z,
        }
    }

    /// Complete division-free Renes-Costello-Batina homogeneous group law on
    /// `Y^2 Z = X^3 + a X Z^2 + b Z^3` over `Z / p^8 Z` (valid for all pairs when `#E(F_p)` is odd).
    pub fn add(&self, p1: ProjPoint, p2: ProjPoint) -> ProjPoint {
        let m = self.p8;
        let a = self.a;
        let b3 = mul_mod_u128(3, self.b, m);
        let a2 = mul_mod_u128(a, a, m);

        let x1x2 = mul_mod_u128(p1.x, p2.x, m);
        let y1y2 = mul_mod_u128(p1.y, p2.y, m);
        let z1z2 = mul_mod_u128(p1.z, p2.z, m);
        let x1y2_p_x2y1 = add_mod_u128(mul_mod_u128(p1.x, p2.y, m), mul_mod_u128(p2.x, p1.y, m), m);
        let x1z2_p_x2z1 = add_mod_u128(mul_mod_u128(p1.x, p2.z, m), mul_mod_u128(p2.x, p1.z, m), m);
        let y1z2_p_y2z1 = add_mod_u128(mul_mod_u128(p1.y, p2.z, m), mul_mod_u128(p2.y, p1.z, m), m);

        let axz_p_3bzz = add_mod_u128(mul_mod_u128(a, x1z2_p_x2z1, m), mul_mod_u128(b3, z1z2, m), m);
        let ym = sub_mod_u128(y1y2, axz_p_3bzz, m);
        let yp = add_mod_u128(y1y2, axz_p_3bzz, m);

        let mid = sub_mod_u128(
            add_mod_u128(mul_mod_u128(a, x1x2, m), mul_mod_u128(b3, x1z2_p_x2z1, m), m),
            mul_mod_u128(a2, z1z2, m),
            m,
        );
        let x3x_p_az = add_mod_u128(mul_mod_u128(3, x1x2, m), mul_mod_u128(a, z1z2, m), m);

        let x3 = sub_mod_u128(
            mul_mod_u128(x1y2_p_x2y1, ym, m),
            mul_mod_u128(y1z2_p_y2z1, mid, m),
            m,
        );
        let y3 = add_mod_u128(
            mul_mod_u128(x3x_p_az, mid, m),
            mul_mod_u128(yp, ym, m),
            m,
        );
        let z3 = add_mod_u128(
            mul_mod_u128(y1z2_p_y2z1, yp, m),
            mul_mod_u128(x1y2_p_x2y1, x3x_p_az, m),
            m,
        );
        self.normalize(ProjPoint { x: x3, y: y3, z: z3 })
    }

    pub fn scalar_mul(&self, mut k: u128, mut base: ProjPoint) -> ProjPoint {
        let mut acc = self.infinity();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Minimum-integer Hensel lift `P_0 = (x_0 : tilde(y_0) : 1)` of `(x_0, y_0) in E(F_p)` to `E(Z / p^8 Z)`.
    pub fn lift_min_int(&self, pt: (u64, u64)) -> ProjPoint {
        let m = self.p8;
        let x = pt.0 as u128;
        let x2 = mul_mod_u128(x, x, m);
        let x3 = mul_mod_u128(x2, x, m);
        let rhs = add_mod_u128(add_mod_u128(x3, mul_mod_u128(self.a, x, m), m), self.b, m);
        let inv2 = inv_mod_u128(2, m);
        let mut y = pt.1 as u128;
        for _ in 0..4 {
            let inv_y = inv_mod_u128(y, m);
            let q = mul_mod_u128(rhs, inv_y, m);
            y = mul_mod_u128(add_mod_u128(y, q, m), inv2, m);
        }
        assert_eq!(mul_mod_u128(y, y, m), rhs, "Hensel y-lift failed");
        ProjPoint { x, y, z: 1 }
    }

    /// Unique canonical `N`-torsion lift `tilde(P) in E(Z / p^8 Z)` satisfying `[N] tilde(P) = O mod p^8`,
    /// computed directly from `P` alone via `tilde(P) = P_0 - [N^{-1} mod p^7]([N] P_0)`.
    pub fn canonical_torsion_lift(&self, pt: (u64, u64)) -> (ProjPoint, ProjPoint) {
        let p0 = self.lift_min_int(pt);
        let n = self.order as u128;
        let t = self.scalar_mul(n, p0);
        assert!(self.is_in_formal_group(t));
        let inv_n_p7 = inv_mod_u128(n % self.p7, self.p7);
        let delta = self.scalar_mul(inv_n_p7, t);
        let tilde_p = self.add(p0, self.neg(delta));
        let check = self.scalar_mul(n, tilde_p);
        assert!(self.is_infinity_mod_p8(check), "[N] tilde(P) != O mod p^8");
        (tilde_p, p0)
    }

    /// Exact formal-group logarithm `log_{E_hat}(T) in p (Z / p^8 Z)` for `T in E_hat(p Z / p^8 Z)`:
    /// `z = -X / Y`, `log_{E_hat}(z) = z + (2 a / 5) z^5 + (3 b / 7) z^7 (mod p^8)`.
    pub fn formal_group_log(&self, t: ProjPoint) -> u128 {
        assert!(self.is_in_formal_group(t));
        let m = self.p8;
        let inv_y = inv_mod_u128(t.y, m);
        let z = neg_mod_u128(mul_mod_u128(t.x, inv_y, m), m);
        assert_eq!(z % (self.p as u128), 0);
        if z == 0 {
            return 0;
        }
        let z2 = mul_mod_u128(z, z, m);
        let z4 = mul_mod_u128(z2, z2, m);
        let z5 = mul_mod_u128(z4, z, m);
        let z7 = mul_mod_u128(z5, z2, m);

        let c5 = mul_mod_u128(mul_mod_u128(2, self.a, m), inv_mod_u128(5, m), m);
        let c7 = mul_mod_u128(mul_mod_u128(3, self.b, m), inv_mod_u128(7, m), m);
        add_mod_u128(
            z,
            add_mod_u128(mul_mod_u128(c5, z5, m), mul_mod_u128(c7, z7, m), m),
            m,
        )
    }

    /// Exact Iwasawa `p`-adic logarithm `log_p(u) in p (Z / p^8 Z)` for any unit `u in (Z / p^8 Z)^*`.
    pub fn padic_log_unit(&self, u: u128) -> u128 {
        let p = self.p as u128;
        let m = self.p8;
        assert_ne!(u % p, 0, "padic_log_unit called on non-unit");
        let v = pow_mod_u128(u, p - 1, m);
        let t = sub_mod_u128(v, 1, m);
        assert_eq!(t % p, 0);
        let mut acc = 0u128;
        let mut t_pow = t;
        for j in 1..=7u128 {
            let term = mul_mod_u128(t_pow, inv_mod_u128(j, m), m);
            if j % 2 == 1 {
                acc = add_mod_u128(acc, term, m);
            } else {
                acc = sub_mod_u128(acc, term, m);
            }
            t_pow = mul_mod_u128(t_pow, t, m);
        }
        mul_mod_u128(acc, inv_mod_u128(p - 1, m), m)
    }

    /// Division polynomials `psi_0 .. psi_max` evaluated at an affine point `pt = (x : y : 1)` mod `p^8`.
    pub fn division_polys(&self, pt: ProjPoint, max_n: usize) -> Vec<u128> {
        assert_eq!(pt.z, 1);
        let m = self.p8;
        let x = pt.x;
        let y = pt.y;
        let a = self.a;
        let b = self.b;

        let mut psi = vec![0u128; max_n.max(5) + 1];
        psi[0] = 0;
        psi[1] = 1;
        let two_y = mul_mod_u128(2, y, m);
        let inv_2y = inv_mod_u128(two_y, m);
        psi[2] = two_y;

        let x2 = mul_mod_u128(x, x, m);
        let x3 = mul_mod_u128(x2, x, m);
        let x4 = mul_mod_u128(x2, x2, m);
        let x6 = mul_mod_u128(x4, x2, m);
        let a2 = mul_mod_u128(a, a, m);
        let a3 = mul_mod_u128(a2, a, m);
        let b2 = mul_mod_u128(b, b, m);

        // psi_3 = 3 x^4 + 6 a x^2 + 12 b x - a^2
        let t3 = add_mod_u128(
            add_mod_u128(
                mul_mod_u128(3, x4, m),
                mul_mod_u128(6, mul_mod_u128(a, x2, m), m),
                m,
            ),
            mul_mod_u128(12, mul_mod_u128(b, x, m), m),
            m,
        );
        psi[3] = sub_mod_u128(t3, a2, m);

        // psi_4 = 4 y (x^6 + 5 a x^4 + 20 b x^3 - 5 a^2 x^2 - 4 a b x - 8 b^2 - a^3)
        let pos4 = add_mod_u128(
            x6,
            add_mod_u128(
                mul_mod_u128(5, mul_mod_u128(a, x4, m), m),
                mul_mod_u128(20, mul_mod_u128(b, x3, m), m),
                m,
            ),
            m,
        );
        let neg4 = add_mod_u128(
            add_mod_u128(
                mul_mod_u128(5, mul_mod_u128(a2, x2, m), m),
                mul_mod_u128(4, mul_mod_u128(mul_mod_u128(a, b, m), x, m), m),
                m,
            ),
            add_mod_u128(mul_mod_u128(8, b2, m), a3, m),
            m,
        );
        psi[4] = mul_mod_u128(mul_mod_u128(4, y, m), sub_mod_u128(pos4, neg4, m), m);

        for n in 5..=max_n {
            if n % 2 == 1 {
                let k = n / 2;
                let pm3 = mul_mod_u128(mul_mod_u128(psi[k], psi[k], m), psi[k], m);
                let pmp1_3 = mul_mod_u128(mul_mod_u128(psi[k + 1], psi[k + 1], m), psi[k + 1], m);
                psi[n] = sub_mod_u128(
                    mul_mod_u128(psi[k + 2], pm3, m),
                    mul_mod_u128(psi[k - 1], pmp1_3, m),
                    m,
                );
            } else {
                let k = n / 2;
                let left = mul_mod_u128(psi[k + 2], mul_mod_u128(psi[k - 1], psi[k - 1], m), m);
                let right = mul_mod_u128(psi[k - 2], mul_mod_u128(psi[k + 1], psi[k + 1], m), m);
                let bracket = sub_mod_u128(left, right, m);
                psi[n] = mul_mod_u128(mul_mod_u128(psi[k], inv_2y, m), bracket, m);
            }
        }
        psi.truncate(max_n + 1);
        psi
    }

    /// Ward EDS local Neron quasi-quadratic function on a canonical `N`-torsion lift `tilde(R)`:
    /// `b_R^2 = -psi_{N+1}(tilde(R)) / psi_{N-1}(tilde(R)) mod p^8`,
    /// `lambda_EDS(tilde(R)) = -log_p(b_R^2) / (4 N) mod p^8`.
    pub fn ward_eds_quasi_height(&self, tilde_r: ProjPoint) -> (u128, Vec<u128>) {
        let n = self.order as usize;
        let m = self.p8;
        let psi = self.division_polys(tilde_r, n + 1);
        assert_eq!(psi[n] % m, 0, "psi_N(tilde_R) must vanish mod p^8");
        let num = neg_mod_u128(psi[n + 1], m);
        let den = inv_mod_u128(psi[n - 1], m);
        let b_sq = mul_mod_u128(num, den, m);
        let log_b_sq = self.padic_log_unit(b_sq);
        let inv_4n = inv_mod_u128(4 * (self.order as u128), m);
        let lambda_eds = mul_mod_u128(neg_mod_u128(log_b_sq, m), inv_4n, m);
        (lambda_eds, psi)
    }

    /// True quadratic canonical `p`-adic height `Lambda(R_0) = (log_{E_hat}([N] R_0) / N)^2 mod p^8`.
    pub fn quadratic_padic_height(&self, r0: ProjPoint) -> u128 {
        let m = self.p8;
        let n = self.order as u128;
        let nr0 = self.scalar_mul(n, r0);
        if self.is_infinity_mod_p8(nr0) {
            return 0;
        }
        let log_nr0 = self.formal_group_log(nr0);
        let ell = mul_mod_u128(log_nr0, inv_mod_u128(n, m), m);
        mul_mod_u128(ell, ell, m)
    }

    /// Chord/tangent slope `lambda(P, Q)` over `Z / p^8 Z` for affine points `P, Q` with `P + Q != O mod p`.
    pub fn slope_mod_p8(&self, p1: ProjPoint, p2: ProjPoint) -> u128 {
        assert_eq!(p1.z, 1);
        assert_eq!(p2.z, 1);
        let m = self.p8;
        let p = self.p as u128;
        if p1.x % p == p2.x % p {
            assert_eq!(p1, p2, "opposite points encountered inside [N-1] chain");
            let num = add_mod_u128(mul_mod_u128(3, mul_mod_u128(p1.x, p1.x, m), m), self.a, m);
            let den = inv_mod_u128(mul_mod_u128(2, p1.y, m), m);
            mul_mod_u128(num, den, m)
        } else {
            let num = sub_mod_u128(p2.y, p1.y, m);
            let den = inv_mod_u128(sub_mod_u128(p2.x, p1.x, m), m);
            mul_mod_u128(num, den, m)
        }
    }

    /// `E^nat(Z / p^8 Z)` unique `N`-torsion section cocycle coordinate `c_nat(tilde(P))` in `O(log N)` ops,
    /// computed directly from `tilde(P)` alone without any secret scalar `k`.
    pub fn enat_cocycle_coord(&self, tilde_p: ProjPoint) -> u128 {
        let m = self.p8;
        let mut exp = (self.order - 1) as u128;
        let mut base_pt = tilde_p;
        let mut base_coc = 0u128;
        let mut acc_pt: Option<(ProjPoint, u128)> = None;

        while exp > 0 {
            if exp & 1 == 1 {
                acc_pt = Some(match acc_pt {
                    None => (base_pt, base_coc),
                    Some((ap, ac)) => {
                        let lam = self.slope_mod_p8(ap, base_pt);
                        let np = self.add(ap, base_pt);
                        let nc = add_mod_u128(add_mod_u128(ac, base_coc, m), lam, m);
                        (np, nc)
                    }
                });
            }
            exp >>= 1;
            if exp > 0 {
                let lam = self.slope_mod_p8(base_pt, base_pt);
                base_pt = self.add(base_pt, base_pt);
                base_coc = add_mod_u128(mul_mod_u128(2, base_coc, m), lam, m);
            }
        }
        let (final_pt, s_nm1) = acc_pt.unwrap();
        assert_eq!(final_pt, self.neg(tilde_p));
        let inv_n = inv_mod_u128(self.order as u128, m);
        mul_mod_u128(neg_mod_u128(s_nm1, m), inv_n, m)
    }
}

// ---------------- Independent Kedlaya-Monsky-Washnitzer Coleman Integrator ----------------

#[derive(Clone, Debug)]
pub struct KedlayaData {
    pub p: u64,
    pub prec_exp: u32,
    pub m_cur: U256,
    pub fmap: [[U256; 2]; 2], // row r: phi*(omega_r) = fmap[r][0]*omega_0 + fmap[r][1]*omega_1 + d H_r
    pub vert_cob: [Vec<[U256; 3]>; 2], // vert_cob[r][m] = S_m(x) of deg <= 2 for term S_m(x)*y / f(x)^m
    pub horiz_cob: [Vec<U256>; 2],     // horiz_cob[r][k] = coeff of x^k * y
}

fn poly_trim_u256(v: &mut Vec<U256>) {
    while v.last().is_some_and(|c| c.is_zero()) {
        v.pop();
    }
}

fn poly_add_assign_u256(dst: &mut Vec<U256>, src: &[U256], m: U256) {
    if dst.len() < src.len() {
        dst.resize(src.len(), U256::ZERO);
    }
    for (i, &c) in src.iter().enumerate() {
        if !c.is_zero() {
            dst[i] = dst[i].add_mod(c, m);
        }
    }
    poly_trim_u256(dst);
}

fn poly_mul_u256(a: &[U256], b: &[U256], m: U256) -> Vec<U256> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![U256::ZERO; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai.is_zero() {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if !bj.is_zero() {
                out[i + j] = out[i + j].add_mod(ai.mul_mod(bj, m), m);
            }
        }
    }
    poly_trim_u256(&mut out);
    out
}

/// Fast division of `poly` by `f(x) = x^3 + a x + b` over `Z / m Z`: returns `(quot, rem_deg_le_2)`.
fn div_rem_by_cubic_u256(mut poly: Vec<U256>, a: U256, b: U256, m: U256) -> (Vec<U256>, [U256; 3]) {
    poly_trim_u256(&mut poly);
    if poly.len() < 3 {
        let mut r = [U256::ZERO; 3];
        for (i, &c) in poly.iter().enumerate() {
            r[i] = c;
        }
        return (Vec::new(), r);
    }
    let q_len = poly.len() - 3;
    let mut q = vec![U256::ZERO; q_len];
    for i in (3..poly.len()).rev() {
        let lead = poly[i];
        q[i - 3] = lead;
        if !lead.is_zero() {
            if !a.is_zero() {
                let ca = lead.mul_mod(a, m);
                poly[i - 2] = poly[i - 2].sub_mod(ca, m);
            }
            let cb = lead.mul_mod(b, m);
            poly[i - 3] = poly[i - 3].sub_mod(cb, m);
        }
    }
    let rem = [poly[0], poly[1], poly[2]];
    poly_trim_u256(&mut q);
    (q, rem)
}

fn reduce_vec_mod(v: &mut Vec<U256>, m_new: U256) {
    for c in v.iter_mut() {
        if U256::ge(*c, m_new) {
            *c = U256::ONE.mul_mod(*c, m_new);
        }
    }
    poly_trim_u256(v);
}

/// Divide `c in Z / p^e Z` by integer `denom = 2*k - 1` (`1 <= denom < p^2`), updating precision
/// `(e, m)` down by `1` power of `p` ONLY if `p | denom` (asserting `p | c`!).
fn div_coeff_by_odd_int(c: U256, denom: u64, p: u64, e: &mut u32, m: &mut U256) -> (U256, bool) {
    if denom.is_multiple_of(p) {
        let q_unit = denom / p;
        assert!(!q_unit.is_multiple_of(p));
        let (c_div_p, rem) = c.div_rem_u64(p);
        assert_eq!(rem, 0, "Kedlaya integrality check failed: coeff not divisible by p={p}");
        *e -= 1;
        *m = U256::pow_u64(p, *e);
        let inv_q = U256::from_u64(q_unit).inv_mod_prime_pow(p, *e, *m);
        let c_red = U256::ONE.mul_mod(c_div_p, *m);
        (c_red.mul_mod(inv_q, *m), true)
    } else {
        let inv_d = U256::from_u64(denom).inv_mod_prime_pow(p, *e, *m);
        (c.mul_mod(inv_d, *m), false)
    }
}

/// Build the independent Kedlaya-Monsky-Washnitzer Frobenius matrix `F` and coboundaries `H_0, H_1`
/// starting at precision `p^15` (`M = 4` Frobenius series terms -> exact modulo `p^4`).
pub fn build_kedlaya_frobenius(curve: &FpCurve) -> KedlayaData {
    let p = curve.p;
    let init_exp = 15u32;
    let m_init = U256::pow_u64(p, init_exp);
    let a_u = U256::from_u64(curve.a);
    let b_u = U256::from_u64(curve.b);

    // Closed-form Bezout V(x) = (4 a^3 + 27 b^2)^{-1} (6 a x^2 - 9 b x + 4 a^2) mod p^15
    let a2 = a_u.mul_mod(a_u, m_init);
    let a3 = a2.mul_mod(a_u, m_init);
    let b2 = b_u.mul_mod(b_u, m_init);
    let d0 = U256::from_u64(4)
        .mul_mod(a3, m_init)
        .add_mod(U256::from_u64(27).mul_mod(b2, m_init), m_init);
    let inv_d0 = d0.inv_mod_prime_pow(p, init_exp, m_init);
    let v_bez = [
        inv_d0.mul_mod(U256::from_u64(4).mul_mod(a2, m_init), m_init),
        inv_d0.mul_mod(U256::from_u64(9).mul_mod(b_u, m_init).neg_mod(m_init), m_init),
        inv_d0.mul_mod(U256::from_u64(6).mul_mod(a_u, m_init), m_init),
    ];
    let f_prime = [a_u, U256::ZERO, U256::from_u64(3)];
    let f_cubic = vec![b_u, a_u, U256::ZERO, U256::ONE];

    // E(x) = f(x^p) - f(x)^p mod p^15
    let mut f_pow_p = vec![U256::ONE];
    let mut base_f = f_cubic.clone();
    let mut exp_p = p;
    while exp_p > 0 {
        if exp_p & 1 == 1 {
            f_pow_p = poly_mul_u256(&f_pow_p, &base_f, m_init);
        }
        exp_p >>= 1;
        if exp_p > 0 {
            base_f = poly_mul_u256(&base_f, &base_f, m_init);
        }
    }
    let p_uz = p as usize;
    let mut e_poly = vec![U256::ZERO; 3 * p_uz + 1];
    e_poly[0] = b_u;
    e_poly[p_uz] = a_u;
    e_poly[3 * p_uz] = U256::ONE;
    for (i, &c) in f_pow_p.iter().enumerate() {
        e_poly[i] = e_poly[i].sub_mod(c, m_init);
    }
    poly_trim_u256(&mut e_poly);

    // Binomial coefficients binom(-1/2, j) for j = 0..3 mod p^15:
    // j=0: 1; j=1: -1/2; j=2: 3/8; j=3: -5/16
    let inv2 = U256::from_u64(2).inv_mod_prime_pow(p, init_exp, m_init);
    let inv8 = U256::from_u64(8).inv_mod_prime_pow(p, init_exp, m_init);
    let inv16 = U256::from_u64(16).inv_mod_prime_pow(p, init_exp, m_init);
    let binom_neg_half = [
        U256::ONE,
        inv2.neg_mod(m_init),
        U256::from_u64(3).mul_mod(inv8, m_init),
        U256::from_u64(5).mul_mod(inv16, m_init).neg_mod(m_init),
    ];

    // Powers E(x)^j for j = 0..3
    let e1 = e_poly;
    let e2 = poly_mul_u256(&e1, &e1, m_init);
    let e3 = poly_mul_u256(&e2, &e1, m_init);
    let e_pows = [vec![U256::ONE], e1, e2, e3];

    let mut min_final_exp = init_exp;
    let mut raw_fmap = [[U256::ZERO; 2]; 2];
    let mut vert_cob = [Vec::new(), Vec::new()];
    let mut horiz_cob = [Vec::new(), Vec::new()];

    let k_half = ((p - 1) / 2) as usize;
    let k_max = 3 * p_uz + k_half;

    for r in 0..2usize {
        let mut cur_exp = init_exp;
        let mut m_cur = m_init;
        let x_shift = p_uz * (r + 1) - 1;

        // Inject each j in 0..=3 directly at its native denominator level m = j*p + (p-1)/2!
        let mut injected: [Option<Vec<U256>>; 4] = [None, None, None, None];
        for j in 0..4usize {
            let scale = U256::from_u64(p).mul_mod(binom_neg_half[j], m_cur);
            let mut term = vec![U256::ZERO; x_shift + e_pows[j].len()];
            for (idx, &c) in e_pows[j].iter().enumerate() {
                if !c.is_zero() {
                    term[x_shift + idx] = c.mul_mod(scale, m_cur);
                }
            }
            poly_trim_u256(&mut term);
            injected[j] = Some(term);
        }

        let mut a_cur: Vec<U256> = Vec::new();
        let mut v_cob_r = vec![[U256::ZERO; 3]; k_max + 1];

        for m_lvl in (1..=k_max).rev() {
            if m_lvl >= k_half && (m_lvl - k_half).is_multiple_of(p_uz) {
                let j = (m_lvl - k_half) / p_uz;
                if j < 4 {
                    if let Some(mut inj) = injected[j].take() {
                        reduce_vec_mod(&mut inj, m_cur);
                        poly_add_assign_u256(&mut a_cur, &inj, m_cur);
                    }
                }
            }
            if a_cur.is_empty() {
                continue;
            }
            let a_mod = U256::ONE.mul_mod(a_u, m_cur);
            let b_mod = U256::ONE.mul_mod(b_u, m_cur);
            let (mut q_m, r_m) = div_rem_by_cubic_u256(a_cur, a_mod, b_mod, m_cur);
            if r_m == [U256::ZERO; 3] {
                a_cur = q_m;
                continue;
            }
            let v_mod = [
                U256::ONE.mul_mod(v_bez[0], m_cur),
                U256::ONE.mul_mod(v_bez[1], m_cur),
                U256::ONE.mul_mod(v_bez[2], m_cur),
            ];
            let fp_mod = [
                a_mod,
                U256::ZERO,
                U256::ONE.mul_mod(f_prime[2], m_cur),
            ];
            let rv = poly_mul_u256(&r_m, &v_mod, m_cur);
            let (_, r_rv) = div_rem_by_cubic_u256(rv, a_mod, b_mod, m_cur);
            // Exact identity: R_m(x) - r_rv(x) * f'(x) = K_m(x) * f(x)
            let rrv_fp = poly_mul_u256(&r_rv, &fp_mod, m_cur);
            let mut diff = r_m.to_vec();
            if diff.len() < rrv_fp.len() {
                diff.resize(rrv_fp.len(), U256::ZERO);
            }
            for (i, &c) in rrv_fp.iter().enumerate() {
                diff[i] = diff[i].sub_mod(c, m_cur);
            }
            let (mut k_m, rem_zero) = div_rem_by_cubic_u256(diff, a_mod, b_mod, m_cur);
            assert_eq!(rem_zero, [U256::ZERO; 3], "Kedlaya vertical exactness check failed");

            // W_m(x) = -r_rv(x), S_m(x) = W_m(x) / (2 * m_lvl - 1)
            let denom = (2 * m_lvl - 1) as u64;
            let w0 = r_rv[0].neg_mod(m_cur);
            let w1 = r_rv[1].neg_mod(m_cur);
            let w2 = r_rv[2].neg_mod(m_cur);

            let mut s_m = [U256::ZERO; 3];
            if denom.is_multiple_of(p) {
                let q_unit = denom / p;
                let (d0p, rem0) = w0.div_rem_u64(p);
                let (d1p, rem1) = w1.div_rem_u64(p);
                let (d2p, rem2) = w2.div_rem_u64(p);
                assert_eq!((rem0, rem1, rem2), (0, 0, 0), "Kedlaya vertical p-integrality failed");
                cur_exp -= 1;
                m_cur = U256::pow_u64(p, cur_exp);
                let inv_q = U256::from_u64(q_unit).inv_mod_prime_pow(p, cur_exp, m_cur);
                s_m[0] = U256::ONE.mul_mod(d0p, m_cur).mul_mod(inv_q, m_cur);
                s_m[1] = U256::ONE.mul_mod(d1p, m_cur).mul_mod(inv_q, m_cur);
                s_m[2] = U256::ONE.mul_mod(d2p, m_cur).mul_mod(inv_q, m_cur);
                reduce_vec_mod(&mut q_m, m_cur);
                reduce_vec_mod(&mut k_m, m_cur);
            } else {
                let inv_d = U256::from_u64(denom).inv_mod_prime_pow(p, cur_exp, m_cur);
                s_m[0] = w0.mul_mod(inv_d, m_cur);
                s_m[1] = w1.mul_mod(inv_d, m_cur);
                s_m[2] = w2.mul_mod(inv_d, m_cur);
            }
            v_cob_r[m_lvl] = s_m;

            // A_{m-1}(x) = Q_m(x) + K_m(x) - 2 S_m'(x), where 2 S_m'(x) = 2*s_m[1] + 4*s_m[2]*x
            poly_add_assign_u256(&mut q_m, &k_m, m_cur);
            if q_m.len() < 2 {
                q_m.resize(2, U256::ZERO);
            }
            let two_s1 = s_m[1].add_mod(s_m[1], m_cur);
            let four_s2 = U256::from_u64(4).mul_mod(s_m[2], m_cur);
            q_m[0] = q_m[0].sub_mod(two_s1, m_cur);
            q_m[1] = q_m[1].sub_mod(four_s2, m_cur);
            poly_trim_u256(&mut q_m);
            a_cur = q_m;
        }

        // Horizontal reduction on A_0(x) dx / (2y) from deg = a_cur.len() - 1 down to 2
        let max_h = a_cur.len().saturating_sub(2);
        let mut h_cob_r = vec![U256::ZERO; max_h];
        while a_cur.len() >= 3 {
            let d = a_cur.len() - 1;
            let lead = a_cur.pop().unwrap();
            if lead.is_zero() {
                continue;
            }
            let denom = (2 * d - 1) as u64;
            let (c, dropped) = div_coeff_by_odd_int(lead, denom, p, &mut cur_exp, &mut m_cur);
            if dropped {
                reduce_vec_mod(&mut a_cur, m_cur);
            }
            h_cob_r[d - 2] = c;
            let a_mod = U256::ONE.mul_mod(a_u, m_cur);
            let b_mod = U256::ONE.mul_mod(b_u, m_cur);
            if a_cur.len() <= d - 2 {
                a_cur.resize(d - 1, U256::ZERO);
            }
            let sub_a = c
                .mul_mod(U256::from_u64((2 * d - 3) as u64), m_cur)
                .mul_mod(a_mod, m_cur);
            a_cur[d - 2] = a_cur[d - 2].sub_mod(sub_a, m_cur);
            if d >= 3 {
                let sub_b = c
                    .mul_mod(U256::from_u64((2 * (d - 2)) as u64), m_cur)
                    .mul_mod(b_mod, m_cur);
                a_cur[d - 3] = a_cur[d - 3].sub_mod(sub_b, m_cur);
            }
            poly_trim_u256(&mut a_cur);
        }

        raw_fmap[r][0] = a_cur.first().copied().unwrap_or(U256::ZERO);
        raw_fmap[r][1] = a_cur.get(1).copied().unwrap_or(U256::ZERO);
        vert_cob[r] = v_cob_r;
        horiz_cob[r] = h_cob_r;
        min_final_exp = min_final_exp.min(cur_exp);
    }

    assert!(
        min_final_exp >= 4,
        "Kedlaya final precision p^{min_final_exp} fell below p^4 on p={p}"
    );
    let target_exp = 4u32;
    let m_target = U256::pow_u64(p, target_exp);
    for r in 0..2 {
        for entry in &mut raw_fmap[r] {
            *entry = U256::ONE.mul_mod(*entry, m_target);
        }
        for s in &mut vert_cob[r] {
            for coeff in s.iter_mut() {
                *coeff = U256::ONE.mul_mod(*coeff, m_target);
            }
        }
        for coeff in &mut horiz_cob[r] {
            *coeff = U256::ONE.mul_mod(*coeff, m_target);
        }
    }

    KedlayaData {
        p,
        prec_exp: target_exp,
        m_cur: m_target,
        fmap: raw_fmap,
        vert_cob,
        horiz_cob,
    }
}

/// Evaluate the formal Coleman integral `(int_O^P dx/(2y), int_O^P x dx/(y))` modulo `p^4`
/// from the Kedlaya Frobenius data (`(I_2 - F) int_O^P omega = H(P) - int_P^{phi(P)} omega`).
pub fn kedlaya_coleman_integral_mod_p4(
    padic: &PadicCurve8,
    ked: &KedlayaData,
    pt: ProjPoint,
) -> (u128, u128) {
    assert_eq!(pt.z, 1);
    let p = padic.p;
    let p4 = (p as u128).pow(4);
    let m_u256 = ked.m_cur;
    assert_eq!(m_u256.to_u128_low(), p4);

    let xp = pt.x % p4;
    let yp = pt.y % p4;
    let a = padic.a % p4;
    let b = padic.b % p4;

    let f_xp = add_mod_u128(
        add_mod_u128(
            mul_mod_u128(mul_mod_u128(xp, xp, p4), xp, p4),
            mul_mod_u128(a, xp, p4),
            p4,
        ),
        b,
        p4,
    );
    let inv_fxp = inv_mod_u128(f_xp, p4);

    // 1. Evaluate coboundaries H_0(xp, yp) and H_1(xp, yp) mod p^4
    let mut h_val = [0u128; 2];
    for (r, h_out) in h_val.iter_mut().enumerate() {
        // Vertical part: sum_{m >= 1} (s0 + s1*xp + s2*xp^2) / f(xp)^m (Horner in inv_fxp!)
        let mut v_acc = 0u128;
        for s in ked.vert_cob[r].iter().skip(1).rev() {
            let s0 = s[0].to_u128_low();
            let s1 = s[1].to_u128_low();
            let s2 = s[2].to_u128_low();
            let poly_s = add_mod_u128(
                s0,
                mul_mod_u128(xp, add_mod_u128(s1, mul_mod_u128(s2, xp, p4), p4), p4),
                p4,
            );
            v_acc = mul_mod_u128(add_mod_u128(v_acc, poly_s, p4), inv_fxp, p4);
        }
        // Horizontal part: sum_{k >= 0} h_k * xp^k
        let mut h_acc = 0u128;
        for coeff in ked.horiz_cob[r].iter().rev() {
            h_acc = add_mod_u128(mul_mod_u128(h_acc, xp, p4), coeff.to_u128_low(), p4);
        }
        *h_out = mul_mod_u128(yp, add_mod_u128(v_acc, h_acc, p4), p4);
    }

    // 2. Tiny local residue-disk integral int_P^{phi(P)} omega_r mod p^4:
    // phi(x_P) = x_P^p mod p^4; dx_phi = x_P^p - x_P == 0 (mod p).
    let x_phi = pow_mod_u128(xp, p as u128, p4);
    let dx = sub_mod_u128(x_phi, xp, p4);
    assert_eq!(dx % (p as u128), 0);

    // Expand (1 + u(t))^(-1/2) up to t^3 in (Z / p^4 Z)[t]/(t^4), where
    // u(t) = ((3 xp^2 + a) t + 3 xp t^2 + t^3) / yp^2
    let inv_yp2 = inv_fxp;
    let u1 = mul_mod_u128(
        add_mod_u128(mul_mod_u128(3, mul_mod_u128(xp, xp, p4), p4), a, p4),
        inv_yp2,
        p4,
    );
    let u2 = mul_mod_u128(mul_mod_u128(3, xp, p4), inv_yp2, p4);
    let u3 = inv_yp2;
    let u = [0u128, u1, u2, u3];

    let series_mul4 = |x: &[u128; 4], y: &[u128; 4]| -> [u128; 4] {
        let mut out = [0u128; 4];
        for i in 0..4 {
            for j in 0..(4 - i) {
                out[i + j] = add_mod_u128(out[i + j], mul_mod_u128(x[i], y[j], p4), p4);
            }
        }
        out
    };
    let u_sq = series_mul4(&u, &u);
    let u_cu = series_mul4(&u_sq, &u);
    let b1 = neg_mod_u128(inv_mod_u128(2, p4), p4);
    let b2 = mul_mod_u128(3, inv_mod_u128(8, p4), p4);
    let b3 = neg_mod_u128(mul_mod_u128(5, inv_mod_u128(16, p4), p4), p4);

    let mut inv_sqrt = [1u128, 0, 0, 0];
    for k in 0..4 {
        inv_sqrt[k] = add_mod_u128(inv_sqrt[k], mul_mod_u128(b1, u[k], p4), p4);
        inv_sqrt[k] = add_mod_u128(inv_sqrt[k], mul_mod_u128(b2, u_sq[k], p4), p4);
        inv_sqrt[k] = add_mod_u128(inv_sqrt[k], mul_mod_u128(b3, u_cu[k], p4), p4);
    }
    let inv_2yp = inv_mod_u128(mul_mod_u128(2, yp, p4), p4);
    let mut g0 = [0u128; 4];
    for k in 0..4 {
        g0[k] = mul_mod_u128(inv_2yp, inv_sqrt[k], p4);
    }
    // g1(t) = (xp + t) * g0(t) mod t^4
    let mut g1 = [0u128; 4];
    for k in 0..4 {
        g1[k] = mul_mod_u128(xp, g0[k], p4);
        if k >= 1 {
            g1[k] = add_mod_u128(g1[k], g0[k - 1], p4);
        }
    }

    let integrate_tiny = |g: &[u128; 4]| -> u128 {
        let mut acc = 0u128;
        let mut dx_pow = dx;
        for (k, &gk) in g.iter().enumerate() {
            let term = mul_mod_u128(
                gk,
                mul_mod_u128(dx_pow, inv_mod_u128((k + 1) as u128, p4), p4),
                p4,
            );
            acc = add_mod_u128(acc, term, p4);
            dx_pow = mul_mod_u128(dx_pow, dx, p4);
        }
        acc
    };

    let tiny0 = integrate_tiny(&g0);
    let tiny1 = integrate_tiny(&g1);
    let rhs0 = sub_mod_u128(h_val[0], tiny0, p4);
    let rhs1 = sub_mod_u128(h_val[1], tiny1, p4);

    // 3. Solve 2x2 linear system (I_2 - F) * [I0, I1]^T = [rhs0, rhs1]^T mod p^4
    let m00 = sub_mod_u128(1, ked.fmap[0][0].to_u128_low(), p4);
    let m01 = neg_mod_u128(ked.fmap[0][1].to_u128_low(), p4);
    let m10 = neg_mod_u128(ked.fmap[1][0].to_u128_low(), p4);
    let m11 = sub_mod_u128(1, ked.fmap[1][1].to_u128_low(), p4);

    let det = sub_mod_u128(mul_mod_u128(m00, m11, p4), mul_mod_u128(m01, m10, p4), p4);
    let inv_det = inv_mod_u128(det, p4);

    let i0 = mul_mod_u128(
        sub_mod_u128(mul_mod_u128(m11, rhs0, p4), mul_mod_u128(m01, rhs1, p4), p4),
        inv_det,
        p4,
    );
    let i1 = mul_mod_u128(
        sub_mod_u128(mul_mod_u128(m00, rhs1, p4), mul_mod_u128(m10, rhs0, p4), p4),
        inv_det,
        p4,
    );
    // Notice omega_1 = x dx / (2y), so int (x dx / y) = 2 * i1!
    let int_xdx_over_y = mul_mod_u128(2, i1, p4);
    (i0, int_xdx_over_y)
}

// ---------------- Curve Selection, Mutual Information, and Full Part B Audit ----------------

pub fn select_20_ordinary_curves() -> Vec<(String, FpCurve)> {
    let mut out = Vec::with_capacity(20);

    // 10 generic prime-order curves y^2 = x^3 + 3 x + b with N < p (p in [257, 2099])
    let mut p = 257u64;
    let mut gen_count = 0usize;
    while gen_count < 10 && p <= 2099 {
        if is_prime(p) {
            for b in 1..p {
                if let Some(c) = FpCurve::try_new(p, 3, b) {
                    if c.j_is_generic() && c.order < p && is_prime(c.order) {
                        gen_count += 1;
                        out.push((format!("generic_{gen_count:02}"), c));
                        break;
                    }
                }
            }
        }
        p += 2;
    }
    assert_eq!(gen_count, 10);

    // 10 special j = 0 prime-order curves y^2 = x^3 + b with N < p (p in [257, 2099], p == 1 mod 3)
    p = 257u64;
    let mut j0_count = 0usize;
    while j0_count < 10 && p <= 2099 {
        if p % 3 == 1 && is_prime(p) {
            for b in 1..p {
                if let Some(c) = FpCurve::try_new(p, 0, b) {
                    if c.order < p && is_prime(c.order) {
                        j0_count += 1;
                        out.push((format!("special_j0_{j0_count:02}"), c));
                        break;
                    }
                }
            }
        }
        p += 2;
    }
    assert_eq!(j0_count, 10);
    out
}

pub fn select_smart_anomalous_control() -> FpCurve {
    let mut p = 257u64;
    loop {
        if is_prime(p) {
            for a in 1..p {
                for b in 1..p {
                    if let Some(c) = FpCurve::try_new(p, a, b) {
                        if c.order == p {
                            return c;
                        }
                    }
                }
            }
        }
        p += 2;
    }
}

/// Empirical `8 x 8` equi-width quantized mutual information `I(X; Y)` in bits.
pub fn quantized_mi_bits(ks: &[u64], k_max: u64, vals: &[u64], v_max: u64) -> f64 {
    assert_eq!(ks.len(), vals.len());
    let n = ks.len();
    let mut joint = [[0usize; 8]; 8];
    let mut rx = [0usize; 8];
    let mut cy = [0usize; 8];
    for (&k, &v) in ks.iter().zip(vals.iter()) {
        let bx = (((k as u128) * 8) / ((k_max as u128) + 1)).min(7) as usize;
        let by = (((v as u128) * 8) / ((v_max as u128) + 1)).min(7) as usize;
        joint[bx][by] += 1;
        rx[bx] += 1;
        cy[by] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0;
    for bx in 0..8 {
        if rx[bx] == 0 {
            continue;
        }
        for by in 0..8 {
            let c = joint[bx][by];
            if c > 0 {
                let pxy = (c as f64) / nf;
                let px = (rx[bx] as f64) / nf;
                let py = (cy[by] as f64) / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    mi.max(0.0)
}

#[derive(Clone, Debug)]
pub struct CurveAuditB {
    pub id: String,
    pub family: &'static str,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub hasse_ap_ok: bool,
    pub kedlaya_trace_det_ok: bool,
    pub torsion_lifts_checked: usize,
    pub canonical_height_zero_count: usize,
    pub quad_scaling_pairs_ok: usize,
    pub ward_eds_discrepancy_pairs_ok: usize,
    pub coleman_enat_matches: usize,
    pub coleman_enat_tested: usize,
    pub cartier_enat_exact_matches: usize,
    pub deg_lambda_noncanon_fp: usize,
    pub deg_ward_eds_fp: usize,
    pub deg_cnat_fp: usize,
    pub deg_cartier_delta_fp: usize,
    pub mi_cartier_bits: f64,
    pub mi_perm_null_p99_bits: f64,
}

#[derive(Clone, Debug)]
pub struct SmartAnomalousAudit {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub deg_cartier_delta_fp: usize,
    pub deg_smart_log_fp: usize,
    pub dlp_recovered: usize,
    pub dlp_total: usize,
}

#[derive(Clone, Debug)]
pub struct PartBSummary {
    pub curves: Vec<CurveAuditB>,
    pub smart_control: SmartAnomalousAudit,
    pub total_points_evaluated: usize,
    pub total_canonical_height_zero: usize,
    pub total_quad_pairs_ok: usize,
    pub total_quad_pairs_tested: usize,
    pub total_ward_pairs_ok: usize,
    pub total_coleman_matches: usize,
    pub total_coleman_tested: usize,
    pub total_cartier_cnat_matches: usize,
    pub min_deg_ratio_over_n: f64,
    pub min_deg_margin_from_nm3: isize,
    pub falsifier_part_b_fired: bool,
}

pub fn run_part_b_experiment() -> PartBSummary {
    let panel = select_20_ordinary_curves();
    let mut curve_rows = Vec::with_capacity(panel.len());

    let mut total_pts = 0usize;
    let mut total_h_zero = 0usize;
    let mut total_q_ok = 0usize;
    let mut total_q_tot = 0usize;
    let mut total_w_ok = 0usize;
    let mut total_col_ok = 0usize;
    let mut total_col_tot = 0usize;
    let mut total_cart_match = 0usize;
    let mut min_deg_ratio = 1.0f64;
    let mut min_margin_nm3 = isize::MAX;
    let mut falsifier_fired = false;

    for (id, curve) in &panel {
        let p = curve.p;
        let n = curve.order;
        let padic = PadicCurve8::from_fp_curve(curve);
        let p4 = (p as u128).pow(4);

        // Hasse invariant & Cartier precomputation
        let (hasse_mod_p, f_half) = precompute_curve_f_half(curve);
        let expected_ap_mod_p = (p + 1 - n).rem_euclid(p);
        let hasse_ok = hasse_mod_p == expected_ap_mod_p;
        assert!(hasse_ok, "Hasse invariant mismatch on {id}");

        // Independent Kedlaya-Monsky-Washnitzer Frobenius matrix & coboundary
        let ked = build_kedlaya_frobenius(curve);
        let tr_f = add_mod_u128(ked.fmap[0][0].to_u128_low(), ked.fmap[1][1].to_u128_low(), p4);
        let det_f = sub_mod_u128(
            mul_mod_u128(ked.fmap[0][0].to_u128_low(), ked.fmap[1][1].to_u128_low(), p4),
            mul_mod_u128(ked.fmap[0][1].to_u128_low(), ked.fmap[1][0].to_u128_low(), p4),
            p4,
        );
        let expected_tr = ((p as i128) + 1 - (n as i128)).rem_euclid(p4 as i128) as u128;
        let ked_ok = tr_f == expected_tr && det_f == (p as u128);
        assert!(
            ked_ok,
            "Kedlaya Frobenius trace/det mismatch on {id}: tr={tr_f} (exp {expected_tr}), det={det_f}"
        );

        let g_aff = AffinePoint::Pt(curve.gen.0, curve.gen.1);
        let n_pts = (n - 1) as usize;
        let mut ks_fp = Vec::with_capacity(n_pts);
        let mut tilde_pts = Vec::with_capacity(n_pts);
        let mut min_lifts = Vec::with_capacity(n_pts);
        let mut cnat_fp = Vec::with_capacity(n_pts);
        let mut cnat_p8 = Vec::with_capacity(n_pts);
        let mut cartier_fp = Vec::with_capacity(n_pts);
        let mut lambda_noncanon_fp = Vec::with_capacity(n_pts);
        let mut ward_eds_fp = Vec::with_capacity(n_pts);
        let mut ward_eds_p8 = Vec::with_capacity(n_pts);

        let mut cur_pt = AffinePoint::Infinity;
        let mut h_zero_cnt = 0usize;
        let mut cart_match_cnt = 0usize;

        for k in 1..n {
            cur_pt = curve.add(cur_pt, g_aff);
            let AffinePoint::Pt(xk, yk) = cur_pt else {
                panic!("unexpected infinity at k={k} < N={n}");
            };
            // Coordinate-only evaluations: every call below takes ONLY (xk, yk), ZERO access to k!
            let (tilde_q, q0) = padic.canonical_torsion_lift((xk, yk));
            let h_tilde = padic.quadratic_padic_height(tilde_q);
            if h_tilde.is_multiple_of(padic.p5) {
                h_zero_cnt += 1;
            }
            let h_q0 = padic.quadratic_padic_height(q0);
            // h_q0 is in p^2 (Z / p^8 Z), extract leading F_p digit (h_q0 / p^2) mod p
            let p_u128 = p as u128;
            let h_q0_digit = ((h_q0 / (p_u128 * p_u128)) % p_u128) as u64;

            let (lam_eds, _) = padic.ward_eds_quasi_height(tilde_q);
            let eds_digit = ((lam_eds / p_u128) % p_u128) as u64;

            let c_nat = padic.enat_cocycle_coord(tilde_q);
            let c_nat_mod_p = (c_nat % p_u128) as u64;

            let delta = cartier_defect_fast(curve, &f_half, (xk, yk));
            if k <= 3 {
                // Full degree-5(p-1)/2 polynomial Cartier cross-check
                let delta_direct = cartier_defect_direct_poly(curve, &f_half, (xk, yk));
                assert_eq!(delta, delta_direct, "Cartier fast vs direct poly mismatch");
            }
            // Test exact 0b50ea identity: delta(P) == -N * c_nat(P) (mod p)
            let neg_n_cnat = neg_mod(mul_mod(n % p, c_nat_mod_p, p), p);
            if delta == neg_n_cnat {
                cart_match_cnt += 1;
            }

            ks_fp.push(k);
            tilde_pts.push(tilde_q);
            min_lifts.push(q0);
            cnat_p8.push(c_nat);
            cnat_fp.push(c_nat_mod_p);
            cartier_fp.push(delta);
            lambda_noncanon_fp.push(h_q0_digit);
            ward_eds_fp.push(eds_digit);
            ward_eds_p8.push(lam_eds);
        }

        // Test 32 seeded (P, k_mult) quadratic scaling & Ward EDS discrepancy pairs
        let mut q_rng = SplitMix64::from_key("part_b_quad_pairs", id, 0, 0);
        let mut q_ok = 0usize;
        let mut w_ok = 0usize;
        for _ in 0..32 {
            let base_idx = q_rng.next_usize(n_pts);
            let k_mult = (q_rng.next_usize(n_pts - 1) + 2) as u64; // 2..=N-1
            let prod_k = mul_mod((base_idx as u64) + 1, k_mult, n);
            assert_ne!(prod_k, 0);
            let target_idx = (prod_k - 1) as usize;

            // 1. Exact quadratic scaling on non-canonical lift p0 -> [k_mult] p0:
            // Lambda([k_mult] P_0) == k_mult^2 * Lambda(P_0) (mod p^5)
            let p0 = min_lifts[base_idx];
            let kp0 = padic.scalar_mul(k_mult as u128, p0);
            let lhs_q = padic.quadratic_padic_height(kp0) % padic.p5;
            let k2 = ((k_mult as u128) * (k_mult as u128)) % padic.p5;
            let rhs_q = mul_mod_u128(k2, padic.quadratic_padic_height(p0), padic.p8) % padic.p5;
            if lhs_q == rhs_q {
                q_ok += 1;
            }

            // 2. Exact Ward EDS quasi-quadratic discrepancy on canonical torsion lifts:
            // lambda_EDS([k_mult] tilde(P)) - k_mult^2 * lambda_EDS(tilde(P)) == log_p(psi_{k_mult}(tilde(P))) (mod p^5)
            let tilde_base = tilde_pts[base_idx];
            let psi_base = padic.division_polys(tilde_base, k_mult as usize);
            let log_psi_k = padic.padic_log_unit(psi_base[k_mult as usize]);
            let lhs_w = sub_mod_u128(
                ward_eds_p8[target_idx],
                mul_mod_u128(
                    (k_mult as u128) * (k_mult as u128),
                    ward_eds_p8[base_idx],
                    padic.p8,
                ),
                padic.p8,
            ) % padic.p5;
            if lhs_w == (log_psi_k % padic.p5) {
                w_ok += 1;
            }
        }

        // Test Kedlaya-Coleman formal integral int_O^{tilde(P)} (x dx / y) == -2 c_nat(tilde(P)) (mod p^4)
        // across 16 evenly spaced + seeded torsion points per curve (320 independent Coleman integrals)
        let col_sample_cnt = 16usize.min(n_pts);
        let mut col_ok = 0usize;
        for s in 0..col_sample_cnt {
            let idx = (s * n_pts) / col_sample_cnt;
            let (int_w0, int_xdx_y) = kedlaya_coleman_integral_mod_p4(&padic, &ked, tilde_pts[idx]);
            let expected_xdx_y = neg_mod_u128(mul_mod_u128(2, cnat_p8[idx] % p4, p4), p4);
            if int_w0 == 0 && int_xdx_y == expected_xdx_y {
                col_ok += 1;
            }
        }

        // Exact univariate Lagrange interpolation degrees over F_p[T] across ALL k in 1..N-1
        let deg_lam = exact_lagrange_degree_fp(&ks_fp, &lambda_noncanon_fp, p);
        let deg_eds = exact_lagrange_degree_fp(&ks_fp, &ward_eds_fp, p);
        let deg_cnat = exact_lagrange_degree_fp(&ks_fp, &cnat_fp, p);
        let deg_cart = exact_lagrange_degree_fp(&ks_fp, &cartier_fp, p);

        // Permutation-null 99th-percentile mutual information envelope (64 permutations)
        let mi_obs = quantized_mi_bits(&ks_fp, n, &cartier_fp, p);
        let mut perm_rng = SplitMix64::from_key("part_b_perm_null", id, 0, 0);
        let mut perm_ks = ks_fp.clone();
        let mut null_mis = Vec::with_capacity(64);
        for _ in 0..64 {
            perm_rng.shuffle(&mut perm_ks);
            null_mis.push(quantized_mi_bits(&perm_ks, n, &cartier_fp, p));
        }
        null_mis.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let mi_p99 = null_mis[63]; // max of 64 permutations (~98.5-99th percentile envelope)

        for &d in &[deg_eds, deg_cnat, deg_cart] {
            let ratio = (d as f64) / (n as f64);
            if ratio < min_deg_ratio {
                min_deg_ratio = ratio;
            }
            let margin = (d as isize) - ((n as isize) - 3);
            if margin < min_margin_nm3 {
                min_margin_nm3 = margin;
            }
            if (d as u64) < n / 2 {
                falsifier_fired = true;
            }
        }
        if mi_obs > mi_p99 + 0.05 {
            falsifier_fired = true;
        }

        total_pts += n_pts;
        total_h_zero += h_zero_cnt;
        total_q_ok += q_ok;
        total_q_tot += 32;
        total_w_ok += w_ok;
        total_col_ok += col_ok;
        total_col_tot += col_sample_cnt;
        total_cart_match += cart_match_cnt;

        let fam = if curve.a == 0 { "special_j0" } else { "generic" };
        curve_rows.push(CurveAuditB {
            id: id.clone(),
            family: fam,
            p,
            a: curve.a,
            b: curve.b,
            order: n,
            hasse_ap_ok: hasse_ok,
            kedlaya_trace_det_ok: ked_ok,
            torsion_lifts_checked: n_pts,
            canonical_height_zero_count: h_zero_cnt,
            quad_scaling_pairs_ok: q_ok,
            ward_eds_discrepancy_pairs_ok: w_ok,
            coleman_enat_matches: col_ok,
            coleman_enat_tested: col_sample_cnt,
            cartier_enat_exact_matches: cart_match_cnt,
            deg_lambda_noncanon_fp: deg_lam,
            deg_ward_eds_fp: deg_eds,
            deg_cnat_fp: deg_cnat,
            deg_cartier_delta_fp: deg_cart,
            mi_cartier_bits: mi_obs,
            mi_perm_null_p99_bits: mi_p99,
        });
    }

    // Smart Anomalous Positive Control (N = p): verify deg = 1 and 100% linear DLP recovery!
    let anom = select_smart_anomalous_control();
    let p_a = anom.p;
    let padic_a = PadicCurve8::from_fp_curve(&anom);
    let (hasse_a, f_half_a) = precompute_curve_f_half(&anom);
    assert_eq!(hasse_a, 1, "Anomalous curve must have Hasse invariant A_p == 1 mod p");

    let g_anom = AffinePoint::Pt(anom.gen.0, anom.gen.1);
    let g_lift = padic_a.lift_min_int(anom.gen);
    let pg_lift = padic_a.scalar_mul(p_a as u128, g_lift);
    let smart_log_g = ((padic_a.formal_group_log(pg_lift) / (p_a as u128)) % (p_a as u128)) as u64;
    assert_ne!(smart_log_g, 0, "Anomalous curve must be non-p-canonical lift");
    let delta_g = cartier_defect_fast(&anom, &f_half_a, anom.gen);
    assert_ne!(delta_g, 0, "Cartier defect on anomalous generator must be non-zero");

    let inv_delta_g = inv_mod(delta_g, p_a);
    let inv_smart_g = inv_mod(smart_log_g, p_a);

    let mut ks_a = Vec::with_capacity((p_a - 1) as usize);
    let mut deltas_a = Vec::with_capacity((p_a - 1) as usize);
    let mut smarts_a = Vec::with_capacity((p_a - 1) as usize);
    let mut cur_a = AffinePoint::Infinity;
    let mut dlp_ok = 0usize;

    for k in 1..p_a {
        cur_a = anom.add(cur_a, g_anom);
        let AffinePoint::Pt(xk, yk) = cur_a else {
            panic!("unexpected infinity on anomalous curve");
        };
        let dk = cartier_defect_fast(&anom, &f_half_a, (xk, yk));
        let q_lift = padic_a.lift_min_int((xk, yk));
        let pq_lift = padic_a.scalar_mul(p_a as u128, q_lift);
        let sk = ((padic_a.formal_group_log(pq_lift) / (p_a as u128)) % (p_a as u128)) as u64;

        let rec_cartier = mul_mod(dk, inv_delta_g, p_a);
        let rec_smart = mul_mod(sk, inv_smart_g, p_a);
        if rec_cartier == k && rec_smart == k {
            dlp_ok += 1;
        }
        ks_a.push(k);
        deltas_a.push(dk);
        smarts_a.push(sk);
    }

    let deg_anom_cartier = exact_lagrange_degree_fp(&ks_a, &deltas_a, p_a);
    let deg_anom_smart = exact_lagrange_degree_fp(&ks_a, &smarts_a, p_a);

    let smart_control = SmartAnomalousAudit {
        p: p_a,
        a: anom.a,
        b: anom.b,
        order: anom.order,
        deg_cartier_delta_fp: deg_anom_cartier,
        deg_smart_log_fp: deg_anom_smart,
        dlp_recovered: dlp_ok,
        dlp_total: (p_a - 1) as usize,
    };

    PartBSummary {
        curves: curve_rows,
        smart_control,
        total_points_evaluated: total_pts,
        total_canonical_height_zero: total_h_zero,
        total_quad_pairs_ok: total_q_ok,
        total_quad_pairs_tested: total_q_tot,
        total_ward_pairs_ok: total_w_ok,
        total_coleman_matches: total_col_ok,
        total_coleman_tested: total_col_tot,
        total_cartier_cnat_matches: total_cart_match,
        min_deg_ratio_over_n: min_deg_ratio,
        min_deg_margin_from_nm3: min_margin_nm3,
        falsifier_part_b_fired: falsifier_fired,
    }
}
