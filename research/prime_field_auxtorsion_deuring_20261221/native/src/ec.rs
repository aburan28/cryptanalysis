//! Short Weierstrass & Montgomery curves over `F_p`, exact Hasse-Mestre BSGS point
//! counting, quotient-ring projective `x`-only `[B]`-ladders, and matched negation-map Pollard rho.

use std::collections::HashMap;

use crate::fp::{
    fp_add, fp_inv, fp_legendre, fp_mul, fp_neg, fp_sq, fp_sqrt, fp_sub, OpCounts, SplitMix64,
};
use crate::poly::{
    poly_add, poly_rem, poly_scale, poly_sub, poly_trim, qring_mul, qring_mul_x, qring_sq, Poly,
};

pub type Point = Option<(u64, u64)>;

#[derive(Debug, Clone, Copy)]
pub struct WeierstrassCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl WeierstrassCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let mut ops = OpCounts::default();
        let a = a % p;
        let b = b % p;
        let a3 = fp_mul(fp_sq(a, p, &mut ops), a, p, &mut ops);
        let b2 = fp_sq(b, p, &mut ops);
        let disc = fp_add(
            fp_mul(4 % p, a3, p, &mut ops),
            fp_mul(27 % p, b2, p, &mut ops),
            p,
            &mut ops,
        );
        if disc == 0 {
            None
        } else {
            Some(Self { p, a, b })
        }
    }

    pub fn j_invariant(&self) -> u64 {
        let mut ops = OpCounts::default();
        let p = self.p;
        let a3 = fp_mul(fp_sq(self.a, p, &mut ops), self.a, p, &mut ops);
        let b2 = fp_sq(self.b, p, &mut ops);
        let four_a3 = fp_mul(4 % p, a3, p, &mut ops);
        let denom = fp_add(four_a3, fp_mul(27 % p, b2, p, &mut ops), p, &mut ops);
        let num = fp_mul(1728 % p, four_a3, p, &mut ops);
        fp_mul(num, fp_inv(denom, p, &mut ops), p, &mut ops)
    }

    pub fn rhs(&self, x: u64, ops: &mut OpCounts) -> u64 {
        let x2 = fp_sq(x, self.p, ops);
        let x3 = fp_mul(x2, x, self.p, ops);
        let ax = fp_mul(self.a, x, self.p, ops);
        fp_add(fp_add(x3, ax, self.p, ops), self.b, self.p, ops)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        let Some((x, y)) = pt else {
            return true;
        };
        let mut ops = OpCounts::default();
        fp_sq(y, self.p, &mut ops) == self.rhs(x, &mut ops)
    }

    pub fn lift_x(&self, x: u64, ops: &mut OpCounts) -> Option<(u64, u64)> {
        let rhs = self.rhs(x % self.p, ops);
        fp_sqrt(rhs, self.p, ops).map(|y| (x % self.p, y))
    }

    pub fn neg(&self, pt: Point, ops: &mut OpCounts) -> Point {
        pt.map(|(x, y)| (x, fp_neg(y, self.p, ops)))
    }

    pub fn add(&self, p1: Point, p2: Point, group_ops: &mut u64, ops: &mut OpCounts) -> Point {
        let Some((x1, y1)) = p1 else {
            return p2;
        };
        let Some((x2, y2)) = p2 else {
            return p1;
        };
        *group_ops += 1;
        let p = self.p;
        if x1 == x2 {
            if fp_add(y1, y2, p, ops) == 0 {
                return None;
            }
            let x1_sq = fp_sq(x1, p, ops);
            let three_x1_sq = fp_add(fp_add(x1_sq, x1_sq, p, ops), x1_sq, p, ops);
            let num = fp_add(three_x1_sq, self.a, p, ops);
            let den = fp_add(y1, y1, p, ops);
            let lam = fp_mul(num, fp_inv(den, p, ops), p, ops);
            let x3 = fp_sub(fp_sub(fp_sq(lam, p, ops), x1, p, ops), x2, p, ops);
            let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p, ops), p, ops), y1, p, ops);
            Some((x3, y3))
        } else {
            let num = fp_sub(y2, y1, p, ops);
            let den = fp_sub(x2, x1, p, ops);
            let lam = fp_mul(num, fp_inv(den, p, ops), p, ops);
            let x3 = fp_sub(fp_sub(fp_sq(lam, p, ops), x1, p, ops), x2, p, ops);
            let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p, ops), p, ops), y1, p, ops);
            Some((x3, y3))
        }
    }

    pub fn scalar_mul(
        &self,
        mut k: u64,
        mut base: Point,
        group_ops: &mut u64,
        ops: &mut OpCounts,
    ) -> Point {
        let mut acc: Point = None;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, group_ops, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, group_ops, ops);
            }
        }
        acc
    }

    /// Exact `#E(F_p)` via joint Hasse-Mestre BSGS on `E` and its quadratic twist `E^tw`.
    pub fn count_points(&self) -> u64 {
        let p = self.p;
        if p < 512 {
            let mut ops = OpCounts::default();
            let mut cnt = 1u64;
            for x in 0..p {
                let rhs = self.rhs(x, &mut ops);
                let leg = fp_legendre(rhs, p, &mut ops);
                if leg == 0 {
                    cnt += 1;
                } else if leg == 1 {
                    cnt += 2;
                }
            }
            return cnt;
        }
        let mut ops = OpCounts::default();
        let mut gops = 0u64;
        // Find smallest quadratic non-residue `d` to form quadratic twist `y^2 = x^3 + a d^2 x + b d^3`.
        let mut d = 2u64;
        while fp_legendre(d, p, &mut ops) != -1 {
            d += 1;
        }
        let d2 = fp_sq(d, p, &mut ops);
        let d3 = fp_mul(d2, d, p, &mut ops);
        let twist = WeierstrassCurve {
            p,
            a: fp_mul(self.a, d2, p, &mut ops),
            b: fp_mul(self.b, d3, p, &mut ops),
        };

        let mut pts_e = Vec::new();
        let mut pts_tw = Vec::new();
        for x in 1..p {
            if pts_e.len() < 4 {
                if let Some((px, py)) = self.lift_x(x, &mut ops) {
                    if py != 0 {
                        pts_e.push((px, py));
                    }
                }
            }
            if pts_tw.len() < 4 {
                if let Some((qx, qy)) = twist.lift_x(x, &mut ops) {
                    if qy != 0 {
                        pts_tw.push((qx, qy));
                    }
                }
            }
            if pts_e.len() >= 4 && pts_tw.len() >= 4 {
                break;
            }
        }

        let bound = (2.0 * (p as f64).sqrt()).ceil() as i64 + 2;
        let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 2;
        let p0 = Some(pts_e[0]);
        let neg_p0 = self.neg(p0, &mut ops);
        let mut baby: HashMap<Point, Vec<u64>> = HashMap::new();
        let mut cur: Point = None;
        for j in 0..m {
            baby.entry(cur).or_default().push(j);
            cur = self.add(cur, neg_p0, &mut gops, &mut ops);
        }
        let m_p0 = self.scalar_mul(m, p0, &mut gops, &mut ops);
        let lo = (p as i64 + 1 - bound).max(1) as u64;
        let hi = (p as i64 + 1 + bound) as u64;
        let mut giant = self.scalar_mul(lo, p0, &mut gops, &mut ops);

        let mut candidates = Vec::new();
        let steps = (hi - lo) / m + 2;
        for i in 0..steps {
            if let Some(js) = baby.get(&giant) {
                for &j in js {
                    let cand_n = lo + i * m + j;
                    if cand_n >= lo && cand_n <= hi {
                        let cand_tw = 2 * (p + 1) - cand_n;
                        let ok_e = pts_e
                            .iter()
                            .all(|&pt| self.scalar_mul(cand_n, Some(pt), &mut gops, &mut ops).is_none());
                        let ok_tw = ok_e
                            && pts_tw.iter().all(|&qt| {
                                twist
                                    .scalar_mul(cand_tw, Some(qt), &mut gops, &mut ops)
                                    .is_none()
                            });
                        if ok_tw {
                            candidates.push(cand_n);
                        }
                    }
                }
            }
            giant = self.add(giant, m_p0, &mut gops, &mut ops);
        }
        candidates.sort_unstable();
        candidates.dedup();
        if candidates.len() == 1 {
            return candidates[0];
        }
        // Disambiguate rare small-exponent ties (e.g. order difference divisible by 2 or 4)
        // by finding points with larger order on E or E^tw.
        for x in 1..p {
            if let Some(pt) = self.lift_x(x, &mut ops) {
                candidates.retain(|&n| {
                    self.scalar_mul(n, Some(pt), &mut gops, &mut ops).is_none()
                });
            } else if let Some(qt) = twist.lift_x(fp_mul(x, fp_inv(d, p, &mut ops), p, &mut ops), &mut ops) {
                candidates.retain(|&n| {
                    let n_tw = 2 * (p + 1) - n;
                    twist
                        .scalar_mul(n_tw, Some(qt), &mut gops, &mut ops)
                        .is_none()
                });
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        assert_eq!(candidates.len(), 1, "failed to uniquely determine #E(F_p)");
        candidates[0]
    }
}

/// Montgomery curve `E_aux : y^2 = x^3 + A_M x^2 + x` over `F_p` (`B_M = 1`).
#[derive(Debug, Clone, Copy)]
pub struct MontgomeryCurve {
    pub p: u64,
    pub a_m: u64,
    pub a24: u64,
}

impl MontgomeryCurve {
    pub fn new(p: u64, a_m: u64) -> Option<Self> {
        let mut ops = OpCounts::default();
        let a_m = a_m % p;
        let a2 = fp_sq(a_m, p, &mut ops);
        if a2 == 4 % p {
            return None;
        }
        let inv4 = fp_inv(4 % p, p, &mut ops);
        let a24 = fp_mul(fp_add(a_m, 2 % p, p, &mut ops), inv4, p, &mut ops);
        Some(Self { p, a_m, a24 })
    }

    /// Isomorphic short Weierstrass model `Y^2 = X^3 + a_W X + b_W` via `x = X - A_M / 3`.
    pub fn to_weierstrass(&self) -> (WeierstrassCurve, u64) {
        let mut ops = OpCounts::default();
        let p = self.p;
        let inv3 = fp_inv(3 % p, p, &mut ops);
        let inv27 = fp_mul(fp_sq(inv3, p, &mut ops), inv3, p, &mut ops);
        let shift = fp_mul(self.a_m, inv3, p, &mut ops); // X = x + shift
        let am2 = fp_sq(self.a_m, p, &mut ops);
        let a_w = fp_sub(1, fp_mul(am2, inv3, p, &mut ops), p, &mut ops);
        let two_am2 = fp_add(am2, am2, p, &mut ops);
        let b_w = fp_mul(
            fp_mul(self.a_m, fp_sub(two_am2, 9 % p, p, &mut ops), p, &mut ops),
            inv27,
            p,
            &mut ops,
        );
        (
            WeierstrassCurve::new(p, a_w, b_w).expect("nonsingular Montgomery -> Weierstrass"),
            shift,
        )
    }

    /// Scalar `x`-only Montgomery `[k]`-ladder over `F_p` returning `(X_k, Z_k)`.
    pub fn x_mul_fp(&self, x1: u64, k: u64, ops: &mut OpCounts) -> (u64, u64) {
        if k == 0 {
            return (1, 0);
        }
        let p = self.p;
        let mut x0 = 1u64;
        let mut z0 = 0u64;
        let mut x_hi = x1 % p;
        let mut z_hi = 1u64;
        let top = 63 - k.leading_zeros();
        for bit in (0..=top).rev() {
            if ((k >> bit) & 1) == 0 {
                let (xa, za) = self.xdbladd_fp(x0, z0, x_hi, z_hi, x1, ops);
                let (xd, zd) = self.xdbl_fp(x0, z0, ops);
                x0 = xd;
                z0 = zd;
                x_hi = xa;
                z_hi = za;
            } else {
                let (xa, za) = self.xdbladd_fp(x0, z0, x_hi, z_hi, x1, ops);
                let (xd, zd) = self.xdbl_fp(x_hi, z_hi, ops);
                x0 = xa;
                z0 = za;
                x_hi = xd;
                z_hi = zd;
            }
        }
        (x0, z0)
    }

    fn xdbl_fp(&self, x: u64, z: u64, ops: &mut OpCounts) -> (u64, u64) {
        let p = self.p;
        let u = fp_add(x, z, p, ops);
        let v = fp_sub(x, z, p, ops);
        let u2 = fp_sq(u, p, ops);
        let v2 = fp_sq(v, p, ops);
        let diff = fp_sub(u2, v2, p, ops);
        let x2 = fp_mul(u2, v2, p, ops);
        let t = fp_add(v2, fp_mul(self.a24, diff, p, ops), p, ops);
        let z2 = fp_mul(diff, t, p, ops);
        (x2, z2)
    }

    fn xdbladd_fp(
        &self,
        xm: u64,
        zm: u64,
        xn: u64,
        zn: u64,
        x_diff: u64,
        ops: &mut OpCounts,
    ) -> (u64, u64) {
        let p = self.p;
        let a = fp_add(xm, zm, p, ops);
        let b = fp_sub(xm, zm, p, ops);
        let c = fp_add(xn, zn, p, ops);
        let d = fp_sub(xn, zn, p, ops);
        let da = fp_mul(d, a, p, ops);
        let cb = fp_mul(c, b, p, ops);
        let x_sum = fp_sq(fp_add(da, cb, p, ops), p, ops);
        let z_sum = fp_mul(x_diff, fp_sq(fp_sub(da, cb, p, ops), p, ops), p, ops);
        (x_sum, z_sum)
    }

    /// Quotient-ring projective `x`-only Montgomery `[B]`-ladder directly in `R = F_p[X]/(h_monic(X))`
    /// (`4M + 4S = 8` ring multiplications per bit of `B`, without expanding `Z_B(X)`).
    pub fn qring_b_ladder(
        &self,
        b_scalar: u64,
        h_monic: &[u64],
        ops: &mut OpCounts,
    ) -> (Poly, Poly) {
        assert!(b_scalar >= 3 && b_scalar % 2 == 1);
        let p = self.p;
        // Leading bit is 1: after processing the MSB, R0 = P_1 = (X : 1), R1 = P_2 = xDBL(X : 1).
        let x_gen = poly_rem(&[0, 1], h_monic, p, ops);
        let one = vec![1u64];
        let mut x0 = x_gen;
        let mut z0 = one;
        let (mut x1, mut z1) = self.qring_xdbl(&x0, &z0, h_monic, ops);

        let top = 63 - b_scalar.leading_zeros();
        for bit in (0..top).rev() {
            if ((b_scalar >> bit) & 1) == 0 {
                let (xa, za) = self.qring_xadd(&x0, &z0, &x1, &z1, h_monic, ops);
                let (xd, zd) = self.qring_xdbl(&x0, &z0, h_monic, ops);
                x0 = xd;
                z0 = zd;
                x1 = xa;
                z1 = za;
            } else {
                let (xa, za) = self.qring_xadd(&x0, &z0, &x1, &z1, h_monic, ops);
                let (xd, zd) = self.qring_xdbl(&x1, &z1, h_monic, ops);
                x0 = xa;
                z0 = za;
                x1 = xd;
                z1 = zd;
            }
        }
        (x0, z0)
    }

    fn qring_xdbl(
        &self,
        x: &[u64],
        z: &[u64],
        h_monic: &[u64],
        ops: &mut OpCounts,
    ) -> (Poly, Poly) {
        let p = self.p;
        let u = poly_add(x, z, p, ops);
        let v = poly_sub(x, z, p, ops);
        let u2 = qring_sq(&u, h_monic, p, ops);
        let v2 = qring_sq(&v, h_monic, p, ops);
        let diff = poly_sub(&u2, &v2, p, ops);
        let x2 = qring_mul(&u2, &v2, h_monic, p, ops);
        let scaled = poly_scale(&diff, self.a24, p, ops);
        let t = poly_add(&v2, &scaled, p, ops);
        let z2 = qring_mul(&diff, &t, h_monic, p, ops);
        (x2, z2)
    }

    fn qring_xadd(
        &self,
        xm: &[u64],
        zm: &[u64],
        xn: &[u64],
        zn: &[u64],
        h_monic: &[u64],
        ops: &mut OpCounts,
    ) -> (Poly, Poly) {
        let p = self.p;
        let a = poly_add(xm, zm, p, ops);
        let b = poly_sub(xm, zm, p, ops);
        let c = poly_add(xn, zn, p, ops);
        let d = poly_sub(xn, zn, p, ops);
        let da = qring_mul(&d, &a, h_monic, p, ops);
        let cb = qring_mul(&c, &b, h_monic, p, ops);
        let sum = poly_add(&da, &cb, p, ops);
        let sub = poly_sub(&da, &cb, p, ops);
        let x_sum = qring_sq(&sum, h_monic, p, ops);
        let sub2 = qring_sq(&sub, h_monic, p, ops);
        let z_sum = qring_mul_x(&sub2, h_monic, p, ops);
        (x_sum, z_sum)
    }
}

/// Exact Weierstrass division-polynomial `[B]`-ladder in `R = F_p[X]/(h_monic(X))`
/// producing `(phi_B(X) mod h, psi_B(X)^2 mod h)` with zero spurious factor at `X = 0`
/// (used to cross-check the Montgomery `xDBLADD` ladder).
pub fn qring_weierstrass_b_ladder(
    curve: &WeierstrassCurve,
    b_scalar: u64,
    h_monic: &[u64],
    ops: &mut OpCounts,
) -> (Poly, Poly) {
    assert!(b_scalar >= 3 && b_scalar % 2 == 1);
    let p = curve.p;
    let x_gen = poly_rem(&[0, 1], h_monic, p, ops);
    let one = vec![1u64];
    let mut x0 = x_gen.clone();
    let mut z0 = one;
    let (mut x1, mut z1) = qring_wei_xdbl(curve, &x0, &z0, h_monic, ops);

    let top = 63 - b_scalar.leading_zeros();
    for bit in (0..top).rev() {
        if ((b_scalar >> bit) & 1) == 0 {
            let (xa, za) = qring_wei_xadd(curve, &x0, &z0, &x1, &z1, h_monic, ops);
            let (xd, zd) = qring_wei_xdbl(curve, &x0, &z0, h_monic, ops);
            x0 = xd;
            z0 = zd;
            x1 = xa;
            z1 = za;
        } else {
            let (xa, za) = qring_wei_xadd(curve, &x0, &z0, &x1, &z1, h_monic, ops);
            let (xd, zd) = qring_wei_xdbl(curve, &x1, &z1, h_monic, ops);
            x0 = xa;
            z0 = za;
            x1 = xd;
            z1 = zd;
        }
    }
    let _ = x_gen;
    (poly_trim(x0), poly_trim(z0))
}

fn qring_wei_xdbl(
    curve: &WeierstrassCurve,
    xm: &[u64],
    zm: &[u64],
    h_monic: &[u64],
    ops: &mut OpCounts,
) -> (Poly, Poly) {
    let p = curve.p;
    let xx = qring_sq(xm, h_monic, p, ops);
    let zz = qring_sq(zm, h_monic, p, ops);
    let azz = poly_scale(&zz, curve.a, p, ops);
    let t = qring_sq(&poly_sub(&xx, &azz, p, ops), h_monic, p, ops);
    let xz = qring_mul(xm, zm, h_monic, p, ops);
    let xzz3 = qring_mul(&xz, &zz, h_monic, p, ops);
    let eight_b = fp_mul(8 % p, curve.b, p, ops);
    let x2 = poly_sub(&t, &poly_scale(&xzz3, eight_b, p, ops), p, ops);

    let xx_xz = qring_mul(&xx, &xz, h_monic, p, ops);
    let zz2 = qring_sq(&zz, h_monic, p, ops);
    let inner = poly_add(
        &poly_add(&xx_xz, &poly_scale(&xzz3, curve.a, p, ops), p, ops),
        &poly_scale(&zz2, curve.b, p, ops),
        p,
        ops,
    );
    let z2 = poly_scale(&inner, 4 % p, p, ops);
    (x2, z2)
}

fn qring_wei_xadd(
    curve: &WeierstrassCurve,
    xm: &[u64],
    zm: &[u64],
    xn: &[u64],
    zn: &[u64],
    h_monic: &[u64],
    ops: &mut OpCounts,
) -> (Poly, Poly) {
    // n = m + 1, difference P_1 = (X : 1)
    let p = curve.p;
    let a_term = qring_mul(xn, zm, h_monic, p, ops);
    let c_term = qring_mul(xm, zn, h_monic, p, ops);
    let diff = poly_sub(&a_term, &c_term, p, ops);
    let z_sum = qring_sq(&diff, h_monic, p, ops);

    let e_term = qring_mul(xn, xm, h_monic, p, ops);
    let f_term = qring_mul(zn, zm, h_monic, p, ops);
    let ac_plus = poly_add(&a_term, &c_term, p, ops);
    let ef_a = poly_add(&e_term, &poly_scale(&f_term, curve.a, p, ops), p, ops);
    let g_term = qring_mul(&ac_plus, &ef_a, h_monic, p, ops);
    let f2 = qring_sq(&f_term, h_monic, p, ops);
    let two_g = poly_add(&g_term, &g_term, p, ops);
    let four_b = fp_mul(4 % p, curve.b, p, ops);
    let num = poly_add(&two_g, &poly_scale(&f2, four_b, p, ops), p, ops);
    let x_z = qring_mul_x(&z_sum, h_monic, p, ops);
    let x_sum = poly_sub(&num, &x_z, p, ops);
    (x_sum, z_sum)
}

/// Matched same-target negation-map Pollard rho on `<G>` of prime order `r`.
/// Takes `(curve, g, r, q, seed)` with ZERO access to secret scalar `d`; charges
/// every group addition and field op from the first target-dependent step through `[d]G == Q`.
pub fn pollard_rho_negation(
    curve: &WeierstrassCurve,
    g: (u64, u64),
    r: u64,
    q: (u64, u64),
    seed: u64,
) -> (u64, u64, OpCounts) {
    let mut ops = OpCounts::default();
    let mut group_ops = 0u64;
    let mut rng = SplitMix64::new(seed);
    let p = curve.p;

    if q == g {
        return (1, 1, ops);
    }

    let canonical = |pt: Point, u: u64, v: u64, ops: &mut OpCounts| -> (Point, u64, u64) {
        let Some((x, y)) = pt else {
            return (None, u, v);
        };
        if y > p / 2 {
            let ny = fp_neg(y, p, ops);
            let nu = if u == 0 { 0 } else { r - u };
            let nv = if v == 0 { 0 } else { r - v };
            (Some((x, ny)), nu, nv)
        } else {
            (Some((x, y)), u, v)
        }
    };

    const BRANCHES: usize = 32;
    let idx_of_x = |x: u64| -> usize {
        ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 57) as usize) % BRANCHES
    };

    for restart in 0..64u64 {
        let mut table_pts = Vec::with_capacity(BRANCHES);
        let mut table_u = Vec::with_capacity(BRANCHES);
        let mut table_v = Vec::with_capacity(BRANCHES);
        while table_pts.len() < BRANCHES {
            let tu = rng.range(r - 2) + 2;
            let tv = rng.range(r - 2) + 2;
            let ug = curve.scalar_mul(tu, Some(g), &mut group_ops, &mut ops);
            let vq = curve.scalar_mul(tv, Some(q), &mut group_ops, &mut ops);
            let s = curve.add(ug, vq, &mut group_ops, &mut ops);
            if let Some((sx, _)) = s {
                if table_pts.iter().all(|pt: &Point| pt.map(|p0| p0.0) != Some(sx)) {
                    table_pts.push(s);
                    table_u.push(tu);
                    table_v.push(tv);
                }
            }
        }

        let u0 = (rng.range(r - 1) + 1 + restart) % r;
        let v0 = rng.range(r - 1) + 1;
        let start = curve.add(
            curve.scalar_mul(u0, Some(g), &mut group_ops, &mut ops),
            curve.scalar_mul(v0, Some(q), &mut group_ops, &mut ops),
            &mut group_ops,
            &mut ops,
        );
        let (mut t_pt, mut t_u, mut t_v) = canonical(start, u0, v0, &mut ops);
        let (mut h_pt, mut h_u, mut h_v) = (t_pt, t_u, t_v);

        let step = |pt: Point, u: u64, v: u64, curve: &WeierstrassCurve, gops: &mut u64, ops: &mut OpCounts| -> (Point, u64, u64) {
            let idx = match pt {
                Some((x, _)) => idx_of_x(x),
                None => 0,
            };
            let raw = curve.add(pt, table_pts[idx], gops, ops);
            let mut nu = (u + table_u[idx]) % r;
            let mut nv = (v + table_v[idx]) % r;
            // Pure-function 2-cycle elimination (Wiener-Zuccherato / Bernstein-Lange):
            // if `raw` negates AND `idx(raw.x) == idx`, deterministically chain `(idx + 1) % BRANCHES`.
            if let Some((rx, ry)) = raw {
                if ry > p / 2 && idx_of_x(rx) == idx {
                    let (c1, cu, cv) = canonical(raw, nu, nv, ops);
                    let idx2 = (idx + 1) % BRANCHES;
                    let raw2 = curve.add(c1, table_pts[idx2], gops, ops);
                    nu = (cu + table_u[idx2]) % r;
                    nv = (cv + table_v[idx2]) % r;
                    return canonical(raw2, nu, nv, ops);
                }
            }
            canonical(raw, nu, nv, ops)
        };

        let max_iters = 16 * ((r as f64).sqrt() as u64 + 64);
        for _ in 0..max_iters {
            (t_pt, t_u, t_v) = step(t_pt, t_u, t_v, curve, &mut group_ops, &mut ops);
            let (m_pt, m_u, m_v) = step(h_pt, h_u, h_v, curve, &mut group_ops, &mut ops);
            (h_pt, h_u, h_v) = step(m_pt, m_u, m_v, curve, &mut group_ops, &mut ops);
            if t_pt == h_pt {
                // Either t == h or t == -h on E, here canonicalized so y_t == y_h => t_pt == h_pt on E!
                let dv = (r + h_v - t_v) % r;
                if dv != 0 {
                    let du = (r + t_u - h_u) % r;
                    let inv_dv = fp_inv(dv, r, &mut ops);
                    let cand_d = ((du as u128 * inv_dv as u128) % (r as u128)) as u64;
                    if curve.scalar_mul(cand_d, Some(g), &mut group_ops, &mut ops) == Some(q) {
                        return (cand_d, group_ops, ops);
                    }
                    let cand_neg = (r - cand_d) % r;
                    if curve.scalar_mul(cand_neg, Some(g), &mut group_ops, &mut ops) == Some(q) {
                        return (cand_neg, group_ops, ops);
                    }
                }
                break;
            }
        }
    }
    panic!("pollard_rho_negation exceeded restart budget");
}
