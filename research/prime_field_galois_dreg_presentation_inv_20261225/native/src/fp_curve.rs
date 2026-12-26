//! Prime-field short Weierstrass curves E_{a,b} / F_p : y^2 = x^3 + a x + b,
//! certified odd-degree (ell in {3, 5}) prime-field Velu isogenies,
//! exact S_3 monomial support counter (9 at j=0, 10 at j=1728, 13 generic),
//! exact resultant S_4(x_1, x_2, x_3, x_R) + M_B(x_i) polynomial builder,
//! and exhaustive O(|B|^3) group-law solution enumerator.

use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum FpPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Debug)]
pub struct FpVeluEdge {
    pub source: FpCurve,
    pub target: FpCurve,
    pub ell: u64,
    pub order: usize,
    pub kernel: Vec<FpPoint>,
    pub half_kernel: Vec<(u64, u64)>,
    pub certified: bool,
    pub hom_checks: usize,
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "mod_inv of zero mod {p}");
    mod_pow(a, p - 2, p)
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    // Tonelli-Shanks (bounded)
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    for cand in 2..p {
        if mod_pow(cand, (p - 1) / 2, p) == p - 1 {
            z = cand;
            break;
        }
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    for _ in 0..64 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while i < m && tmp != 1 {
            tmp = mod_mul(tmp, tmp, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    None
}

impl FpCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        let a = a % p;
        let b = b % p;
        let disc = mod_add(
            mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
            mod_mul(27, mod_mul(b, b, p), p),
            p,
        );
        assert!(disc != 0, "singular curve ({a}, {b}) mod {p}");
        Self { p, a, b }
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mod_mul(self.a, mod_mul(self.a, self.a, p), p);
        let num = mod_mul(1728 % p, mod_mul(4, a3, p), p);
        let den = mod_add(
            mod_mul(4, a3, p),
            mod_mul(27, mod_mul(self.b, self.b, p), p),
            p,
        );
        mod_mul(num, mod_inv(den, p), p)
    }

    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        let p = self.p;
        match pt {
            FpPoint::Inf => true,
            FpPoint::Aff(x, y) => {
                let lhs = mod_mul(y, y, p);
                let x3 = mod_mul(x, mod_mul(x, x, p), p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Aff(x, y) => FpPoint::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        let p = self.p;
        match (p1, p2) {
            (FpPoint::Inf, q) | (q, FpPoint::Inf) => q,
            (FpPoint::Aff(x1, y1), FpPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return FpPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_mul(2, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p), p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    FpPoint::Aff(x3, y3)
                } else {
                    let lam = mod_mul(mod_sub(y2, y1, p), mod_inv(mod_sub(x2, x1, p), p), p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    FpPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: FpPoint) -> FpPoint {
        let mut acc = FpPoint::Inf;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: u64) -> Option<(u64, u64)> {
        let p = self.p;
        let x3 = mod_mul(x, mod_mul(x, x, p), p);
        let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, p), p), self.b, p);
        let y = mod_sqrt(rhs, p)?;
        let y2 = if y == 0 { 0 } else { p - y };
        Some((y, y2))
    }

    pub fn all_affine_points(&self) -> Vec<FpPoint> {
        let mut pts = Vec::with_capacity((self.p as usize) + 64);
        for x in 0..self.p {
            if let Some((y1, y2)) = self.lift_x(x) {
                pts.push(FpPoint::Aff(x, y1));
                if y2 != y1 {
                    pts.push(FpPoint::Aff(x, y2));
                }
            }
        }
        pts
    }

    /// Exact monomial count of S_3(x_1, x_2, x_3) on y^2 = x^3 + a x + b over F_p (p > 3).
    pub fn s3_monomial_count(&self) -> usize {
        let p = self.p;
        let coeffs = [
            1u64,
            1,
            1,
            p - 2,
            p - 2,
            p - 2,
            mod_mul(p - 2, self.a, p),
            mod_mul(p - 2, self.a, p),
            mod_mul(p - 2, self.a, p),
            mod_mul(p - 4, self.b, p),
            mod_mul(p - 4, self.b, p),
            mod_mul(p - 4, self.b, p),
            mod_mul(self.a, self.a, p),
        ];
        coeffs.iter().filter(|&&c| c % p != 0).count()
    }

    /// Exact exhaustive group-law solution set in B^3 for m = 3:
    /// all (x_1, x_2, x_3) in B^3 such that exists s_1, s_2, s_3 in {+-1} with s_1 P_1 + s_2 P_2 + s_3 P_3 = R.
    /// Assumes x_R not in B so trivial P_1 + (-P_1) + P_3 = R never occurs.
    pub fn exhaustive_m3_solutions(&self, fb_xs: &[u64], x_r: u64) -> BTreeSet<[u64; 3]> {
        let Some((ry1, ry2)) = self.lift_x(x_r) else {
            return BTreeSet::new();
        };
        let r1 = FpPoint::Aff(x_r, ry1);
        let r2 = FpPoint::Aff(x_r, ry2);
        let mut pts_for_x: Vec<(u64, Vec<FpPoint>)> = Vec::with_capacity(fb_xs.len());
        for &x in fb_xs {
            let mut v = Vec::new();
            if let Some((y1, y2)) = self.lift_x(x) {
                v.push(FpPoint::Aff(x, y1));
                if y2 != y1 {
                    v.push(FpPoint::Aff(x, y2));
                }
            }
            pts_for_x.push((x, v));
        }

        let mut sols = BTreeSet::new();
        for &(x1, ref ps1) in &pts_for_x {
            for &(x2, ref ps2) in &pts_for_x {
                for &(x3, ref ps3) in &pts_for_x {
                    'triple: for &p1 in ps1 {
                        for &p2 in ps2 {
                            let s12 = self.add(p1, p2);
                            for &p3 in ps3 {
                                let s123 = self.add(s12, p3);
                                if s123 == r1 || s123 == r2 {
                                    sols.insert([x1, x2, x3]);
                                    break 'triple;
                                }
                            }
                        }
                    }
                }
            }
        }
        sols
    }
}

impl FpVeluEdge {
    pub fn build_certified(source: FpCurve, ell: u64) -> Option<Self> {
        assert!(ell == 3 || ell == 5);
        let p = source.p;
        let pts = source.all_affine_points();
        let order = pts.len() + 1;
        if !order.is_multiple_of(ell as usize) {
            return None;
        }
        let cofactor = (order / (ell as usize)) as u64;
        let mut gen = FpPoint::Inf;
        for &pt in &pts {
            let q = source.scalar_mul(cofactor, pt);
            if q != FpPoint::Inf {
                assert_eq!(source.scalar_mul(ell, q), FpPoint::Inf);
                gen = q;
                break;
            }
        }
        if gen == FpPoint::Inf {
            return None;
        }
        let mut kernel = Vec::with_capacity((ell - 1) as usize);
        let mut half_kernel = Vec::with_capacity(((ell - 1) / 2) as usize);
        let mut seen_x = BTreeSet::new();
        for k in 1..ell {
            let q = source.scalar_mul(k, gen);
            kernel.push(q);
            if let FpPoint::Aff(xq, yq) = q {
                if seen_x.insert(xq) {
                    half_kernel.push((xq, yq));
                }
            }
        }
        let mut v = 0u64;
        let mut w = 0u64;
        for &(xq, yq) in &half_kernel {
            let gx = mod_add(mod_mul(3, mod_mul(xq, xq, p), p), source.a, p);
            let gy = mod_sub(0, mod_mul(2, yq, p), p);
            let tq = mod_mul(2, gx, p);
            let uq = mod_mul(gy, gy, p);
            v = mod_add(v, tq, p);
            w = mod_add(w, mod_add(uq, mod_mul(xq, tq, p), p), p);
        }
        let ap = mod_sub(source.a, mod_mul(5, v, p), p);
        let bp = mod_sub(source.b, mod_mul(7, w, p), p);
        let target = FpCurve::new(p, ap, bp);
        if target.all_affine_points().len() + 1 != order {
            return None;
        }

        let mut edge = Self {
            source,
            target,
            ell,
            order,
            kernel,
            half_kernel,
            certified: false,
            hom_checks: 0,
        };

        // Certify kernel maps to Inf and homomorphism holds on sampled points
        for &kp in &edge.kernel {
            if edge.eval(kp) != FpPoint::Inf {
                return None;
            }
        }
        let sample: Vec<FpPoint> = pts
            .iter()
            .copied()
            .filter(|pt| !edge.kernel.contains(pt))
            .step_by((pts.len() / 20).max(1))
            .take(14)
            .collect();
        let mut checks = 0usize;
        for &p1 in &sample {
            let fp1 = edge.eval(p1);
            if !target.is_on_curve(fp1) {
                return None;
            }
            for &p2 in &sample {
                let lhs = edge.eval(source.add(p1, p2));
                let rhs = target.add(fp1, edge.eval(p2));
                if lhs != rhs {
                    return None;
                }
                checks += 1;
            }
        }
        edge.hom_checks = checks;
        edge.certified = true;
        Some(edge)
    }

    pub fn eval(&self, pt: FpPoint) -> FpPoint {
        let p = self.source.p;
        let FpPoint::Aff(px, py) = pt else {
            return FpPoint::Inf;
        };
        if self.kernel.contains(&pt) {
            return FpPoint::Inf;
        }
        // Direct Velu coordinate sum over all T in K\{O}: exact in every characteristic!
        let mut x_acc = px;
        let mut y_acc = py;
        for &t in &self.kernel {
            let FpPoint::Aff(tx, ty) = t else { continue };
            let FpPoint::Aff(ptx, pty) = self.source.add(pt, t) else {
                return FpPoint::Inf;
            };
            x_acc = mod_add(x_acc, mod_sub(ptx, tx, p), p);
            y_acc = mod_add(y_acc, mod_sub(pty, ty, p), p);
        }
        FpPoint::Aff(x_acc, y_acc)
    }
}

/// Trivariate polynomial over F_p in variables (x1, x2, x3): map from `(e1, e2, e3)` -> nonzero coeff.
#[derive(Clone, Debug)]
pub struct TriPolyFp {
    pub p: u64,
    pub terms: BTreeMap<(u8, u8, u8), u64>,
}

impl TriPolyFp {
    pub fn zero(p: u64) -> Self {
        Self {
            p,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(p: u64, c: u64) -> Self {
        let mut terms = BTreeMap::new();
        let cm = c % p;
        if cm != 0 {
            terms.insert((0, 0, 0), cm);
        }
        Self { p, terms }
    }

    pub fn var(p: u64, idx: usize) -> Self {
        let mut terms = BTreeMap::new();
        let key = match idx {
            0 => (1, 0, 0),
            1 => (0, 1, 0),
            2 => (0, 0, 1),
            _ => panic!("var idx {idx}"),
        };
        terms.insert(key, 1);
        Self { p, terms }
    }

    pub fn add(&self, other: &Self) -> Self {
        let p = self.p;
        let mut terms = self.terms.clone();
        for (&k, &v) in &other.terms {
            let cur = terms.get(&k).copied().unwrap_or(0);
            let nv = mod_add(cur, v, p);
            if nv == 0 {
                terms.remove(&k);
            } else {
                terms.insert(k, nv);
            }
        }
        Self { p, terms }
    }

    pub fn sub(&self, other: &Self) -> Self {
        let p = self.p;
        let mut terms = self.terms.clone();
        for (&k, &v) in &other.terms {
            let cur = terms.get(&k).copied().unwrap_or(0);
            let nv = mod_sub(cur, v, p);
            if nv == 0 {
                terms.remove(&k);
            } else {
                terms.insert(k, nv);
            }
        }
        Self { p, terms }
    }

    pub fn mul(&self, other: &Self) -> Self {
        let p = self.p;
        let mut terms: BTreeMap<(u8, u8, u8), u64> = BTreeMap::new();
        for (&(a1, a2, a3), &v1) in &self.terms {
            for (&(b1, b2, b3), &v2) in &other.terms {
                let k = (a1 + b1, a2 + b2, a3 + b3);
                let prod = mod_mul(v1, v2, p);
                let cur = terms.get(&k).copied().unwrap_or(0);
                let nv = mod_add(cur, prod, p);
                if nv == 0 {
                    terms.remove(&k);
                } else {
                    terms.insert(k, nv);
                }
            }
        }
        Self { p, terms }
    }

    pub fn scale(&self, c: u64) -> Self {
        let p = self.p;
        let c = c % p;
        if c == 0 {
            return Self::zero(p);
        }
        let terms = self
            .terms
            .iter()
            .map(|(&k, &v)| (k, mod_mul(v, c, p)))
            .collect();
        Self { p, terms }
    }

    pub fn eval(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let mut acc = 0u64;
        for (&(e1, e2, e3), &c) in &self.terms {
            let mut term = c;
            if e1 > 0 {
                term = mod_mul(term, mod_pow(x1, e1 as u64, p), p);
            }
            if e2 > 0 {
                term = mod_mul(term, mod_pow(x2, e2 as u64, p), p);
            }
            if e3 > 0 {
                term = mod_mul(term, mod_pow(x3, e3 as u64, p), p);
            }
            acc = mod_add(acc, term, p);
        }
        acc
    }

    pub fn format_msolve(&self) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for (&(e1, e2, e3), &c) in &self.terms {
            let mut facs = Vec::new();
            if e1 == 1 {
                facs.push("x1".to_string());
            } else if e1 > 1 {
                facs.push(format!("x1^{e1}"));
            }
            if e2 == 1 {
                facs.push("x2".to_string());
            } else if e2 > 1 {
                facs.push(format!("x2^{e2}"));
            }
            if e3 == 1 {
                facs.push("x3".to_string());
            } else if e3 > 1 {
                facs.push(format!("x3^{e3}"));
            }
            if facs.is_empty() {
                parts.push(c.to_string());
            } else {
                parts.push(format!("{c}*{}", facs.join("*")));
            }
        }
        parts.join(" + ")
    }
}

fn s3_quad_coeffs(curve: FpCurve, u: &TriPolyFp, v: &TriPolyFp) -> (TriPolyFp, TriPolyFp, TriPolyFp) {
    let p = curve.p;
    let umv = u.sub(v);
    let a_c = umv.mul(&umv);
    let upv = u.add(v);
    let uv = u.mul(v);
    let c_a = TriPolyFp::constant(p, curve.a);
    let c_2b = TriPolyFp::constant(p, mod_mul(2, curve.b, p));
    let b_inner = upv.mul(&uv.add(&c_a)).add(&c_2b);
    let b_c = b_inner.scale(p - 2);
    let uv_ma = uv.sub(&c_a);
    let c_c = uv_ma.mul(&uv_ma).sub(&upv.scale(mod_mul(4, curve.b, p)));
    (a_c, b_c, c_c)
}

/// Exact resultant S_4(x_1, x_2, x_3, x_R) = Res_u(S_3(x_1, x_2, u), S_3(x_3, x_R, u)) over F_p.
pub fn build_prime_s4(curve: FpCurve, x_r: u64) -> TriPolyFp {
    let p = curve.p;
    let x1 = TriPolyFp::var(p, 0);
    let x2 = TriPolyFp::var(p, 1);
    let x3 = TriPolyFp::var(p, 2);
    let xr = TriPolyFp::constant(p, x_r);
    let (a1, b1, c1) = s3_quad_coeffs(curve, &x1, &x2);
    let (a2, b2, c2) = s3_quad_coeffs(curve, &x3, &xr);
    let t1 = a1.mul(&c2).sub(&a2.mul(&c1));
    let t2 = a1.mul(&b2).sub(&a2.mul(&b1));
    let t3 = b1.mul(&c2).sub(&b2.mul(&c1));
    t1.mul(&t1).sub(&t2.mul(&t3))
}

/// Univariate factor-base vanishing polynomial M_B(x_idx) = prod_{beta in B} (x_idx - beta) over F_p.
pub fn build_prime_mb(p: u64, var_idx: usize, fb_xs: &[u64]) -> TriPolyFp {
    let x = TriPolyFp::var(p, var_idx);
    let mut acc = TriPolyFp::constant(p, 1);
    for &beta in fb_xs {
        let lin = x.sub(&TriPolyFp::constant(p, beta));
        acc = acc.mul(&lin);
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prime_special_j_support_and_velu_certified() {
        for (p, ga, gb) in [(307u64, 1, 15), (1009, 1, 6), (4099, 1, 13)] {
            let e_j0 = FpCurve::new(p, 0, 1);
            let e_j1728 = FpCurve::new(p, 1, 0);
            let e_gen = FpCurve::new(p, ga, gb);
            assert_eq!(e_j0.j_invariant(), 0);
            assert_eq!(e_j1728.j_invariant(), 1728 % p);
            assert_eq!(e_j0.s3_monomial_count(), 9);
            assert_eq!(e_j1728.s3_monomial_count(), 10);
            assert_eq!(e_gen.s3_monomial_count(), 13);

            let v3 = FpVeluEdge::build_certified(e_gen, 3).expect("ell=3 velu");
            let v5 = FpVeluEdge::build_certified(e_gen, 5).expect("ell=5 velu");
            assert!(v3.certified && v5.certified);
            assert_eq!(v3.target.s3_monomial_count(), 13);
            assert_eq!(v5.target.s3_monomial_count(), 13);
        }
    }
}
