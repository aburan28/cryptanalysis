//! Ordinary binary elliptic curves E_{a,b} / GF(2^n) : y^2 + xy = x^3 + a x^2 + b
//! and certified odd-degree (ell in {3, 5}) binary Velu isogenies.

use crate::gf2n::Gf2n;
use std::collections::BTreeSet;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum BinPoint {
    Inf,
    Aff(u32, u32),
}

#[derive(Clone, Copy, Debug)]
pub struct BinCurve {
    pub field: Gf2n,
    pub a: u32, // 0 or 1
    pub b: u32, // nonzero
}

#[derive(Clone, Debug)]
pub struct BinVeluEdge {
    pub source: BinCurve,
    pub target: BinCurve,
    pub ell: u32,
    pub order: usize,
    pub kernel: Vec<BinPoint>,
    pub half_kernel: Vec<(u32, u32)>,
    pub shift_v: u32,
    pub certified: bool,
    pub non_conjugate: bool,
    pub hom_checks: usize,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct VeluEvalCost {
    pub fmul: u64,
    pub finv: u64,
}

impl BinCurve {
    pub fn new(field: Gf2n, a: u32, b: u32) -> Self {
        assert!(a <= 1 && b != 0);
        Self { field, a, b }
    }

    pub fn galois_conjugate(&self) -> Self {
        Self {
            field: self.field,
            a: self.a, // a in {0, 1} => a^2 = a
            b: self.field.sq(self.b),
        }
    }

    pub fn is_on_curve(&self, p: BinPoint) -> bool {
        match p {
            BinPoint::Inf => true,
            BinPoint::Aff(x, y) => {
                let f = self.field;
                let lhs = f.sq(y) ^ f.mul(x, y);
                let x2 = f.sq(x);
                let rhs = f.mul(x2, x) ^ (if self.a != 0 { x2 } else { 0 }) ^ self.b;
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Aff(x, y) => BinPoint::Aff(x, y ^ x),
        }
    }

    pub fn add_counted(&self, p: BinPoint, q: BinPoint, cost: &mut VeluEvalCost) -> BinPoint {
        let f = self.field;
        match (p, q) {
            (BinPoint::Inf, other) | (other, BinPoint::Inf) => other,
            (BinPoint::Aff(x1, y1), BinPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if (y1 ^ y2) == x1 || x1 == 0 {
                        return BinPoint::Inf;
                    }
                    // Double
                    cost.finv += 1;
                    cost.fmul += 3;
                    let lam = x1 ^ f.mul(y1, f.inv(x1));
                    let x3 = f.sq(lam) ^ lam ^ self.a;
                    let y3 = f.sq(x1) ^ f.mul(lam ^ 1, x3);
                    BinPoint::Aff(x3, y3)
                } else {
                    cost.finv += 1;
                    cost.fmul += 3;
                    let lam = f.mul(y1 ^ y2, f.inv(x1 ^ x2));
                    let x3 = f.sq(lam) ^ lam ^ x1 ^ x2 ^ self.a;
                    let y3 = f.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                    BinPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p: BinPoint, q: BinPoint) -> BinPoint {
        let mut dummy = VeluEvalCost::default();
        self.add_counted(p, q, &mut dummy)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: BinPoint) -> BinPoint {
        let mut acc = BinPoint::Inf;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: u32) -> Option<(u32, u32)> {
        let f = self.field;
        if x == 0 {
            let y = f.sqrt(self.b);
            return Some((y, y));
        }
        let invx = f.inv(x);
        let rhs = x ^ self.a ^ f.mul(self.b, f.sq(invx));
        if f.trace(rhs) != 0 {
            return None;
        }
        let z = f.half_trace(rhs);
        let y1 = f.mul(x, z);
        let y2 = y1 ^ x;
        Some((y1, y2))
    }

    /// Fast batch-inversion table of `x^{-2}` for all `x in 1..2^n` using Montgomery's trick
    /// (3*2^n muls + 1 inversion instead of 2^n inversions).
    fn inv_sq_table(f: Gf2n) -> Vec<u32> {
        let sz = f.size() as usize;
        let mut pref = vec![1u32; sz];
        for x in 1..sz {
            pref[x] = f.mul(pref[x - 1], x as u32);
        }
        let mut inv_all = f.inv(pref[sz - 1]);
        let mut inv_sq = vec![0u32; sz];
        for x in (1..sz).rev() {
            let inv_x = f.mul(inv_all, pref[x - 1]);
            inv_sq[x] = f.sq(inv_x);
            inv_all = f.mul(inv_all, x as u32);
        }
        inv_sq
    }

    pub fn all_affine_points(&self) -> Vec<BinPoint> {
        let f = self.field;
        let sz = f.size() as usize;
        let inv_sq = Self::inv_sq_table(f);
        let mut pts = Vec::with_capacity(sz);
        pts.push(BinPoint::Aff(0, f.sqrt(self.b)));
        for (x, &ix2) in inv_sq.iter().enumerate().skip(1) {
            let x32 = x as u32;
            let rhs = x32 ^ self.a ^ f.mul(self.b, ix2);
            if f.trace(rhs) == 0 {
                let z = f.half_trace(rhs);
                let y1 = f.mul(x32, z);
                let y2 = y1 ^ x32;
                pts.push(BinPoint::Aff(x32, y1));
                pts.push(BinPoint::Aff(x32, y2));
            }
        }
        pts
    }

    pub fn order(&self) -> usize {
        let f = self.field;
        let inv_sq = Self::inv_sq_table(f);
        // O + (0, sqrt(b)) = 2 points
        let mut count = 2usize;
        for (x, &ix2) in inv_sq.iter().enumerate().skip(1) {
            let rhs = (x as u32) ^ self.a ^ f.mul(self.b, ix2);
            if f.trace(rhs) == 0 {
                count += 2;
            }
        }
        count
    }

    pub fn s3_eval(&self, x1: u32, x2: u32, x3: u32) -> u32 {
        let f = self.field;
        let x12 = f.mul(x1, x2);
        let x13 = f.mul(x1, x3);
        let x23 = f.mul(x2, x3);
        let e2 = x12 ^ x13 ^ x23;
        f.sq(e2) ^ f.mul(x12, x3) ^ self.b
    }

    /// Collect all affine points whose x-coordinate lies in the F_2-span of `basis`.
    pub fn fb_points(&self, basis: &[u32]) -> Vec<BinPoint> {
        let dim = basis.len();
        assert!(dim <= 12);
        let mut out = Vec::new();
        for mask in 0u32..(1u32 << dim) {
            let mut x = 0u32;
            for (i, &bi) in basis.iter().enumerate() {
                if (mask >> i) & 1 == 1 {
                    x ^= bi;
                }
            }
            if let Some((y1, y2)) = self.lift_x(x) {
                out.push(BinPoint::Aff(x, y1));
                if y2 != y1 {
                    out.push(BinPoint::Aff(x, y2));
                }
            }
        }
        out
    }

    /// Check exhaustively whether `target` decomposes as a sum of `m` points (m in {2, 3})
    /// with x-coordinates in `basis` (returning all sorted x-tuples that lift to +-target).
    pub fn exhaustive_decompositions(
        &self,
        basis: &[u32],
        m: usize,
        target_x: u32,
    ) -> BTreeSet<Vec<u32>> {
        let fb = self.fb_points(basis);
        let Some((ty1, ty2)) = self.lift_x(target_x) else {
            return BTreeSet::new();
        };
        let t1 = BinPoint::Aff(target_x, ty1);
        let t2 = BinPoint::Aff(target_x, ty2);
        let mut sols = BTreeSet::new();
        match m {
            2 => {
                for &p1 in &fb {
                    let BinPoint::Aff(x1, _) = p1 else { continue };
                    for &p2 in &fb {
                        let BinPoint::Aff(x2, _) = p2 else { continue };
                        let s = self.add(p1, p2);
                        if s == t1 || s == t2 {
                            sols.insert(vec![x1, x2]);
                        }
                    }
                }
            }
            3 => {
                // Build map of target - p3 for O(|fb|^2) exact check
                let mut want = BTreeSet::new();
                for &p3 in &fb {
                    let BinPoint::Aff(x3, _) = p3 else { continue };
                    let np3 = self.neg(p3);
                    want.insert((self.add(t1, np3), x3));
                    if t2 != t1 {
                        want.insert((self.add(t2, np3), x3));
                    }
                }
                for &p1 in &fb {
                    let BinPoint::Aff(x1, _) = p1 else { continue };
                    for &p2 in &fb {
                        let BinPoint::Aff(x2, _) = p2 else { continue };
                        let s12 = self.add(p1, p2);
                        // Require internal wire u = x(p1+p2) to be affine (matches chained S_3)
                        if let BinPoint::Aff(_, _) = s12 {
                            // Check every matching p3
                            for &(ref wpt, x3) in want.range((s12, 0)..=(s12, u32::MAX)) {
                                if *wpt == s12 {
                                    sols.insert(vec![x1, x2, x3]);
                                }
                            }
                        }
                    }
                }
            }
            _ => panic!("unsupported m={m}"),
        }
        sols
    }
}

impl BinVeluEdge {
    /// Construct and certify an odd-degree (ell in {3, 5}) Velu isogeny on an ordinary binary curve.
    pub fn build_certified(source: BinCurve, ell: u32) -> Option<Self> {
        assert!(ell == 3 || ell == 5);
        let pts = source.all_affine_points();
        let order = pts.len() + 1;
        if !order.is_multiple_of(ell as usize) {
            return None;
        }
        let cofactor = (order / (ell as usize)) as u64;
        // Find a point of exact order ell
        let mut gen = BinPoint::Inf;
        for &p in &pts {
            let q = source.scalar_mul(cofactor, p);
            if q != BinPoint::Inf {
                assert_eq!(source.scalar_mul(ell as u64, q), BinPoint::Inf);
                gen = q;
                break;
            }
        }
        if gen == BinPoint::Inf {
            return None;
        }
        let mut kernel = Vec::with_capacity((ell - 1) as usize);
        let mut half_kernel = Vec::with_capacity(((ell - 1) / 2) as usize);
        let mut seen_x = BTreeSet::new();
        for k in 1..ell {
            let q = source.scalar_mul(k as u64, gen);
            kernel.push(q);
            if let BinPoint::Aff(xq, yq) = q {
                if seen_x.insert(xq) {
                    half_kernel.push((xq, yq));
                }
            }
        }
        assert_eq!(half_kernel.len(), ((ell - 1) / 2) as usize);
        let mut v = 0u32;
        for &(xq, _) in &half_kernel {
            v ^= xq;
        }
        let b_prime = source.b ^ v ^ source.field.sq(v);
        if b_prime == 0 {
            return None;
        }
        let non_conjugate = !source.field.in_frob_orbit(source.b, b_prime);
        if !non_conjugate {
            return None;
        }
        let target = BinCurve::new(source.field, source.a, b_prime);
        let target_order = target.order();
        if target_order != order {
            return None;
        }

        let mut edge = Self {
            source,
            target,
            ell,
            order,
            kernel,
            half_kernel,
            shift_v: v,
            certified: false,
            non_conjugate,
            hom_checks: 0,
        };

        // Certify kernel maps to Inf
        for &kp in &edge.kernel {
            let mut c = VeluEvalCost::default();
            if edge.eval_counted(kp, &mut c) != BinPoint::Inf {
                return None;
            }
        }
        // Certify on-curve + group homomorphism on 16 sampled non-kernel points
        let sample: Vec<BinPoint> = pts
            .iter()
            .copied()
            .filter(|p| !edge.kernel.contains(p))
            .step_by((pts.len() / 24).max(1))
            .take(16)
            .collect();
        let mut checks = 0usize;
        for &p1 in &sample {
            let mut c = VeluEvalCost::default();
            let fp1 = edge.eval_counted(p1, &mut c);
            if !target.is_on_curve(fp1) {
                return None;
            }
            for &p2 in &sample {
                let sum = source.add(p1, p2);
                let lhs = edge.eval_counted(sum, &mut c);
                let fp2 = edge.eval_counted(p2, &mut c);
                let rhs = target.add(fp1, fp2);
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

    pub fn eval_counted(&self, p: BinPoint, cost: &mut VeluEvalCost) -> BinPoint {
        let BinPoint::Aff(px, py) = p else {
            return BinPoint::Inf;
        };
        if self.kernel.contains(&p) {
            return BinPoint::Inf;
        }
        let mut x_acc = px;
        let mut y_acc = py;
        for &t in &self.kernel {
            let BinPoint::Aff(tx, ty) = t else { continue };
            let pt = self.source.add_counted(p, t, cost);
            let BinPoint::Aff(ptx, pty) = pt else {
                return BinPoint::Inf;
            };
            x_acc ^= ptx ^ tx;
            y_acc ^= pty ^ ty;
        }
        BinPoint::Aff(x_acc, y_acc ^ self.shift_v)
    }
}

/// Deterministically select the first certified binary Velu ell-isogeny edge over GF(2^n)
/// with b not in {0, 1} and b' non-conjugate to b.
pub fn find_certified_binary_velu(field: Gf2n, ell: u32) -> BinVeluEdge {
    for b in 2u32..256 {
        let curve = BinCurve::new(field, 0, b);
        if let Some(edge) = BinVeluEdge::build_certified(curve, ell) {
            return edge;
        }
    }
    panic!("no certified binary Velu {ell}-isogeny found for n={}", field.n);
}

/// Deterministically select a random ordinary curve in a DIFFERENT isogeny class (#E_rand != #E).
pub fn find_different_class_curve(field: Gf2n, avoid_orders: &[usize], start_b: u32) -> (BinCurve, usize) {
    let sz = field.size();
    for offset in 0..512u32 {
        let b = ((start_b.wrapping_add(offset)) % (sz - 2)) + 2;
        let c = BinCurve::new(field, 0, b);
        let ord = c.order();
        if !avoid_orders.contains(&ord) {
            return (c, ord);
        }
    }
    panic!("could not find different-isogeny-class curve for n={}", field.n);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn binary_velu_certified_edges() {
        for n in [13usize, 15, 17] {
            let f = Gf2n::for_degree(n);
            for ell in [3u32, 5] {
                let edge = find_certified_binary_velu(f, ell);
                assert!(edge.certified);
                assert!(edge.non_conjugate);
                assert!(edge.hom_checks >= 100);
                assert_eq!(edge.source.order(), edge.target.order());
            }
        }
    }
}
