//! Short-Weierstrass elliptic curves `y^2 = x^3 + a x + b`, batch affine arithmetic,
//! 6-step shifted Velu 2-isogeny tower, chained `xDBL` ladder, and `2^k` sanity verifier.

use crate::fp::{Fp, FpCounter, PolyFp};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Debug, Clone, Copy)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    #[inline]
    pub fn fp(&self) -> Fp {
        Fp::new(self.p)
    }

    /// Verify non-singular (`4a^3 + 27b^2 != 0`) and non-special (`j != 0, 1728`, i.e., `a != 0` and `b != 0`).
    pub fn is_ordinary_nonspecial(&self) -> bool {
        let fp = self.fp();
        let mut c = FpCounter::default();
        if self.a == 0 || self.b == 0 {
            return false;
        }
        let a3 = fp.mul(fp.sqr(self.a, &mut c), self.a, &mut c);
        let b2 = fp.sqr(self.b, &mut c);
        let disc = fp.add(fp.mul(4 % self.p, a3, &mut c), fp.mul(27 % self.p, b2, &mut c), &mut c);
        disc != 0
    }

    pub fn rhs(&self, x: u64, c: &mut FpCounter) -> u64 {
        let fp = self.fp();
        let x2 = fp.sqr(x, c);
        let x3 = fp.mul(x2, x, c);
        let ax = fp.mul(self.a, x, c);
        fp.add(fp.add(x3, ax, c), self.b, c)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let fp = self.fp();
                let mut c = FpCounter::default();
                fp.sqr(y, &mut c) == self.rhs(x, &mut c)
            }
        }
    }

    pub fn lift_x(&self, x: u64, c: &mut FpCounter) -> Option<Point> {
        let rhs = self.rhs(x, c);
        self.fp().sqrt(rhs, c).map(|y| Point::Affine(x % self.p, y))
    }

    pub fn neg(&self, pt: Point, c: &mut FpCounter) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, self.fp().neg(y, c)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point, c: &mut FpCounter) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let fp = self.fp();
                if x1 == x2 {
                    if fp.add(y1, y2, c) == 0 {
                        return Point::Infinity;
                    }
                    let x1_sq = fp.sqr(x1, c);
                    let three_x1_sq = fp.add(fp.add(x1_sq, x1_sq, c), x1_sq, c);
                    let num = fp.add(three_x1_sq, self.a, c);
                    let den = fp.add(y1, y1, c);
                    let inv_den = fp.inv(den, c).expect("2*y1 != 0");
                    let lam = fp.mul(num, inv_den, c);
                    let x3 = fp.sub(fp.sub(fp.sqr(lam, c), x1, c), x2, c);
                    let y3 = fp.sub(fp.mul(lam, fp.sub(x1, x3, c), c), y1, c);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp.sub(y2, y1, c);
                    let den = fp.sub(x2, x1, c);
                    let inv_den = fp.inv(den, c).expect("x2 != x1");
                    let lam = fp.mul(num, inv_den, c);
                    let x3 = fp.sub(fp.sub(fp.sqr(lam, c), x1, c), x2, c);
                    let y3 = fp.sub(fp.mul(lam, fp.sub(x1, x3, c), c), y1, c);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    /// Simultaneous batch affine addition of `pairs` using Montgomery's trick (`1 inv` per batch).
    pub fn batch_add(&self, pairs: &[(Point, Point)], c: &mut FpCounter) -> Vec<Point> {
        let fp = self.fp();
        let mut dens = Vec::with_capacity(pairs.len());
        for &(p1, p2) in pairs {
            match (p1, p2) {
                (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                    if x1 == x2 {
                        let s = fp.add(y1, y2, c);
                        if s == 0 {
                            dens.push(0);
                        } else {
                            dens.push(s); // 2*y1 since x1==x2 and y1+y2 != 0 implies y1==y2
                        }
                    } else {
                        dens.push(fp.sub(x2, x1, c));
                    }
                }
                _ => dens.push(0),
            }
        }
        let invs = fp.batch_inv(&dens, c);
        let mut out = Vec::with_capacity(pairs.len());
        for (idx, &(p1, p2)) in pairs.iter().enumerate() {
            match (p1, p2) {
                (Point::Infinity, q) => out.push(q),
                (p, Point::Infinity) => out.push(p),
                (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                    let Some(inv_den) = invs[idx] else {
                        out.push(Point::Infinity);
                        continue;
                    };
                    let num = if x1 == x2 {
                        let x1_sq = fp.sqr(x1, c);
                        let three = fp.add(fp.add(x1_sq, x1_sq, c), x1_sq, c);
                        fp.add(three, self.a, c)
                    } else {
                        fp.sub(y2, y1, c)
                    };
                    let lam = fp.mul(num, inv_den, c);
                    let x3 = fp.sub(fp.sub(fp.sqr(lam, c), x1, c), x2, c);
                    let y3 = fp.sub(fp.mul(lam, fp.sub(x1, x3, c), c), y1, c);
                    out.push(Point::Affine(x3, y3));
                }
            }
        }
        out
    }

    pub fn scalar_mul(&self, mut k: u64, pt: Point, c: &mut FpCounter) -> Point {
        let mut acc = Point::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, c);
            }
        }
        acc
    }
}

/// Shifted Velu 2-isogeny tower parameters:
/// `A_0 = 3 x0`, `B_0 = 3 x0^2 + a`, `A_{j+1} = -2 A_j`, `B_{j+1} = A_j^2 - 4 B_j`.
#[derive(Debug, Clone)]
pub struct VeluTower {
    pub curve: Curve,
    pub x0: u64,
    pub steps: Vec<(u64, u64)>, // (A_j, B_j) for j = 0..max_k-1
}

impl VeluTower {
    pub fn build(curve: Curve, x0: u64, max_k: usize) -> Self {
        let fp = curve.fp();
        let mut c = FpCounter::default();
        let x0 = x0 % curve.p;
        assert_eq!(
            curve.rhs(x0, &mut c),
            0,
            "x0={} must be a rational 2-torsion abscissa on y^2 = x^3 + {}x + {} mod {}",
            x0,
            curve.a,
            curve.b,
            curve.p
        );
        let mut aj = fp.mul(3 % curve.p, x0, &mut c);
        let mut bj = fp.add(fp.mul(3 % curve.p, fp.sqr(x0, &mut c), &mut c), curve.a, &mut c);
        let mut steps = Vec::with_capacity(max_k);
        for j in 0..max_k {
            assert_ne!(bj, 0, "Velu step B_{} vanished", j);
            steps.push((aj, bj));
            let next_a = fp.neg(fp.add(aj, aj, &mut c), &mut c);
            let four_b = fp.mul(4 % curve.p, bj, &mut c);
            let next_b = fp.sub(fp.sqr(aj, &mut c), four_b, &mut c);
            aj = next_a;
            bj = next_b;
        }
        Self { curve, x0, steps }
    }

    /// Affine rational evaluation of `k` shifted Velu steps (`None` if an intermediate `u_j == 0`).
    pub fn eval_affine(&self, x: u64, k: usize, c: &mut FpCounter) -> Option<u64> {
        let fp = self.curve.fp();
        let mut u = fp.sub(x % self.curve.p, self.x0, c);
        for &(aj, bj) in &self.steps[..k] {
            let inv_u = fp.inv(u, c)?;
            let b_over_u = fp.mul(bj, inv_u, c);
            u = fp.add(fp.add(u, aj, c), b_over_u, c);
        }
        Some(u)
    }

    /// Inversion-free projective evaluation `(U_k, Z_k)` of `k` shifted Velu steps:
    /// tests membership `Phi_k(x) == c_k` via `Z_k != 0 && U_k == c_k * Z_k` in `0` inversions!
    pub fn matches_coset_projective(&self, x: u64, k: usize, ck: u64, c: &mut FpCounter) -> bool {
        let fp = self.curve.fp();
        let mut u = fp.sub(x % self.curve.p, self.x0, c);
        let mut z = 1u64;
        for (idx, &(aj, bj)) in self.steps[..k].iter().enumerate() {
            if idx == 0 {
                let u2 = fp.sqr(u, c);
                let au = fp.mul(aj, u, c);
                let u_next = fp.add(fp.add(u2, au, c), bj, c);
                z = u;
                u = u_next;
            } else {
                let u2 = fp.sqr(u, c);
                let z2 = fp.sqr(z, c);
                let uz = fp.mul(u, z, c);
                let a_uz = fp.mul(aj, uz, c);
                let b_z2 = fp.mul(bj, z2, c);
                u = fp.add(fp.add(u2, a_uz, c), b_z2, c);
                z = uz;
            }
        }
        if z == 0 {
            return false;
        }
        let rhs = fp.mul(ck % self.curve.p, z, c);
        u == rhs
    }

    /// Evaluate the chained `xDBL` ladder of depth `k` (`floor(k/2)` degree-4 xDBL steps + `(k mod 2)` Velu step),
    /// scaled by `4^{floor(k/2)}` so it maps to the exact same terminal coordinate `c_k`.
    pub fn eval_xdbl_chain(&self, x: u64, k: usize, c: &mut FpCounter) -> Option<u64> {
        let fp = self.curve.fp();
        let a = self.curve.a;
        let b = self.curve.b;
        let mut z = x % self.curve.p;
        for _ in 0..(k / 2) {
            let rhs = self.curve.rhs(z, c);
            let den = fp.mul(4 % self.curve.p, rhs, c);
            let inv_den = fp.inv(den, c)?;
            let z2_minus_a = fp.sub(fp.sqr(z, c), a, c);
            let term1 = fp.sqr(z2_minus_a, c);
            let eight_bz = fp.mul(fp.mul(8 % self.curve.p, b, c), z, c);
            let num = fp.sub(term1, eight_bz, c);
            z = fp.mul(num, inv_den, c);
        }
        let scale = fp.pow_counted(4 % self.curve.p, (k / 2) as u64, c);
        if k.is_multiple_of(2) {
            Some(fp.mul(scale, fp.sub(z, self.x0, c), c))
        } else {
            let u = fp.sub(z, self.x0, c);
            let inv_u = fp.inv(u, c)?;
            let (a0, b0) = self.steps[0];
            let w = fp.add(fp.add(u, a0, c), fp.mul(b0, inv_u, c), c);
            Some(fp.mul(scale, w, c))
        }
    }

    /// Extract all `2^k` preimage abscissae in `F_p` of terminal target `c_k` by solving the
    /// `k`-level quadratic preimage tree `u^2 + (A_j - w) u + B_j = 0` from `j = k-1` down to `0`.
    pub fn preimage_coset(&self, k: usize, ck: u64, c: &mut FpCounter) -> Vec<u64> {
        let fp = self.curve.fp();
        let inv2 = fp.inv(2, c).expect("p odd");
        let mut cur = vec![ck % self.curve.p];
        for &(aj, bj) in self.steps[..k].iter().rev() {
            let mut nxt = Vec::with_capacity(cur.len() * 2);
            for w in cur {
                let b_coef = fp.sub(aj, w, c);
                let four_bj = fp.mul(4 % self.curve.p, bj, c);
                let disc = fp.sub(fp.sqr(b_coef, c), four_bj, c);
                if let Some(s) = fp.sqrt(disc, c) {
                    let neg_b = fp.neg(b_coef, c);
                    let u1 = fp.mul(fp.add(neg_b, s, c), inv2, c);
                    let u2 = fp.mul(fp.sub(neg_b, s, c), inv2, c);
                    if u1 != 0 {
                        nxt.push(u1);
                    }
                    if u2 != u1 && u2 != 0 {
                        nxt.push(u2);
                    }
                }
            }
            cur = nxt;
        }
        let mut xs: Vec<u64> = cur.into_iter().map(|u| fp.add(u, self.x0, c)).collect();
        xs.sort_unstable();
        xs.dedup();
        xs
    }

    /// Exhaustively verify across ALL `x in 0..p` (when `p <= 200_000`) or via polynomial identity
    /// that `velu_chain`, `xdbl_chain`, and `L_V(x) = prod_{v in V}(x - v)` define the exact same `2^k`-element set `V`.
    pub fn verify_coset_bijection_gate(&self, k: usize, ck: u64) -> Result<Vec<u64>, String> {
        let fp = self.curve.fp();
        let mut c = FpCounter::default();
        if !self.curve.is_ordinary_nonspecial() {
            return Err(format!("curve p={} is singular or special j in {{0,1728}}", self.curve.p));
        }
        let v_tree = self.preimage_coset(k, ck, &mut c);
        if v_tree.len() != (1usize << k) {
            return Err(format!(
                "k={}: preimage tree has size {}, expected {}",
                k,
                v_tree.len(),
                1usize << k
            ));
        }
        let poly = PolyFp::from_roots(&v_tree, fp, &mut c);
        if poly.degree() != Some(1usize << k) {
            return Err(format!("k={}: L_V degree mismatch", k));
        }
        for &v in &v_tree {
            if self.eval_affine(v, k, &mut c) != Some(ck % self.curve.p) {
                return Err(format!("k={}: velu_chain forward mismatch at v={}", k, v));
            }
            if !self.matches_coset_projective(v, k, ck, &mut c) {
                return Err(format!("k={}: projective velu mismatch at v={}", k, v));
            }
            if self.eval_xdbl_chain(v, k, &mut c) != Some(ck % self.curve.p) {
                return Err(format!("k={}: xdbl_chain mismatch at v={}", k, v));
            }
            if poly.eval(fp, v, &mut c) != 0 {
                return Err(format!("k={}: flat_kernel_poly nonzero at v={}", k, v));
            }
        }
        if self.curve.p <= 200_000 {
            for x in 0..self.curve.p {
                let in_v = v_tree.binary_search(&x).is_ok();
                let in_velu = self.eval_affine(x, k, &mut c) == Some(ck % self.curve.p);
                let in_proj = self.matches_coset_projective(x, k, ck, &mut c);
                let in_xdbl = self.eval_xdbl_chain(x, k, &mut c) == Some(ck % self.curve.p);
                let in_poly = poly.eval(fp, x, &mut c) == 0;
                if !(in_v == in_velu && in_v == in_proj && in_v == in_xdbl && in_v == in_poly) {
                    return Err(format!(
                        "k={}, x={}: set disagreement (tree={}, velu={}, proj={}, xdbl={}, poly={})",
                        k, x, in_v, in_velu, in_proj, in_xdbl, in_poly
                    ));
                }
            }
        }
        Ok(v_tree)
    }
}
