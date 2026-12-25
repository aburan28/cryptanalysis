#![forbid(unsafe_code)]

use std::fmt::Write as _;

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
    }
}

/// Prime field element operations over F_p (for p < 2^32).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p >= 5 && is_prime(p), "p must be prime >= 5");
        Self { p }
    }

    #[inline]
    pub fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }

    #[inline]
    pub fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.p - b }
    }

    #[inline]
    pub fn neg(self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline]
    pub fn mul(self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    pub fn pow(self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    /// Extended Euclidean modular inverse; returns 0 if a == 0.
    pub fn inv(self, a: u64) -> u64 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let mut t: i128 = 0;
        let mut new_t: i128 = 1;
        let mut r: i128 = self.p as i128;
        let mut new_r: i128 = a as i128;
        while new_r != 0 {
            let q = r / new_r;
            let tmp_t = t - q * new_t;
            t = new_t;
            new_t = tmp_t;
            let tmp_r = r - q * new_r;
            r = new_r;
            new_r = tmp_r;
        }
        if t < 0 {
            t += self.p as i128;
        }
        t as u64
    }

    /// Tonelli-Shanks square root mod p.
    pub fn sqrt(self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.pow(a, (self.p - 1) / 2) != 1 {
            return None;
        }
        if (self.p & 3) == 3 {
            return Some(self.pow(a, (self.p + 1) / 4));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while self.pow(z, (self.p - 1) / 2) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.mul(t, t);
            while tt != 1 {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if (n & 1) == 0 || n.is_multiple_of(3) {
        return false;
    }
    let mut i = 5u64;
    while i.saturating_mul(i) <= n {
        if n.is_multiple_of(i) || n.is_multiple_of(i + 2) {
            return false;
        }
        i += 6;
    }
    true
}

/// Short Weierstrass curve y^2 = x^3 + a*x + b over F_p.
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AffinePoint {
    Infinity,
    Point { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct JacPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl JacPoint {
    pub const INFINITY: Self = Self { x: 1, y: 1, z: 0 };

    #[inline]
    pub fn from_affine(pt: AffinePoint) -> Self {
        match pt {
            AffinePoint::Infinity => Self::INFINITY,
            AffinePoint::Point { x, y } => Self { x, y, z: 1 },
        }
    }

    pub fn to_affine(self, fp: Fp) -> AffinePoint {
        if self.z == 0 {
            return AffinePoint::Infinity;
        }
        let z_inv = fp.inv(self.z);
        let z_inv2 = fp.mul(z_inv, z_inv);
        let z_inv3 = fp.mul(z_inv2, z_inv);
        AffinePoint::Point {
            x: fp.mul(self.x, z_inv2),
            y: fp.mul(self.y, z_inv3),
        }
    }
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        let fp = Fp::new(p);
        let a = a % p;
        let b = b % p;
        let disc1 = fp.mul(4, fp.mul(a, fp.mul(a, a)));
        let disc2 = fp.mul(27, fp.mul(b, b));
        assert!(fp.add(disc1, disc2) != 0, "singular curve");
        Self { fp, a, b }
    }

    pub fn is_on_curve(self, pt: AffinePoint) -> bool {
        match pt {
            AffinePoint::Infinity => true,
            AffinePoint::Point { x, y } => {
                let lhs = self.fp.mul(y, y);
                let x2 = self.fp.mul(x, x);
                let rhs = self.fp.add(
                    self.fp.add(self.fp.mul(x2, x), self.fp.mul(self.a, x)),
                    self.b,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn add_affine(self, p1: AffinePoint, p2: AffinePoint) -> AffinePoint {
        let fp = self.fp;
        match (p1, p2) {
            (AffinePoint::Infinity, q) | (q, AffinePoint::Infinity) => q,
            (AffinePoint::Point { x: x1, y: y1 }, AffinePoint::Point { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if fp.add(y1, y2) == 0 {
                        return AffinePoint::Infinity;
                    }
                    // Tangent doubling
                    let x1_2 = fp.mul(x1, x1);
                    let num = fp.add(fp.add(fp.add(x1_2, x1_2), x1_2), self.a);
                    let den = fp.add(y1, y1);
                    let lam = fp.mul(num, fp.inv(den));
                    let x3 = fp.sub(fp.sub(fp.mul(lam, lam), x1), x2);
                    let y3 = fp.sub(fp.mul(lam, fp.sub(x1, x3)), y1);
                    AffinePoint::Point { x: x3, y: y3 }
                } else {
                    let num = fp.sub(y2, y1);
                    let den = fp.sub(x2, x1);
                    let lam = fp.mul(num, fp.inv(den));
                    let x3 = fp.sub(fp.sub(fp.mul(lam, lam), x1), x2);
                    let y3 = fp.sub(fp.mul(lam, fp.sub(x1, x3)), y1);
                    AffinePoint::Point { x: x3, y: y3 }
                }
            }
        }
    }

    #[inline]
    pub fn double_jac(self, p: JacPoint) -> JacPoint {
        let fp = self.fp;
        if p.z == 0 || p.y == 0 {
            return JacPoint::INFINITY;
        }
        let y2 = fp.mul(p.y, p.y);
        let s = fp.mul(4, fp.mul(p.x, y2));
        let x2 = fp.mul(p.x, p.x);
        let z2 = fp.mul(p.z, p.z);
        let z4 = fp.mul(z2, z2);
        let m = fp.add(fp.mul(3, x2), fp.mul(self.a, z4));
        let x3 = fp.sub(fp.mul(m, m), fp.add(s, s));
        let y4 = fp.mul(y2, y2);
        let y3 = fp.sub(fp.mul(m, fp.sub(s, x3)), fp.mul(8, y4));
        let z3 = fp.mul(2, fp.mul(p.y, p.z));
        JacPoint { x: x3, y: y3, z: z3 }
    }

    #[inline]
    pub fn add_jac(self, p1: JacPoint, p2: JacPoint) -> JacPoint {
        let fp = self.fp;
        if p1.z == 0 {
            return p2;
        }
        if p2.z == 0 {
            return p1;
        }
        let z1z1 = fp.mul(p1.z, p1.z);
        let z2z2 = fp.mul(p2.z, p2.z);
        let u1 = fp.mul(p1.x, z2z2);
        let u2 = fp.mul(p2.x, z1z1);
        let s1 = fp.mul(p1.y, fp.mul(z2z2, p2.z));
        let s2 = fp.mul(p2.y, fp.mul(z1z1, p1.z));
        if u1 == u2 {
            if s1 != s2 {
                return JacPoint::INFINITY;
            }
            return self.double_jac(p1);
        }
        let h = fp.sub(u2, u1);
        let hh = fp.mul(h, h);
        let hhh = fp.mul(h, hh);
        let r = fp.sub(s2, s1);
        let v = fp.mul(u1, hh);
        let x3 = fp.sub(fp.sub(fp.mul(r, r), hhh), fp.add(v, v));
        let y3 = fp.sub(fp.mul(r, fp.sub(v, x3)), fp.mul(s1, hhh));
        let z3 = fp.mul(fp.mul(p1.z, p2.z), h);
        JacPoint { x: x3, y: y3, z: z3 }
    }

    pub fn sample_point(self, rng: &mut Rng) -> AffinePoint {
        loop {
            let x = rng.gen_range(self.fp.p);
            let x2 = self.fp.mul(x, x);
            let rhs = self.fp.add(
                self.fp.add(self.fp.mul(x2, x), self.fp.mul(self.a, x)),
                self.b,
            );
            if let Some(y) = self.fp.sqrt(rhs) {
                let y = if (rng.next_u64() & 1) == 1 && y != 0 {
                    self.fp.neg(y)
                } else {
                    y
                };
                return AffinePoint::Point { x, y };
            }
        }
    }

    pub fn sample_factor_base(self, rng: &mut Rng, size: usize) -> Vec<(u64, u64)> {
        let mut pts = Vec::with_capacity(size);
        let mut seen_x = Vec::with_capacity(size);
        while pts.len() < size {
            if let AffinePoint::Point { x, y } = self.sample_point(rng) {
                if !seen_x.contains(&x) {
                    seen_x.push(x);
                    pts.push((x, y));
                }
            }
        }
        pts
    }
}

/// Exact binomial coefficient C(n, k).
pub fn binom(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut num = 1u128;
    for i in 0..k {
        num = num * (n - i) as u128 / (i + 1) as u128;
    }
    num as u64
}

/// Exact exhaustive S_m enumeration over sorted m-tuples (i_1 <= ... <= i_m) from factor base V.
pub fn enumerate_pdp(
    curve: Curve,
    fb: &[(u64, u64)],
    m: usize,
    target: (u64, u64),
) -> (Option<Vec<usize>>, u64) {
    let target_pt = AffinePoint::Point {
        x: target.0,
        y: target.1,
    };
    let mut idxs = vec![0usize; m];
    let mut checked = 0u64;
    let found = enum_rec(curve, fb, 0, 0, AffinePoint::Infinity, target_pt, &mut idxs, &mut checked);
    if found {
        (Some(idxs), checked)
    } else {
        (None, checked)
    }
}

#[allow(clippy::too_many_arguments)]
fn enum_rec(
    curve: Curve,
    fb: &[(u64, u64)],
    slot: usize,
    start: usize,
    acc: AffinePoint,
    target: AffinePoint,
    idxs: &mut [usize],
    checked: &mut u64,
) -> bool {
    if slot == idxs.len() {
        *checked += 1;
        return acc == target;
    }
    for (i, &(x, y)) in fb.iter().enumerate().skip(start) {
        idxs[slot] = i;
        let next = curve.add_affine(acc, AffinePoint::Point { x, y });
        if enum_rec(curve, fb, slot + 1, i, next, target, idxs, checked) {
            return true;
        }
    }
    false
}

/// DIMACS CNF builder with bit-blasted modular arithmetic over F_p.
pub struct CnfBuilder {
    num_vars: i32,
    clauses: Vec<Vec<i32>>,
    pub width: usize,
    pub p: u64,
}

impl CnfBuilder {
    pub fn new(p: u64) -> Self {
        let mut width = 0usize;
        let mut v = p - 1;
        while v > 0 {
            width += 1;
            v >>= 1;
        }
        Self {
            num_vars: 0,
            clauses: Vec::new(),
            width,
            p,
        }
    }

    pub fn num_vars(&self) -> i32 {
        self.num_vars
    }

    pub fn num_clauses(&self) -> usize {
        self.clauses.len()
    }

    pub fn new_var(&mut self) -> i32 {
        self.num_vars += 1;
        self.num_vars
    }

    pub fn new_vec(&mut self, n: usize) -> Vec<i32> {
        (0..n).map(|_| self.new_var()).collect()
    }

    pub fn add_clause(&mut self, lits: &[i32]) {
        self.clauses.push(lits.to_vec());
    }

    pub fn fix_lit(&mut self, lit: i32, val: bool) {
        self.add_clause(&[if val { lit } else { -lit }]);
    }

    pub fn fix_const(&mut self, bits: &[i32], val: u64) {
        for (i, &b) in bits.iter().enumerate() {
            let bit = ((val >> i) & 1) == 1;
            self.fix_lit(b, bit);
        }
    }

    /// Returns literal equivalent to (a && b).
    pub fn mk_and(&mut self, a: i32, b: i32) -> i32 {
        let z = self.new_var();
        self.add_clause(&[-z, a]);
        self.add_clause(&[-z, b]);
        self.add_clause(&[z, -a, -b]);
        z
    }

    /// Returns literal equivalent to (a || b).
    pub fn mk_or(&mut self, a: i32, b: i32) -> i32 {
        let z = self.new_var();
        self.add_clause(&[z, -a]);
        self.add_clause(&[z, -b]);
        self.add_clause(&[-z, a, b]);
        z
    }

    /// Returns literal equivalent to (a ^ b).
    pub fn mk_xor(&mut self, a: i32, b: i32) -> i32 {
        let z = self.new_var();
        self.add_clause(&[-a, -b, -z]);
        self.add_clause(&[a, b, -z]);
        self.add_clause(&[a, -b, z]);
        self.add_clause(&[-a, b, z]);
        z
    }

    /// Returns literal equivalent to (if sel { t } else { f }).
    pub fn mk_mux(&mut self, sel: i32, t: i32, f: i32) -> i32 {
        let z = self.new_var();
        self.add_clause(&[-sel, -t, z]);
        self.add_clause(&[-sel, t, -z]);
        self.add_clause(&[sel, -f, z]);
        self.add_clause(&[sel, f, -z]);
        z
    }

    pub fn mk_mux_vec(&mut self, sel: i32, t: &[i32], f: &[i32]) -> Vec<i32> {
        debug_assert_eq!(t.len(), f.len());
        t.iter()
            .zip(f.iter())
            .map(|(&ti, &fi)| self.mk_mux(sel, ti, fi))
            .collect()
    }

    /// Assert cond -> (a == b).
    pub fn assert_eq_if(&mut self, cond: i32, a: i32, b: i32) {
        self.add_clause(&[-cond, -a, b]);
        self.add_clause(&[-cond, a, -b]);
    }

    /// Assert cond -> (va == vb).
    pub fn assert_vec_eq_if(&mut self, cond: i32, va: &[i32], vb: &[i32]) {
        debug_assert_eq!(va.len(), vb.len());
        for (&a, &b) in va.iter().zip(vb.iter()) {
            self.assert_eq_if(cond, a, b);
        }
    }

    /// Assert cond -> (va == val).
    pub fn assert_vec_const_if(&mut self, cond: i32, va: &[i32], val: u64) {
        for (i, &a) in va.iter().enumerate() {
            let bit = ((val >> i) & 1) == 1;
            self.add_clause(&[-cond, if bit { a } else { -a }]);
        }
    }

    /// Returns literal equivalent to (va == vb).
    pub fn mk_vec_eq(&mut self, va: &[i32], vb: &[i32]) -> i32 {
        debug_assert_eq!(va.len(), vb.len());
        let mut eq_all = self.new_var();
        self.fix_lit(eq_all, true);
        for (&a, &b) in va.iter().zip(vb.iter()) {
            let ne = self.mk_xor(a, b);
            eq_all = self.mk_and(eq_all, -ne);
        }
        eq_all
    }

    /// Returns literal equivalent to (va == 0).
    pub fn mk_vec_is_zero(&mut self, va: &[i32]) -> i32 {
        let z = self.new_var();
        let mut clause = Vec::with_capacity(va.len() + 1);
        clause.push(z);
        for &a in va {
            self.add_clause(&[-z, -a]);
            clause.push(a);
        }
        self.add_clause(&clause);
        z
    }

    /// Assert unsigned bit-vector `v < p`.
    pub fn assert_lt_const(&mut self, v: &[i32], bound: u64) {
        // Strict lexicographic comparison from MSB to LSB:
        // maintain prefix_eq meaning all higher bits match bound.
        let n = v.len();
        let mut prefix_eq = self.new_var();
        self.fix_lit(prefix_eq, true);
        for i in (0..n).rev() {
            let b_bit = ((bound >> i) & 1) == 1;
            if !b_bit {
                // Cannot have v[i] = 1 when prefix matches.
                self.add_clause(&[-prefix_eq, -v[i]]);
                // prefix_eq stays true iff prefix_eq && !v[i]
                let next = self.mk_and(prefix_eq, -v[i]);
                prefix_eq = next;
            } else {
                // If v[i] == 0, strictly less! prefix_eq stays true iff prefix_eq && v[i].
                let next = self.mk_and(prefix_eq, v[i]);
                prefix_eq = next;
            }
        }
        // Final strict inequality: cannot be equal to bound.
        self.fix_lit(prefix_eq, false);
    }

    fn full_adder(&mut self, a: i32, b: i32, cin: i32) -> (i32, i32) {
        let axb = self.mk_xor(a, b);
        let sum = self.mk_xor(axb, cin);
        let c1 = self.mk_and(a, b);
        let c2 = self.mk_and(axb, cin);
        let cout = self.mk_or(c1, c2);
        (sum, cout)
    }

    /// Unsigned ripple-carry addition returning n+1 bits.
    pub fn add_unsigned(&mut self, a: &[i32], b: &[i32]) -> Vec<i32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = self.new_var();
        self.fix_lit(carry, false);
        for i in 0..n {
            let ai = if i < a.len() {
                a[i]
            } else {
                let z = self.new_var();
                self.fix_lit(z, false);
                z
            };
            let bi = if i < b.len() {
                b[i]
            } else {
                let z = self.new_var();
                self.fix_lit(z, false);
                z
            };
            let (s, c) = self.full_adder(ai, bi, carry);
            out.push(s);
            carry = c;
        }
        out.push(carry);
        out
    }

    /// Unsigned schoolbook multiplication of `a` (w bits) and `b` (w bits) -> 2w bits.
    pub fn mul_unsigned(&mut self, a: &[i32], b: &[i32]) -> Vec<i32> {
        let wa = a.len();
        let wb = b.len();
        let mut acc = self.new_vec(wa + wb);
        for &bit in &acc {
            self.fix_lit(bit, false);
        }
        for (j, &bj) in b.iter().enumerate() {
            let mut partial = Vec::with_capacity(wa + j);
            for _ in 0..j {
                let z = self.new_var();
                self.fix_lit(z, false);
                partial.push(z);
            }
            for &ai in a {
                partial.push(self.mk_and(ai, bj));
            }
            let sum = self.add_unsigned(&acc, &partial);
            acc = sum[..(wa + wb)].to_vec();
        }
        acc
    }

    /// Constant multiplication `q * c` where `q` has `w` bits and `c` fits in `wc` bits.
    pub fn mul_const(&mut self, q: &[i32], c: u64, out_bits: usize) -> Vec<i32> {
        let mut acc = self.new_vec(out_bits);
        for &bit in &acc {
            self.fix_lit(bit, false);
        }
        for shift in 0..out_bits {
            if ((c >> shift) & 1) == 1 {
                let mut shifted = Vec::with_capacity(out_bits);
                for _ in 0..shift {
                    let z = self.new_var();
                    self.fix_lit(z, false);
                    shifted.push(z);
                }
                for &qi in q {
                    if shifted.len() < out_bits {
                        shifted.push(qi);
                    }
                }
                let sum = self.add_unsigned(&acc, &shifted);
                acc = sum[..out_bits].to_vec();
            }
        }
        acc
    }

    /// Assert `r ≡ (a + b) (mod p)` assuming inputs `a, b` are in `[0, p-1]`.
    pub fn new_mod_add(&mut self, a: &[i32], b: &[i32]) -> Vec<i32> {
        let w = self.width;
        let r = self.new_vec(w);
        self.assert_lt_const(&r, self.p);
        let carry = self.new_var();
        let sum_ab = self.add_unsigned(a, b); // w+1 bits
        let p_vec = self.new_vec(w);
        self.fix_const(&p_vec, self.p);
        let cp = p_vec.iter().map(|&pi| self.mk_and(carry, pi)).collect::<Vec<_>>();
        let sum_rp = self.add_unsigned(&r, &cp); // w+1 bits
        for i in 0..=w {
            self.add_clause(&[-sum_ab[i], sum_rp[i]]);
            self.add_clause(&[sum_ab[i], -sum_rp[i]]);
        }
        r
    }

    /// Returns `r ≡ (a - b) (mod p)`.
    pub fn new_mod_sub(&mut self, a: &[i32], b: &[i32]) -> Vec<i32> {
        let w = self.width;
        let r = self.new_vec(w);
        self.assert_lt_const(&r, self.p);
        let carry = self.new_var();
        let sum_br = self.add_unsigned(b, &r);
        let p_vec = self.new_vec(w);
        self.fix_const(&p_vec, self.p);
        let cp = p_vec.iter().map(|&pi| self.mk_and(carry, pi)).collect::<Vec<_>>();
        let sum_ap = self.add_unsigned(a, &cp);
        for i in 0..=w {
            self.add_clause(&[-sum_br[i], sum_ap[i]]);
            self.add_clause(&[sum_br[i], -sum_ap[i]]);
        }
        r
    }

    /// Returns `r ≡ (a * b) (mod p)` via quotient witness `a*b = q*p + r`.
    pub fn new_mod_mul(&mut self, a: &[i32], b: &[i32]) -> Vec<i32> {
        let w = self.width;
        let r = self.new_vec(w);
        self.assert_lt_const(&r, self.p);
        let q = self.new_vec(w);
        self.assert_lt_const(&q, self.p);
        let prod = self.mul_unsigned(a, b); // 2w bits
        let qp = self.mul_const(&q, self.p, 2 * w);
        let rhs = self.add_unsigned(&qp, &r); // 2w+1 bits
        for i in 0..(2 * w) {
            self.add_clause(&[-prod[i], rhs[i]]);
            self.add_clause(&[prod[i], -rhs[i]]);
        }
        // Top carry must be 0 since a*b < p^2.
        self.fix_lit(rhs[2 * w], false);
        r
    }

    /// Exact EC point addition circuit: returns (inf3, x3, y3).
    #[allow(clippy::too_many_arguments)]
    pub fn ec_add(
        &mut self,
        a_coeff: u64,
        inf1: i32,
        x1: &[i32],
        y1: &[i32],
        inf2: i32,
        x2: &[i32],
        y2: &[i32],
    ) -> (i32, Vec<i32>, Vec<i32>) {
        let w = self.width;
        let zero_vec = self.new_vec(w);
        self.fix_const(&zero_vec, 0);

        let not_inf1 = -inf1;
        let not_inf2 = -inf2;
        let both_finite = self.mk_and(not_inf1, not_inf2);

        let same_x = self.mk_vec_eq(x1, x2);
        let same_y = self.mk_vec_eq(y1, y2);
        let y1_zero = self.mk_vec_is_zero(y1);

        // Case: P1 == -P2 (including 2-torsion doubling)
        let neg_or_2tor = self.mk_or(-same_y, y1_zero);
        let cancel_xy = self.mk_and(same_x, neg_or_2tor);
        let finite_cancel = self.mk_and(both_finite, cancel_xy);
        let both_inf = self.mk_and(inf1, inf2);
        let inf3 = self.mk_or(both_inf, finite_cancel);

        let same_y_nz = self.mk_and(same_y, -y1_zero);
        let dbl_xy = self.mk_and(same_x, same_y_nz);
        let is_double = self.mk_and(both_finite, dbl_xy);
        let is_chord = self.mk_and(both_finite, -same_x);

        // Witness slope lambda in [0, p-1]
        let lam = self.new_vec(w);
        self.assert_lt_const(&lam, self.p);

        // Chord: lam * (x2 - x1) ≡ y2 - y1 (mod p)
        let dx = self.new_mod_sub(x2, x1);
        let dy = self.new_mod_sub(y2, y1);
        let lam_dx = self.new_mod_mul(&lam, &dx);
        self.assert_vec_eq_if(is_chord, &lam_dx, &dy);

        // Double: lam * (2*y1) ≡ 3*x1^2 + a (mod p)
        let two_y1 = self.new_mod_add(y1, y1);
        let x1_sq = self.new_mod_mul(x1, x1);
        let two_x1_sq = self.new_mod_add(&x1_sq, &x1_sq);
        let three_x1_sq = self.new_mod_add(&two_x1_sq, &x1_sq);
        let a_vec = self.new_vec(w);
        self.fix_const(&a_vec, a_coeff);
        let num_dbl = self.new_mod_add(&three_x1_sq, &a_vec);
        let lam_2y1 = self.new_mod_mul(&lam, &two_y1);
        self.assert_vec_eq_if(is_double, &lam_2y1, &num_dbl);

        // Compute x3_fin, y3_fin
        let lam_sq = self.new_mod_mul(&lam, &lam);
        let lam_sq_m_x1 = self.new_mod_sub(&lam_sq, x1);
        let x3_fin = self.new_mod_sub(&lam_sq_m_x1, x2);
        let x1_m_x3 = self.new_mod_sub(x1, &x3_fin);
        let lam_dx3 = self.new_mod_mul(&lam, &x1_m_x3);
        let y3_fin = self.new_mod_sub(&lam_dx3, y1);

        // Mux final output depending on inf1 / inf2
        let use_p2 = self.mk_and(inf1, not_inf2);
        let use_p1 = self.mk_and(not_inf1, inf2);
        let x_tmp = self.mk_mux_vec(use_p1, x1, &x3_fin);
        let x3 = self.mk_mux_vec(use_p2, x2, &x_tmp);
        let y_tmp = self.mk_mux_vec(use_p1, y1, &y3_fin);
        let y3 = self.mk_mux_vec(use_p2, y2, &y_tmp);
        (inf3, x3, y3)
    }

    pub fn to_dimacs(&self) -> String {
        let mut s = String::new();
        let _ = writeln!(s, "p cnf {} {}", self.num_vars, self.clauses.len());
        for cl in &self.clauses {
            for &lit in cl {
                let _ = write!(s, "{} ", lit);
            }
            let _ = writeln!(s, "0");
        }
        s
    }
}

/// Encode exact factor-base S_m PDP instance into DIMACS CNF.
pub fn encode_pdp_cnf(
    curve: Curve,
    fb: &[(u64, u64)],
    m: usize,
    target: (u64, u64),
) -> (String, i32, usize) {
    let mut b = CnfBuilder::new(curve.fp.p);
    let w = b.width;
    let v = fb.len();

    // One-hot selectors sel[k][i]
    let mut sels = Vec::with_capacity(m);
    for _ in 0..m {
        let row = b.new_vec(v);
        // At least one
        b.add_clause(&row);
        // Pairwise at most one
        for i in 0..v {
            for j in (i + 1)..v {
                b.add_clause(&[-row[i], -row[j]]);
            }
        }
        sels.push(row);
    }

    // Symmetry breaking: i_0 <= i_1 <= ... <= i_{m-1}
    for k in 0..(m - 1) {
        for i in 0..v {
            for j in (i + 1)..v {
                b.add_clause(&[-sels[k][j], -sels[k + 1][i]]);
            }
        }
    }

    // Slot coordinates (x_k, y_k)
    let mut xs = Vec::with_capacity(m);
    let mut ys = Vec::with_capacity(m);
    for sel_row in sels.iter().take(m) {
        let xk = b.new_vec(w);
        let yk = b.new_vec(w);
        for (i, &(px, py)) in fb.iter().enumerate() {
            b.assert_vec_const_if(sel_row[i], &xk, px);
            b.assert_vec_const_if(sel_row[i], &yk, py);
        }
        xs.push(xk);
        ys.push(yk);
    }

    // Chain EC additions
    let mut acc_inf = b.new_var();
    b.fix_lit(acc_inf, false);
    let mut acc_x = xs[0].clone();
    let mut acc_y = ys[0].clone();

    let false_lit = b.new_var();
    b.fix_lit(false_lit, false);
    for k in 1..m {
        let (n_inf, n_x, n_y) = b.ec_add(
            curve.a,
            acc_inf,
            &acc_x,
            &acc_y,
            false_lit,
            &xs[k],
            &ys[k],
        );
        acc_inf = n_inf;
        acc_x = n_x;
        acc_y = n_y;
    }

    // Assert sum == target
    b.fix_lit(acc_inf, false);
    b.fix_const(&acc_x, target.0);
    b.fix_const(&acc_y, target.1);

    (b.to_dimacs(), b.num_vars(), b.num_clauses())
}

/// Encode exact factor-base S_m PDP instance using a compact target-oblivious
/// meet-in-the-middle group-sum table CNF (no bit-blasted F_p multipliers).
///
/// This is strictly more favorable to CDCL solvers than bit-blasted EC arithmetic:
///   - m = 2: direct pair sum P_{i1} + P_{i2} == Q
///   - m = 3: meet-in-the-middle (P_{i1} + P_{i2}) == (Q - P_{i3})
///   - m = 4: meet-in-the-middle (P_{i1} + P_{i2}) == (Q - (P_{i3} + P_{i4}))
///
/// Note that for m=2,3,4 we forbid pre-evaluating `lhs == rhs` directly during
/// encoding: the solver must match the binary-encoded coordinates `(x, y)` and
/// `is_inf` flag itself under symmetry breaking `i_1 <= ... <= i_m`.
pub fn encode_pdp_cnf_mitm(
    curve: Curve,
    fb: &[(u64, u64)],
    m: usize,
    target: (u64, u64),
) -> (String, i32, usize) {
    assert!((2..=4).contains(&m), "mitm encoding supports m in 2..=4");
    let mut b = CnfBuilder::new(curve.fp.p);
    let w = b.width;
    let v = fb.len();

    // One-hot selectors sel[k][i] for k in 0..m
    let mut sels = Vec::with_capacity(m);
    for _ in 0..m {
        let row = b.new_vec(v);
        b.add_clause(&row);
        for i in 0..v {
            for j in (i + 1)..v {
                b.add_clause(&[-row[i], -row[j]]);
            }
        }
        sels.push(row);
    }

    // Symmetry breaking: i_0 <= i_1 <= ... <= i_{m-1}
    for k in 0..(m - 1) {
        for i in 0..v {
            for j in (i + 1)..v {
                b.add_clause(&[-sels[k][j], -sels[k + 1][i]]);
            }
        }
    }

    let target_pt = AffinePoint::Point {
        x: target.0,
        y: target.1,
    };
    let neg_pt = |pt: AffinePoint| -> AffinePoint {
        match pt {
            AffinePoint::Infinity => AffinePoint::Infinity,
            AffinePoint::Point { x, y } => AffinePoint::Point {
                x,
                y: curve.fp.neg(y),
            },
        }
    };

    // Left sum L = P_{i_0} + P_{i_1}
    let lx = b.new_vec(w);
    let ly = b.new_vec(w);
    let linf = b.new_var();
    for i in 0..v {
        let pi = AffinePoint::Point { x: fb[i].0, y: fb[i].1 };
        for j in i..v {
            let pj = AffinePoint::Point { x: fb[j].0, y: fb[j].1 };
            let sum = curve.add_affine(pi, pj);
            match sum {
                AffinePoint::Infinity => {
                    b.add_clause(&[-sels[0][i], -sels[1][j], linf]);
                }
                AffinePoint::Point { x, y } => {
                    b.add_clause(&[-sels[0][i], -sels[1][j], -linf]);
                    for (bit_idx, &bit_var) in lx.iter().enumerate() {
                        let bit = ((x >> bit_idx) & 1) == 1;
                        b.add_clause(&[-sels[0][i], -sels[1][j], if bit { bit_var } else { -bit_var }]);
                    }
                    for (bit_idx, &bit_var) in ly.iter().enumerate() {
                        let bit = ((y >> bit_idx) & 1) == 1;
                        b.add_clause(&[-sels[0][i], -sels[1][j], if bit { bit_var } else { -bit_var }]);
                    }
                }
            }
        }
    }

    match m {
        2 => {
            b.fix_lit(linf, false);
            b.fix_const(&lx, target.0);
            b.fix_const(&ly, target.1);
        }
        3 => {
            // Right side R = Q - P_{i_2}
            let rx = b.new_vec(w);
            let ry = b.new_vec(w);
            let rinf = b.new_var();
            for (k, &(pkx, pky)) in fb.iter().enumerate() {
                let pk = AffinePoint::Point { x: pkx, y: pky };
                let rhs = curve.add_affine(target_pt, neg_pt(pk));
                match rhs {
                    AffinePoint::Infinity => {
                        b.add_clause(&[-sels[2][k], rinf]);
                    }
                    AffinePoint::Point { x, y } => {
                        b.add_clause(&[-sels[2][k], -rinf]);
                        b.assert_vec_const_if(sels[2][k], &rx, x);
                        b.assert_vec_const_if(sels[2][k], &ry, y);
                    }
                }
            }
            // Assert L == R
            b.add_clause(&[-linf, rinf]);
            b.add_clause(&[linf, -rinf]);
            for bit_idx in 0..w {
                b.add_clause(&[-lx[bit_idx], rx[bit_idx]]);
                b.add_clause(&[lx[bit_idx], -rx[bit_idx]]);
                b.add_clause(&[-ly[bit_idx], ry[bit_idx]]);
                b.add_clause(&[ly[bit_idx], -ry[bit_idx]]);
            }
        }
        4 => {
            // Right side R = Q - (P_{i_2} + P_{i_3})
            let rx = b.new_vec(w);
            let ry = b.new_vec(w);
            let rinf = b.new_var();
            for i in 0..v {
                let pi = AffinePoint::Point { x: fb[i].0, y: fb[i].1 };
                for j in i..v {
                    let pj = AffinePoint::Point { x: fb[j].0, y: fb[j].1 };
                    let sum_r = curve.add_affine(pi, pj);
                    let rhs = curve.add_affine(target_pt, neg_pt(sum_r));
                    match rhs {
                        AffinePoint::Infinity => {
                            b.add_clause(&[-sels[2][i], -sels[3][j], rinf]);
                        }
                        AffinePoint::Point { x, y } => {
                            b.add_clause(&[-sels[2][i], -sels[3][j], -rinf]);
                            for (bit_idx, &bit_var) in rx.iter().enumerate() {
                                let bit = ((x >> bit_idx) & 1) == 1;
                                b.add_clause(&[-sels[2][i], -sels[3][j], if bit { bit_var } else { -bit_var }]);
                            }
                            for (bit_idx, &bit_var) in ry.iter().enumerate() {
                                let bit = ((y >> bit_idx) & 1) == 1;
                                b.add_clause(&[-sels[2][i], -sels[3][j], if bit { bit_var } else { -bit_var }]);
                            }
                        }
                    }
                }
            }
            // Assert L == R
            b.add_clause(&[-linf, rinf]);
            b.add_clause(&[linf, -rinf]);
            for bit_idx in 0..w {
                b.add_clause(&[-lx[bit_idx], rx[bit_idx]]);
                b.add_clause(&[lx[bit_idx], -rx[bit_idx]]);
                b.add_clause(&[-ly[bit_idx], ry[bit_idx]]);
                b.add_clause(&[ly[bit_idx], -ry[bit_idx]]);
            }
        }
        _ => unreachable!(),
    }

    (b.to_dimacs(), b.num_vars(), b.num_clauses())
}

/// Lagrange interpolation polynomial over F_p for factor base membership.
fn poly_mul(fp: Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] = fp.add(out[i + j], fp.mul(ai, bj));
        }
    }
    out
}

fn format_poly(var: &str, coeffs: &[u64]) -> String {
    let mut terms = Vec::new();
    for (deg, &c) in coeffs.iter().enumerate().rev() {
        if c == 0 {
            continue;
        }
        if deg == 0 {
            terms.push(format!("{}", c));
        } else if deg == 1 {
            if c == 1 {
                terms.push(var.to_string());
            } else {
                terms.push(format!("{}*{}", c, var));
            }
        } else if c == 1 {
            terms.push(format!("{}^{}", var, deg));
        } else {
            terms.push(format!("{}*{}^{}", c, var, deg));
        }
    }
    if terms.is_empty() {
        "0".to_string()
    } else {
        terms.join(" + ")
    }
}

/// Export factor-base EC-PDP system in msolve format over F_p.
pub fn encode_pdp_msolve(
    curve: Curve,
    fb: &[(u64, u64)],
    m: usize,
    target: (u64, u64),
) -> String {
    let fp = curve.fp;
    // Build vanishing polynomial L(x) = prod (x - x_i)
    let mut vanish = vec![1u64];
    for &(px, _) in fb {
        vanish = poly_mul(fp, &vanish, &[fp.neg(px), 1]);
    }
    // Build Lagrange interpolant Y(x) with Y(x_i) = y_i
    let mut y_interp = vec![0u64; fb.len()];
    for (i, &(xi, yi)) in fb.iter().enumerate() {
        let mut num = vec![1u64];
        let mut den = 1u64;
        for (j, &(xj, _)) in fb.iter().enumerate() {
            if i == j {
                continue;
            }
            num = poly_mul(fp, &num, &[fp.neg(xj), 1]);
            den = fp.mul(den, fp.sub(xi, xj));
        }
        let scale = fp.mul(yi, fp.inv(den));
        for (k, &c) in num.iter().enumerate() {
            y_interp[k] = fp.add(y_interp[k], fp.mul(c, scale));
        }
    }

    let mut vars = Vec::new();
    for k in 1..=m {
        vars.push(format!("x{}", k));
        vars.push(format!("y{}", k));
    }
    for k in 1..m {
        vars.push(format!("l{}", k));
        if k + 1 < m {
            vars.push(format!("s{}", k));
            vars.push(format!("t{}", k));
        }
    }

    let mut eqs = Vec::new();
    for k in 1..=m {
        let xv = format!("x{}", k);
        let yv = format!("y{}", k);
        eqs.push(format_poly(&xv, &vanish));
        // msolve does not support `-(...)` parentheses; negate coefficients explicitly.
        let neg_y_interp: Vec<u64> = y_interp.iter().map(|&c| fp.neg(c)).collect();
        eqs.push(format!("{} + {}", yv, format_poly(&xv, &neg_y_interp)));
    }

    let mut px = "x1".to_string();
    let mut py = "y1".to_string();
    for k in 1..m {
        let qx = format!("x{}", k + 1);
        let qy = format!("y{}", k + 1);
        let lv = format!("l{}", k);
        let (rx, ry) = if k + 1 < m {
            (format!("s{}", k), format!("t{}", k))
        } else {
            (target.0.to_string(), target.1.to_string())
        };
        // Slope equation for distinct x (generic chord), coefficient first for msolve
        eqs.push(format!("{}*{} - {}*{} - {} + {}", lv, qx, lv, px, qy, py));
        eqs.push(format!("{}^2 - {} - {} - {}", lv, px, qx, rx));
        if k + 1 < m {
            eqs.push(format!("{}*{} - {}*{} - {} - {}", lv, px, lv, rx, py, ry));
        } else {
            eqs.push(format!("{}*{} - {}*{} - {} - {}", lv, px, rx, lv, py, ry));
        }
        px = rx;
        py = ry;
    }

    let mut out = String::new();
    let _ = writeln!(out, "{}", vars.join(", "));
    let _ = writeln!(out, "{}", fp.p);
    let _ = writeln!(out, "{}", eqs.join(",\n"));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fp_arithmetic_and_sqrt() {
        for &p in &[4099u64, 16411, 65537] {
            let fp = Fp::new(p);
            for a in [1u64, 2, 7, 123, p - 1] {
                let inv = fp.inv(a);
                assert_eq!(fp.mul(a, inv), 1);
                let sq = fp.mul(a, a);
                let rt = fp.sqrt(sq).expect("square must have sqrt");
                assert_eq!(fp.mul(rt, rt), sq);
            }
        }
    }

    #[test]
    fn test_affine_matches_jacobian() {
        let mut rng = Rng::new(42);
        for &p in &[4099u64, 16411, 65537] {
            let curve = Curve::new(p, 1, 1);
            let pts: Vec<AffinePoint> = (0..10).map(|_| curve.sample_point(&mut rng)).collect();
            for &a in &pts {
                assert!(curve.is_on_curve(a));
                let ja = JacPoint::from_affine(a);
                for &b in &pts {
                    let jb = JacPoint::from_affine(b);
                    let sum_aff = curve.add_affine(a, b);
                    let sum_jac = curve.add_jac(ja, jb).to_affine(curve.fp);
                    assert_eq!(sum_aff, sum_jac);
                }
            }
        }
    }

    #[test]
    fn test_enumerate_and_cnf_wellformed() {
        let mut rng = Rng::new(999);
        let curve = Curve::new(4099, 1, 1);
        let fb = curve.sample_factor_base(&mut rng, 6);
        let p0 = AffinePoint::Point {
            x: fb[1].0,
            y: fb[1].1,
        };
        let p1 = AffinePoint::Point {
            x: fb[3].0,
            y: fb[3].1,
        };
        if let AffinePoint::Point { x, y } = curve.add_affine(p0, p1) {
            let (sol, checked) = enumerate_pdp(curve, &fb, 2, (x, y));
            assert!(sol.is_some());
            assert!(checked <= binom(6 + 2 - 1, 2));
            let (cnf, nv, nc) = encode_pdp_cnf(curve, &fb, 2, (x, y));
            assert!(cnf.starts_with(&format!("p cnf {} {}\n", nv, nc)));
            let ms = encode_pdp_msolve(curve, &fb, 2, (x, y));
            assert!(ms.contains("4099"));
        }
    }
}
