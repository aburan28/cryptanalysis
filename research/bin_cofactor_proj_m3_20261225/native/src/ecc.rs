#![forbid(unsafe_code)]

use crate::gf2::{gcd_u64, is_prime_u64, Gf2Field, SplitMix64};

/// Exact operation counter in Group-Addition Equivalents (GAE = adds + doubles).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GroupOps {
    pub adds: u64,
    pub doubles: u64,
    pub scalar_mults: u64,
}

impl GroupOps {
    #[inline]
    pub fn total_gae(&self) -> u64 {
        self.adds + self.doubles
    }

    #[inline]
    pub fn merge(&mut self, other: Self) {
        self.adds += other.adds;
        self.doubles += other.doubles;
        self.scalar_mults += other.scalar_mults;
    }
}

/// Affine point with explicit point-at-infinity flag.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const INF: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };

    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

/// Common group interface for binary and prime elliptic curves.
pub trait CurveGroup {
    fn subgroup_order(&self) -> u64;
    fn cofactor(&self) -> u64;
    fn generator(&self) -> Point;
    fn is_on_curve(&self, p: Point) -> bool;
    fn neg(&self, p: Point) -> Point;
    fn add(&self, ops: &mut GroupOps, p: Point, q: Point) -> Point;
    fn double(&self, ops: &mut GroupOps, p: Point) -> Point;
    fn points_with_x(&self, x: u64) -> Vec<Point>;
    fn max_abscissa(&self) -> u64;
    fn is_binary(&self) -> bool;
    /// Kosters-Yeo trace parity test for h = 2 binary curves: Tr(x) == Tr(a).
    fn binary_trace_parity_in_2e(&self, x: u64) -> Option<bool>;
    /// Canonical negation representative (returns `(canon_point, was_negated)`).
    fn canonical_neg(&self, p: Point) -> (Point, bool) {
        if p.inf {
            return (p, false);
        }
        let np = self.neg(p);
        if np.y < p.y {
            (np, true)
        } else {
            (p, false)
        }
    }

    /// Standard MSB-first binary double-and-add scalar multiplication.
    fn mul(&self, ops: &mut GroupOps, p: Point, k: u64) -> Point {
        ops.scalar_mults += 1;
        if k == 0 || p.inf {
            return Point::INF;
        }
        if k == 1 {
            return p;
        }
        let bits = 64 - k.leading_zeros();
        let mut acc = p;
        for i in (0..(bits - 1)).rev() {
            acc = self.double(ops, acc);
            if (k >> i) & 1 == 1 {
                acc = self.add(ops, acc, p);
            }
        }
        acc
    }
}

/// Ordinary elliptic curve E / GF(2^n): y^2 + x*y = x^3 + a*x^2 + b.
#[derive(Clone, Debug)]
pub struct BinaryCurve {
    pub id: String,
    pub field: Gf2Field,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub h: u64,
    pub generator: Point,
    pub trace_a: u64,
}

impl BinaryCurve {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        id: String,
        degree: u32,
        low_terms: &[u32],
        a: u64,
        b: u64,
        r: u64,
        h: u64,
        generator: Point,
    ) -> Self {
        let field = Gf2Field::from_low_terms(degree, low_terms);
        let trace_a = field.trace(a);
        let curve = Self {
            id,
            field,
            a,
            b,
            r,
            h,
            generator,
            trace_a,
        };
        assert!(curve.is_on_curve(generator), "generator not on binary curve {}", curve.id);
        let mut ops = GroupOps::default();
        assert!(!generator.inf);
        assert!(
            curve.mul(&mut ops, generator, r).inf,
            "[r]G != O on binary curve {}",
            curve.id
        );
        assert_eq!(gcd_u64(h, r), 1, "gcd(h, r) must be 1 on {}", curve.id);
        curve
    }

    /// Unique 2-torsion point T_2 = (0, sqrt(b)).
    pub fn two_torsion_point(&self) -> Point {
        Point::new(0, self.field.sqrt(self.b))
    }

    /// Exact point count #E(GF(2^n)) by Artin-Schreier trace scan over all x in GF(2^n).
    pub fn count_points_exact(field: &Gf2Field, a: u64, b: u64) -> u64 {
        let mut count = 2u64; // O and (0, sqrt(b))
        let max_x = 1u64 << field.degree;
        for x in 1..max_x {
            let x2 = field.sq(x);
            let rhs = x ^ a ^ field.mul(b, field.inv(x2));
            if field.trace(rhs) == 0 {
                count += 2;
            }
        }
        count
    }

    /// Fast exact point count via Hasse-interval BSGS (O(2^{n/4}) group ops; returns `Some(#E)`
    /// whenever the surviving candidate order in the Hasse interval is unique).
    pub fn count_points_bsgs(field: &Gf2Field, a: u64, b: u64, seed: u64) -> Option<u64> {
        if field.degree <= 14 {
            return Some(Self::count_points_exact(field, a, b));
        }
        let q = 1u64 << field.degree;
        let bound = (2.0 * (q as f64).sqrt()).floor() as i64;
        let parity_mod4 = if field.trace(a) == 0 { 0u64 } else { 2u64 };
        let dummy = Self {
            id: String::new(),
            field: field.clone(),
            a,
            b,
            r: 1,
            h: 1,
            generator: Point::INF,
            trace_a: field.trace(a),
        };
        let mut rng = SplitMix64::new(seed);
        let mut ops = GroupOps::default();

        // Pick a non-2-torsion random point P.
        let mut pts = Vec::with_capacity(5);
        for _ in 0..256 {
            let x = (rng.next_u64() & field.mask).max(1);
            if let Some(&p) = dummy.points_with_x(x).first() {
                pts.push(p);
                if pts.len() == 5 {
                    break;
                }
            }
        }
        if pts.len() < 3 {
            return None;
        }
        let p0 = pts[0];
        let q0 = dummy.mul(&mut ops, p0, q + 1);
        let m = (((2 * bound + 1) as f64).sqrt().ceil() as i64).max(4);
        let mut baby: std::collections::HashMap<Point, i64> =
            std::collections::HashMap::with_capacity((m as usize) * 2);
        let mut cur = Point::INF;
        for j in 0..m {
            baby.entry(cur).or_insert(j);
            cur = dummy.add(&mut ops, cur, p0);
        }
        let step_m = cur; // [m]P
        let neg_step_m = dummy.neg(step_m);
        let k_max = (bound / m) + 2;

        let mut candidates: Vec<u64> = Vec::new();
        // Positive giant steps: Q0 + i * [m]P = [j]P => t = j - i*m.
        let mut g_pos = q0;
        for i in 0..=k_max {
            if let Some(&j) = baby.get(&g_pos) {
                let t = j - i * m;
                if t.abs() <= bound {
                    let cand = ((q as i64) + 1 - t) as u64;
                    if cand % 4 == parity_mod4 && !candidates.contains(&cand) {
                        candidates.push(cand);
                    }
                }
            }
            g_pos = dummy.add(&mut ops, g_pos, step_m);
        }
        // Negative giant steps: Q0 - i * [m]P = [j]P => t = j + i*m.
        let mut g_neg = dummy.add(&mut ops, q0, neg_step_m);
        for i in 1..=k_max {
            if let Some(&j) = baby.get(&g_neg) {
                let t = j + i * m;
                if t.abs() <= bound {
                    let cand = ((q as i64) + 1 - t) as u64;
                    if cand % 4 == parity_mod4 && !candidates.contains(&cand) {
                        candidates.push(cand);
                    }
                }
            }
            g_neg = dummy.add(&mut ops, g_neg, neg_step_m);
        }

        // Filter candidates against remaining random points.
        for &pk in &pts[1..] {
            candidates.retain(|&n| dummy.mul(&mut ops, pk, n).inf);
            if candidates.len() <= 1 {
                break;
            }
        }
        if candidates.len() == 1 {
            Some(candidates[0])
        } else {
            None
        }
    }

    /// Deterministically generate an ordinary binary curve over GF(2^n) with exact cofactor `target_h`
    /// and prime subgroup order `r` (requiring full `target_h`-coset spread on low abscissae if `require_full_cosets`).
    pub fn generate_synthetic(
        id: &str,
        degree: u32,
        low_terms: &[u32],
        target_h: u64,
        seed: u64,
        require_full_cosets: bool,
    ) -> Self {
        let field = Gf2Field::from_low_terms(degree, low_terms);
        let mut rng = SplitMix64::new(seed);
        // For Tr(a) = 0, 4 | #E; for Tr(a) = 1, 2 || #E (so h = 2, 6, 10, ...).
        let a_candidates: &[u64] = if target_h.is_multiple_of(4) { &[0] } else { &[1] };
        for _attempt in 0..8192 {
            let a = a_candidates[(rng.next_u64() as usize) % a_candidates.len()];
            let b = (rng.next_u64() & field.mask) | 2;
            if b == 0 || b == 1 {
                continue;
            }
            let Some(order) = Self::count_points_bsgs(&field, a, b, rng.next_u64()) else {
                continue;
            };
            if !order.is_multiple_of(target_h) {
                continue;
            }
            let r = order / target_h;
            let hasse_width = (4.0 * ((1u64 << degree) as f64).sqrt()).ceil() as u64;
            if r <= hasse_width || r < 101 || !is_prime_u64(r) || gcd_u64(target_h, r) != 1 {
                continue;
            }
            // Find generator G of order r.
            let mut gen = Point::INF;
            let dummy = Self {
                id: id.to_string(),
                field: field.clone(),
                a,
                b,
                r,
                h: target_h,
                generator: Point::INF,
                trace_a: field.trace(a),
            };
            let mut ops = GroupOps::default();
            for _ in 0..256 {
                let x = (rng.next_u64() & field.mask).max(1);
                if let Some(&p) = dummy.points_with_x(x).first() {
                    let g = dummy.mul(&mut ops, p, target_h);
                    if !g.inf && dummy.mul(&mut ops, g, r).inf {
                        gen = g;
                        break;
                    }
                }
            }
            if gen.inf {
                continue;
            }
            let curve = Self::new(
                id.to_string(),
                degree,
                low_terms,
                a,
                b,
                r,
                target_h,
                gen,
            );
            if require_full_cosets {
                // Verify low-abscissa window hits all `target_h` cofactor classes.
                let mut classes = Vec::new();
                let mut x = 1u64;
                let mut found = 0usize;
                while found < 64 && x <= field.mask {
                    for p in curve.points_with_x(x) {
                        let c = curve.mul(&mut ops, p, r);
                        if !classes.contains(&c) {
                            classes.push(c);
                        }
                    }
                    if !curve.points_with_x(x).is_empty() {
                        found += 1;
                    }
                    x += 1;
                }
                if classes.len() as u64 != target_h {
                    continue;
                }
            }
            return curve;
        }
        panic!("failed to synthesize binary curve {id} deg={degree} h={target_h}");
    }
}

impl CurveGroup for BinaryCurve {
    fn subgroup_order(&self) -> u64 {
        self.r
    }

    fn cofactor(&self) -> u64 {
        self.h
    }

    fn generator(&self) -> Point {
        self.generator
    }

    fn is_on_curve(&self, p: Point) -> bool {
        if p.inf {
            return true;
        }
        let f = &self.field;
        let lhs = f.sq(p.y) ^ f.mul(p.x, p.y);
        let x2 = f.sq(p.x);
        let x3 = f.mul(x2, p.x);
        let rhs = x3 ^ f.mul(self.a, x2) ^ self.b;
        lhs == rhs
    }

    #[inline]
    fn neg(&self, p: Point) -> Point {
        if p.inf {
            p
        } else {
            Point::new(p.x, p.x ^ p.y)
        }
    }

    #[inline]
    fn double(&self, ops: &mut GroupOps, p: Point) -> Point {
        if p.inf || p.x == 0 {
            return Point::INF;
        }
        ops.doubles += 1;
        let f = &self.field;
        let lam = p.x ^ f.mul(p.y, f.inv(p.x));
        let x3 = f.sq(lam) ^ lam ^ self.a;
        let y3 = f.sq(p.x) ^ f.mul(lam ^ 1, x3);
        Point::new(x3, y3)
    }

    #[inline]
    fn add(&self, ops: &mut GroupOps, p: Point, q: Point) -> Point {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if p.y == q.y {
                return self.double(ops, p);
            }
            return Point::INF;
        }
        ops.adds += 1;
        let f = &self.field;
        let lam = f.mul(p.y ^ q.y, f.inv(p.x ^ q.x));
        let x3 = f.sq(lam) ^ lam ^ p.x ^ q.x ^ self.a;
        let y3 = f.mul(lam, p.x ^ x3) ^ x3 ^ p.y;
        Point::new(x3, y3)
    }

    fn points_with_x(&self, x: u64) -> Vec<Point> {
        let f = &self.field;
        if x == 0 {
            return vec![Point::new(0, f.sqrt(self.b))];
        }
        let x2 = f.sq(x);
        let rhs = x ^ self.a ^ f.mul(self.b, f.inv(x2));
        if let Some(z) = f.solve_artin_schreier(rhs) {
            let y1 = f.mul(x, z);
            let y2 = y1 ^ x;
            if y1 <= y2 {
                vec![Point::new(x, y1), Point::new(x, y2)]
            } else {
                vec![Point::new(x, y2), Point::new(x, y1)]
            }
        } else {
            Vec::new()
        }
    }

    fn max_abscissa(&self) -> u64 {
        self.field.mask
    }

    fn is_binary(&self) -> bool {
        true
    }

    fn binary_trace_parity_in_2e(&self, x: u64) -> Option<bool> {
        Some(self.field.trace(x) == self.trace_a)
    }
}

/// Prime-field elliptic curve E / F_p: y^2 = x^3 + a*x + b (mod p), p < 2^62.
#[derive(Clone, Debug)]
pub struct PrimeCurve {
    pub id: String,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub h: u64,
    pub generator: Point,
}

impl PrimeCurve {
    #[allow(clippy::too_many_arguments)]
    pub fn new(id: String, p: u64, a: u64, b: u64, r: u64, h: u64, generator: Point) -> Self {
        let curve = Self {
            id,
            p,
            a: a % p,
            b: b % p,
            r,
            h,
            generator,
        };
        assert!(curve.is_on_curve(generator), "generator not on prime curve {}", curve.id);
        let mut ops = GroupOps::default();
        assert!(
            curve.mul(&mut ops, generator, r).inf,
            "[r]G != O on prime curve {}",
            curve.id
        );
        curve
    }

    #[inline]
    fn add_m(&self, a: u64, b: u64) -> u64 {
        let s = a as u128 + b as u128;
        (s % self.p as u128) as u64
    }

    #[inline]
    fn sub_m(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline]
    fn mul_m(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    fn pow_m(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul_m(res, base);
            }
            base = self.mul_m(base, base);
            exp >>= 1;
        }
        res
    }

    #[inline]
    fn inv_m(&self, a: u64) -> u64 {
        mod_inv_u64(a, self.p)
    }

    fn sqrt_m(&self, n: u64) -> Option<u64> {
        let n = n % self.p;
        if n == 0 {
            return Some(0);
        }
        if self.pow_m(n, (self.p - 1) / 2) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow_m(n, (self.p + 1) / 4));
        }
        // Tonelli-Shanks.
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.pow_m(z, (self.p - 1) / 2) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow_m(z, q);
        let mut t = self.pow_m(n, q);
        let mut r = self.pow_m(n, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut t2 = self.mul_m(t, t);
            while t2 != 1 {
                t2 = self.mul_m(t2, t2);
                i += 1;
            }
            let b = self.pow_m(c, 1u64 << (m - i - 1));
            m = i;
            c = self.mul_m(b, b);
            t = self.mul_m(t, c);
            r = self.mul_m(r, b);
        }
        Some(r)
    }
}

impl CurveGroup for PrimeCurve {
    fn subgroup_order(&self) -> u64 {
        self.r
    }

    fn cofactor(&self) -> u64 {
        self.h
    }

    fn generator(&self) -> Point {
        self.generator
    }

    fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = self.mul_m(pt.y, pt.y);
        let x2 = self.mul_m(pt.x, pt.x);
        let x3 = self.mul_m(x2, pt.x);
        let rhs = self.add_m(self.add_m(x3, self.mul_m(self.a, pt.x)), self.b);
        lhs == rhs
    }

    #[inline]
    fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::new(pt.x, self.p - pt.y)
        }
    }

    #[inline]
    fn double(&self, ops: &mut GroupOps, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            return Point::INF;
        }
        ops.doubles += 1;
        let x2 = self.mul_m(pt.x, pt.x);
        let num = self.add_m(self.mul_m(3, x2), self.a);
        let den = self.add_m(pt.y, pt.y);
        let lam = self.mul_m(num, self.inv_m(den));
        let x3 = self.sub_m(self.sub_m(self.mul_m(lam, lam), pt.x), pt.x);
        let y3 = self.sub_m(self.mul_m(lam, self.sub_m(pt.x, x3)), pt.y);
        Point::new(x3, y3)
    }

    #[inline]
    fn add(&self, ops: &mut GroupOps, p: Point, q: Point) -> Point {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if p.y == q.y {
                return self.double(ops, p);
            }
            return Point::INF;
        }
        ops.adds += 1;
        let num = self.sub_m(q.y, p.y);
        let den = self.sub_m(q.x, p.x);
        let lam = self.mul_m(num, self.inv_m(den));
        let x3 = self.sub_m(self.sub_m(self.mul_m(lam, lam), p.x), q.x);
        let y3 = self.sub_m(self.mul_m(lam, self.sub_m(p.x, x3)), p.y);
        Point::new(x3, y3)
    }

    fn points_with_x(&self, x: u64) -> Vec<Point> {
        let x2 = self.mul_m(x, x);
        let x3 = self.mul_m(x2, x);
        let rhs = self.add_m(self.add_m(x3, self.mul_m(self.a, x)), self.b);
        if let Some(y) = self.sqrt_m(rhs) {
            if y == 0 {
                vec![Point::new(x, 0)]
            } else {
                let ny = self.p - y;
                if y < ny {
                    vec![Point::new(x, y), Point::new(x, ny)]
                } else {
                    vec![Point::new(x, ny), Point::new(x, y)]
                }
            }
        } else {
            Vec::new()
        }
    }

    fn max_abscissa(&self) -> u64 {
        self.p - 1
    }

    fn is_binary(&self) -> bool {
        false
    }

    fn binary_trace_parity_in_2e(&self, _x: u64) -> Option<bool> {
        None
    }
}

/// Modular inverse of `a` mod `m` (m prime, 0 < a < m).
pub fn mod_inv_u64(a: u64, m: u64) -> u64 {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "mod_inv_u64: not invertible ({a} mod {m})");
    if t < 0 {
        (t + m as i128) as u64
    } else {
        t as u64
    }
}
