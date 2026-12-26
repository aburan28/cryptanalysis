//! Deterministic SplitMix64 PRNG, GF(2^n) arithmetic, ordinary binary elliptic curves,
//! exact Semaev S_3 / S_4 evaluators, and exact ground-truth enumeration / MITM classifiers.

use std::collections::HashMap;
use std::time::Instant;

/// SplitMix64 deterministic PRNG (`splitmix64-v1`).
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

    pub fn next_usize(&mut self, bound: usize) -> usize {
        assert!(bound > 0);
        (self.next_u64() as usize) % bound
    }
}

/// Binary extension field GF(2^n) = F_2[t] / (poly), for n <= 20.
#[derive(Clone, Copy, Debug)]
pub struct Gf2n {
    pub n: usize,
    pub poly: u32,
}

impl Gf2n {
    pub fn new(n: usize, poly: u32) -> Self {
        assert!((2..=20).contains(&n));
        assert!((poly >> n) == 1);
        Self { n, poly }
    }

    #[inline]
    pub fn add(&self, a: u32, b: u32) -> u32 {
        a ^ b
    }

    #[inline]
    pub fn mul(&self, mut a: u32, mut b: u32) -> u32 {
        let top = 1u32 << self.n;
        let mut r = 0u32;
        while b != 0 {
            if (b & 1) != 0 {
                r ^= a;
            }
            a <<= 1;
            if (a & top) != 0 {
                a ^= self.poly;
            }
            b >>= 1;
        }
        r
    }

    #[inline]
    pub fn sq(&self, a: u32) -> u32 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u32, mut exp: u32) -> u32 {
        let mut res = 1u32;
        while exp != 0 {
            if (exp & 1) != 0 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }

    pub fn inv(&self, a: u32) -> u32 {
        assert!(a != 0, "inversion of zero in GF(2^n)");
        let exp = (1u32 << self.n) - 2;
        self.pow(a, exp)
    }

    /// Square root in GF(2^n): a^(2^(n-1)).
    pub fn sqrt(&self, a: u32) -> u32 {
        let mut cur = a;
        for _ in 0..(self.n - 1) {
            cur = self.sq(cur);
        }
        cur
    }

    /// Absolute trace Tr_{GF(2^n)/GF(2)}(a).
    pub fn trace(&self, a: u32) -> u8 {
        let mut t = 0u32;
        let mut cur = a;
        for _ in 0..self.n {
            t ^= cur;
            cur = self.sq(cur);
        }
        (t & 1) as u8
    }

    /// Solve z^2 + z = c in GF(2^n) when Tr(c) == 0.
    /// For odd n, the half-trace H(c) = sum_{i=0}^{(n-1)/2} c^(2^(2i)) solves z^2 + z = c.
    pub fn solve_artin_schreier(&self, c: u32) -> Option<u32> {
        if self.trace(c) != 0 {
            return None;
        }
        if self.n % 2 == 1 {
            let mut h = 0u32;
            let mut cur = c;
            for _ in 0..=self.n / 2 {
                h ^= cur;
                cur = self.sq(self.sq(cur));
            }
            debug_assert_eq!(self.sq(h) ^ h, c);
            return Some(h);
        }
        // General fallback for even n via element with Tr(gamma) = 1.
        let gamma = (1u32..(1u32 << self.n))
            .find(|&g| self.trace(g) == 1)
            .expect("trace-1 element exists");
        let mut z = 0u32;
        let mut w = gamma;
        for _ in 1..self.n {
            let mut sum = 0u32;
            let mut cur = c;
            for _ in 0..self.n {
                sum ^= cur;
                cur = self.sq(cur);
            }
            let _ = sum;
            w = self.sq(w);
            z = self.sq(z) ^ self.mul(w, c);
        }
        if (self.sq(z) ^ z) == c {
            Some(z)
        } else {
            // Exhaustive fallback for small even n.
            (0u32..(1u32 << self.n)).find(|&u| (self.sq(u) ^ u) == c)
        }
    }

    /// Check polynomial irreducibility over F_2 by testing gcd(t^(2^d) + t, poly) for d <= n/2.
    pub fn is_irreducible(&self) -> bool {
        let mut t_pow = 2u32; // t
        for d in 1..=self.n / 2 {
            t_pow = self.sq(t_pow); // t^(2^d) mod poly
            let diff = t_pow ^ 2; // t^(2^d) + t mod poly
            if diff == 0 {
                return false;
            }
            if poly_gcd(self.poly, diff) != 1 {
                return false;
            }
            let _ = d;
        }
        // Also check t^(2^n) == t mod poly
        let mut tp = 2u32;
        for _ in 0..self.n {
            tp = self.sq(tp);
        }
        tp == 2
    }
}

fn poly_gcd(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        if a == 0 {
            return b;
        }
        let da = 31 - a.leading_zeros();
        let db = 31 - b.leading_zeros();
        if da < db {
            std::mem::swap(&mut a, &mut b);
        } else {
            a ^= b << (da - db);
        }
    }
    a
}

/// Affine point on an ordinary binary elliptic curve y^2 + x y = x^3 + a x^2 + b.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum BinPoint {
    Inf,
    Affine(u32, u32),
}

/// Ordinary binary elliptic curve E: y^2 + x y = x^3 + a x^2 + b over GF(2^n).
#[derive(Clone, Copy, Debug)]
pub struct BinCurve {
    pub field: Gf2n,
    pub a: u32,
    pub b: u32,
    /// Trace-1 shift gamma so quadratic twist E' has a_twist = a ^ gamma.
    pub twist_gamma: u32,
}

impl BinCurve {
    pub fn new(n: usize, poly: u32, a: u32, b: u32) -> Self {
        let field = Gf2n::new(n, poly);
        assert!(b != 0, "b must be nonzero for ordinary binary curve");
        let twist_gamma = (1u32..(1u32 << n))
            .find(|&g| field.trace(g) == 1)
            .expect("trace-1 element exists");
        Self {
            field,
            a,
            b,
            twist_gamma,
        }
    }

    pub fn twist_curve(&self) -> Self {
        Self {
            field: self.field,
            a: self.a ^ self.twist_gamma,
            b: self.b,
            twist_gamma: self.twist_gamma,
        }
    }

    /// Exact Artin-Schreier trace condition for x in x(E(F_{2^n})):
    /// x == 0 (unique 2-torsion point (0, sqrt(b))) or Tr(x + a + b / x^2) == 0.
    pub fn is_on_curve_x(&self, x: u32) -> bool {
        if x == 0 {
            return true;
        }
        let inv_x2 = self.field.inv(self.field.sq(x));
        let rhs = x ^ self.a ^ self.field.mul(self.b, inv_x2);
        self.field.trace(rhs) == 0
    }

    /// Exact curve equation check: y^2 + x y == x^3 + a x^2 + b.
    pub fn is_on_curve_point(&self, p: BinPoint) -> bool {
        match p {
            BinPoint::Inf => true,
            BinPoint::Affine(x, y) => {
                let lhs = self.field.sq(y) ^ self.field.mul(x, y);
                let x2 = self.field.sq(x);
                let rhs = self.field.mul(x2, x) ^ self.field.mul(self.a, x2) ^ self.b;
                lhs == rhs
            }
        }
    }

    /// Lift x to a canonical point (x, y) on E(F_{2^n}), if it exists.
    pub fn lift_x(&self, x: u32) -> Option<BinPoint> {
        if x == 0 {
            let y = self.field.sqrt(self.b);
            let pt = BinPoint::Affine(0, y);
            debug_assert!(self.is_on_curve_point(pt));
            return Some(pt);
        }
        let inv_x2 = self.field.inv(self.field.sq(x));
        let rhs = x ^ self.a ^ self.field.mul(self.b, inv_x2);
        let z = self.field.solve_artin_schreier(rhs)?;
        let y = self.field.mul(x, z);
        let pt = BinPoint::Affine(x, y);
        debug_assert!(self.is_on_curve_point(pt));
        Some(pt)
    }

    pub fn neg(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => BinPoint::Affine(x, x ^ y),
        }
    }

    pub fn add(&self, p: BinPoint, q: BinPoint) -> BinPoint {
        match (p, q) {
            (BinPoint::Inf, r) | (r, BinPoint::Inf) => r,
            (BinPoint::Affine(x1, y1), BinPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || x1 == 0 {
                        return BinPoint::Inf;
                    }
                    // Point doubling: lambda = x1 + y1 / x1
                    let lam = x1 ^ self.field.mul(y1, self.field.inv(x1));
                    let x3 = self.field.sq(lam) ^ lam ^ self.a;
                    let y3 = self.field.sq(x1) ^ self.field.mul(lam ^ 1, x3);
                    let r = BinPoint::Affine(x3, y3);
                    debug_assert!(self.is_on_curve_point(r));
                    r
                } else {
                    let lam = self.field.mul(y1 ^ y2, self.field.inv(x1 ^ x2));
                    let x3 = self.field.sq(lam) ^ lam ^ x1 ^ x2 ^ self.a;
                    let y3 = self.field.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                    let r = BinPoint::Affine(x3, y3);
                    debug_assert!(self.is_on_curve_point(r));
                    r
                }
            }
        }
    }

    pub fn count_points(&self) -> usize {
        let mut cnt = 2usize; // Inf and (0, sqrt(b))
        for x in 1u32..(1u32 << self.field.n) {
            if self.is_on_curve_x(x) {
                cnt += 2;
            }
        }
        cnt
    }

    /// Exact char-2 Semaev S_3(x1, x2, x3) = (x1^2+x2^2)x3^2 + x1 x2 x3 + x1^2 x2^2 + b.
    pub fn eval_s3(&self, x1: u32, x2: u32, x3: u32) -> u32 {
        let x1_2 = self.field.sq(x1);
        let x2_2 = self.field.sq(x2);
        let x3_2 = self.field.sq(x3);
        let x1x2 = self.field.mul(x1, x2);
        self.field.mul(x1_2 ^ x2_2, x3_2)
            ^ self.field.mul(x1x2, x3)
            ^ self.field.sq(x1x2)
            ^ self.b
    }

    /// Exact char-2 symmetric S_4(x1, x2, x3, x4).
    pub fn eval_s4(&self, x1: u32, x2: u32, x3: u32, x4: u32) -> u32 {
        let s1 = x1 ^ x2 ^ x3 ^ x4;
        let e2 = self.field.mul(x1, x2) ^ self.field.mul(x1, x3) ^ self.field.mul(x2, x3);
        let e3 = self.field.mul(self.field.mul(x1, x2), x3);
        let s3 = e3 ^ self.field.mul(e2, x4);
        let s4 = self.field.mul(e3, x4);
        let s1_2 = self.field.sq(s1);
        let s1_4 = self.field.sq(s1_2);
        let s3_2 = self.field.sq(s3);
        let s3_4 = self.field.sq(s3_2);
        let s4_2 = self.field.sq(s4);
        let b2 = self.field.sq(self.b);
        s3_4 ^ self.field.mul(s1_4, b2)
            ^ self.field.mul(s1_2, s4_2)
            ^ self.field.mul(s3_2, s4)
            ^ self.field.mul(s3_2, self.b)
            ^ self.field.mul(self.field.mul(s1_2, s4), self.b)
    }

    /// Verify that (x1, x2) lifts to on-curve points P1, P2 in E(F_{2^n}) with +-P1 +- P2 == Q.
    pub fn verify_s3_on_curve(&self, x1: u32, x2: u32, q: BinPoint) -> bool {
        let (Some(p1), Some(p2)) = (self.lift_x(x1), self.lift_x(x2)) else {
            return false;
        };
        let cands1 = [p1, self.neg(p1)];
        let cands2 = [p2, self.neg(p2)];
        for a in cands1 {
            for b in cands2 {
                if self.add(a, b) == q {
                    return true;
                }
            }
        }
        false
    }

    /// Verify that (x1, x2, x3) lifts to on-curve points P1, P2, P3 in E(F_{2^n}) with +-P1 +- P2 +- P3 == Q.
    pub fn verify_s4_on_curve(&self, x1: u32, x2: u32, x3: u32, q: BinPoint) -> bool {
        let (Some(p1), Some(p2), Some(p3)) = (self.lift_x(x1), self.lift_x(x2), self.lift_x(x3))
        else {
            return false;
        };
        let c1 = [p1, self.neg(p1)];
        let c2 = [p2, self.neg(p2)];
        let c3 = [p3, self.neg(p3)];
        for a in c1 {
            for b in c2 {
                let ab = self.add(a, b);
                for c in c3 {
                    if self.add(ab, c) == q {
                        return true;
                    }
                }
            }
        }
        false
    }

    /// Solve S_3(x1, x2, z) == 0 for z in GF(2^n) given x1, x2.
    /// Returns all distinct roots z in GF(2^n) (0, 1, or 2 roots).
    pub fn solve_s3_for_z(&self, x1: u32, x2: u32) -> Vec<u32> {
        let s = x1 ^ x2;
        let p = self.field.mul(x1, x2);
        if s == 0 {
            // x1 == x2: equation is x1^2 * z + x1^4 + b = 0
            if x1 == 0 {
                return Vec::new();
            }
            let x1_2 = self.field.sq(x1);
            let z = self.field.mul(self.field.sq(x1_2) ^ self.b, self.field.inv(x1_2));
            return vec![z];
        }
        // s^2 z^2 + p z + p^2 + b = 0.
        if p == 0 {
            // s^2 z^2 = b -> z = sqrt(b) / s
            let z = self.field.mul(self.field.sqrt(self.b), self.field.inv(s));
            return vec![z];
        }
        // Substitute z = (p / s^2) * w:
        // (p^2 / s^2) (w^2 + w) = p^2 + b => w^2 + w = s^2 * (1 + b / p^2).
        let s2 = self.field.sq(s);
        let p2 = self.field.sq(p);
        let c = self.field.mul(s2, 1 ^ self.field.mul(self.b, self.field.inv(p2)));
        let Some(w) = self.field.solve_artin_schreier(c) else {
            return Vec::new();
        };
        let scale = self.field.mul(p, self.field.inv(s2));
        let z1 = self.field.mul(scale, w);
        let z2 = self.field.mul(scale, w ^ 1);
        if z1 == z2 {
            vec![z1]
        } else {
            vec![z1, z2]
        }
    }
}

/// Exact algebraic/curve ground-truth classification for a binary PDP instance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GroundTruthClass {
    SatOnCurve,
    SatTwistOnly,
    UnsatAlgebraic,
}

impl GroundTruthClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            GroundTruthClass::SatOnCurve => "SAT_ON_CURVE",
            GroundTruthClass::SatTwistOnly => "SAT_TWIST_ONLY",
            GroundTruthClass::UnsatAlgebraic => "UNSAT_ALGEBRAIC",
        }
    }

    pub fn is_alg_sat(&self) -> bool {
        !matches!(self, GroundTruthClass::UnsatAlgebraic)
    }

    pub fn is_emem_sat(&self) -> bool {
        matches!(self, GroundTruthClass::SatOnCurve)
    }
}

/// Result of exact MITM / ground-truth enumeration for binary S_3 or S_4.
#[derive(Clone, Debug)]
pub struct BinaryMitmResult {
    pub class: GroundTruthClass,
    pub total_alg_solutions: usize,
    pub on_curve_solutions: usize,
    pub witness_on_curve: Option<Vec<u32>>,
    pub witness_any: Option<Vec<u32>>,
    pub mitm_ops: u64,
    pub wall_ms: f64,
}

/// Exact MITM solver & ground-truth classifier for binary S_3 (m = 2) over V_l = [0, 2^l).
/// Runs in O(2^l) field/root ops by solving S_3(x1, x2, xq) = 0 for x2 given x1 in V_l!
pub fn mitm_classify_s3(curve: &BinCurve, l: usize, xq: u32, require_emem: bool) -> BinaryMitmResult {
    let t0 = Instant::now();
    let sz = 1u32 << l;
    let mut ops = 0u64;
    let mut total_alg = 0usize;
    let mut on_curve = 0usize;
    let mut wit_on: Option<Vec<u32>> = None;
    let mut wit_any: Option<Vec<u32>> = None;

    for x1 in 0..sz {
        if require_emem && !curve.is_on_curve_x(x1) {
            continue;
        }
        ops += 1;
        let roots = curve.solve_s3_for_z(x1, xq);
        for x2 in roots {
            if x2 < sz {
                if require_emem && !curve.is_on_curve_x(x2) {
                    continue;
                }
                total_alg += 1;
                if wit_any.is_none() {
                    wit_any = Some(vec![x1, x2]);
                }
                if curve.is_on_curve_x(x1) && curve.is_on_curve_x(x2) {
                    on_curve += 1;
                    if wit_on.is_none() {
                        wit_on = Some(vec![x1, x2]);
                    }
                }
            }
        }
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let class = if on_curve > 0 {
        GroundTruthClass::SatOnCurve
    } else if total_alg > 0 {
        GroundTruthClass::SatTwistOnly
    } else {
        GroundTruthClass::UnsatAlgebraic
    };
    BinaryMitmResult {
        class,
        total_alg_solutions: total_alg,
        on_curve_solutions: on_curve,
        witness_on_curve: wit_on,
        witness_any: wit_any,
        mitm_ops: ops,
        wall_ms,
    }
}

/// Exact MITM solver & ground-truth classifier for binary chained S_4 (m = 3):
/// S_3(x1, x2, z) = 0, S_3(z, x3, xq) = 0, x1, x2, x3 in V_l = [0, 2^l), z in GF(2^n).
/// Builds a hash table of z-values reachable from (x3, xq) (size O(2^l)) and scans (x1, x2) in O(2^(2l))!
pub fn mitm_classify_s4(
    curve: &BinCurve,
    l: usize,
    xq: u32,
    require_emem: bool,
    sym_ordered: bool,
) -> BinaryMitmResult {
    let t0 = Instant::now();
    let sz = 1u32 << l;
    let mut ops = 0u64;

    // Right side: map z -> list of x3 in V_l such that S_3(z, x3, xq) = 0.
    let mut right_map: HashMap<u32, Vec<u32>> = HashMap::with_capacity(1 << (l + 1));
    for x3 in 0..sz {
        if require_emem && !curve.is_on_curve_x(x3) {
            continue;
        }
        ops += 1;
        for z in curve.solve_s3_for_z(x3, xq) {
            right_map.entry(z).or_default().push(x3);
        }
    }

    let mut total_alg = 0usize;
    let mut on_curve = 0usize;
    let mut wit_on: Option<Vec<u32>> = None;
    let mut wit_any: Option<Vec<u32>> = None;

    for x1 in 0..sz {
        if require_emem && !curve.is_on_curve_x(x1) {
            continue;
        }
        let x2_start = if sym_ordered { x1 } else { 0 };
        for x2 in x2_start..sz {
            if require_emem && !curve.is_on_curve_x(x2) {
                continue;
            }
            ops += 1;
            for z in curve.solve_s3_for_z(x1, x2) {
                if let Some(x3_list) = right_map.get(&z) {
                    for &x3 in x3_list {
                        if sym_ordered && x3 < x2 {
                            continue;
                        }
                        total_alg += 1;
                        if wit_any.is_none() {
                            wit_any = Some(vec![x1, x2, x3, z]);
                        }
                        if curve.is_on_curve_x(x1)
                            && curve.is_on_curve_x(x2)
                            && curve.is_on_curve_x(x3)
                        {
                            on_curve += 1;
                            if wit_on.is_none() {
                                wit_on = Some(vec![x1, x2, x3, z]);
                            }
                        }
                    }
                }
            }
        }
    }

    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let class = if on_curve > 0 {
        GroundTruthClass::SatOnCurve
    } else if total_alg > 0 {
        GroundTruthClass::SatTwistOnly
    } else {
        GroundTruthClass::UnsatAlgebraic
    };
    BinaryMitmResult {
        class,
        total_alg_solutions: total_alg,
        on_curve_solutions: on_curve,
        witness_on_curve: wit_on,
        witness_any: wit_any,
        mitm_ops: ops,
        wall_ms,
    }
}
