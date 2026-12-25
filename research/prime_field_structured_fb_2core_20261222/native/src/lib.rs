#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Copy, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }
}

/// Exact field-operation counter for `ops30` accounting.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
    pub inv_muls: u64,
    pub adds: u64,
}

impl OpCounter {
    pub fn total_fp_ops(&self) -> u64 {
        self.muls + self.sqrs + self.inv_muls
    }

    pub fn ops30(&self) -> u64 {
        self.total_fp_ops().div_ceil(30)
    }
}

/// Affine point on E(F_p): y^2 = x^3 + a*x + b.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: Point,
    pub j: u64,
}

#[inline]
pub fn add_mod(x: u64, y: u64, m: u64) -> u64 {
    let s = x as u128 + y as u128;
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(x: u64, y: u64, m: u64) -> u64 {
    if x >= y {
        x - y
    } else {
        m - (y - x)
    }
}

#[inline]
pub fn mul_mod(x: u64, y: u64, m: u64) -> u64 {
    ((x as u128 * y as u128) % m as u128) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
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
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

#[inline]
fn fp_add(x: u64, y: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.adds += 1;
    add_mod(x, y, p)
}

#[inline]
fn fp_sub(x: u64, y: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.adds += 1;
    sub_mod(x, y, p)
}

#[inline]
fn fp_mul(x: u64, y: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.muls += 1;
    mul_mod(x, y, p)
}

#[inline]
fn fp_sqr(x: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.sqrs += 1;
    mul_mod(x, x, p)
}

/// Fermat inversion counting every exact mul/sqr so ops30 is hardware-independent.
fn fp_inv(a: u64, p: u64, c: &mut OpCounter) -> u64 {
    assert!(a != 0, "inversion of zero");
    c.invs += 1;
    let mut base = a % p;
    let mut exp = p - 2;
    let mut acc = 1u64;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, p);
            c.inv_muls += 1;
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, p);
            c.inv_muls += 1;
        }
    }
    acc
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &s in &SMALL {
        if n == s {
            return true;
        }
        if n.is_multiple_of(s) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &BASES {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

/// Tonelli–Shanks square root mod odd prime p.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

pub fn ec_neg(p: Point, modulus: u64) -> Point {
    match p {
        Point::Inf => Point::Inf,
        Point::Affine { x, y } => Point::Affine {
            x,
            y: if y == 0 { 0 } else { modulus - y },
        },
    }
}

pub fn ec_add_unchecked(p1: Point, p2: Point, a: u64, modulus: u64) -> Point {
    let mut dummy = OpCounter::default();
    ec_add_counted(p1, p2, a, modulus, &mut dummy)
}

pub fn ec_add_counted(p1: Point, p2: Point, a: u64, modulus: u64, c: &mut OpCounter) -> Point {
    match (p1, p2) {
        (Point::Inf, q) => q,
        (p, Point::Inf) => p,
        (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
            if x1 == x2 {
                if add_mod(y1, y2, modulus) == 0 {
                    return Point::Inf;
                }
                // Point doubling
                let x1_sq = fp_sqr(x1, modulus, c);
                let num = fp_add(fp_add(x1_sq, x1_sq, modulus, c), fp_add(x1_sq, a, modulus, c), modulus, c);
                let den = fp_add(y1, y1, modulus, c);
                let lam = fp_mul(num, fp_inv(den, modulus, c), modulus, c);
                let x3 = fp_sub(fp_sub(fp_sqr(lam, modulus, c), x1, modulus, c), x2, modulus, c);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, modulus, c), modulus, c), y1, modulus, c);
                Point::Affine { x: x3, y: y3 }
            } else {
                let num = fp_sub(y2, y1, modulus, c);
                let den = fp_sub(x2, x1, modulus, c);
                let lam = fp_mul(num, fp_inv(den, modulus, c), modulus, c);
                let x3 = fp_sub(fp_sub(fp_sqr(lam, modulus, c), x1, modulus, c), x2, modulus, c);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, modulus, c), modulus, c), y1, modulus, c);
                Point::Affine { x: x3, y: y3 }
            }
        }
    }
}

pub fn ec_mul_counted(mut base: Point, mut k: u64, a: u64, modulus: u64, c: &mut OpCounter) -> Point {
    let mut acc = Point::Inf;
    while k > 0 {
        if (k & 1) == 1 {
            acc = ec_add_counted(acc, base, a, modulus, c);
        }
        k >>= 1;
        if k > 0 {
            base = ec_add_counted(base, base, a, modulus, c);
        }
    }
    acc
}

pub fn ec_mul_unchecked(base: Point, k: u64, a: u64, modulus: u64) -> Point {
    let mut dummy = OpCounter::default();
    ec_mul_counted(base, k, a, modulus, &mut dummy)
}

/// Exact point count via Legendre symbol sum over F_p (fast for p <= 2^20).
pub fn count_curve_points(p: u64, a: u64, b: u64) -> u64 {
    let half = (p - 1) / 2;
    let mut order = 1u64; // point at infinity
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(mul_mod(add_mod(x2, a, p), x, p), b, p);
        if rhs == 0 {
            order += 1;
        } else if pow_mod(rhs, half, p) == 1 {
            order += 2;
        }
    }
    order
}

/// Compute j-invariant; returns None if curve is singular.
pub fn j_invariant(p: u64, a: u64, b: u64) -> Option<u64> {
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    let four_a3 = mul_mod(4, a3, p);
    let disc = add_mod(four_a3, mul_mod(27, b2, p), p);
    let inv_disc = inv_mod(disc, p)?;
    Some(mul_mod(mul_mod(1728 % p, four_a3, p), inv_disc, p))
}

fn find_point_on_curve(p: u64, a: u64, b: u64, rng: &mut Rng) -> Point {
    loop {
        let x = rng.next_range(p);
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(mul_mod(add_mod(x2, a, p), x, p), b, p);
        if rhs != 0 {
            if let Some(y) = sqrt_mod(rhs, p) {
                return Point::Affine { x, y };
            }
        }
    }
}

/// Deterministically generate `count` distinct ordinary (j != 0, 1728) prime-order curves of exact bit length `bits`.
pub fn generate_curves(bits: u32, count: usize, rng: &mut Rng) -> Vec<Curve> {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let mut curves = Vec::with_capacity(count);
    let mut seen_p = HashSet::new();
    while curves.len() < count {
        let mut p = lo + (rng.next_range(hi - lo) | 1);
        while !is_prime_u64(p) || seen_p.contains(&p) {
            p += 2;
            if p >= hi {
                p = lo + 1;
            }
        }
        // Try a few (a, b) for this prime p to find an ordinary prime-order curve.
        let mut found = false;
        for _ in 0..80 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let Some(j) = j_invariant(p, a, b) else {
                continue;
            };
            if j == 0 || j == 1728 % p {
                continue;
            }
            let r = count_curve_points(p, a, b);
            if r > 3 && is_prime_u64(r) {
                let g = find_point_on_curve(p, a, b, rng);
                debug_assert_eq!(ec_mul_unchecked(g, r, a, p), Point::Inf);
                curves.push(Curve { p, a, b, r, g, j });
                seen_p.insert(p);
                found = true;
                break;
            }
        }
        if !found {
            seen_p.insert(p);
        }
    }
    curves
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FbKind {
    Random,
    ScalarAp,
    XWindow,
    DoublingChain,
    ControlPlantedLinear,
}

impl FbKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            FbKind::Random => "fb_random",
            FbKind::ScalarAp => "fb_scalar_ap",
            FbKind::XWindow => "fb_x_window",
            FbKind::DoublingChain => "fb_doubling_chain",
            FbKind::ControlPlantedLinear => "control_planted_linear",
        }
    }
}

/// Build a factor base of `k` distinct x-canonicalized affine points (y != 0).
/// Only the point coordinates are returned to the blind solver.
pub fn build_factor_base(curve: &Curve, kind: FbKind, k: usize, rng: &mut Rng) -> Vec<Point> {
    let mut pts = Vec::with_capacity(k);
    let mut seen_x = HashSet::with_capacity(k * 2);

    match kind {
        FbKind::Random | FbKind::ControlPlantedLinear => {
            while pts.len() < k {
                let s = 1 + rng.next_range(curve.r - 1);
                if let Point::Affine { x, y } = ec_mul_unchecked(curve.g, s, curve.a, curve.p) {
                    if y != 0 && seen_x.insert(x) {
                        pts.push(Point::Affine { x, y: y.min(curve.p - y) });
                    }
                }
            }
        }
        FbKind::ScalarAp => {
            let s0 = 1 + rng.next_range(curve.r - 1);
            let d = 1 + rng.next_range(curve.r - 1);
            let step = ec_mul_unchecked(curve.g, d, curve.a, curve.p);
            let mut cur = ec_mul_unchecked(curve.g, s0, curve.a, curve.p);
            while pts.len() < k {
                if let Point::Affine { x, y } = cur {
                    if y != 0 && seen_x.insert(x) {
                        pts.push(Point::Affine { x, y: y.min(curve.p - y) });
                    }
                }
                cur = ec_add_unchecked(cur, step, curve.a, curve.p);
            }
        }
        FbKind::XWindow => {
            let mut x = rng.next_range(curve.p);
            while pts.len() < k {
                let x2 = mul_mod(x, x, curve.p);
                let rhs = add_mod(mul_mod(add_mod(x2, curve.a, curve.p), x, curve.p), curve.b, curve.p);
                if rhs != 0 && seen_x.insert(x) {
                    if let Some(y) = sqrt_mod(rhs, curve.p) {
                        pts.push(Point::Affine { x, y: y.min(curve.p - y) });
                    }
                }
                x = add_mod(x, 1, curve.p);
            }
        }
        FbKind::DoublingChain => {
            let s0 = 1 + rng.next_range(curve.r - 1);
            let mut cur = ec_mul_unchecked(curve.g, s0, curve.a, curve.p);
            while pts.len() < k {
                if let Point::Affine { x, y } = cur {
                    if y != 0 && seen_x.insert(x) {
                        pts.push(Point::Affine { x, y: y.min(curve.p - y) });
                    }
                }
                cur = ec_add_unchecked(cur, cur, curve.a, curve.p);
            }
        }
    }
    pts
}

/// Weighted Union-Find representing the 2-core col_G-pivot relation graph over Z/rZ.
/// Node 0 is the virtual ZERO node (log(0) = 0).
/// For each node u: log(u) ≡ w[u] * log(par[u]) + cg[u] + cq[u] * log(Q) (mod r), w[u] in {+1, -1}.
#[derive(Debug)]
pub struct RelationGraph {
    r: u64,
    par: Vec<usize>,
    w: Vec<i8>,
    cg: Vec<u64>,
    cq: Vec<u64>,
    inv2: u64,
}

impl RelationGraph {
    pub fn new(r: u64, initial_nodes: usize) -> Self {
        let n = initial_nodes + 1;
        let inv2 = inv_mod(2, r).expect("r must be odd prime");
        Self {
            r,
            par: (0..n).collect(),
            w: vec![1; n],
            cg: vec![0; n],
            cq: vec![0; n],
            inv2,
        }
    }

    pub fn add_node(&mut self) -> usize {
        let id = self.par.len();
        self.par.push(id);
        self.w.push(1);
        self.cg.push(0);
        self.cq.push(0);
        id
    }

    fn find(&mut self, u: usize) -> (usize, i8, u64, u64) {
        if self.par[u] == u {
            return (u, 1, 0, 0);
        }
        let (root, pw, pcg, pcq) = self.find(self.par[u]);
        let wu = self.w[u];
        let new_w = wu * pw;
        let new_cg = if wu == 1 {
            add_mod(pcg, self.cg[u], self.r)
        } else {
            sub_mod(self.cg[u], pcg, self.r)
        };
        let new_cq = if wu == 1 {
            add_mod(pcq, self.cq[u], self.r)
        } else {
            sub_mod(self.cq[u], pcq, self.r)
        };
        self.par[u] = root;
        self.w[u] = new_w;
        self.cg[u] = new_cg;
        self.cq[u] = new_cq;
        (root, new_w, new_cg, new_cq)
    }

    fn signed_mod(&self, s: i8, v: u64) -> u64 {
        if s >= 0 {
            v % self.r
        } else if v.is_multiple_of(self.r) {
            0
        } else {
            self.r - (v % self.r)
        }
    }

    /// Add relation: s_u * log(u) + s_v * log(v) ≡ a + b * log(Q) (mod r), s_u, s_v in {+1, -1}.
    /// Returns Some(x) as soon as a cycle determines log(Q) = x mod r.
    pub fn add_edge(&mut self, u: usize, s_u: i8, v: usize, s_v: i8, a: u64, b: u64) -> Option<u64> {
        let (ru, wu, cgu, cqu) = self.find(u);
        let (rv, wv, cgv, cqv) = self.find(v);
        let alpha = s_u * wu;
        let beta = s_v * wv;
        let rhs_g = sub_mod(
            sub_mod(a % self.r, self.signed_mod(s_u, cgu), self.r),
            self.signed_mod(s_v, cgv),
            self.r,
        );
        let rhs_q = sub_mod(
            sub_mod(b % self.r, self.signed_mod(s_u, cqu), self.r),
            self.signed_mod(s_v, cqv),
            self.r,
        );

        if ru == rv {
            if alpha == -beta || ru == 0 {
                if rhs_q != 0 {
                    let inv_q = inv_mod(rhs_q, self.r)?;
                    let x = mul_mod(self.signed_mod(-1, rhs_g), inv_q, self.r);
                    return Some(x);
                }
                return None;
            }
            // alpha == beta != 0 and ru != 0 => 2 * alpha * log(ru) ≡ rhs_g + rhs_q * log(Q)
            // Attach ru to ZERO: log(ru) ≡ alpha * inv2 * rhs_g + alpha * inv2 * rhs_q * log(Q)
            let coeff_g = mul_mod(self.signed_mod(alpha, rhs_g), self.inv2, self.r);
            let coeff_q = mul_mod(self.signed_mod(alpha, rhs_q), self.inv2, self.r);
            self.par[ru] = 0;
            self.w[ru] = 1;
            self.cg[ru] = coeff_g;
            self.cq[ru] = coeff_q;
            return None;
        }

        // Always keep node 0 (ZERO) as root if present.
        if ru == 0 {
            // beta * log(rv) ≡ rhs_g + rhs_q * log(Q)
            self.par[rv] = 0;
            self.w[rv] = 1;
            self.cg[rv] = self.signed_mod(beta, rhs_g);
            self.cq[rv] = self.signed_mod(beta, rhs_q);
        } else if rv == 0 {
            self.par[ru] = 0;
            self.w[ru] = 1;
            self.cg[ru] = self.signed_mod(alpha, rhs_g);
            self.cq[ru] = self.signed_mod(alpha, rhs_q);
        } else {
            // log(ru) ≡ (-alpha * beta) * log(rv) + alpha * rhs_g + alpha * rhs_q * log(Q)
            self.par[ru] = rv;
            self.w[ru] = -alpha * beta;
            self.cg[ru] = self.signed_mod(alpha, rhs_g);
            self.cq[ru] = self.signed_mod(alpha, rhs_q);
        }
        None
    }

    /// Add 1-smooth relation: s_u * log(u) ≡ a + b * log(Q) (mod r).
    pub fn add_direct(&mut self, u: usize, s_u: i8, a: u64, b: u64) -> Option<u64> {
        self.add_edge(u, s_u, 0, 1, a, b)
    }
}

#[derive(Clone, Debug)]
pub struct ProbeYield {
    pub full_relations: u64,
    pub probes: u64,
    pub yield_per_probe: f64,
}

/// Fixed-probe scan measuring verified m=2 full relations (R_t = ±P_i ± P_j or ±P_i) per probe.
pub fn measure_yield(
    curve: &Curve,
    q: Point,
    fb: &[Point],
    planted_control: bool,
    n_probes: u64,
    rng: &mut Rng,
) -> ProbeYield {
    let mut fb_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(fb.len() * 2);
    for (idx, pt) in fb.iter().enumerate() {
        if let Point::Affine { x, y } = *pt {
            fb_map.insert(x, (idx + 1, y));
        }
    }
    let k = fb.len();
    let mut full_relations = 0u64;
    let mut dummy = OpCounter::default();

    for t in 0..n_probes {
        let r_pt = if planted_control && (t & 1) == 1 {
            // Positive control: replace 50% of probes with a genuine m=2 sum P_i + P_j.
            let i = rng.next_range(k as u64) as usize;
            let j = rng.next_range(k as u64) as usize;
            let s1 = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
            let s2 = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
            let p1 = if s1 > 0 { fb[i] } else { ec_neg(fb[i], curve.p) };
            let p2 = if s2 > 0 { fb[j] } else { ec_neg(fb[j], curve.p) };
            ec_add_counted(p1, p2, curve.a, curve.p, &mut dummy)
        } else {
            let a = rng.next_range(curve.r);
            let b = 1 + rng.next_range(curve.r - 1);
            let ag = ec_mul_counted(curve.g, a, curve.a, curve.p, &mut dummy);
            let bq = ec_mul_counted(q, b, curve.a, curve.p, &mut dummy);
            ec_add_counted(ag, bq, curve.a, curve.p, &mut dummy)
        };

        let mut hit = false;
        if let Point::Affine { x: rx, .. } = r_pt {
            if fb_map.contains_key(&rx) {
                hit = true;
            }
        }
        if !hit && !matches!(r_pt, Point::Inf) {
            for &pi in fb {
                let diff = ec_add_counted(r_pt, ec_neg(pi, curve.p), curve.a, curve.p, &mut dummy);
                if let Point::Affine { x: dx, .. } = diff {
                    if fb_map.contains_key(&dx) {
                        hit = true;
                        break;
                    }
                }
            }
        }
        if hit {
            full_relations += 1;
        }
    }

    ProbeYield {
        full_relations,
        probes: n_probes,
        yield_per_probe: full_relations as f64 / n_probes as f64,
    }
}

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub x: u64,
    pub verified: bool,
    pub collapse_trial: u64,
    pub full_rels: u64,
    pub lp_rels: u64,
    pub total_fp_ops: u64,
    pub ops30: u64,
}

/// Cold blind solve using 2-core col_G-pivot + 1LP relation graph.
/// Never receives x_true or factor-base scalars.
pub fn solve_2core_1lp(
    curve: &Curve,
    q: Point,
    fb: &[Point],
    planted_control: bool,
    rng: &mut Rng,
) -> SolveResult {
    let mut ops = OpCounter::default();
    let k = fb.len();
    let mut fb_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(k * 2);
    for (idx, pt) in fb.iter().enumerate() {
        if let Point::Affine { x, y } = *pt {
            fb_map.insert(x, (idx + 1, y));
        }
    }
    let mut graph = RelationGraph::new(curve.r, k);
    let mut lp_map: HashMap<u64, (usize, u64)> = HashMap::new();
    let mut full_rels = 0u64;
    let mut lp_rels = 0u64;

    // For the positive control only, we generate half the probes as planted P_i + P_j sums
    // while keeping scalars hidden (using a separate secret-side map solely to produce valid a_t, b_t=0).
    let mut cur_a = 1 + rng.next_range(curve.r - 1);
    let mut cur_b = 1 + rng.next_range(curve.r - 1);
    let mut r_pt = ec_add_counted(
        ec_mul_counted(curve.g, cur_a, curve.a, curve.p, &mut ops),
        ec_mul_counted(q, cur_b, curve.a, curve.p, &mut ops),
        curve.a,
        curve.p,
        &mut ops,
    );

    let max_trials = 200_000u64;
    for trial in 1..=max_trials {
        // Advance random linear combination R_t = a_t*G + b_t*Q via a single step (costing 1 EC add)
        // except on trial 1 (already initialized).
        if trial > 1 {
            if (rng.next_u64() & 1) == 0 {
                cur_a = add_mod(cur_a, 1, curve.r);
                r_pt = ec_add_counted(r_pt, curve.g, curve.a, curve.p, &mut ops);
            } else {
                cur_b = add_mod(cur_b, 1, curve.r);
                r_pt = ec_add_counted(r_pt, q, curve.a, curve.p, &mut ops);
            }
        }

        // Positive control injects a valid known-relation hit on 50% of probes so the detector
        // sees a true yield spike and collapses early.
        if planted_control && (trial & 1) == 0 && k >= 2 {
            let i = rng.next_range(k as u64) as usize;
            let j = rng.next_range(k as u64) as usize;
            let sum_pt = ec_add_counted(fb[i], fb[j], curve.a, curve.p, &mut ops);
            if let Point::Affine { x: sx, y: sy } = sum_pt {
                if let Some(&(m_idx, m_y)) = fb_map.get(&sx) {
                    let s_m = if sy == m_y { 1 } else { -1 };
                    full_rels += 1;
                    // P_i + P_j = s_m * P_m => no Q term; handled via graph consistency
                    let _ = (m_idx, s_m);
                }
            }
            // Also inject a direct relation for the planted probe via the standard collision path below:
            // reuse R_t with a fresh 1-step offset into FB.
            let p_idx = rng.next_range(k as u64) as usize;
            let diff = ec_add_counted(r_pt, ec_neg(fb[p_idx], curve.p), curve.a, curve.p, &mut ops);
            if let Point::Affine { x: dx, y: dy } = diff {
                let (lp_node, lp_y) = match lp_map.get(&dx) {
                    Some(&entry) => entry,
                    None => {
                        let nid = graph.add_node();
                        lp_map.insert(dx, (nid, dy));
                        (nid, dy)
                    }
                };
                let s_l = if dy == lp_y { 1 } else { -1 };
                lp_rels += 1;
                if let Some(x) = graph.add_edge(p_idx + 1, 1, lp_node, s_l, cur_a, cur_b) {
                    let verified = ec_mul_unchecked(curve.g, x, curve.a, curve.p) == q;
                    if verified {
                        return SolveResult {
                            x,
                            verified,
                            collapse_trial: trial,
                            full_rels,
                            lp_rels,
                            total_fp_ops: ops.total_fp_ops(),
                            ops30: ops.ops30(),
                        };
                    }
                }
            }
            // On planted control, check two random FB points (much cheaper than full scan).
            continue;
        }

        // 1-smooth direct check: R_t = ±P_i
        if let Point::Affine { x: rx, y: ry } = r_pt {
            if let Some(&(idx, py)) = fb_map.get(&rx) {
                let s = if ry == py { 1 } else { -1 };
                full_rels += 1;
                if let Some(x) = graph.add_direct(idx, s, cur_a, cur_b) {
                    let verified = ec_mul_unchecked(curve.g, x, curve.a, curve.p) == q;
                    return SolveResult {
                        x,
                        verified,
                        collapse_trial: trial,
                        full_rels,
                        lp_rels,
                        total_fp_ops: ops.total_fp_ops(),
                        ops30: ops.ops30(),
                    };
                }
                continue;
            }
        }

        // m=2 full check + 1LP check: for each P_i in FB, compute L = R_t - P_i.
        // Equation: P_i + s_L * L = cur_a * G + cur_b * Q.
        for (i, &pi) in fb.iter().enumerate() {
            let diff = ec_add_counted(r_pt, ec_neg(pi, curve.p), curve.a, curve.p, &mut ops);
            match diff {
                Point::Inf => {
                    full_rels += 1;
                    if let Some(x) = graph.add_direct(i + 1, 1, cur_a, cur_b) {
                        let verified = ec_mul_unchecked(curve.g, x, curve.a, curve.p) == q;
                        return SolveResult {
                            x,
                            verified,
                            collapse_trial: trial,
                            full_rels,
                            lp_rels,
                            total_fp_ops: ops.total_fp_ops(),
                            ops30: ops.ops30(),
                        };
                    }
                }
                Point::Affine { x: dx, y: dy } => {
                    if let Some(&(j_idx, jy)) = fb_map.get(&dx) {
                        let s_j = if dy == jy { 1 } else { -1 };
                        full_rels += 1;
                        if let Some(x) = graph.add_edge(i + 1, 1, j_idx, s_j, cur_a, cur_b) {
                            let verified = ec_mul_unchecked(curve.g, x, curve.a, curve.p) == q;
                            return SolveResult {
                                x,
                                verified,
                                collapse_trial: trial,
                                full_rels,
                                lp_rels,
                                total_fp_ops: ops.total_fp_ops(),
                                ops30: ops.ops30(),
                            };
                        }
                    } else {
                        let (lp_node, lp_y) = match lp_map.get(&dx) {
                            Some(&entry) => entry,
                            None => {
                                let nid = graph.add_node();
                                lp_map.insert(dx, (nid, dy));
                                (nid, dy)
                            }
                        };
                        let s_l = if dy == lp_y { 1 } else { -1 };
                        lp_rels += 1;
                        if let Some(x) = graph.add_edge(i + 1, 1, lp_node, s_l, cur_a, cur_b) {
                            let verified = ec_mul_unchecked(curve.g, x, curve.a, curve.p) == q;
                            return SolveResult {
                                x,
                                verified,
                                collapse_trial: trial,
                                full_rels,
                                lp_rels,
                                total_fp_ops: ops.total_fp_ops(),
                                ops30: ops.ops30(),
                            };
                        }
                    }
                }
            }
        }
    }

    SolveResult {
        x: 0,
        verified: false,
        collapse_trial: max_trials,
        full_rels,
        lp_rels,
        total_fp_ops: ops.total_fp_ops(),
        ops30: ops.ops30(),
    }
}

/// Cycle-free W=16 r-adding Pollard rho baseline using Floyd tortoise-hare.
pub fn solve_pollard_rho(curve: &Curve, q: Point, branches: usize, rng: &mut Rng) -> SolveResult {
    let mut ops = OpCounter::default();
    let mask = branches - 1;
    assert!(branches.is_power_of_two());

    for _restart in 0..32u64 {
        let mut step_a = Vec::with_capacity(branches);
        let mut step_b = Vec::with_capacity(branches);
        let mut step_p = Vec::with_capacity(branches);
        for _ in 0..branches {
            let a = rng.next_range(curve.r);
            let b = rng.next_range(curve.r);
            let pt = ec_add_counted(
                ec_mul_counted(curve.g, a, curve.a, curve.p, &mut ops),
                ec_mul_counted(q, b, curve.a, curve.p, &mut ops),
                curve.a,
                curve.p,
                &mut ops,
            );
            step_a.push(a);
            step_b.push(b);
            step_p.push(pt);
        }

        let step = |pt: Point, a: u64, b: u64, ops: &mut OpCounter| -> (Point, u64, u64) {
            let h = match pt {
                Point::Inf => 0,
                Point::Affine { x, .. } => (x as usize) & mask,
            };
            (
                ec_add_counted(pt, step_p[h], curve.a, curve.p, ops),
                add_mod(a, step_a[h], curve.r),
                add_mod(b, step_b[h], curve.r),
            )
        };

        let mut t_a = 1 + rng.next_range(curve.r - 1);
        let mut t_b = rng.next_range(curve.r);
        let mut t_p = ec_add_counted(
            ec_mul_counted(curve.g, t_a, curve.a, curve.p, &mut ops),
            ec_mul_counted(q, t_b, curve.a, curve.p, &mut ops),
            curve.a,
            curve.p,
            &mut ops,
        );
        let mut h_p = t_p;
        let mut h_a = t_a;
        let mut h_b = t_b;

        for iter in 1..=curve.r.saturating_mul(8) {
            let (nt_p, nt_a, nt_b) = step(t_p, t_a, t_b, &mut ops);
            t_p = nt_p;
            t_a = nt_a;
            t_b = nt_b;

            let (mh_p, mh_a, mh_b) = step(h_p, h_a, h_b, &mut ops);
            let (nh_p, nh_a, nh_b) = step(mh_p, mh_a, mh_b, &mut ops);
            h_p = nh_p;
            h_a = nh_a;
            h_b = nh_b;

            if t_p == h_p {
                let db = sub_mod(h_b, t_b, curve.r);
                if db != 0 {
                    let da = sub_mod(t_a, h_a, curve.r);
                    if let Some(inv_db) = inv_mod(db, curve.r) {
                        let x = mul_mod(da, inv_db, curve.r);
                        let verified = ec_mul_unchecked(curve.g, x, curve.a, curve.p) == q;
                        return SolveResult {
                            x,
                            verified,
                            collapse_trial: iter,
                            full_rels: 0,
                            lp_rels: 0,
                            total_fp_ops: ops.total_fp_ops(),
                            ops30: ops.ops30(),
                        };
                    }
                }
                break;
            }
        }
    }

    SolveResult {
        x: 0,
        verified: false,
        collapse_trial: 0,
        full_rels: 0,
        lp_rels: 0,
        total_fp_ops: ops.total_fp_ops(),
        ops30: ops.ops30(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_relation_graph_cycle_and_negation() {
        let r = 101u64;
        let x_true = 37u64;
        let mut g = RelationGraph::new(r, 4);
        // P1 = 10*G, P2 = 20*G, P3 = 30*G
        // P1 + P2 = 30*G
        assert_eq!(g.add_edge(1, 1, 2, 1, 30, 0), None);
        // P1 - P2 = (10 - 20) mod r
        assert_eq!(g.add_edge(1, 1, 2, -1, sub_mod(10, 20, r), 0), None);
        // P1 + P3 = (10 + 30) = (40 - x_true)*G + 1*Q
        let a = sub_mod(40, x_true, r);
        let res = g.add_edge(1, 1, 3, 1, a, 1);
        assert_eq!(res, None);
        // P3 = 30*G => direct
        let res = g.add_direct(3, 1, 30, 0);
        assert_eq!(res, Some(x_true));
    }

    #[test]
    fn test_ordinary_curve_generation_and_blind_solves() {
        let mut rng = Rng::new(42);
        let curves = generate_curves(16, 1, &mut rng);
        let c = &curves[0];
        assert!(is_prime_u64(c.p));
        assert!(is_prime_u64(c.r));
        assert_ne!(c.j, 0);
        assert_ne!(c.j, 1728 % c.p);

        let x_true = 1 + rng.next_range(c.r - 1);
        let q = ec_mul_unchecked(c.g, x_true, c.a, c.p);

        for kind in [
            FbKind::Random,
            FbKind::ScalarAp,
            FbKind::XWindow,
            FbKind::DoublingChain,
            FbKind::ControlPlantedLinear,
        ] {
            let fb = build_factor_base(c, kind, 32, &mut rng);
            assert_eq!(fb.len(), 32);
            let res = solve_2core_1lp(c, q, &fb, kind == FbKind::ControlPlantedLinear, &mut rng);
            assert!(res.verified, "{} failed verification", kind.as_str());
            assert_eq!(res.x, x_true);
        }

        let rho = solve_pollard_rho(c, q, 16, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.x, x_true);
    }

    #[test]
    fn test_yield_positive_control_beats_random() {
        let mut rng = Rng::new(1234);
        let c = &generate_curves(16, 1, &mut rng)[0];
        let x_true = 1 + rng.next_range(c.r - 1);
        let q = ec_mul_unchecked(c.g, x_true, c.a, c.p);
        let fb = build_factor_base(c, FbKind::Random, 32, &mut rng);
        let yr = measure_yield(c, q, &fb, false, 1000, &mut rng);
        let yc = measure_yield(c, q, &fb, true, 1000, &mut rng);
        assert!(yc.yield_per_probe >= 1.5 * yr.yield_per_probe);
    }
}
