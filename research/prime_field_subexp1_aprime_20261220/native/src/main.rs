#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::process;
use std::thread;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122011;
const ORDINARY_PRIMES: [u64; 3] = [1009, 4099, 16411];
const ANOMALOUS_PRIME: u64 = 1009;
const CURVES_PER_PRIME: usize = 2;
const PAIRS_PER_SLP: usize = 10_000;
const PROBE_POINTS: usize = 512;

#[derive(Clone, Copy)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn gen_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        self.next_u64() % upper
    }

    fn gen_usize(&mut self, upper: usize) -> usize {
        self.gen_range(upper as u64) as usize
    }
}

#[inline]
fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(m)) as u64
}

#[inline]
fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

#[inline]
fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

fn inv_mod_generic(a: u64, m: u64) -> Option<u64> {
    if a == 0 || m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a % m);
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
        t += i128::from(m);
    }
    Some(t as u64)
}

#[inline]
fn inv_mod_prime(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        pow_mod(a, p - 2, p)
    }
}

#[inline]
fn legendre_symbol(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        pow_mod(a, (p - 1) / 2, p)
    }
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

fn sqrt_mod_prime(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(a, (p + 1) / 4, p));
    }
    // Tonelli-Shanks for p % 4 == 1
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Inf,
    Affine(u64, u64),
}

impl Curve {
    fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
        disc != 0
    }

    fn count_points(p: u64, a: u64, b: u64) -> u64 {
        let mut total = 1u64; // point at infinity
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
            if rhs == 0 {
                total += 1;
            } else if legendre_symbol(rhs, p) == 1 {
                total += 2;
            }
        }
        total
    }

    #[cfg(test)]
    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x3 = mul_mod(mul_mod(x, x, self.p), x, self.p);
                let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mul_mod(2, y1, self.p);
                    let lam = mul_mod(num, inv_mod_prime(den, self.p), self.p);
                    let x3 = sub_mod(
                        sub_mod(mul_mod(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let lam = mul_mod(num, inv_mod_prime(den, self.p), self.p);
                    let x3 = sub_mod(
                        sub_mod(mul_mod(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    #[cfg(test)]
    fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    fn all_affine_points(&self) -> Vec<(u64, u64)> {
        let mut pts = Vec::with_capacity((self.order - 1) as usize);
        for x in 0..self.p {
            let x3 = mul_mod(mul_mod(x, x, self.p), x, self.p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = sqrt_mod_prime(rhs, self.p) {
                pts.push((x, y));
                if y != 0 {
                    pts.push((x, self.p - y));
                }
            }
        }
        pts
    }
}

fn select_ordinary_prime_curves(p: u64, count: usize, seed: u64) -> Vec<Curve> {
    let mut rng = SplitMix64::new(seed);
    let mut found = Vec::with_capacity(count);
    let mut tries = 0u64;
    while found.len() < count {
        tries += 1;
        assert!(tries < 100_000, "failed to find ordinary prime-order curve for p={p}");
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        if !Curve::is_nonsingular(p, a, b) {
            continue;
        }
        if found.iter().any(|c: &Curve| c.a == a && c.b == b) {
            continue;
        }
        let order = Curve::count_points(p, a, b);
        if order != p && is_prime_u64(order) {
            found.push(Curve { p, a, b, order });
        }
    }
    found
}

fn select_anomalous_curve(p: u64) -> Curve {
    for a in 1..p {
        for b in 1..p {
            if !Curve::is_nonsingular(p, a, b) {
                continue;
            }
            if Curve::count_points(p, a, b) == p {
                return Curve { p, a, b, order: p };
            }
        }
    }
    panic!("no anomalous curve found for p={p}");
}

// --- Smart's p-adic lift over Z/p^2 Z using Renes-Costello-Batina (2016) complete addition ---

#[derive(Clone, Copy, Debug)]
struct ProjPoint {
    x: u64,
    y: u64,
    z: u64,
}

#[derive(Clone, Copy, Debug)]
struct SmartLift {
    p: u64,
    p2: u64,
    a_tilde: u64,
    b_tilde: u64,
    b3_tilde: u64,
}

impl SmartLift {
    fn new(curve: Curve) -> Self {
        let p = curve.p;
        let p2 = p * p;
        let pts = curve.all_affine_points();
        let sample = pts[0];
        for shift in 0..p {
            let a_tilde = curve.a;
            let b_tilde = (curve.b + shift * p) % p2;
            let b3_tilde = mul_mod(3, b_tilde, p2);
            let lift = Self {
                p,
                p2,
                a_tilde,
                b_tilde,
                b3_tilde,
            };
            let (val, _ops) = lift.eval(sample.0, sample.1);
            if val != 0 {
                return lift;
            }
        }
        panic!("failed to find non-canonical Smart lift for p={p}");
    }

    fn complete_add(&self, p1: ProjPoint, p2: ProjPoint, ops: &mut u64) -> ProjPoint {
        let m = self.p2;
        let a = self.a_tilde;
        let b3 = self.b3_tilde;

        // Renes-Costello-Batina (2016) Algorithm 1: 12M + 3*a + 3*b3 + 23A
        *ops += 43;
        let t0 = mul_mod(p1.x, p2.x, m);
        let t1 = mul_mod(p1.y, p2.y, m);
        let t2 = mul_mod(p1.z, p2.z, m);
        let mut t3 = add_mod(p1.x, p1.y, m);
        let mut t4 = add_mod(p2.x, p2.y, m);
        t3 = mul_mod(t3, t4, m);
        t4 = add_mod(t0, t1, m);
        t3 = sub_mod(t3, t4, m);
        t4 = add_mod(p1.x, p1.z, m);
        let mut t5 = add_mod(p2.x, p2.z, m);
        t4 = mul_mod(t4, t5, m);
        t5 = add_mod(t0, t2, m);
        t4 = sub_mod(t4, t5, m);
        t5 = add_mod(p1.y, p1.z, m);
        let mut x3 = add_mod(p2.y, p2.z, m);
        t5 = mul_mod(t5, x3, m);
        x3 = add_mod(t1, t2, m);
        t5 = sub_mod(t5, x3, m);
        let mut z3 = mul_mod(a, t4, m);
        x3 = mul_mod(b3, t2, m);
        z3 = add_mod(x3, z3, m);
        x3 = sub_mod(t1, z3, m);
        z3 = add_mod(t1, z3, m);
        let mut y3 = mul_mod(x3, z3, m);
        let t1_2 = add_mod(t0, t0, m);
        let t1_3 = add_mod(t1_2, t0, m);
        let t2_a = mul_mod(a, t2, m);
        t4 = mul_mod(b3, t4, m);
        let t1_s = add_mod(t1_3, t2_a, m);
        let t2_d = sub_mod(t0, t2_a, m);
        let t2_da = mul_mod(a, t2_d, m);
        t4 = add_mod(t4, t2_da, m);
        let t0_1 = mul_mod(t1_s, t4, m);
        y3 = add_mod(y3, t0_1, m);
        let t0_2 = mul_mod(t5, t4, m);
        x3 = mul_mod(t3, x3, m);
        x3 = sub_mod(x3, t0_2, m);
        let t0_3 = mul_mod(t3, t1_s, m);
        z3 = mul_mod(t5, z3, m);
        z3 = add_mod(z3, t0_3, m);

        ProjPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    fn hensel_lift(&self, x: u64, y: u64, ops: &mut u64) -> ProjPoint {
        *ops += 10;
        let x2 = mul_mod(x, x, self.p2);
        let x3 = mul_mod(x2, x, self.p2);
        let rhs = add_mod(
            add_mod(x3, mul_mod(self.a_tilde, x, self.p2), self.p2),
            self.b_tilde,
            self.p2,
        );
        let y2 = mul_mod(y, y, self.p2);
        let diff = sub_mod(rhs, y2, self.p2);
        debug_assert_eq!(diff % self.p, 0);
        let k = mul_mod(
            diff / self.p,
            inv_mod_prime(mul_mod(2, y, self.p), self.p),
            self.p,
        );
        let y1 = (y + k * self.p) % self.p2;
        debug_assert_eq!(mul_mod(y1, y1, self.p2), rhs);
        ProjPoint { x, y: y1, z: 1 }
    }

    fn eval(&self, x: u64, y: u64) -> (u64, u64) {
        let mut ops = 0u64;
        let mut base = self.hensel_lift(x, y, &mut ops);
        let mut acc = ProjPoint { x: 0, y: 1, z: 0 };
        let mut k = self.p;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.complete_add(acc, base, &mut ops);
            }
            base = self.complete_add(base, base, &mut ops);
            k >>= 1;
        }
        debug_assert_eq!(acc.x % self.p, 0);
        debug_assert_eq!(acc.z, 0);
        let y_inv = inv_mod_generic(acc.y, self.p2).expect("Y must be unit mod p^2");
        ops += 5;
        let neg_x_over_y = sub_mod(0, mul_mod(acc.x, y_inv, self.p2), self.p2);
        debug_assert_eq!(neg_x_over_y % self.p, 0);
        ((neg_x_over_y / self.p) % self.p, ops)
    }
}

// --- Straight-Line Program (SLP) model ---

#[derive(Clone, Copy, Debug)]
enum Gate {
    Add(usize, usize),
    Sub(usize, usize),
    Mul(usize, usize),
    AddConst(usize, u64),
    MulConst(usize, u64),
    Inv(usize),
    Frob(usize),
    Pow(usize, u64),
    Legendre(usize),
}

#[derive(Clone, Debug)]
struct Slp {
    gates: Vec<Gate>,
}

impl Slp {
    fn eval(&self, x: u64, y: u64, p: u64, frob_as_identity: bool) -> u64 {
        let mut w = [0u64; 12];
        w[0] = x;
        w[1] = y;
        w[2] = 1;
        for (idx, &gate) in self.gates.iter().enumerate() {
            let val = match gate {
                Gate::Add(i, j) => add_mod(w[i], w[j], p),
                Gate::Sub(i, j) => sub_mod(w[i], w[j], p),
                Gate::Mul(i, j) => mul_mod(w[i], w[j], p),
                Gate::AddConst(i, c) => add_mod(w[i], c, p),
                Gate::MulConst(i, c) => mul_mod(w[i], c, p),
                Gate::Inv(i) => inv_mod_prime(w[i], p),
                Gate::Frob(i) => {
                    if frob_as_identity {
                        w[i]
                    } else {
                        pow_mod(w[i], p, p)
                    }
                }
                Gate::Pow(i, e) => pow_mod(w[i], e, p),
                Gate::Legendre(i) => legendre_symbol(w[i], p),
            };
            w[3 + idx] = val;
        }
        w[2 + self.gates.len()]
    }

    fn has_frob_gate(&self) -> bool {
        self.gates.iter().any(|g| matches!(g, Gate::Frob(_)))
    }
}

#[derive(Clone, Copy, Debug)]
enum FamilyKind {
    RandomSlpPowFrob,
    PolySlp,
    LegendreWeightedSlp,
    FrobeniusTwistSlp,
}

impl FamilyKind {
    fn name(self) -> &'static str {
        match self {
            FamilyKind::RandomSlpPowFrob => "random-slp-pow-frob",
            FamilyKind::PolySlp => "poly-slp",
            FamilyKind::LegendreWeightedSlp => "legendre-weighted-slp",
            FamilyKind::FrobeniusTwistSlp => "frobenius-twist-slp",
        }
    }

    fn count(self) -> usize {
        match self {
            FamilyKind::RandomSlpPowFrob => 256,
            FamilyKind::PolySlp => 128,
            FamilyKind::LegendreWeightedSlp => 128,
            FamilyKind::FrobeniusTwistSlp => 128,
        }
    }
}

fn gen_candidate_slp(kind: FamilyKind, p: u64, rng: &mut SplitMix64) -> Slp {
    let mut gates = Vec::with_capacity(8);
    match kind {
        FamilyKind::RandomSlpPowFrob => {
            let len = match rng.gen_range(3) {
                0 => 4,
                1 => 6,
                _ => 8,
            };
            for step in 0..len {
                let n_wires = 3 + step;
                let g = match rng.gen_range(9) {
                    0 => Gate::Add(rng.gen_usize(n_wires), rng.gen_usize(n_wires)),
                    1 => Gate::Sub(rng.gen_usize(n_wires), rng.gen_usize(n_wires)),
                    2 => Gate::Mul(rng.gen_usize(n_wires), rng.gen_usize(n_wires)),
                    3 => Gate::AddConst(rng.gen_usize(n_wires), 1 + rng.gen_range(p - 1)),
                    4 => Gate::MulConst(rng.gen_usize(n_wires), 1 + rng.gen_range(p - 1)),
                    5 => Gate::Inv(rng.gen_usize(n_wires)),
                    6 => Gate::Frob(rng.gen_usize(n_wires)),
                    7 => {
                        let e = 2 + rng.gen_range(p - 3);
                        Gate::Pow(rng.gen_usize(n_wires), e)
                    }
                    _ => Gate::Legendre(rng.gen_usize(n_wires)),
                };
                gates.push(g);
            }
        }
        FamilyKind::PolySlp => {
            let len = 4 + rng.gen_usize(5); // 4..=8
            for step in 0..len {
                let n_wires = 3 + step;
                let g = match rng.gen_range(6) {
                    0 => Gate::Add(rng.gen_usize(n_wires), rng.gen_usize(n_wires)),
                    1 => Gate::Sub(rng.gen_usize(n_wires), rng.gen_usize(n_wires)),
                    2 => Gate::Mul(rng.gen_usize(n_wires), rng.gen_usize(n_wires)),
                    3 => Gate::AddConst(rng.gen_usize(n_wires), 1 + rng.gen_range(p - 1)),
                    4 => Gate::MulConst(rng.gen_usize(n_wires), 1 + rng.gen_range(p - 1)),
                    _ => Gate::Inv(rng.gen_usize(n_wires)),
                };
                gates.push(g);
            }
        }
        FamilyKind::LegendreWeightedSlp => {
            // Explicitly combines Legendre(x + a) / Legendre(y + b) with coordinate terms (T <= 8)
            let c1 = 1 + rng.gen_range(p - 1);
            let c2 = 1 + rng.gen_range(p - 1);
            let c3 = 1 + rng.gen_range(p - 1);
            let w_leg_in = if rng.gen_range(2) == 0 { 0 } else { 1 };
            let w_coord = 1 - w_leg_in;
            gates.push(Gate::AddConst(w_leg_in, c1)); // w3
            gates.push(Gate::Legendre(3)); // w4 = L(coord + c1)
            gates.push(Gate::Mul(4, w_coord)); // w5 = L(coord + c1) * other
            gates.push(Gate::MulConst(w_leg_in, c2)); // w6 = c2 * coord
            if rng.gen_range(2) == 0 {
                gates.push(Gate::Add(5, 6)); // w7
                gates.push(Gate::AddConst(7, c3)); // w8
            } else {
                gates.push(Gate::AddConst(w_coord, c3)); // w7
                gates.push(Gate::Legendre(7)); // w8
                gates.push(Gate::Mul(8, 6)); // w9
                gates.push(Gate::Add(5, 9)); // w10 (8 gates total)
            }
        }
        FamilyKind::FrobeniusTwistSlp => {
            // Explicitly exercises Frob(w) = w^p, high power gates x^{(p+1)/2}, and twists (T <= 8)
            let c1 = 1 + rng.gen_range(p - 1);
            let c2 = 1 + rng.gen_range(p - 1);
            let e = match rng.gen_range(3) {
                0 => p.div_ceil(2),
                1 => (p - 1) / 2,
                _ => 2 + rng.gen_range(p - 3),
            };
            gates.push(Gate::Frob(0)); // w3 = x^p
            gates.push(Gate::Frob(1)); // w4 = y^p
            gates.push(Gate::AddConst(3, c1)); // w5 = x^p + c1
            gates.push(Gate::Pow(5, e)); // w6 = (x^p + c1)^e
            gates.push(Gate::MulConst(4, c2)); // w7 = c2 * y^p
            if rng.gen_range(2) == 0 {
                gates.push(Gate::Add(6, 7)); // w8
                gates.push(Gate::Frob(8)); // w9
            } else {
                gates.push(Gate::Mul(6, 7)); // w8
                gates.push(Gate::Add(8, 3)); // w9
                gates.push(Gate::Frob(9)); // w10 (8 gates total)
            }
        }
    }
    Slp { gates }
}

fn image_size_on_probe(slp: &Slp, probe: &[(u64, u64)], p: u64) -> usize {
    let mut seen = vec![false; p as usize];
    let mut count = 0usize;
    for &(x, y) in probe {
        let v = slp.eval(x, y, p, true) as usize;
        if !seen[v] {
            seen[v] = true;
            count += 1;
        }
    }
    count
}

fn sample_nondegenerate_slps(
    kind: FamilyKind,
    p: u64,
    probe: &[(u64, u64)],
    rng: &mut SplitMix64,
) -> Vec<Slp> {
    let target = kind.count();
    let min_img = (p as usize / 4).min(128);
    let mut slps = Vec::with_capacity(target);
    let mut attempts = 0usize;
    while slps.len() < target {
        attempts += 1;
        assert!(attempts < target * 200, "too many degenerate SLPs in {}", kind.name());
        let cand = gen_candidate_slp(kind, p, rng);
        if image_size_on_probe(&cand, probe, p) >= min_img {
            slps.push(cand);
        }
    }
    slps
}

type AffinePoint = (u64, u64);
type AffineTriple = (AffinePoint, AffinePoint, AffinePoint);

struct PairBatch {
    triples: Vec<AffineTriple>,
    indep_z: Vec<AffinePoint>,
    probe: Vec<AffinePoint>,
}

fn build_pair_batch(curve: Curve, n_pairs: usize, seed: u64) -> PairBatch {
    let pts = curve.all_affine_points();
    let mut rng = SplitMix64::new(seed);
    let mut triples = Vec::with_capacity(n_pairs);
    let mut indep_z = Vec::with_capacity(n_pairs);
    while triples.len() < n_pairs {
        let p1 = pts[rng.gen_usize(pts.len())];
        let p2 = pts[rng.gen_usize(pts.len())];
        if let Point::Affine(x3, y3) = curve.add(Point::Affine(p1.0, p1.1), Point::Affine(p2.0, p2.1)) {
            let z = pts[rng.gen_usize(pts.len())];
            triples.push((p1, p2, (x3, y3)));
            indep_z.push(z);
        }
    }
    let mut probe = Vec::with_capacity(PROBE_POINTS);
    for _ in 0..PROBE_POINTS {
        probe.push(pts[rng.gen_usize(pts.len())]);
    }
    PairBatch {
        triples,
        indep_z,
        probe,
    }
}

#[derive(Clone, Debug)]
struct FamilyStats {
    family: &'static str,
    slp_count: usize,
    max_agree_mod_p: usize,
    mean_agree_mod_p: f64,
    max_indep_mod_p: usize,
    max_excess_mod_p: f64,
    max_agree_mod_r: usize,
    mean_agree_mod_r: f64,
    max_excess_mod_r: f64,
    exact_hom_count: usize,
    frob_checked_evals: u64,
    frob_mismatches: u64,
    falsifier_hits_5pct: usize,
}

fn eval_family(
    kind: FamilyKind,
    curve: Curve,
    batch: &PairBatch,
    rng: &mut SplitMix64,
) -> FamilyStats {
    let slps = sample_nondegenerate_slps(kind, curve.p, &batch.probe, rng);
    let n = batch.triples.len();
    let p = curve.p;
    let r = curve.order;

    let mut max_agree_p = 0usize;
    let mut sum_agree_p = 0usize;
    let mut max_indep_p = 0usize;
    let mut max_excess_p = f64::NEG_INFINITY;

    let mut max_agree_r = 0usize;
    let mut sum_agree_r = 0usize;
    let mut max_excess_r = f64::NEG_INFINITY;

    let mut exact_hom_count = 0usize;
    let mut frob_checked_evals = 0u64;
    let mut frob_mismatches = 0u64;
    let mut falsifier_hits = 0usize;

    for slp in &slps {
        let check_frob = slp.has_frob_gate();
        let mut agree_p = 0usize;
        let mut indep_p = 0usize;
        let mut agree_r = 0usize;
        let mut indep_r = 0usize;

        for (idx, &(pt1, pt2, pt3)) in batch.triples.iter().enumerate() {
            let z = batch.indep_z[idx];
            let v1 = slp.eval(pt1.0, pt1.1, p, true);
            let v2 = slp.eval(pt2.0, pt2.1, p, true);
            let v3 = slp.eval(pt3.0, pt3.1, p, true);
            let vz = slp.eval(z.0, z.1, p, true);

            if check_frob && idx < 256 {
                let v1_pow = slp.eval(pt1.0, pt1.1, p, false);
                frob_checked_evals += 1;
                if v1_pow != v1 {
                    frob_mismatches += 1;
                }
            }

            if add_mod(v1, v2, p) == v3 {
                agree_p += 1;
            }
            if add_mod(v1, v2, p) == vz {
                indep_p += 1;
            }

            let sum_r = add_mod(v1 % r, v2 % r, r);
            if sum_r == v3 % r {
                agree_r += 1;
            }
            if sum_r == vz % r {
                indep_r += 1;
            }
        }

        if agree_p == n || agree_r == n {
            exact_hom_count += 1;
        }
        let excess_p = (agree_p as f64 - indep_p as f64) / n as f64;
        let excess_r = (agree_r as f64 - indep_r as f64) / n as f64;
        if excess_p >= 0.05 || excess_r >= 0.05 {
            falsifier_hits += 1;
        }

        max_agree_p = max_agree_p.max(agree_p);
        sum_agree_p += agree_p;
        max_indep_p = max_indep_p.max(indep_p);
        if excess_p > max_excess_p {
            max_excess_p = excess_p;
        }

        max_agree_r = max_agree_r.max(agree_r);
        sum_agree_r += agree_r;
        if excess_r > max_excess_r {
            max_excess_r = excess_r;
        }
    }

    FamilyStats {
        family: kind.name(),
        slp_count: slps.len(),
        max_agree_mod_p: max_agree_p,
        mean_agree_mod_p: sum_agree_p as f64 / (slps.len() * n) as f64,
        max_indep_mod_p: max_indep_p,
        max_excess_mod_p: max_excess_p,
        max_agree_mod_r: max_agree_r,
        mean_agree_mod_r: sum_agree_r as f64 / (slps.len() * n) as f64,
        max_excess_mod_r: max_excess_r,
        exact_hom_count,
        frob_checked_evals,
        frob_mismatches,
        falsifier_hits_5pct: falsifier_hits,
    }
}

struct ConfounderStats {
    agree_mod_p: usize,
    indep_mod_p: usize,
    excess_mod_p: f64,
}

fn eval_low_entropy_confounder(curve: Curve, batch: &PairBatch) -> ConfounderStats {
    let p = curve.p;
    let inv2 = inv_mod_prime(2, p);
    let indicator = |x: u64| -> u64 {
        let leg = legendre_symbol(x, p);
        mul_mod(add_mod(leg, 1, p), inv2, p)
    };
    let mut agree = 0usize;
    let mut indep = 0usize;
    for (idx, &(pt1, pt2, pt3)) in batch.triples.iter().enumerate() {
        let z = batch.indep_z[idx];
        let s = add_mod(indicator(pt1.0), indicator(pt2.0), p);
        if s == indicator(pt3.0) {
            agree += 1;
        }
        if s == indicator(z.0) {
            indep += 1;
        }
    }
    let n = batch.triples.len() as f64;
    ConfounderStats {
        agree_mod_p: agree,
        indep_mod_p: indep,
        excess_mod_p: (agree as f64 - indep as f64) / n,
    }
}

struct CurveRunResult {
    p: u64,
    target_set: usize,
    a: u64,
    b: u64,
    r: u64,
    families: Vec<FamilyStats>,
    confounder: ConfounderStats,
}

fn run_full_experiment() -> String {
    let t0 = Instant::now();
    let mut curve_tasks = Vec::new();
    for (p_idx, &p) in ORDINARY_PRIMES.iter().enumerate() {
        let curves = select_ordinary_prime_curves(
            p,
            CURVES_PER_PRIME,
            ROOT_SEED.wrapping_add(1000 * (p_idx as u64 + 1)),
        );
        for (target_set, curve) in curves.into_iter().enumerate() {
            curve_tasks.push((p_idx, target_set, curve));
        }
    }

    let results: Vec<CurveRunResult> = thread::scope(|scope| {
        let mut handles = Vec::new();
        for (p_idx, target_set, curve) in curve_tasks {
            handles.push(scope.spawn(move || {
                let base_seed = ROOT_SEED
                    .wrapping_add(10_000 * (p_idx as u64 + 1))
                    .wrapping_add(100 * (target_set as u64 + 1));
                let batch = build_pair_batch(curve, PAIRS_PER_SLP, base_seed ^ 0x55aa_55aa);
                let mut families = Vec::new();
                for (f_idx, kind) in [
                    FamilyKind::RandomSlpPowFrob,
                    FamilyKind::PolySlp,
                    FamilyKind::LegendreWeightedSlp,
                    FamilyKind::FrobeniusTwistSlp,
                ]
                .iter()
                .enumerate()
                {
                    let mut rng = SplitMix64::new(base_seed.wrapping_add(17 * (f_idx as u64 + 1)));
                    families.push(eval_family(*kind, curve, &batch, &mut rng));
                }
                let confounder = eval_low_entropy_confounder(curve, &batch);
                CurveRunResult {
                    p: curve.p,
                    target_set,
                    a: curve.a,
                    b: curve.b,
                    r: curve.order,
                    families,
                    confounder,
                }
            }));
        }
        handles
            .into_iter()
            .map(|h| h.join().expect("worker thread panicked"))
            .collect()
    });

    // Anomalous positive control (Smart's p-adic lift)
    let anom_curve = select_anomalous_curve(ANOMALOUS_PRIME);
    let smart = SmartLift::new(anom_curve);
    let anom_batch = build_pair_batch(anom_curve, PAIRS_PER_SLP, ROOT_SEED ^ 0xdead_beef);
    let mut anom_agree = 0usize;
    let mut anom_indep = 0usize;
    let mut anom_ops_total = 0u64;
    for (idx, &(pt1, pt2, pt3)) in anom_batch.triples.iter().enumerate() {
        let z = anom_batch.indep_z[idx];
        let (v1, o1) = smart.eval(pt1.0, pt1.1);
        let (v2, o2) = smart.eval(pt2.0, pt2.1);
        let (v3, o3) = smart.eval(pt3.0, pt3.1);
        let (vz, _) = smart.eval(z.0, z.1);
        anom_ops_total += o1 + o2 + o3;
        if add_mod(v1, v2, anom_curve.p) == v3 {
            anom_agree += 1;
        }
        if add_mod(v1, v2, anom_curve.p) == vz {
            anom_indep += 1;
        }
    }
    let mut anom_img = vec![false; anom_curve.p as usize];
    anom_img[0] = true; // O -> 0
    for &(x, y) in &anom_curve.all_affine_points() {
        let (v, _) = smart.eval(x, y);
        anom_img[v as usize] = true;
    }
    let anom_img_size = anom_img.into_iter().filter(|&b| b).count();
    let anom_ops_per_eval = anom_ops_total as f64 / (3 * PAIRS_PER_SLP) as f64;

    let elapsed_ms = t0.elapsed().as_millis();

    let mut total_slps = 0usize;
    let mut total_frob_evals = 0u64;
    let mut total_frob_mismatches = 0u64;
    let mut total_exact_homs = 0usize;
    let mut total_falsifier_hits = 0usize;
    let mut global_max_agree_rate_p = 0.0f64;
    let mut global_max_agree_rate_r = 0.0f64;
    let mut p1_within_3_over_p = true;

    for cr in &results {
        let bound_p = 3.0 / cr.p as f64;
        for f in &cr.families {
            total_slps += f.slp_count;
            total_frob_evals += f.frob_checked_evals;
            total_frob_mismatches += f.frob_mismatches;
            total_exact_homs += f.exact_hom_count;
            total_falsifier_hits += f.falsifier_hits_5pct;
            let rate_p = f.max_agree_mod_p as f64 / PAIRS_PER_SLP as f64;
            let rate_r = f.max_agree_mod_r as f64 / PAIRS_PER_SLP as f64;
            if rate_p > global_max_agree_rate_p {
                global_max_agree_rate_p = rate_p;
            }
            if rate_r > global_max_agree_rate_r {
                global_max_agree_rate_r = rate_r;
            }
            if rate_p > bound_p {
                p1_within_3_over_p = false;
            }
        }
    }

    let mut out = String::new();
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"SUBEXP1-A-20261220\",\n");
    out.push_str(&format!("  \"root_seed\": {ROOT_SEED},\n"));
    out.push_str(&format!("  \"pairs_per_slp\": {PAIRS_PER_SLP},\n"));
    out.push_str(&format!("  \"elapsed_ms\": {elapsed_ms},\n"));
    out.push_str("  \"summary\": {\n");
    out.push_str(&format!("    \"total_ordinary_slps\": {total_slps},\n"));
    out.push_str(&format!(
        "    \"global_max_agree_rate_mod_p\": {global_max_agree_rate_p:.6},\n"
    ));
    out.push_str(&format!(
        "    \"global_max_agree_rate_mod_r\": {global_max_agree_rate_r:.6},\n"
    ));
    out.push_str(&format!(
        "    \"p1_all_within_3_over_p\": {p1_within_3_over_p},\n"
    ));
    out.push_str(&format!(
        "    \"ordinary_exact_hom_count\": {total_exact_homs},\n"
    ));
    out.push_str(&format!(
        "    \"frob_identity_checked_evals\": {total_frob_evals},\n"
    ));
    out.push_str(&format!(
        "    \"frob_identity_mismatches\": {total_frob_mismatches},\n"
    ));
    out.push_str(&format!(
        "    \"falsifier_hits_5pct\": {total_falsifier_hits},\n"
    ));
    out.push_str(&format!(
        "    \"falsifier_fired\": {}\n",
        total_falsifier_hits > 0
    ));
    out.push_str("  },\n");

    out.push_str("  \"anomalous_positive_control\": {\n");
    out.push_str(&format!("    \"p\": {},\n", anom_curve.p));
    out.push_str(&format!("    \"a\": {},\n", anom_curve.a));
    out.push_str(&format!("    \"b\": {},\n", anom_curve.b));
    out.push_str(&format!("    \"order\": {},\n", anom_curve.order));
    out.push_str(&format!("    \"b_tilde\": {},\n", smart.b_tilde));
    out.push_str(&format!("    \"agree_count\": {anom_agree},\n"));
    out.push_str(&format!(
        "    \"agree_rate\": {:.6},\n",
        anom_agree as f64 / PAIRS_PER_SLP as f64
    ));
    out.push_str(&format!("    \"indep_count\": {anom_indep},\n"));
    out.push_str(&format!(
        "    \"indep_rate\": {:.6},\n",
        anom_indep as f64 / PAIRS_PER_SLP as f64
    ));
    out.push_str(&format!("    \"image_size\": {anom_img_size},\n"));
    out.push_str(&format!(
        "    \"ring_ops_per_eval\": {anom_ops_per_eval:.1}\n"
    ));
    out.push_str("  },\n");

    out.push_str("  \"ordinary_curves\": [\n");
    for (ci, cr) in results.iter().enumerate() {
        out.push_str("    {\n");
        out.push_str(&format!("      \"p\": {},\n", cr.p));
        out.push_str(&format!("      \"target_set\": {},\n", cr.target_set));
        out.push_str(&format!("      \"a\": {},\n", cr.a));
        out.push_str(&format!("      \"b\": {},\n", cr.b));
        out.push_str(&format!("      \"r\": {},\n", cr.r));
        out.push_str(&format!("      \"three_over_p\": {:.6},\n", 3.0 / cr.p as f64));
        out.push_str("      \"low_entropy_confounder\": {\n");
        out.push_str(&format!(
            "        \"agree_rate_mod_p\": {:.6},\n",
            cr.confounder.agree_mod_p as f64 / PAIRS_PER_SLP as f64
        ));
        out.push_str(&format!(
            "        \"indep_rate_mod_p\": {:.6},\n",
            cr.confounder.indep_mod_p as f64 / PAIRS_PER_SLP as f64
        ));
        out.push_str(&format!(
            "        \"excess_mod_p\": {:.6}\n",
            cr.confounder.excess_mod_p
        ));
        out.push_str("      },\n");
        out.push_str("      \"families\": [\n");
        for (fi, f) in cr.families.iter().enumerate() {
            out.push_str("        {\n");
            out.push_str(&format!("          \"family\": \"{}\",\n", f.family));
            out.push_str(&format!("          \"slp_count\": {},\n", f.slp_count));
            out.push_str(&format!(
                "          \"max_agree_mod_p\": {},\n",
                f.max_agree_mod_p
            ));
            out.push_str(&format!(
                "          \"max_agree_rate_mod_p\": {:.6},\n",
                f.max_agree_mod_p as f64 / PAIRS_PER_SLP as f64
            ));
            out.push_str(&format!(
                "          \"mean_agree_rate_mod_p\": {:.6},\n",
                f.mean_agree_mod_p
            ));
            out.push_str(&format!(
                "          \"max_indep_rate_mod_p\": {:.6},\n",
                f.max_indep_mod_p as f64 / PAIRS_PER_SLP as f64
            ));
            out.push_str(&format!(
                "          \"max_excess_mod_p\": {:.6},\n",
                f.max_excess_mod_p
            ));
            out.push_str(&format!(
                "          \"max_agree_mod_r\": {},\n",
                f.max_agree_mod_r
            ));
            out.push_str(&format!(
                "          \"max_agree_rate_mod_r\": {:.6},\n",
                f.max_agree_mod_r as f64 / PAIRS_PER_SLP as f64
            ));
            out.push_str(&format!(
                "          \"mean_agree_rate_mod_r\": {:.6},\n",
                f.mean_agree_mod_r
            ));
            out.push_str(&format!(
                "          \"max_excess_mod_r\": {:.6},\n",
                f.max_excess_mod_r
            ));
            out.push_str(&format!(
                "          \"exact_hom_count\": {},\n",
                f.exact_hom_count
            ));
            out.push_str(&format!(
                "          \"frob_checked_evals\": {},\n",
                f.frob_checked_evals
            ));
            out.push_str(&format!(
                "          \"frob_mismatches\": {},\n",
                f.frob_mismatches
            ));
            out.push_str(&format!(
                "          \"falsifier_hits_5pct\": {}\n",
                f.falsifier_hits_5pct
            ));
            out.push_str(if fi + 1 < cr.families.len() {
                "        },\n"
            } else {
                "        }\n"
            });
        }
        out.push_str("      ]\n");
        out.push_str(if ci + 1 < results.len() {
            "    },\n"
        } else {
            "    }\n"
        });
    }
    out.push_str("  ]\n");
    out.push_str("}\n");
    out
}

fn run_otto_arm(arm: &str, seed: u64) -> String {
    // Integer-only metrics for Otto:
    // agree_ppm_plus_1000 = 1000 + round(agree_rate * 1_000_000) so baseline is non-zero (~2000 for p=1009).
    let p = ANOMALOUS_PRIME;
    let n_pairs = 2_000usize;
    match arm {
        "baseline" | "aa" => {
            // Independent random draws on ordinary curve (null baseline)
            let curve = select_ordinary_prime_curves(p, 1, ROOT_SEED + 1000)[0];
            let batch = build_pair_batch(curve, n_pairs, seed ^ 0x1111_2222);
            let mut rng = SplitMix64::new(seed ^ 0x3333_4444);
            let slps = sample_nondegenerate_slps(FamilyKind::PolySlp, p, &batch.probe, &mut rng);
            let slp = &slps[0];
            let mut indep = 0u64;
            for (idx, &(pt1, pt2, _)) in batch.triples.iter().enumerate() {
                let z = batch.indep_z[idx];
                let v1 = slp.eval(pt1.0, pt1.1, p, true);
                let v2 = slp.eval(pt2.0, pt2.1, p, true);
                let vz = slp.eval(z.0, z.1, p, true);
                if add_mod(v1, v2, p) == vz {
                    indep += 1;
                }
            }
            let ppm = (indep * 1_000_000) / n_pairs as u64;
            format!(
                "{{\"agree_ppm_shifted\": {}, \"raw_agree_ppm\": {}, \"frob_mismatches\": 0}}",
                1000 + ppm,
                ppm
            )
        }
        "slp_pow_frob" => {
            // Best over 16 non-degenerate T<=8 power/Frobenius/Legendre SLPs on ordinary curve
            let curve = select_ordinary_prime_curves(p, 1, ROOT_SEED + 1000)[0];
            let batch = build_pair_batch(curve, n_pairs, seed ^ 0x5555_6666);
            let mut rng = SplitMix64::new(seed ^ 0x7777_8888);
            let mut best_agree = 0u64;
            let mut frob_mismatches = 0u64;
            for kind in [
                FamilyKind::RandomSlpPowFrob,
                FamilyKind::LegendreWeightedSlp,
                FamilyKind::FrobeniusTwistSlp,
            ] {
                let mut count = 0usize;
                let min_img = (p as usize / 4).min(128);
                while count < 6 {
                    let slp = gen_candidate_slp(kind, p, &mut rng);
                    if image_size_on_probe(&slp, &batch.probe, p) < min_img {
                        continue;
                    }
                    count += 1;
                    let mut agree = 0u64;
                    for (idx, &(pt1, pt2, pt3)) in batch.triples.iter().enumerate() {
                        let v1 = slp.eval(pt1.0, pt1.1, p, true);
                        let v2 = slp.eval(pt2.0, pt2.1, p, true);
                        let v3 = slp.eval(pt3.0, pt3.1, p, true);
                        if slp.has_frob_gate() && idx < 64 && slp.eval(pt1.0, pt1.1, p, false) != v1 {
                            frob_mismatches += 1;
                        }
                        if add_mod(v1, v2, p) == v3 {
                            agree += 1;
                        }
                    }
                    best_agree = best_agree.max(agree);
                }
            }
            let ppm = (best_agree * 1_000_000) / n_pairs as u64;
            format!(
                "{{\"agree_ppm_shifted\": {}, \"raw_agree_ppm\": {}, \"frob_mismatches\": {}}}",
                1000 + ppm,
                ppm,
                frob_mismatches
            )
        }
        "anomalous_smart" => {
            // Positive control: Smart's p-adic lift on anomalous curve #E(F_1009) = 1009
            let anom = select_anomalous_curve(p);
            let smart = SmartLift::new(anom);
            let batch = build_pair_batch(anom, n_pairs, seed ^ 0x9999_aaaa);
            let mut agree = 0u64;
            for &(pt1, pt2, pt3) in &batch.triples {
                let (v1, _) = smart.eval(pt1.0, pt1.1);
                let (v2, _) = smart.eval(pt2.0, pt2.1);
                let (v3, _) = smart.eval(pt3.0, pt3.1);
                if add_mod(v1, v2, p) == v3 {
                    agree += 1;
                }
            }
            let ppm = (agree * 1_000_000) / n_pairs as u64;
            format!(
                "{{\"agree_ppm_shifted\": {}, \"raw_agree_ppm\": {}, \"frob_mismatches\": 0}}",
                1000 + ppm,
                ppm
            )
        }
        other => {
            eprintln!("unknown --otto-arm: {other}");
            process::exit(2);
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut seed: u64 = ROOT_SEED;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = Some(args.get(i).cloned().unwrap_or_else(|| {
                    eprintln!("missing argument for --out");
                    process::exit(2);
                }));
            }
            "--otto-arm" => {
                i += 1;
                otto_arm = Some(args.get(i).cloned().unwrap_or_else(|| {
                    eprintln!("missing argument for --otto-arm");
                    process::exit(2);
                }));
            }
            "--seed" => {
                i += 1;
                seed = args
                    .get(i)
                    .and_then(|s| s.parse::<u64>().ok())
                    .unwrap_or_else(|| {
                        eprintln!("invalid --seed");
                        process::exit(2);
                    });
            }
            "--full" => {}
            other => {
                eprintln!("unknown argument: {other}");
                process::exit(2);
            }
        }
        i += 1;
    }

    let json = if let Some(arm) = otto_arm {
        run_otto_arm(&arm, seed)
    } else {
        run_full_experiment()
    };

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("failed to write output json");
    } else {
        println!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ordinary_curves_have_prime_order_not_equal_p() {
        for (idx, &p) in ORDINARY_PRIMES.iter().enumerate() {
            let curves = select_ordinary_prime_curves(p, 2, ROOT_SEED + 1000 * (idx as u64 + 1));
            assert_eq!(curves.len(), 2);
            for c in curves {
                assert_ne!(c.order, p);
                assert!(is_prime_u64(c.order));
                let pts = c.all_affine_points();
                assert_eq!(pts.len() as u64 + 1, c.order);
                let g = Point::Affine(pts[0].0, pts[0].1);
                assert!(c.is_on_curve(g));
                assert_eq!(c.scalar_mul(c.order, g), Point::Inf);
            }
        }
    }

    #[test]
    fn anomalous_smart_lift_is_exact_homomorphism() {
        let curve = select_anomalous_curve(ANOMALOUS_PRIME);
        assert_eq!(curve.order, ANOMALOUS_PRIME);
        let smart = SmartLift::new(curve);
        let pts = curve.all_affine_points();
        let g = Point::Affine(pts[0].0, pts[0].1);
        let (phi_g, _) = smart.eval(pts[0].0, pts[0].1);
        assert_ne!(phi_g, 0);

        // Exhaustive check across all k in 1..p: phi([k]G) == k * phi(G) mod p
        let mut cur = g;
        for k in 1..curve.p {
            if let Point::Affine(x, y) = cur {
                let (v, _) = smart.eval(x, y);
                assert_eq!(v, mul_mod(k, phi_g, curve.p), "Smart mismatch at k={k}");
            } else {
                panic!("unexpected Point::Inf at k={k}");
            }
            cur = curve.add(cur, g);
        }
        assert_eq!(cur, Point::Inf);
    }

    #[test]
    fn frobenius_gate_equals_identity_on_fp() {
        for &p in &ORDINARY_PRIMES {
            for x in [0, 1, 2, 7, 42, p / 2, p - 2, p - 1] {
                assert_eq!(pow_mod(x, p, p), x % p);
            }
        }
    }
}
