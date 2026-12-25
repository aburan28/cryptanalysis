use std::collections::HashMap;

/// Exact 64-bit SplitMix64 PRNG (deterministic, zero external crates).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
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

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FmCounter {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
    pub group_ops: u64,
}

impl FmCounter {
    pub fn fm_i10(&self) -> u64 {
        self.muls + self.sqrs + 10 * self.invs
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    if s >= u128::from(p) {
        (s - u128::from(p)) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t): (i128, i128) = (0, 1);
    let (mut r, mut new_r): (i128, i128) = (i128::from(m), i128::from(a));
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

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

pub fn next_prime_ge(mut n: u64) -> u64 {
    if n <= 2 {
        return 2;
    }
    if n.is_multiple_of(2) {
        n += 1;
    }
    while !is_prime_u64(n) {
        n += 2;
    }
    n
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2i = mod_mul(t, t, p);
        while t2i != 1 {
            t2i = mod_mul(t2i, t2i, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
    pub bits: u32,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: Point, p2: Point, cnt: &mut FmCounter) -> Point {
        cnt.group_ops += 1;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_sq = mod_mul(x1, x1, self.p);
                    cnt.sqrs += 1;
                    let num = mod_add(mod_mul(3, x1_sq, self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    cnt.invs += 1;
                    let lam = mod_mul(num, inv, self.p);
                    cnt.muls += 1;
                    let lam_sq = mod_mul(lam, lam, self.p);
                    cnt.sqrs += 1;
                    let x3 = mod_sub(mod_sub(lam_sq, x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    cnt.muls += 1;
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("distinct x mod prime p");
                    cnt.invs += 1;
                    let lam = mod_mul(num, inv, self.p);
                    cnt.muls += 1;
                    let lam_sq = mod_mul(lam, lam, self.p);
                    cnt.sqrs += 1;
                    let x3 = mod_sub(mod_sub(lam_sq, x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    cnt.muls += 1;
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point, cnt: &mut FmCounter) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, cnt);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, cnt);
            }
        }
        acc
    }

    pub fn shamir_mul2(&self, u: u64, p1: Point, v: u64, p2: Point, cnt: &mut FmCounter) -> Point {
        let pq = self.add(p1, p2, cnt);
        let max_v = u | v;
        if max_v == 0 {
            return Point::Inf;
        }
        let top = 63 - max_v.leading_zeros();
        let mut acc = Point::Inf;
        for i in (0..=top).rev() {
            if acc != Point::Inf {
                acc = self.add(acc, acc, cnt);
            }
            match (((u >> i) & 1) == 1, ((v >> i) & 1) == 1) {
                (false, false) => {}
                (true, false) => acc = self.add(acc, p1, cnt),
                (false, true) => acc = self.add(acc, p2, cnt),
                (true, true) => acc = self.add(acc, pq, cnt),
            }
        }
        acc
    }

    pub fn scalar_mul_clean(&self, k: u64, base: Point) -> Point {
        let mut dummy = FmCounter::default();
        self.scalar_mul(k, base, &mut dummy)
    }

    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut total = 1u64; // point at infinity
        let exp = (p - 1) / 2;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            if rhs == 0 {
                total += 1;
            } else if mod_pow(rhs, exp, p) == 1 {
                total += 2;
            }
        }
        total
    }

    pub fn find_first_affine_point(p: u64, a: u64, b: u64) -> Option<Point> {
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            if let Some(y) = tonelli_shanks(rhs, p) {
                return Some(Point::Aff(x, y));
            }
        }
        None
    }
}

#[derive(Clone, Debug)]
pub struct CurveInstance {
    pub curve: Curve,
    pub secret_x: u64,
    pub target_q: Point,
}

pub fn generate_prime_order_instance(
    bits: u32,
    rng: &mut SplitMix64,
) -> CurveInstance {
    let lo = 1u64 << (bits - 1);
    let span = lo; // [2^{b-1}, 2^b - 1]
    loop {
        let cand = lo + (rng.next_range(span) | 1);
        if cand < 7 || !is_prime_u64(cand) {
            continue;
        }
        let p = cand;
        for _ in 0..24 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let order = Curve::count_points_exact(p, a, b);
            if order < lo || order >= (lo << 1) || !is_prime_u64(order) {
                continue;
            }
            if let Some(gen) = Curve::find_first_affine_point(p, a, b) {
                let curve = Curve {
                    p,
                    a,
                    b,
                    order,
                    gen,
                    bits,
                };
                assert!(curve.is_on_curve(gen));
                assert_eq!(curve.scalar_mul_clean(order, gen), Point::Inf);
                let secret_x = 2 + rng.next_range(order - 3);
                let target_q = curve.scalar_mul_clean(secret_x, gen);
                return CurveInstance {
                    curve,
                    secret_x,
                    target_q,
                };
            }
        }
    }
}

pub fn build_calibration_curve(p: u64) -> Curve {
    for a in 1..p {
        for b in 1..p {
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let order = Curve::count_points_exact(p, a, b);
            if order >= 5 && is_prime_u64(order) {
                if let Some(gen) = Curve::find_first_affine_point(p, a, b) {
                    let bits = 64 - p.leading_zeros();
                    return Curve {
                        p,
                        a,
                        b,
                        order,
                        gen,
                        bits,
                    };
                }
            }
        }
    }
    panic!("no prime-order curve found for calibration prime {p}");
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_x: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub walk_steps: u64,
    pub fm_i10: u64,
}

/// Matched W=16 Teske cycle-free adding-walk Pollard rho.
pub fn cyclefree_pollard_rho(curve: &Curve, q: Point, rng: &mut SplitMix64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let mut cnt = FmCounter::default();
    let mut walk_steps = 0u64;

    loop {
        // Seed W = 16 random adding-walk steps via two Shamir combinations + 14 additions
        let mut step_pts = [Point::Inf; W];
        let mut step_u = [0u64; W];
        let mut step_v = [0u64; W];
        for k in 0..2 {
            let u = 1 + rng.next_range(n - 1);
            let v = 1 + rng.next_range(n - 1);
            step_pts[k] = curve.shamir_mul2(u, curve.gen, v, q, &mut cnt);
            step_u[k] = u;
            step_v[k] = v;
        }
        for k in 2..W {
            let i1 = rng.next_range(k as u64) as usize;
            let i2 = rng.next_range(k as u64) as usize;
            step_pts[k] = curve.add(step_pts[i1], step_pts[i2], &mut cnt);
            step_u[k] = mod_add(step_u[i1], step_u[i2], n);
            step_v[k] = mod_add(step_v[i1], step_v[i2], n);
        }

        let mut a = 1 + rng.next_range(n - 1);
        let mut b = 1 + rng.next_range(n - 1);
        let mut r = curve.shamir_mul2(a, curve.gen, b, q, &mut cnt);

        // Keyed by x-coordinate (matches both R and -R in one table without negation fruitless cycles!)
        let mut table: HashMap<u64, (u64, u64, u64)> = HashMap::new();
        let max_walk = (32.0 * (n as f64).sqrt()).max(256.0) as u64;
        for _ in 0..max_walk {
            if let Point::Aff(rx, ry) = r {
                if let Some(&(y0, a0, b0)) = table.get(&rx) {
                    let (da, db) = if y0 == ry {
                        (mod_sub(a, a0, n), mod_sub(b0, b, n))
                    } else {
                        // Opposite y: R = -R0 => (a + a0)P + (b + b0)Q = O
                        (mod_sub(0, mod_add(a, a0, n), n), mod_add(b0, b, n))
                    };
                    if db != 0 {
                        let inv_db = mod_inv(db, n).expect("prime order n");
                        let x_rec = mod_mul(da, inv_db, n);
                        let check = curve.scalar_mul(x_rec, curve.gen, &mut cnt);
                        if check == q {
                            return RhoResult {
                                recovered_x: x_rec,
                                verified: true,
                                group_ops: cnt.group_ops,
                                walk_steps: walk_steps.max(1),
                                fm_i10: cnt.fm_i10(),
                            };
                        }
                    }
                    break;
                }
                table.insert(rx, (ry, a, b));

                let branch = (((rx ^ ry.rotate_left(17)).wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 60) as usize;
                r = curve.add(r, step_pts[branch], &mut cnt);
                a = mod_add(a, step_u[branch], n);
                b = mod_add(b, step_v[branch], n);
                walk_steps += 1;
            } else {
                if b != 0 {
                    let inv_b = mod_inv(b, n).expect("prime order n");
                    let x_rec = mod_mul(mod_sub(0, a, n), inv_b, n);
                    let check = curve.scalar_mul(x_rec, curve.gen, &mut cnt);
                    if check == q {
                        return RhoResult {
                            recovered_x: x_rec,
                            verified: true,
                            group_ops: cnt.group_ops,
                            walk_steps: walk_steps.max(1),
                            fm_i10: cnt.fm_i10(),
                        };
                    }
                }
                break;
            }
        }
    }
}
