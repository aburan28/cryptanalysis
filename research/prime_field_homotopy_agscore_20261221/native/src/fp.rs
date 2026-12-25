#![forbid(unsafe_code)]

/// Deterministic SplitMix64 PRNG matching SEEDS.json.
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

    pub fn next_mod(&mut self, modulus: u64) -> u64 {
        assert!(modulus > 0);
        self.next_u64() % modulus
    }
}

use std::cell::Cell;

/// Exact deterministic prime-field arithmetic context charging every F_p operation.
#[derive(Clone, Debug)]
pub struct FpCounter {
    pub p: u64,
    ops: Cell<u64>,
}

impl FpCounter {
    pub fn new(p: u64) -> Self {
        Self {
            p,
            ops: Cell::new(0),
        }
    }

    #[inline]
    pub fn ops(&self) -> u64 {
        self.ops.get()
    }

    #[inline]
    fn tick(&self) {
        self.ops.set(self.ops.get() + 1);
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        self.tick();
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        self.tick();
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.tick();
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        self.tick();
        ((a as u128 * b as u128) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64) -> u64 {
        self.tick();
        ((a as u128 * a as u128) % (self.p as u128)) as u64
    }

    pub fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base);
            }
        }
        acc
    }

    #[inline]
    pub fn inv(&self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            None
        } else {
            Some(self.pow(a, self.p - 2))
        }
    }

    /// Montgomery batch inversion of nonzero elements (zeros are mapped to 0 and skipped).
    pub fn batch_inv(&self, vals: &[u64]) -> Vec<u64> {
        let mut out = vec![0u64; vals.len()];
        let mut prefix = Vec::with_capacity(vals.len());
        let mut nz_indices = Vec::with_capacity(vals.len());
        let mut running = 1u64;
        for (idx, &v) in vals.iter().enumerate() {
            let v_mod = v % self.p;
            if v_mod != 0 {
                prefix.push(running);
                nz_indices.push(idx);
                running = if prefix.len() == 1 {
                    v_mod
                } else {
                    self.mul(running, v_mod)
                };
            }
        }
        if nz_indices.is_empty() {
            return out;
        }
        let mut inv_acc = self.inv(running).expect("product of nonzeros is nonzero");
        for k in (0..nz_indices.len()).rev() {
            let idx = nz_indices[k];
            let v_mod = vals[idx] % self.p;
            if k > 0 {
                out[idx] = self.mul(inv_acc, prefix[k]);
                inv_acc = self.mul(inv_acc, v_mod);
            } else {
                out[idx] = inv_acc;
            }
        }
        out
    }

    /// Returns 0 if a == 0, 1 if QR, -1 if QNR.
    pub fn legendre(&self, a: u64) -> i32 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let e = self.pow(a, (self.p - 1) / 2);
        if e == 1 {
            1
        } else {
            -1
        }
    }

    /// Exact Tonelli-Shanks / p = 3 mod 4 square root in F_p, returning canonical root <= p/2.
    pub fn sqrt(&self, a: u64) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            let r = self.pow(a, (self.p + 1) / 4);
            let r_alt = self.p - r;
            return Some(r.min(r_alt));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        while t != 1 {
            let mut i = 1u32;
            let mut tt = self.sqr(t);
            while tt != 1 {
                tt = self.sqr(tt);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b);
            }
            m = i;
            c = self.sqr(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        let r_alt = self.p - r;
        Some(r.min(r_alt))
    }
}

pub fn is_prime_u64(n: u64) -> bool {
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const fn infinity() -> Self {
        Self {
            x: 0,
            y: 0,
            inf: true,
        }
    }

    pub const fn affine(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl Curve {
    pub fn on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let p128 = self.p as u128;
        let x = pt.x as u128;
        let y = pt.y as u128;
        let lhs = (y * y) % p128;
        let rhs = (((((x * x) % p128) * x) % p128) + (self.a as u128 * x) % p128 + self.b as u128)
            % p128;
        lhs == rhs
    }

    pub fn neg_point(&self, pt: Point, ctx: &FpCounter) -> Point {
        if pt.inf {
            pt
        } else {
            Point::affine(pt.x, ctx.neg(pt.y))
        }
    }

    pub fn neg_point_uncounted(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::affine(pt.x, self.p - pt.y)
        }
    }

    pub fn add(&self, p1: Point, p2: Point, ctx: &FpCounter) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y != p2.y || p1.y == 0 {
                return Point::infinity();
            }
            return self.double(p1, ctx);
        }
        let dy = ctx.sub(p2.y, p1.y);
        let dx = ctx.sub(p2.x, p1.x);
        let inv_dx = ctx.inv(dx).expect("distinct x has nonzero difference");
        let lam = ctx.mul(dy, inv_dx);
        let lam2 = ctx.sqr(lam);
        let x3 = {
            let t = ctx.sub(lam2, p1.x);
            ctx.sub(t, p2.x)
        };
        let dx1 = ctx.sub(p1.x, x3);
        let y3 = {
            let t = ctx.mul(lam, dx1);
            ctx.sub(t, p1.y)
        };
        Point::affine(x3, y3)
    }

    pub fn double(&self, p1: Point, ctx: &FpCounter) -> Point {
        if p1.inf || p1.y == 0 {
            return Point::infinity();
        }
        let x2 = ctx.sqr(p1.x);
        let three_x2 = {
            let two_x2 = ctx.add(x2, x2);
            ctx.add(two_x2, x2)
        };
        let num = ctx.add(three_x2, self.a);
        let den = ctx.add(p1.y, p1.y);
        let inv_den = ctx.inv(den).expect("2*y != 0");
        let lam = ctx.mul(num, inv_den);
        let lam2 = ctx.sqr(lam);
        let two_x = ctx.add(p1.x, p1.x);
        let x3 = ctx.sub(lam2, two_x);
        let dx1 = ctx.sub(p1.x, x3);
        let y3 = {
            let t = ctx.mul(lam, dx1);
            ctx.sub(t, p1.y)
        };
        Point::affine(x3, y3)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let ctx = FpCounter::new(self.p);
        let mut acc = Point::infinity();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, &ctx);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base, &ctx);
            }
        }
        acc
    }

    /// Evaluate Semaev S_3(x1, x2, x3; a, b) mod p using ctx.
    pub fn semaev_s3_with_ab(
        x1: u64,
        x2: u64,
        x3: u64,
        a: u64,
        b: u64,
        ctx: &FpCounter,
    ) -> u64 {
        let dx = ctx.sub(x1, x2);
        let dx2 = ctx.sqr(dx);
        let x3_2 = ctx.sqr(x3);
        let term2 = ctx.mul(dx2, x3_2);

        let sum12 = ctx.add(x1, x2);
        let prod12 = ctx.mul(x1, x2);
        let prod_plus_a = ctx.add(prod12, a);
        let inner1 = ctx.mul(sum12, prod_plus_a);
        let two_b = ctx.add(b, b);
        let inner = ctx.add(inner1, two_b);
        let two_inner = ctx.add(inner, inner);
        let term1 = ctx.mul(two_inner, x3);

        let prod_minus_a = ctx.sub(prod12, a);
        let c0_a = ctx.sqr(prod_minus_a);
        let four_b = ctx.add(two_b, two_b);
        let c0_b = ctx.mul(four_b, sum12);
        let term0 = ctx.sub(c0_a, c0_b);

        let diff = ctx.sub(term2, term1);
        ctx.add(diff, term0)
    }
}

/// Build an exact point-count lookup table for F_p (number of y in F_p with y^2 == rhs).
pub fn build_y_count_table(p: u64) -> Vec<u8> {
    let mut counts = vec![0u8; p as usize];
    counts[0] = 1;
    for y in 1..=(p / 2) {
        let sq = ((y as u128 * y as u128) % (p as u128)) as usize;
        counts[sq] = 2;
    }
    counts
}

pub fn exact_curve_order(p: u64, a: u64, b: u64, y_counts: &[u8]) -> u64 {
    let p128 = p as u128;
    let a128 = a as u128;
    let b128 = b as u128;
    let mut total = 1u64; // point at infinity
    for x in 0..p {
        let x128 = x as u128;
        let x2 = (x128 * x128) % p128;
        let rhs = (((x2 * x128) % p128) + ((a128 * x128) % p128) + b128) % p128;
        total += y_counts[rhs as usize] as u64;
    }
    total
}

pub fn is_ordinary_non_special(p: u64, a: u64, b: u64, order: u64) -> bool {
    if a == 0 || b == 0 || order == p + 1 {
        return false;
    }
    let p128 = p as u128;
    let a3 = ((((a as u128 * a as u128) % p128) * a as u128) % p128 * 4) % p128;
    let b2 = (((b as u128 * b as u128) % p128) * 27) % p128;
    !(a3 + b2).is_multiple_of(p128)
}

pub fn find_deterministic_generator(p: u64, a: u64, b: u64, order: u64) -> Point {
    let ctx = FpCounter::new(p);
    for x in 1..p {
        let x2 = ctx.sqr(x);
        let x3 = ctx.mul(x2, x);
        let ax = ctx.mul(a, x);
        let rhs = {
            let t = ctx.add(x3, ax);
            ctx.add(t, b)
        };
        if let Some(y) = ctx.sqrt(rhs) {
            if y != 0 {
                let pt = Point::affine(x, y);
                let c = Curve {
                    p,
                    a,
                    b,
                    order,
                    gen: pt,
                };
                if c.scalar_mul(order, pt).inf {
                    return pt;
                }
            }
        }
    }
    panic!("no generator found on prime-order curve");
}

/// Select a deterministic prime-order curve matching SEEDS.json.
pub fn select_prime_order_curve(
    p: u64,
    seed: u64,
    min_order: u64,
    exact_order: Option<u64>,
    avoid_order: Option<u64>,
) -> Curve {
    let y_counts = build_y_count_table(p);
    let mut rng = SplitMix64::new(seed);
    for _ in 0..50_000 {
        let a = 1 + rng.next_mod(p - 1);
        let b = 1 + rng.next_mod(p - 1);
        let ord = exact_curve_order(p, a, b, &y_counts);
        if !is_ordinary_non_special(p, a, b, ord) || ord < min_order || !is_prime_u64(ord) {
            continue;
        }
        if let Some(req) = exact_order {
            if ord != req {
                continue;
            }
        }
        if let Some(av) = avoid_order {
            if ord == av {
                continue;
            }
        }
        let gen = find_deterministic_generator(p, a, b, ord);
        return Curve {
            p,
            a,
            b,
            order: ord,
            gen,
        };
    }
    // Fallback exhaustive scan if random scan missed an exact small order.
    for a in 1..p {
        for b in 1..p {
            let ord = exact_curve_order(p, a, b, &y_counts);
            if !is_ordinary_non_special(p, a, b, ord) || ord < min_order || !is_prime_u64(ord) {
                continue;
            }
            if let Some(req) = exact_order {
                if ord != req {
                    continue;
                }
            }
            if let Some(av) = avoid_order {
                if ord == av {
                    continue;
                }
            }
            let gen = find_deterministic_generator(p, a, b, ord);
            return Curve {
                p,
                a,
                b,
                order: ord,
                gen,
            };
        }
    }
    panic!("failed to select prime-order curve for p={p}");
}

/// Select a deterministic prime-order curve with a = -u^2 mod p and b = beta^2 mod p
/// so rank-2 cusp-passing rational sections Q_0(s), Q_1(s) exist on E_{s^2}.
pub fn select_cusp_section_curve(
    p: u64,
    seed: u64,
    min_order: u64,
) -> (Curve, u64, u64) {
    let y_counts = build_y_count_table(p);
    let mut rng = SplitMix64::new(seed);
    for _ in 0..50_000 {
        let u = 1 + rng.next_mod(p - 1);
        let beta = 1 + rng.next_mod(p - 1);
        let u2 = ((u as u128 * u as u128) % (p as u128)) as u64;
        let a = if u2 == 0 { 0 } else { p - u2 };
        let b = ((beta as u128 * beta as u128) % (p as u128)) as u64;
        let ord = exact_curve_order(p, a, b, &y_counts);
        if !is_ordinary_non_special(p, a, b, ord) || ord < min_order || !is_prime_u64(ord) {
            continue;
        }
        let gen = find_deterministic_generator(p, a, b, ord);
        let x1 = (2 * u) % p; // x1^2 = 4 u^2 = -4 a (mod p)
        return (
            Curve {
                p,
                a,
                b,
                order: ord,
                gen,
            },
            x1,
            beta,
        );
    }
    panic!("failed to select cusp-section prime-order curve for p={p}");
}

/// Select B factor-base points with distinct nonzero abscissas and T target points outside +-FB.
pub fn sample_factor_base_and_targets(
    curve: &Curve,
    b_size: usize,
    num_targets: usize,
    seed: u64,
) -> (Vec<Point>, Vec<Point>) {
    let mut rng = SplitMix64::new(seed);
    let mut fb = Vec::with_capacity(b_size);
    let mut used_x = Vec::with_capacity(b_size);
    while fb.len() < b_size {
        let s = 1 + rng.next_mod(curve.order - 1);
        let pt = curve.scalar_mul(s, curve.gen);
        if pt.inf || pt.x == 0 || pt.y == 0 || used_x.contains(&pt.x) {
            continue;
        }
        let canonical = if pt.y <= curve.p / 2 {
            pt
        } else {
            curve.neg_point_uncounted(pt)
        };
        used_x.push(canonical.x);
        fb.push(canonical);
    }
    let mut targets = Vec::with_capacity(num_targets);
    let mut used_target_pts = Vec::with_capacity(num_targets);
    while targets.len() < num_targets {
        let s = 1 + rng.next_mod(curve.order - 1);
        let pt = curve.scalar_mul(s, curve.gen);
        if pt.inf || pt.y == 0 || used_x.contains(&pt.x) || used_target_pts.contains(&pt) {
            continue;
        }
        used_target_pts.push(pt);
        targets.push(pt);
    }
    (fb, targets)
}
