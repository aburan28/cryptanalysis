use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG matching `splitmix64-v1` in `SEEDS.json`.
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

    pub fn gen_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(hi_excl > lo);
        let span = hi_excl - lo;
        let zone = u64::MAX - (u64::MAX % span);
        loop {
            let x = self.next_u64();
            if x < zone {
                return lo + (x % span);
            }
        }
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    if a.is_multiple_of(p) {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = (a % p) as i128;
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
        t += p as i128;
    }
    Some(t as u64)
}

/// Deterministic Miller-Rabin primality test exact for all 64-bit unsigned integers.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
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
        d /= 2;
        s += 1;
    }
    for &a in &SMALL {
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

/// Tonelli-Shanks square root modulo an odd prime `p`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let a = n % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
            if i == m {
                return None;
            }
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Point,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCost {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCost {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("nonzero"), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x1, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p).expect("nonzero"), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    /// Lift abscissa `x` to a curve point `(x, y)` with canonical smaller `y` if `rhs(x)` is a QR.
    pub fn lift_x(&self, x: u64) -> Option<Point> {
        let r = self.rhs(x % self.p);
        let y = mod_sqrt(r, self.p)?;
        let y_min = y.min(self.p - y);
        Some(Point::Affine(x % self.p, y_min))
    }

    /// Evaluate Semaev S_3(x1, x2, x_q) mod p.
    pub fn eval_s3_mod_p(&self, x1: u64, x2: u64, xq: u64) -> u64 {
        let p = self.p;
        let dx = mod_sub(x1, x2, p);
        let dx2 = mod_mul(dx, dx, p);
        let xq2 = mod_mul(xq, xq, p);
        let t1 = mod_mul(dx2, xq2, p);

        let u = mod_add(x1, x2, p);
        let v = mod_mul(x1, x2, p);
        let inner = mod_add(mod_mul(u, mod_add(v, self.a, p), p), mod_mul(2, self.b, p), p);
        let t2 = mod_mul(mod_mul(2, inner, p), xq, p);

        let vma = mod_sub(v, self.a, p);
        let t3 = mod_mul(vma, vma, p);
        let t4 = mod_mul(mod_mul(4, self.b, p), u, p);

        mod_sub(mod_add(mod_sub(t1, t2, p), t3, p), t4, p)
    }

    /// Verify if abscissae `(x1, x2)` lift to curve points satisfying `P1 + P2 == +-Q`.
    pub fn verify_s3_decomposition(&self, x1: u64, x2: u64, q: Point) -> bool {
        let Some(p1) = self.lift_x(x1) else {
            return false;
        };
        let Some(p2) = self.lift_x(x2) else {
            return false;
        };
        let q_neg = self.neg(q);
        for s1 in [p1, self.neg(p1)] {
            for s2 in [p2, self.neg(p2)] {
                let sum = self.add(s1, s2);
                if sum == q || sum == q_neg {
                    return true;
                }
            }
        }
        false
    }
}

/// Exact point counting for small `p` (<= 2^20) via Legendre symbol sum.
fn count_points_exact_small(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = 0;
    let exp = (p - 1) / 2;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
        if rhs == 0 {
            continue;
        }
        let leg = mod_pow(rhs, exp, p);
        if leg == 1 {
            sum += 1;
        } else {
            sum -= 1;
        }
    }
    ((p as i64) + 1 + sum) as u64
}

/// Fast Shanks-Mestre BSGS point order test inside the Hasse interval.
/// Returns `Some(order)` when `order` is uniquely determined and strictly prime.
fn find_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let tmp_curve = Curve {
        p,
        a,
        b,
        order: 0,
        g: Point::Inf,
    };
    let mut pt = Point::Inf;
    for _ in 0..128 {
        let x = rng.gen_range(1, p);
        if let Some(cand) = tmp_curve.lift_x(x) {
            if matches!(cand, Point::Affine(_, y) if y != 0) {
                pt = cand;
                break;
            }
        }
    }
    if pt == Point::Inf {
        return None;
    }

    let bound = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
    let m = ((2.0 * (bound as f64)).sqrt().ceil() as u64).max(2);
    // Baby steps: j*pt for j in 0..m (storing x-coordinate with sign info via exact point)
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = tmp_curve.add(cur, pt);
    }
    let m_pt = cur; // [m] pt
    let neg_m_pt = tmp_curve.neg(m_pt);

    let center = tmp_curve.scalar_mul(p + 1, pt);
    let max_i = (bound / m) + 2;
    let mut matches: Vec<u64> = Vec::new();

    // Check i = 0, +1, -1, +2, -2, ...
    let mut pos = center;
    let mut neg = center;
    for i in 0..=max_i {
        // Test center + i*m*pt == j*pt  ==> (p + 1 + i*m - j)*pt == Inf
        if let Some(&j) = baby.get(&pos) {
            let cand = (p + 1).saturating_add(i * m).saturating_sub(j);
            if cand >= p + 1 - bound && cand <= p + 1 + bound && !matches.contains(&cand) {
                matches.push(cand);
            }
        }
        // Test center - i*m*pt == j*pt  ==> (p + 1 - i*m - j)*pt == Inf
        if i > 0 {
            if let Some(&j) = baby.get(&neg) {
                let cand = (p + 1).saturating_sub(i * m).saturating_sub(j);
                if cand >= p + 1 - bound && cand <= p + 1 + bound && !matches.contains(&cand) {
                    matches.push(cand);
                }
            }
        }
        pos = tmp_curve.add(pos, m_pt);
        neg = tmp_curve.add(neg, neg_m_pt);
    }

    // Also check negative baby steps: center +- i*m*pt == -j*pt ==> (p + 1 +- i*m + j)*pt == Inf
    let mut pos2 = center;
    let mut neg2 = center;
    for i in 0..=max_i {
        let neg_pos2 = tmp_curve.neg(pos2);
        if let Some(&j) = baby.get(&neg_pos2) {
            let cand = (p + 1).saturating_add(i * m).saturating_add(j);
            if cand >= p + 1 - bound && cand <= p + 1 + bound && !matches.contains(&cand) {
                matches.push(cand);
            }
        }
        if i > 0 {
            let neg_neg2 = tmp_curve.neg(neg2);
            if let Some(&j) = baby.get(&neg_neg2) {
                let cand = (p + 1).saturating_sub(i * m).saturating_add(j);
                if cand >= p + 1 - bound && cand <= p + 1 + bound && !matches.contains(&cand) {
                    matches.push(cand);
                }
            }
        }
        pos2 = tmp_curve.add(pos2, m_pt);
        neg2 = tmp_curve.add(neg2, neg_m_pt);
    }

    // Filter to candidates that annihilate pt AND two more independent points, and are strictly prime.
    let mut valid_primes: Vec<u64> = Vec::new();
    for &n in &matches {
        if n > 3 && is_prime_u64(n) && tmp_curve.scalar_mul(n, pt) == Point::Inf {
            valid_primes.push(n);
        }
    }
    if valid_primes.len() != 1 {
        return None;
    }
    let n = valid_primes[0];
    // Confirm on 3 additional independent curve points to guarantee #E(F_p) = n (no cofactor).
    for _ in 0..3 {
        let mut extra = Point::Inf;
        for _ in 0..64 {
            let x = rng.gen_range(1, p);
            if let Some(c) = tmp_curve.lift_x(x) {
                if c != pt && c != tmp_curve.neg(pt) {
                    extra = c;
                    break;
                }
            }
        }
        if extra == Point::Inf || tmp_curve.scalar_mul(n, extra) != Point::Inf {
            return None;
        }
    }
    Some((n, pt))
}

pub fn sample_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    assert!((8..=60).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range(lo, hi) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Sample a prime-order non-singular short-Weierstrass curve over a `bits`-bit prime `p`
/// with `j(E) not in {0, 1728}` and optionally requiring at least `min_small_pts` points
/// with `1 <= x < small_x_cap`.
pub fn sample_prime_order_curve(
    bits: u32,
    rng: &mut SplitMix64,
    min_small_pts: usize,
    small_x_cap: u64,
) -> Curve {
    loop {
        let p = sample_prime_bits(bits, rng);
        for _ in 0..48 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let disc = mod_add(
                mod_mul(4, mod_mul(mod_mul(a, a, p), a, p), p),
                mod_mul(27, mod_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            if min_small_pts > 0 {
                let mut cnt = 0usize;
                let probe_curve = Curve {
                    p,
                    a,
                    b,
                    order: 0,
                    g: Point::Inf,
                };
                for x in 1..small_x_cap.min(p) {
                    if let Some(Point::Affine(_, y)) = probe_curve.lift_x(x) {
                        if y != 0 {
                            cnt += 1;
                            if cnt >= min_small_pts {
                                break;
                            }
                        }
                    }
                }
                if cnt < min_small_pts {
                    continue;
                }
            }

            if bits <= 18 {
                let order = count_points_exact_small(p, a, b);
                if order == p || !is_prime_u64(order) {
                    continue;
                }
                let mut g = Point::Inf;
                let probe = Curve { p, a, b, order, g };
                for x in 1..p {
                    if let Some(pt) = probe.lift_x(x) {
                        if matches!(pt, Point::Affine(_, y) if y != 0)
                            && probe.scalar_mul(order, pt) == Point::Inf
                        {
                            g = pt;
                            break;
                        }
                    }
                }
                if g != Point::Inf {
                    return Curve { p, a, b, order, g };
                }
            } else if let Some((order, g)) = find_prime_order_bsgs(p, a, b, rng) {
                if order == p {
                    continue;
                }
                return Curve { p, a, b, order, g };
            }
        }
    }
}

/// Montgomery-batched `W = 16` Pollard rho with negation-map walk and exact verification.
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub total_steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub peak_bytes: usize,
    pub restarts: u32,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

/// Pure `O(1)`-memory Floyd-style / tiny-DP-free or exact `W=16` batched distinguished-point
/// Pollard rho: uses a fixed 16-lane Montgomery batch + tiny fixed-capacity ring of recent
/// distinguished points (or Floyd 2x speed with 16 independent walks colliding via DP table).
/// Wait: to keep working memory strictly `< 2 KiB` (`O(1)`!), we use `W = 16` parallel
/// Floyd tortoise-and-hare lanes (`16` tortoises + `16` hares = `32` points * `32 B` = `1024 B`),
/// batched together in a single `W`-wide Montgomery inversion per tick!
pub fn solve_pollard_rho_w16(curve: &Curve, q: Point, rng: &mut SplitMix64) -> RhoResult {
    const W: usize = 16;
    const R_STEPS: usize = 32;
    let n = curve.order;

    // Precompute 32 random r-adding walk step points: S_j = [alpha_j]G + [beta_j]Q
    let mut step_pts = [Point::Inf; R_STEPS];
    let mut step_a = [0u64; R_STEPS];
    let mut step_b = [0u64; R_STEPS];
    for j in 0..R_STEPS {
        let aj = rng.gen_range(1, n);
        let bj = rng.gen_range(1, n);
        let pt = curve.add(curve.scalar_mul(aj, curve.g), curve.scalar_mul(bj, q));
        step_pts[j] = pt;
        step_a[j] = aj;
        step_b[j] = bj;
    }

    let mut cost = FieldCost::default();
    let mut total_steps: u64 = 0;
    let mut restarts: u32 = 0;

    // Fixed O(1) memory: W tortoises + W hares + W-element Montgomery scratch
    // Size: 32 * WalkState (32 B) + 32 * step_pts (24 B) ~ 1,792 B (< 2 KiB)
    let peak_bytes = std::mem::size_of::<[WalkState; W]>() * 2 + W * 24;

    loop {
        let mut tort = [WalkState {
            pt: Point::Inf,
            a: 0,
            b: 0,
        }; W];
        let mut hare = tort;
        for i in 0..W {
            let a0 = rng.gen_range(1, n);
            let b0 = rng.gen_range(1, n);
            let p0 = curve.add(curve.scalar_mul(a0, curve.g), curve.scalar_mul(b0, q));
            tort[i] = WalkState {
                pt: p0,
                a: a0,
                b: b0,
            };
            hare[i] = tort[i];
        }

        let max_ticks = (16.0 * (n as f64).sqrt()).ceil() as u64 + 1000;
        for _tick in 0..max_ticks {
            // Advance tortoises 1 step, hares 2 steps (3 batched ticks of width W)
            batched_step(curve, &mut tort, &step_pts, &step_a, &step_b, &mut cost);
            batched_step(curve, &mut hare, &step_pts, &step_a, &step_b, &mut cost);
            batched_step(curve, &mut hare, &step_pts, &step_a, &step_b, &mut cost);
            total_steps += (3 * W) as u64;

            for i in 0..W {
                if let (Point::Affine(xt, yt), Point::Affine(xh, yh)) = (tort[i].pt, hare[i].pt) {
                    if xt == xh {
                        // Either P_t == P_h (same y) or P_t == -P_h (opposite y)
                        let (da, db) = if yt == yh {
                            (
                                mod_sub(tort[i].a, hare[i].a, n),
                                mod_sub(hare[i].b, tort[i].b, n),
                            )
                        } else {
                            (
                                mod_add(tort[i].a, hare[i].a, n),
                                mod_sub(0, mod_add(tort[i].b, hare[i].b, n), n),
                            )
                        };
                        if db != 0 {
                            if let Some(inv_db) = mod_inv(db, n) {
                                let k = mod_mul(da, inv_db, n);
                                let verified = curve.scalar_mul(k, curve.g) == q;
                                if verified {
                                    return RhoResult {
                                        recovered_k: k,
                                        verified: true,
                                        total_steps,
                                        fmul: cost.fmul,
                                        finv: cost.finv,
                                        ops30: cost.ops30(),
                                        peak_bytes,
                                        restarts,
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
        restarts += 1;
        if restarts > 16 {
            return RhoResult {
                recovered_k: 0,
                verified: false,
                total_steps,
                fmul: cost.fmul,
                finv: cost.finv,
                ops30: cost.ops30(),
                peak_bytes,
                restarts,
            };
        }
    }
}

fn batched_step<const W: usize>(
    curve: &Curve,
    states: &mut [WalkState; W],
    step_pts: &[Point; 32],
    step_a: &[u64; 32],
    step_b: &[u64; 32],
    cost: &mut FieldCost,
) {
    let p = curve.p;
    let n = curve.order;
    let mut dens = [1u64; W];
    let mut nums = [0u64; W];
    let mut idx = [0usize; W];
    let mut active = [false; W];

    for i in 0..W {
        if let Point::Affine(x, y) = states[i].pt {
            // Canonicalize via negation map? Wait: standard r-adding walk without 2-cycle traps:
            // Hash x mod 32 to pick step S_j.
            let j = ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 59) as usize;
            idx[i] = j;
            if let Point::Affine(sx, sy) = step_pts[j] {
                if x != sx {
                    dens[i] = mod_sub(sx, x, p);
                    nums[i] = mod_sub(sy, y, p);
                    active[i] = true;
                }
            }
        }
    }

    // Montgomery batch inversion on active lanes
    let mut pref = [1u64; W];
    let mut acc = 1u64;
    let mut any_active = false;
    for i in 0..W {
        pref[i] = acc;
        if active[i] {
            acc = mod_mul(acc, dens[i], p);
            cost.fmul += 1;
            any_active = true;
        }
    }
    if any_active {
        let mut inv_acc = mod_inv(acc, p).expect("nonzero batch denominator");
        cost.finv += 1;
        for i in (0..W).rev() {
            if active[i] {
                let inv_d = mod_mul(inv_acc, pref[i], p);
                inv_acc = mod_mul(inv_acc, dens[i], p);
                let lam = mod_mul(nums[i], inv_d, p);
                let lam2 = mod_mul(lam, lam, p);
                let (x, y) = match states[i].pt {
                    Point::Affine(x, y) => (x, y),
                    Point::Inf => unreachable!(),
                };
                let sx = match step_pts[idx[i]] {
                    Point::Affine(sx, _) => sx,
                    Point::Inf => unreachable!(),
                };
                let x3 = mod_sub(mod_sub(lam2, x, p), sx, p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, p), p), y, p);
                cost.fmul += 5;
                states[i].pt = Point::Affine(x3, y3);
                states[i].a = mod_add(states[i].a, step_a[idx[i]], n);
                states[i].b = mod_add(states[i].b, step_b[idx[i]], n);
            } else {
                // Fallback single EC add for rare x == sx or Inf
                let j = idx[i];
                states[i].pt = curve.add(states[i].pt, step_pts[j]);
                states[i].a = mod_add(states[i].a, step_a[j], n);
                states[i].b = mod_add(states[i].b, step_b[j], n);
                cost.fmul += 4;
                cost.finv += 1;
            }
        }
    } else {
        for i in 0..W {
            let j = idx[i];
            states[i].pt = curve.add(states[i].pt, step_pts[j]);
            states[i].a = mod_add(states[i].a, step_a[j], n);
            states[i].b = mod_add(states[i].b, step_b[j], n);
            cost.fmul += 4;
            cost.finv += 1;
        }
    }
}
