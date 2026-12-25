#![forbid(unsafe_code)]

use std::collections::HashMap;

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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounts {
    pub muls: u64,
    pub invs: u64,
    pub steps: u64,
    pub rounds: u64,
    pub dp_hits: u64,
    pub doublings: u64,
    pub db_zero_events: u64,
}

impl OpCounts {
    pub fn ops(&self, inv_weight: u64) -> u64 {
        self.muls + inv_weight * self.invs
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= p as u128 {
        (s - p as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    res
}

/// Extended Euclidean modular inverse for nonzero `a` mod prime `p`.
pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(a != 0 && a < p, "fp_inv requires 0 < a < p");
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (p as i128, a as i128);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert!(r == 1, "modulus not coprime");
    if t < 0 {
        t += p as i128;
    }
    t as u64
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

/// Short Weierstrass curve y^2 = x^3 + a*x + b (mod p) of prime order `order`.
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub gx: u64,
    pub gy: u64,
    pub order: u64,
    pub dp_bits: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

impl Curve {
    pub fn find_prime_order(p: u64, dp_bits: u32) -> Self {
        let a = 1u64;
        for b in 1..p {
            // Check non-singular: 4a^3 + 27b^2 != 0 mod p
            let disc = fp_add(
                fp_mul(4, fp_mul(a, fp_mul(a, a, p), p), p),
                fp_mul(27, fp_mul(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let order = count_curve_points(p, a, b);
            if is_prime_u64(order) {
                // Find smallest x with a valid point (x, y), y != 0.
                for x in 0..p {
                    let rhs = fp_add(
                        fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(a, x, p), p),
                        b,
                        p,
                    );
                    if rhs == 0 {
                        continue;
                    }
                    if let Some(y) = sqrt_mod_p(rhs, p) {
                        return Self {
                            p,
                            a,
                            b,
                            gx: x,
                            gy: y,
                            order,
                            dp_bits,
                        };
                    }
                }
            }
        }
        panic!("no prime-order curve found for p={p}");
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = fp_mul(y, y, self.p);
                let rhs = fp_add(
                    fp_add(
                        fp_mul(fp_mul(x, x, self.p), x, self.p),
                        fp_mul(self.a, x, self.p),
                        self.p,
                    ),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = fp_add(fp_mul(3, fp_mul(x1, x1, p), p), self.a, p);
                    let den = fp_add(y1, y1, p);
                    let lam = fp_mul(num, fp_inv(den, p), p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x1, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let lam = fp_mul(fp_sub(y2, y1, p), fp_inv(fp_sub(x2, x1, p), p), p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn double_affine_counted(&self, x1: u64, y1: u64, counts: &mut OpCounts) -> Point {
        let p = self.p;
        if y1 == 0 {
            return Point::Inf;
        }
        let xx = fp_mul(x1, x1, p); // 1 mul
        let num = fp_add(fp_add(fp_add(xx, xx, p), xx, p), self.a, p);
        let den = fp_add(y1, y1, p);
        let inv = fp_inv(den, p); // 1 inv
        let lam = fp_mul(num, inv, p); // 1 mul
        let lam2 = fp_mul(lam, lam, p); // 1 sqr
        let x3 = fp_sub(fp_sub(lam2, x1, p), x1, p);
        let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p); // 1 mul
        counts.muls += 4;
        counts.invs += 1;
        counts.doublings += 1;
        Point::Affine(x3, y3)
    }

    pub fn scalar_mul(&self, mut k: u64, pt: Point) -> Point {
        let mut res = Point::Inf;
        let mut addend = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, addend);
            }
            addend = self.add(addend, addend);
            k >>= 1;
        }
        res
    }

    pub fn generator(&self) -> Point {
        Point::Affine(self.gx, self.gy)
    }

    #[inline]
    pub fn is_dp(&self, x: u64) -> bool {
        let mask = (1u64 << self.dp_bits) - 1;
        (x & mask) == 0
    }
}

fn count_curve_points(p: u64, a: u64, b: u64) -> u64 {
    let half = (p - 1) / 2;
    let mut total = 1u64; // point at infinity
    for x in 0..p {
        let rhs = fp_add(
            fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(a, x, p), p),
            b,
            p,
        );
        if rhs == 0 {
            total += 1;
        } else {
            let leg = fp_pow(rhs, half, p);
            if leg == 1 {
                total += 2;
            }
        }
    }
    total
}

/// Tonelli-Shanks modular square root for odd prime `p`.
fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if fp_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul(t, t, p);
        while tt != 1 {
            tt = fp_mul(tt, tt, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r)
}

/// Montgomery batch inversion for nonzero elements `vals`.
/// Charges exact cost: `3 * (len - 1)` muls + `1` inv when `len >= 1`.
pub fn montgomery_batch_inv(vals: &[u64], p: u64, counts: &mut OpCounts) -> Vec<u64> {
    let m = vals.len();
    if m == 0 {
        return Vec::new();
    }
    if m == 1 {
        counts.invs += 1;
        return vec![fp_inv(vals[0], p)];
    }
    let mut prefix = vec![0u64; m];
    prefix[0] = vals[0];
    for i in 1..m {
        prefix[i] = fp_mul(prefix[i - 1], vals[i], p);
    }
    let mut inv_all = fp_inv(prefix[m - 1], p);
    let mut out = vec![0u64; m];
    for i in (1..m).rev() {
        out[i] = fp_mul(inv_all, prefix[i - 1], p);
        inv_all = fp_mul(inv_all, vals[i], p);
    }
    out[0] = inv_all;
    counts.muls += 3 * (m as u64 - 1);
    counts.invs += 1;
    out
}

#[derive(Clone, Copy, Debug)]
struct StepEntry {
    x: u64,
    y: u64,
    u: u64,
    v: u64,
}

#[derive(Clone, Copy, Debug)]
struct Walker {
    x: u64,
    y: u64,
    a: u64,
    b: u64,
    prev_x: Option<u64>,
    steps_since_dp: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arm {
    PlainDpRho,
    BestOf2SharedPm,
}

impl Arm {
    pub fn as_str(&self) -> &'static str {
        match self {
            Arm::PlainDpRho => "plain_dp_rho",
            Arm::BestOf2SharedPm => "best_of_2_shared_pm",
        }
    }
}

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub recovered: bool,
    pub secret_match: bool,
    pub fruitless_cycle: bool,
    pub counts: OpCounts,
}

fn build_step_table(
    curve: &Curve,
    q: Point,
    table_size: usize,
    table_seed: u64,
) -> Vec<StepEntry> {
    let mut rng = Rng::new(table_seed ^ curve.p.wrapping_mul(0x9e37_79b9));
    let mut table = Vec::with_capacity(table_size);
    let g = curve.generator();
    while table.len() < table_size {
        let u = rng.next_range(1, curve.order);
        let v = rng.next_range(1, curve.order);
        let pt = curve.add(curve.scalar_mul(u, g), curve.scalar_mul(v, q));
        if let Point::Affine(x, y) = pt {
            table.push(StepEntry { x, y, u, v });
        }
    }
    table
}

fn init_walkers(curve: &Curve, q: Point, batch_w: usize, seed: u64) -> Vec<Walker> {
    let mut rng = Rng::new(seed ^ 0x517c_c1b7_2722_0a95);
    let g = curve.generator();
    let mut walkers = Vec::with_capacity(batch_w);
    while walkers.len() < batch_w {
        let a = rng.next_range(1, curve.order);
        let b = rng.next_range(1, curve.order);
        let pt = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, q));
        if let Point::Affine(x, y) = pt {
            walkers.push(Walker {
                x,
                y,
                a,
                b,
                prev_x: None,
                steps_since_dp: 0,
            });
        }
    }
    walkers
}

#[inline]
fn add_mod(a: u64, b: u64, n: u64) -> u64 {
    let s = a + b;
    if s >= n {
        s - n
    } else {
        s
    }
}

#[inline]
fn sub_mod(a: u64, b: u64, n: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + n - b
    }
}

/// Solve one blind `[x_secret]G = Q` instance using either `PlainDpRho` or `BestOf2SharedPm`.
pub fn solve_instance(
    curve: &Curve,
    arm: Arm,
    batch_w: usize,
    table_size: usize,
    table_seed: u64,
    instance_seed: u64,
) -> SolveResult {
    let mut secret_rng = Rng::new(instance_seed);
    let x_secret = secret_rng.next_range(2, curve.order - 1);
    let q = curve.scalar_mul(x_secret, curve.generator());
    let table = build_step_table(curve, q, table_size, table_seed);
    let mut walkers = init_walkers(curve, q, batch_w, secret_rng.next_u64());

    let mut counts = OpCounts::default();
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new(); // x -> (y, a, b)
    let p = curve.p;
    let n = curve.order;
    let max_steps = 200u64 * ((n as f64).sqrt() as u64 + 64);

    // Scratch buffers reused per round.
    let mut dx_indices: Vec<usize> = Vec::with_capacity(batch_w);
    let mut dx_vals: Vec<u64> = Vec::with_capacity(batch_w);
    let mut step_js: Vec<usize> = Vec::with_capacity(batch_w);
    let mut escape_indices: Vec<usize> = Vec::with_capacity(batch_w);

    while counts.steps < max_steps {
        counts.rounds += 1;
        dx_indices.clear();
        dx_vals.clear();
        step_js.clear();
        escape_indices.clear();

        for (i, w) in walkers.iter().enumerate() {
            let j = (w.x as usize) % table_size;
            let step = &table[j];
            if w.x == step.x {
                escape_indices.push(i);
            } else {
                let dx = fp_sub(step.x, w.x, p);
                dx_indices.push(i);
                dx_vals.push(dx);
                step_js.push(j);
            }
        }

        let invs = montgomery_batch_inv(&dx_vals, p, &mut counts);

        for k in 0..dx_indices.len() {
            let i = dx_indices[k];
            let j = step_js[k];
            let dx_inv = invs[k];
            let step = &table[j];
            let w = &mut walkers[i];
            let x1 = w.x;
            let y1 = w.y;

            match arm {
                Arm::PlainDpRho => {
                    let dy = fp_sub(step.y, y1, p);
                    let lam = fp_mul(dy, dx_inv, p); // 1 mul
                    let lam2 = fp_mul(lam, lam, p); // 1 sqr
                    let x3 = fp_sub(fp_sub(lam2, x1, p), step.x, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p); // 1 mul
                    counts.muls += 3;

                    w.prev_x = Some(x1);
                    w.x = x3;
                    w.y = y3;
                    w.a = add_mod(w.a, step.u, n);
                    w.b = add_mod(w.b, step.v, n);
                }
                Arm::BestOf2SharedPm => {
                    // Candidate + : P + R_j
                    let dy_p = fp_sub(step.y, y1, p);
                    let lam_p = fp_mul(dy_p, dx_inv, p); // 1 mul
                    let lam2_p = fp_mul(lam_p, lam_p, p); // 1 sqr
                    let x3_p = fp_sub(fp_sub(lam2_p, x1, p), step.x, p);

                    // Candidate - : P - R_j = P + (step.x, -step.y)
                    let neg_ry = fp_neg(step.y, p);
                    let dy_m = fp_sub(neg_ry, y1, p);
                    let lam_m = fp_mul(dy_m, dx_inv, p); // 1 mul
                    let lam2_m = fp_mul(lam_m, lam_m, p); // 1 sqr
                    let x3_m = fp_sub(fp_sub(lam2_m, x1, p), step.x, p);

                    let choose_plus = if w.prev_x == Some(x3_p) && w.prev_x != Some(x3_m) {
                        false
                    } else if w.prev_x == Some(x3_m) && w.prev_x != Some(x3_p) {
                        true
                    } else {
                        x3_p <= x3_m
                    };

                    let (x3, lam, sign_plus) = if choose_plus {
                        (x3_p, lam_p, true)
                    } else {
                        (x3_m, lam_m, false)
                    };
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p); // 1 mul
                    counts.muls += 5;

                    w.prev_x = Some(x1);
                    w.x = x3;
                    w.y = y3;
                    if sign_plus {
                        w.a = add_mod(w.a, step.u, n);
                        w.b = add_mod(w.b, step.v, n);
                    } else {
                        w.a = sub_mod(w.a, step.u, n);
                        w.b = sub_mod(w.b, step.v, n);
                    }
                }
            }
            counts.steps += 1;
        }

        // Escape any dx == 0 collisions by doubling 2P.
        for i in escape_indices.iter().copied() {
            let w = &mut walkers[i];
            let prev_x = w.x;
            match curve.double_affine_counted(w.x, w.y, &mut counts) {
                Point::Affine(x3, y3) => {
                    w.prev_x = Some(prev_x);
                    w.x = x3;
                    w.y = y3;
                    w.a = add_mod(w.a, w.a, n);
                    w.b = add_mod(w.b, w.b, n);
                }
                Point::Inf => {
                    let step = &table[0];
                    w.prev_x = Some(prev_x);
                    w.x = step.x;
                    w.y = step.y;
                    w.a = step.u;
                    w.b = step.v;
                }
            }
            counts.steps += 1;
        }

        // Check distinguished points and escape DP-free cycles.
        let max_no_dp = 64u64 << curve.dp_bits;
        for wk in &mut walkers {
            let w = *wk;
            if curve.is_dp(w.x) {
                wk.steps_since_dp = 0;
                counts.dp_hits += 1;
                if let Some(&(y0, a0, b0)) = dp_table.get(&w.x) {
                    let (da, db) = if w.y == y0 {
                        (sub_mod(w.a, a0, n), sub_mod(b0, w.b, n))
                    } else {
                        (add_mod(w.a, a0, n), fp_neg(add_mod(w.b, b0, n), n))
                    };
                    if db == 0 {
                        counts.db_zero_events += 1;
                        // Escape walker with doubling 2P so we do not loop.
                        if let Point::Affine(x3, y3) =
                            curve.double_affine_counted(wk.x, wk.y, &mut counts)
                        {
                            wk.prev_x = Some(wk.x);
                            wk.x = x3;
                            wk.y = y3;
                            wk.a = add_mod(wk.a, wk.a, n);
                            wk.b = add_mod(wk.b, wk.b, n);
                            wk.steps_since_dp = 0;
                        }
                        continue;
                    }
                    let recovered_x = ((da as u128 * fp_inv(db, n) as u128) % n as u128) as u64;
                    return SolveResult {
                        recovered: true,
                        secret_match: recovered_x == x_secret,
                        fruitless_cycle: false,
                        counts,
                    };
                } else {
                    dp_table.insert(w.x, (w.y, w.a, w.b));
                }
            } else {
                wk.steps_since_dp += 1;
                if wk.steps_since_dp >= max_no_dp {
                    // Escape DP-free cycle with deterministic re-randomized point `a*G + b*Q`.
                    let a_new = secret_rng.next_range(1, n);
                    let b_new = secret_rng.next_range(1, n);
                    let pt = curve.add(
                        curve.scalar_mul(a_new, curve.generator()),
                        curve.scalar_mul(b_new, q),
                    );
                    if let Point::Affine(x3, y3) = pt {
                        wk.prev_x = None;
                        wk.x = x3;
                        wk.y = y3;
                        wk.a = a_new;
                        wk.b = b_new;
                        wk.steps_since_dp = 0;
                        counts.doublings += 1;
                        counts.muls += 2 * (64 - n.leading_zeros() as u64);
                    }
                }
            }
        }
    }

    SolveResult {
        recovered: false,
        secret_match: false,
        fruitless_cycle: true,
        counts,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prime_order_curves_valid() {
        for (p, dp_bits) in [(65537u64, 3u32), (262147u64, 4u32), (1048583u64, 5u32)] {
            let c = Curve::find_prime_order(p, dp_bits);
            assert!(is_prime_u64(c.order));
            assert!(c.is_on_curve(c.generator()));
            assert_eq!(c.scalar_mul(c.order, c.generator()), Point::Inf);
            let dbl = c.add(c.generator(), c.generator());
            let mut cnt = OpCounts::default();
            assert_eq!(c.double_affine_counted(c.gx, c.gy, &mut cnt), dbl);
        }
    }

    #[test]
    fn montgomery_batch_inv_exact() {
        let p = 65537u64;
        let vals = [3u64, 7, 19, 12345, 65536];
        let mut counts = OpCounts::default();
        let invs = montgomery_batch_inv(&vals, p, &mut counts);
        for (&v, &inv) in vals.iter().zip(invs.iter()) {
            assert_eq!(fp_mul(v, inv, p), 1);
        }
        assert_eq!(counts.muls, 3 * (vals.len() as u64 - 1));
        assert_eq!(counts.invs, 1);
    }

    #[test]
    fn blind_solve_both_arms_and_aa_identical() {
        let c = Curve::find_prime_order(65537, 3);
        for w in [1usize, 4, 32] {
            for s in 0..10u64 {
                let seed = 1000 + s * 37;
                let r_plain_a = solve_instance(&c, Arm::PlainDpRho, w, 32, 777, seed);
                let r_plain_b = solve_instance(&c, Arm::PlainDpRho, w, 32, 777, seed);
                let r_bo2 = solve_instance(&c, Arm::BestOf2SharedPm, w, 32, 777, seed);

                assert!(r_plain_a.recovered && r_plain_a.secret_match && !r_plain_a.fruitless_cycle);
                assert!(r_bo2.recovered && r_bo2.secret_match && !r_bo2.fruitless_cycle);
                assert_eq!(r_plain_a.counts, r_plain_b.counts);
            }
        }
    }
}
