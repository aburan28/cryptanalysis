#![forbid(unsafe_code)]

pub mod cold_ddh;
pub mod maurer_wolf;
pub mod oracle;
pub mod weak_ddh;

use crate::maurer_wolf::{
    find_smooth_aux_curve, maurer_wolf_solve, run_aux_smooth_census, smoothness_bound, AuxCurve,
    SmoothCensus,
};
use crate::oracle::OpaqueCdhOracle;
use std::collections::HashMap;

/// Deterministic splitmix64 PRNG (v1).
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
}

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul(base, base, m);
        }
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn lcm_u64(a: u64, b: u64) -> u64 {
    if a == 0 || b == 0 {
        return 0;
    }
    let g = gcd_u64(a, b);
    ((a / g) as u128 * b as u128).min(u64::MAX as u128) as u64
}

pub fn extended_gcd(a: i128, b: i128) -> (i128, i128, i128) {
    if b == 0 {
        (a, 1, 0)
    } else {
        let (g, x, y) = extended_gcd(b, a % b);
        (g, y, x - (a / b) * y)
    }
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let (g, x, _) = extended_gcd((a % m) as i128, m as i128);
    if g != 1 {
        return None;
    }
    let mut r = x % (m as i128);
    if r < 0 {
        r += m as i128;
    }
    Some(r as u64)
}

/// Exact CRT combination for coprime moduli m1, m2.
pub fn crt_pair(r1: u64, m1: u64, r2: u64, m2: u64) -> (u64, u64) {
    let inv = mod_inv(m1 % m2, m2).expect("crt_pair requires coprime moduli");
    let diff = mod_sub(r2 % m2, r1 % m2, m2);
    let t = mod_mul(diff, inv, m2);
    let m = (m1 as u128 * m2 as u128) as u64;
    let r = ((r1 as u128 + (m1 as u128) * (t as u128)) % (m as u128)) as u64;
    (r, m)
}

/// Deterministic Miller-Rabin primality test for all u64.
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
    while d & 1 == 0 {
        d >>= 1;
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
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}

/// Legendre symbol (a | p) for odd prime p: returns -1, 0, or 1.
pub fn legendre(a: u64, p: u64) -> i8 {
    let am = a % p;
    if am == 0 {
        return 0;
    }
    let r = mod_pow(am, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks modular square root mod odd prime p.
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let am = a % p;
    if am == 0 {
        return Some(0);
    }
    if legendre(am, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(am, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(am, q, p);
    let mut r = mod_pow(am, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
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

/// Exact prime factorization of u64 (trial division + Pollard rho for larger composites).
pub fn factorize_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut d = 2u64;
    while d * d <= n && d <= 10_000 {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        let mut rem = Vec::new();
        factor_rec(n, &mut rem);
        rem.sort_unstable();
        for p in rem {
            if let Some(last) = out.last_mut() {
                if last.0 == p {
                    last.1 += 1;
                    continue;
                }
            }
            out.push((p, 1));
        }
    }
    out
}

fn pollard_rho_int(n: u64) -> u64 {
    if n.is_multiple_of(2) {
        return 2;
    }
    for c in 1u64..1000 {
        let f = |x: u64| mod_add(mod_mul(x, x, n), c, n);
        let mut x = 2u64;
        let mut y = 2u64;
        let mut d = 1u64;
        while d == 1 {
            x = f(x);
            y = f(f(y));
            d = gcd_u64(x.abs_diff(y), n);
        }
        if d != n {
            return d;
        }
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return d;
        }
        d += 2;
    }
    n
}

fn factor_rec(n: u64, out: &mut Vec<u64>) {
    if n <= 1 {
        return;
    }
    if is_prime_u64(n) {
        out.push(n);
        return;
    }
    let d = pollard_rho_int(n);
    factor_rec(d, out);
    factor_rec(n / d, out);
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl EcCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a: a % p,
            b: b % p,
        }
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    EcPoint::Affine(x, 0)
                } else {
                    EcPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (p, EcPoint::Inf) => p,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("ec double inv"), p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("ec add inv"), p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut base: EcPoint, mut k: u64) -> EcPoint {
        let mut res = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        res
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Option<EcPoint> {
        let p = self.p;
        for _ in 0..256 {
            let x = rng.next_u64() % p;
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = mod_sqrt(rhs, p) {
                let y_choice = if (rng.next_u64() & 1) == 0 || y == 0 {
                    y
                } else {
                    p - y
                };
                return Some(EcPoint::Affine(x, y_choice));
            }
        }
        None
    }

    pub fn quadratic_twist(&self) -> EcCurve {
        let p = self.p;
        let mut d = 2u64;
        while legendre(d, p) != -1 {
            d += 1;
        }
        let d2 = mod_mul(d, d, p);
        let d3 = mod_mul(d2, d, p);
        EcCurve::new(p, mod_mul(self.a, d2, p), mod_mul(self.b, d3, p))
    }
}

/// Exact point order given a known annihilator n0 (with [n0]P == O).
fn exact_point_order(curve: &EcCurve, pt: EcPoint, n0: u64) -> u64 {
    let mut ord = n0;
    for (q, _) in factorize_u64(n0) {
        while ord.is_multiple_of(q) && curve.scalar_mul(pt, ord / q) == EcPoint::Inf {
            ord /= q;
        }
    }
    ord
}

/// Find one annihilator n in [lo, hi] for point pt using BSGS.
fn find_annihilator_in_interval(curve: &EcCurve, pt: EcPoint, lo: u64, hi: u64) -> u64 {
    let width = hi - lo + 1;
    let m = (width as f64).sqrt().ceil() as u64 + 1;
    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity((m as usize) * 2);
    let mut cur = EcPoint::Inf;
    for j in 0..m {
        baby.entry(curve.neg(cur)).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let step = curve.scalar_mul(pt, m);
    let mut giant = curve.scalar_mul(pt, lo);
    let max_i = width / m + 2;
    for i in 0..=max_i {
        if let Some(&j) = baby.get(&giant) {
            let n = lo + i * m + j;
            if n <= hi && curve.scalar_mul(pt, n) == EcPoint::Inf {
                return n;
            }
        }
        giant = curve.add(giant, step);
    }
    panic!("BSGS failed to find annihilator in Hasse interval [{lo}, {hi}]");
}

/// Exact point count #E(F_p) via Legendre sum (p <= 2048) or Mestre-Shanks Hasse-interval BSGS.
pub fn count_curve_order(curve: &EcCurve, seed: u64) -> u64 {
    let p = curve.p;
    if p <= 2048 {
        let mut cnt = 1u64; // point at infinity
        for x in 0..p {
            let rhs = mod_add(
                mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(curve.a, x, p), p),
                curve.b,
                p,
            );
            let leg = legendre(rhs, p);
            cnt = (cnt as i64 + 1 + leg as i64) as u64;
        }
        return cnt;
    }
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let twist = curve.quadratic_twist();
    let mut rng = SplitMix64::new(seed ^ p);
    let mut lcm_e = 1u64;
    let mut lcm_t = 1u64;

    for iter in 0..128 {
        let use_curve = iter % 2 == 0;
        let c = if use_curve { curve } else { &twist };
        if let Some(pt) = c.random_point(&mut rng) {
            if pt == EcPoint::Inf {
                continue;
            }
            let ann = find_annihilator_in_interval(c, pt, lo, hi);
            let ord = exact_point_order(c, pt, ann);
            if use_curve {
                lcm_e = lcm_u64(lcm_e, ord);
            } else {
                lcm_t = lcm_u64(lcm_t, ord);
            }
            // Count candidates n in [lo, hi] with lcm_e | n and lcm_t | (2p + 2 - n).
            let first = lo.div_ceil(lcm_e) * lcm_e;
            let mut n = first;
            let mut cand_count = 0u64;
            let mut last_cand = 0u64;
            while n <= hi {
                let nt = 2 * p + 2 - n;
                if nt.is_multiple_of(lcm_t) {
                    cand_count += 1;
                    last_cand = n;
                    if cand_count > 1 {
                        break;
                    }
                }
                n += lcm_e;
            }
            if cand_count == 1 {
                return last_cand;
            }
        }
    }
    panic!("count_curve_order did not converge for p={p}");
}

/// Find a generator of exact order `order` on a cyclic elliptic curve (returns None if non-cyclic).
pub fn find_generator_of_order(
    curve: &EcCurve,
    order: u64,
    factors: &[(u64, u32)],
    seed: u64,
) -> Option<EcPoint> {
    let mut rng = SplitMix64::new(seed ^ order);
    for _ in 0..64 {
        if let Some(pt) = curve.random_point(&mut rng) {
            if pt == EcPoint::Inf {
                continue;
            }
            if curve.scalar_mul(pt, order) != EcPoint::Inf {
                continue;
            }
            let mut is_gen = true;
            for &(q, _) in factors {
                if curve.scalar_mul(pt, order / q) == EcPoint::Inf {
                    is_gen = false;
                    break;
                }
            }
            if is_gen {
                return Some(pt);
            }
        }
    }
    None
}

/// Sample a prime-order non-anomalous, non-special-j curve E(F_p) of exact bit-length `bits`.
pub fn sample_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (EcCurve, EcPoint, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = lo + (rng.next_u64() % (hi - lo + 1));
        let p = (cand | 1) & hi;
        if p < lo || !is_prime_u64(p) || p < 100 {
            continue;
        }
        for _ in 0..16 {
            let a = 1 + (rng.next_u64() % (p - 1));
            let b = 1 + (rng.next_u64() % (p - 1));
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let curve = EcCurve::new(p, a, b);
            let order = count_curve_order(&curve, rng.next_u64());
            if order != p && is_prime_u64(order) {
                for _ in 0..32 {
                    if let Some(g) = curve.random_point(rng) {
                        if g != EcPoint::Inf && curve.scalar_mul(g, order) == EcPoint::Inf {
                            return (curve, g, order);
                        }
                    }
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub wall_ms: f64,
}

/// Cold W=16 Teske-adding cycle-free Pollard rho (Brent cycle detection) on prime-order E(F_p).
pub fn pollard_rho_w16(
    curve: EcCurve,
    g: EcPoint,
    order: u64,
    q_target: EcPoint,
    walk_width: usize,
    seed: u64,
) -> RhoSolveResult {
    let t0 = std::time::Instant::now();
    if q_target == EcPoint::Inf {
        return RhoSolveResult {
            k_rec: 0,
            verified: true,
            steps: 0,
            restarts: 0,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        };
    }
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut r_pts = Vec::with_capacity(walk_width);
        let mut r_a = Vec::with_capacity(walk_width);
        let mut r_b = Vec::with_capacity(walk_width);
        for _ in 0..walk_width {
            let ra = 1 + (rng.next_u64() % (order - 1));
            let rb = 1 + (rng.next_u64() % (order - 1));
            let pt = curve.add(curve.scalar_mul(g, ra), curve.scalar_mul(q_target, rb));
            r_pts.push(pt);
            r_a.push(ra);
            r_b.push(rb);
        }

        let step = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64) {
            let idx = match pt {
                EcPoint::Inf => 0,
                EcPoint::Affine(x, _) => (x as usize) % walk_width,
            };
            let npt = curve.add(pt, r_pts[idx]);
            let na = mod_add(a, r_a[idx], order);
            let nb = mod_add(b, r_b[idx], order);
            (npt, na, nb)
        };

        let a0 = 1 + (rng.next_u64() % (order - 1));
        let b0 = 1 + (rng.next_u64() % (order - 1));
        let p0 = curve.add(curve.scalar_mul(g, a0), curve.scalar_mul(q_target, b0));

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step(p0, a0, b0);
        total_steps += 1;

        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power *= 2;
                lam = 0;
            }
            let next = step(hare_p, hare_a, hare_b);
            hare_p = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            total_steps += 1;
        }

        let db = mod_sub(tort_b, hare_b, order);
        if db != 0 {
            let da = mod_sub(hare_a, tort_a, order);
            if let Some(inv_db) = mod_inv(db, order) {
                let k_rec = mod_mul(da, inv_db, order);
                if curve.scalar_mul(g, k_rec) == q_target {
                    return RhoSolveResult {
                        k_rec,
                        verified: true,
                        steps: total_steps,
                        restarts,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    };
                }
            }
        }
        restarts += 1;
    }
}

/// Exact tie-corrected Mann-Whitney ROC AUC comparing positive (`pos`) vs negative (`neg`) scores.
pub fn roc_auc(pos: &[f64], neg: &[f64]) -> f64 {
    let n1 = pos.len();
    let n0 = neg.len();
    if n1 == 0 || n0 == 0 {
        return 0.5;
    }
    let mut all = Vec::with_capacity(n1 + n0);
    for &v in pos {
        all.push((v, true));
    }
    for &v in neg {
        all.push((v, false));
    }
    all.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut rank_sum_pos = 0.0f64;
    let mut i = 0;
    while i < all.len() {
        let mut j = i + 1;
        while j < all.len() && (all[j].0 - all[i].0).abs() <= 1e-15 {
            j += 1;
        }
        // 1-indexed average rank for tie block [i, j)
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        let mut pos_in_block = 0usize;
        for item in &all[i..j] {
            if item.1 {
                pos_in_block += 1;
            }
        }
        rank_sum_pos += (pos_in_block as f64) * avg_rank;
        i = j;
    }
    let n1f = n1 as f64;
    let n0f = n0 as f64;
    let u = rank_sum_pos - n1f * (n1f + 1.0) / 2.0;
    u / (n1f * n0f)
}

/// Two-sample Welch Z-score: (mean_pos - mean_neg) / sqrt(var_pos/n1 + var_neg/n0).
pub fn welch_z(pos: &[f64], neg: &[f64]) -> f64 {
    let n1 = pos.len() as f64;
    let n0 = neg.len() as f64;
    let m1 = pos.iter().sum::<f64>() / n1;
    let m0 = neg.iter().sum::<f64>() / n0;
    let v1 = pos.iter().map(|&x| (x - m1).powi(2)).sum::<f64>() / (n1 - 1.0).max(1.0);
    let v0 = neg.iter().map(|&x| (x - m0).powi(2)).sum::<f64>() / (n0 - 1.0).max(1.0);
    let se = (v1 / n1 + v0 / n0).sqrt();
    if se <= 1e-18 {
        if (m1 - m0).abs() <= 1e-18 {
            0.0
        } else if m1 > m0 {
            1e9
        } else {
            -1e9
        }
    } else {
        (m1 - m0) / se
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub n: usize,
}

/// OLS fit y = slope * x + intercept with 95% CI (t-critical for df = n - 2).
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let sxx: f64 = xs.iter().map(|&x| (x - mx).powi(2)).sum();
    let sxy: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - mx) * (y - my))
        .sum();
    let syy: f64 = ys.iter().map(|&y| (y - my).powi(2)).sum();
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let ss_res: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (y - (slope * x + intercept)).powi(2))
        .sum();
    let r2 = if syy > 0.0 { 1.0 - ss_res / syy } else { 0.0 };
    let df = (n as i64 - 2).max(1) as f64;
    let se_slope = (ss_res / df / sxx).sqrt();
    // Exact 95% two-sided t-critical table for common df
    let t_crit = match n.saturating_sub(2) {
        14 => 2.1448,
        18 => 2.1009,
        62 => 1.9990,
        d if d >= 30 => 1.96 + 2.4 / (d as f64),
        _ => 2.1448,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slope - t_crit * se_slope,
        ci_high: slope + t_crit * se_slope,
        n,
    }
}

/// Dense linear system solver via Gaussian elimination with partial pivoting.
pub fn solve_linear_system(a: &mut [Vec<f64>], b: &mut [f64]) -> Vec<f64> {
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        let mut best = a[col][col].abs();
        for (r, row) in a.iter().enumerate().skip(col + 1) {
            if row[col].abs() > best {
                best = row[col].abs();
                piv = r;
            }
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let diag = a[col][col];
        if diag.abs() < 1e-18 {
            continue;
        }
        for r in (col + 1)..n {
            let factor = a[r][col] / diag;
            a[r][col] = 0.0;
            let piv_row = a[col].clone();
            for (ac, &pc) in a[r].iter_mut().zip(piv_row.iter()).skip(col + 1) {
                *ac -= factor * pc;
            }
            b[r] -= factor * b[col];
        }
    }
    let mut x = vec![0.0f64; n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for c in (r + 1)..n {
            s -= a[r][c] * x[c];
        }
        x[r] = if a[r][r].abs() > 1e-18 { s / a[r][r] } else { 0.0 };
    }
    x
}

#[derive(Clone, Debug)]
pub struct Panel1CurveRow {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub aux: AuxCurve,
    pub census: SmoothCensus,
    pub mean_cdh_queries: f64,
    pub mean_mw_ec_ops: f64,
    pub mean_mw_wall_ms: f64,
    pub mean_rho_steps: f64,
    pub mean_rho_wall_ms: f64,
    pub mw_verified: u64,
    pub rho_verified: u64,
    pub targets: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub rows: Vec<Panel1CurveRow>,
    pub total_curves: u64,
    pub total_solves: u64,
    pub mw_verified: u64,
    pub rho_verified: u64,
    pub all_aux_smooth: bool,
    pub census_total_curves: u64,
    pub census_smooth_curves: u64,
    pub census_smooth_fraction: f64,
    pub mw_cdh_ols: OlsFit,
    pub mw_log_poly_fit_r2: f64,
    pub rho_steps_ols: OlsFit,
    pub bits_24_mean_cdh: f64,
    pub bits_24_mean_rho: f64,
    pub bits_24_rho_over_cdh: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel1(
    curve_bits: &[u32],
    targets_per_curve: u64,
    smooth_coeff: f64,
    smooth_min: u64,
    census_per_n: u64,
    rho_width: usize,
    rng_c: &mut SplitMix64,
    rng_t: &mut SplitMix64,
    rng_cen: &mut SplitMix64,
    rng_rho: &mut SplitMix64,
) -> Panel1Report {
    let mut rows = Vec::with_capacity(curve_bits.len());
    let mut log_n_xs = Vec::with_capacity(curve_bits.len());
    let mut log_cdh_ys = Vec::with_capacity(curve_bits.len());
    let mut log_rho_ys = Vec::with_capacity(curve_bits.len());
    let mut log_log_n_xs = Vec::with_capacity(curve_bits.len());

    let mut total_solves = 0u64;
    let mut total_mw_ver = 0u64;
    let mut total_rho_ver = 0u64;
    let mut all_smooth = true;
    let mut cen_total = 0u64;
    let mut cen_smooth = 0u64;

    for &bits in curve_bits {
        let (curve, g, n) = sample_prime_order_curve(bits, rng_c);
        let bound_b = smoothness_bound(bits, smooth_coeff, smooth_min);
        let aux = find_smooth_aux_curve(n, bound_b);
        if aux.lpf > bound_b {
            all_smooth = false;
        }
        let census = run_aux_smooth_census(n, bound_b, census_per_n, rng_cen);
        cen_total += census.sampled_curves;
        cen_smooth += census.smooth_curves;

        let mut oracle = OpaqueCdhOracle::new(curve, g, n);
        let mut cdh_sum = 0.0f64;
        let mut ec_sum = 0.0f64;
        let mut mw_ms_sum = 0.0f64;
        let mut rho_steps_sum = 0.0f64;
        let mut rho_ms_sum = 0.0f64;
        let mut mw_ok = 0u64;
        let mut rho_ok = 0u64;

        for _ in 0..targets_per_curve {
            let k_secret = 2 + (rng_t.next_u64() % (n - 3));
            let q = curve.scalar_mul(g, k_secret);

            let mw = maurer_wolf_solve(curve, g, n, &aux, q, &mut oracle);
            assert!(mw.verified && mw.k_rec == k_secret, "Maurer-Wolf solve mismatch");
            cdh_sum += mw.cdh_queries as f64;
            ec_sum += mw.ec_ops as f64;
            mw_ms_sum += mw.wall_ms;
            if mw.verified {
                mw_ok += 1;
            }

            let rho = pollard_rho_w16(curve, g, n, q, rho_width, rng_rho.next_u64());
            assert!(rho.verified && rho.k_rec == k_secret, "Pollard rho solve mismatch");
            rho_steps_sum += rho.steps as f64;
            rho_ms_sum += rho.wall_ms;
            if rho.verified {
                rho_ok += 1;
            }
        }

        let tf = targets_per_curve as f64;
        let mean_cdh = cdh_sum / tf;
        let mean_rho = rho_steps_sum / tf;
        let ln2_n = (n as f64).log2();
        log_n_xs.push(ln2_n);
        log_log_n_xs.push(ln2_n.log2());
        log_cdh_ys.push(mean_cdh.log2());
        log_rho_ys.push(mean_rho.log2());

        total_solves += targets_per_curve;
        total_mw_ver += mw_ok;
        total_rho_ver += rho_ok;

        rows.push(Panel1CurveRow {
            bits,
            p: curve.p,
            order_n: n,
            aux,
            census,
            mean_cdh_queries: mean_cdh,
            mean_mw_ec_ops: ec_sum / tf,
            mean_mw_wall_ms: mw_ms_sum / tf,
            mean_rho_steps: mean_rho,
            mean_rho_wall_ms: rho_ms_sum / tf,
            mw_verified: mw_ok,
            rho_verified: rho_ok,
            targets: targets_per_curve,
        });
    }

    let mw_cdh_ols = ols_fit(&log_n_xs, &log_cdh_ys);
    let mw_poly_fit = ols_fit(&log_log_n_xs, &log_cdh_ys);
    let rho_steps_ols = ols_fit(&log_n_xs, &log_rho_ys);

    let b24: Vec<&Panel1CurveRow> = rows.iter().filter(|r| r.bits == 24).collect();
    let b24_cdh = b24.iter().map(|r| r.mean_cdh_queries).sum::<f64>() / b24.len().max(1) as f64;
    let b24_rho = b24.iter().map(|r| r.mean_rho_steps).sum::<f64>() / b24.len().max(1) as f64;

    Panel1Report {
        total_curves: rows.len() as u64,
        rows,
        total_solves,
        mw_verified: total_mw_ver,
        rho_verified: total_rho_ver,
        all_aux_smooth: all_smooth,
        census_total_curves: cen_total,
        census_smooth_curves: cen_smooth,
        census_smooth_fraction: cen_smooth as f64 / cen_total.max(1) as f64,
        mw_cdh_ols,
        mw_log_poly_fit_r2: mw_poly_fit.r2,
        rho_steps_ols,
        bits_24_mean_cdh: b24_cdh,
        bits_24_mean_rho: b24_rho,
        bits_24_rho_over_cdh: b24_rho / b24_cdh.max(1.0),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cold_ddh::semaev_s3;
    use crate::maurer_wolf::{find_smooth_aux_curve, maurer_wolf_solve, smoothness_bound};
    use crate::oracle::OpaqueCdhOracle;
    use crate::weak_ddh::{delta_2, supersingular_tate_pairing, Fp2};

    #[test]
    fn test_ec_order_and_group_law() {
        let mut rng = SplitMix64::new(42);
        let (curve, g, n) = sample_prime_order_curve(14, &mut rng);
        assert!(is_prime_u64(n));
        assert!(curve.is_on_curve(g));
        assert_eq!(curve.scalar_mul(g, n), EcPoint::Inf);
        let p3 = curve.scalar_mul(g, 3);
        let p5 = curve.scalar_mul(g, 5);
        assert_eq!(curve.add(p3, p5), curve.scalar_mul(g, 8));
    }

    #[test]
    fn test_semaev_s3_vanishes_on_sum() {
        let mut rng = SplitMix64::new(1337);
        let (curve, g, n) = sample_prime_order_curve(14, &mut rng);
        for _ in 0..32 {
            let a = 1 + (rng.next_u64() % (n - 2));
            let b = 1 + (rng.next_u64() % (n - 2));
            if (a + b).is_multiple_of(n) || a == b {
                continue;
            }
            let pa = curve.scalar_mul(g, a);
            let pb = curve.scalar_mul(g, b);
            let pc = curve.add(pa, pb);
            if let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _), EcPoint::Affine(x3, _)) =
                (pa, pb, pc)
            {
                assert_eq!(semaev_s3(&curve, x1, x2, x3), 0);
            }
        }
    }

    #[test]
    fn test_maurer_wolf_end_to_end_both_n_mod_4_residues() {
        let mut rng = SplitMix64::new(9991);
        let mut seen_mod1 = false;
        let mut seen_mod3 = false;
        for _ in 0..32 {
            let (curve, g, n) = sample_prime_order_curve(14, &mut rng);
            if n % 4 == 1 && seen_mod1 {
                continue;
            }
            if n % 4 == 3 && seen_mod3 {
                continue;
            }
            let bound = smoothness_bound(14, 0.5, 31);
            let aux = find_smooth_aux_curve(n, bound);
            assert!(aux.lpf <= bound);
            let mut oracle = OpaqueCdhOracle::new(curve, g, n);
            let k = 2 + (rng.next_u64() % (n - 3));
            let q = curve.scalar_mul(g, k);
            let res = maurer_wolf_solve(curve, g, n, &aux, q, &mut oracle);
            assert!(res.verified);
            assert_eq!(res.k_rec, k);
            assert!(res.cdh_queries > 0);
            if n % 4 == 1 {
                seen_mod1 = true;
            } else {
                seen_mod3 = true;
            }
            if seen_mod1 && seen_mod3 {
                break;
            }
        }
        assert!(seen_mod1 && seen_mod3, "should test both N=1 mod 4 and N=3 mod 4");
    }

    #[test]
    fn test_tate_pairing_bilinearity_and_ddh() {
        // p = 16379 = 3 mod 4, (p+1)/4 = 4095 (composite); find first 14b prime with (p+1)/4 prime
        let mut rng = SplitMix64::new(777);
        let p = (16387u64..32767)
            .step_by(4)
            .find(|&cand| cand % 4 == 3 && is_prime_u64(cand) && is_prime_u64((cand + 1) / 4))
            .unwrap();
        let n = (p + 1) / 4;
        let curve = EcCurve::new(p, 1, 0);
        let g = loop {
            if let Some(pt) = curve.random_point(&mut rng) {
                let g = curve.scalar_mul(pt, 4);
                if g != EcPoint::Inf && curve.scalar_mul(g, n) == EcPoint::Inf {
                    break g;
                }
            }
        };
        let e_gg = supersingular_tate_pairing(&curve, n, g, g);
        assert_ne!(e_gg, Fp2::one());
        assert_eq!(e_gg.pow(n, p), Fp2::one());
        let a = 123u64 % (n - 1) + 1;
        let b = 456u64 % (n - 1) + 1;
        let ab = (a * b) % n;
        let pa = curve.scalar_mul(g, a);
        let pb = curve.scalar_mul(g, b);
        let pab = curve.scalar_mul(g, ab);
        assert_eq!(
            supersingular_tate_pairing(&curve, n, pa, pb),
            supersingular_tate_pairing(&curve, n, g, pab)
        );
    }

    #[test]
    fn test_two_descent_parity_homomorphism() {
        let mut rng = SplitMix64::new(5555);
        let rep = weak_ddh::run_panel2(
            &[14],
            &[14],
            64,
            64,
            &mut SplitMix64::new(11),
            &mut SplitMix64::new(12),
            &mut rng,
            &mut SplitMix64::new(14),
        );
        assert_eq!(rep.ss_auc, 1.0);
        assert_eq!(rep.ss_advantage, 1.0);
        assert_eq!(rep.even_hom_verified, rep.even_hom_total);
        assert!(rep.even_auc > 0.65 && rep.even_auc < 0.85);
        let _ = delta_2(EcPoint::Inf, 1, 17);
    }

    #[test]
    fn test_roc_auc_exact_ties() {
        let pos = [1.0, 1.0, 1.0, 1.0];
        let neg = [1.0, 1.0, 0.0, 0.0];
        assert!((roc_auc(&pos, &neg) - 0.75).abs() < 1e-12);
        assert!((roc_auc(&[1.0, 1.0], &[0.0, 0.0]) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_crt_and_implicit_fermat_inversion() {
        let (r, m) = crt_pair(5, 7, 3, 11);
        assert_eq!(m, 77);
        assert_eq!(r % 7, 5);
        assert_eq!(r % 11, 3);

        let mut rng = SplitMix64::new(31415);
        let (curve, g, n) = sample_prime_order_curve(14, &mut rng);
        let mut oracle = OpaqueCdhOracle::new(curve, g, n);
        let u = 1234 % (n - 1) + 1;
        let u_pt = curve.scalar_mul(g, u);
        // Compute [u^(N-2)]G via binary exponentiation using only oracle.cdh
        let mut exp = n - 2;
        let mut res = g;
        let mut base = u_pt;
        while exp > 0 {
            if exp & 1 == 1 {
                res = oracle.cdh(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = oracle.cdh(base, base);
            }
        }
        assert_eq!(oracle.cdh(u_pt, res), g);
    }
}
