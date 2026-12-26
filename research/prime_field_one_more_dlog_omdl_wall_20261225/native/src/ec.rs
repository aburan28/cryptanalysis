use crate::prng::SplitMix64;
use std::collections::HashMap;

#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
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
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a % m);
    while new_r != 0 {
        let q = r / new_r;
        let next_t = t - q * new_t;
        t = new_t;
        new_t = next_t;
        let next_r = r - q * new_r;
        r = new_r;
        new_r = next_r;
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

pub fn factorize_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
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
        out.push((n, 1));
    }
    out
}

pub fn sqrt_mod_p(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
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

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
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
    pub generator: Point,
    pub bits: u32,
    pub prime_factors: Vec<u64>,
}

impl Curve {
    pub fn on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mod_mul(x, x, self.p);
                let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
                let den = mod_mul(2, y, self.p);
                let Some(inv) = mod_inv(den, self.p) else {
                    return Point::Inf;
                };
                let lam = mod_mul(num, inv, self.p);
                let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x, self.p), self.p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, self.p), self.p), y, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    return self.double(p1);
                }
                let num = mod_sub(y2, y1, self.p);
                let den = mod_sub(x2, x1, self.p);
                let Some(inv) = mod_inv(den, self.p) else {
                    return Point::Inf;
                };
                let lam = mod_mul(num, inv, self.p);
                let x3 = mod_sub(
                    mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                    x2,
                    self.p,
                );
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                let yy = if (rng.next_u64() & 1) == 1 && y != 0 {
                    self.p - y
                } else {
                    y
                };
                return Point::Aff(x, yy);
            }
        }
    }

    pub fn exact_dlog_bsgs(&self, base: Point, target: Point, order: u64) -> Option<u64> {
        if target == Point::Inf {
            return Some(0);
        }
        let m = ((order as f64).sqrt().ceil() as u64).max(1);
        let mut table: HashMap<Point, u64> = HashMap::with_capacity((m + 1) as usize);
        let mut cur = Point::Inf;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = self.add(cur, base);
        }
        let factor = self.neg(self.scalar_mul(m, base));
        let mut gamma = target;
        for i in 0..=m {
            if let Some(&j) = table.get(&gamma) {
                let k = i * m + j;
                if k < order && self.scalar_mul(k, base) == target {
                    return Some(k);
                }
            }
            gamma = self.add(gamma, factor);
        }
        None
    }
}

fn bsgs_point_orders_in_hasse(curve: &Curve, pt: Point) -> Vec<u64> {
    let p = curve.p;
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    let mut baby: HashMap<Point, Vec<u64>> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_default().push(j);
        cur = curve.add(cur, pt);
    }

    let step = curve.neg(curve.scalar_mul(m, pt));
    let mut gamma = curve.neg(curve.scalar_mul(lo, pt));
    let mut cands = Vec::new();
    for i in 0..=m {
        if let Some(js) = baby.get(&gamma) {
            for &j in js {
                let cand = lo + i * m + j;
                if cand <= hi {
                    cands.push(cand);
                }
            }
        }
        gamma = curve.add(gamma, step);
    }
    cands.sort_unstable();
    cands.dedup();
    cands
}

fn find_non_residue(p: u64) -> u64 {
    let mut d = 2u64;
    while mod_pow(d, (p - 1) / 2, p) != p - 1 {
        d += 1;
    }
    d
}

pub fn count_order_shanks_mestre(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<u64> {
    let disc = mod_add(
        mod_mul(4, mod_pow(a, 3, p), p),
        mod_mul(27, mod_mul(b, b, p), p),
        p,
    );
    if disc == 0 {
        return None;
    }
    let e_curve = Curve {
        p,
        a,
        b,
        order: 0,
        generator: Point::Inf,
        bits: 64 - p.leading_zeros(),
        prime_factors: Vec::new(),
    };
    let d = find_non_residue(p);
    let d2 = mod_mul(d, d, p);
    let d3 = mod_mul(d2, d, p);
    let twist = Curve {
        p,
        a: mod_mul(a, d2, p),
        b: mod_mul(b, d3, p),
        order: 0,
        generator: Point::Inf,
        bits: e_curve.bits,
        prime_factors: Vec::new(),
    };

    let mut cands: Option<Vec<u64>> = None;
    for round in 0..24 {
        let use_twist = (round & 1) == 1;
        let cur_cands = if !use_twist {
            let pt = e_curve.random_point(rng);
            bsgs_point_orders_in_hasse(&e_curve, pt)
        } else {
            let pt = twist.random_point(rng);
            bsgs_point_orders_in_hasse(&twist, pt)
                .into_iter()
                .rev()
                .map(|nt| 2 * (p + 1) - nt)
                .collect()
        };
        cands = Some(match cands {
            None => cur_cands,
            Some(prev) => prev
                .into_iter()
                .filter(|x| cur_cands.binary_search(x).is_ok())
                .collect(),
        });
        if let Some(ref v) = cands {
            if v.len() == 1 {
                return Some(v[0]);
            }
            if v.is_empty() {
                return None;
            }
        }
    }
    None
}

fn find_generator(curve: &Curve, factors: &[(u64, u32)], rng: &mut SplitMix64) -> Option<Point> {
    let ord = curve.order;
    for _ in 0..128 {
        let pt = curve.random_point(rng);
        if pt == Point::Inf || !curve.on_curve(pt) {
            continue;
        }
        if curve.scalar_mul(ord, pt) != Point::Inf {
            continue;
        }
        let mut full = true;
        for &(r, _) in factors {
            if curve.scalar_mul(ord / r, pt) == Point::Inf {
                full = false;
                break;
            }
        }
        if full {
            return Some(pt);
        }
    }
    None
}

fn random_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return cand;
        }
    }
}

pub fn generate_composite_curves(seed: u64, bit_schedule: &[u32]) -> Vec<Curve> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(bit_schedule.len());
    for &bits in bit_schedule {
        loop {
            let p = random_prime_of_bits(bits, &mut rng);
            let mut found = None;
            for _ in 0..32 {
                let a = rng.gen_nonzero(p);
                let b = rng.gen_nonzero(p);
                let Some(ord) = count_order_shanks_mestre(p, a, b, &mut rng) else {
                    continue;
                };
                if ord == p {
                    continue;
                }
                let facs = factorize_u64(ord);
                // Strictly 4 distinct primes, squarefree -> automatically cyclic Z/(r1*r2*r3*r4)Z.
                if facs.len() == 4 && facs.iter().all(|&(_, e)| e == 1) {
                    let mut c = Curve {
                        p,
                        a,
                        b,
                        order: ord,
                        generator: Point::Inf,
                        bits,
                        prime_factors: facs.iter().map(|&(r, _)| r).collect(),
                    };
                    if let Some(g) = find_generator(&c, &facs, &mut rng) {
                        c.generator = g;
                        found = Some(c);
                        break;
                    }
                }
            }
            if let Some(c) = found {
                out.push(c);
                break;
            }
        }
    }
    out
}

pub fn generate_prime_curves(seed: u64, bit_schedule: &[u32]) -> Vec<Curve> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(bit_schedule.len());
    // Within each group of 7 curves per bit size, 5 generic + 2 j=0.
    for (idx, &bits) in bit_schedule.iter().enumerate() {
        let want_j0 = (idx % 7) >= 5;
        loop {
            let p = random_prime_of_bits(bits, &mut rng);
            if want_j0 && p % 3 != 1 {
                continue;
            }
            let mut found = None;
            for _ in 0..48 {
                let a = if want_j0 { 0 } else { rng.gen_nonzero(p) };
                let b = rng.gen_nonzero(p);
                let Some(ord) = count_order_shanks_mestre(p, a, b, &mut rng) else {
                    continue;
                };
                if ord == p || !is_prime_u64(ord) {
                    continue;
                }
                let facs = vec![(ord, 1u32)];
                let mut c = Curve {
                    p,
                    a,
                    b,
                    order: ord,
                    generator: Point::Inf,
                    bits,
                    prime_factors: vec![ord],
                };
                if let Some(g) = find_generator(&c, &facs, &mut rng) {
                    c.generator = g;
                    found = Some(c);
                    break;
                }
            }
            if let Some(c) = found {
                out.push(c);
                break;
            }
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u64,
}

#[derive(Clone, Copy, Debug)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct RhoStepEntry {
    pub pt: Point,
    pub u: u64,
    pub v: u64,
}

fn canonicalize(curve: &Curve, st: WalkState) -> (WalkState, bool) {
    match st.pt {
        Point::Inf => (st, false),
        Point::Aff(x, y) => {
            if y > curve.p / 2 {
                let n = curve.order;
                let a = if st.a == 0 { 0 } else { n - st.a };
                let b = if st.b == 0 { 0 } else { n - st.b };
                (
                    WalkState {
                        pt: Point::Aff(x, curve.p - y),
                        a,
                        b,
                    },
                    true,
                )
            } else {
                (st, false)
            }
        }
    }
}

fn neg_rho_step(
    curve: &Curve,
    table: &[RhoStepEntry; 16],
    st: WalkState,
    group_ops: &mut u64,
) -> WalkState {
    let n = curve.order;
    let Point::Aff(x, _) = st.pt else {
        let e = table[0];
        *group_ops += 1;
        let raw = WalkState {
            pt: e.pt,
            a: mod_add(st.a, e.u, n),
            b: mod_add(st.b, e.v, n),
        };
        return canonicalize(curve, raw).0;
    };
    let idx = (x as usize) & 15;
    let e = table[idx];
    *group_ops += 1;
    let raw1 = WalkState {
        pt: curve.add(st.pt, e.pt),
        a: mod_add(st.a, e.u, n),
        b: mod_add(st.b, e.v, n),
    };
    let (c1, flipped) = canonicalize(curve, raw1);
    // Deterministic 2-cycle escape (depends only on st.pt -> pure function on E/<-1>).
    if flipped {
        if let Point::Aff(nx, _) = c1.pt {
            if ((nx as usize) & 15) == idx {
                let idx2 = (idx + 1) & 15;
                let e2 = table[idx2];
                *group_ops += 1;
                let raw2 = WalkState {
                    pt: curve.add(st.pt, e2.pt),
                    a: mod_add(st.a, e2.u, n),
                    b: mod_add(st.b, e2.v, n),
                };
                let (c2, flipped2) = canonicalize(curve, raw2);
                if flipped2 {
                    if let Point::Aff(nx2, _) = c2.pt {
                        if ((nx2 as usize) & 15) == idx2 {
                            *group_ops += 1;
                            let dbl = WalkState {
                                pt: curve.double(st.pt),
                                a: mod_add(st.a, st.a, n),
                                b: mod_add(st.b, st.b, n),
                            };
                            return canonicalize(curve, dbl).0;
                        }
                    }
                }
                return c2;
            }
        }
    }
    c1
}

/// Cycle-free W=16 <-1>-Pollard rho (Brent cycle detection, O(1) RAM) with caller-supplied
/// step table and starting state so both q=0 cold rho and q=64 known-key-seeded rho share
/// the exact same walk engine.
pub fn pollard_rho_neg_w16_with_table(
    curve: &Curve,
    q_target: Point,
    table: &[RhoStepEntry; 16],
    init_pt: Point,
    init_a: u64,
    init_b: u64,
    fallback_rng: &mut SplitMix64,
) -> RhoResult {
    let n = curve.order;
    let g = curve.generator;
    let mut group_ops = 0u64;
    let mut restarts = 0u64;
    let max_steps_per_attempt = (40.0 * (n as f64).sqrt()).max(2000.0) as u64;

    let mut cur_table = *table;
    let mut start = canonicalize(
        curve,
        WalkState {
            pt: init_pt,
            a: init_a % n,
            b: init_b % n,
        },
    )
    .0;

    for attempt in 0..32u64 {
        if attempt > 0 {
            restarts += 1;
            let a0 = fallback_rng.gen_nonzero(n);
            let b0 = fallback_rng.gen_nonzero(n);
            let p0 = curve.add(curve.scalar_mul(a0, g), curve.scalar_mul(b0, q_target));
            start = canonicalize(curve, WalkState { pt: p0, a: a0, b: b0 }).0;
            // Refresh 1 table entry on retry to guarantee breaking any rare small cycle.
            let slot = (attempt as usize) & 15;
            let u = fallback_rng.gen_nonzero(n);
            let v = fallback_rng.gen_nonzero(n);
            cur_table[slot] = RhoStepEntry {
                pt: curve.add(curve.scalar_mul(u, g), curve.scalar_mul(v, q_target)),
                u,
                v,
            };
        }

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = start;
        let mut hare = neg_rho_step(curve, &cur_table, start, &mut group_ops);
        let mut attempt_steps = 1u64;

        while tortoise.pt != hare.pt && attempt_steps < max_steps_per_attempt {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = neg_rho_step(curve, &cur_table, hare, &mut group_ops);
            lam += 1;
            attempt_steps += 1;
        }

        if tortoise.pt == hare.pt {
            // Canonical points match -> either identical or negated on E.
            // Check both + and - equations:
            // (a1 - a2) = (b2 - b1) * k  OR  (a1 + a2) = -(b1 + b2) * k (mod n)
            let da_minus = mod_sub(tortoise.a, hare.a, n);
            let db_minus = mod_sub(hare.b, tortoise.b, n);
            if db_minus != 0 {
                if let Some(inv) = mod_inv(db_minus, n) {
                    let k = mod_mul(da_minus, inv, n);
                    if curve.scalar_mul(k, g) == q_target {
                        return RhoResult {
                            k_rec: k,
                            verified: true,
                            group_ops,
                            restarts,
                        };
                    }
                }
            }
            let da_plus = mod_add(tortoise.a, hare.a, n);
            let db_plus = mod_sub(0, mod_add(tortoise.b, hare.b, n), n);
            if db_plus != 0 {
                if let Some(inv) = mod_inv(db_plus, n) {
                    let k = mod_mul(da_plus, inv, n);
                    if curve.scalar_mul(k, g) == q_target {
                        return RhoResult {
                            k_rec: k,
                            verified: true,
                            group_ops,
                            restarts,
                        };
                    }
                }
            }
        }
    }

    RhoResult {
        k_rec: 0,
        verified: false,
        group_ops,
        restarts,
    }
}

pub fn build_cold_rho_table(
    curve: &Curve,
    q_target: Point,
    rng: &mut SplitMix64,
) -> ([RhoStepEntry; 16], Point, u64, u64) {
    let n = curve.order;
    let g = curve.generator;
    let mut table = [RhoStepEntry {
        pt: Point::Inf,
        u: 0,
        v: 0,
    }; 16];
    for entry in &mut table {
        let u = rng.gen_nonzero(n);
        let v = rng.gen_nonzero(n);
        let pt = curve.add(curve.scalar_mul(u, g), curve.scalar_mul(v, q_target));
        *entry = RhoStepEntry { pt, u, v };
    }
    let a0 = rng.gen_nonzero(n);
    let b0 = rng.gen_nonzero(n);
    let p0 = curve.add(curve.scalar_mul(a0, g), curve.scalar_mul(b0, q_target));
    (table, p0, a0, b0)
}

pub fn build_known_keys_rho_table(
    curve: &Curve,
    q_target: Point,
    known_keys: &[(Point, u64)],
    rng: &mut SplitMix64,
) -> ([RhoStepEntry; 16], Point, u64, u64) {
    let n = curve.order;
    let m = known_keys.len();
    assert!(m >= 2);
    let mut table = [RhoStepEntry {
        pt: Point::Inf,
        u: 0,
        v: 0,
    }; 16];
    for entry in &mut table {
        // Combine two known keys Q_{i1}, Q_{i2} plus target Q_{65}.
        let i1 = rng.gen_range(m as u64) as usize;
        let i2 = rng.gen_range(m as u64) as usize;
        let c1 = rng.gen_nonzero(n);
        let c2 = rng.gen_nonzero(n);
        let v = rng.gen_nonzero(n);
        let p1 = curve.scalar_mul(c1, known_keys[i1].0);
        let p2 = curve.scalar_mul(c2, known_keys[i2].0);
        let pq = curve.scalar_mul(v, q_target);
        let pt = curve.add(curve.add(p1, p2), pq);
        // Effective G-scalar by Known-Key Generator-Collapse Theorem:
        let u = mod_add(
            mod_mul(c1, known_keys[i1].1, n),
            mod_mul(c2, known_keys[i2].1, n),
            n,
        );
        *entry = RhoStepEntry { pt, u, v };
    }
    // Starting state seeded from all q=64 known keys + Q_target.
    let mut p0 = Point::Inf;
    let mut a0 = 0u64;
    for &(qk, kk) in known_keys {
        let w = rng.gen_nonzero(n);
        p0 = curve.add(p0, curve.scalar_mul(w, qk));
        a0 = mod_add(a0, mod_mul(w, kk, n), n);
    }
    let b0 = rng.gen_nonzero(n);
    p0 = curve.add(p0, curve.scalar_mul(b0, q_target));
    (table, p0, a0, b0)
}
