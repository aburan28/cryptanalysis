#![forbid(unsafe_code)]

//! Wave 59A (`PRIME-JETSPACE-KODAIRA-SPENCER-20261225`):
//! Exact prime-field elliptic curve arithmetic over truncated jet/dual-number rings
//! `R_k = F_p[eps]/(eps^k)` (`k in {2, 3, 4}`), mixed-characteristic `Z/p^2 Z`
//! Smart lift arithmetic, Schur-Zassenhaus unique N-torsion splitting, canonical
//! Kodaira-Spencer jet-coordinate audits, end-to-end Jet-IC vs Direct-IC vs W=16
//! Pollard rho, and live `msolve 0.11.0` F4 jet-lifted S_3 polynomial benchmarks.

pub mod msolve_panel;

use std::collections::{BTreeMap, HashMap};

// ============================================================================
// Deterministic PRNG (splitmix64-v1) & Minimal SEEDS.json Parser
// ============================================================================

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

    pub fn range_u64(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let thresh = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= thresh {
                return r % bound;
            }
        }
    }

    pub fn range_nonzero(&mut self, p: u64) -> u64 {
        1 + self.range_u64(p - 1)
    }
}

#[derive(Clone, Debug)]
pub struct SeedsManifest {
    pub streams: BTreeMap<String, u64>,
}

impl SeedsManifest {
    pub fn parse(json: &str) -> Self {
        let mut streams = BTreeMap::new();
        let start = json.find("\"streams\"").expect("streams key in SEEDS.json");
        let after = &json[start..];
        let ob = after.find('{').expect("streams object start");
        let cb = after[ob..].find('}').expect("streams object end");
        let body = &after[ob + 1..ob + cb];
        for line in body.split(',') {
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if let Some((k, v)) = trimmed.split_once(':') {
                let key = k.trim().trim_matches('"').to_string();
                let val = v.trim().parse::<u64>().expect("u64 stream seed");
                streams.insert(key, val);
            }
        }
        Self { streams }
    }

    pub fn stream(&self, name: &str) -> SplitMix64 {
        let seed = *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing seed stream {name}"));
        SplitMix64::new(seed)
    }
}

// ============================================================================
// Prime-Field & Number-Theoretic Primitives
// ============================================================================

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
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn mod_inv_opt(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut old_r, mut r) = (i128::from(m), i128::from(a));
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        let nr = old_r - q * r;
        old_r = r;
        r = nr;
        let nt = old_t - q * t;
        old_t = t;
        t = nt;
    }
    if old_r != 1 {
        return None;
    }
    let res = if old_t < 0 {
        old_t + i128::from(m)
    } else {
        old_t
    };
    Some(res as u64)
}

pub fn mod_inv(a: u64, m: u64) -> u64 {
    mod_inv_opt(a, m).unwrap_or_else(|| panic!("no inverse for {a} mod {m}"))
}

pub fn mod_inv_u128_opt(a: u128, m: u128) -> Option<u128> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut old_r, mut r) = (m as i128, a as i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        let nr = old_r - q * r;
        old_r = r;
        r = nr;
        let nt = old_t - q * t;
        old_t = t;
        t = nt;
    }
    if old_r != 1 {
        return None;
    }
    let res = if old_t < 0 { old_t + m as i128 } else { old_t };
    Some(res as u128)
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
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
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

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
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
        q /= 2;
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
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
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

// ============================================================================
// Base Elliptic Curve E(F_p) with Complete Projective (RCB) & Affine Arithmetic
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FpPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FpProj {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl FpCurve {
    pub fn is_smooth(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p) != 0
    }

    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Aff(x, y) => {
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

    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Aff(x, y) => FpPoint::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        match (p1, p2) {
            (FpPoint::Inf, q) | (q, FpPoint::Inf) => q,
            (FpPoint::Aff(x1, y1), FpPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return FpPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    FpPoint::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let lam = mod_mul(num, mod_inv(den, self.p), self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    FpPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn smul(&self, mut n: u64, mut base: FpPoint) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while n > 0 {
            if n & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            n >>= 1;
        }
        acc
    }

    /// Complete projective Renes-Costello-Batina (2016) addition over F_p with exact `fmul` count.
    pub fn rcb_add(&self, p1: FpProj, p2: FpProj, fmuls: &mut u64) -> FpProj {
        let p = self.p;
        let mut m = |u: u64, v: u64| {
            *fmuls += 1;
            mod_mul(u, v, p)
        };
        let b3 = mod_mul(3, self.b, p);
        let t0 = m(p1.x, p2.x);
        let t1 = m(p1.y, p2.y);
        let t2 = m(p1.z, p2.z);
        let t3 = mod_sub(m(mod_add(p1.x, p1.y, p), mod_add(p2.x, p2.y, p)), mod_add(t0, t1, p), p);
        let t4 = mod_sub(m(mod_add(p1.x, p1.z, p), mod_add(p2.x, p2.z, p)), mod_add(t0, t2, p), p);
        let t5 = mod_sub(m(mod_add(p1.y, p1.z, p), mod_add(p2.y, p2.z, p)), mod_add(t1, t2, p), p);
        let z3 = mod_add(m(b3, t2), m(self.a, t4), p);
        let mut x3 = mod_sub(t1, z3, p);
        let z3 = mod_add(t1, z3, p);
        let mut y3 = m(x3, z3);
        let t1 = mod_add(mod_add(t0, t0, p), t0, p);
        let t2 = m(self.a, t2);
        let t4 = m(b3, t4);
        let t1 = mod_add(t1, t2, p);
        let t2 = m(self.a, mod_sub(t0, t2, p));
        let t4 = mod_add(t4, t2, p);
        y3 = mod_add(y3, m(t1, t4), p);
        x3 = mod_sub(m(t3, x3), m(t5, t4), p);
        let z3 = mod_add(m(t5, z3), m(t3, t1), p);
        FpProj { x: x3, y: y3, z: z3 }
    }

    pub fn to_proj(pt: FpPoint) -> FpProj {
        match pt {
            FpPoint::Inf => FpProj { x: 0, y: 1, z: 0 },
            FpPoint::Aff(x, y) => FpProj { x, y, z: 1 },
        }
    }

    pub fn to_aff(&self, pt: FpProj) -> FpPoint {
        if pt.z == 0 {
            FpPoint::Inf
        } else {
            let iz = mod_inv(pt.z, self.p);
            FpPoint::Aff(mod_mul(pt.x, iz, self.p), mod_mul(pt.y, iz, self.p))
        }
    }

    pub fn first_point(&self) -> FpPoint {
        for x in 0..self.p {
            let rhs = mod_add(
                mod_add(
                    mod_mul(mod_mul(x, x, self.p), x, self.p),
                    mod_mul(self.a, x, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    let y_canon = y.min(self.p - y);
                    return FpPoint::Aff(x, y_canon);
                }
            }
        }
        panic!("no affine point found");
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> FpPoint {
        loop {
            let x = rng.range_u64(self.p);
            let rhs = mod_add(
                mod_add(
                    mod_mul(mod_mul(x, x, self.p), x, self.p),
                    mod_mul(self.a, x, self.p),
                    self.p,
                ),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    let y_pick = if rng.next_u64() & 1 == 0 {
                        y
                    } else {
                        self.p - y
                    };
                    return FpPoint::Aff(x, y_pick);
                }
            }
        }
    }
}

/// Fast BSGS point order finder in the Hasse interval for curves with prime order `N`.
pub fn prime_order_in_hasse(p: u64, a: u64, b: u64) -> Option<u64> {
    if !FpCurve::is_smooth(p, a, b) {
        return None;
    }
    let tmp = FpCurve { p, a, b, order: 0 };
    // Pick a deterministic affine point
    let mut pt = FpPoint::Inf;
    for x in 1..p {
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = mod_sqrt(rhs, p) {
            if y != 0 {
                pt = FpPoint::Aff(x, y);
                break;
            }
        }
    }
    if pt == FpPoint::Inf {
        return None;
    }
    // Check no 2-torsion or trivial small order
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;
    let mut table: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 2);
    let mut cur = FpPoint::Inf;
    for j in 0..m {
        match cur {
            FpPoint::Inf => table.entry(u64::MAX).or_default().push((0, j)),
            FpPoint::Aff(x, y) => table.entry(x).or_default().push((y, j)),
        }
        cur = tmp.add(cur, pt);
    }
    let step = tmp.smul(m, pt);
    let neg_step = tmp.neg(step);
    let center = tmp.smul(p + 1, pt);
    // Search i in 0..=bound/m + 1 both positive and negative
    let max_i = bound / m + 2;
    let mut found_order = None;
    let mut g_pos = center;
    let mut g_neg = center;
    for i in 0..=max_i {
        for &(dir, g) in &[(1i64, g_pos), (-1i64, g_neg)] {
            if i == 0 && dir == -1 {
                continue;
            }
            let key = match g {
                FpPoint::Inf => u64::MAX,
                FpPoint::Aff(x, _) => x,
            };
            if let Some(cands) = table.get(&key) {
                for &(y_tab, j) in cands {
                    let cand_orders: [Option<i128>; 2] = match g {
                        FpPoint::Inf => [
                            Some(i128::from(p + 1) + i128::from(dir) * i128::from(i * m) - i128::from(j)),
                            None,
                        ],
                        FpPoint::Aff(_, yg) => {
                            if yg == y_tab {
                                [
                                    Some(i128::from(p + 1) + i128::from(dir) * i128::from(i * m) - i128::from(j)),
                                    None,
                                ]
                            } else if mod_add(yg, y_tab, p) == 0 {
                                [
                                    Some(i128::from(p + 1) + i128::from(dir) * i128::from(i * m) + i128::from(j)),
                                    None,
                                ]
                            } else {
                                [None, None]
                            }
                        }
                    };
                    for cand_opt in cand_orders.into_iter().flatten() {
                        if cand_opt > 3 {
                            let cand = cand_opt as u64;
                            if cand.abs_diff(p + 1) <= bound
                                && is_prime_u64(cand)
                                && tmp.smul(cand, pt) == FpPoint::Inf
                            {
                                found_order = Some(cand);
                                break;
                            }
                        }
                    }
                    if found_order.is_some() {
                        break;
                    }
                }
            }
            if found_order.is_some() {
                break;
            }
        }
        if found_order.is_some() {
            break;
        }
        g_pos = tmp.add(g_pos, step);
        g_neg = tmp.add(g_neg, neg_step);
    }
    // Final Hasse uniqueness check: prime N > 2*sqrt(p) + 1 guarantees N is the unique multiple in Hasse interval
    if let Some(n) = found_order {
        if n > bound + 1 {
            return Some(n);
        }
    }
    None
}

pub fn generate_prime_order_curve(
    bits: u32,
    ordinary_only: bool,
    rng: &mut SplitMix64,
) -> FpCurve {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let mut p = lo + rng.range_u64(hi - lo + 1);
        p |= 1;
        if p < 7 || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..16 {
            let a = rng.range_nonzero(p);
            let b = rng.range_nonzero(p);
            if let Some(order) = prime_order_in_hasse(p, a, b) {
                if ordinary_only && order == p {
                    continue;
                }
                if gcd_u64(order, p) == 1 || !ordinary_only {
                    return FpCurve { p, a, b, order };
                }
            }
        }
    }
}

pub fn find_prime_order_curve_for_p(p: u64, rng: &mut SplitMix64) -> FpCurve {
    loop {
        let a = rng.range_nonzero(p);
        let b = rng.range_nonzero(p);
        if let Some(order) = prime_order_in_hasse(p, a, b) {
            if order != p && gcd_u64(order, p) == 1 {
                return FpCurve { p, a, b, order };
            }
        }
    }
}

/// Generate `count` distinct true anomalous prime curves (`#E(F_p) = p`) of exact bit-length `bits`
/// using class-number-1 CM invariants `D in {-7, -11, -19, -43, -67, -163}` (`4*p = 1 + |D|*y^2`).
pub fn generate_anomalous_curves(bits: u32, count: usize, rng: &mut SplitMix64) -> Vec<FpCurve> {
    // (|D|, j_invariant as i128)
    const CM_FAMILIES: [(u64, i128); 6] = [
        (7, -3_375),
        (11, -32_768),
        (19, -884_736),
        (43, -884_736_000),
        (67, -147_197_952_000),
        (163, -262_537_412_640_768_000),
    ];
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let mut candidates: Vec<(u64, i128)> = Vec::new();
    for &(d_abs, j_inv) in &CM_FAMILIES {
        let y_min = (((4 * u128::from(lo)) / u128::from(d_abs)) as f64).sqrt() as u64;
        let y_max = (((4 * u128::from(hi)) / u128::from(d_abs)) as f64).sqrt() as u64 + 2;
        for y in y_min.max(1)..=y_max {
            let num = 1u128 + u128::from(d_abs) * u128::from(y) * u128::from(y);
            if !num.is_multiple_of(4) {
                continue;
            }
            let p = (num / 4) as u64;
            if p >= lo && p <= hi && is_prime_u64(p) {
                candidates.push((p, j_inv));
            }
        }
    }
    assert!(
        candidates.len() >= count,
        "not enough CM anomalous primes at {bits}b: found {}",
        candidates.len()
    );
    // Deterministic Fisher-Yates shuffle
    for i in (1..candidates.len()).rev() {
        let j = rng.range_u64((i + 1) as u64) as usize;
        candidates.swap(i, j);
    }
    let mut out = Vec::with_capacity(count);
    let mut used_p = Vec::new();
    for (p, j_inv) in candidates {
        if out.len() == count {
            break;
        }
        if used_p.contains(&p) {
            continue;
        }
        let j_mod = ((j_inv % i128::from(p)) + i128::from(p)) as u64 % p;
        let denom = mod_sub(1728 % p, j_mod, p);
        if j_mod == 0 || denom == 0 {
            continue;
        }
        let k = mod_mul(j_mod, mod_inv(denom, p), p);
        let a0 = mod_mul(3, k, p);
        let b0 = mod_mul(2, k, p);
        if !FpCurve::is_smooth(p, a0, b0) {
            continue;
        }
        let c0 = FpCurve {
            p,
            a: a0,
            b: b0,
            order: p,
        };
        let pt0 = c0.first_point();
        if c0.smul(p, pt0) == FpPoint::Inf {
            used_p.push(p);
            out.push(c0);
        } else {
            // Quadratic twist has trace +1 => order = p
            let mut d = 2u64;
            while mod_pow(d, (p - 1) / 2, p) != p - 1 {
                d += 1;
            }
            let d2 = mod_mul(d, d, p);
            let d3 = mod_mul(d2, d, p);
            let c1 = FpCurve {
                p,
                a: mod_mul(a0, d2, p),
                b: mod_mul(b0, d3, p),
                order: p,
            };
            let pt1 = c1.first_point();
            assert_eq!(c1.smul(p, pt1), FpPoint::Inf, "twist must be anomalous");
            used_p.push(p);
            out.push(c1);
        }
    }
    assert_eq!(out.len(), count);
    out
}

// ============================================================================
// Truncated Jet Ring R_k = F_p[eps]/(eps^k) & Complete Projective E_eps(R_k)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Jet<const K: usize> {
    pub c: [u64; K],
}

impl<const K: usize> Jet<K> {
    pub fn zero() -> Self {
        Self { c: [0u64; K] }
    }

    pub fn from_fp(v: u64, p: u64) -> Self {
        let mut c = [0u64; K];
        c[0] = v % p;
        Self { c }
    }

    pub fn from_coeffs(c: [u64; K], p: u64) -> Self {
        let mut out = [0u64; K];
        for i in 0..K {
            out[i] = c[i] % p;
        }
        Self { c: out }
    }

    pub fn is_zero(&self) -> bool {
        self.c.iter().all(|&x| x == 0)
    }

    #[inline]
    pub fn add(self, rhs: Self, p: u64) -> Self {
        let mut c = [0u64; K];
        for (i, slot) in c.iter_mut().enumerate() {
            *slot = mod_add(self.c[i], rhs.c[i], p);
        }
        Self { c }
    }

    #[inline]
    pub fn sub(self, rhs: Self, p: u64) -> Self {
        let mut c = [0u64; K];
        for (i, slot) in c.iter_mut().enumerate() {
            *slot = mod_sub(self.c[i], rhs.c[i], p);
        }
        Self { c }
    }

    #[inline]
    pub fn neg(self, p: u64) -> Self {
        let mut c = [0u64; K];
        for (i, slot) in c.iter_mut().enumerate() {
            *slot = mod_neg(self.c[i], p);
        }
        Self { c }
    }

    /// Exact schoolbook multiplication in `R_k = F_p[eps]/(eps^k)`:
    /// uses exactly `K * (K + 1) / 2` base-field multiplications (`3, 6, 10` for `K = 2, 3, 4`).
    #[inline]
    pub fn mul(self, rhs: Self, p: u64, fmuls: &mut u64) -> Self {
        let mut c = [0u64; K];
        for i in 0..K {
            let ai = self.c[i];
            for j in 0..(K - i) {
                *fmuls += 1;
                let prod = mod_mul(ai, rhs.c[j], p);
                c[i + j] = mod_add(c[i + j], prod, p);
            }
        }
        Self { c }
    }

    pub fn inv_opt(self, p: u64, fmuls: &mut u64) -> Option<Self> {
        let inv0 = mod_inv_opt(self.c[0], p)?;
        let mut res = [0u64; K];
        res[0] = inv0;
        for m in 1..K {
            let mut sum = 0u64;
            for j in 1..=m {
                *fmuls += 1;
                sum = mod_add(sum, mod_mul(self.c[j], res[m - j], p), p);
            }
            *fmuls += 1;
            res[m] = mod_mul(mod_neg(sum, p), inv0, p);
        }
        Some(Self { c: res })
    }

    pub fn inv(self, p: u64, fmuls: &mut u64) -> Self {
        self.inv_opt(p, fmuls)
            .expect("jet element is not a unit (c[0] == 0)")
    }
}

#[derive(Clone, Copy, Debug)]
pub struct JetCurve<const K: usize> {
    pub p: u64,
    pub order: u64,
    pub a: Jet<K>,
    pub b: Jet<K>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct JetProj<const K: usize> {
    pub x: Jet<K>,
    pub y: Jet<K>,
    pub z: Jet<K>,
}

impl<const K: usize> JetCurve<K> {
    /// Kodaira-Spencer isotriviality obstruction `3 * B_0 * A_1 - 2 * A_0 * B_1 mod p`.
    /// Vanishes iff the first-order deformation is isotrivial (coordinate rescaling).
    pub fn ks_invariant(&self) -> u64 {
        if K < 2 {
            return 0;
        }
        let t1 = mod_mul(mod_mul(3, self.b.c[0], self.p), self.a.c[1], self.p);
        let t2 = mod_mul(mod_mul(2, self.a.c[0], self.p), self.b.c[1], self.p);
        mod_sub(t1, t2, self.p)
    }

    pub fn infinity() -> JetProj<K> {
        let mut y = [0u64; K];
        y[0] = 1;
        JetProj {
            x: Jet::zero(),
            y: Jet { c: y },
            z: Jet::zero(),
        }
    }

    pub fn is_on_curve(&self, pt: JetProj<K>) -> bool {
        let mut dummy = 0u64;
        let p = self.p;
        // Must be primitive mod eps (at least one coordinate is a unit)
        if pt.x.c[0] == 0 && pt.y.c[0] == 0 && pt.z.c[0] == 0 {
            return false;
        }
        let y2 = pt.y.mul(pt.y, p, &mut dummy);
        let lhs = y2.mul(pt.z, p, &mut dummy);
        let x2 = pt.x.mul(pt.x, p, &mut dummy);
        let x3 = x2.mul(pt.x, p, &mut dummy);
        let z2 = pt.z.mul(pt.z, p, &mut dummy);
        let z3 = z2.mul(pt.z, p, &mut dummy);
        let axz2 = self.a.mul(pt.x, p, &mut dummy).mul(z2, p, &mut dummy);
        let bz3 = self.b.mul(z3, p, &mut dummy);
        let rhs = x3.add(axz2, p).add(bz3, p);
        lhs == rhs
    }

    pub fn normalize(&self, pt: JetProj<K>) -> JetProj<K> {
        let mut dummy = 0u64;
        let p = self.p;
        if pt.z.c[0] != 0 {
            let iz = pt.z.inv(p, &mut dummy);
            JetProj {
                x: pt.x.mul(iz, p, &mut dummy),
                y: pt.y.mul(iz, p, &mut dummy),
                z: Jet::from_fp(1, p),
            }
        } else {
            let iy = pt.y.inv(p, &mut dummy);
            JetProj {
                x: pt.x.mul(iy, p, &mut dummy),
                y: Jet::from_fp(1, p),
                z: pt.z.mul(iy, p, &mut dummy),
            }
        }
    }

    pub fn eq_proj(&self, p1: JetProj<K>, p2: JetProj<K>) -> bool {
        self.normalize(p1) == self.normalize(p2)
    }

    pub fn is_infinity(&self, pt: JetProj<K>) -> bool {
        self.normalize(pt) == Self::infinity()
    }

    pub fn neg(&self, pt: JetProj<K>) -> JetProj<K> {
        JetProj {
            x: pt.x,
            y: pt.y.neg(self.p),
            z: pt.z,
        }
    }

    /// Complete projective Renes-Costello-Batina (2016) addition over `R_k = F_p[eps]/(eps^k)`.
    pub fn add(&self, p1: JetProj<K>, p2: JetProj<K>, fmuls: &mut u64) -> JetProj<K> {
        let p = self.p;
        let three = Jet::from_fp(3, p);
        let mut dummy = 0u64;
        let b3 = three.mul(self.b, p, &mut dummy);

        let t0 = p1.x.mul(p2.x, p, fmuls);
        let t1 = p1.y.mul(p2.y, p, fmuls);
        let t2 = p1.z.mul(p2.z, p, fmuls);

        let t3 = p1
            .x
            .add(p1.y, p)
            .mul(p2.x.add(p2.y, p), p, fmuls)
            .sub(t0.add(t1, p), p);
        let t4 = p1
            .x
            .add(p1.z, p)
            .mul(p2.x.add(p2.z, p), p, fmuls)
            .sub(t0.add(t2, p), p);
        let t5 = p1
            .y
            .add(p1.z, p)
            .mul(p2.y.add(p2.z, p), p, fmuls)
            .sub(t1.add(t2, p), p);

        let z3 = b3.mul(t2, p, fmuls).add(self.a.mul(t4, p, fmuls), p);
        let mut x3 = t1.sub(z3, p);
        let z3 = t1.add(z3, p);
        let mut y3 = x3.mul(z3, p, fmuls);

        let t1 = t0.add(t0, p).add(t0, p);
        let t2 = self.a.mul(t2, p, fmuls);
        let t4 = b3.mul(t4, p, fmuls);
        let t1 = t1.add(t2, p);
        let t2 = self.a.mul(t0.sub(t2, p), p, fmuls);
        let t4 = t4.add(t2, p);

        y3 = y3.add(t1.mul(t4, p, fmuls), p);
        x3 = t3.mul(x3, p, fmuls).sub(t5.mul(t4, p, fmuls), p);
        let z3 = t5.mul(z3, p, fmuls).add(t3.mul(t1, p, fmuls), p);

        JetProj {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn smul(&self, mut n: u64, mut base: JetProj<K>, fmuls: &mut u64) -> JetProj<K> {
        let mut acc = Self::infinity();
        while n > 0 {
            if n & 1 == 1 {
                acc = self.add(acc, base, fmuls);
            }
            base = self.add(base, base, fmuls);
            n >>= 1;
        }
        acc
    }

    /// Construct a point in the infinitesimal jet subgroup `E_1(R_k)` from tangent parameter `t in eps * R_k`.
    /// Solves `w = t^3 + A * t * w^2 + B * w^3` iteratively (exact in `<= K` steps).
    pub fn e1_point_from_t(&self, t: Jet<K>) -> JetProj<K> {
        assert_eq!(t.c[0], 0, "E_1 point must have t_0 == 0");
        let p = self.p;
        let mut dummy = 0u64;
        let t3 = t.mul(t, p, &mut dummy).mul(t, p, &mut dummy);
        let mut w = t3;
        for _ in 0..K {
            let w2 = w.mul(w, p, &mut dummy);
            let w3 = w2.mul(w, p, &mut dummy);
            w = t3
                .add(self.a.mul(t, p, &mut dummy).mul(w2, p, &mut dummy), p)
                .add(self.b.mul(w3, p, &mut dummy), p);
        }
        JetProj {
            x: t.neg(p),
            y: Jet::from_fp(1, p),
            z: w.neg(p),
        }
    }

    /// Formal-group parameter `t = -X / Y` for a point in `E_1(R_k)`.
    pub fn formal_t(&self, pt: JetProj<K>) -> Jet<K> {
        assert_eq!(pt.z.c[0], 0, "formal_t requires point in E_1(R_k)");
        let mut dummy = 0u64;
        let iy = pt.y.inv(self.p, &mut dummy);
        pt.x.mul(iy, self.p, &mut dummy).neg(self.p)
    }

    /// Exact truncated formal-group logarithm `log_E(t) mod eps^K` for short Weierstrass
    /// `omega(t) = dt / (1 - 2*A*t*w - 3*B*w^2) = (1 + 2*A*t^4 + 3*B*t^6 + ...) dt`,
    /// so `log_E(t) = t + (2/5)*A*t^5 + (3/7)*B*t^7 + ... mod eps^K`.
    /// For `K in {2, 3, 4}`, `t^5 == 0` so `log_E(t) == t` identically; for `K >= 6`
    /// the `(2/5)*A*t^5` term is included explicitly.
    pub fn formal_log(&self, t: Jet<K>) -> Jet<K> {
        assert_eq!(t.c[0], 0);
        let p = self.p;
        let mut dummy = 0u64;
        let mut out = t;
        if K >= 6 && p > 5 {
            let t2 = t.mul(t, p, &mut dummy);
            let t4 = t2.mul(t2, p, &mut dummy);
            let t5 = t4.mul(t, p, &mut dummy);
            let coeff5 = Jet::from_fp(mod_mul(2, mod_inv(5, p), p), p);
            out = out.add(
                coeff5.mul(self.a, p, &mut dummy).mul(t5, p, &mut dummy),
                p,
            );
        }
        if K >= 8 && p > 7 {
            let t2 = t.mul(t, p, &mut dummy);
            let t4 = t2.mul(t2, p, &mut dummy);
            let t7 = t4.mul(t2, p, &mut dummy).mul(t, p, &mut dummy);
            let coeff7 = Jet::from_fp(mod_mul(3, mod_inv(7, p), p), p);
            out = out.add(
                coeff7.mul(self.b, p, &mut dummy).mul(t7, p, &mut dummy),
                p,
            );
        }
        out
    }

    /// Solve `Q = [m]P` in `E_1(R_k)` in `O(1)` time via `log_E(t) mod eps^k`.
    pub fn solve_e1_dlp(&self, p_pt: JetProj<K>, q_pt: JetProj<K>) -> Option<u64> {
        let lp = self.formal_log(self.formal_t(p_pt));
        let lq = self.formal_log(self.formal_t(q_pt));
        for idx in 1..K {
            if lp.c[idx] != 0 {
                let m = mod_mul(lq.c[idx], mod_inv(lp.c[idx], self.p), self.p);
                return Some(m);
            }
        }
        None
    }

    /// Arbitrary lift of an affine point `(x0, y0) in E(F_p)` (`y0 != 0`) to `E_eps(R_k)`
    /// with prescribed higher jet coordinates `x_tail[1..K]`.
    pub fn lift_affine(&self, x0: u64, y0: u64, x_tail: [u64; K]) -> JetProj<K> {
        let p = self.p;
        let mut x_c = x_tail;
        x_c[0] = x0 % p;
        let x = Jet::from_coeffs(x_c, p);
        let mut dummy = 0u64;
        let x2 = x.mul(x, p, &mut dummy);
        let rhs = x2
            .mul(x, p, &mut dummy)
            .add(self.a.mul(x, p, &mut dummy), p)
            .add(self.b, p);
        let mut y_c = [0u64; K];
        y_c[0] = y0 % p;
        let inv_2y0 = mod_inv(mod_add(y_c[0], y_c[0], p), p);
        for m in 1..K {
            let mut cross = 0u64;
            for j in 1..m {
                cross = mod_add(cross, mod_mul(y_c[j], y_c[m - j], p), p);
            }
            let diff = mod_sub(rhs.c[m], cross, p);
            y_c[m] = mod_mul(diff, inv_2y0, p);
        }
        JetProj {
            x,
            y: Jet { c: y_c },
            z: Jet::from_fp(1, p),
        }
    }

    /// Schur-Zassenhaus unique N-torsion section via Method 1: `s(P) = [p] ([p^-1 mod N] tilde{P})`.
    pub fn sz_section_m1(&self, lift: JetProj<K>, fmuls: &mut u64) -> JetProj<K> {
        let inv_p = mod_inv(self.p % self.order, self.order);
        let tmp = self.smul(inv_p, lift, fmuls);
        self.normalize(self.smul(self.p, tmp, fmuls))
    }

    /// Schur-Zassenhaus unique N-torsion section via Method 2: `s(P) = tilde{P} - [N^-1 mod p] ([N] tilde{P})`.
    pub fn sz_section_m2(&self, lift: JetProj<K>, fmuls: &mut u64) -> JetProj<K> {
        let v = self.smul(self.order, lift, fmuls);
        let e = mod_inv(self.order % self.p, self.p);
        let ev = self.smul(e, v, fmuls);
        self.normalize(self.add(lift, self.neg(ev), fmuls))
    }
}

// ============================================================================
// Mixed-Characteristic Z/p^2 Z Elliptic Curve Arithmetic (Smart's Lift)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Zp2Curve {
    pub p: u64,
    pub p2: u128,
    pub a: u128,
    pub b: u128,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Zp2Proj {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

impl Zp2Curve {
    pub fn new(p: u64, a_lift: u128, b_lift: u128) -> Self {
        let p2 = u128::from(p) * u128::from(p);
        Self {
            p,
            p2,
            a: a_lift % p2,
            b: b_lift % p2,
        }
    }

    #[inline]
    fn add_m(&self, u: u128, v: u128) -> u128 {
        let s = u + v;
        if s >= self.p2 { s - self.p2 } else { s }
    }

    #[inline]
    fn sub_m(&self, u: u128, v: u128) -> u128 {
        if u >= v { u - v } else { self.p2 - (v - u) }
    }

    #[inline]
    fn mul_m(&self, u: u128, v: u128) -> u128 {
        (u * v) % self.p2
    }

    pub fn infinity() -> Zp2Proj {
        Zp2Proj { x: 0, y: 1, z: 0 }
    }

    pub fn lift_affine(&self, x0: u64, y0: u64) -> Zp2Proj {
        let x = u128::from(x0);
        let y0_u = u128::from(y0);
        let rhs = self.add_m(
            self.add_m(self.mul_m(self.mul_m(x, x), x), self.mul_m(self.a, x)),
            self.b,
        );
        let y0_sq = self.mul_m(y0_u, y0_u);
        let diff = self.sub_m(rhs, y0_sq);
        assert_eq!(diff % u128::from(self.p), 0, "base point must be on curve mod p");
        let q = (diff / u128::from(self.p)) as u64;
        let inv_2y0 = mod_inv(mod_add(y0, y0, self.p), self.p);
        let y1 = mod_mul(q, inv_2y0, self.p);
        let y = (y0_u + u128::from(y1) * u128::from(self.p)) % self.p2;
        Zp2Proj { x, y, z: 1 }
    }

    pub fn add(&self, p1: Zp2Proj, p2: Zp2Proj) -> Zp2Proj {
        let b3 = self.mul_m(3, self.b);
        let t0 = self.mul_m(p1.x, p2.x);
        let t1 = self.mul_m(p1.y, p2.y);
        let t2 = self.mul_m(p1.z, p2.z);
        let t3 = self.sub_m(
            self.mul_m(self.add_m(p1.x, p1.y), self.add_m(p2.x, p2.y)),
            self.add_m(t0, t1),
        );
        let t4 = self.sub_m(
            self.mul_m(self.add_m(p1.x, p1.z), self.add_m(p2.x, p2.z)),
            self.add_m(t0, t2),
        );
        let t5 = self.sub_m(
            self.mul_m(self.add_m(p1.y, p1.z), self.add_m(p2.y, p2.z)),
            self.add_m(t1, t2),
        );
        let z3 = self.add_m(self.mul_m(b3, t2), self.mul_m(self.a, t4));
        let mut x3 = self.sub_m(t1, z3);
        let z3 = self.add_m(t1, z3);
        let mut y3 = self.mul_m(x3, z3);
        let t1 = self.add_m(self.add_m(t0, t0), t0);
        let t2 = self.mul_m(self.a, t2);
        let t4 = self.mul_m(b3, t4);
        let t1 = self.add_m(t1, t2);
        let t2 = self.mul_m(self.a, self.sub_m(t0, t2));
        let t4 = self.add_m(t4, t2);
        y3 = self.add_m(y3, self.mul_m(t1, t4));
        x3 = self.sub_m(self.mul_m(t3, x3), self.mul_m(t5, t4));
        let z3 = self.add_m(self.mul_m(t5, z3), self.mul_m(t3, t1));
        Zp2Proj {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn smul(&self, mut n: u64, mut base: Zp2Proj) -> Zp2Proj {
        let mut acc = Self::infinity();
        while n > 0 {
            if n & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            n >>= 1;
        }
        acc
    }

    /// Formal-group quotient `(-X / Y mod p^2) / p mod p` for `[p]tilde{P} in E_1(Z/p^2 Z)`.
    pub fn smart_psi(&self, pt: Zp2Proj) -> u64 {
        let p_u = u128::from(self.p);
        assert_eq!(pt.x % p_u, 0, "expected point in E_1(Z/p^2 Z)");
        let iy = mod_inv_u128_opt(pt.y, self.p2).expect("Y must be unit mod p^2");
        let t = self.sub_m(0, self.mul_m(pt.x, iy));
        assert_eq!(t % p_u, 0);
        ((t / p_u) % p_u) as u64
    }
}

// ============================================================================
// Statistics Helpers: Pearson r, 8x8 Mutual Information + Permutation Z, FWHT
// ============================================================================

pub fn pearson_z(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut vx = 0.0;
    let mut vy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    if vx <= 0.0 || vy <= 0.0 {
        return (0.0, 0.0);
    }
    let r = num / (vx.sqrt() * vy.sqrt());
    (r, r * n.sqrt())
}

pub fn binned_mi_bits(a_bins: &[usize], b_bins: &[usize], n_bins: usize) -> f64 {
    let n = a_bins.len() as f64;
    let mut joint = vec![0u64; n_bins * n_bins];
    let mut ma = vec![0u64; n_bins];
    let mut mb = vec![0u64; n_bins];
    for (&a, &b) in a_bins.iter().zip(b_bins.iter()) {
        joint[a * n_bins + b] += 1;
        ma[a] += 1;
        mb[b] += 1;
    }
    let mut mi = 0.0;
    for i in 0..n_bins {
        if ma[i] == 0 {
            continue;
        }
        for j in 0..n_bins {
            let c = joint[i * n_bins + j];
            if c == 0 {
                continue;
            }
            let p_ij = (c as f64) / n;
            let p_i = (ma[i] as f64) / n;
            let p_j = (mb[j] as f64) / n;
            mi += p_ij * (p_ij / (p_i * p_j)).log2();
        }
    }
    mi
}

pub fn mi_and_perm_z(
    a_bins: &[usize],
    b_bins: &[usize],
    n_bins: usize,
    n_perms: usize,
    rng: &mut SplitMix64,
) -> (f64, f64, f64) {
    let obs = binned_mi_bits(a_bins, b_bins, n_bins);
    let mut perm = b_bins.to_vec();
    let mut vals = Vec::with_capacity(n_perms);
    for _ in 0..n_perms {
        for i in (1..perm.len()).rev() {
            let j = rng.range_u64((i + 1) as u64) as usize;
            perm.swap(i, j);
        }
        vals.push(binned_mi_bits(a_bins, &perm, n_bins));
    }
    let mean = vals.iter().sum::<f64>() / (n_perms as f64);
    let var = vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / ((n_perms - 1) as f64);
    let sd = var.sqrt().max(1e-12);
    let excess = (obs - mean).max(0.0);
    let z = (obs - mean) / sd;
    (obs, excess, z)
}

pub fn fwht_max_normalized_peak(bits_pm1: &[f64]) -> f64 {
    let n = bits_pm1.len();
    assert!(n.is_power_of_two());
    let mut a = bits_pm1.to_vec();
    let mut h = 1usize;
    while h < n {
        let mut i = 0usize;
        while i < n {
            for j in i..(i + h) {
                let x = a[j];
                let y = a[j + h];
                a[j] = x + y;
                a[j + h] = x - y;
            }
            i += 2 * h;
        }
        h *= 2;
    }
    let norm = (n as f64).sqrt();
    a.iter().map(|v| v.abs() / norm).fold(0.0f64, f64::max)
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

// ============================================================================
// End-to-End Solvers: Matched W=16 Pollard Rho, Direct-IC, and Jet-IC
// ============================================================================

#[derive(Clone, Debug)]
pub struct SolveStats {
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub fmuls: u64,
    pub restarts: u64,
}

/// Matched W=16 cycle-free Teske Pollard rho with Brent cycle detection.
pub fn solve_pollard_rho_w16(
    curve: FpCurve,
    g: FpPoint,
    q: FpPoint,
    rng: &mut SplitMix64,
) -> SolveStats {
    const W: usize = 16;
    let n = curve.order;
    let mut group_ops = 0u64;
    let mut fmuls = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut steps_pt = [FpProj { x: 0, y: 1, z: 0 }; W];
        let mut steps_a = [0u64; W];
        let mut steps_b = [0u64; W];
        for i in 0..W {
            let ai = rng.range_u64(n);
            let bi = rng.range_u64(n);
            let pt = curve.add(curve.smul(ai, g), curve.smul(bi, q));
            steps_pt[i] = FpCurve::to_proj(pt);
            steps_a[i] = ai;
            steps_b[i] = bi;
        }
        let step_fn = |pt: FpPoint, a: u64, b: u64, gops: &mut u64, fm: &mut u64| -> (FpPoint, u64, u64) {
            let idx = match pt {
                FpPoint::Inf => 0usize,
                FpPoint::Aff(x, _) => (x as usize) & (W - 1),
            };
            *gops += 1;
            let nxt = curve.rcb_add(FpCurve::to_proj(pt), steps_pt[idx], fm);
            let aff = curve.to_aff(nxt);
            (
                aff,
                mod_add(a, steps_a[idx], n),
                mod_add(b, steps_b[idx], n),
            )
        };

        let a0 = rng.range_u64(n);
        let b0 = rng.range_u64(n);
        let mut tort = (curve.add(curve.smul(a0, g), curve.smul(b0, q)), a0, b0);
        let mut hare = tort;
        let mut power = 1u64;
        let mut lam = 1u64;
        loop {
            hare = step_fn(hare.0, hare.1, hare.2, &mut group_ops, &mut fmuls);
            if hare.0 == tort.0 {
                break;
            }
            if lam == power {
                tort = hare;
                power *= 2;
                lam = 0;
            }
            lam += 1;
        }
        let db = mod_sub(hare.2, tort.2, n);
        if db != 0 {
            let da = mod_sub(tort.1, hare.1, n);
            let k_rec = mod_mul(da, mod_inv(db, n), n);
            if curve.smul(k_rec, g) == q {
                return SolveStats {
                    k_rec,
                    verified: true,
                    group_ops,
                    fmuls,
                    restarts,
                };
            }
        }
        restarts += 1;
    }
}

/// Exact Gaussian elimination modulo prime `N` on rows `(c_0..c_{L-1}, -a, -b)`
/// to extract a linear relation eliminating all `L` factor-base columns with nonzero `b`.
fn solve_ic_linear_system(rows: &[Vec<u64>], l: usize, n: u64) -> Option<u64> {
    let ncols = l + 2;
    let mut mat: Vec<Vec<u64>> = rows.to_vec();
    let nrows = mat.len();
    let mut pivot_row = 0usize;
    for col in 0..l {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(pr) = found else { continue };
        mat.swap(pivot_row, pr);
        let inv = mod_inv(mat[pivot_row][col], n);
        for entry in mat[pivot_row].iter_mut().take(ncols).skip(col) {
            *entry = mod_mul(*entry, inv, n);
        }
        let prow = mat[pivot_row].clone();
        for (r, row) in mat.iter_mut().enumerate() {
            if r == pivot_row || row[col] == 0 {
                continue;
            }
            let fac = row[col];
            for c in col..ncols {
                let sub = mod_mul(fac, prow[c], n);
                row[c] = mod_sub(row[c], sub, n);
            }
        }
        pivot_row += 1;
        if pivot_row == nrows {
            break;
        }
    }
    for row in mat.iter().skip(pivot_row) {
        let a_coeff = row[l]; // corresponds to -a_comb
        let b_coeff = row[l + 1]; // corresponds to -b_comb
        if b_coeff != 0 {
            // a_coeff * P + b_coeff * Q = O  =>  Q = (-a_coeff / b_coeff) P
            let k = mod_mul(mod_neg(a_coeff, n), mod_inv(b_coeff, n), n);
            return Some(k);
        }
    }
    None
}

/// Build `l` distinct canonical factor-base points on `E(F_p)` ordered by `key_fn`.
pub fn build_factor_base_by_key<F>(
    curve: FpCurve,
    pool: &[FpPoint],
    l: usize,
    mut key_fn: F,
) -> Vec<FpPoint>
where
    F: FnMut(FpPoint) -> u64,
{
    let mut keyed: Vec<(u64, u64, FpPoint)> = pool
        .iter()
        .filter_map(|&pt| match pt {
            FpPoint::Aff(x, y) if y <= curve.p / 2 => Some((key_fn(pt), x, pt)),
            _ => None,
        })
        .collect();
    keyed.sort_unstable_by_key(|&(k, x, _)| (k, x));
    keyed.dedup_by_key(|t| t.1);
    keyed.into_iter().take(l).map(|t| t.2).collect()
}

/// Direct `E(F_p)` m=2 Index Calculus solver using complete RCB arithmetic over `F_p`.
pub fn solve_direct_ic_m2(
    curve: FpCurve,
    g: FpPoint,
    q: FpPoint,
    fb: &[FpPoint],
    rng: &mut SplitMix64,
) -> SolveStats {
    let l = fb.len();
    let n = curve.order;
    let mut group_ops = 0u64;
    let mut fmuls = 0u64;
    let fb_proj: Vec<FpProj> = fb.iter().map(|&p| FpCurve::to_proj(p)).collect();
    let fb_neg_proj: Vec<FpProj> = fb.iter().map(|&p| FpCurve::to_proj(curve.neg(p))).collect();

    // Build pair sum table `±R_i ± R_j` using RCB additions (counted!)
    let mut pair_map: HashMap<(u64, u64), (usize, usize, i8, i8)> =
        HashMap::with_capacity(2 * l * (l + 1));
    for i in 0..l {
        for j in i..l {
            let s_pp = curve.rcb_add(fb_proj[i], fb_proj[j], &mut fmuls);
            group_ops += 1;
            if let FpPoint::Aff(x, y) = curve.to_aff(s_pp) {
                pair_map.entry((x, y)).or_insert((i, j, 1, 1));
                pair_map
                    .entry((x, mod_neg(y, curve.p)))
                    .or_insert((i, j, -1, -1));
            }
            if i != j {
                let s_pm = curve.rcb_add(fb_proj[i], fb_neg_proj[j], &mut fmuls);
                group_ops += 1;
                if let FpPoint::Aff(x, y) = curve.to_aff(s_pm) {
                    pair_map.entry((x, y)).or_insert((i, j, 1, -1));
                    pair_map
                        .entry((x, mod_neg(y, curve.p)))
                        .or_insert((i, j, -1, 1));
                }
            }
        }
    }

    // Collect `m=2` relations via random walk `R_{t+1} = R_t + step_idx`
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(l + 16);
    let mut step_pts = [FpProj { x: 0, y: 1, z: 0 }; 16];
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    for idx in 0..16 {
        let a = rng.range_u64(n);
        let b = rng.range_u64(n);
        step_pts[idx] = FpCurve::to_proj(curve.add(curve.smul(a, g), curve.smul(b, q)));
        step_a[idx] = a;
        step_b[idx] = b;
    }
    let mut cur_a = rng.range_u64(n);
    let mut cur_b = rng.range_u64(n);
    let mut cur_pt = FpCurve::to_proj(curve.add(curve.smul(cur_a, g), curve.smul(cur_b, q)));
    let mut target_rows = l + 8;

    loop {
        let aff = curve.to_aff(cur_pt);
        if let FpPoint::Aff(x, y) = aff {
            if let Some(&(i, j, s1, s2)) = pair_map.get(&(x, y)) {
                let mut row = vec![0u64; l + 2];
                let c1 = if s1 > 0 { 1 } else { n - 1 };
                let c2 = if s2 > 0 { 1 } else { n - 1 };
                row[i] = mod_add(row[i], c1, n);
                row[j] = mod_add(row[j], c2, n);
                row[l] = mod_neg(cur_a, n);
                row[l + 1] = mod_neg(cur_b, n);
                rows.push(row);
                if rows.len() >= target_rows {
                    if let Some(k_rec) = solve_ic_linear_system(&rows, l, n) {
                        if curve.smul(k_rec, g) == q {
                            return SolveStats {
                                k_rec,
                                verified: true,
                                group_ops,
                                fmuls,
                                restarts: 0,
                            };
                        }
                    }
                    target_rows += 6;
                }
            }
            let idx = (rng.next_u64() as usize) & 15;
            cur_pt = curve.rcb_add(cur_pt, step_pts[idx], &mut fmuls);
            group_ops += 1;
            cur_a = mod_add(cur_a, step_a[idx], n);
            cur_b = mod_add(cur_b, step_b[idx], n);
        } else {
            let idx = (rng.next_u64() as usize) & 15;
            cur_pt = curve.rcb_add(cur_pt, step_pts[idx], &mut fmuls);
            group_ops += 1;
            cur_a = mod_add(cur_a, step_a[idx], n);
            cur_b = mod_add(cur_b, step_b[idx], n);
        }
    }
}

/// Jet-lifted `E_eps(R_2)` m=2 Index Calculus solver using canonical Kodaira-Spencer
/// jet factor base `B_jet` and complete projective RCB arithmetic over `R_2 = F_p[eps]/(eps^2)`.
#[allow(clippy::too_many_arguments)]
pub fn solve_jet_ic_m2(
    curve: FpCurve,
    jcurve: JetCurve<2>,
    g: FpPoint,
    q: FpPoint,
    sg: JetProj<2>,
    sq: JetProj<2>,
    sfb: &[JetProj<2>],
    rng: &mut SplitMix64,
) -> SolveStats {
    let l = sfb.len();
    let n = curve.order;
    let p = curve.p;
    let mut group_ops = 0u64;
    let mut fmuls = 0u64;
    let sfb_neg: Vec<JetProj<2>> = sfb.iter().map(|&pt| jcurve.neg(pt)).collect();

    // Build pair sum table `±s(R_i) ± s(R_j)` in `E_eps(R_2)` (counted!)
    let mut pair_map: HashMap<(u64, u64), (usize, usize, i8, i8)> =
        HashMap::with_capacity(2 * l * (l + 1));
    for i in 0..l {
        for j in i..l {
            let s_pp = jcurve.add(sfb[i], sfb[j], &mut fmuls);
            group_ops += 1;
            if s_pp.z.c[0] != 0 {
                let iz0 = mod_inv(s_pp.z.c[0], p);
                let x0 = mod_mul(s_pp.x.c[0], iz0, p);
                let y0 = mod_mul(s_pp.y.c[0], iz0, p);
                pair_map.entry((x0, y0)).or_insert((i, j, 1, 1));
                pair_map
                    .entry((x0, mod_neg(y0, p)))
                    .or_insert((i, j, -1, -1));
            }
            if i != j {
                let s_pm = jcurve.add(sfb[i], sfb_neg[j], &mut fmuls);
                group_ops += 1;
                if s_pm.z.c[0] != 0 {
                    let iz0 = mod_inv(s_pm.z.c[0], p);
                    let x0 = mod_mul(s_pm.x.c[0], iz0, p);
                    let y0 = mod_mul(s_pm.y.c[0], iz0, p);
                    pair_map.entry((x0, y0)).or_insert((i, j, 1, -1));
                    pair_map
                        .entry((x0, mod_neg(y0, p)))
                        .or_insert((i, j, -1, 1));
                }
            }
        }
    }

    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(l + 16);
    let mut step_pts = [JetCurve::<2>::infinity(); 16];
    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut setup_fm = 0u64;
    for idx in 0..16 {
        let a = rng.range_u64(n);
        let b = rng.range_u64(n);
        let p_a = jcurve.smul(a, sg, &mut setup_fm);
        let p_b = jcurve.smul(b, sq, &mut setup_fm);
        step_pts[idx] = jcurve.add(p_a, p_b, &mut setup_fm);
        step_a[idx] = a;
        step_b[idx] = b;
    }
    let mut cur_a = rng.range_u64(n);
    let mut cur_b = rng.range_u64(n);
    let p_a0 = jcurve.smul(cur_a, sg, &mut setup_fm);
    let p_b0 = jcurve.smul(cur_b, sq, &mut setup_fm);
    let mut cur_pt = jcurve.add(p_a0, p_b0, &mut setup_fm);
    let mut target_rows = l + 8;

    loop {
        if cur_pt.z.c[0] != 0 {
            let iz0 = mod_inv(cur_pt.z.c[0], p);
            let x0 = mod_mul(cur_pt.x.c[0], iz0, p);
            let y0 = mod_mul(cur_pt.y.c[0], iz0, p);
            if let Some(&(i, j, s1, s2)) = pair_map.get(&(x0, y0)) {
                let mut row = vec![0u64; l + 2];
                let c1 = if s1 > 0 { 1 } else { n - 1 };
                let c2 = if s2 > 0 { 1 } else { n - 1 };
                row[i] = mod_add(row[i], c1, n);
                row[j] = mod_add(row[j], c2, n);
                row[l] = mod_neg(cur_a, n);
                row[l + 1] = mod_neg(cur_b, n);
                rows.push(row);
                if rows.len() >= target_rows {
                    if let Some(k_rec) = solve_ic_linear_system(&rows, l, n) {
                        if curve.smul(k_rec, g) == q {
                            return SolveStats {
                                k_rec,
                                verified: true,
                                group_ops,
                                fmuls,
                                restarts: 0,
                            };
                        }
                    }
                    target_rows += 6;
                }
            }
            let idx = (rng.next_u64() as usize) & 15;
            cur_pt = jcurve.add(cur_pt, step_pts[idx], &mut fmuls);
            group_ops += 1;
            cur_a = mod_add(cur_a, step_a[idx], n);
            cur_b = mod_add(cur_b, step_b[idx], n);
        } else {
            let idx = (rng.next_u64() as usize) & 15;
            cur_pt = jcurve.add(cur_pt, step_pts[idx], &mut fmuls);
            group_ops += 1;
            cur_a = mod_add(cur_a, step_a[idx], n);
            cur_b = mod_add(cur_b, step_b[idx], n);
        }
    }
}

// ============================================================================
// Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_jet_ring_arithmetic_and_fmul_counts() {
        let p = 1009u64;
        // k = 2: 3 fmuls
        let a2 = Jet::from_coeffs([7, 13], p);
        let b2 = Jet::from_coeffs([19, 29], p);
        let mut fm2 = 0u64;
        let prod2 = a2.mul(b2, p, &mut fm2);
        assert_eq!(fm2, 3);
        let inv2 = a2.inv(p, &mut fm2);
        let mut dummy = 0u64;
        assert_eq!(a2.mul(inv2, p, &mut dummy), Jet::from_fp(1, p));
        assert_eq!(prod2.mul(inv2, p, &mut dummy), b2);

        // k = 3: 6 fmuls
        let a3 = Jet::from_coeffs([7, 13, 41], p);
        let b3 = Jet::from_coeffs([19, 29, 53], p);
        let mut fm3 = 0u64;
        let prod3 = a3.mul(b3, p, &mut fm3);
        assert_eq!(fm3, 6);
        let inv3 = a3.inv(p, &mut fm3);
        assert_eq!(a3.mul(inv3, p, &mut dummy), Jet::from_fp(1, p));
        assert_eq!(prod3.mul(inv3, p, &mut dummy), b3);

        // k = 4: 10 fmuls
        let a4 = Jet::from_coeffs([7, 13, 41, 89], p);
        let b4 = Jet::from_coeffs([19, 29, 53, 97], p);
        let mut fm4 = 0u64;
        let prod4 = a4.mul(b4, p, &mut fm4);
        assert_eq!(fm4, 10);
        let inv4 = a4.inv(p, &mut fm4);
        assert_eq!(a4.mul(inv4, p, &mut dummy), Jet::from_fp(1, p));
        assert_eq!(prod4.mul(inv4, p, &mut dummy), b4);
    }

    #[test]
    fn test_e1_formal_log_k2_k3_k4_and_k6_nonlinear() {
        let p = 1009u64;
        // Verify k=4 E_1 DLP and p-annihilation
        let jc4 = JetCurve::<4> {
            p,
            order: 1019,
            a: Jet::from_coeffs([11, 3, 5, 7], p),
            b: Jet::from_coeffs([23, 2, 11, 13], p),
        };
        let t = Jet::from_coeffs([0, 17, 29, 43], p);
        let pt = jc4.e1_point_from_t(t);
        assert!(jc4.is_on_curve(pt));
        let mut fm = 0u64;
        let m = 371u64;
        let qt = jc4.smul(m, pt, &mut fm);
        assert!(jc4.is_on_curve(qt));
        assert_eq!(jc4.solve_e1_dlp(pt, qt), Some(m));
        assert!(jc4.is_infinity(jc4.smul(p, pt, &mut fm)));

        // Verify k=6 nonlinear formal-group term (2/5)*A*t^5 is essential!
        let jc6 = JetCurve::<6> {
            p,
            order: 1019,
            a: Jet::from_coeffs([11, 3, 5, 7, 13, 17], p),
            b: Jet::from_coeffs([23, 2, 11, 13, 19, 23], p),
        };
        let t6 = Jet::from_coeffs([0, 5, 11, 13, 17, 19], p);
        let p6 = jc6.e1_point_from_t(t6);
        assert!(jc6.is_on_curve(p6));
        let q6 = jc6.smul(7, p6, &mut fm);
        let raw_t_q6 = jc6.formal_t(q6);
        // Raw t is NOT linear at eps^5 when A_0 != 0!
        assert_ne!(raw_t_q6.c[5], mod_mul(7, t6.c[5], p));
        // Formal logarithm log_E(t) = t + (2/5)*A*t^5 IS strictly linear at ALL orders 1..=5!
        let log_p = jc6.formal_log(t6);
        let log_q = jc6.formal_log(raw_t_q6);
        for idx in 1..6 {
            assert_eq!(log_q.c[idx], mod_mul(7, log_p.c[idx], p));
        }
    }

    #[test]
    fn test_anomalous_smart_vs_equal_char_ks_dichotomy() {
        let mut rng = SplitMix64::new(42);
        let anom = generate_anomalous_curves(14, 2, &mut rng);
        for c in anom {
            let pt = c.first_point();
            let FpPoint::Aff(x0, y0) = pt else { unreachable!() };
            let k_secret = 1234 % c.p;
            let FpPoint::Aff(qx, qy) = c.smul(k_secret, pt) else { unreachable!() };

            // 1. Mixed-char Z/p^2 Z Smart lift
            let zp2 = Zp2Curve::new(c.p, u128::from(c.a) + u128::from(c.p), u128::from(c.b));
            let lp = zp2.lift_affine(x0, y0);
            let lq = zp2.lift_affine(qx, qy);
            let pp = zp2.smul(c.p, lp);
            let pq = zp2.smul(c.p, lq);
            let psi_p = zp2.smart_psi(pp);
            let psi_q = zp2.smart_psi(pq);
            assert_ne!(psi_p, 0);
            assert_eq!(mod_mul(psi_q, mod_inv(psi_p, c.p), c.p), k_secret);

            // 2. Equal-char trivial lift: [p]P~ == O
            let jc_triv = JetCurve::<2> {
                p: c.p,
                order: c.p,
                a: Jet::from_coeffs([c.a, 0], c.p),
                b: Jet::from_coeffs([c.b, 0], c.p),
            };
            let mut fm = 0u64;
            let lt = jc_triv.lift_affine(x0, y0, [0, 7]);
            assert!(jc_triv.is_infinity(jc_triv.smul(c.p, lt, &mut fm)));

            // 3. Equal-char isotrivial deformation: 3*B*A1 - 2*A*B1 == 0 => [p]P~ == O
            let a1_iso = mod_mul(2, c.a, c.p);
            let b1_iso = mod_mul(3, c.b, c.p);
            let jc_iso = JetCurve::<2> {
                p: c.p,
                order: c.p,
                a: Jet::from_coeffs([c.a, a1_iso], c.p),
                b: Jet::from_coeffs([c.b, b1_iso], c.p),
            };
            assert_eq!(jc_iso.ks_invariant(), 0);
            let li = jc_iso.lift_affine(x0, y0, [0, 11]);
            assert!(jc_iso.is_infinity(jc_iso.smul(c.p, li, &mut fm)));

            // 4. Equal-char non-trivial KS deformation: [p]P~ != O and solves anomalous DLP in O(1)!
            let jc_ks = JetCurve::<2> {
                p: c.p,
                order: c.p,
                a: Jet::from_coeffs([c.a, 1], c.p),
                b: Jet::from_coeffs([c.b, 0], c.p),
            };
            assert_ne!(jc_ks.ks_invariant(), 0);
            let lp_ks = jc_ks.lift_affine(x0, y0, [0, 13]);
            let lq_ks = jc_ks.lift_affine(qx, qy, [0, 29]);
            let r_p = jc_ks.smul(c.p, lp_ks, &mut fm);
            let r_q = jc_ks.smul(c.p, lq_ks, &mut fm);
            let tp = jc_ks.formal_t(r_p).c[1];
            let tq = jc_ks.formal_t(r_q).c[1];
            assert_ne!(tp, 0);
            assert_eq!(mod_mul(tq, mod_inv(tp, c.p), c.p), k_secret);
        }
    }

    #[test]
    fn test_schur_zassenhaus_and_end_to_end_solvers() {
        let mut rng = SplitMix64::new(999);
        let c = generate_prime_order_curve(12, true, &mut rng);
        let jc = JetCurve::<2> {
            p: c.p,
            order: c.order,
            a: Jet::from_coeffs([c.a, 1], c.p),
            b: Jet::from_coeffs([c.b, 2], c.p),
        };
        let g = c.first_point();
        let FpPoint::Aff(gx, gy) = g else { unreachable!() };
        let mut fm = 0u64;
        let l1 = jc.lift_affine(gx, gy, [0, 5]);
        let l2 = jc.lift_affine(gx, gy, [0, 99 % c.p]);
        let s1 = jc.sz_section_m1(l1, &mut fm);
        let s2 = jc.sz_section_m2(l2, &mut fm);
        assert_eq!(s1, s2);
        assert!(jc.is_infinity(jc.smul(c.order, s1, &mut fm)));

        let k = 777 % c.order;
        let q = c.smul(k, g);
        let rho = solve_pollard_rho_w16(c, g, q, &mut rng);
        assert!(rho.verified && rho.k_rec == k);
    }
}
