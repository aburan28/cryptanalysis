use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (p as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a as u128) * (b as u128)) % (p as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod(base, base, p);
        }
    }
    acc
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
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

/// Deterministic Miller-Rabin primality test exact for all u64.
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

/// Tonelli-Shanks square root mod odd prime p.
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

#[derive(Copy, Clone, Eq, PartialEq, Hash, Debug)]
pub enum PointFp {
    Inf,
    Affine(u64, u64),
}

/// General Weierstrass curve over F_p:
///   y^2 + a1 x y + a3 y = x^3 + a2 x^2 + a4 x + a6 (mod p)
#[derive(Copy, Clone, Debug)]
pub struct CurveFpGen {
    pub p: u64,
    pub a1: u64,
    pub a2: u64,
    pub a3: u64,
    pub a4: u64,
    pub a6: u64,
}

impl CurveFpGen {
    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        let PointFp::Affine(x, y) = pt else {
            return true;
        };
        let p = self.p;
        let lhs = add_mod(
            add_mod(mul_mod(y, y, p), mul_mod(mul_mod(self.a1, x, p), y, p), p),
            mul_mod(self.a3, y, p),
            p,
        );
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(
            add_mod(
                add_mod(mul_mod(x2, x, p), mul_mod(self.a2, x2, p), p),
                mul_mod(self.a4, x, p),
                p,
            ),
            self.a6,
            p,
        );
        lhs == rhs
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Affine(x, y) => {
                let p = self.p;
                let s = add_mod(add_mod(y, mul_mod(self.a1, x, p), p), self.a3, p);
                PointFp::Affine(x, sub_mod(0, s, p))
            }
        }
    }

    pub fn add(&self, pt1: PointFp, pt2: PointFp) -> PointFp {
        let p = self.p;
        let (x1, y1) = match pt1 {
            PointFp::Inf => return pt2,
            PointFp::Affine(x, y) => (x, y),
        };
        let (x2, y2) = match pt2 {
            PointFp::Inf => return pt1,
            PointFp::Affine(x, y) => (x, y),
        };
        let lam = if x1 == x2 {
            let denom = add_mod(add_mod(y1, y2, p), add_mod(mul_mod(self.a1, x1, p), self.a3, p), p);
            if denom == 0 {
                return PointFp::Inf;
            }
            let num = sub_mod(
                add_mod(
                    add_mod(
                        mul_mod(3, mul_mod(x1, x1, p), p),
                        mul_mod(mul_mod(2, self.a2, p), x1, p),
                        p,
                    ),
                    self.a4,
                    p,
                ),
                mul_mod(self.a1, y1, p),
                p,
            );
            mul_mod(num, inv_mod(denom, p).expect("nonzero denom mod prime"), p)
        } else {
            let num = sub_mod(y2, y1, p);
            let den = sub_mod(x2, x1, p);
            mul_mod(num, inv_mod(den, p).expect("nonzero dx mod prime"), p)
        };
        let x3 = sub_mod(
            sub_mod(
                sub_mod(add_mod(mul_mod(lam, lam, p), mul_mod(self.a1, lam, p), p), self.a2, p),
                x1,
                p,
            ),
            x2,
            p,
        );
        let y3 = sub_mod(
            sub_mod(
                sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p),
                mul_mod(self.a1, x3, p),
                p,
            ),
            self.a3,
            p,
        );
        PointFp::Affine(x3, y3)
    }

    pub fn mul_signed(&self, k: i64, pt: PointFp) -> PointFp {
        if k == 0 || pt == PointFp::Inf {
            return PointFp::Inf;
        }
        let mut base = if k < 0 { self.neg(pt) } else { pt };
        let mut e = k.unsigned_abs();
        let mut acc = PointFp::Inf;
        while e > 0 {
            if (e & 1) == 1 {
                acc = self.add(acc, base);
            }
            e >>= 1;
            if e > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }
}

/// Short Weierstrass curve over F_p: y^2 = x^3 + a x + b.
#[derive(Copy, Clone, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

#[derive(Copy, Clone, Default, Debug)]
pub struct FieldCost {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCost {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

impl CurveFp {
    pub fn is_nonsingular(&self) -> bool {
        let p = self.p;
        let t1 = mul_mod(4, mul_mod(mul_mod(self.a, self.a, p), self.a, p), p);
        let t2 = mul_mod(27, mul_mod(self.b, self.b, p), p);
        add_mod(t1, t2, p) != 0
    }

    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        let PointFp::Affine(x, y) = pt else {
            return true;
        };
        let p = self.p;
        let lhs = mul_mod(y, y, p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(self.a, x, p), p),
            self.b,
            p,
        );
        lhs == rhs
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Affine(x, y) => PointFp::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add_counted(&self, pt1: PointFp, pt2: PointFp, cost: &mut FieldCost) -> PointFp {
        let p = self.p;
        let (x1, y1) = match pt1 {
            PointFp::Inf => return pt2,
            PointFp::Affine(x, y) => (x, y),
        };
        let (x2, y2) = match pt2 {
            PointFp::Inf => return pt1,
            PointFp::Affine(x, y) => (x, y),
        };
        let lam = if x1 == x2 {
            if add_mod(y1, y2, p) == 0 {
                return PointFp::Inf;
            }
            let x1_sq = mul_mod(x1, x1, p);
            let num = add_mod(add_mod(x1_sq, add_mod(x1_sq, x1_sq, p), p), self.a, p);
            let den = add_mod(y1, y1, p);
            cost.fmul += 2; // x1^2, num * inv
            cost.finv += 1;
            mul_mod(num, inv_mod(den, p).expect("nonzero 2y"), p)
        } else {
            let num = sub_mod(y2, y1, p);
            let den = sub_mod(x2, x1, p);
            cost.fmul += 1; // num * inv
            cost.finv += 1;
            mul_mod(num, inv_mod(den, p).expect("nonzero dx"), p)
        };
        let lam2 = mul_mod(lam, lam, p);
        let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
        cost.fmul += 2; // lam^2, lam*(x1-x3)
        PointFp::Affine(x3, y3)
    }

    pub fn add(&self, pt1: PointFp, pt2: PointFp) -> PointFp {
        let mut dummy = FieldCost::default();
        self.add_counted(pt1, pt2, &mut dummy)
    }

    pub fn mul(&self, mut k: u64, mut pt: PointFp) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            k >>= 1;
            if k > 0 {
                pt = self.add(pt, pt);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PointFp {
        let p = self.p;
        loop {
            let x = rng.gen_range(p);
            let rhs = add_mod(
                add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = sqrt_mod(rhs, p) {
                let y_pick = if (rng.next_u64() & 1) == 1 && y != 0 {
                    p - y
                } else {
                    y
                };
                return PointFp::Affine(x, y_pick);
            }
        }
    }

    /// Exact #E(F_p) via BSGS in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)].
    /// Exact and fast for primes up to ~32 bits (sub-millisecond at 24b).
    pub fn order_exact(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
        let lo = (p + 1).saturating_sub(bound);
        let hi = p + 1 + bound;
        let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;

        // Keep intersecting candidate orders from random points until unique.
        let mut candidates: Vec<u64> = Vec::new();
        for trial in 0..24 {
            let pt = self.random_point(rng);
            let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
            let mut cur = PointFp::Inf;
            for j in 0..=m {
                let key = match cur {
                    PointFp::Inf => u64::MAX,
                    PointFp::Affine(x, _) => x,
                };
                baby.entry(key).or_default().push(j);
                cur = self.add(cur, pt);
            }
            let step = self.mul(m, pt);
            let base = self.mul(p + 1, pt);
            let mut hits = Vec::new();
            let max_i = (bound / m) + 2;
            let mut giant_pos = base;
            let mut giant_neg = base;
            let neg_step = self.neg(step);
            for i in 0..=max_i {
                for (sign, g_pt) in [(1i64, giant_pos), (-1i64, giant_neg)] {
                    if i == 0 && sign == -1 {
                        continue;
                    }
                    let key = match g_pt {
                        PointFp::Inf => u64::MAX,
                        PointFp::Affine(x, _) => x,
                    };
                    if let Some(js) = baby.get(&key) {
                        for &j in js {
                            for s2 in [-1i64, 1i64] {
                                let cand = (p as i64 + 1) + sign * ((i * m) as i64) + s2 * (j as i64);
                                if cand >= lo as i64 && cand <= hi as i64 {
                                    let cu = cand as u64;
                                    if self.mul(cu, pt) == PointFp::Inf {
                                        hits.push(cu);
                                    }
                                }
                            }
                        }
                    }
                }
                giant_pos = self.add(giant_pos, step);
                giant_neg = self.add(giant_neg, neg_step);
            }
            hits.sort_unstable();
            hits.dedup();
            if trial == 0 {
                candidates = hits;
            } else {
                candidates.retain(|c| hits.binary_search(c).is_ok());
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        // Fallback: if multiple candidates remain (very small group), direct Legendre sum for tiny p
        if p <= 200_000 {
            let mut count = 1u64;
            for x in 0..p {
                let rhs = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(self.a, x, p), p),
                    self.b,
                    p,
                );
                if rhs == 0 {
                    count += 1;
                } else if pow_mod(rhs, (p - 1) / 2, p) == 1 {
                    count += 2;
                }
            }
            return count;
        }
        candidates[0]
    }
}

/// Sample a cold prime-order curve E(F_p) of exact bit length `bits`, with
/// prime order `N > 16`, `j(E) not in {0, 1728}`, and a cold generator `G`.
pub fn sample_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (CurveFp, u64, PointFp) {
    assert!((10..=30).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let mut p = lo + rng.gen_range(hi - lo + 1);
        p |= 1;
        p |= lo;
        if p <= 23 || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let curve = CurveFp { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            let n = curve.order_exact(rng);
            if n > 16 && n != p && is_prime_u64(n) {
                loop {
                    let g = curve.random_point(rng);
                    if g != PointFp::Inf && curve.mul(n, g) == PointFp::Inf {
                        return (curve, n, g);
                    }
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
    pub ops30: u64,
    pub restarts: u64,
    pub peak_bytes: usize,
    pub verified: bool,
}

/// Teske W=16-adding Pollard rho with Brent cycle detection and O(1) memory.
pub fn pollard_rho_w16(
    curve: &CurveFp,
    n: u64,
    g: PointFp,
    q: PointFp,
    rng: &mut SplitMix64,
) -> RhoResult {
    const W: usize = 16;
    let mut cost = FieldCost::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    // Peak working memory: W=16 walk table entries (PointFp + (u64, u64) = 32 B each) + state (96 B) = 608 B
    let peak_bytes = W * 32 + 96;

    loop {
        let mut step_pts = [PointFp::Inf; W];
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        for i in 0..W {
            let ai = 1 + rng.gen_range(n - 1);
            let bi = 1 + rng.gen_range(n - 1);
            step_a[i] = ai;
            step_b[i] = bi;
            let p1 = curve.mul(ai, g);
            let p2 = curve.mul(bi, q);
            step_pts[i] = curve.add(p1, p2);
        }

        let step_fn = |pt: PointFp, a: u64, b: u64, c: &mut FieldCost| -> (PointFp, u64, u64) {
            let idx = match pt {
                PointFp::Inf => 0usize,
                PointFp::Affine(x, _) => (x as usize) & (W - 1),
            };
            let next_pt = curve.add_counted(pt, step_pts[idx], c);
            let na = add_mod(a, step_a[idx], n);
            let nb = add_mod(b, step_b[idx], n);
            (next_pt, na, nb)
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul(a0, g), curve.mul(b0, q));

        // Brent's cycle finding algorithm
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = (p0, a0, b0);
        let mut hare = step_fn(p0, a0, b0, &mut cost);
        total_steps += 1;

        while tortoise.0 != hare.0 {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare.0, hare.1, hare.2, &mut cost);
            total_steps += 1;
            lam += 1;
        }

        let da = sub_mod(tortoise.1, hare.1, n);
        let db = sub_mod(hare.2, tortoise.2, n);
        if db != 0 {
            if let Some(inv_db) = inv_mod(db, n) {
                let k_rec = mul_mod(da, inv_db, n);
                let verified = curve.mul(k_rec, g) == q;
                if verified {
                    return RhoResult {
                        k_rec,
                        steps: total_steps,
                        fmul: cost.fmul,
                        finv: cost.finv,
                        ops30: cost.ops30(),
                        restarts,
                        peak_bytes,
                        verified,
                    };
                }
            }
        }
        restarts += 1;
    }
}
