//! Zero-dependency finite-field (`F_p`, `F_{p^3}`), elliptic curve (`E(F_p)`, `E(F_{p^3})`),
//! SplitMix64 PRNG, and matched cold `<-1>`-Pollard rho (`W = 16`) primitives.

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
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

/// Prime field `F_p` arithmetic with optional exact `fmul` counting.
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
        p - (b - a)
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

#[inline]
pub fn fp_mul_c(a: u64, b: u64, p: u64, fmul: &mut u64) -> u64 {
    *fmul += 1;
    fp_mul(a, b, p)
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_pow_c(mut base: u64, mut exp: u64, p: u64, fmul: &mut u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul_c(acc, base, p, fmul);
        }
        base = fp_mul_c(base, base, p, fmul);
        exp >>= 1;
    }
    acc
}

/// Extended Euclidean modular inverse mod `p` (assumes `a != 0` and `gcd(a, p) == 1`).
pub fn fp_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = p as i128;
    let mut new_r: i128 = a as i128;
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

/// Counted field inverse (charges 1 inversion = `ceil(log2 p)` `fmul` via Fermat cost proxy,
/// or exact Fermat exponentiation `a^(p-2)` for exact counted arithmetic).
pub fn fp_inv_c(a: u64, p: u64, fmul: &mut u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let res = fp_inv(a, p)?;
    // Charge standard 12-fmul inversion proxy (consistent with lab ops30 / fmul accounting)
    *fmul += 12;
    Some(res)
}

/// Tonelli-Shanks square root mod odd prime `p`.
pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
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

pub fn fp_sqrt_c(n: u64, p: u64, fmul: &mut u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow_c(n, (p - 1) / 2, p, fmul) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow_c(n, (p + 1) / 4, p, fmul));
    }
    // Charge deterministic exponentiation cost and return exact Tonelli-Shanks root.
    let _ = fp_pow_c(n, (p - 1) / 4, p, fmul);
    fp_sqrt(n, p)
}

/// Deterministic Miller-Rabin primality test exact for all 64-bit integers.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    let bases = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'outer: for &a in &bases {
        if a >= n {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = fp_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

/// Short Weierstrass elliptic curve `E(F_p): y^2 = x^3 + a*x + b`.
#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: PointFp,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp {
    Inf,
    Affine(u64, u64),
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: PointFp) -> bool {
        match pt {
            PointFp::Inf => true,
            PointFp::Affine(x, y) => {
                let lhs = fp_mul(y, y, self.p);
                let x2 = fp_mul(x, x, self.p);
                let x3 = fp_mul(x2, x, self.p);
                let ax = fp_mul(self.a, x, self.p);
                let rhs = fp_add(fp_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp) -> PointFp {
        match pt {
            PointFp::Inf => PointFp::Inf,
            PointFp::Affine(x, y) => PointFp::Affine(x, fp_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: PointFp, p2: PointFp) -> PointFp {
        let mut dummy = 0u64;
        self.add_c(p1, p2, &mut dummy)
    }

    pub fn add_c(&self, p1: PointFp, p2: PointFp, fmul: &mut u64) -> PointFp {
        match (p1, p2) {
            (PointFp::Inf, q) | (q, PointFp::Inf) => q,
            (PointFp::Affine(x1, y1), PointFp::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return PointFp::Inf;
                    }
                    let num = fp_add(
                        fp_mul_c(3, fp_mul_c(x1, x1, p, fmul), p, fmul),
                        self.a,
                        p,
                    );
                    let den = fp_add(y1, y1, p);
                    let inv = match fp_inv_c(den, p, fmul) {
                        Some(v) => v,
                        None => return PointFp::Inf,
                    };
                    let lam = fp_mul_c(num, inv, p, fmul);
                    let x3 = fp_sub(fp_sub(fp_mul_c(lam, lam, p, fmul), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, fmul), y1, p);
                    PointFp::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = fp_sub(x2, x1, p);
                    let inv = fp_inv_c(den, p, fmul).expect("x1 != x2");
                    let lam = fp_mul_c(num, inv, p, fmul);
                    let x3 = fp_sub(fp_sub(fp_mul_c(lam, lam, p, fmul), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, fmul), y1, p);
                    PointFp::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: PointFp) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_c(&self, mut k: u64, mut base: PointFp, fmul: &mut u64) -> PointFp {
        let mut acc = PointFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_c(acc, base, fmul);
            }
            base = self.add_c(base, base, fmul);
            k >>= 1;
        }
        acc
    }

    /// Exact point count `#E(F_p)` via Legendre-symbol sum (fast for `p <= 2^20`).
    pub fn count_points(p: u64, a: u64, b: u64) -> u64 {
        let mut total = 1u64; // point at infinity
        let exp = (p - 1) / 2;
        for x in 0..p {
            let x2 = fp_mul(x, x, p);
            let rhs = fp_add(fp_add(fp_mul(x2, x, p), fp_mul(a, x, p), p), b, p);
            if rhs == 0 {
                total += 1;
            } else if fp_pow(rhs, exp, p) == 1 {
                total += 2;
            }
        }
        total
    }

    /// Fast BSGS / Mestre-style order finding for `p` up to `2^20` (uses Hasse bound).
    pub fn find_order_hasse(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, PointFp)> {
        // For small p <= 1 << 14, direct point counting is instant.
        if p <= (1 << 14) {
            let n = Self::count_points(p, a, b);
            if !is_prime(n) || n == p {
                return None;
            }
            let tmp = CurveFp {
                p,
                a,
                b,
                order: n,
                g: PointFp::Inf,
            };
            for _ in 0..200 {
                let x = rng.next_range(p);
                let rhs = fp_add(fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(a, x, p), p), b, p);
                if let Some(y) = fp_sqrt(rhs, p) {
                    if y != 0 {
                        let pt = PointFp::Affine(x, y);
                        if tmp.scalar_mul(n, pt) == PointFp::Inf {
                            return Some((n, pt));
                        }
                    }
                }
            }
            return None;
        }
        // For 15b..20b, use Hasse-interval BSGS on a random point to find exact order if prime.
        let tmp = CurveFp {
            p,
            a,
            b,
            order: 0,
            g: PointFp::Inf,
        };
        let mut pt = PointFp::Inf;
        for _ in 0..100 {
            let x = rng.next_range(p);
            let rhs = fp_add(fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(a, x, p), p), b, p);
            if let Some(y) = fp_sqrt(rhs, p) {
                if y != 0 {
                    pt = PointFp::Affine(x, y);
                    break;
                }
            }
        }
        if pt == PointFp::Inf {
            return None;
        }
        let sqrt_p = (p as f64).sqrt().ceil() as u64;
        let bound = 2 * sqrt_p + 2;
        let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;
        let mut table: HashMap<PointFp, u64> = HashMap::with_capacity(m as usize + 1);
        let mut cur = PointFp::Inf;
        for j in 0..m {
            table.entry(cur).or_insert(j);
            cur = tmp.add(cur, pt);
        }
        let giant = tmp.scalar_mul(m, pt);
        let low = (p + 1).saturating_sub(bound);
        let mut cur_g = tmp.scalar_mul(low, pt);
        let mut candidates = Vec::new();
        let steps = (2 * bound) / m + 2;
        for i in 0..=steps {
            let neg_g = tmp.neg(cur_g);
            if let Some(&j) = table.get(&neg_g) {
                let n = low + i * m + j;
                if n > 1 && n >= (p + 1).saturating_sub(2 * sqrt_p) && n <= p + 1 + 2 * sqrt_p {
                    candidates.push(n);
                }
            }
            cur_g = tmp.add(cur_g, giant);
        }
        // If there is a unique prime candidate in the Hasse interval (and != p), verify with a 2nd point.
        let prime_cands: Vec<u64> = candidates
            .into_iter()
            .filter(|&n| n != p && is_prime(n))
            .collect();
        if prime_cands.len() != 1 {
            return None;
        }
        let n = prime_cands[0];
        if tmp.scalar_mul(n, pt) != PointFp::Inf {
            return None;
        }
        // Verify with a second independent point (rules out twist or proper subgroup).
        for _ in 0..50 {
            let x2 = rng.next_range(p);
            let rhs = fp_add(
                fp_add(fp_mul(fp_mul(x2, x2, p), x2, p), fp_mul(a, x2, p), p),
                b,
                p,
            );
            if let Some(y2) = fp_sqrt(rhs, p) {
                let q = PointFp::Affine(x2, y2);
                if q != PointFp::Inf {
                    if tmp.scalar_mul(n, q) != PointFp::Inf {
                        return None;
                    }
                    return Some((n, pt));
                }
            }
        }
        None
    }

    /// Deterministically sample a non-anomalous prime-order `E(F_p)` curve of exact `bits` bit-length.
    pub fn sample_prime_order(bits: u32, rng: &mut SplitMix64) -> Self {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        loop {
            let p_cand = (lo + rng.next_range(hi - lo)) | 1;
            if !is_prime(p_cand) {
                continue;
            }
            for _ in 0..32 {
                let a = 1 + rng.next_range(p_cand - 1);
                let b = 1 + rng.next_range(p_cand - 1);
                let disc = fp_add(
                    fp_mul(4, fp_mul(fp_mul(a, a, p_cand), a, p_cand), p_cand),
                    fp_mul(27, fp_mul(b, b, p_cand), p_cand),
                    p_cand,
                );
                if disc == 0 {
                    continue;
                }
                if let Some((order, g)) = Self::find_order_hasse(p_cand, a, b, rng) {
                    if order >= lo && order <= hi + (1 << (bits / 2 + 2)) {
                        return CurveFp {
                            p: p_cand,
                            a,
                            b,
                            order,
                            g,
                        };
                    }
                }
            }
        }
    }

    /// Evaluate Semaev `S_3(x1, x2, x3)` on this curve.
    pub fn eval_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let dx = fp_sub(x1, x2, p);
        let dx2 = fp_mul(dx, dx, p);
        let x3_2 = fp_mul(x3, x3, p);
        let t1 = fp_mul(dx2, x3_2, p);
        let s = fp_add(x1, x2, p);
        let prod = fp_mul(x1, x2, p);
        let inner = fp_add(
            fp_mul(s, fp_add(prod, self.a, p), p),
            fp_mul(2, self.b, p),
            p,
        );
        let t2 = fp_mul(fp_mul(2, inner, p), x3, p);
        let diff = fp_sub(prod, self.a, p);
        let t3 = fp_sub(fp_mul(diff, diff, p), fp_mul(fp_mul(4, self.b, p), s, p), p);
        fp_add(fp_sub(t1, t2, p), t3, p)
    }

    /// Sample `size` points in `E(F_p)` with distinct x-coordinates and known random scalars.
    pub fn sample_factor_base(
        &self,
        size: usize,
        rng: &mut SplitMix64,
    ) -> Vec<(u64, PointFp)> {
        let mut used_x = std::collections::HashSet::with_capacity(size * 2);
        let mut out = Vec::with_capacity(size);
        while out.len() < size {
            let s = 1 + rng.next_range(self.order - 1);
            let pt = self.scalar_mul(s, self.g);
            if let PointFp::Affine(x, _) = pt {
                if used_x.insert(x) {
                    out.push((s, pt));
                }
            }
        }
        out
    }
}

/// Matched cold `<-1>`-equivalence-class Pollard rho (`W = 16`, Brent cycle detection).
pub struct RhoResult {
    pub k_rec: u64,
    pub steps: u64,
    pub fmul: u64,
    pub restarts: u64,
    pub verified: bool,
}

fn canonical_neg_fp(pt: PointFp, p: u64) -> (PointFp, bool) {
    match pt {
        PointFp::Inf => (PointFp::Inf, false),
        PointFp::Affine(x, y) => {
            if y > p / 2 {
                (PointFp::Affine(x, p - y), true)
            } else {
                (pt, false)
            }
        }
    }
}

pub fn solve_pollard_rho_w16(
    curve: &CurveFp,
    q: PointFp,
    seed: u64,
) -> RhoResult {
    let mut rng = SplitMix64::new(seed);
    let n = curve.order;
    let mut fmul = 0u64;
    let mut steps = 0u64;
    let mut restarts = 0u64;

    loop {
        // W = 16 deterministic additive walk table built via Pell-doubling recurrence
        // `W_j = 2*W_{j-1} + W_{j-2} (+ optional random G/Q offset)`: costs only O(W) = ~32
        // group ops total (no O(W log N) setup distortion at 12b) while exponentially separating
        // all scalars (a_j, b_j) to prevent small-relation fruitless cycles under <-1>.
        let mut wa = [0u64; 16];
        let mut wb = [0u64; 16];
        let mut wp = [PointFp::Inf; 16];
        wa[0] = 1;
        wb[0] = 0;
        wp[0] = curve.g;
        wa[1] = 0;
        wb[1] = 1;
        wp[1] = q;
        for j in 2..16 {
            let dbl = curve.add_c(wp[j - 1], wp[j - 1], &mut fmul);
            let mut pt = curve.add_c(dbl, wp[j - 2], &mut fmul);
            let mut a_j = fp_add(fp_add(wa[j - 1], wa[j - 1], n), wa[j - 2], n);
            let mut b_j = fp_add(fp_add(wb[j - 1], wb[j - 1], n), wb[j - 2], n);
            match rng.next_u64() & 3 {
                1 => {
                    pt = curve.add_c(pt, curve.g, &mut fmul);
                    a_j = fp_add(a_j, 1, n);
                }
                2 => {
                    pt = curve.add_c(pt, q, &mut fmul);
                    b_j = fp_add(b_j, 1, n);
                }
                _ => {}
            }
            wa[j] = a_j;
            wb[j] = b_j;
            wp[j] = pt;
        }

        let step = |pt: PointFp, a: u64, b: u64, fm: &mut u64| -> (PointFp, u64, u64) {
            let (cpt, flipped) = canonical_neg_fp(pt, curve.p);
            let (ca, cb) = if flipped {
                (fp_neg(a, n), fp_neg(b, n))
            } else {
                (a, b)
            };
            let idx = match cpt {
                PointFp::Inf => 0usize,
                PointFp::Affine(x, _) => (x as usize) & 15,
            };
            let nxt = curve.add_c(cpt, wp[idx], fm);
            // Deterministic <-1>-rho 2-cycle avoidance (Wiener-Zuccherato / GLV):
            // If `nxt = cpt + W_idx` flips sign and lands back in partition `idx`,
            // adding `W_idx` to `-nxt` would return `-cpt` (a fruitless 2-cycle!).
            // Deterministically apply point doubling `2 * cpt` instead (pure function of `cpt`).
            if let PointFp::Affine(nx, ny) = nxt {
                if ny > curve.p / 2 && ((nx as usize) & 15) == idx {
                    let dbl = curve.add_c(cpt, cpt, fm);
                    return (dbl, fp_add(ca, ca, n), fp_add(cb, cb, n));
                }
            }
            (nxt, fp_add(ca, wa[idx], n), fp_add(cb, wb[idx], n))
        };

        let u0 = rng.next_range(16) as usize;
        let v0 = rng.next_range(16) as usize;
        let mut ta = fp_add(wa[u0], wa[v0], n);
        let mut tb = fp_add(wb[u0], wb[v0], n);
        let mut tpt = curve.add_c(wp[u0], wp[v0], &mut fmul);

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut ha = ta;
        let mut hb = tb;
        let mut hpt = tpt;
        let (nhpt, nha, nhb) = step(hpt, ha, hb, &mut fmul);
        hpt = nhpt;
        ha = nha;
        hb = nhb;
        steps += 1;

        let max_steps = 40 * ((n as f64).sqrt() as u64 + 16);
        let mut local_steps = 0u64;
        let mut found = None;
        while local_steps < max_steps {
            let (ct, tf) = canonical_neg_fp(tpt, curve.p);
            let (ch, hf) = canonical_neg_fp(hpt, curve.p);
            if ct == ch {
                let (cta, ctb) = if tf { (fp_neg(ta, n), fp_neg(tb, n)) } else { (ta, tb) };
                let (cha, chb) = if hf { (fp_neg(ha, n), fp_neg(hb, n)) } else { (ha, hb) };
                let db = fp_sub(chb, ctb, n);
                if db != 0 {
                    let da = fp_sub(cta, cha, n);
                    if let Some(inv_db) = fp_inv(db, n) {
                        let k_cand = fp_mul(da, inv_db, n);
                        if curve.scalar_mul(k_cand, curve.g) == q {
                            found = Some(k_cand);
                            break;
                        }
                    }
                }
                // Fruitless cycle (same walk or 2-cycle under <-1>): restart.
                break;
            }
            if power == lam {
                tpt = hpt;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let (nhpt, nha, nhb) = step(hpt, ha, hb, &mut fmul);
            hpt = nhpt;
            ha = nha;
            hb = nhb;
            lam += 1;
            steps += 1;
            local_steps += 1;
        }
        if let Some(k_rec) = found {
            return RhoResult {
                k_rec,
                steps,
                fmul,
                restarts,
                verified: curve.scalar_mul(k_rec, curve.g) == q,
            };
        }
        restarts += 1;
    }
}

/// Cubic extension field `F_{p^3} = F_p[t] / (t^3 - alpha)` where `alpha` is a non-cube mod `p`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp3Elem(pub [u64; 3]);

#[derive(Clone, Copy, Debug)]
pub struct Fp3Ctx {
    pub p: u64,
    pub alpha: u64,
}

impl Fp3Ctx {
    /// Find smallest non-cube `alpha in [2, p-1]` for prime `p == 1 (mod 3)`.
    pub fn new(p: u64) -> Self {
        assert!(is_prime(p) && p % 3 == 1, "p must be prime with p == 1 mod 3");
        let exp = (p - 1) / 3;
        let mut alpha = 2u64;
        while alpha < p {
            if fp_pow(alpha, exp, p) != 1 {
                return Self { p, alpha };
            }
            alpha += 1;
        }
        unreachable!("non-cube exists for p == 1 mod 3")
    }

    pub fn zero(&self) -> Fp3Elem {
        Fp3Elem([0, 0, 0])
    }

    pub fn one(&self) -> Fp3Elem {
        Fp3Elem([1, 0, 0])
    }

    pub fn from_fp(&self, c: u64) -> Fp3Elem {
        Fp3Elem([c % self.p, 0, 0])
    }

    pub fn add(&self, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        Fp3Elem([
            fp_add(a.0[0], b.0[0], self.p),
            fp_add(a.0[1], b.0[1], self.p),
            fp_add(a.0[2], b.0[2], self.p),
        ])
    }

    pub fn sub(&self, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        Fp3Elem([
            fp_sub(a.0[0], b.0[0], self.p),
            fp_sub(a.0[1], b.0[1], self.p),
            fp_sub(a.0[2], b.0[2], self.p),
        ])
    }

    pub fn neg(&self, a: Fp3Elem) -> Fp3Elem {
        Fp3Elem([
            fp_neg(a.0[0], self.p),
            fp_neg(a.0[1], self.p),
            fp_neg(a.0[2], self.p),
        ])
    }

    pub fn scale(&self, c: u64, a: Fp3Elem) -> Fp3Elem {
        Fp3Elem([
            fp_mul(c, a.0[0], self.p),
            fp_mul(c, a.0[1], self.p),
            fp_mul(c, a.0[2], self.p),
        ])
    }

    pub fn mul(&self, a: Fp3Elem, b: Fp3Elem) -> Fp3Elem {
        let mut dummy = 0u64;
        self.mul_c(a, b, &mut dummy)
    }

    pub fn mul_c(&self, a: Fp3Elem, b: Fp3Elem, fmul: &mut u64) -> Fp3Elem {
        let p = self.p;
        let al = self.alpha;
        let c0 = fp_add(
            fp_mul_c(a.0[0], b.0[0], p, fmul),
            fp_mul_c(
                al,
                fp_add(
                    fp_mul_c(a.0[1], b.0[2], p, fmul),
                    fp_mul_c(a.0[2], b.0[1], p, fmul),
                    p,
                ),
                p,
                fmul,
            ),
            p,
        );
        let c1 = fp_add(
            fp_add(
                fp_mul_c(a.0[0], b.0[1], p, fmul),
                fp_mul_c(a.0[1], b.0[0], p, fmul),
                p,
            ),
            fp_mul_c(al, fp_mul_c(a.0[2], b.0[2], p, fmul), p, fmul),
            p,
        );
        let c2 = fp_add(
            fp_add(
                fp_mul_c(a.0[0], b.0[2], p, fmul),
                fp_mul_c(a.0[1], b.0[1], p, fmul),
                p,
            ),
            fp_mul_c(a.0[2], b.0[0], p, fmul),
            p,
        );
        Fp3Elem([c0, c1, c2])
    }

    /// Exact inverse in `F_{p^3}` via norm formula `a0^3 + alpha*a1^3 + alpha^2*a2^3 - 3*alpha*a0*a1*a2`.
    pub fn inv_c(&self, a: Fp3Elem, fmul: &mut u64) -> Option<Fp3Elem> {
        let p = self.p;
        let al = self.alpha;
        let (a0, a1, a2) = (a.0[0], a.0[1], a.0[2]);
        let r0 = fp_sub(
            fp_mul_c(a0, a0, p, fmul),
            fp_mul_c(al, fp_mul_c(a1, a2, p, fmul), p, fmul),
            p,
        );
        let r1 = fp_sub(
            fp_mul_c(al, fp_mul_c(a2, a2, p, fmul), p, fmul),
            fp_mul_c(a0, a1, p, fmul),
            p,
        );
        let r2 = fp_sub(
            fp_mul_c(a1, a1, p, fmul),
            fp_mul_c(a0, a2, p, fmul),
            p,
        );
        // Norm = a0*r0 + alpha*(a2*r1 + a1*r2)
        let norm = fp_add(
            fp_mul_c(a0, r0, p, fmul),
            fp_mul_c(
                al,
                fp_add(
                    fp_mul_c(a2, r1, p, fmul),
                    fp_mul_c(a1, r2, p, fmul),
                    p,
                ),
                p,
                fmul,
            ),
            p,
        );
        let inv_n = fp_inv_c(norm, p, fmul)?;
        Some(Fp3Elem([
            fp_mul_c(r0, inv_n, p, fmul),
            fp_mul_c(r1, inv_n, p, fmul),
            fp_mul_c(r2, inv_n, p, fmul),
        ]))
    }

    pub fn pow(&self, mut base: Fp3Elem, mut exp: u128) -> Fp3Elem {
        let mut acc = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    /// Square root in `F_{p^3}` via Tonelli-Shanks over `q = p^3`.
    pub fn sqrt(&self, n: Fp3Elem) -> Option<Fp3Elem> {
        if n == self.zero() {
            return Some(n);
        }
        let q: u128 = (self.p as u128) * (self.p as u128) * (self.p as u128);
        if self.pow(n, (q - 1) / 2) != self.one() {
            return None;
        }
        if q % 4 == 3 {
            return Some(self.pow(n, (q + 1) / 4));
        }
        let mut odd = q - 1;
        let mut s = 0u32;
        while odd.is_multiple_of(2) {
            odd /= 2;
            s += 1;
        }
        // Find a quadratic non-residue z in F_{p^3}
        let mut z = Fp3Elem([2 % self.p, 1 % self.p, 0]);
        let mut ctr = 1u64;
        while self.pow(z, (q - 1) / 2) != self.neg(self.one()) {
            ctr += 1;
            z = Fp3Elem([ctr % self.p, (ctr / self.p + 1) % self.p, 0]);
        }
        let mut m = s;
        let mut c = self.pow(z, odd);
        let mut t = self.pow(n, odd);
        let mut r = self.pow(n, odd.div_ceil(2));
        while t != self.one() {
            let mut i = 1u32;
            let mut tt = self.mul(t, t);
            while tt != self.one() {
                tt = self.mul(tt, tt);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

/// Elliptic curve `E(F_{p^3}): y^2 = x^3 + A*x + B` over `F_{p^3}`.
#[derive(Clone, Copy, Debug)]
pub struct CurveFp3 {
    pub ctx: Fp3Ctx,
    pub a: Fp3Elem,
    pub b: Fp3Elem,
    pub order: u64,
    pub g: PointFp3,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PointFp3 {
    Inf,
    Affine(Fp3Elem, Fp3Elem),
}

impl CurveFp3 {
    pub fn is_on_curve(&self, pt: PointFp3) -> bool {
        match pt {
            PointFp3::Inf => true,
            PointFp3::Affine(x, y) => {
                let lhs = self.ctx.mul(y, y);
                let x3 = self.ctx.mul(self.ctx.mul(x, x), x);
                let ax = self.ctx.mul(self.a, x);
                let rhs = self.ctx.add(self.ctx.add(x3, ax), self.b);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: PointFp3) -> PointFp3 {
        match pt {
            PointFp3::Inf => PointFp3::Inf,
            PointFp3::Affine(x, y) => PointFp3::Affine(x, self.ctx.neg(y)),
        }
    }

    pub fn add(&self, p1: PointFp3, p2: PointFp3) -> PointFp3 {
        let mut dummy = 0u64;
        self.add_c(p1, p2, &mut dummy)
    }

    pub fn add_c(&self, p1: PointFp3, p2: PointFp3, fmul: &mut u64) -> PointFp3 {
        let c = self.ctx;
        match (p1, p2) {
            (PointFp3::Inf, q) | (q, PointFp3::Inf) => q,
            (PointFp3::Affine(x1, y1), PointFp3::Affine(x2, y2)) => {
                if x1 == x2 {
                    if c.add(y1, y2) == c.zero() {
                        return PointFp3::Inf;
                    }
                    let x1_2 = c.mul_c(x1, x1, fmul);
                    let num = c.add(c.scale(3, x1_2), self.a);
                    let den = c.add(y1, y1);
                    let inv = match c.inv_c(den, fmul) {
                        Some(v) => v,
                        None => return PointFp3::Inf,
                    };
                    let lam = c.mul_c(num, inv, fmul);
                    let x3 = c.sub(c.sub(c.mul_c(lam, lam, fmul), x1), x2);
                    let y3 = c.sub(c.mul_c(lam, c.sub(x1, x3), fmul), y1);
                    PointFp3::Affine(x3, y3)
                } else {
                    let num = c.sub(y2, y1);
                    let den = c.sub(x2, x1);
                    let inv = c.inv_c(den, fmul).expect("x1 != x2");
                    let lam = c.mul_c(num, inv, fmul);
                    let x3 = c.sub(c.sub(c.mul_c(lam, lam, fmul), x1), x2);
                    let y3 = c.sub(c.mul_c(lam, c.sub(x1, x3), fmul), y1);
                    PointFp3::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: PointFp3) -> PointFp3 {
        let mut acc = PointFp3::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul_c(&self, mut k: u64, mut base: PointFp3, fmul: &mut u64) -> PointFp3 {
        let mut acc = PointFp3::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_c(acc, base, fmul);
            }
            base = self.add_c(base, base, fmul);
            k >>= 1;
        }
        acc
    }

    /// Find prime-order non-subfield curve `E(F_{p^3})` via Hasse-interval BSGS.
    pub fn sample_prime_order(p: u64, rng: &mut SplitMix64) -> Self {
        let ctx = Fp3Ctx::new(p);
        let q: u64 = p * p * p;
        let sqrt_q = (q as f64).sqrt().ceil() as u64;
        let bound = 2 * sqrt_q + 2;
        let m = ((2 * bound) as f64).sqrt().ceil() as u64 + 1;

        loop {
            // Ensure genuinely defined over F_{p^3} (nonzero t^1 or t^2 coeffs).
            let a = Fp3Elem([
                rng.next_range(p),
                1 + rng.next_range(p - 1),
                rng.next_range(p),
            ]);
            let b = Fp3Elem([
                rng.next_range(p),
                rng.next_range(p),
                1 + rng.next_range(p - 1),
            ]);
            let disc = ctx.add(
                ctx.scale(4, ctx.mul(ctx.mul(a, a), a)),
                ctx.scale(27, ctx.mul(b, b)),
            );
            if disc == ctx.zero() {
                continue;
            }
            let tmp = CurveFp3 {
                ctx,
                a,
                b,
                order: 0,
                g: PointFp3::Inf,
            };
            let mut pt = PointFp3::Inf;
            for _ in 0..80 {
                let x = Fp3Elem([rng.next_range(p), rng.next_range(p), rng.next_range(p)]);
                let rhs = ctx.add(ctx.add(ctx.mul(ctx.mul(x, x), x), ctx.mul(a, x)), b);
                if let Some(y) = ctx.sqrt(rhs) {
                    if y != ctx.zero() {
                        pt = PointFp3::Affine(x, y);
                        break;
                    }
                }
            }
            if pt == PointFp3::Inf {
                continue;
            }
            let mut table: HashMap<PointFp3, u64> = HashMap::with_capacity(m as usize + 1);
            let mut cur = PointFp3::Inf;
            for j in 0..m {
                table.entry(cur).or_insert(j);
                cur = tmp.add(cur, pt);
            }
            let giant = tmp.scalar_mul(m, pt);
            let low = (q + 1).saturating_sub(bound);
            let mut cur_g = tmp.scalar_mul(low, pt);
            let steps = (2 * bound) / m + 2;
            let mut prime_cands = Vec::new();
            for i in 0..=steps {
                let neg_g = tmp.neg(cur_g);
                if let Some(&j) = table.get(&neg_g) {
                    let n = low + i * m + j;
                    if n > 1 && n >= (q + 1).saturating_sub(2 * sqrt_q) && n <= q + 1 + 2 * sqrt_q
                        && is_prime(n)
                    {
                        prime_cands.push(n);
                    }
                }
                cur_g = tmp.add(cur_g, giant);
            }
            if prime_cands.len() != 1 {
                continue;
            }
            let n = prime_cands[0];
            if tmp.scalar_mul(n, pt) != PointFp3::Inf {
                continue;
            }
            // Verify with a second independent point.
            let mut ok2 = false;
            for _ in 0..40 {
                let x2 = Fp3Elem([rng.next_range(p), rng.next_range(p), rng.next_range(p)]);
                let rhs = ctx.add(ctx.add(ctx.mul(ctx.mul(x2, x2), x2), ctx.mul(a, x2)), b);
                if let Some(y2) = ctx.sqrt(rhs) {
                    let q2 = PointFp3::Affine(x2, y2);
                    if q2 != PointFp3::Inf {
                        ok2 = tmp.scalar_mul(n, q2) == PointFp3::Inf;
                        break;
                    }
                }
            }
            if ok2 {
                return CurveFp3 {
                    ctx,
                    a,
                    b,
                    order: n,
                    g: pt,
                };
            }
        }
    }

    /// Factor base `F = { P in E(F_{p^3}) : x(P) in F_p }` (canonicalized up to `+-P`).
    pub fn fp_factor_base(&self) -> Vec<(u64, PointFp3)> {
        let mut out = Vec::new();
        for x0 in 0..self.ctx.p {
            let x = self.ctx.from_fp(x0);
            let rhs = self.ctx.add(
                self.ctx.add(self.ctx.mul(self.ctx.mul(x, x), x), self.ctx.mul(self.a, x)),
                self.b,
            );
            if let Some(y) = self.ctx.sqrt(rhs) {
                // Canonical sign: first nonzero component of y in [1, p/2].
                let pt = Self::canonicalize_point(PointFp3::Affine(x, y), self.ctx.p);
                out.push((x0, pt));
            }
        }
        out
    }

    pub fn canonicalize_point(pt: PointFp3, p: u64) -> PointFp3 {
        match pt {
            PointFp3::Inf => PointFp3::Inf,
            PointFp3::Affine(x, y) => {
                let flip = if y.0[0] != 0 {
                    y.0[0] > p / 2
                } else if y.0[1] != 0 {
                    y.0[1] > p / 2
                } else {
                    y.0[2] > p / 2
                };
                if flip {
                    PointFp3::Affine(
                        x,
                        Fp3Elem([fp_neg(y.0[0], p), fp_neg(y.0[1], p), fp_neg(y.0[2], p)]),
                    )
                } else {
                    pt
                }
            }
        }
    }
}
