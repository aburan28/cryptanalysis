#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Basic Number Theory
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

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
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

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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
        t += m as i128;
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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

pub fn prime_factors_u64(mut n: u64) -> Vec<u64> {
    let mut res = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            res.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        res.push(n);
    }
    res
}

pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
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

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 0.0 };
    let df = (xs.len() as f64 - 2.0).max(1.0);
    let se_slope = if sxx > 0.0 { (sse / df / sxx).sqrt() } else { 0.0 };
    let t95 = 2.1;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - t95 * se_slope,
        ci95_high: slope + t95 * se_slope,
    }
}

// ============================================================================
// 2. Exact F_2[t] Polynomial Arithmetic (Bit-Packed u64)
// ============================================================================

pub fn gf2_deg(a: u64) -> i32 {
    if a == 0 {
        -1
    } else {
        63 - a.leading_zeros() as i32
    }
}

pub fn gf2_mul(a: u64, mut b: u64) -> u64 {
    let mut res = 0u64;
    let mut aa = a;
    while b != 0 {
        if b & 1 == 1 {
            res ^= aa;
        }
        aa <<= 1;
        b >>= 1;
    }
    res
}

pub fn gf2_divrem(mut a: u64, b: u64) -> (u64, u64) {
    debug_assert!(b != 0);
    let db = gf2_deg(b);
    let mut q = 0u64;
    while a != 0 {
        let da = gf2_deg(a);
        if da < db {
            break;
        }
        let shift = (da - db) as u32;
        q ^= 1u64 << shift;
        a ^= b << shift;
    }
    (q, a)
}

pub fn gf2_rem(a: u64, b: u64) -> u64 {
    gf2_divrem(a, b).1
}

pub fn gf2_gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = gf2_rem(a, b);
        a = b;
        b = r;
    }
    a
}

pub fn gf2_mul_mod(a: u64, b: u64, m: u64) -> u64 {
    gf2_rem(gf2_mul(a, b), m)
}

pub fn gf2_pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base = gf2_rem(base, m);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = gf2_mul_mod(acc, base, m);
        }
        base = gf2_mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn gf2_is_irreducible(f: u64) -> bool {
    let d = gf2_deg(f);
    if d <= 0 {
        return false;
    }
    if d == 1 {
        return true;
    }
    // Check t^(2^d) == t mod f
    let mut h = 2u64; // t
    for _ in 0..d {
        h = gf2_mul_mod(h, h, f);
    }
    if h != 2 {
        return false;
    }
    let primes = prime_factors_u64(d as u64);
    for p in primes {
        let e = (d as u64) / p;
        let mut hp = 2u64;
        for _ in 0..e {
            hp = gf2_mul_mod(hp, hp, f);
        }
        if gf2_gcd(hp ^ 2, f) != 1 {
            return false;
        }
    }
    true
}

pub fn gf2_is_primitive(f: u64, n: u32) -> bool {
    if gf2_deg(f) != n as i32 || !gf2_is_irreducible(f) {
        return false;
    }
    let order = (1u64 << n) - 1;
    let primes = prime_factors_u64(order);
    for q in primes {
        if gf2_pow_mod(2, order / q, f) == 1 {
            return false;
        }
    }
    true
}

pub fn gf2_find_low_weight_primitive(n: u32) -> u64 {
    let top = 1u64 << n;
    // Try trinomials t^n + t^k + 1 with smallest k first
    for k in 1..n {
        let f = top | (1u64 << k) | 1;
        if gf2_is_primitive(f, n) {
            return f;
        }
    }
    // Try pentanomials t^n + t^a + t^b + t^c + 1 with smallest max tail degree a
    for a in 3..n {
        for b in 2..a {
            for c in 1..b {
                let f = top | (1u64 << a) | (1u64 << b) | (1u64 << c) | 1;
                if gf2_is_primitive(f, n) {
                    return f;
                }
            }
        }
    }
    panic!("no low-weight primitive polynomial found for degree {n}");
}

pub fn gf2_enumerate_irreducibles(max_deg: u32) -> Vec<u64> {
    let mut out = Vec::new();
    for d in 1..=max_deg {
        let start = 1u64 << d;
        let end = 1u64 << (d + 1);
        for f in start..end {
            if d > 1 && (f & 1) == 0 {
                continue;
            }
            if gf2_is_irreducible(f) {
                out.push(f);
            }
        }
    }
    out
}

pub fn gf2_smooth_factor(mut poly: u64, fb: &[u64]) -> Option<Vec<u32>> {
    if poly == 0 {
        return None;
    }
    let mut exps = vec![0u32; fb.len()];
    for (idx, &irred) in fb.iter().enumerate() {
        if poly == 1 {
            break;
        }
        loop {
            let (q, r) = gf2_divrem(poly, irred);
            if r == 0 {
                exps[idx] += 1;
                poly = q;
            } else {
                break;
            }
        }
    }
    if poly == 1 {
        Some(exps)
    } else {
        None
    }
}

/// Rational reconstruction in F_2[t]: find (u, r) with u*y == r (mod f)
/// and deg(r) <= n/2, deg(u) <= (n+1)/2.
pub fn gf2_rational_recon(y: u64, f: u64, n: u32) -> (u64, u64) {
    let target_deg = (n / 2) as i32;
    let mut r0 = f;
    let mut r1 = y;
    let mut u0 = 0u64;
    let mut u1 = 1u64;
    while r1 != 0 && gf2_deg(r1) > target_deg {
        let (q, r2) = gf2_divrem(r0, r1);
        let u2 = u0 ^ gf2_mul(q, u1);
        r0 = r1;
        r1 = r2;
        u0 = u1;
        u1 = u2;
    }
    (u1, r1)
}

// ============================================================================
// 3. Exact Linear Algebra over F_r (Incremental Echelon Solver)
// ============================================================================

#[derive(Clone, Debug)]
pub struct FpEchelon {
    pub r: u64,
    pub cols: usize,
    pub rows: Vec<Option<Vec<u64>>>, // rows[piv] has length cols + 1 (augmented)
    pub rank: usize,
    pub row_ops: u64,
}

impl FpEchelon {
    pub fn new(r: u64, cols: usize) -> Self {
        Self {
            r,
            cols,
            rows: vec![None; cols],
            rank: 0,
            row_ops: 0,
        }
    }

    pub fn add_equation(&mut self, mut eq: Vec<u64>) -> bool {
        debug_assert_eq!(eq.len(), self.cols + 1);
        for v in &mut eq {
            *v %= self.r;
        }
        for c in 0..self.cols {
            let coeff = eq[c];
            if coeff == 0 {
                continue;
            }
            if let Some(ref prow) = self.rows[c] {
                for (j, pv) in prow.iter().enumerate().skip(c) {
                    if *pv != 0 {
                        eq[j] = mod_sub(eq[j], mod_mul(coeff, *pv, self.r), self.r);
                        self.row_ops += 1;
                    }
                }
            } else {
                let inv = mod_inv(coeff, self.r).expect("r is prime");
                for v in eq.iter_mut().skip(c) {
                    if *v != 0 {
                        *v = mod_mul(*v, inv, self.r);
                        self.row_ops += 1;
                    }
                }
                self.rows[c] = Some(eq);
                self.rank += 1;
                return true;
            }
        }
        false
    }

    pub fn solve(&self) -> Option<Vec<u64>> {
        if self.rank < self.cols {
            return None;
        }
        let mut x = vec![0u64; self.cols];
        for c in (0..self.cols).rev() {
            let row = self.rows[c].as_ref()?;
            let mut rhs = row[self.cols];
            for j in (c + 1)..self.cols {
                if row[j] != 0 {
                    rhs = mod_sub(rhs, mod_mul(row[j], x[j], self.r), self.r);
                }
            }
            x[c] = rhs % self.r;
        }
        Some(x)
    }
}

// ============================================================================
// 4. Panel 1: Live F_{2^n}^* Coppersmith/FFS vs Matched W=16 Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1FieldResult {
    pub n: u32,
    pub modulus_hex: String,
    pub tail_deg: i32,
    pub subgroup_r: u64,
    pub smooth_bound_d: u32,
    pub fb_size: usize,
    pub ffs_rel_trials: u64,
    pub ffs_descent_trials: u64,
    pub ffs_la_ops: u64,
    pub ffs_total_trials: u64,
    pub ffs_verified: bool,
    pub ffs_k_true: u64,
    pub ffs_k_rec: u64,
    pub rho_targets_verified: usize,
    pub rho_targets_total: usize,
    pub rho_mean_ops: f64,
    pub speedup_rho_over_ffs: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Summary {
    pub fields: Vec<Panel1FieldResult>,
    pub ffs_verified: usize,
    pub ffs_total: usize,
    pub rho_verified: usize,
    pub rho_total: usize,
    pub ffs_trials_ols: OlsFit,
    pub ffs_charged_ols: OlsFit,
    pub rho_ops_ols: OlsFit,
    pub speedup_at_22b: f64,
}

fn solve_f2n_pollard_rho_w16(
    f: u64,
    n: u32,
    target: u64,
    rng: &mut SplitMix64,
) -> (u64, u64, bool) {
    let order = (1u64 << n) - 1;
    let g = 2u64; // t is primitive
    let mut total_ops = 0u64;
    for _attempt in 0..16 {
        let mut step_p = [0u64; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        for i in 0..16 {
            let a = rng.next_range(order);
            let b = rng.next_range(order);
            step_a[i] = a;
            step_b[i] = b;
            step_p[i] = gf2_mul_mod(gf2_pow_mod(g, a, f), gf2_pow_mod(target, b, f), f);
        }
        let step_fn = |x: u64, a: u64, b: u64| -> (u64, u64, u64) {
            let idx = (x & 15) as usize;
            let nx = gf2_mul_mod(x, step_p[idx], f);
            let na = mod_add(a, step_a[idx], order);
            let nb = mod_add(b, step_b[idx], order);
            (nx, na, nb)
        };
        let a0 = rng.next_range(order);
        let b0 = rng.next_range(order);
        let x0 = gf2_mul_mod(gf2_pow_mod(g, a0, f), gf2_pow_mod(target, b0, f), f);
        let (mut tx, mut ta, mut tb) = (x0, a0, b0);
        let (mut hx, mut ha, mut hb) = (x0, a0, b0);
        // Brent's cycle-finding with W=16 walk
        let mut power = 1u64;
        let mut lam = 0u64;
        loop {
            let next = step_fn(hx, ha, hb);
            hx = next.0;
            ha = next.1;
            hb = next.2;
            total_ops += 1;
            lam += 1;
            if hx == tx {
                break;
            }
            if lam == power {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
        }
        let db = mod_sub(hb, tb, order);
        let da = mod_sub(ta, ha, order);
        let d = gcd_u64(db, order);
        if d > 0 && d <= 256 && da.is_multiple_of(d) {
            let m_red = order / d;
            if let Some(inv) = mod_inv(db / d, m_red) {
                let k0 = mod_mul(da / d, inv, m_red);
                for j in 0..d {
                    let cand = k0 + j * m_red;
                    if gf2_pow_mod(g, cand, f) == target {
                        return (cand, total_ops, true);
                    }
                }
            }
        }
    }
    (0, total_ops, false)
}

pub fn run_panel1(seed_targets: u64, seed_sieve: u64, seed_rho: u64) -> Panel1Summary {
    let degrees: [u32; 12] = [11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22];
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_s = SplitMix64::new(seed_sieve);
    let mut rng_r = SplitMix64::new(seed_rho);

    let mut fields = Vec::new();
    let mut ffs_verified = 0usize;
    let mut rho_verified = 0usize;
    let mut rho_total = 0usize;

    for &n in &degrees {
        let f = gf2_find_low_weight_primitive(n);
        let h_tail = f ^ (1u64 << n);
        let tail_deg = gf2_deg(h_tail);
        let order = (1u64 << n) - 1;
        let pf = prime_factors_u64(order);
        let r = *pf.last().expect("order > 1");
        let cofactor = order / r;
        let g_r = gf2_pow_mod(2, cofactor, f);

        let d = if n <= 14 {
            4
        } else if n <= 18 {
            5
        } else {
            6
        };
        let fb = gf2_enumerate_irreducibles(d);
        let fb_len = fb.len();
        debug_assert_eq!(fb[0], 2); // t is index 0

        // Incremental Gaussian elimination mod r
        let mut ech = FpEchelon::new(r, fb_len);
        // Equation 0: log_t(t) = 1 mod r
        let mut norm_eq = vec![0u64; fb_len + 1];
        norm_eq[0] = 1;
        norm_eq[fb_len] = 1;
        ech.add_equation(norm_eq);

        let mut rel_trials = 0u64;
        // Defining equation: t^n == h_tail (mod f)
        if let Some(exps) = gf2_smooth_factor(h_tail, &fb) {
            let mut eq = vec![0u64; fb_len + 1];
            for (i, &e) in exps.iter().enumerate() {
                eq[i] = mod_sub(eq[i], e as u64 % r, r);
            }
            eq[0] = mod_add(eq[0], n as u64 % r, r);
            ech.add_equation(eq);
        }

        // Coppersmith degree-halving FFS: (a * t^m + b)^2 == a^2 * h_shift + b^2 (mod f)
        let m = n.div_ceil(2);
        let h_shift = if n % 2 == 0 { h_tail } else { h_tail << 1 };
        let b_max_deg = (m.saturating_sub(1)).min(n / 3 + 2);
        let b_limit = 1u64 << (b_max_deg + 1);
        let a_limit = 1u64 << 4; // deg(a) <= 3

        'sieve: for a in 1u64..a_limit {
            let a_sq = gf2_mul(a, a);
            let a_shift = a << m;
            let a_sq_h = gf2_mul(a_sq, h_shift);
            for b in 1u64..b_limit {
                if ech.rank == fb_len {
                    break 'sieve;
                }
                if gf2_gcd(a, b) != 1 {
                    continue;
                }
                let w1 = a_shift ^ b;
                if gf2_deg(w1) >= n as i32 {
                    continue;
                }
                let w2 = gf2_rem(a_sq_h ^ gf2_mul(b, b), f);
                if w2 == 0 {
                    continue;
                }
                rel_trials += 1;
                if let Some(e1) = gf2_smooth_factor(w1, &fb) {
                    if let Some(e2) = gf2_smooth_factor(w2, &fb) {
                        let mut eq = vec![0u64; fb_len + 1];
                        for i in 0..fb_len {
                            let lhs = mod_mul(2, e1[i] as u64 % r, r);
                            let rhs = e2[i] as u64 % r;
                            eq[i] = mod_sub(lhs, rhs, r);
                        }
                        ech.add_equation(eq);
                    }
                }
            }
        }

        // Fallback random rational-recon relations if small prime r caused rank deficiency
        while ech.rank < fb_len {
            let s = 1 + rng_s.next_range(order - 1);
            let y = gf2_pow_mod(2, s, f);
            let (u, rem) = gf2_rational_recon(y, f, n);
            rel_trials += 1;
            if u != 0 && rem != 0 {
                if let Some(eu) = gf2_smooth_factor(u, &fb) {
                    if let Some(er) = gf2_smooth_factor(rem, &fb) {
                        let mut eq = vec![0u64; fb_len + 1];
                        for i in 0..fb_len {
                            eq[i] = mod_sub(er[i] as u64 % r, eu[i] as u64 % r, r);
                        }
                        eq[fb_len] = s % r;
                        ech.add_equation(eq);
                    }
                }
            }
        }

        let fb_logs = ech.solve().expect("full rank mod r");
        // Verify every factor-base log mod r
        for (i, &irred) in fb.iter().enumerate() {
            let lhs = gf2_pow_mod(irred, cofactor, f);
            let rhs = gf2_pow_mod(g_r, fb_logs[i], f);
            assert_eq!(lhs, rhs, "FB log mismatch at n={n}, idx={i}");
        }

        // Prime-subgroup target DLP + rational-reconstruction degree-halving descent
        let k_true = 1 + rng_t.next_range(r - 1);
        let h_target = gf2_pow_mod(g_r, k_true, f);
        let c_inv = mod_inv(cofactor % r, r).expect("gcd(cofactor, r) == 1");
        let mut descent_trials = 0u64;
        let mut k_rec = 0u64;
        let mut ok = false;
        for _ in 0..50_000 {
            let s = 1 + rng_s.next_range(order - 1);
            let y = gf2_mul_mod(h_target, gf2_pow_mod(2, s, f), f);
            let (u, rem) = gf2_rational_recon(y, f, n);
            descent_trials += 1;
            if u != 0 && rem != 0 {
                if let Some(eu) = gf2_smooth_factor(u, &fb) {
                    if let Some(er) = gf2_smooth_factor(rem, &fb) {
                        let mut log_y = 0u64;
                        for i in 0..fb_len {
                            let diff = mod_sub(er[i] as u64 % r, eu[i] as u64 % r, r);
                            log_y = mod_add(log_y, mod_mul(diff, fb_logs[i], r), r);
                        }
                        let ck = mod_sub(log_y, s % r, r);
                        k_rec = mod_mul(ck, c_inv, r);
                        if gf2_pow_mod(g_r, k_rec, f) == h_target {
                            ok = true;
                            break;
                        }
                    }
                }
            }
        }
        if ok {
            ffs_verified += 1;
        }

        // Matched W=16 Pollard rho in F_{2^n}^* (4 targets per field)
        let mut field_rho_ok = 0usize;
        let mut rho_ops_sum = 0u64;
        let rho_trials = 4usize;
        for _ in 0..rho_trials {
            let kt = 1 + rng_t.next_range(order - 1);
            let targ = gf2_pow_mod(2, kt, f);
            let (kr, ops, verified) = solve_f2n_pollard_rho_w16(f, n, targ, &mut rng_r);
            rho_total += 1;
            if verified && kr == kt {
                field_rho_ok += 1;
                rho_verified += 1;
            }
            rho_ops_sum += ops;
        }
        let rho_mean_ops = rho_ops_sum as f64 / rho_trials as f64;
        let ffs_total_trials = rel_trials + descent_trials;
        let speedup = rho_mean_ops / (ffs_total_trials.max(1) as f64);

        fields.push(Panel1FieldResult {
            n,
            modulus_hex: format!("0x{f:x}"),
            tail_deg,
            subgroup_r: r,
            smooth_bound_d: d,
            fb_size: fb_len,
            ffs_rel_trials: rel_trials,
            ffs_descent_trials: descent_trials,
            ffs_la_ops: ech.row_ops,
            ffs_total_trials,
            ffs_verified: ok,
            ffs_k_true: k_true,
            ffs_k_rec: k_rec,
            rho_targets_verified: field_rho_ok,
            rho_targets_total: rho_trials,
            rho_mean_ops,
            speedup_rho_over_ffs: speedup,
        });
    }

    let xs: Vec<f64> = fields.iter().map(|r| r.n as f64).collect();
    let ys_trials: Vec<f64> = fields
        .iter()
        .map(|r| (r.ffs_total_trials.max(1) as f64).log2())
        .collect();
    let ys_charged: Vec<f64> = fields
        .iter()
        .map(|r| ((r.ffs_total_trials + r.ffs_la_ops).max(1) as f64).log2())
        .collect();
    let ys_rho: Vec<f64> = fields
        .iter()
        .map(|r| r.rho_mean_ops.max(1.0).log2())
        .collect();

    let speedup_at_22b = fields.last().map(|r| r.speedup_rho_over_ffs).unwrap_or(0.0);

    Panel1Summary {
        ffs_trials_ols: ols_fit(&xs, &ys_trials),
        ffs_charged_ols: ols_fit(&xs, &ys_charged),
        rho_ops_ols: ols_fit(&xs, &ys_rho),
        ffs_total: fields.len(),
        ffs_verified,
        rho_verified,
        rho_total,
        speedup_at_22b,
        fields,
    }
}

// ============================================================================
// 5. Exact F_q[t] Polynomial Arithmetic (General Prime q)
// ============================================================================

pub fn fq_norm(mut p: Vec<u64>, q: u64) -> Vec<u64> {
    for c in &mut p {
        *c %= q;
    }
    while p.last() == Some(&0) {
        p.pop();
    }
    p
}

pub fn fq_deg(p: &[u64]) -> i32 {
    p.len() as i32 - 1
}

pub fn fq_add(a: &[u64], b: &[u64], q: u64) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for i in 0..len {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = (av + bv) % q;
    }
    fq_norm(out, q)
}

pub fn fq_sub(a: &[u64], b: &[u64], q: u64) -> Vec<u64> {
    let len = a.len().max(b.len());
    let mut out = vec![0u64; len];
    for i in 0..len {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out[i] = mod_sub(av, bv, q);
    }
    fq_norm(out, q)
}

pub fn fq_mul(a: &[u64], b: &[u64], q: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            if bv != 0 {
                out[i + j] = (out[i + j] + av * bv) % q;
            }
        }
    }
    fq_norm(out, q)
}

pub fn fq_divrem(a: &[u64], b: &[u64], q: u64) -> (Vec<u64>, Vec<u64>) {
    debug_assert!(!b.is_empty());
    let mut rem = fq_norm(a.to_vec(), q);
    let b = fq_norm(b.to_vec(), q);
    let db = b.len() - 1;
    let inv_lead = mod_inv(b[db], q).expect("q is prime");
    if rem.len() <= db {
        return (Vec::new(), rem);
    }
    let mut quot = vec![0u64; rem.len() - db];
    while rem.len() > db {
        let shift = rem.len() - 1 - db;
        let factor = mod_mul(*rem.last().unwrap(), inv_lead, q);
        quot[shift] = factor;
        for (i, &bi) in b.iter().enumerate() {
            rem[shift + i] = mod_sub(rem[shift + i], mod_mul(factor, bi, q), q);
        }
        while rem.last() == Some(&0) {
            rem.pop();
        }
    }
    (fq_norm(quot, q), rem)
}

pub fn fq_rem(a: &[u64], b: &[u64], q: u64) -> Vec<u64> {
    fq_divrem(a, b, q).1
}

pub fn fq_monic(mut a: Vec<u64>, q: u64) -> Vec<u64> {
    a = fq_norm(a, q);
    if let Some(&lead) = a.last() {
        let inv = mod_inv(lead, q).expect("q is prime");
        for c in &mut a {
            *c = mod_mul(*c, inv, q);
        }
    }
    a
}

pub fn fq_gcd(a: &[u64], b: &[u64], q: u64) -> Vec<u64> {
    let mut x = fq_norm(a.to_vec(), q);
    let mut y = fq_norm(b.to_vec(), q);
    while !y.is_empty() {
        let r = fq_rem(&x, &y, q);
        x = y;
        y = r;
    }
    fq_monic(x, q)
}

pub fn fq_pow(base: &[u64], mut exp: u64, q: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = fq_norm(base.to_vec(), q);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fq_mul(&acc, &b, q);
        }
        b = fq_mul(&b, &b, q);
        exp >>= 1;
    }
    acc
}

pub fn fq_mul_mod(a: &[u64], b: &[u64], m: &[u64], q: u64) -> Vec<u64> {
    fq_rem(&fq_mul(a, b, q), m, q)
}

pub fn fq_pow_mod(base: &[u64], mut exp: u64, m: &[u64], q: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    let mut b = fq_rem(base, m, q);
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fq_mul_mod(&acc, &b, m, q);
        }
        b = fq_mul_mod(&b, &b, m, q);
        exp >>= 1;
    }
    acc
}

pub fn fq_is_irreducible(f: &[u64], q: u64) -> bool {
    let f = fq_norm(f.to_vec(), q);
    let d = fq_deg(&f);
    if d <= 0 {
        return false;
    }
    if d == 1 {
        return true;
    }
    let t = vec![0u64, 1u64];
    let mut h = t.clone();
    for _ in 0..d {
        h = fq_pow_mod(&h, q, &f, q);
    }
    if h != t {
        return false;
    }
    for p in prime_factors_u64(d as u64) {
        let e = (d as u64) / p;
        let mut hp = t.clone();
        for _ in 0..e {
            hp = fq_pow_mod(&hp, q, &f, q);
        }
        let g = fq_gcd(&fq_sub(&hp, &t, q), &f, q);
        if g.len() > 1 {
            return false;
        }
    }
    true
}

pub fn fq_find_irreducible(q: u64, n: u32) -> Vec<u64> {
    let n_u = n as usize;
    // Try sparse polynomials t^n + c*t + d, then t^n + a*t^2 + b*t + c, then full search
    for d in 1..q {
        for c in 0..q {
            let mut f = vec![0u64; n_u + 1];
            f[n_u] = 1;
            f[1] = c;
            f[0] = d;
            if fq_is_irreducible(&f, q) {
                return f;
            }
        }
    }
    for d in 1..q {
        for c in 0..q {
            for b in 1..q {
                let mut f = vec![0u64; n_u + 1];
                f[n_u] = 1;
                f[2] = b;
                f[1] = c;
                f[0] = d;
                if fq_is_irreducible(&f, q) {
                    return f;
                }
            }
        }
    }
    let mut rng = SplitMix64::new(q * 1000 + n as u64);
    loop {
        let mut f = vec![0u64; n_u + 1];
        f[n_u] = 1;
        f[0] = 1 + rng.next_range(q - 1);
        for coeff in f.iter_mut().take(n_u).skip(1) {
            *coeff = rng.next_range(q);
        }
        if fq_is_irreducible(&f, q) {
            return f;
        }
    }
}

/// Rational reconstruction in F_q[t]: find (h0, h1) with h1 * y == h0 (mod m)
/// and deg(h0) <= deg(m)/2.
pub fn fq_rational_recon(y: &[u64], m: &[u64], q: u64) -> (Vec<u64>, Vec<u64>) {
    let target = (m.len() - 1) / 2;
    let mut r0 = m.to_vec();
    let mut r1 = fq_rem(y, m, q);
    let mut u0: Vec<u64> = Vec::new();
    let mut u1 = vec![1u64];
    while !r1.is_empty() && (r1.len() - 1) > target {
        let (quot, r2) = fq_divrem(&r0, &r1, q);
        let u2 = fq_sub(&u0, &fq_mul(&quot, &u1, q), q);
        r0 = r1;
        r1 = r2;
        u0 = u1;
        u1 = u2;
    }
    (r1, u1)
}

/// Factor polynomial completely into linear factors (t - c) over F_q.
/// Returns Some((leading_coeff, counts[0..q])) where counts[c] is multiplicity of (t - c).
pub fn fq_split_linear(p: &[u64], q: u64) -> Option<(u64, Vec<u32>)> {
    let mut cur = fq_norm(p.to_vec(), q);
    if cur.is_empty() {
        return None;
    }
    let lead = *cur.last().unwrap();
    cur = fq_monic(cur, q);
    let mut counts = vec![0u32; q as usize];
    for c in 0..q {
        let lin = vec![mod_sub(0, c, q), 1]; // t - c
        loop {
            if cur.len() <= 1 {
                break;
            }
            let (quot, rem) = fq_divrem(&cur, &lin, q);
            if rem.is_empty() {
                counts[c as usize] += 1;
                cur = quot;
            } else {
                break;
            }
        }
    }
    if cur.len() == 1 && cur[0] == 1 {
        Some((lead, counts))
    } else {
        None
    }
}

pub fn fq_deriv(p: &[u64], q: u64) -> Vec<u64> {
    if p.len() <= 1 {
        return Vec::new();
    }
    let mut out = vec![0u64; p.len() - 1];
    for i in 1..p.len() {
        out[i - 1] = ((i as u64) * p[i]) % q;
    }
    fq_norm(out, q)
}

/// Exact Distinct-Degree Factorization (DDF) over F_q[t] to compute:
/// (is_irreducible, max_irred_factor_deg, is_d_smooth)
pub fn fq_poly_factor_profile(p: &[u64], q: u64, smooth_d: u32) -> (bool, u32, bool) {
    let f0 = fq_monic(p.to_vec(), q);
    let deg0 = fq_deg(&f0);
    if deg0 <= 0 {
        return (false, 0, true);
    }
    if deg0 == 1 {
        return (true, 1, 1 <= smooth_d);
    }

    // Stack for squarefree + p-th root recursion
    let mut work: Vec<Vec<u64>> = vec![f0];
    let mut max_irred_deg = 0u32;
    let mut total_irred_count = 0u32;

    while let Some(mut f) = work.pop() {
        f = fq_monic(f, q);
        if f.len() <= 1 {
            continue;
        }
        let df = fq_deriv(&f, q);
        if df.is_empty() {
            // Pure q-th power: extract q-th root
            let step = q as usize;
            let new_deg = (f.len() - 1) / step;
            let mut root = vec![0u64; new_deg + 1];
            for i in 0..=new_deg {
                root[i] = f[i * step];
            }
            total_irred_count += 1; // multiplicity > 1, definitely not irreducible
            work.push(root);
            continue;
        }
        let g = fq_gcd(&f, &df, q);
        let sqfree = if g.len() > 1 {
            total_irred_count += 1;
            work.push(g.clone());
            fq_divrem(&f, &g, q).0
        } else {
            f
        };
        // Distinct-degree factorization of squarefree polynomial
        let mut rem = fq_monic(sqfree, q);
        let t = vec![0u64, 1u64];
        let mut h = t.clone();
        let mut d = 1u32;
        while rem.len() > 1 {
            let deg_rem = (rem.len() - 1) as u32;
            if deg_rem < 2 * d {
                max_irred_deg = max_irred_deg.max(deg_rem);
                total_irred_count += 1;
                break;
            }
            h = fq_pow_mod(&h, q, &rem, q);
            let gd = fq_gcd(&fq_sub(&h, &t, q), &rem, q);
            if gd.len() > 1 {
                let gd_deg = (gd.len() - 1) as u32;
                max_irred_deg = max_irred_deg.max(d);
                total_irred_count += gd_deg / d;
                rem = fq_divrem(&rem, &gd, q).0;
                h = fq_rem(&h, &rem, q);
            }
            d += 1;
        }
    }

    let is_irred = total_irred_count == 1 && max_irred_deg == deg0 as u32;
    let is_smooth = max_irred_deg <= smooth_d;
    (is_irred, max_irred_deg, is_smooth)
}

/// Enumerate all monic irreducibles of degree <= max_d over F_q[t]
pub fn fq_enumerate_irreducibles(q: u64, max_d: u32) -> Vec<Vec<u64>> {
    let mut out = Vec::new();
    for d in 1..=max_d {
        let total = q.pow(d);
        for code in 0..total {
            let mut x = code;
            let mut p = vec![0u64; d as usize + 1];
            p[d as usize] = 1;
            for coeff in p.iter_mut().take(d as usize) {
                *coeff = x % q;
                x /= q;
            }
            if d > 1 && p[0] == 0 {
                continue;
            }
            if fq_is_irreducible(&p, q) {
                out.push(p);
            }
        }
    }
    out
}

pub fn fq_smooth_factor_list(p: &[u64], q: u64, fb: &[Vec<u64>]) -> Option<(u64, Vec<u32>)> {
    let mut cur = fq_norm(p.to_vec(), q);
    if cur.is_empty() {
        return None;
    }
    let lead = *cur.last().unwrap();
    cur = fq_monic(cur, q);
    let mut exps = vec![0u32; fb.len()];
    for (idx, irred) in fb.iter().enumerate() {
        if cur.len() <= 1 {
            break;
        }
        loop {
            let (quot, rem) = fq_divrem(&cur, irred, q);
            if rem.is_empty() {
                exps[idx] += 1;
                cur = quot;
            } else {
                break;
            }
        }
    }
    if cur.len() == 1 && cur[0] == 1 {
        Some((lead, exps))
    } else {
        None
    }
}

// ============================================================================
// 6. Panel 2: Live Joux / BGJT Frobenius Linear-Splitting Positive Control B
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2FieldResult {
    pub q: u64,
    pub n: u32,
    pub subgroup_r: u64,
    pub splitting_tested: usize,
    pub splitting_verified: usize,
    pub splitting_smoothness_yield: f64,
    pub splitting_trial_divisions: u64,
    pub frob_repr_identity_verified: bool,
    pub h0_deg: i32,
    pub h1_deg: i32,
    pub linear_relations_collected: usize,
    pub linear_matrix_rank: usize,
    pub expected_full_rank: usize,
    pub linear_logs_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2Summary {
    pub fields: Vec<Panel2FieldResult>,
    pub total_fields: usize,
    pub fields_fully_verified: usize,
    pub total_splitting_tested: usize,
    pub total_splitting_verified: usize,
    pub total_splitting_trial_divisions: u64,
    pub total_full_rank_matrices: usize,
}

pub fn run_panel2(seed_polys: u64, seed_rels: u64) -> Panel2Summary {
    let qs: [u64; 4] = [3, 5, 7, 11];
    let ns: [u32; 4] = [3, 4, 5, 6];
    let polys_per_field = 80usize;

    let mut rng_p = SplitMix64::new(seed_polys);
    let mut rng_r = SplitMix64::new(seed_rels);

    let mut fields = Vec::new();
    let mut fields_fully_verified = 0usize;
    let mut total_splitting_tested = 0usize;
    let mut total_splitting_verified = 0usize;
    let mut total_full_rank_matrices = 0usize;

    for &q in &qs {
        for &n in &ns {
            let irred = fq_find_irreducible(q, n);
            let qn_minus_1 = q.pow(n) - 1;
            let quot_order = qn_minus_1 / (q - 1);
            let mut r = 0u64;
            for pf in prime_factors_u64(quot_order) {
                if (q - 1) % pf != 0 {
                    r = pf;
                }
            }
            assert!(r > 0, "no prime r dividing (q^n-1)/(q-1) coprime to q-1");

            // 2A: Verify exact Joux-BGJT Frobenius Splitting Identity:
            // A(t)^q - A(t) == prod_{c in F_q} (A(t) - c) in F_q[t]
            let mut split_ok = 0usize;
            for idx in 0..polys_per_field {
                let deg_a = (idx % 3) + 1;
                let mut a_poly = vec![0u64; deg_a + 1];
                for c in a_poly.iter_mut().take(deg_a) {
                    *c = rng_p.next_range(q);
                }
                a_poly[deg_a] = 1 + rng_p.next_range(q - 1);

                let lhs = fq_sub(&fq_pow(&a_poly, q, q), &a_poly, q);
                let mut rhs = vec![1u64];
                for c in 0..q {
                    let factor = fq_sub(&a_poly, &[c], q);
                    rhs = fq_mul(&rhs, &factor, q);
                }
                if lhs == rhs && fq_deg(&lhs) == (q as i32) * (deg_a as i32) {
                    split_ok += 1;
                }
            }
            total_splitting_tested += polys_per_field;
            total_splitting_verified += split_ok;

            // 2B: Exact Frobenius-representation h1(t) * t^q == h0(t) (mod I(t))
            // and h1(t) * prod_{c in F_q}(t - c) == h0(t) - t*h1(t) (mod I(t))
            let t = vec![0u64, 1u64];
            let tq_mod = fq_pow_mod(&t, q, &irred, q);
            let (h0, h1) = fq_rational_recon(&tq_mod, &irred, q);
            let mut prod_lin = vec![1u64];
            for c in 0..q {
                prod_lin = fq_mul_mod(&prod_lin, &[mod_sub(0, c, q), 1], &irred, q);
            }
            let lhs_frob = fq_mul_mod(&h1, &prod_lin, &irred, q);
            let rhs_frob = fq_rem(&fq_sub(&h0, &fq_mul(&t, &h1, q), q), &irred, q);
            let frob_repr_ok = !h1.is_empty() && lhs_frob == rhs_frob;

            // Collect linear-factor relations over F_r for the q linear factors {t - c : c in 0..q}
            // Pick a reference linear factor c0 with (t - c0)^((q^n - 1)/r) != 1 mod I(t)
            let exp_check = qn_minus_1 / r;
            let mut c0 = 0usize;
            for c in 0..(q as usize) {
                let lin = vec![mod_sub(0, c as u64, q), 1];
                if fq_pow_mod(&lin, exp_check, &irred, q) != vec![1u64] {
                    c0 = c;
                    break;
                }
            }

            let mut ech = FpEchelon::new(r, q as usize);
            let mut norm_row = vec![0u64; q as usize + 1];
            norm_row[c0] = 1;
            norm_row[q as usize] = 1;
            ech.add_equation(norm_row);

            let mut linear_rels = 0usize;

            // Add the exact Frobenius splitting relation if h1 and (h0 - t*h1) split linearly
            if let (Some((_, c_h1)), Some((_, c_rhs))) =
                (fq_split_linear(&h1, q), fq_split_linear(&rhs_frob, q))
            {
                let mut eq = vec![0u64; q as usize + 1];
                for c in 0..(q as usize) {
                    let lhs_e = (1u64 + c_h1[c] as u64) % r;
                    let rhs_e = (c_rhs[c] as u64) % r;
                    eq[c] = mod_sub(lhs_e, rhs_e, r);
                }
                linear_rels += 1;
                ech.add_equation(eq);
            }

            // Pinpointing Frobenius-power relations:
            // (t - c1)^(q^j) * (t - c2) == R(t) (mod I(t))
            let mut lin_frob: Vec<Vec<Vec<u64>>> = Vec::new();
            for j in 0..n {
                let mut pows = Vec::new();
                let exp_j = q.pow(j);
                for c in 0..q {
                    let lin = vec![mod_sub(0, c, q), 1];
                    pows.push(fq_pow_mod(&lin, exp_j, &irred, q));
                }
                lin_frob.push(pows);
            }

            // Scan 2-factor Frobenius pinpointing relations
            'scan2: for j in 1..(n as usize) {
                let qj = q.pow(j as u32) % r;
                for a in 0..(q as usize) {
                    for b in 0..(q as usize) {
                        if ech.rank == q as usize {
                            break 'scan2;
                        }
                        let prod = fq_mul_mod(&lin_frob[j][a], &lin_frob[0][b], &irred, q);
                        if let Some((_, counts)) = fq_split_linear(&prod, q) {
                            let mut eq = vec![0u64; q as usize + 1];
                            eq[a] = mod_add(eq[a], qj, r);
                            eq[b] = mod_add(eq[b], 1, r);
                            for c in 0..(q as usize) {
                                eq[c] = mod_sub(eq[c], counts[c] as u64 % r, r);
                            }
                            linear_rels += 1;
                            ech.add_equation(eq);
                        }
                    }
                }
            }

            // If still below full rank (e.g. small q=3, n=6), scan 3-factor / random linear-power Frobenius products
            let mut guard = 0usize;
            while ech.rank < q as usize && guard < 20_000 {
                guard += 1;
                let j = 1 + (rng_r.next_range((n - 1) as u64) as usize);
                let qj = q.pow(j as u32) % r;
                let a = rng_r.next_range(q) as usize;
                let b = rng_r.next_range(q) as usize;
                let c_idx = rng_r.next_range(q) as usize;
                let e_b = 1 + rng_r.next_range(3);
                let e_c = 1 + rng_r.next_range(2);
                let p1 = fq_mul_mod(
                    &lin_frob[j][a],
                    &fq_pow_mod(&lin_frob[0][b], e_b, &irred, q),
                    &irred,
                    q,
                );
                let prod = fq_mul_mod(&p1, &fq_pow_mod(&lin_frob[0][c_idx], e_c, &irred, q), &irred, q);
                if let Some((_, counts)) = fq_split_linear(&prod, q) {
                    let mut eq = vec![0u64; q as usize + 1];
                    eq[a] = mod_add(eq[a], qj, r);
                    eq[b] = mod_add(eq[b], e_b % r, r);
                    eq[c_idx] = mod_add(eq[c_idx], e_c % r, r);
                    for c in 0..(q as usize) {
                        eq[c] = mod_sub(eq[c], counts[c] as u64 % r, r);
                    }
                    linear_rels += 1;
                    ech.add_equation(eq);
                }
            }

            let mut logs_ok = false;
            if let Some(sol) = ech.solve() {
                // Self-contained exact check: for every c in 0..q,
                // ((t - c0)^sol[c] == (t - c)) in the r-th power quotient of F_{q^n}^*
                let lin_c0 = vec![mod_sub(0, c0 as u64, q), 1];
                let base_r = fq_pow_mod(&lin_c0, exp_check, &irred, q);
                logs_ok = true;
                for (c, &sol_c) in sol.iter().enumerate().take(q as usize) {
                    let lin_c = vec![mod_sub(0, c as u64, q), 1];
                    let rhs_r = fq_pow_mod(&lin_c, exp_check, &irred, q);
                    let lhs_r = fq_pow_mod(&base_r, sol_c, &irred, q);
                    if lhs_r != rhs_r {
                        logs_ok = false;
                        break;
                    }
                }
            }

            let full_rank = ech.rank == q as usize;
            if full_rank {
                total_full_rank_matrices += 1;
            }
            if split_ok == polys_per_field && frob_repr_ok && full_rank && logs_ok {
                fields_fully_verified += 1;
            }

            fields.push(Panel2FieldResult {
                q,
                n,
                subgroup_r: r,
                splitting_tested: polys_per_field,
                splitting_verified: split_ok,
                splitting_smoothness_yield: split_ok as f64 / polys_per_field as f64,
                splitting_trial_divisions: 0,
                frob_repr_identity_verified: frob_repr_ok,
                h0_deg: fq_deg(&h0),
                h1_deg: fq_deg(&h1),
                linear_relations_collected: linear_rels,
                linear_matrix_rank: ech.rank,
                expected_full_rank: q as usize,
                linear_logs_verified: logs_ok,
            });
        }
    }

    Panel2Summary {
        total_fields: fields.len(),
        fields_fully_verified,
        total_splitting_tested,
        total_splitting_verified,
        total_splitting_trial_divisions: 0,
        total_full_rank_matrices,
        fields,
    }
}

// ============================================================================
// 7. Prime-Field Elliptic Curves E(F_p) & Shanks-Mestre Exact Order Certifier
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct EcCurve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: EcPoint,
}

impl EcCurve {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => {
                if y == 0 {
                    EcPoint::Aff(x, 0)
                } else {
                    EcPoint::Aff(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return EcPoint::Inf,
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return EcPoint::Inf,
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: u64) -> Option<EcPoint> {
        let x = x % self.p;
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
        let y = mod_sqrt(rhs, self.p)?;
        let y_min = y.min(self.p - y);
        Some(EcPoint::Aff(x, y_min))
    }
}

/// Fast Shanks-Mestre BSGS prime-order certification in the Hasse interval.
/// If a prime N in [p+1-2*sqrt(p), p+1+2*sqrt(p)] annihilates non-zero P,
/// then since 2*N > p+1+2*sqrt(p) (for p >= 37), #E(F_p) == N is certified exactly!
fn certify_prime_order_bsgs(p: u64, a: u64, b: u64, pt: EcPoint) -> Option<u64> {
    let dummy = EcCurve {
        bits: 0,
        p,
        a,
        b,
        n: 0,
        g: pt,
    };
    let bound = (2.0 * (p as f64).sqrt()).floor() as u64;
    let lo = p + 1 - bound;
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(2);

    let mut table: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 2);
    let mut cur = EcPoint::Inf;
    for j in 0..m {
        table.entry(dummy.neg(cur)).or_insert(j);
        cur = dummy.add(cur, pt);
    }
    let giant_step = dummy.mul(m, pt);
    let mut gamma = dummy.mul(lo, pt);
    let mut found: Vec<u64> = Vec::new();
    let max_i = span / m + 2;
    for i in 0..=max_i {
        if let Some(&j) = table.get(&gamma) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && dummy.mul(cand, pt) == EcPoint::Inf {
                found.push(cand);
            }
        }
        gamma = dummy.add(gamma, giant_step);
    }
    if found.len() == 1 {
        let n = found[0];
        if n != p && n != p + 1 && is_prime_u64(n) {
            return Some(n);
        }
    }
    None
}

pub fn generate_cold_curves(seed: u64) -> Vec<EcCurve> {
    let bit_schedule: [u32; 28] = [
        12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17,
        17, 17, 18, 18, 18, 18,
    ];
    let mut rng = SplitMix64::new(seed);
    let mut curves = Vec::with_capacity(28);
    let mut used_p: Vec<u64> = Vec::new();

    for &bits in &bit_schedule {
        let lo = (1u64 << (bits - 1)) + (1u64 << (bits - 3));
        let hi = (1u64 << bits) - 1;
        let span = hi - lo;
        'curve_search: loop {
            let mut p = lo + (rng.next_range(span) | 1);
            while !is_prime_u64(p) || p >= hi || used_p.contains(&p) {
                p += 2;
                if p >= hi {
                    p = lo | 1;
                }
            }
            for _ in 0..48 {
                let a = 1 + rng.next_range(p - 1);
                let b = 1 + rng.next_range(p - 1);
                let disc = mod_add(
                    mod_mul(4, mod_mul(mod_mul(a, a, p), a, p), p),
                    mod_mul(27, mod_mul(b, b, p), p),
                    p,
                );
                if disc == 0 {
                    continue;
                }
                let dummy = EcCurve {
                    bits,
                    p,
                    a,
                    b,
                    n: 0,
                    g: EcPoint::Inf,
                };
                // Find a non-trivial point
                let mut pt = EcPoint::Inf;
                for offset in 1..40u64 {
                    let x = (rng.next_range(p) + offset) % p;
                    if let Some(cand) = dummy.lift_x(x) {
                        if let EcPoint::Aff(_, y) = cand {
                            if y != 0 {
                                pt = cand;
                                break;
                            }
                        }
                    }
                }
                if pt == EcPoint::Inf {
                    continue;
                }
                if let Some(n) = certify_prime_order_bsgs(p, a, b, pt) {
                    let c = EcCurve {
                        bits,
                        p,
                        a,
                        b,
                        n,
                        g: pt,
                    };
                    debug_assert!(c.is_on_curve(pt));
                    debug_assert_eq!(c.mul(n, pt), EcPoint::Inf);
                    used_p.push(p);
                    curves.push(c);
                    break 'curve_search;
                }
            }
        }
    }
    curves
}

// ============================================================================
// 8. Panel 3: Cold E(F_p) n=1 Annihilation & Base-B Digit-Carry Wall
// ============================================================================

pub fn int_to_base_b_poly(mut x: u64, base: u64) -> Vec<u64> {
    if x == 0 {
        return Vec::new();
    }
    let mut digits = Vec::new();
    while x > 0 {
        digits.push(x % base);
        x /= base;
    }
    digits
}

pub fn eval_poly_at_base_mod_p(poly: &[u64], base: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = mod_add(mod_mul(acc, base, p), c % p, p);
    }
    acc
}

/// Exact ROC AUC from integer scores (higher score = predicted positive) and boolean labels.
pub fn compute_roc_auc(scores: &[u32], labels: &[bool]) -> f64 {
    let mut pairs: Vec<(u32, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by_key(|&(s, _)| s);
    let n_pos = labels.iter().filter(|&&b| b).count() as f64;
    let n_neg = labels.len() as f64 - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_tie = pairs[i..j].iter().filter(|&&(_, b)| b).count() as f64;
        rank_sum_pos += pos_in_tie * avg_rank;
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information in bits.
pub fn compute_mi_bc_bits(xs: &[usize], ys: &[usize], nx: usize, ny: usize) -> f64 {
    let n = xs.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut joint = vec![0usize; nx * ny];
    let mut px = vec![0usize; nx];
    let mut py = vec![0usize; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let mut mi = 0.0f64;
    let mut active_x = 0usize;
    let mut active_y = 0usize;
    for &c in &px {
        if c > 0 {
            active_x += 1;
        }
    }
    for &c in &py {
        if c > 0 {
            active_y += 1;
        }
    }
    for x in 0..nx {
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c > 0 {
                let pxy = c as f64 / n;
                let denom = (px[x] as f64 / n) * (py[y] as f64 / n);
                mi += pxy * (pxy / denom).log2();
            }
        }
    }
    let df = (active_x.saturating_sub(1) * active_y.saturating_sub(1)) as f64;
    let bias = df / (2.0 * n * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

#[derive(Clone, Debug)]
pub struct Panel3BaseResult {
    pub base: u64,
    pub smooth_bound_d: u32,
    pub targets_tested: usize,
    pub poly_smooth_count: usize,
    pub poly_irred_count: usize,
    pub eval_matches_xq_count: usize,
    pub valid_ec_relations: usize,
    pub auc_msb_k: f64,
    pub auc_lsb_k: f64,
    pub mi_bc_bits: f64,
    pub carry_pairs_tested: usize,
    pub carry_mul_mismatch_count: usize,
    pub carry_mul_mismatch_rate: f64,
    pub carry_add_mismatch_count: usize,
    pub carry_add_mismatch_rate: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Summary {
    pub curves_count: usize,
    pub targets_total: usize,
    pub p3a_frob_annihilated: usize,
    pub p3a_ec_frob_identity: usize,
    pub p3a_full_prod_zero_checked: usize,
    pub p3b_total_valid_ec_relations: usize,
    pub p3c_carry_free_f2n_pairs: usize,
    pub p3c_carry_free_f2n_mismatches: usize,
    pub bases: Vec<Panel3BaseResult>,
}

fn check_ec_relation_from_factors(
    curve: &EcCurve,
    q_pt: EcPoint,
    lead: u64,
    fb: &[Vec<u64>],
    exps: &[u32],
    base: u64,
) -> bool {
    // Require a non-trivial factorization (at least 2 irreducible factors counted with multiplicity)
    // so that a small coordinate x(Q) already sitting inside FB does not count as a trivial Q == Q identity.
    let total_factors: u32 = exps.iter().sum();
    if lead != 1 || total_factors < 2 {
        return false;
    }
    let mut term_pts: Vec<EcPoint> = Vec::new();
    for (idx, &e) in exps.iter().enumerate() {
        if e == 0 {
            continue;
        }
        let x_val = eval_poly_at_base_mod_p(&fb[idx], base, curve.p);
        let pt = match curve.lift_x(x_val) {
            Some(p) => p,
            None => return false,
        };
        term_pts.push(curve.mul(e as u64, pt));
    }
    if term_pts.is_empty() || term_pts.len() > 6 {
        return false;
    }
    // Check canonical additive EC relation sum_i e_i * P_{f_i(B)} == +/- Q
    let mut acc = EcPoint::Inf;
    for &tp in &term_pts {
        acc = curve.add(acc, tp);
    }
    acc == q_pt || acc == curve.neg(q_pt)
}

pub fn run_panel3(
    curves: &[EcCurve],
    seed_targets: u64,
    seed_carry: u64,
) -> Panel3Summary {
    let targets_per_curve = 1000usize;
    let carry_pairs_per_curve = 1000usize;
    let bases_cfg: [(u64, u32); 4] = [(2, 3), (3, 2), (5, 2), (7, 2)];

    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_c = SplitMix64::new(seed_carry);

    let fbs: Vec<Vec<Vec<u64>>> = bases_cfg
        .iter()
        .map(|&(b, d)| fq_enumerate_irreducibles(b, d))
        .collect();

    let total_targets = curves.len() * targets_per_curve;
    let mut p3a_frob_annihilated = 0usize;
    let mut p3a_ec_frob_identity = 0usize;
    let mut p3a_full_prod_zero_checked = 0usize;

    let mut poly_smooth_count = [0usize; 4];
    let mut poly_irred_count = [0usize; 4];
    let mut eval_matches_xq_count = [0usize; 4];
    let mut valid_ec_relations = [0usize; 4];

    let mut scores_per_base: [Vec<u32>; 4] = [
        Vec::with_capacity(total_targets),
        Vec::with_capacity(total_targets),
        Vec::with_capacity(total_targets),
        Vec::with_capacity(total_targets),
    ];
    let mut feat_state_per_base: [Vec<usize>; 4] = [
        Vec::with_capacity(total_targets),
        Vec::with_capacity(total_targets),
        Vec::with_capacity(total_targets),
        Vec::with_capacity(total_targets),
    ];
    let mut labels_msb: Vec<bool> = Vec::with_capacity(total_targets);
    let mut labels_lsb: Vec<bool> = Vec::with_capacity(total_targets);
    let mut k_quartiles: Vec<usize> = Vec::with_capacity(total_targets);

    let mut carry_mul_mismatch = [0usize; 4];
    let mut carry_add_mismatch = [0usize; 4];

    for curve in curves {
        // Explicit full product check on 1 coordinate per curve: prod_{c=0}^{p-1} (x0 - c) % p == 0
        let k0 = 1 + rng_t.next_range(curve.n - 1);
        if let EcPoint::Aff(x0, _) = curve.mul(k0, curve.g) {
            let mut prod = 1u64;
            for c in 0..curve.p {
                prod = mod_mul(prod, mod_sub(x0, c, curve.p), curve.p);
                if prod == 0 {
                    break;
                }
            }
            if prod == 0 {
                p3a_full_prod_zero_checked += 1;
            }
        }

        for _ in 0..targets_per_curve {
            let k = 1 + rng_t.next_range(curve.n - 1);
            let q_pt = curve.mul(k, curve.g);
            let (xq, yq) = match q_pt {
                EcPoint::Aff(x, y) => (x, y),
                EcPoint::Inf => unreachable!("k in 1..N-1"),
            };

            // 3A: Live Fermat n=1 Frobenius annihilation check
            let xp = mod_pow(xq, curve.p, curve.p);
            let yp = mod_pow(yq, curve.p, curve.p);
            if mod_sub(xp, xq, curve.p) == 0 {
                p3a_frob_annihilated += 1;
            }
            if xp == xq && yp == yq {
                p3a_ec_frob_identity += 1;
            }

            labels_msb.push(k > curve.n / 2);
            labels_lsb.push((k & 1) == 1);
            k_quartiles.push(((k as u128 * 4) / curve.n as u128).min(3) as usize);

            // 3B: Base-B digit-polynomial lift for B in {2, 3, 5, 7}
            for (bi, &(base, smooth_d)) in bases_cfg.iter().enumerate() {
                let poly = int_to_base_b_poly(xq, base);
                let deg = fq_deg(&poly).max(0) as u32;
                let (is_irred, max_fac_deg, is_smooth) =
                    fq_poly_factor_profile(&poly, base, smooth_d);
                if is_irred {
                    poly_irred_count[bi] += 1;
                }
                if is_smooth {
                    poly_smooth_count[bi] += 1;
                    if let Some((lead, exps)) = fq_smooth_factor_list(&poly, base, &fbs[bi]) {
                        let mut prod_eval = lead % curve.p;
                        for (fi, &e) in exps.iter().enumerate() {
                            if e > 0 {
                                let fv = eval_poly_at_base_mod_p(&fbs[bi][fi], base, curve.p);
                                prod_eval =
                                    mod_mul(prod_eval, mod_pow(fv, e as u64, curve.p), curve.p);
                            }
                        }
                        if prod_eval == xq {
                            eval_matches_xq_count[bi] += 1;
                        }
                        if check_ec_relation_from_factors(curve, q_pt, lead, &fbs[bi], &exps, base)
                        {
                            valid_ec_relations[bi] += 1;
                        }
                    }
                }
                let score = (max_fac_deg << 4) | (deg & 15);
                scores_per_base[bi].push(score);
                let state = ((is_irred as usize) << 2)
                    | ((is_smooth as usize) << 1)
                    | ((max_fac_deg * 2 >= deg) as usize);
                feat_state_per_base[bi].push(state);
            }
        }

        // 3C: Exact Carry-Propagation Failure Rate across 1,000 random (a, b) in F_p^2
        for _ in 0..carry_pairs_per_curve {
            let a = 1 + rng_c.next_range(curve.p - 1);
            let b = 1 + rng_c.next_range(curve.p - 1);
            let ab_p = mod_mul(a, b, curve.p);
            let apb_p = mod_add(a, b, curve.p);
            for (bi, &(base, _)) in bases_cfg.iter().enumerate() {
                let pa = int_to_base_b_poly(a, base);
                let pb = int_to_base_b_poly(b, base);
                let pab = int_to_base_b_poly(ab_p, base);
                let papb = int_to_base_b_poly(apb_p, base);
                if fq_mul(&pa, &pb, base) != pab {
                    carry_mul_mismatch[bi] += 1;
                }
                if fq_add(&pa, &pb, base) != papb {
                    carry_add_mismatch[bi] += 1;
                }
            }
        }
    }

    // Carry-free F_2[t] positive control: 12,000 random pairs in F_{2^n} (0 mismatches)
    let mut carry_free_pairs = 0usize;
    let mut carry_free_mismatches = 0usize;
    for n in 11u32..=22 {
        let mask = (1u64 << n) - 1;
        for _ in 0..1000 {
            let a = rng_c.next_u64() & mask;
            let b = rng_c.next_u64() & mask;
            let pa = int_to_base_b_poly(a, 2);
            let pb = int_to_base_b_poly(b, 2);
            let pxor = int_to_base_b_poly(a ^ b, 2);
            let pmul = int_to_base_b_poly(gf2_mul(a, b), 2);
            carry_free_pairs += 1;
            if fq_add(&pa, &pb, 2) != pxor || fq_mul(&pa, &pb, 2) != pmul {
                carry_free_mismatches += 1;
            }
        }
    }

    let total_carry_pairs = curves.len() * carry_pairs_per_curve;
    let mut bases = Vec::new();
    let mut total_valid_ec_relations = 0usize;
    for (bi, &(base, smooth_d)) in bases_cfg.iter().enumerate() {
        total_valid_ec_relations += valid_ec_relations[bi];
        let auc_msb = compute_roc_auc(&scores_per_base[bi], &labels_msb);
        let auc_lsb = compute_roc_auc(&scores_per_base[bi], &labels_lsb);
        let mi_bc = compute_mi_bc_bits(&feat_state_per_base[bi], &k_quartiles, 8, 4);
        bases.push(Panel3BaseResult {
            base,
            smooth_bound_d: smooth_d,
            targets_tested: total_targets,
            poly_smooth_count: poly_smooth_count[bi],
            poly_irred_count: poly_irred_count[bi],
            eval_matches_xq_count: eval_matches_xq_count[bi],
            valid_ec_relations: valid_ec_relations[bi],
            auc_msb_k: auc_msb,
            auc_lsb_k: auc_lsb,
            mi_bc_bits: mi_bc,
            carry_pairs_tested: total_carry_pairs,
            carry_mul_mismatch_count: carry_mul_mismatch[bi],
            carry_mul_mismatch_rate: carry_mul_mismatch[bi] as f64 / total_carry_pairs as f64,
            carry_add_mismatch_count: carry_add_mismatch[bi],
            carry_add_mismatch_rate: carry_add_mismatch[bi] as f64 / total_carry_pairs as f64,
        });
    }

    Panel3Summary {
        curves_count: curves.len(),
        targets_total: total_targets,
        p3a_frob_annihilated,
        p3a_ec_frob_identity,
        p3a_full_prod_zero_checked,
        p3b_total_valid_ec_relations: total_valid_ec_relations,
        p3c_carry_free_f2n_pairs: carry_free_pairs,
        p3c_carry_free_f2n_mismatches: carry_free_mismatches,
        bases,
    }
}

// ============================================================================
// 9. Panel 4: End-to-End Live Benchmarks (W=16 Negation Rho vs Cold Probes)
// ============================================================================

fn solve_ec_pollard_rho_w16_neg(
    curve: &EcCurve,
    q_pt: EcPoint,
    rng: &mut SplitMix64,
) -> (u64, u64, bool) {
    let n = curve.n;
    let mut total_ops = 0u64;

    for _attempt in 0..16 {
        let mut step_p = [EcPoint::Inf; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        for i in 0..16 {
            let a = rng.next_range(n);
            let b = rng.next_range(n);
            step_a[i] = a;
            step_b[i] = b;
            step_p[i] = curve.add(curve.mul(a, curve.g), curve.mul(b, q_pt));
        }

        let canon_add = |p: EcPoint, a: u64, b: u64, idx: usize| -> (EcPoint, u64, u64) {
            let r = curve.add(p, step_p[idx]);
            let ra = mod_add(a, step_a[idx], n);
            let rb = mod_add(b, step_b[idx], n);
            match r {
                EcPoint::Inf => (EcPoint::Inf, ra, rb),
                EcPoint::Aff(x, y) => {
                    if y > curve.p / 2 {
                        (
                            EcPoint::Aff(x, curve.p - y),
                            mod_sub(0, ra, n),
                            mod_sub(0, rb, n),
                        )
                    } else {
                        (r, ra, rb)
                    }
                }
            }
        };

        // Memoryless 2-cycle-free canonical negation step (hashed partition index)
        let part_idx = |p: EcPoint| -> usize {
            match p {
                EcPoint::Inf => 0,
                EcPoint::Aff(x, _) => ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15)) >> 60) as usize,
            }
        };
        let step_fn = |p: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64) {
            let idx = part_idx(p);
            let (q1, a1, b1) = canon_add(p, a, b, idx);
            let idx2 = part_idx(q1);
            let (back, _, _) = canon_add(q1, a1, b1, idx2);
            if back == p {
                canon_add(p, a, b, (idx + 1) & 15)
            } else {
                (q1, a1, b1)
            }
        };

        let a0 = 1 + rng.next_range(n - 1);
        let b0 = 1 + rng.next_range(n - 1);
        let p0_raw = curve.add(curve.mul(a0, curve.g), curve.mul(b0, q_pt));
        let (p0, a0, b0) = match p0_raw {
            EcPoint::Aff(x, y) if y > curve.p / 2 => (
                EcPoint::Aff(x, curve.p - y),
                mod_sub(0, a0, n),
                mod_sub(0, b0, n),
            ),
            other => (other, a0, b0),
        };

        // Brent's cycle finding with O(1) RAM (16 step table + 2 points)
        let (mut tx, mut ta, mut tb) = (p0, a0, b0);
        let (mut hx, mut ha, mut hb) = (p0, a0, b0);
        let mut power = 1u64;
        let mut lam = 0u64;
        let step_cap = 24 * ((n as f64).sqrt() as u64 + 64);
        let mut steps_this = 0u64;
        let mut hit = false;
        while steps_this < step_cap {
            let next = step_fn(hx, ha, hb);
            hx = next.0;
            ha = next.1;
            hb = next.2;
            total_ops += 1;
            steps_this += 1;
            lam += 1;
            if hx == tx {
                hit = true;
                break;
            }
            if lam == power {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
        }
        if !hit {
            continue;
        }
        let db = mod_sub(hb, tb, n);
        let da = mod_sub(ta, ha, n);
        if db == 0 {
            continue;
        }
        if let Some(inv) = mod_inv(db, n) {
            let k_cand = mod_mul(da, inv, n);
            if curve.mul(k_cand, curve.g) == q_pt {
                return (k_cand, total_ops, true);
            }
        }
    }
    (0, total_ops, false)
}

#[derive(Clone, Debug)]
pub struct Panel4CurveResult {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub rho_verified: usize,
    pub rho_total: usize,
    pub rho_mean_ops: f64,
    pub rho_s_ratio: f64,
    pub digit_poly_probe_solved: bool,
    pub digit_poly_probe_valid_rels: usize,
    pub frob_split_probe_solved: bool,
    pub frob_split_probe_annihilated: usize,
}

#[derive(Clone, Debug)]
pub struct Panel4Summary {
    pub curves: Vec<Panel4CurveResult>,
    pub rho_verified: usize,
    pub rho_total: usize,
    pub rho_ols: OlsFit,
    pub rho_mean_s: f64,
    pub rho_ram_bytes: usize,
    pub digit_poly_probe_solved: usize,
    pub digit_poly_probe_total: usize,
    pub digit_poly_probe_valid_rels: usize,
    pub frob_split_probe_solved: usize,
    pub frob_split_probe_total: usize,
    pub frob_split_probe_annihilated: usize,
    pub frob_split_probe_trials: usize,
}

pub fn run_panel4(
    curves: &[EcCurve],
    seed_targets: u64,
    seed_walks: u64,
    seed_probes: u64,
) -> Panel4Summary {
    let rho_targets_per_curve = 4usize;
    let probe_budget = 128usize;

    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_w = SplitMix64::new(seed_walks);
    let mut rng_p = SplitMix64::new(seed_probes);

    let fb2 = fq_enumerate_irreducibles(2, 3);

    let mut curve_results = Vec::new();
    let mut rho_verified = 0usize;
    let mut rho_total = 0usize;
    let mut digit_solved = 0usize;
    let mut digit_valid_rels_total = 0usize;
    let mut frob_solved = 0usize;
    let mut frob_annih_total = 0usize;
    let mut frob_trials_total = 0usize;

    for curve in curves {
        let mut c_rho_ok = 0usize;
        let mut c_rho_ops = 0u64;
        for _ in 0..rho_targets_per_curve {
            let k = 1 + rng_t.next_range(curve.n - 1);
            let q_pt = curve.mul(k, curve.g);
            let (k_rec, ops, ok) = solve_ec_pollard_rho_w16_neg(curve, q_pt, &mut rng_w);
            rho_total += 1;
            if ok && k_rec == k {
                c_rho_ok += 1;
                rho_verified += 1;
            }
            c_rho_ops += ops;
        }
        let mean_ops = c_rho_ops as f64 / rho_targets_per_curve as f64;
        let s_ratio = mean_ops / (curve.n as f64).sqrt();

        // Arm 4: cold_ec_digit_poly_ffs_probe
        let k_probe = 1 + rng_t.next_range(curve.n - 1);
        let q_probe = curve.mul(k_probe, curve.g);
        let mut valid_rels = 0usize;
        for _ in 0..probe_budget {
            let u = 1 + rng_p.next_range(curve.n - 1);
            let v = 1 + rng_p.next_range(curve.n - 1);
            let r_pt = curve.add(curve.mul(u, curve.g), curve.mul(v, q_probe));
            if let EcPoint::Aff(xr, _) = r_pt {
                let poly = int_to_base_b_poly(xr, 2);
                if let Some((lead, exps)) = fq_smooth_factor_list(&poly, 2, &fb2) {
                    if check_ec_relation_from_factors(curve, r_pt, lead, &fb2, &exps, 2) {
                        valid_rels += 1;
                    }
                }
            }
        }
        digit_valid_rels_total += valid_rels;
        let digit_ok = valid_rels >= fb2.len();
        if digit_ok {
            digit_solved += 1;
        }

        // Arm 5: cold_ec_frobenius_split_probe
        let mut frob_annih = 0usize;
        let mut frob_nontrivial = 0usize;
        for _ in 0..probe_budget {
            let u = 1 + rng_p.next_range(curve.n - 1);
            let v = 1 + rng_p.next_range(curve.n - 1);
            let r_pt = curve.add(curve.mul(u, curve.g), curve.mul(v, q_probe));
            frob_trials_total += 1;
            if let EcPoint::Aff(xr, _) = r_pt {
                let diff = mod_sub(mod_pow(xr, curve.p, curve.p), xr, curve.p);
                if diff == 0 {
                    frob_annih += 1;
                } else {
                    frob_nontrivial += 1;
                }
            }
        }
        frob_annih_total += frob_annih;
        let frob_ok = frob_nontrivial > 0;
        if frob_ok {
            frob_solved += 1;
        }

        curve_results.push(Panel4CurveResult {
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            rho_verified: c_rho_ok,
            rho_total: rho_targets_per_curve,
            rho_mean_ops: mean_ops,
            rho_s_ratio: s_ratio,
            digit_poly_probe_solved: digit_ok,
            digit_poly_probe_valid_rels: valid_rels,
            frob_split_probe_solved: frob_ok,
            frob_split_probe_annihilated: frob_annih,
        });
    }

    let xs: Vec<f64> = curve_results.iter().map(|r| (r.n as f64).log2()).collect();
    let ys: Vec<f64> = curve_results
        .iter()
        .map(|r| r.rho_mean_ops.max(1.0).log2())
        .collect();
    let rho_mean_s = curve_results.iter().map(|r| r.rho_s_ratio).sum::<f64>()
        / (curve_results.len().max(1) as f64);

    Panel4Summary {
        rho_ols: ols_fit(&xs, &ys),
        rho_mean_s,
        rho_ram_bytes: 16 * 32 + 2 * 32, // 16 step entries + tortoise/hare = 576 B (O(1))
        rho_verified,
        rho_total,
        digit_poly_probe_solved: digit_solved,
        digit_poly_probe_total: curves.len(),
        digit_poly_probe_valid_rels: digit_valid_rels_total,
        frob_split_probe_solved: frob_solved,
        frob_split_probe_total: curves.len(),
        frob_split_probe_annihilated: frob_annih_total,
        frob_split_probe_trials: frob_trials_total,
        curves: curve_results,
    }
}

// ============================================================================
// 10. Full Pipeline Runner & JSON Serializer
// ============================================================================

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub p1_targets: u64,
    pub p1_sieve: u64,
    pub p1_rho: u64,
    pub p2_polys: u64,
    pub p2_rels: u64,
    pub p3_curves: u64,
    pub p3_targets: u64,
    pub p3_carry: u64,
    pub p4_targets: u64,
    pub p4_walks: u64,
    pub p4_probes: u64,
}

impl Default for SeedsConfig {
    fn default() -> Self {
        Self {
            p1_targets: 202612259511,
            p1_sieve: 202612259512,
            p1_rho: 202612259513,
            p2_polys: 202612259521,
            p2_rels: 202612259522,
            p3_curves: 202612259531,
            p3_targets: 202612259532,
            p3_carry: 202612259533,
            p4_targets: 202612259541,
            p4_walks: 202612259542,
            p4_probes: 202612259543,
        }
    }
}

pub fn parse_seeds_json(content: &str) -> SeedsConfig {
    let mut cfg = SeedsConfig::default();
    let extract = |key: &str, default: u64| -> u64 {
        let needle = format!("\"{key}\"");
        if let Some(pos) = content.find(&needle) {
            let rest = &content[pos + needle.len()..];
            if let Some(colon) = rest.find(':') {
                let digits: String = rest[colon + 1..]
                    .chars()
                    .skip_while(|c| c.is_whitespace())
                    .take_while(|c| c.is_ascii_digit())
                    .collect();
                if let Ok(v) = digits.parse::<u64>() {
                    return v;
                }
            }
        }
        default
    };
    cfg.p1_targets = extract("panel1_f2n_targets", cfg.p1_targets);
    cfg.p1_sieve = extract("panel1_f2n_ffs_sieve", cfg.p1_sieve);
    cfg.p1_rho = extract("panel1_f2n_rho_walks", cfg.p1_rho);
    cfg.p2_polys = extract("panel2_fqn_polys", cfg.p2_polys);
    cfg.p2_rels = extract("panel2_fqn_relations", cfg.p2_rels);
    cfg.p3_curves = extract("panel3_curve_gen", cfg.p3_curves);
    cfg.p3_targets = extract("panel3_cold_targets", cfg.p3_targets);
    cfg.p3_carry = extract("panel3_carry_pairs", cfg.p3_carry);
    cfg.p4_targets = extract("panel4_rho_targets", cfg.p4_targets);
    cfg.p4_walks = extract("panel4_rho_walks", cfg.p4_walks);
    cfg.p4_probes = extract("panel4_probe_trials", cfg.p4_probes);
    cfg
}

pub struct FullExperimentResults {
    pub wall_s: f64,
    pub panel1: Panel1Summary,
    pub panel2: Panel2Summary,
    pub panel3: Panel3Summary,
    pub panel4: Panel4Summary,
}

pub fn run_all_panels(cfg: &SeedsConfig) -> FullExperimentResults {
    let t0 = Instant::now();
    let panel1 = run_panel1(cfg.p1_targets, cfg.p1_sieve, cfg.p1_rho);
    let panel2 = run_panel2(cfg.p2_polys, cfg.p2_rels);
    let curves = generate_cold_curves(cfg.p3_curves);
    let panel3 = run_panel3(&curves, cfg.p3_targets, cfg.p3_carry);
    let panel4 = run_panel4(&curves, cfg.p4_targets, cfg.p4_walks, cfg.p4_probes);
    let wall_s = t0.elapsed().as_secs_f64();
    FullExperimentResults {
        wall_s,
        panel1,
        panel2,
        panel3,
        panel4,
    }
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}}}",
        o.slope, o.intercept, o.r2, o.ci95_low, o.ci95_high
    )
}

pub fn serialize_results_json(res: &FullExperimentResults) -> String {
    let mut s = String::with_capacity(32768);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-FUNCTION-FIELD-SIEVE-BGJT-FROBENIUS-SPLITTING-EC-20261225\",\n");
    s.push_str("  \"spec_id\": \"EXP-PFFS-001\",\n");
    s.push_str(&format!("  \"wall_s\": {:.6},\n", res.wall_s));

    // Panel 1
    let p1 = &res.panel1;
    s.push_str("  \"panel1\": {\n");
    s.push_str(&format!("    \"ffs_verified\": {},\n", p1.ffs_verified));
    s.push_str(&format!("    \"ffs_total\": {},\n", p1.ffs_total));
    s.push_str(&format!("    \"rho_verified\": {},\n", p1.rho_verified));
    s.push_str(&format!("    \"rho_total\": {},\n", p1.rho_total));
    s.push_str(&format!("    \"ffs_trials_ols\": {},\n", fmt_ols(&p1.ffs_trials_ols)));
    s.push_str(&format!("    \"ffs_charged_ols\": {},\n", fmt_ols(&p1.ffs_charged_ols)));
    s.push_str(&format!("    \"rho_ops_ols\": {},\n", fmt_ols(&p1.rho_ops_ols)));
    s.push_str(&format!("    \"speedup_at_22b\": {:.6},\n", p1.speedup_at_22b));
    s.push_str("    \"fields\": [\n");
    for (i, f) in p1.fields.iter().enumerate() {
        let comma = if i + 1 < p1.fields.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"n\": {}, \"modulus_hex\": \"{}\", \"tail_deg\": {}, \"subgroup_r\": {}, \"smooth_bound_d\": {}, \"fb_size\": {}, \"ffs_rel_trials\": {}, \"ffs_descent_trials\": {}, \"ffs_la_ops\": {}, \"ffs_total_trials\": {}, \"ffs_verified\": {}, \"rho_verified\": {}, \"rho_total\": {}, \"rho_mean_ops\": {:.4}, \"speedup_rho_over_ffs\": {:.4}}}{comma}\n",
            f.n, f.modulus_hex, f.tail_deg, f.subgroup_r, f.smooth_bound_d, f.fb_size,
            f.ffs_rel_trials, f.ffs_descent_trials, f.ffs_la_ops, f.ffs_total_trials,
            f.ffs_verified, f.rho_targets_verified, f.rho_targets_total, f.rho_mean_ops,
            f.speedup_rho_over_ffs
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 2
    let p2 = &res.panel2;
    s.push_str("  \"panel2\": {\n");
    s.push_str(&format!("    \"total_fields\": {},\n", p2.total_fields));
    s.push_str(&format!("    \"fields_fully_verified\": {},\n", p2.fields_fully_verified));
    s.push_str(&format!("    \"total_splitting_tested\": {},\n", p2.total_splitting_tested));
    s.push_str(&format!("    \"total_splitting_verified\": {},\n", p2.total_splitting_verified));
    s.push_str(&format!(
        "    \"splitting_yield_rate\": {:.6},\n",
        p2.total_splitting_verified as f64 / p2.total_splitting_tested.max(1) as f64
    ));
    s.push_str(&format!("    \"total_splitting_trial_divisions\": {},\n", p2.total_splitting_trial_divisions));
    s.push_str(&format!("    \"total_full_rank_matrices\": {},\n", p2.total_full_rank_matrices));
    s.push_str("    \"fields\": [\n");
    for (i, f) in p2.fields.iter().enumerate() {
        let comma = if i + 1 < p2.fields.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"q\": {}, \"n\": {}, \"subgroup_r\": {}, \"splitting_tested\": {}, \"splitting_verified\": {}, \"splitting_smoothness_yield\": {:.6}, \"splitting_trial_divisions\": {}, \"frob_repr_identity_verified\": {}, \"h0_deg\": {}, \"h1_deg\": {}, \"linear_relations_collected\": {}, \"linear_matrix_rank\": {}, \"expected_full_rank\": {}, \"linear_logs_verified\": {}}}{comma}\n",
            f.q, f.n, f.subgroup_r, f.splitting_tested, f.splitting_verified,
            f.splitting_smoothness_yield, f.splitting_trial_divisions,
            f.frob_repr_identity_verified, f.h0_deg, f.h1_deg,
            f.linear_relations_collected, f.linear_matrix_rank, f.expected_full_rank,
            f.linear_logs_verified
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 3
    let p3 = &res.panel3;
    s.push_str("  \"panel3\": {\n");
    s.push_str(&format!("    \"curves_count\": {},\n", p3.curves_count));
    s.push_str(&format!("    \"targets_total\": {},\n", p3.targets_total));
    s.push_str(&format!("    \"p3a_frob_annihilated\": {},\n", p3.p3a_frob_annihilated));
    s.push_str(&format!("    \"p3a_ec_frob_identity\": {},\n", p3.p3a_ec_frob_identity));
    s.push_str(&format!("    \"p3a_full_prod_zero_checked\": {},\n", p3.p3a_full_prod_zero_checked));
    s.push_str(&format!("    \"p3b_total_valid_ec_relations\": {},\n", p3.p3b_total_valid_ec_relations));
    s.push_str(&format!("    \"p3c_carry_free_f2n_pairs\": {},\n", p3.p3c_carry_free_f2n_pairs));
    s.push_str(&format!("    \"p3c_carry_free_f2n_mismatches\": {},\n", p3.p3c_carry_free_f2n_mismatches));
    s.push_str("    \"bases\": [\n");
    for (i, b) in p3.bases.iter().enumerate() {
        let comma = if i + 1 < p3.bases.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"base\": {}, \"smooth_bound_d\": {}, \"targets_tested\": {}, \"poly_smooth_count\": {}, \"poly_irred_count\": {}, \"eval_matches_xq_count\": {}, \"valid_ec_relations\": {}, \"auc_msb_k\": {:.6}, \"auc_lsb_k\": {:.6}, \"mi_bc_bits\": {:.6}, \"carry_pairs_tested\": {}, \"carry_mul_mismatch_count\": {}, \"carry_mul_mismatch_rate\": {:.6}, \"carry_add_mismatch_count\": {}, \"carry_add_mismatch_rate\": {:.6}}}{comma}\n",
            b.base, b.smooth_bound_d, b.targets_tested, b.poly_smooth_count, b.poly_irred_count,
            b.eval_matches_xq_count, b.valid_ec_relations, b.auc_msb_k, b.auc_lsb_k, b.mi_bc_bits,
            b.carry_pairs_tested, b.carry_mul_mismatch_count, b.carry_mul_mismatch_rate,
            b.carry_add_mismatch_count, b.carry_add_mismatch_rate
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 4
    let p4 = &res.panel4;
    s.push_str("  \"panel4\": {\n");
    s.push_str(&format!("    \"f2n_ffs_poly_ic_subrho_control_verified\": {},\n", p1.ffs_verified));
    s.push_str(&format!("    \"f2n_ffs_poly_ic_subrho_control_total\": {},\n", p1.ffs_total));
    s.push_str(&format!("    \"joux_bgjt_frobenius_split_control_verified\": {},\n", p2.fields_fully_verified));
    s.push_str(&format!("    \"joux_bgjt_frobenius_split_control_total\": {},\n", p2.total_fields));
    s.push_str(&format!("    \"cold_ec_pollard_rho_w16_neg_verified\": {},\n", p4.rho_verified));
    s.push_str(&format!("    \"cold_ec_pollard_rho_w16_neg_total\": {},\n", p4.rho_total));
    s.push_str(&format!("    \"cold_ec_pollard_rho_ols\": {},\n", fmt_ols(&p4.rho_ols)));
    s.push_str(&format!("    \"cold_ec_pollard_rho_mean_s\": {:.6},\n", p4.rho_mean_s));
    s.push_str(&format!("    \"cold_ec_pollard_rho_ram_bytes\": {},\n", p4.rho_ram_bytes));
    s.push_str(&format!("    \"cold_ec_digit_poly_ffs_probe_solved\": {},\n", p4.digit_poly_probe_solved));
    s.push_str(&format!("    \"cold_ec_digit_poly_ffs_probe_total\": {},\n", p4.digit_poly_probe_total));
    s.push_str(&format!("    \"cold_ec_digit_poly_ffs_probe_valid_rels\": {},\n", p4.digit_poly_probe_valid_rels));
    s.push_str(&format!("    \"cold_ec_frobenius_split_probe_solved\": {},\n", p4.frob_split_probe_solved));
    s.push_str(&format!("    \"cold_ec_frobenius_split_probe_total\": {},\n", p4.frob_split_probe_total));
    s.push_str(&format!("    \"cold_ec_frobenius_split_probe_annihilated\": {},\n", p4.frob_split_probe_annihilated));
    s.push_str(&format!("    \"cold_ec_frobenius_split_probe_trials\": {},\n", p4.frob_split_probe_trials));
    s.push_str("    \"curves\": [\n");
    for (i, c) in p4.curves.iter().enumerate() {
        let comma = if i + 1 < p4.curves.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"p\": {}, \"n\": {}, \"rho_verified\": {}, \"rho_total\": {}, \"rho_mean_ops\": {:.4}, \"rho_s_ratio\": {:.4}, \"digit_poly_probe_solved\": {}, \"digit_poly_probe_valid_rels\": {}, \"frob_split_probe_solved\": {}, \"frob_split_probe_annihilated\": {}}}{comma}\n",
            c.bits, c.p, c.n, c.rho_verified, c.rho_total, c.rho_mean_ops, c.rho_s_ratio,
            c.digit_poly_probe_solved, c.digit_poly_probe_valid_rels,
            c.frob_split_probe_solved, c.frob_split_probe_annihilated
        ));
    }
    s.push_str("    ]\n  }\n");
    s.push_str("}\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gf2_arithmetic_and_primitive() {
        assert_eq!(gf2_mul(0b11, 0b11), 0b101); // (t+1)^2 = t^2 + 1
        assert_eq!(gf2_gcd(0b101, 0b11), 0b11);
        for n in 11u32..=22 {
            let f = gf2_find_low_weight_primitive(n);
            assert!(gf2_is_primitive(f, n), "not primitive for n={n}");
        }
        assert_eq!(gf2_enumerate_irreducibles(3).len(), 5);
        assert_eq!(gf2_enumerate_irreducibles(4).len(), 8);
        assert_eq!(gf2_enumerate_irreducibles(5).len(), 14);
    }

    #[test]
    fn test_fq_joux_frobenius_splitting() {
        for &q in &[3u64, 5, 7, 11] {
            let a = vec![2 % q, 1, 1]; // t^2 + t + (2 mod q)
            let lhs = fq_sub(&fq_pow(&a, q, q), &a, q);
            let mut rhs = vec![1u64];
            for c in 0..q {
                rhs = fq_mul(&rhs, &fq_sub(&a, &[c], q), q);
            }
            assert_eq!(lhs, rhs, "Joux splitting failed for q={q}");
        }
    }

    #[test]
    fn test_fq_ddf_profile() {
        // t^2 + 1 is irreducible over F_3
        let (irred, max_d, sm) = fq_poly_factor_profile(&[1, 0, 1], 3, 2);
        assert!(irred && max_d == 2 && sm);
        // t^3 - t = t(t-1)(t-2) over F_3 has max factor deg 1
        let (irred2, max_d2, sm2) = fq_poly_factor_profile(&[0, 2, 0, 1], 3, 1);
        assert!(!irred2 && max_d2 == 1 && sm2);
    }

    #[test]
    fn test_carry_non_homomorphism() {
        // Base 2: 3 + 3 = 6 != (t+1)+(t+1) = 0 in F_2[t]
        let p3 = int_to_base_b_poly(3, 2);
        let p6 = int_to_base_b_poly(6, 2);
        assert_ne!(fq_add(&p3, &p3, 2), p6);
        assert_eq!(fq_add(&p3, &p3, 2), Vec::<u64>::new());
    }

    #[test]
    fn test_panel1_and_panel2_live() {
        let cfg = SeedsConfig::default();
        let p1 = run_panel1(cfg.p1_targets, cfg.p1_sieve, cfg.p1_rho);
        assert_eq!(p1.ffs_verified, 12);
        assert_eq!(p1.rho_verified, 48);
        assert!(
            p1.ffs_trials_ols.slope < 0.35,
            "FFS slope {} >= 0.35",
            p1.ffs_trials_ols.slope
        );
        let p2 = run_panel2(cfg.p2_polys, cfg.p2_rels);
        assert_eq!(p2.fields_fully_verified, 16);
        assert_eq!(p2.total_splitting_verified, 1280);
    }

    #[test]
    fn test_ec_curves_and_rho() {
        let curves = generate_cold_curves(202612259531);
        assert_eq!(curves.len(), 28);
        let mut rng = SplitMix64::new(999);
        for c in curves.iter().take(4) {
            assert!(is_prime_u64(c.n));
            assert_eq!(c.mul(c.n, c.g), EcPoint::Inf);
            let k = 1 + rng.next_range(c.n - 1);
            let q = c.mul(k, c.g);
            let (k_rec, _, ok) = solve_ec_pollard_rho_w16_neg(c, q, &mut rng);
            assert!(ok && k_rec == k);
        }
    }
}
