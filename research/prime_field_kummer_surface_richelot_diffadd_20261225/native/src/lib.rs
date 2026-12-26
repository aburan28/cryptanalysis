#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::fmt::Write as FmtWrite;
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG & Config Parsing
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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        self.next_u64() % upper
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub seed_uint64: u64,
    pub p1_alg_bits: Vec<u32>,
    pub p1_curves_per_bit: usize,
    pub p1_alg_checks: usize,
    pub p1_fwd_bits: Vec<u32>,
    pub p1_fwd_curves_per_bit: usize,
    pub p1_fwd_targets: usize,
    pub p1_seed_offset: u64,
    pub p2_smooth_samples: usize,
    pub p2_smooth_fb_frac: f64,
    pub p2_kummer_samples: usize,
    pub p2_ic_bits: Vec<u32>,
    pub p2_ic_curves_per_bit: usize,
    pub p2_ic_targets: usize,
    pub p2_classic_fb_coeff: f64,
    pub p2_opt_fb_frac: f64,
    pub p2_rho_walks: usize,
    pub p2_seed_offset: u64,
    pub p3_neg_bits: Vec<u32>,
    pub p3_neg_targets_per_bit: usize,
    pub p3_parity_checks: usize,
    pub p3_microbench_steps: usize,
    pub p3_seed_offset: u64,
}

impl SeedsConfig {
    pub fn from_json(text: &str) -> Result<Self, String> {
        let get_u64 = |key: &str| -> Result<u64, String> {
            let pat = format!("\"{key}\"");
            let pos = text
                .find(&pat)
                .ok_or_else(|| format!("missing key {key}"))?;
            let after = &text[pos + pat.len()..];
            let colon = after.find(':').ok_or_else(|| format!("no colon for {key}"))?;
            let val_str = after[colon + 1..].trim_start();
            let end = val_str
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(val_str.len());
            val_str[..end]
                .parse::<u64>()
                .map_err(|e| format!("bad u64 for {key}: {e}"))
        };
        let get_f64 = |key: &str| -> Result<f64, String> {
            let pat = format!("\"{key}\"");
            let pos = text
                .find(&pat)
                .ok_or_else(|| format!("missing key {key}"))?;
            let after = &text[pos + pat.len()..];
            let colon = after.find(':').ok_or_else(|| format!("no colon for {key}"))?;
            let val_str = after[colon + 1..].trim_start();
            let end = val_str
                .find(|c: char| !c.is_ascii_digit() && c != '.' && c != '-' && c != 'e' && c != 'E')
                .unwrap_or(val_str.len());
            val_str[..end]
                .parse::<f64>()
                .map_err(|e| format!("bad f64 for {key}: {e}"))
        };
        let get_vec_u32 = |key: &str| -> Result<Vec<u32>, String> {
            let pat = format!("\"{key}\"");
            let pos = text
                .find(&pat)
                .ok_or_else(|| format!("missing key {key}"))?;
            let after = &text[pos + pat.len()..];
            let lb = after.find('[').ok_or_else(|| format!("no [ for {key}"))?;
            let rb = after[lb..].find(']').ok_or_else(|| format!("no ] for {key}"))?;
            let inner = &after[lb + 1..lb + rb];
            let mut out = Vec::new();
            for part in inner.split(',') {
                let s = part.trim();
                if !s.is_empty() {
                    out.push(
                        s.parse::<u32>()
                            .map_err(|e| format!("bad u32 in {key}: {e}"))?,
                    );
                }
            }
            Ok(out)
        };
        // Find per-panel seed offsets cleanly by slicing panel blocks
        let find_panel_offset = |panel_key: &str| -> Result<u64, String> {
            let pat = format!("\"{panel_key}\"");
            let pos = text
                .find(&pat)
                .ok_or_else(|| format!("missing {panel_key}"))?;
            let sub = &text[pos..];
            let off_pat = "\"seed_offset\"";
            let opos = sub
                .find(off_pat)
                .ok_or_else(|| format!("missing seed_offset in {panel_key}"))?;
            let after = &sub[opos + off_pat.len()..];
            let colon = after.find(':').ok_or_else(|| "no colon".to_string())?;
            let val_str = after[colon + 1..].trim_start();
            let end = val_str
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(val_str.len());
            val_str[..end]
                .parse::<u64>()
                .map_err(|e| format!("bad seed_offset: {e}"))
        };

        Ok(Self {
            seed_uint64: get_u64("seed_uint64")?,
            p1_alg_bits: get_vec_u32("algebraic_bit_sizes")?,
            p1_curves_per_bit: get_u64("curves_per_bit")? as usize,
            p1_alg_checks: get_u64("algebraic_checks_per_curve")? as usize,
            p1_fwd_bits: get_vec_u32("forward_dlp_bit_sizes")?,
            p1_fwd_curves_per_bit: get_u64("forward_dlp_curves_per_bit")? as usize,
            p1_fwd_targets: get_u64("forward_dlp_targets_per_curve")? as usize,
            p1_seed_offset: find_panel_offset("panel1")?,
            p2_smooth_samples: get_u64("smoothness_samples_per_curve")? as usize,
            p2_smooth_fb_frac: get_f64("smoothness_fb_fraction")?,
            p2_kummer_samples: get_u64("kummer_audit_samples_per_curve")? as usize,
            p2_ic_bits: get_vec_u32("live_ic_bit_sizes")?,
            p2_ic_curves_per_bit: get_u64("live_ic_curves_per_bit")? as usize,
            p2_ic_targets: get_u64("live_ic_targets_per_curve")? as usize,
            p2_classic_fb_coeff: get_f64("classic_fb_coeff")?,
            p2_opt_fb_frac: get_f64("opt_fb_fraction")?,
            p2_rho_walks: get_u64("rho_walks")? as usize,
            p2_seed_offset: find_panel_offset("panel2")?,
            p3_neg_bits: get_vec_u32("neg_quotient_bit_sizes")?,
            p3_neg_targets_per_bit: get_u64("neg_quotient_targets_per_bit")? as usize,
            p3_parity_checks: get_u64("parity_ladder_checks")? as usize,
            p3_microbench_steps: get_u64("microbench_steps")? as usize,
            p3_seed_offset: find_panel_offset("panel3")?,
        })
    }
}

// ============================================================================
// 2. Prime-Field & Number-Theoretic Primitives
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    let pu = u128::from(p);
    if s >= pu { (s - pu) as u64 } else { s as u64 }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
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

pub fn mod_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p), "mod_inv(0, {p})");
    // Extended Euclidean algorithm
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a % p);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 { t += i128::from(p); }
    t as u64
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn crt_u64(a1: u64, m1: u64, a2: u64, m2: u64) -> u64 {
    let inv = mod_inv(m1 % m2, m2);
    let diff = mod_sub(a2 % m2, a1 % m2, m2);
    let k = mod_mul(diff, inv, m2);
    a1 + m1 * k
}

pub fn legendre(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    if mod_pow(r, (p - 1) >> 1, p) == 1 { 1 } else { -1 }
}

pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(a, (p + 1) >> 2, p));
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
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, (q + 1) >> 1, p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while tmp != 1 {
            tmp = mod_mul(tmp, tmp, p);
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a % n, d, n);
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

pub fn largest_odd_prime_factor(mut n: u64) -> (u64, u64) {
    let orig = n;
    while n & 1 == 0 {
        n >>= 1;
    }
    let mut largest = 1u64;
    let mut d = 3u64;
    while d * d <= n {
        while n.is_multiple_of(d) {
            largest = d;
            n /= d;
        }
        d += 2;
    }
    if n > 1 {
        largest = n;
    }
    (largest, orig / largest)
}

// F_{p^2} = F_p[w]/(w^2 - d)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp2 {
    pub c0: u64,
    pub c1: u64,
}

impl Fp2 {
    #[inline]
    pub fn add(self, o: Self, p: u64) -> Self {
        Self { c0: mod_add(self.c0, o.c0, p), c1: mod_add(self.c1, o.c1, p) }
    }
    #[inline]
    pub fn sub(self, o: Self, p: u64) -> Self {
        Self { c0: mod_sub(self.c0, o.c0, p), c1: mod_sub(self.c1, o.c1, p) }
    }
    #[inline]
    pub fn mul(self, o: Self, d: u64, p: u64) -> Self {
        let a = mod_mul(self.c0, o.c0, p);
        let b = mod_mul(d, mod_mul(self.c1, o.c1, p), p);
        let c = mod_mul(self.c0, o.c1, p);
        let e = mod_mul(self.c1, o.c0, p);
        Self { c0: mod_add(a, b, p), c1: mod_add(c, e, p) }
    }
    #[inline]
    pub fn inv(self, d: u64, p: u64) -> Self {
        let n0 = mod_mul(self.c0, self.c0, p);
        let n1 = mod_mul(d, mod_mul(self.c1, self.c1, p), p);
        let den = mod_sub(n0, n1, p);
        let inv = mod_inv(den, p);
        Self { c0: mod_mul(self.c0, inv, p), c1: mod_mul(mod_neg(self.c1, p), inv, p) }
    }
}

// ============================================================================
// 3. Elliptic Curves E: y^2 = x^3 + a2*x^2 + a4*x + a6 & Montgomery Form
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPt {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EllipticCurve {
    pub p: u64,
    pub a2: u64,
    pub a4: u64,
    pub a6: u64,
}

impl EllipticCurve {
    #[inline]
    pub fn eval_rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let t = mod_add(x, self.a2, p);
        let t = mod_add(mod_mul(t, x, p), self.a4, p);
        mod_add(mod_mul(t, x, p), self.a6, p)
    }

    pub fn is_on_curve(&self, pt: EcPt) -> bool {
        match pt {
            EcPt::Inf => true,
            EcPt::Aff(x, y) => mod_mul(y, y, self.p) == self.eval_rhs(x),
        }
    }

    #[inline]
    pub fn neg(&self, pt: EcPt) -> EcPt {
        match pt {
            EcPt::Inf => EcPt::Inf,
            EcPt::Aff(x, y) => EcPt::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: EcPt, p2: EcPt) -> EcPt {
        let p = self.p;
        match (p1, p2) {
            (EcPt::Inf, q) => q,
            (q, EcPt::Inf) => q,
            (EcPt::Aff(x1, y1), EcPt::Aff(x2, y2)) => {
                let lam = if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPt::Inf;
                    }
                    let num = mod_add(
                        mod_add(mod_mul(3, mod_mul(x1, x1, p), p), mod_mul(mod_add(self.a2, self.a2, p), x1, p), p),
                        self.a4,
                        p,
                    );
                    let den = mod_add(y1, y1, p);
                    mod_mul(num, mod_inv(den, p), p)
                } else {
                    mod_mul(mod_sub(y2, y1, p), mod_inv(mod_sub(x2, x1, p), p), p)
                };
                let x3 = mod_sub(mod_sub(mod_sub(mod_mul(lam, lam, p), self.a2, p), x1, p), x2, p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                EcPt::Aff(x3, y3)
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: EcPt) -> EcPt {
        let mut acc = EcPt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn add_fp2(&self, p1: Option<(Fp2, Fp2)>, p2: Option<(Fp2, Fp2)>, d: u64) -> Option<(Fp2, Fp2)> {
        let p = self.p;
        let (x1, y1) = match p1 {
            None => return p2,
            Some(v) => v,
        };
        let (x2, y2) = match p2 {
            None => return p1,
            Some(v) => v,
        };
        let lam = if x1 == x2 {
            let ys = y1.add(y2, p);
            if ys.c0 == 0 && ys.c1 == 0 {
                return None;
            }
            let x1sq = x1.mul(x1, d, p);
            let two_a2 = mod_add(self.a2, self.a2, p);
            let num = Fp2 {
                c0: mod_add(mod_add(mod_mul(3, x1sq.c0, p), mod_mul(two_a2, x1.c0, p), p), self.a4, p),
                c1: mod_add(mod_mul(3, x1sq.c1, p), mod_mul(two_a2, x1.c1, p), p),
            };
            let den = Fp2 { c0: mod_add(y1.c0, y1.c0, p), c1: mod_add(y1.c1, y1.c1, p) };
            num.mul(den.inv(d, p), d, p)
        } else {
            y2.sub(y1, p).mul(x2.sub(x1, p).inv(d, p), d, p)
        };
        let x3 = lam
            .mul(lam, d, p)
            .sub(Fp2 { c0: self.a2, c1: 0 }, p)
            .sub(x1, p)
            .sub(x2, p);
        let y3 = lam.mul(x1.sub(x3, p), d, p).sub(y1, p);
        Some((x3, y3))
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> EcPt {
        loop {
            let x = rng.gen_range(self.p);
            if let Some(y) = mod_sqrt(self.eval_rhs(x), self.p) {
                let yy = if rng.next_u64() & 1 == 0 { y } else { mod_neg(y, self.p) };
                return EcPt::Aff(x, yy);
            }
        }
    }

    /// Exact #E(F_p) via BSGS on the Hasse interval (using optional known divisor `step_div`, e.g. 4).
    pub fn count_points(&self, step_div: u64, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        if p <= 2000 {
            let mut cnt = 1u64;
            for x in 0..p {
                let leg = legendre(self.eval_rhs(x), p);
                cnt = (cnt as i64 + 1 + i64::from(leg)) as u64;
            }
            return cnt;
        }
        let two_sqrt = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
        let lo = (p + 1).saturating_sub(two_sqrt);
        let hi = p + 1 + two_sqrt;
        // Collect candidates in [lo, hi] divisible by step_div that kill random points.
        let mut cands: Vec<u64> = Vec::new();
        for trial in 0..12 {
            let pt = self.random_point(rng);
            if trial == 0 {
                // BSGS for [m]pt == Inf with lo <= m <= hi, step_div | m
                let first_m = lo.div_ceil(step_div) * step_div;
                let n_steps = (hi - first_m) / step_div + 1;
                let baby = ((n_steps as f64).sqrt().ceil() as u64).max(1);
                let step_pt = self.mul(step_div, pt);
                let mut table: HashMap<EcPt, Vec<u64>> = HashMap::with_capacity(baby as usize * 2);
                let mut cur = EcPt::Inf;
                for j in 0..baby {
                    table.entry(cur).or_default().push(j);
                    cur = self.add(cur, step_pt);
                }
                let giant = self.mul(baby * step_div, pt);
                let mut gcur = self.mul(first_m, pt);
                for i in 0..=baby {
                    let target = self.neg(gcur);
                    if let Some(js) = table.get(&target) {
                        for &j in js {
                            let m = first_m + (i * baby + j) * step_div;
                            if m >= lo && m <= hi {
                                cands.push(m);
                            }
                        }
                    }
                    gcur = self.add(gcur, giant);
                }
                cands.sort_unstable();
                cands.dedup();
            } else {
                cands.retain(|&m| self.mul(m, pt) == EcPt::Inf);
            }
            if cands.len() == 1 {
                return cands[0];
            }
        }
        // Fallback exact Legendre count if multiple candidates survive (rare, small prime)
        let mut cnt = 1u64;
        for x in 0..p {
            let leg = legendre(self.eval_rhs(x), p);
            cnt = (cnt as i64 + 1 + i64::from(leg)) as u64;
        }
        cnt
    }
}

// ============================================================================
// 4. Projective Montgomery x-Only & Short-Weierstrass Jacobian Arithmetic
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub muls: u64,
    pub sqs: u64,
    pub adds: u64,
}

impl OpCounter {
    pub const fn new() -> Self {
        Self { muls: 0, sqs: 0, adds: 0 }
    }
    #[inline]
    pub fn total_mul_sq(&self) -> u64 {
        self.muls + self.sqs
    }
}

/// Montgomery curve B*y^2 = x^3 + A*x^2 + x isomorphic to E1: v^2 = (u-r1)(u-r2)(u-r3)
/// via u = r_anchor + beta * x_M.
#[derive(Clone, Copy, Debug)]
pub struct MontgomeryModel {
    pub p: u64,
    pub a_coeff: u64,
    pub a24: u64,
    pub r_anchor: u64,
    pub inv_beta: u64,
}

impl MontgomeryModel {
    pub fn from_roots(r1: u64, r2: u64, r3: u64, p: u64) -> Option<Self> {
        let roots = [r1, r2, r3];
        for i in 0..3 {
            let ra = roots[i];
            let d1 = mod_sub(roots[(i + 1) % 3], ra, p);
            let d2 = mod_sub(roots[(i + 2) % 3], ra, p);
            let alpha = mod_mul(d1, d2, p);
            if let Some(beta) = mod_sqrt(alpha, p) {
                if beta == 0 {
                    continue;
                }
                let inv_beta = mod_inv(beta, p);
                let a_coeff = mod_mul(mod_neg(mod_add(d1, d2, p), p), inv_beta, p);
                let a24 = mod_mul(mod_add(a_coeff, 2, p), mod_inv(4, p), p);
                return Some(Self { p, a_coeff, a24, r_anchor: ra, inv_beta });
            }
        }
        None
    }

    #[inline]
    pub fn to_mont_x(&self, pt: EcPt) -> (u64, u64) {
        match pt {
            EcPt::Inf => (1, 0),
            EcPt::Aff(u, _) => (mod_mul(mod_sub(u, self.r_anchor, self.p), self.inv_beta, self.p), 1),
        }
    }

    #[inline]
    pub fn proj_eq(&self, a: (u64, u64), b: (u64, u64)) -> bool {
        if a.1 == 0 && b.1 == 0 {
            return true;
        }
        mod_mul(a.0, b.1, self.p) == mod_mul(b.0, a.1, self.p)
    }

    /// Montgomery xDBL: 2M + 2S + 1*a24 = 5 mul+sq, 4 add/sub
    #[inline]
    pub fn xdbl(&self, pt: (u64, u64), ops: &mut OpCounter) -> (u64, u64) {
        let p = self.p;
        let t1 = mod_add(pt.0, pt.1, p);
        let t2 = mod_sub(pt.0, pt.1, p);
        let sq1 = mod_mul(t1, t1, p);
        let sq2 = mod_mul(t2, t2, p);
        let diff = mod_sub(sq1, sq2, p);
        let x2 = mod_mul(sq1, sq2, p);
        let z2 = mod_mul(diff, mod_add(sq2, mod_mul(self.a24, diff, p), p), p);
        ops.muls += 3;
        ops.sqs += 2;
        ops.adds += 4;
        (x2, z2)
    }

    /// Montgomery xADD with normalized diff (Z_diff = 1): 3M + 2S = 5 mul+sq, 6 add/sub
    #[inline]
    pub fn xadd_norm(&self, p1: (u64, u64), p2: (u64, u64), x_diff: u64, ops: &mut OpCounter) -> (u64, u64) {
        let p = self.p;
        let a = mod_add(p1.0, p1.1, p);
        let b = mod_sub(p1.0, p1.1, p);
        let c = mod_add(p2.0, p2.1, p);
        let d = mod_sub(p2.0, p2.1, p);
        let da = mod_mul(d, a, p);
        let cb = mod_mul(c, b, p);
        let s = mod_add(da, cb, p);
        let df = mod_sub(da, cb, p);
        let x3 = mod_mul(s, s, p);
        let z3 = mod_mul(x_diff, mod_mul(df, df, p), p);
        ops.muls += 3;
        ops.sqs += 2;
        ops.adds += 6;
        (x3, z3)
    }

    /// Combined Montgomery xDBLADD (normalized diff Z_diff=1): 5M + 4S + 1*a24 = 10 mul+sq, 8 add/sub
    #[inline]
    pub fn xdbladd_norm(
        &self,
        p1: (u64, u64),
        p2: (u64, u64),
        x_diff: u64,
        ops: &mut OpCounter,
    ) -> ((u64, u64), (u64, u64)) {
        let p = self.p;
        let a = mod_add(p1.0, p1.1, p);
        let b = mod_sub(p1.0, p1.1, p);
        let c = mod_add(p2.0, p2.1, p);
        let d = mod_sub(p2.0, p2.1, p);
        let aa = mod_mul(a, a, p);
        let bb = mod_mul(b, b, p);
        let e = mod_sub(aa, bb, p);
        let da = mod_mul(d, a, p);
        let cb = mod_mul(c, b, p);
        let s = mod_add(da, cb, p);
        let df = mod_sub(da, cb, p);
        let x_add = mod_mul(s, s, p);
        let z_add = mod_mul(x_diff, mod_mul(df, df, p), p);
        let x_dbl = mod_mul(aa, bb, p);
        let z_dbl = mod_mul(e, mod_add(bb, mod_mul(self.a24, e, p), p), p);
        ops.muls += 6;
        ops.sqs += 4;
        ops.adds += 8;
        ((x_dbl, z_dbl), (x_add, z_add))
    }

    pub fn ladder(&self, k: u64, pt: EcPt, ops: &mut OpCounter) -> (u64, u64) {
        if k == 0 || pt == EcPt::Inf {
            return (1, 0);
        }
        let (x_base, z_base) = self.to_mont_x(pt);
        debug_assert_eq!(z_base, 1);
        let mut r0 = (1u64, 0u64);
        let mut r1 = (x_base, 1u64);
        let top = 64 - k.leading_zeros();
        for bit in (0..top).rev() {
            if (k >> bit) & 1 == 0 {
                let (d, a) = self.xdbladd_norm(r0, r1, x_base, ops);
                r0 = d;
                r1 = a;
            } else {
                let (d, a) = self.xdbladd_norm(r1, r0, x_base, ops);
                r1 = d;
                r0 = a;
            }
        }
        r0
    }
}

/// Short Weierstrass curve y^2 = x^3 + a*x + b (from E1 via x_sw = u + a2/3) for exact
/// inversion-free Jacobian mixed-addition r-adding walk steps (7M + 4S = 11 mul+sq).
#[derive(Clone, Copy, Debug)]
pub struct ShortWeierstrass {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub shift: u64, // x_sw = u + shift
}

impl ShortWeierstrass {
    pub fn from_ec(e: &EllipticCurve) -> Self {
        let p = e.p;
        let inv3 = mod_inv(3, p);
        let shift = mod_mul(e.a2, inv3, p);
        // u = x_sw - shift
        let s2 = mod_mul(shift, shift, p);
        let a = mod_sub(e.a4, mod_mul(3, s2, p), p);
        let b = mod_add(
            mod_sub(mod_mul(2, mod_mul(s2, shift, p), p), mod_mul(e.a4, shift, p), p),
            e.a6,
            p,
        );
        Self { p, a, b, shift }
    }

    #[inline]
    pub fn to_sw(&self, pt: EcPt) -> (u64, u64, u64) {
        match pt {
            EcPt::Inf => (1, 1, 0),
            EcPt::Aff(u, v) => (mod_add(u, self.shift, self.p), v, 1),
        }
    }

    #[inline]
    pub fn to_ec(&self, j: (u64, u64, u64)) -> EcPt {
        if j.2 == 0 {
            return EcPt::Inf;
        }
        let p = self.p;
        let iz = mod_inv(j.2, p);
        let iz2 = mod_mul(iz, iz, p);
        let iz3 = mod_mul(iz2, iz, p);
        let x_sw = mod_mul(j.0, iz2, p);
        let y = mod_mul(j.1, iz3, p);
        EcPt::Aff(mod_sub(x_sw, self.shift, p), y)
    }

    /// Standard Jacobian + Affine mixed addition (`madd-2007-bl`): 7M + 4S = 11 mul+sq
    #[inline]
    pub fn madd(&self, p1: (u64, u64, u64), q_aff: (u64, u64), ops: &mut OpCounter) -> (u64, u64, u64) {
        let p = self.p;
        if p1.2 == 0 {
            return (q_aff.0, q_aff.1, 1);
        }
        let z1z1 = mod_mul(p1.2, p1.2, p); // S
        let u2 = mod_mul(q_aff.0, z1z1, p); // M
        let s2 = mod_mul(q_aff.1, mod_mul(p1.2, z1z1, p), p); // 2M
        let h = mod_sub(u2, p1.0, p);
        let hh = mod_mul(h, h, p); // S
        let i = mod_add(mod_add(hh, hh, p), mod_add(hh, hh, p), p); // 4*HH
        let j = mod_mul(h, i, p); // M
        let diff_s = mod_sub(s2, p1.1, p);
        let r = mod_add(diff_s, diff_s, p);
        if h == 0 {
            if diff_s == 0 {
                // rare doubling fallback
                let ec_p = self.to_ec(p1);
                let ec_q = EcPt::Aff(mod_sub(q_aff.0, self.shift, p), q_aff.1);
                let e = EllipticCurve {
                    p,
                    a2: mod_mul(3, self.shift, p),
                    a4: mod_add(self.a, mod_mul(3, mod_mul(self.shift, self.shift, p), p), p),
                    a6: 0,
                };
                let _ = e;
                // Direct short-Weierstrass affine double
                let x = match ec_p { EcPt::Aff(u, _) => mod_add(u, self.shift, p), EcPt::Inf => return (1, 1, 0) };
                let y = match ec_p { EcPt::Aff(_, v) => v, EcPt::Inf => return (1, 1, 0) };
                if y == 0 { return (1, 1, 0); }
                let lam = mod_mul(mod_add(mod_mul(3, mod_mul(x, x, p), p), self.a, p), mod_inv(mod_add(y, y, p), p), p);
                let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x, x, p), p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, p), p), y, p);
                let _ = ec_q;
                return (x3, y3, 1);
            }
            return (1, 1, 0);
        }
        let v = mod_mul(p1.0, i, p); // M
        let x3 = mod_sub(mod_sub(mod_mul(r, r, p), j, p), mod_add(v, v, p), p); // S
        let y3 = mod_sub(
            mod_mul(r, mod_sub(v, x3, p), p), // M
            mod_add(mod_mul(p1.1, j, p), mod_mul(p1.1, j, p), p), // M (reusing y1*j)
            p,
        );
        let z1h = mod_add(p1.2, h, p);
        let z3 = mod_sub(mod_sub(mod_mul(z1h, z1h, p), z1z1, p), hh, p); // S
        ops.muls += 7;
        ops.sqs += 4;
        ops.adds += 11;
        (x3, y3, z3)
    }
}

// ============================================================================
// 5. Stack-Allocated Polynomials & Exact Cantor Arithmetic on Monic Quintic C5
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Poly {
    pub len: usize,
    pub c: [u64; 10],
}

impl Poly {
    pub const fn zero() -> Self {
        Self { len: 0, c: [0; 10] }
    }
    pub fn from_slice(s: &[u64]) -> Self {
        let mut p = Self::zero();
        for (i, &v) in s.iter().enumerate() {
            p.c[i] = v;
        }
        p.len = s.len();
        p.trim();
        p
    }
    #[inline]
    pub fn trim(&mut self) {
        while self.len > 0 && self.c[self.len - 1] == 0 {
            self.len -= 1;
        }
    }
    #[inline]
    pub fn deg(&self) -> isize {
        self.len as isize - 1
    }
    pub fn eval(&self, x: u64, p: u64) -> u64 {
        let mut acc = 0u64;
        for i in (0..self.len).rev() {
            acc = mod_add(mod_mul(acc, x, p), self.c[i], p);
        }
        acc
    }
    pub fn add(&self, o: &Self, p: u64) -> Self {
        let n = self.len.max(o.len);
        let mut out = Self::zero();
        out.len = n;
        for i in 0..n {
            let a = if i < self.len { self.c[i] } else { 0 };
            let b = if i < o.len { o.c[i] } else { 0 };
            out.c[i] = mod_add(a, b, p);
        }
        out.trim();
        out
    }
    pub fn sub(&self, o: &Self, p: u64) -> Self {
        let n = self.len.max(o.len);
        let mut out = Self::zero();
        out.len = n;
        for i in 0..n {
            let a = if i < self.len { self.c[i] } else { 0 };
            let b = if i < o.len { o.c[i] } else { 0 };
            out.c[i] = mod_sub(a, b, p);
        }
        out.trim();
        out
    }
    pub fn neg(&self, p: u64) -> Self {
        let mut out = Self::zero();
        out.len = self.len;
        for i in 0..self.len {
            out.c[i] = mod_neg(self.c[i], p);
        }
        out.trim();
        out
    }
    pub fn mul(&self, o: &Self, p: u64) -> Self {
        if self.len == 0 || o.len == 0 {
            return Self::zero();
        }
        let mut out = Self::zero();
        out.len = self.len + o.len - 1;
        for i in 0..self.len {
            let ai = self.c[i];
            if ai == 0 {
                continue;
            }
            for j in 0..o.len {
                out.c[i + j] = mod_add(out.c[i + j], mod_mul(ai, o.c[j], p), p);
            }
        }
        out.trim();
        out
    }
    pub fn scale(&self, s: u64, p: u64) -> Self {
        if s == 0 {
            return Self::zero();
        }
        let mut out = Self::zero();
        out.len = self.len;
        for i in 0..self.len {
            out.c[i] = mod_mul(self.c[i], s, p);
        }
        out.trim();
        out
    }
    pub fn divmod(&self, b: &Self, p: u64) -> (Self, Self) {
        let mut a = *self;
        a.trim();
        debug_assert!(b.len > 0);
        let inv_lc = mod_inv(b.c[b.len - 1], p);
        let mut q = Self::zero();
        if a.len >= b.len {
            q.len = a.len - b.len + 1;
        }
        while a.len >= b.len {
            let diff = a.len - b.len;
            let coef = mod_mul(a.c[a.len - 1], inv_lc, p);
            q.c[diff] = coef;
            for i in 0..b.len {
                a.c[diff + i] = mod_sub(a.c[diff + i], mod_mul(coef, b.c[i], p), p);
            }
            a.trim();
        }
        q.trim();
        (q, a)
    }
    pub fn xgcd(a: &Self, b: &Self, p: u64) -> (Self, Self, Self) {
        let mut r0 = *a;
        let mut r1 = *b;
        let mut s0 = Poly::from_slice(&[1]);
        let mut s1 = Poly::zero();
        let mut t0 = Poly::zero();
        let mut t1 = Poly::from_slice(&[1]);
        while r1.len > 0 {
            let (q, r2) = r0.divmod(&r1, p);
            let s2 = s0.sub(&q.mul(&s1, p), p);
            let t2 = t0.sub(&q.mul(&t1, p), p);
            r0 = r1;
            r1 = r2;
            s0 = s1;
            s1 = s2;
            t0 = t1;
            t1 = t2;
        }
        if r0.len == 0 {
            return (Poly::zero(), Poly::zero(), Poly::zero());
        }
        let inv_lc = mod_inv(r0.c[r0.len - 1], p);
        (r0.scale(inv_lc, p), s0.scale(inv_lc, p), t0.scale(inv_lc, p))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Divisor {
    pub u: Poly,
    pub v: Poly,
}

impl Divisor {
    pub fn identity() -> Self {
        Self { u: Poly::from_slice(&[1]), v: Poly::zero() }
    }
    pub fn neg(&self, p: u64) -> Self {
        Self { u: self.u, v: self.v.neg(p) }
    }
}

pub fn cantor_add(d1: &Divisor, d2: &Divisor, f: &Poly, p: u64) -> Divisor {
    let (g1, e1, e2) = Poly::xgcd(&d1.u, &d2.u, p);
    let (d, c1, c2) = Poly::xgcd(&g1, &d1.v.add(&d2.v, p), p);
    let s1 = c1.mul(&e1, p);
    let s2 = c1.mul(&e2, p);
    let s3 = c2;
    let d_sq = d.mul(&d, p);
    let (mut u, rem) = d1.u.mul(&d2.u, p).divmod(&d_sq, p);
    debug_assert_eq!(rem.len, 0);
    let t1 = s1.mul(&d1.u, p).mul(&d2.v, p);
    let t2 = s2.mul(&d2.u, p).mul(&d1.v, p);
    let t3 = s3.mul(&d1.v.mul(&d2.v, p).add(f, p), p);
    let (v_div, rem2) = t1.add(&t2, p).add(&t3, p).divmod(&d, p);
    debug_assert_eq!(rem2.len, 0);
    let (_, mut v) = v_div.divmod(&u, p);
    while u.deg() > 2 {
        let (mut u_new, rem3) = f.sub(&v.mul(&v, p), p).divmod(&u, p);
        debug_assert_eq!(rem3.len, 0);
        let inv_lc = mod_inv(u_new.c[u_new.len - 1], p);
        u_new = u_new.scale(inv_lc, p);
        let (_, v_new) = v.neg(p).divmod(&u_new, p);
        u = u_new;
        v = v_new;
    }
    let inv_lc = mod_inv(u.c[u.len - 1], p);
    u = u.scale(inv_lc, p);
    let (_, v_red) = v.divmod(&u, p);
    Divisor { u, v: v_red }
}

pub fn cantor_mul(mut k: u64, mut base: Divisor, f: &Poly, p: u64) -> Divisor {
    let mut acc = Divisor::identity();
    while k > 0 {
        if k & 1 == 1 {
            acc = cantor_add(&acc, &base, f, p);
        }
        base = cantor_add(&base, &base, f, p);
        k >>= 1;
    }
    acc
}

// ============================================================================
// 6. Explicit (2,2)-Richelot-Split Curve C5, Cassels-Flynn & Gaudry Kummer
// ============================================================================

#[derive(Clone, Debug)]
pub struct GaudryKummer {
    pub p: u64,
    pub trope_rows: [[u64; 4]; 4], // 4 Göpel tropes (already scaled by s_i)
    pub a2: u64,
    pub b2: u64,
    pub c2: u64,
    pub d2: u64,
    pub cap_a: u64,
    pub cap_b: u64,
    pub cap_c: u64,
    pub cap_d: u64,
    // Precomputed projective weights (scaled so weight_0 = 1 -> 3M per stage!)
    pub dual_w: [u64; 4], // [1, A/B, A/C, A/D]
    pub prim_w: [u64; 4], // [1, a2/b2, a2/c2, a2/d2]
    pub f_q: u64,
    pub g_q: u64,
    pub h_q: u64,
    pub four_e2: u64,
}

#[inline]
pub fn hadamard4(v: [u64; 4], p: u64) -> [u64; 4] {
    let t1 = mod_add(v[0], v[1], p);
    let t2 = mod_sub(v[0], v[1], p);
    let t3 = mod_add(v[2], v[3], p);
    let t4 = mod_sub(v[2], v[3], p);
    [
        mod_add(t1, t3, p),
        mod_sub(t1, t3, p),
        mod_add(t2, t4, p),
        mod_sub(t2, t4, p),
    ]
}

impl GaudryKummer {
    #[inline]
    pub fn from_cf(&self, k: [u64; 4]) -> [u64; 4] {
        let p = self.p;
        let mut out = [0u64; 4];
        for (slot, r) in out.iter_mut().zip(self.trope_rows.iter()) {
            let mut acc = mod_mul(r[0], k[0], p);
            acc = mod_add(acc, mod_mul(r[1], k[1], p), p);
            acc = mod_add(acc, mod_mul(r[2], k[2], p), p);
            acc = mod_add(acc, mod_mul(r[3], k[3], p), p);
            *slot = acc;
        }
        out
    }

    pub fn eval_quartic(&self, pt: [u64; 4]) -> u64 {
        let p = self.p;
        let [x, y, z, t] = pt;
        let s2 = mod_add(
            mod_add(mod_mul(x, x, p), mod_mul(y, y, p), p),
            mod_add(mod_mul(z, z, p), mod_mul(t, t, p), p),
            p,
        );
        let tf = mod_mul(self.f_q, mod_add(mod_mul(x, t, p), mod_mul(y, z, p), p), p);
        let tg = mod_mul(self.g_q, mod_add(mod_mul(x, z, p), mod_mul(y, t, p), p), p);
        let th = mod_mul(self.h_q, mod_add(mod_mul(x, y, p), mod_mul(z, t, p), p), p);
        let lhs = mod_sub(mod_sub(mod_sub(s2, tf, p), tg, p), th, p);
        let xyzt = mod_mul(mod_mul(x, y, p), mod_mul(z, t, p), p);
        mod_sub(mod_mul(lhs, lhs, p), mod_mul(self.four_e2, xyzt, p), p)
    }

    pub fn proj_eq(&self, a: [u64; 4], b: [u64; 4]) -> bool {
        let p = self.p;
        for i in 0..4 {
            if a[i] != 0 {
                if b[i] == 0 {
                    return false;
                }
                let lam = mod_mul(b[i], mod_inv(a[i], p), p);
                return (0..4).all(|j| mod_mul(a[j], lam, p) == b[j]);
            }
        }
        b == [0; 4]
    }

    /// Precompute normalized inverse weights [1, pmq[0]/pmq[1], pmq[0]/pmq[2], pmq[0]/pmq[3]]
    pub fn precompute_diff(&self, pmq: [u64; 4]) -> Option<[u64; 4]> {
        if pmq.contains(&0) {
            return None;
        }
        let p = self.p;
        Some([
            1,
            mod_mul(pmq[0], mod_inv(pmq[1], p), p),
            mod_mul(pmq[0], mod_inv(pmq[2], p), p),
            mod_mul(pmq[0], mod_inv(pmq[3], p), p),
        ])
    }

    /// Gaudry Squared Kummer xDBL: 6M + 8S = 14 mul+sq, 16 add/sub
    #[inline]
    pub fn xdbl(&self, pt: [u64; 4], ops: &mut OpCounter) -> [u64; 4] {
        let p = self.p;
        let h1 = hadamard4(pt, p); // 8 adds
        let s1 = [
            mod_mul(h1[0], h1[0], p),
            mod_mul(mod_mul(h1[1], h1[1], p), self.dual_w[1], p),
            mod_mul(mod_mul(h1[2], h1[2], p), self.dual_w[2], p),
            mod_mul(mod_mul(h1[3], h1[3], p), self.dual_w[3], p),
        ]; // 4S + 3M
        let h2 = hadamard4(s1, p); // 8 adds
        let out = [
            mod_mul(h2[0], h2[0], p),
            mod_mul(mod_mul(h2[1], h2[1], p), self.prim_w[1], p),
            mod_mul(mod_mul(h2[2], h2[2], p), self.prim_w[2], p),
            mod_mul(mod_mul(h2[3], h2[3], p), self.prim_w[3], p),
        ]; // 4S + 3M
        ops.muls += 6;
        ops.sqs += 8;
        ops.adds += 16;
        out
    }

    /// Gaudry Squared Kummer xADD (precomputed diff weights): 10M + 4S = 14 mul+sq, 24 add/sub
    #[inline]
    pub fn xadd_precomp(
        &self,
        p1: [u64; 4],
        p2: [u64; 4],
        diff_w: [u64; 4],
        ops: &mut OpCounter,
    ) -> [u64; 4] {
        let p = self.p;
        let hp = hadamard4(p1, p);
        let hq = hadamard4(p2, p);
        let r = [
            mod_mul(hp[0], hq[0], p),
            mod_mul(mod_mul(hp[1], hq[1], p), self.dual_w[1], p),
            mod_mul(mod_mul(hp[2], hq[2], p), self.dual_w[2], p),
            mod_mul(mod_mul(hp[3], hq[3], p), self.dual_w[3], p),
        ]; // 7M
        let u = hadamard4(r, p);
        let out = [
            mod_mul(u[0], u[0], p),
            mod_mul(mod_mul(u[1], u[1], p), diff_w[1], p),
            mod_mul(mod_mul(u[2], u[2], p), diff_w[2], p),
            mod_mul(mod_mul(u[3], u[3], p), diff_w[3], p),
        ]; // 4S + 3M
        ops.muls += 10;
        ops.sqs += 4;
        ops.adds += 24;
        out
    }

    /// Combined Gaudry Squared Kummer xDBLADD (shares H(p1)!): 16M + 12S = 28 mul+sq, 32 add/sub
    #[inline]
    pub fn xdbladd_precomp(
        &self,
        p1: [u64; 4],
        p2: [u64; 4],
        diff_w: [u64; 4],
        ops: &mut OpCounter,
    ) -> ([u64; 4], [u64; 4]) {
        let p = self.p;
        let hp = hadamard4(p1, p);
        let hq = hadamard4(p2, p);
        // xDBL branch
        let s1 = [
            mod_mul(hp[0], hp[0], p),
            mod_mul(mod_mul(hp[1], hp[1], p), self.dual_w[1], p),
            mod_mul(mod_mul(hp[2], hp[2], p), self.dual_w[2], p),
            mod_mul(mod_mul(hp[3], hp[3], p), self.dual_w[3], p),
        ];
        let h2d = hadamard4(s1, p);
        let dbl = [
            mod_mul(h2d[0], h2d[0], p),
            mod_mul(mod_mul(h2d[1], h2d[1], p), self.prim_w[1], p),
            mod_mul(mod_mul(h2d[2], h2d[2], p), self.prim_w[2], p),
            mod_mul(mod_mul(h2d[3], h2d[3], p), self.prim_w[3], p),
        ];
        // xADD branch
        let r = [
            mod_mul(hp[0], hq[0], p),
            mod_mul(mod_mul(hp[1], hq[1], p), self.dual_w[1], p),
            mod_mul(mod_mul(hp[2], hq[2], p), self.dual_w[2], p),
            mod_mul(mod_mul(hp[3], hq[3], p), self.dual_w[3], p),
        ];
        let h2a = hadamard4(r, p);
        let add = [
            mod_mul(h2a[0], h2a[0], p),
            mod_mul(mod_mul(h2a[1], h2a[1], p), diff_w[1], p),
            mod_mul(mod_mul(h2a[2], h2a[2], p), diff_w[2], p),
            mod_mul(mod_mul(h2a[3], h2a[3], p), diff_w[3], p),
        ];
        ops.muls += 16;
        ops.sqs += 12;
        ops.adds += 32;
        (dbl, add)
    }

    pub fn ladder(&self, k: u64, base: [u64; 4], ops: &mut OpCounter) -> Option<[u64; 4]> {
        if k == 0 {
            return Some([self.a2, self.b2, self.c2, self.d2]);
        }
        let diff_w = self.precompute_diff(base)?;
        let mut r0 = [self.a2, self.b2, self.c2, self.d2];
        let mut r1 = base;
        let top = 64 - k.leading_zeros();
        for bit in (0..top).rev() {
            if (k >> bit) & 1 == 0 {
                let (d, a) = self.xdbladd_precomp(r0, r1, diff_w, ops);
                r0 = d;
                r1 = a;
            } else {
                let (d, a) = self.xdbladd_precomp(r1, r0, diff_w, ops);
                r1 = d;
                r0 = a;
            }
        }
        Some(r0)
    }
}

#[derive(Clone, Debug)]
pub struct SplitGenus2 {
    pub p: u64,
    pub bits: u32,
    pub e1_param: u64,
    pub e2_param: u64,
    pub e3_param: u64,
    pub c_scale: u64,
    pub k2_scale: u64,
    pub f_c5: Poly,
    pub roots5: [u64; 5],
    pub ec1: EllipticCurve,
    pub ec2: EllipticCurve,
    pub e1_t_inf: EcPt, // (c*a3, 0)
    pub e2_t_inf: EcPt, // (k2/a3, 0)
    pub ord_e1: u64,
    pub ord_e2: u64,
    pub r1: u64,
    pub r2: u64,
    pub g1: EcPt,
    pub g2: EcPt,
    pub mont1: MontgomeryModel,
    pub sw1: ShortWeierstrass,
    pub nodes_div: [Divisor; 16],
    pub nodes_cf: [[u64; 4]; 16],
    pub tropes: [[u64; 4]; 16],
    pub gaudry: GaudryKummer,
}

impl SplitGenus2 {
    pub fn try_build(p: u64, bits: u32, e1: u64, e2: u64, e3: u64, rng: &mut SplitMix64) -> Option<Self> {
        let a1 = mod_mul(e1, e1, p);
        let a2 = mod_mul(e2, e2, p);
        let a3 = mod_mul(e3, e3, p);
        if a1 == 0 || a2 == 0 || a3 == 0 || a1 == a2 || a1 == a3 || a2 == a3 {
            return None;
        }
        let lc_base = mod_mul(
            mod_add(e3, e3, p),
            mod_mul(mod_sub(a3, a1, p), mod_sub(a3, a2, p), p),
            p,
        );
        if lc_base == 0 {
            return None;
        }
        let c_scale = mod_inv(lc_base, p);
        let f1_p = Poly::from_slice(&[1, mod_add(e3, e3, p)]);
        let f2_p = Poly::from_slice(&[1, mod_add(e3, e3, p), mod_sub(a3, a1, p)]);
        let f3_p = Poly::from_slice(&[1, mod_add(e3, e3, p), mod_sub(a3, a2, p)]);
        let f_c5 = Poly::from_slice(&[c_scale])
            .mul(&f1_p, p)
            .mul(&f2_p, p)
            .mul(&f3_p, p);
        if f_c5.deg() != 5 || f_c5.c[5] != 1 {
            return None;
        }

        let r1_root = mod_mul(c_scale, a1, p);
        let r2_root = mod_mul(c_scale, a2, p);
        let r3_root = mod_mul(c_scale, a3, p);
        let mont1 = MontgomeryModel::from_roots(r1_root, r2_root, r3_root, p)?;

        let ec1 = EllipticCurve {
            p,
            a2: mod_neg(mod_add(mod_add(r1_root, r2_root, p), r3_root, p), p),
            a4: mod_add(
                mod_add(mod_mul(r1_root, r2_root, p), mod_mul(r2_root, r3_root, p), p),
                mod_mul(r3_root, r1_root, p),
                p,
            ),
            a6: mod_neg(mod_mul(mod_mul(r1_root, r2_root, p), r3_root, p), p),
        };
        let k2_scale = mod_neg(mod_mul(c_scale, mod_mul(a1, mod_mul(a2, a3, p), p), p), p);
        let s1_root = mod_mul(k2_scale, mod_inv(a1, p), p);
        let s2_root = mod_mul(k2_scale, mod_inv(a2, p), p);
        let s3_root = mod_mul(k2_scale, mod_inv(a3, p), p);
        let ec2 = EllipticCurve {
            p,
            a2: mod_neg(mod_add(mod_add(s1_root, s2_root, p), s3_root, p), p),
            a4: mod_add(
                mod_add(mod_mul(s1_root, s2_root, p), mod_mul(s2_root, s3_root, p), p),
                mod_mul(s3_root, s1_root, p),
                p,
            ),
            a6: mod_neg(mod_mul(mod_mul(s1_root, s2_root, p), s3_root, p), p),
        };

        // Check curve orders and large distinct odd prime subgroups r1, r2 (cofactor <= 8 for tight r ~ p scaling)
        let ord_e1 = ec1.count_points(4, rng);
        let (r1, cof1) = largest_odd_prime_factor(ord_e1);
        if cof1 > 8 || r1 < 17 || !is_prime_u64(r1) {
            return None;
        }
        let ord_e2 = ec2.count_points(4, rng);
        let (r2, cof2) = largest_odd_prime_factor(ord_e2);
        if cof2 > 8 || r2 < 17 || r2 == r1 || !is_prime_u64(r2) {
            return None;
        }

        // Find generators G1 of order r1 and G2 of order r2
        let mut g1 = EcPt::Inf;
        for _ in 0..64 {
            let pt = ec1.random_point(rng);
            let cand = ec1.mul(cof1, pt);
            if cand != EcPt::Inf && ec1.mul(r1, cand) == EcPt::Inf {
                g1 = cand;
                break;
            }
        }
        if g1 == EcPt::Inf {
            return None;
        }
        let mut g2 = EcPt::Inf;
        for _ in 0..64 {
            let pt = ec2.random_point(rng);
            let cand = ec2.mul(cof2, pt);
            if cand != EcPt::Inf && ec2.mul(r2, cand) == EcPt::Inf {
                g2 = cand;
                break;
            }
        }
        if g2 == EcPt::Inf {
            return None;
        }

        // 5 finite Weierstrass roots of f_c5
        let roots5 = [
            mod_inv(mod_sub(mod_neg(e3, p), e3, p), p),
            mod_inv(mod_sub(e1, e3, p), p),
            mod_inv(mod_sub(mod_neg(e1, p), e3, p), p),
            mod_inv(mod_sub(e2, e3, p), p),
            mod_inv(mod_sub(mod_neg(e2, p), e3, p), p),
        ];

        // 16 nodes (Jac[2]) and 16 Cassels-Flynn tropes
        let mut nodes_div = [Divisor::identity(); 16];
        let mut idx = 1usize;
        for &w in &roots5 {
            nodes_div[idx] = Divisor { u: Poly::from_slice(&[mod_neg(w, p), 1]), v: Poly::zero() };
            idx += 1;
        }
        for i in 0..5 {
            for j in (i + 1)..5 {
                let wi = roots5[i];
                let wj = roots5[j];
                nodes_div[idx] = Divisor {
                    u: Poly::from_slice(&[mod_mul(wi, wj, p), mod_neg(mod_add(wi, wj, p), p), 1]),
                    v: Poly::zero(),
                };
                idx += 1;
            }
        }
        let mut nodes_cf = [[0u64; 4]; 16];
        for i in 0..16 {
            nodes_cf[i] = mumford_to_cf_raw(&nodes_div[i], &f_c5, p);
        }

        let mut tropes = [[0u64; 4]; 16];
        tropes[0] = [1, 0, 0, 0];
        for i in 0..5 {
            let w = roots5[i];
            tropes[1 + i] = [mod_mul(w, w, p), mod_neg(w, p), 1, 0];
        }
        let mut tidx = 6usize;
        for i in 0..5 {
            for j in (i + 1)..5 {
                let wi = roots5[i];
                let wj = roots5[j];
                let b0 = mod_mul(wi, wj, p);
                let b1 = mod_neg(mod_add(wi, wj, p), p);
                let d_ij = Divisor { u: Poly::from_slice(&[b0, b1, 1]), v: Poly::zero() };
                let k_ij = mumford_to_cf_raw(&d_ij, &f_c5, p);
                tropes[tidx] = [mod_neg(k_ij[3], p), b0, b1, 1];
                tidx += 1;
            }
        }

        // Find F_p-rational Göpel tetrad among the 10 pair-tropes (indices 6..16)
        let gaudry = build_gaudry_kummer(p, &nodes_cf, &tropes)?;
        let sw1 = ShortWeierstrass::from_ec(&ec1);

        Some(Self {
            p,
            bits,
            e1_param: e1,
            e2_param: e2,
            e3_param: e3,
            c_scale,
            k2_scale,
            f_c5,
            roots5,
            ec1,
            ec2,
            e1_t_inf: EcPt::Aff(r3_root, 0),
            e2_t_inf: EcPt::Aff(s3_root, 0),
            ord_e1,
            ord_e2,
            r1,
            r2,
            g1,
            g2,
            mont1,
            sw1,
            nodes_div,
            nodes_cf,
            tropes,
            gaudry,
        })
    }

    pub fn mumford_to_cf(&self, d: &Divisor) -> [u64; 4] {
        mumford_to_cf_raw(d, &self.f_c5, self.p)
    }

    pub fn cf_quartic(&self, k: [u64; 4]) -> u64 {
        let p = self.p;
        let f0 = self.f_c5.c[0];
        let f1 = self.f_c5.c[1];
        let f2 = self.f_c5.c[2];
        let f3 = self.f_c5.c[3];
        let f4 = self.f_c5.c[4];
        let f5 = self.f_c5.c[5];
        let [k1, k2, k3, k4] = k;
        let k1_2 = mod_mul(k1, k1, p);
        let k1_3 = mod_mul(k1_2, k1, p);
        let k1_4 = mod_mul(k1_2, k1_2, p);
        let k2_2 = mod_mul(k2, k2, p);
        let k2_3 = mod_mul(k2_2, k2, p);
        let k3_2 = mod_mul(k3, k3, p);
        let k3_3 = mod_mul(k3_2, k3, p);
        let k3_4 = mod_mul(k3_2, k3_2, p);

        let k2_q = mod_sub(k2_2, mod_mul(4, mod_mul(k1, k3, p), p), p);
        let mut k1_q = 0u64;
        k1_q = mod_sub(k1_q, mod_mul(4, mod_mul(f0, k1_3, p), p), p);
        k1_q = mod_sub(k1_q, mod_mul(2, mod_mul(f1, mod_mul(k1_2, k2, p), p), p), p);
        k1_q = mod_sub(k1_q, mod_mul(4, mod_mul(f2, mod_mul(k1_2, k3, p), p), p), p);
        k1_q = mod_sub(k1_q, mod_mul(2, mod_mul(f3, mod_mul(k1, mod_mul(k2, k3, p), p), p), p), p);
        k1_q = mod_sub(k1_q, mod_mul(4, mod_mul(f4, mod_mul(k1, k3_2, p), p), p), p);
        k1_q = mod_sub(k1_q, mod_mul(2, mod_mul(f5, mod_mul(k2, k3_2, p), p), p), p);

        let c_400 = mod_sub(mod_mul(f1, f1, p), mod_mul(4, mod_mul(f0, f2, p), p), p);
        let c_310 = mod_neg(mod_mul(4, mod_mul(f0, f3, p), p), p);
        let c_301 = mod_neg(mod_mul(2, mod_mul(f1, f3, p), p), p);
        let c_220 = mod_neg(mod_mul(4, mod_mul(f0, f4, p), p), p);
        let c_211 = mod_sub(mod_mul(4, mod_mul(f0, f5, p), p), mod_mul(4, mod_mul(f1, f4, p), p), p);
        let c_202 = mod_add(
            mod_sub(mod_mul(2, mod_mul(f1, f5, p), p), mod_mul(4, mod_mul(f2, f4, p), p), p),
            mod_mul(f3, f3, p),
            p,
        );
        let c_130 = mod_neg(mod_mul(4, mod_mul(f0, f5, p), p), p);
        let c_121 = mod_neg(mod_mul(4, mod_mul(f1, f5, p), p), p);
        let c_112 = mod_neg(mod_mul(4, mod_mul(f2, f5, p), p), p);
        let c_103 = mod_neg(mod_mul(2, mod_mul(f3, f5, p), p), p);
        let c_004 = mod_mul(f5, f5, p);

        let mut k0_q = mod_mul(c_400, k1_4, p);
        k0_q = mod_add(k0_q, mod_mul(c_310, mod_mul(k1_3, k2, p), p), p);
        k0_q = mod_add(k0_q, mod_mul(c_301, mod_mul(k1_3, k3, p), p), p);
        k0_q = mod_add(k0_q, mod_mul(c_220, mod_mul(k1_2, k2_2, p), p), p);
        k0_q = mod_add(k0_q, mod_mul(c_211, mod_mul(k1_2, mod_mul(k2, k3, p), p), p), p);
        k0_q = mod_add(k0_q, mod_mul(c_202, mod_mul(k1_2, k3_2, p), p), p);
        k0_q = mod_add(k0_q, mod_mul(c_130, mod_mul(k1, k2_3, p), p), p);
        k0_q = mod_add(k0_q, mod_mul(c_121, mod_mul(k1, mod_mul(k2_2, k3, p), p), p), p);
        k0_q = mod_add(k0_q, mod_mul(c_112, mod_mul(k1, mod_mul(k2, k3_2, p), p), p), p);
        k0_q = mod_add(k0_q, mod_mul(c_103, mod_mul(k1, k3_3, p), p), p);
        k0_q = mod_add(k0_q, mod_mul(c_004, k3_4, p), p);

        mod_add(mod_add(mod_mul(k2_q, mod_mul(k4, k4, p), p), mod_mul(k1_q, k4, p), p), k0_q, p)
    }

    pub fn psi1_pullback(&self, p1: EcPt) -> Divisor {
        let p = self.p;
        let (u1, v1) = match p1 {
            EcPt::Inf => return Divisor::identity(),
            EcPt::Aff(x, y) => (x, y),
        };
        let inv_c = mod_inv(self.c_scale, p);
        let u = mod_mul(u1, inv_c, p);
        let v = mod_mul(v1, inv_c, p);
        let a3 = mod_mul(self.e3_param, self.e3_param, p);
        let denom = mod_sub(a3, u, p);
        if denom == 0 {
            let x0 = mod_neg(mod_inv(mod_add(self.e3_param, self.e3_param, p), p), p);
            return Divisor { u: Poly::from_slice(&[mod_neg(x0, p), 1]), v: Poly::zero() };
        }
        let inv_d = mod_inv(denom, p);
        let u_poly = Poly::from_slice(&[
            inv_d,
            mod_mul(mod_add(self.e3_param, self.e3_param, p), inv_d, p),
            1,
        ]);
        let (_, v_poly) = Poly::from_slice(&[0, 0, 0, v]).divmod(&u_poly, p);
        Divisor { u: u_poly, v: v_poly }
    }

    pub fn psi2_pullback(&self, p2: EcPt) -> Divisor {
        let p = self.p;
        let (u2, v2) = match p2 {
            EcPt::Inf => return Divisor::identity(),
            EcPt::Aff(x, y) => (x, y),
        };
        let inv_k2 = mod_inv(self.k2_scale, p);
        let up = mod_mul(u2, inv_k2, p);
        let vp = mod_mul(v2, inv_k2, p);
        let a3 = mod_mul(self.e3_param, self.e3_param, p);
        let lc = mod_sub(mod_mul(up, a3, p), 1, p);
        if lc == 0 {
            let x0 = mod_neg(mod_inv(mod_add(self.e3_param, self.e3_param, p), p), p);
            return Divisor { u: Poly::from_slice(&[mod_neg(x0, p), 1]), v: Poly::zero() };
        }
        let inv_lc = mod_inv(lc, p);
        let u_poly = Poly::from_slice(&[
            mod_mul(up, inv_lc, p),
            mod_mul(mod_mul(mod_add(up, up, p), self.e3_param, p), inv_lc, p),
            1,
        ]);
        let e3x1 = Poly::from_slice(&[1, self.e3_param]);
        let cube = e3x1.mul(&e3x1, p).mul(&e3x1, p).scale(vp, p);
        let (_, v_poly) = cube.divmod(&u_poly, p);
        Divisor { u: u_poly, v: v_poly }
    }

    pub fn hat_phi(&self, p1: EcPt, p2: EcPt) -> Divisor {
        cantor_add(&self.psi1_pullback(p1), &self.psi2_pullback(p2), &self.f_c5, self.p)
    }

    fn eval_psi_pair_fp(&self, x: u64, y: u64) -> (EcPt, EcPt) {
        let p = self.p;
        if x == 0 {
            return (EcPt::Inf, EcPt::Aff(0, mod_mul(self.k2_scale, y, p)));
        }
        let inv_x = mod_inv(x, p);
        let big_x = mod_mul(mod_add(mod_mul(self.e3_param, x, p), 1, p), inv_x, p);
        let inv_x3 = mod_mul(mod_mul(inv_x, inv_x, p), inv_x, p);
        let big_y = mod_mul(y, inv_x3, p);
        let p1 = EcPt::Aff(
            mod_mul(self.c_scale, mod_mul(big_x, big_x, p), p),
            mod_mul(self.c_scale, big_y, p),
        );
        let p2 = if big_x == 0 {
            EcPt::Inf
        } else {
            let inv_bx = mod_inv(big_x, p);
            let up = mod_mul(inv_bx, inv_bx, p);
            let vp = mod_mul(big_y, mod_mul(up, inv_bx, p), p);
            EcPt::Aff(mod_mul(self.k2_scale, up, p), mod_mul(self.k2_scale, vp, p))
        };
        (p1, p2)
    }

    pub fn phi_forward(&self, d: &Divisor) -> (EcPt, EcPt) {
        let p = self.p;
        let deg = d.u.deg();
        if deg <= 0 {
            return (EcPt::Inf, EcPt::Inf);
        }
        if deg == 1 {
            let x = mod_neg(d.u.c[0], p);
            let y = if d.v.len > 0 { d.v.c[0] } else { 0 };
            let (p1, p2) = self.eval_psi_pair_fp(x, y);
            return (self.ec1.add(p1, self.e1_t_inf), self.ec2.add(p2, self.e2_t_inf));
        }
        let u0 = d.u.c[0];
        let u1 = d.u.c[1];
        let v0 = if d.v.len > 0 { d.v.c[0] } else { 0 };
        let v1 = if d.v.len > 1 { d.v.c[1] } else { 0 };
        let disc = mod_sub(mod_mul(u1, u1, p), mod_mul(4, u0, p), p);
        let inv2 = mod_inv(2, p);
        if let Some(sq) = mod_sqrt(disc, p) {
            let x1 = mod_mul(mod_add(mod_neg(u1, p), sq, p), inv2, p);
            let x2 = mod_mul(mod_sub(mod_neg(u1, p), sq, p), inv2, p);
            let y1 = mod_add(mod_mul(v1, x1, p), v0, p);
            let y2 = mod_add(mod_mul(v1, x2, p), v0, p);
            let (a1, b1) = self.eval_psi_pair_fp(x1, y1);
            let (a2, b2) = self.eval_psi_pair_fp(x2, y2);
            (self.ec1.add(a1, a2), self.ec2.add(b1, b2))
        } else {
            let neg_u1_half = mod_mul(mod_neg(u1, p), inv2, p);
            let roots = [
                Fp2 { c0: neg_u1_half, c1: inv2 },
                Fp2 { c0: neg_u1_half, c1: mod_neg(inv2, p) },
            ];
            let mut acc1: Option<(Fp2, Fp2)> = None;
            let mut acc2: Option<(Fp2, Fp2)> = None;
            for x in roots {
                let y = Fp2 {
                    c0: mod_add(mod_mul(v1, x.c0, p), v0, p),
                    c1: mod_mul(v1, x.c1, p),
                };
                let inv_x = x.inv(disc, p);
                let ex1 = Fp2 {
                    c0: mod_add(mod_mul(self.e3_param, x.c0, p), 1, p),
                    c1: mod_mul(self.e3_param, x.c1, p),
                };
                let big_x = ex1.mul(inv_x, disc, p);
                let inv_x3 = inv_x.mul(inv_x, disc, p).mul(inv_x, disc, p);
                let big_y = y.mul(inv_x3, disc, p);
                let bx2 = big_x.mul(big_x, disc, p);
                let p1 = Some((
                    Fp2 { c0: mod_mul(self.c_scale, bx2.c0, p), c1: mod_mul(self.c_scale, bx2.c1, p) },
                    Fp2 { c0: mod_mul(self.c_scale, big_y.c0, p), c1: mod_mul(self.c_scale, big_y.c1, p) },
                ));
                let inv_bx = big_x.inv(disc, p);
                let up = inv_bx.mul(inv_bx, disc, p);
                let vp = big_y.mul(up.mul(inv_bx, disc, p), disc, p);
                let p2 = Some((
                    Fp2 { c0: mod_mul(self.k2_scale, up.c0, p), c1: mod_mul(self.k2_scale, up.c1, p) },
                    Fp2 { c0: mod_mul(self.k2_scale, vp.c0, p), c1: mod_mul(self.k2_scale, vp.c1, p) },
                ));
                acc1 = self.ec1.add_fp2(acc1, p1, disc);
                acc2 = self.ec2.add_fp2(acc2, p2, disc);
            }
            let out1 = match acc1 {
                None => EcPt::Inf,
                Some((rx, ry)) => {
                    debug_assert!(rx.c1 == 0 && ry.c1 == 0);
                    EcPt::Aff(rx.c0, ry.c0)
                }
            };
            let out2 = match acc2 {
                None => EcPt::Inf,
                Some((rx, ry)) => {
                    debug_assert!(rx.c1 == 0 && ry.c1 == 0);
                    EcPt::Aff(rx.c0, ry.c0)
                }
            };
            (out1, out2)
        }
    }

    /// Bielliptic involution iota(x) = -x / (2*e3*x + 1) on C5.
    #[inline]
    pub fn iota_x(&self, x: u64) -> Option<u64> {
        let p = self.p;
        let den = mod_add(mod_mul(mod_add(self.e3_param, self.e3_param, p), x, p), 1, p);
        if den == 0 {
            None
        } else {
            Some(mod_mul(mod_neg(x, p), mod_inv(den, p), p))
        }
    }
}

fn dot4(a: &[u64; 4], b: &[u64; 4], p: u64) -> u64 {
    let mut acc = 0u64;
    for i in 0..4 {
        acc = mod_add(acc, mod_mul(a[i], b[i], p), p);
    }
    acc
}

fn proj_eq4(a: &[u64; 4], b: &[u64; 4], p: u64) -> bool {
    for i in 0..4 {
        if a[i] != 0 {
            if b[i] == 0 {
                return false;
            }
            let lam = mod_mul(b[i], mod_inv(a[i], p), p);
            return (0..4).all(|j| mod_mul(a[j], lam, p) == b[j]);
        }
    }
    *b == [0; 4]
}

fn mumford_to_cf_raw(d: &Divisor, f: &Poly, p: u64) -> [u64; 4] {
    let deg = d.u.deg();
    if deg <= 0 {
        return [0, 0, 0, 1];
    }
    if deg == 1 {
        let x1 = mod_neg(d.u.c[0], p);
        return [0, 1, x1, mod_mul(x1, x1, p)];
    }
    let s1 = mod_neg(d.u.c[1], p);
    let s2 = d.u.c[0];
    let v0 = if d.v.len > 0 { d.v.c[0] } else { 0 };
    let v1 = if d.v.len > 1 { d.v.c[1] } else { 0 };
    let disc = mod_sub(mod_mul(s1, s1, p), mod_mul(4, s2, p), p);
    let f0 = f.c[0];
    let f1 = f.c[1];
    let f2 = f.c[2];
    let f3 = f.c[3];
    let f4 = f.c[4];
    let f5 = f.c[5];
    let k4 = if disc != 0 {
        let s2_2 = mod_mul(s2, s2, p);
        let mut f_big = mod_add(mod_add(f0, f0, p), mod_mul(f1, s1, p), p);
        f_big = mod_add(f_big, mod_mul(mod_add(f2, f2, p), s2, p), p);
        f_big = mod_add(f_big, mod_mul(f3, mod_mul(s1, s2, p), p), p);
        f_big = mod_add(f_big, mod_mul(mod_add(f4, f4, p), s2_2, p), p);
        f_big = mod_add(f_big, mod_mul(f5, mod_mul(s1, s2_2, p), p), p);
        let y1y2 = mod_add(
            mod_add(mod_mul(mod_mul(v1, v1, p), s2, p), mod_mul(mod_mul(v1, v0, p), s1, p), p),
            mod_mul(v0, v0, p),
            p,
        );
        mod_mul(mod_sub(f_big, mod_add(y1y2, y1y2, p), p), mod_inv(disc, p), p)
    } else {
        let t = mod_mul(s1, mod_inv(2, p), p);
        let t2 = mod_mul(t, t, p);
        let t3 = mod_mul(t2, t, p);
        let mut acc = mod_sub(mod_mul(v1, v1, p), f2, p);
        acc = mod_sub(acc, mod_mul(2, mod_mul(f3, t, p), p), p);
        acc = mod_sub(acc, mod_mul(4, mod_mul(f4, t2, p), p), p);
        acc = mod_sub(acc, mod_mul(6, mod_mul(f5, t3, p), p), p);
        acc
    };
    [1, s1, s2, k4]
}

fn build_gaudry_kummer(p: u64, nodes_cf: &[[u64; 4]; 16], tropes: &[[u64; 4]; 16]) -> Option<GaudryKummer> {
    // Bitmask of nodes lying on each of the 10 pair-tropes (indices 6..16)
    let mut hit_mask = [0u16; 10];
    for i in 0..10 {
        let mut mask = 0u16;
        for (ni, nk) in nodes_cf.iter().enumerate() {
            if dot4(&tropes[6 + i], nk, p) == 0 {
                mask |= 1u16 << ni;
            }
        }
        hit_mask[i] = mask;
    }

    let perms6 = [
        [0usize, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];

    for a in 0..10 {
        for b in (a + 1)..10 {
            for c in (b + 1)..10 {
                if (hit_mask[a] & hit_mask[b] & hit_mask[c]) != 0 {
                    continue;
                }
                for d in (c + 1)..10 {
                    if (hit_mask[a] & hit_mask[b] & hit_mask[d]) != 0
                        || (hit_mask[a] & hit_mask[c] & hit_mask[d]) != 0
                        || (hit_mask[b] & hit_mask[c] & hit_mask[d]) != 0
                    {
                        continue;
                    }
                    let covered = hit_mask[a] | hit_mask[b] | hit_mask[c] | hit_mask[d];
                    let uncov_mask = !covered;
                    let mut uncov = [0usize; 4];
                    let mut uc = 0usize;
                    for ni in 0..16 {
                        if (uncov_mask & (1u16 << ni)) != 0 {
                            if uc < 4 {
                                uncov[uc] = ni;
                            }
                            uc += 1;
                        }
                    }
                    if uc != 4 || uncov[0] != 0 {
                        continue;
                    }
                    let ts = [tropes[6 + a], tropes[6 + b], tropes[6 + c], tropes[6 + d]];
                    let n_list = [nodes_cf[uncov[1]], nodes_cf[uncov[2]], nodes_cf[uncov[3]]];
                    for perm in perms6 {
                        let n1 = n_list[perm[0]];
                        let n2 = n_list[perm[1]];
                        let n3 = n_list[perm[2]];
                        let v1 = [dot4(&ts[0], &n1, p), dot4(&ts[1], &n1, p), dot4(&ts[2], &n1, p), dot4(&ts[3], &n1, p)];
                        let v2 = [dot4(&ts[0], &n2, p), dot4(&ts[1], &n2, p), dot4(&ts[2], &n2, p), dot4(&ts[3], &n2, p)];
                        let v3 = [dot4(&ts[0], &n3, p), dot4(&ts[1], &n3, p), dot4(&ts[2], &n3, p), dot4(&ts[3], &n3, p)];
                        if v1.contains(&0) || v2.contains(&0) || v3.contains(&0) {
                            continue;
                        }
                        let r1 = mod_mul(v1[0], mod_inv(v1[1], p), p);
                        let r2 = mod_mul(v2[0], mod_inv(v2[2], p), p);
                        let r3 = mod_mul(v3[0], mod_inv(v3[3], p), p);
                        let (Some(s1c), Some(s2c), Some(s3c)) = (mod_sqrt(r1, p), mod_sqrt(r2, p), mod_sqrt(r3, p)) else {
                            continue;
                        };
                        for mask in 0..8u8 {
                            let s1 = if mask & 1 == 0 { s1c } else { mod_neg(s1c, p) };
                            let s2 = if mask & 2 == 0 { s2c } else { mod_neg(s2c, p) };
                            let s3 = if mask & 4 == 0 { s3c } else { mod_neg(s3c, p) };
                            let s = [1u64, s1, s2, s3];
                            let m1 = [mod_mul(s[0], v1[0], p), mod_mul(s[1], v1[1], p), mod_mul(s[2], v1[2], p), mod_mul(s[3], v1[3], p)];
                            let m2 = [mod_mul(s[0], v2[0], p), mod_mul(s[1], v2[1], p), mod_mul(s[2], v2[2], p), mod_mul(s[3], v2[3], p)];
                            let m3 = [mod_mul(s[0], v3[0], p), mod_mul(s[1], v3[1], p), mod_mul(s[2], v3[2], p), mod_mul(s[3], v3[3], p)];
                            if proj_eq4(&m1, &[s[1], s[0], s[3], s[2]], p)
                                && proj_eq4(&m2, &[s[2], s[3], s[0], s[1]], p)
                                && proj_eq4(&m3, &[s[3], s[2], s[1], s[0]], p)
                            {
                                let [a2, b2, c2, d2] = s;
                                let [cap_a, cap_b, cap_c, cap_d] = hadamard4(s, p);
                                if [cap_a, cap_b, cap_c, cap_d].contains(&0) {
                                    continue;
                                }
                                let den_f = mod_sub(mod_mul(a2, d2, p), mod_mul(b2, c2, p), p);
                                let den_g = mod_sub(mod_mul(a2, c2, p), mod_mul(b2, d2, p), p);
                                let den_h = mod_sub(mod_mul(a2, b2, p), mod_mul(c2, d2, p), p);
                                if den_f == 0 || den_g == 0 || den_h == 0 {
                                    continue;
                                }
                                let a4 = mod_mul(a2, a2, p);
                                let b4 = mod_mul(b2, b2, p);
                                let c4 = mod_mul(c2, c2, p);
                                let d4 = mod_mul(d2, d2, p);
                                let f_q = mod_mul(
                                    mod_add(mod_sub(mod_sub(a4, b4, p), c4, p), d4, p),
                                    mod_inv(den_f, p),
                                    p,
                                );
                                let g_q = mod_mul(
                                    mod_sub(mod_add(mod_sub(a4, b4, p), c4, p), d4, p),
                                    mod_inv(den_g, p),
                                    p,
                                );
                                let h_q = mod_mul(
                                    mod_sub(mod_sub(mod_add(a4, b4, p), c4, p), d4, p),
                                    mod_inv(den_h, p),
                                    p,
                                );
                                // 4*E^2 = 4 * (a2*b2*c2*d2) * (A*B*C*D)^2 / (den_f*den_g*den_h)^2
                                let abcd_sq = mod_mul(mod_mul(a2, b2, p), mod_mul(c2, d2, p), p);
                                let cap_prod = mod_mul(mod_mul(cap_a, cap_b, p), mod_mul(cap_c, cap_d, p), p);
                                let den_prod = mod_mul(mod_mul(den_f, den_g, p), den_h, p);
                                let ratio = mod_mul(cap_prod, mod_inv(den_prod, p), p);
                                let four_e2 = mod_mul(4, mod_mul(abcd_sq, mod_mul(ratio, ratio, p), p), p);

                                let mut trope_rows = [[0u64; 4]; 4];
                                for i in 0..4 {
                                    for j in 0..4 {
                                        trope_rows[i][j] = mod_mul(s[i], ts[i][j], p);
                                    }
                                }
                                let dual_w = [
                                    1,
                                    mod_mul(cap_a, mod_inv(cap_b, p), p),
                                    mod_mul(cap_a, mod_inv(cap_c, p), p),
                                    mod_mul(cap_a, mod_inv(cap_d, p), p),
                                ];
                                let prim_w = [
                                    1,
                                    mod_mul(a2, mod_inv(b2, p), p),
                                    mod_mul(a2, mod_inv(c2, p), p),
                                    mod_mul(a2, mod_inv(d2, p), p),
                                ];
                                return Some(GaudryKummer {
                                    p,
                                    trope_rows,
                                    a2,
                                    b2,
                                    c2,
                                    d2,
                                    cap_a,
                                    cap_b,
                                    cap_c,
                                    cap_d,
                                    dual_w,
                                    prim_w,
                                    f_q,
                                    g_q,
                                    h_q,
                                    four_e2,
                                });
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

pub fn find_split_curve(bits: u32, rng: &mut SplitMix64) -> SplitGenus2 {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let mut p = lo + (rng.next_u64() % span);
        p |= 1;
        // Prefer p == 1 mod 4 for abundant rational Montgomery & Göpel tetrads
        p = (p & !3) | 1;
        if p < lo {
            p += 4;
        }
        if !is_prime_u64(p) {
            continue;
        }
        for _ in 0..6 {
            let e1 = 2 + (rng.next_u64() % (p - 3));
            let e2 = 2 + (rng.next_u64() % (p - 3));
            let e3 = 2 + (rng.next_u64() % (p - 3));
            if let Some(curve) = SplitGenus2::try_build(p, bits, e1, e2, e3, rng) {
                return curve;
            }
        }
    }
}

/// Pure prime-order E_1(F_p) (`#E_1 = r` prime, ZERO 2-torsion over F_p) glued into
/// bielliptic sextic C_bi: Y^2 = X^6 + a2*X^4 + a4*X^2 + a6 (`a6 != 0`).
#[derive(Clone, Debug)]
pub struct PrimeOrderBielliptic {
    pub p: u64,
    pub bits: u32,
    pub ec1: EllipticCurve,
    pub ord_r: u64,
    pub g1: EcPt,
}

pub fn find_prime_order_bielliptic(bits: u32, rng: &mut SplitMix64) -> PrimeOrderBielliptic {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let mut p = lo + (rng.next_u64() % span);
        p |= 1;
        if !is_prime_u64(p) {
            continue;
        }
        for _ in 0..16 {
            let a2 = rng.gen_range(p);
            let a4 = 1 + rng.gen_range(p - 1);
            let a6 = 1 + rng.gen_range(p - 1);
            // Discriminant of u^3 + a2*u^2 + a4*u + a6
            let ec = EllipticCurve { p, a2, a4, a6 };
            // Check no F_p root of cubic (ensures odd order / no 2-torsion) and nonzero disc
            // Quick check: pick random point, compute exact order
            let sw = ShortWeierstrass::from_ec(&ec);
            let disc = mod_add(
                mod_mul(4, mod_mul(sw.a, mod_mul(sw.a, sw.a, p), p), p),
                mod_mul(27, mod_mul(sw.b, sw.b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let ord = ec.count_points(1, rng);
            if ord > 17 && is_prime_u64(ord) {
                let g1 = loop {
                    let pt = ec.random_point(rng);
                    if pt != EcPt::Inf {
                        break pt;
                    }
                };
                return PrimeOrderBielliptic { p, bits, ec1: ec, ord_r: ord, g1 };
            }
        }
    }
}

// ============================================================================
// 7. DLP Solvers: Pollard Rho (E1, E1 Neg-Quotient, Jac(C)) & Gaudry g=2 IC
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct SolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub fb_ops: u64,
    pub smooth_rels: u64,
    pub restarts: u64,
    pub wall_us: f64,
}

#[inline]
fn hash_ec(pt: EcPt, w: usize) -> usize {
    match pt {
        EcPt::Inf => 0,
        EcPt::Aff(x, y) => {
            let h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y.wrapping_mul(0xbf58_476d_1ce4_e5b9);
            ((h ^ (h >> 32)) as usize) % w
        }
    }
}

#[inline]
fn hash_div(d: &Divisor, w: usize) -> usize {
    let mut h = (d.u.len as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    for i in 0..d.u.len {
        h ^= d.u.c[i].wrapping_mul(0xbf58_476d_1ce4_e5b9_u64.wrapping_add(i as u64 * 17));
        h = h.rotate_left(13);
    }
    for i in 0..d.v.len {
        h ^= d.v.c[i].wrapping_mul(0x94d0_49bb_1331_11eb_u64.wrapping_add(i as u64 * 31));
        h = h.rotate_left(7);
    }
    ((h ^ (h >> 32)) as usize) % w
}

/// Cold W-adding Brent Pollard rho on E(F_p) subgroup <G> of prime order `ord`.
pub fn solve_ec_rho(
    ec: &EllipticCurve,
    g: EcPt,
    q: EcPt,
    ord: u64,
    w: usize,
    neg_quotient: bool,
    rng: &mut SplitMix64,
) -> SolveResult {
    let t0 = Instant::now();
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut step_pts = Vec::with_capacity(w);
        let mut step_a = Vec::with_capacity(w);
        let mut step_b = Vec::with_capacity(w);
        for _ in 0..w {
            let a = 1 + rng.gen_range(ord - 1);
            let b = 1 + rng.gen_range(ord - 1);
            let pt = ec.add(ec.mul(a, g), ec.mul(b, q));
            step_pts.push(pt);
            step_a.push(a);
            step_b.push(b);
        }

        let canon = |pt: EcPt, a: u64, b: u64| -> (EcPt, u64, u64) {
            if !neg_quotient {
                return (pt, a, b);
            }
            match pt {
                EcPt::Inf => (pt, a, b),
                EcPt::Aff(x, y) => {
                    let ny = mod_neg(y, ec.p);
                    if ny < y {
                        (EcPt::Aff(x, ny), mod_neg(a, ord), mod_neg(b, ord))
                    } else {
                        (pt, a, b)
                    }
                }
            }
        };

        let a0 = 1 + rng.gen_range(ord - 1);
        let b0 = 1 + rng.gen_range(ord - 1);
        let p0 = ec.add(ec.mul(a0, g), ec.mul(b0, q));
        let (mut cur_p, mut cur_a, mut cur_b) = canon(p0, a0, b0);

        let mut tort_p = cur_p;
        let mut tort_a = cur_a;
        let mut tort_b = cur_b;
        let mut power = 1u64;
        let mut lam = 0u64;
        let mut prev_x = u64::MAX;
        let mut two_cycle_hits = 0u32;

        let max_steps = (16.0 * (ord as f64).sqrt()).max(2000.0) as u64;
        let mut found = None;
        for _ in 0..max_steps {
            if lam == power {
                tort_p = cur_p;
                tort_a = cur_a;
                tort_b = cur_b;
                power <<= 1;
                lam = 0;
            }
            let idx = hash_ec(cur_p, w);
            let next_p = ec.add(cur_p, step_pts[idx]);
            let next_a = mod_add(cur_a, step_a[idx], ord);
            let next_b = mod_add(cur_b, step_b[idx], ord);
            total_ops += 1;
            let (cp, ca, cb) = canon(next_p, next_a, next_b);

            // Detect fruitless 2-cycle in negation-quotiented walk
            if neg_quotient {
                let cx = match cp { EcPt::Inf => u64::MAX - 1, EcPt::Aff(x, _) => x };
                if cx == prev_x {
                    two_cycle_hits += 1;
                    if two_cycle_hits > 3 {
                        // Escape 2-cycle with deterministic doubling step
                        let dp = ec.add(cp, cp);
                        let da = mod_add(ca, ca, ord);
                        let db = mod_add(cb, cb, ord);
                        total_ops += 1;
                        let (ep, ea, eb) = canon(dp, da, db);
                        cur_p = ep;
                        cur_a = ea;
                        cur_b = eb;
                        two_cycle_hits = 0;
                        prev_x = u64::MAX;
                        lam += 1;
                        if cur_p == tort_p {
                            let db_diff = mod_sub(cur_b, tort_b, ord);
                            if db_diff != 0 {
                                let da_diff = mod_sub(tort_a, cur_a, ord);
                                let k = mod_mul(da_diff, mod_inv(db_diff, ord), ord);
                                if ec.mul(k, g) == q {
                                    found = Some(k);
                                    break;
                                }
                            }
                            break;
                        }
                        continue;
                    }
                } else {
                    two_cycle_hits = 0;
                }
                prev_x = match cur_p { EcPt::Inf => u64::MAX - 1, EcPt::Aff(x, _) => x };
            }

            cur_p = cp;
            cur_a = ca;
            cur_b = cb;
            lam += 1;

            if cur_p == tort_p {
                let db_diff = mod_sub(cur_b, tort_b, ord);
                if db_diff != 0 {
                    let da_diff = mod_sub(tort_a, cur_a, ord);
                    let k = mod_mul(da_diff, mod_inv(db_diff, ord), ord);
                    if ec.mul(k, g) == q {
                        found = Some(k);
                        break;
                    }
                }
                break;
            }
        }
        if let Some(k) = found {
            return SolveResult {
                k_rec: k,
                verified: ec.mul(k, g) == q,
                group_ops: total_ops,
                fb_ops: 0,
                smooth_rels: 0,
                restarts,
                wall_us: t0.elapsed().as_secs_f64() * 1e6,
            };
        }
        restarts += 1;
    }
}

/// Generic W-adding Brent Pollard rho directly on Jac(C_5)(F_p) subgroup <D> of order `ord = r1*r2`.
pub fn solve_jac_rho(
    curve: &SplitGenus2,
    base_d: &Divisor,
    target_q: &Divisor,
    ord: u64,
    w: usize,
    rng: &mut SplitMix64,
) -> SolveResult {
    let t0 = Instant::now();
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut step_d = Vec::with_capacity(w);
        let mut step_a = Vec::with_capacity(w);
        let mut step_b = Vec::with_capacity(w);
        for _ in 0..w {
            let a = 1 + rng.gen_range(ord - 1);
            let b = 1 + rng.gen_range(ord - 1);
            let d = cantor_add(
                &cantor_mul(a, *base_d, &curve.f_c5, curve.p),
                &cantor_mul(b, *target_q, &curve.f_c5, curve.p),
                &curve.f_c5,
                curve.p,
            );
            step_d.push(d);
            step_a.push(a);
            step_b.push(b);
        }

        let a0 = 1 + rng.gen_range(ord - 1);
        let b0 = 1 + rng.gen_range(ord - 1);
        let mut cur_d = cantor_add(
            &cantor_mul(a0, *base_d, &curve.f_c5, curve.p),
            &cantor_mul(b0, *target_q, &curve.f_c5, curve.p),
            &curve.f_c5,
            curve.p,
        );
        let mut cur_a = a0;
        let mut cur_b = b0;
        let mut tort_d = cur_d;
        let mut tort_a = cur_a;
        let mut tort_b = cur_b;
        let mut power = 1u64;
        let mut lam = 0u64;

        let max_steps = (14.0 * (ord as f64).sqrt()).max(4000.0) as u64;
        let mut found = None;
        for _ in 0..max_steps {
            if lam == power {
                tort_d = cur_d;
                tort_a = cur_a;
                tort_b = cur_b;
                power <<= 1;
                lam = 0;
            }
            let idx = hash_div(&cur_d, w);
            cur_d = cantor_add(&cur_d, &step_d[idx], &curve.f_c5, curve.p);
            cur_a = mod_add(cur_a, step_a[idx], ord);
            cur_b = mod_add(cur_b, step_b[idx], ord);
            total_ops += 1;
            lam += 1;

            if cur_d == tort_d {
                let db_diff = mod_sub(cur_b, tort_b, ord);
                let g_cd = gcd_u64(db_diff, ord);
                if db_diff != 0 && g_cd == 1 {
                    let da_diff = mod_sub(tort_a, cur_a, ord);
                    let k = mod_mul(da_diff, mod_inv(db_diff, ord), ord);
                    if cantor_mul(k, *base_d, &curve.f_c5, curve.p) == *target_q {
                        found = Some(k);
                        break;
                    }
                } else if db_diff != 0 && g_cd < ord {
                    // Partial factor (e.g. r1 or r2); solve modulo ord/g_cd and brute small coset? Only r1 or r2, so restart cleanly!
                    break;
                }
                break;
            }
        }
        if let Some(k) = found {
            return SolveResult {
                k_rec: k,
                verified: cantor_mul(k, *base_d, &curve.f_c5, curve.p) == *target_q,
                group_ops: total_ops,
                fb_ops: 0,
                smooth_rels: 0,
                restarts,
                wall_us: t0.elapsed().as_secs_f64() * 1e6,
            };
        }
        restarts += 1;
    }
}

/// Live Forward Split-Jacobian DLP Solver: Phi(D), Phi(Q) -> two O(sqrt(p)) E_i rho solves -> CRT mod r1*r2.
pub fn solve_forward_split_jac(
    curve: &SplitGenus2,
    base_d: &Divisor,
    target_q: &Divisor,
    w: usize,
    rng: &mut SplitMix64,
) -> SolveResult {
    let t0 = Instant::now();
    let (d1, d2) = curve.phi_forward(base_d);
    let (q1, q2) = curve.phi_forward(target_q);
    let s1 = solve_ec_rho(&curve.ec1, d1, q1, curve.r1, w, false, rng);
    let s2 = solve_ec_rho(&curve.ec2, d2, q2, curve.r2, w, false, rng);
    let k_rec = crt_u64(s1.k_rec, curve.r1, s2.k_rec, curve.r2);
    let verified = cantor_mul(k_rec, *base_d, &curve.f_c5, curve.p) == *target_q;
    SolveResult {
        k_rec,
        verified,
        group_ops: s1.group_ops + s2.group_ops + 2, // +2 for Phi(D), Phi(Q)
        fb_ops: 0,
        smooth_rels: 0,
        restarts: s1.restarts + s2.restarts,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

/// Live Reverse-Gluing Gaudry g=2 Index Calculus Solver for cold E_1(F_p) ECDLP:
/// Embeds <G1, Q1> x <G2> into Jac(C_5) via hat_Phi, runs random additive Cantor walk collecting
/// B-smooth Mumford degree-2 divisors u(x) = (x - x1)(x - x2), and solves exact signed-graph
/// linear dependency modulo r1 (automatically projecting out E2 via phi_1!).
pub fn solve_reverse_gaudry_ic(
    curve: &SplitGenus2,
    g1: EcPt,
    q1: EcPt,
    fb_x_limit: u64,
    rng: &mut SplitMix64,
) -> SolveResult {
    let t0 = Instant::now();
    let p = curve.p;
    let r1 = curve.r1;
    let r2 = curve.r2;
    let fb_lim = fb_x_limit.min(p);

    // 1. Build factor base: canonical y_can(x) = min(y, p - y) for x in [0, fb_lim) with f(x) nonzero QR
    let mut fb_y = vec![u64::MAX; fb_lim as usize];
    let mut fb_size = 0u64;
    for x in 0..fb_lim {
        let rhs = curve.f_c5.eval(x, p);
        if rhs != 0 {
            if let Some(y) = mod_sqrt(rhs, p) {
                let ny = mod_neg(y, p);
                fb_y[x as usize] = y.min(ny);
                fb_size += 1;
            }
        }
    }
    let fb_ops = fb_lim; // one curve eval + QR test per candidate x

    // 2. Precompute 32 random step divisors Delta_j = hat_Phi(a_j*G1 + b_j*Q1, c_j*G2)
    let d_g1 = curve.hat_phi(g1, EcPt::Inf);
    let d_q1 = curve.hat_phi(q1, EcPt::Inf);
    let d_g2 = curve.hat_phi(EcPt::Inf, curve.g2);

    const STEP_TABLE: usize = 32;
    let mut step_d = [Divisor::identity(); STEP_TABLE];
    let mut step_a = [0u64; STEP_TABLE];
    let mut step_b = [0u64; STEP_TABLE];
    for j in 0..STEP_TABLE {
        let a = 1 + rng.gen_range(r1 - 1);
        let b = 1 + rng.gen_range(r1 - 1);
        let c = 1 + rng.gen_range(r2 - 1);
        let p1 = curve.ec1.add(curve.ec1.mul(a, g1), curve.ec1.mul(b, q1));
        let p2 = curve.ec2.mul(c, curve.g2);
        step_d[j] = curve.hat_phi(p1, p2);
        step_a[j] = a;
        step_b[j] = b;
    }

    // Signed-graph union-find state over factor-base x-coordinates:
    // X_u = rel_s[u] * X_root + rel_a[u]*D_G1 + rel_b[u]*D_Q1 (+ (*)*D_G2)
    let n_fb = fb_lim as usize;
    let mut parent: Vec<u32> = (0..n_fb as u32).collect();
    let mut rel_s: Vec<i8> = vec![1; n_fb];
    let mut rel_a: Vec<u64> = vec![0; n_fb];
    let mut rel_b: Vec<u64> = vec![0; n_fb];
    // Per component root: optional witness 2*X_root = (oa, ob)
    let mut has_odd: Vec<bool> = vec![false; n_fb];
    let mut odd_a: Vec<u64> = vec![0; n_fb];
    let mut odd_b: Vec<u64> = vec![0; n_fb];

    let find = |u: usize,
                parent: &mut [u32],
                rel_s: &mut [i8],
                rel_a: &mut [u64],
                rel_b: &mut [u64]|
     -> (usize, i8, u64, u64) {
        let mut stack = Vec::new();
        let mut cur = u;
        while parent[cur] as usize != cur {
            stack.push(cur);
            cur = parent[cur] as usize;
        }
        let root = cur;
        let mut ps = 1i8;
        let mut pa = 0u64;
        let mut pb = 0u64;
        while let Some(node) = stack.pop() {
            let ns = rel_s[node] * ps;
            let (na, nb) = if rel_s[node] == 1 {
                (mod_add(pa, rel_a[node], r1), mod_add(pb, rel_b[node], r1))
            } else {
                (mod_sub(rel_a[node], pa, r1), mod_sub(rel_b[node], pb, r1))
            };
            parent[node] = root as u32;
            rel_s[node] = ns;
            rel_a[node] = na;
            rel_b[node] = nb;
            ps = ns;
            pa = na;
            pb = nb;
        }
        (root, ps, pa, pb)
    };

    // Initial random divisor
    let a0 = 1 + rng.gen_range(r1 - 1);
    let b0 = 1 + rng.gen_range(r1 - 1);
    let c0 = 1 + rng.gen_range(r2 - 1);
    let mut cur_d = cantor_add(
        &cantor_add(
            &cantor_mul(a0, d_g1, &curve.f_c5, p),
            &cantor_mul(b0, d_q1, &curve.f_c5, p),
            &curve.f_c5,
            p,
        ),
        &cantor_mul(c0, d_g2, &curve.f_c5, p),
        &curve.f_c5,
        p,
    );
    let mut cur_a = a0;
    let mut cur_b = b0;

    let inv2 = mod_inv(2, p);
    let mut trials = 0u64;
    let mut smooth_rels = 0u64;
    let mut recovered: Option<u64> = None;

    let try_recover = |ea: u64, eb: u64| -> Option<u64> {
        if eb == 0 {
            return None;
        }
        let k = mod_mul(mod_neg(ea, r1), mod_inv(eb, r1), r1);
        if curve.ec1.mul(k, g1) == q1 { Some(k) } else { None }
    };

    while recovered.is_none() {
        let j = (rng.next_u64() as usize) & (STEP_TABLE - 1);
        cur_d = cantor_add(&cur_d, &step_d[j], &curve.f_c5, p);
        cur_a = mod_add(cur_a, step_a[j], r1);
        cur_b = mod_add(cur_b, step_b[j], r1);
        trials += 1;

        if cur_d.u.deg() != 2 {
            continue;
        }
        let u0 = cur_d.u.c[0];
        let u1 = cur_d.u.c[1];
        let disc = mod_sub(mod_mul(u1, u1, p), mod_mul(4, u0, p), p);
        let Some(sq) = mod_sqrt(disc, p) else {
            continue;
        };
        let x1 = mod_mul(mod_add(mod_neg(u1, p), sq, p), inv2, p);
        if x1 >= fb_lim || fb_y[x1 as usize] == u64::MAX {
            continue;
        }
        let x2 = mod_mul(mod_sub(mod_neg(u1, p), sq, p), inv2, p);
        if x2 >= fb_lim || fb_y[x2 as usize] == u64::MAX {
            continue;
        }
        let v0 = if cur_d.v.len > 0 { cur_d.v.c[0] } else { 0 };
        let v1 = if cur_d.v.len > 1 { cur_d.v.c[1] } else { 0 };
        let y1 = mod_add(mod_mul(v1, x1, p), v0, p);
        let y2 = mod_add(mod_mul(v1, x2, p), v0, p);
        let s1: i8 = if y1 == fb_y[x1 as usize] { 1 } else { -1 };
        let s2: i8 = if y2 == fb_y[x2 as usize] { 1 } else { -1 };
        smooth_rels += 1;

        let (rt1, ps1, pa1, pb1) = find(x1 as usize, &mut parent, &mut rel_s, &mut rel_a, &mut rel_b);
        let (rt2, ps2, pa2, pb2) = find(x2 as usize, &mut parent, &mut rel_s, &mut rel_a, &mut rel_b);

        let c1 = s1 * ps1;
        let c2 = s2 * ps2;
        let sub_s = |base: u64, sg: i8, val: u64| -> u64 {
            if sg == 1 { mod_sub(base, val, r1) } else { mod_add(base, val, r1) }
        };
        let ra = sub_s(sub_s(cur_a, s1, pa1), s2, pa2);
        let rb = sub_s(sub_s(cur_b, s1, pb1), s2, pb2);

        if rt1 != rt2 {
            // Link rt1 -> rt2: X_{rt1} = (-c1*c2)*X_{rt2} + (c1*ra, c1*rb)
            let link_s = -(c1 * c2);
            let link_a = if c1 == 1 { ra } else { mod_neg(ra, r1) };
            let link_b = if c1 == 1 { rb } else { mod_neg(rb, r1) };
            parent[rt1] = rt2 as u32;
            rel_s[rt1] = link_s;
            rel_a[rt1] = link_a;
            rel_b[rt1] = link_b;
            if has_odd[rt1] {
                has_odd[rt1] = false;
                let d_oa = mod_sub(odd_a[rt1], mod_add(link_a, link_a, r1), r1);
                let d_ob = mod_sub(odd_b[rt1], mod_add(link_b, link_b, r1), r1);
                let n_oa = if link_s == 1 { d_oa } else { mod_neg(d_oa, r1) };
                let n_ob = if link_s == 1 { d_ob } else { mod_neg(d_ob, r1) };
                if has_odd[rt2] {
                    let ea = mod_sub(odd_a[rt2], n_oa, r1);
                    let eb = mod_sub(odd_b[rt2], n_ob, r1);
                    if let Some(k) = try_recover(ea, eb) {
                        recovered = Some(k);
                    }
                } else {
                    has_odd[rt2] = true;
                    odd_a[rt2] = n_oa;
                    odd_b[rt2] = n_ob;
                }
            }
        } else if c1 + c2 == 0 {
            if let Some(k) = try_recover(ra, rb) {
                recovered = Some(k);
            }
        } else {
            let n_oa = if c1 == 1 { ra } else { mod_neg(ra, r1) };
            let n_ob = if c1 == 1 { rb } else { mod_neg(rb, r1) };
            if has_odd[rt1] {
                let ea = mod_sub(odd_a[rt1], n_oa, r1);
                let eb = mod_sub(odd_b[rt1], n_ob, r1);
                if let Some(k) = try_recover(ea, eb) {
                    recovered = Some(k);
                }
            } else {
                has_odd[rt1] = true;
                odd_a[rt1] = n_oa;
                odd_b[rt1] = n_ob;
            }
        }
    }

    let k_rec = recovered.unwrap();
    let _ = fb_size;
    SolveResult {
        k_rec,
        verified: curve.ec1.mul(k_rec, g1) == q1,
        group_ops: trials,
        fb_ops,
        smooth_rels,
        restarts: 0,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

// ============================================================================
// 8. Statistical Helpers (OLS with 95% CI, ROC AUC, Pearson R^2)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub r2: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    if xs.len() < 3 {
        return OlsFit { slope: 0.0, intercept: 0.0, ci95_lo: 0.0, ci95_hi: 0.0, r2: 0.0 };
    }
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
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let se_slope = if sxx > 0.0 && n > 2.0 {
        ((sse / (n - 2.0)) / sxx).sqrt()
    } else {
        0.0
    };
    let r2 = if syy > 0.0 { (1.0 - sse / syy).clamp(0.0, 1.0) } else { 0.0 };
    // Normal/t multiplier ~ 2.04 for df ~ 20-30
    let t_crit = if xs.len() <= 10 { 2.306 } else if xs.len() <= 20 { 2.101 } else { 2.048 };
    OlsFit {
        slope,
        intercept,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        r2,
    }
}

pub fn pearson_r2_and_z(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    if xs.len() < 4 {
        return (0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx <= 1e-18 || syy <= 1e-18 {
        return (0.0, 0.0);
    }
    let r = (sxy / (sxx * syy).sqrt()).clamp(-1.0, 1.0);
    (r * r, r * (n - 2.0).sqrt() / (1.0 - r * r).max(1e-12).sqrt())
}

pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let mut pairs: Vec<(f64, bool)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&b| b).count() as f64;
    let n_neg = labels.len() as f64 - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    // Average ranks for ties
    let mut rank_sum = 0.0;
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        let pos_in_group = pairs[i..j].iter().filter(|&&(_, lbl)| lbl).count() as f64;
        rank_sum += pos_in_group * avg_rank;
        i = j;
    }
    (rank_sum - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

// ============================================================================
// 9. Full 3-Panel Runner & Deterministic JSON Output
// ============================================================================

pub fn run_all_panels(cfg: &SeedsConfig) -> String {
    let total_t0 = Instant::now();

    // ------------------------------------------------------------------------
    // Generate Panel 1 algebraic split curves (14..22b, 3 per bit = 15 curves)
    // ------------------------------------------------------------------------
    let mut rng_p1 = SplitMix64::new(cfg.seed_uint64.wrapping_add(cfg.p1_seed_offset));
    let mut split_curves: Vec<SplitGenus2> = Vec::new();
    for &bits in &cfg.p1_alg_bits {
        for _ in 0..cfg.p1_curves_per_bit {
            split_curves.push(find_split_curve(bits, &mut rng_p1));
        }
    }

    // ------------------------------------------------------------------------
    // PANEL 1A: Exact Algebraic Identities (Richelot, CF, Gaudry, 16_6, xDBL/xADD)
    // ------------------------------------------------------------------------
    let mut p1a_total_checks = 0u64;
    let mut p1a_richelot_fwd_ok = 0u64;
    let mut p1a_richelot_dual_ok = 0u64;
    let mut p1a_cf_quartic_ok = 0u64;
    let mut p1a_gaudry_quartic_ok = 0u64;
    let mut p1a_xdbl_ok = 0u64;
    let mut p1a_xadd_ok = 0u64;
    let mut p1a_xadd_total = 0u64;
    let mut p1a_incidence_16_6_curves = 0u64;

    let mut p1a_curve_rows = Vec::new();
    for (ci, curve) in split_curves.iter().enumerate() {
        let p = curve.p;
        // Verify exact 16_6 node-trope incidence
        let mut inc_ok = true;
        for t in &curve.tropes {
            let cnt = curve.nodes_cf.iter().filter(|n| dot4(t, n, p) == 0).count();
            if cnt != 6 {
                inc_ok = false;
            }
        }
        for n in &curve.nodes_cf {
            let cnt = curve.tropes.iter().filter(|t| dot4(t, n, p) == 0).count();
            if cnt != 6 || curve.cf_quartic(*n) != 0 {
                inc_ok = false;
            }
        }
        if inc_ok {
            p1a_incidence_16_6_curves += 1;
        }

        let mut c_fwd = 0u64;
        let mut c_dual = 0u64;
        let mut c_cf = 0u64;
        let mut c_gq = 0u64;
        let mut c_dbl = 0u64;
        let mut c_add = 0u64;
        let mut c_add_tot = 0u64;
        let mut dummy_ops = OpCounter::new();

        for _ in 0..cfg.p1_alg_checks {
            let p1 = curve.ec1.random_point(&mut rng_p1);
            let p2 = curve.ec2.random_point(&mut rng_p1);
            let d1 = curve.hat_phi(p1, p2);
            let (q1, q2) = curve.phi_forward(&d1);
            if q1 == curve.ec1.add(p1, p1) && q2 == curve.ec2.add(p2, p2) {
                c_fwd += 1;
            }
            // Add a random 2-torsion node so d_arb ranges over ALL of Jac(C_5), not just image(hat_Phi)
            let node_idx = (rng_p1.next_u64() as usize) & 15;
            let d_arb = cantor_add(&d1, &curve.nodes_div[node_idx], &curve.f_c5, p);
            let (a1, a2) = curve.phi_forward(&d_arb);
            let d_arb_2 = cantor_add(&d_arb, &d_arb, &curve.f_c5, p);
            if curve.hat_phi(a1, a2) == d_arb_2 {
                c_dual += 1;
            }
            let k_cf = curve.mumford_to_cf(&d_arb);
            if curve.cf_quartic(k_cf) == 0 {
                c_cf += 1;
            }
            let k_sq = curve.gaudry.from_cf(k_cf);
            if curve.gaudry.eval_quartic(k_sq) == 0 {
                c_gq += 1;
            }
            let k_sq_2_ref = curve.gaudry.from_cf(curve.mumford_to_cf(&d_arb_2));
            let k_sq_2_dbl = curve.gaudry.xdbl(k_sq, &mut dummy_ops);
            if curve.gaudry.proj_eq(k_sq_2_dbl, k_sq_2_ref) {
                c_dbl += 1;
            }

            // Second divisor for xADD
            let p1b = curve.ec1.random_point(&mut rng_p1);
            let p2b = curve.ec2.random_point(&mut rng_p1);
            let d2 = cantor_add(
                &curve.hat_phi(p1b, p2b),
                &curve.nodes_div[(rng_p1.next_u64() as usize) & 15],
                &curve.f_c5,
                p,
            );
            let d_sum = cantor_add(&d_arb, &d2, &curve.f_c5, p);
            let d_diff = cantor_add(&d_arb, &d2.neg(p), &curve.f_c5, p);
            let k_sq_2 = curve.gaudry.from_cf(curve.mumford_to_cf(&d2));
            let k_sq_diff = curve.gaudry.from_cf(curve.mumford_to_cf(&d_diff));
            if let Some(diff_w) = curve.gaudry.precompute_diff(k_sq_diff) {
                c_add_tot += 1;
                let k_sq_sum_ref = curve.gaudry.from_cf(curve.mumford_to_cf(&d_sum));
                let k_sq_sum = curve.gaudry.xadd_precomp(k_sq, k_sq_2, diff_w, &mut dummy_ops);
                if curve.gaudry.proj_eq(k_sq_sum, k_sq_sum_ref) {
                    c_add += 1;
                }
            }
        }
        p1a_total_checks += cfg.p1_alg_checks as u64;
        p1a_richelot_fwd_ok += c_fwd;
        p1a_richelot_dual_ok += c_dual;
        p1a_cf_quartic_ok += c_cf;
        p1a_gaudry_quartic_ok += c_gq;
        p1a_xdbl_ok += c_dbl;
        p1a_xadd_ok += c_add;
        p1a_xadd_total += c_add_tot;

        p1a_curve_rows.push(format!(
            "{{\"curve_id\":{ci},\"bits\":{},\"p\":{},\"ord_e1\":{},\"ord_e2\":{},\"r1\":{},\"r2\":{},\"checks\":{},\"richelot_fwd_ok\":{c_fwd},\"richelot_dual_ok\":{c_dual},\"cf_quartic_ok\":{c_cf},\"gaudry_quartic_ok\":{c_gq},\"xdbl_ok\":{c_dbl},\"xadd_ok\":{c_add},\"xadd_total\":{c_add_tot},\"incidence_16_6\":{inc_ok}}}",
            curve.bits, curve.p, curve.ord_e1, curve.ord_e2, curve.r1, curve.r2, cfg.p1_alg_checks
        ));
    }

    // ------------------------------------------------------------------------
    // PANEL 1B: Live Forward Split-Jacobian Positive Control (12..20b)
    // ------------------------------------------------------------------------
    let mut fwd_curves: Vec<SplitGenus2> = Vec::new();
    for &bits in &cfg.p1_fwd_bits {
        for _ in 0..cfg.p1_fwd_curves_per_bit {
            fwd_curves.push(find_split_curve(bits, &mut rng_p1));
        }
    }
    let mut p1b_rows = Vec::new();
    let mut p1b_logp = Vec::new();
    let mut p1b_log_split_ops = Vec::new();
    let mut p1b_log_gen_ops = Vec::new();
    let mut p1b_split_verified = 0u64;
    let mut p1b_gen_verified = 0u64;
    let mut p1b_total = 0u64;
    type FwdBitStats = (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>);
    let mut p1b_by_bit: HashMap<u32, FwdBitStats> = HashMap::new();

    for (ci, curve) in fwd_curves.iter().enumerate() {
        let ord_jac = curve.r1 * curve.r2;
        let base_d = curve.hat_phi(curve.g1, curve.g2);
        for ti in 0..cfg.p1_fwd_targets {
            let k_true = 2 + rng_p1.gen_range(ord_jac - 3);
            let target_q = cantor_mul(k_true, base_d, &curve.f_c5, curve.p);
            let s_split = solve_forward_split_jac(curve, &base_d, &target_q, cfg.p2_rho_walks, &mut rng_p1);
            let s_gen = solve_jac_rho(curve, &base_d, &target_q, ord_jac, cfg.p2_rho_walks, &mut rng_p1);
            p1b_total += 1;
            if s_split.verified { p1b_split_verified += 1; }
            if s_gen.verified { p1b_gen_verified += 1; }
            let lp = (curve.p as f64).log2();
            p1b_logp.push(lp);
            p1b_log_split_ops.push((s_split.group_ops as f64).log2());
            p1b_log_gen_ops.push((s_gen.group_ops as f64).log2());
            let entry = p1b_by_bit.entry(curve.bits).or_default();
            entry.0.push(s_split.group_ops as f64);
            entry.1.push(s_gen.group_ops as f64);
            entry.2.push(s_split.wall_us);
            entry.3.push(s_gen.wall_us);
            p1b_rows.push(format!(
                "{{\"curve_id\":{ci},\"target_id\":{ti},\"bits\":{},\"p\":{},\"ord_jac\":{ord_jac},\"split_ops\":{},\"generic_ops\":{},\"op_speedup\":{:.3},\"split_wall_us\":{:.2},\"generic_wall_us\":{:.2},\"split_verified\":{},\"generic_verified\":{}}}",
                curve.bits, curve.p, s_split.group_ops, s_gen.group_ops,
                (s_gen.group_ops as f64) / (s_split.group_ops as f64),
                s_split.wall_us, s_gen.wall_us, s_split.verified, s_gen.verified
            ));
        }
    }
    let p1b_split_ols = ols_fit(&p1b_logp, &p1b_log_split_ops);
    let p1b_gen_ols = ols_fit(&p1b_logp, &p1b_log_gen_ops);
    let mut p1b_bit_summary = Vec::new();
    let mut p1b_max_bit_op_speedup = 0.0f64;
    let mut p1b_max_bit_wall_speedup = 0.0f64;
    for &bits in &cfg.p1_fwd_bits {
        let (so, go, sw, gw) = &p1b_by_bit[&bits];
        let m_so = so.iter().sum::<f64>() / so.len() as f64;
        let m_go = go.iter().sum::<f64>() / go.len() as f64;
        let m_sw = sw.iter().sum::<f64>() / sw.len() as f64;
        let m_gw = gw.iter().sum::<f64>() / gw.len() as f64;
        let sp_op = m_go / m_so;
        let sp_wall = m_gw / m_sw.max(1e-6);
        if bits == *cfg.p1_fwd_bits.last().unwrap() {
            p1b_max_bit_op_speedup = sp_op;
            p1b_max_bit_wall_speedup = sp_wall;
        }
        p1b_bit_summary.push(format!(
            "{{\"bits\":{bits},\"mean_split_ops\":{m_so:.2},\"mean_generic_ops\":{m_go:.2},\"op_speedup\":{sp_op:.3},\"mean_split_wall_us\":{m_sw:.2},\"mean_generic_wall_us\":{m_gw:.2},\"wall_speedup\":{sp_wall:.3}}}"
        ));
    }

    // ------------------------------------------------------------------------
    // PANEL 2A: Mumford Smoothness Census (15 split curves + 5 prime-order E1)
    // ------------------------------------------------------------------------
    let mut rng_p2 = SplitMix64::new(cfg.seed_uint64.wrapping_add(cfg.p2_seed_offset));
    let mut smooth_unif_hits = 0u64;
    let mut smooth_comp_hits = 0u64;
    let mut smooth_pure_prefix_hits = 0u64;
    let mut smooth_pure_iota_hits = 0u64;
    let mut smooth_pure_iota_weight1_hits = 0u64;
    let mut smooth_total_samples = 0u64;
    let mut smooth_theory_sum = 0.0f64;
    let mut smooth_max_abs_z_comp = 0.0f64;
    let mut smooth_max_abs_z_unif = 0.0f64;
    let mut p2a_rows = Vec::new();

    for (ci, curve) in split_curves.iter().enumerate() {
        let p = curve.p;
        let inv2 = mod_inv(2, p);
        let fb_lim = ((p as f64) * cfg.p2_smooth_fb_frac).round() as u64;
        let fb_frac = (fb_lim as f64) / (p as f64);
        let theory_p = 0.5 * fb_frac * fb_frac;

        // Build iota-closed factor base of EXACTLY the same size fb_lim
        let mut iota_fb = HashSet::with_capacity(fb_lim as usize * 2);
        let mut x_scan = 0u64;
        while (iota_fb.len() as u64) < fb_lim && x_scan < p {
            if !iota_fb.contains(&x_scan) {
                if let Some(ix) = curve.iota_x(x_scan) {
                    if ix != x_scan && (iota_fb.len() as u64) + 2 <= fb_lim {
                        iota_fb.insert(x_scan);
                        iota_fb.insert(ix);
                    }
                }
            }
            x_scan += 1;
        }

        let check_split_roots = |d: &Divisor| -> Option<(u64, u64)> {
            if d.u.deg() != 2 {
                return None;
            }
            let u0 = d.u.c[0];
            let u1 = d.u.c[1];
            let disc = mod_sub(mod_mul(u1, u1, p), mod_mul(4, u0, p), p);
            let sq = mod_sqrt(disc, p)?;
            let x1 = mod_mul(mod_add(mod_neg(u1, p), sq, p), inv2, p);
            let x2 = mod_mul(mod_sub(mod_neg(u1, p), sq, p), inv2, p);
            Some((x1, x2))
        };

        let mut u_hits = 0u64;
        let mut c_hits = 0u64;
        let mut pp_hits = 0u64;
        let mut pi_hits = 0u64;
        let mut pi_w1 = 0u64;

        let n_s = cfg.p2_smooth_samples;
        for _ in 0..n_s {
            // 1. Uniform Jac(C_5)
            let p1 = curve.ec1.random_point(&mut rng_p2);
            let p2 = curve.ec2.random_point(&mut rng_p2);
            let d_u = cantor_add(
                &curve.hat_phi(p1, p2),
                &curve.nodes_div[(rng_p2.next_u64() as usize) & 15],
                &curve.f_c5,
                p,
            );
            if let Some((x1, x2)) = check_split_roots(&d_u) {
                if x1 < fb_lim && x2 < fb_lim {
                    u_hits += 1;
                }
            }
            // 2. Companion-randomized reverse embedding hat_Phi(k*G1, c*G2)
            let k1 = 1 + rng_p2.gen_range(curve.r1 - 1);
            let k2 = 1 + rng_p2.gen_range(curve.r2 - 1);
            let d_c = curve.hat_phi(curve.ec1.mul(k1, curve.g1), curve.ec2.mul(k2, curve.g2));
            if let Some((x1, x2)) = check_split_roots(&d_c) {
                if x1 < fb_lim && x2 < fb_lim {
                    c_hits += 1;
                }
            }
            // 3. Pure single-factor hat_Phi(k*G1, O)
            let kp = 1 + rng_p2.gen_range(curve.r1 - 1);
            let d_p = curve.hat_phi(curve.ec1.mul(kp, curve.g1), EcPt::Inf);
            if let Some((x1, x2)) = check_split_roots(&d_p) {
                if x1 < fb_lim && x2 < fb_lim {
                    pp_hits += 1;
                }
                if iota_fb.contains(&x1) && iota_fb.contains(&x2) {
                    pi_hits += 1;
                    if curve.iota_x(x1) == Some(x2) {
                        pi_w1 += 1;
                    }
                }
            }
        }
        let n_f = n_s as f64;
        let sd = (n_f * theory_p * (1.0 - theory_p)).sqrt().max(1e-9);
        let z_unif = (u_hits as f64 - n_f * theory_p) / sd;
        let z_comp = (c_hits as f64 - n_f * theory_p) / sd;
        smooth_max_abs_z_unif = smooth_max_abs_z_unif.max(z_unif.abs());
        smooth_max_abs_z_comp = smooth_max_abs_z_comp.max(z_comp.abs());

        smooth_unif_hits += u_hits;
        smooth_comp_hits += c_hits;
        smooth_pure_prefix_hits += pp_hits;
        smooth_pure_iota_hits += pi_hits;
        smooth_pure_iota_weight1_hits += pi_w1;
        smooth_total_samples += n_s as u64;
        smooth_theory_sum += theory_p * n_f;

        p2a_rows.push(format!(
            "{{\"curve_id\":{ci},\"bits\":{},\"p\":{},\"fb_lim\":{fb_lim},\"theory_rate\":{theory_p:.6},\"unif_rate\":{:.6},\"comp_rate\":{:.6},\"pure_prefix_rate\":{:.6},\"pure_iota_rate\":{:.6},\"pure_iota_weight1_frac\":{:.6},\"z_unif\":{z_unif:.3},\"z_comp\":{z_comp:.3}}}",
            curve.bits, curve.p,
            u_hits as f64 / n_f, c_hits as f64 / n_f, pp_hits as f64 / n_f,
            pi_hits as f64 / n_f,
            if pi_hits > 0 { pi_w1 as f64 / pi_hits as f64 } else { 1.0 }
        ));
    }

    // Also test 5 pure prime-order E_1(F_p) (`#E_1 = r` prime, ZERO 2-torsion) bielliptic curves
    let mut prime_e1_rows = Vec::new();
    let mut prime_e1_asym_hits = 0u64;
    let mut prime_e1_sym_hits = 0u64;
    let mut prime_e1_sym_w1_hits = 0u64;
    let mut prime_e1_total_samples = 0u64;
    for &bits in &cfg.p1_alg_bits {
        let pe = find_prime_order_bielliptic(bits, &mut rng_p2);
        let p = pe.p;
        let fb_lim = ((p as f64) * cfg.p2_smooth_fb_frac).round() as u64;
        let half_fb = fb_lim / 2;
        let mut asym = 0u64;
        let mut sym = 0u64;
        let mut sym_w1 = 0u64;
        for _ in 0..cfg.p2_smooth_samples {
            let k = 1 + rng_p2.gen_range(pe.ord_r - 1);
            if let EcPt::Aff(ux, _) = pe.ec1.mul(k, pe.g1) {
                // On C_bi: u(X) = X^2 - ux splits iff ux is QR, with roots +-sqrt(ux)
                if let Some(x_root) = mod_sqrt(ux, p) {
                    let neg_x = mod_neg(x_root, p);
                    // Generic asymmetric prefix [0, fb_lim): since fb_lim < p/2, x and p-x cannot both be < fb_lim (except x=0)
                    if x_root < fb_lim && neg_x < fb_lim {
                        asym += 1;
                    }
                    // Symmetric factor base {+-1..+-half_fb}
                    let dist = x_root.min(neg_x);
                    if dist <= half_fb {
                        sym += 1;
                        if mod_add(x_root, neg_x, p) == 0 {
                            sym_w1 += 1;
                        }
                    }
                }
            }
        }
        prime_e1_asym_hits += asym;
        prime_e1_sym_hits += sym;
        prime_e1_sym_w1_hits += sym_w1;
        prime_e1_total_samples += cfg.p2_smooth_samples as u64;
        prime_e1_rows.push(format!(
            "{{\"bits\":{bits},\"p\":{p},\"ord_r\":{},\"fb_lim\":{fb_lim},\"asym_prefix_hits\":{asym},\"sym_hits\":{sym},\"sym_weight1_hits\":{sym_w1}}}",
            pe.ord_r
        ));
    }

    // ------------------------------------------------------------------------
    // PANEL 2B: 8-Feature Kummer P^3 & 16-Trope Geometry + Scalar-Leakage Audit
    // ------------------------------------------------------------------------
    let feat_names = [
        "cf_k2_norm",
        "cf_k3_norm",
        "cf_k4_norm",
        "trope_winf_leg_mean",
        "trope_pair_leg_mean",
        "trope_all15_plus1",
        "sq_kummer_y_over_x",
        "tors2_x_collision",
    ];
    let mut sub_feats: Vec<Vec<f64>> = vec![Vec::new(); 8];
    let mut unif_feats: Vec<Vec<f64>> = vec![Vec::new(); 8];
    let mut k_lsb_labels: Vec<bool> = Vec::new();
    let mut k_msb_labels: Vec<bool> = Vec::new();
    let mut k_norm_vals: Vec<f64> = Vec::new();
    let mut trope_sub_plus1 = 0u64;
    let mut trope_sub_neg1 = 0u64;
    let mut trope_unif_plus1 = 0u64;
    let mut trope_unif_neg1 = 0u64;

    for curve in &split_curves {
        let p = curve.p;
        let pf = p as f64;
        let mut extract = |d: &Divisor, is_sub: bool| -> [f64; 8] {
            let k = curve.mumford_to_cf(d);
            let inv_k1 = if k[0] != 0 { mod_inv(k[0], p) } else { 1 };
            let f0 = mod_mul(k[1], inv_k1, p) as f64 / pf;
            let f1 = mod_mul(k[2], inv_k1, p) as f64 / pf;
            let f2 = mod_mul(k[3], inv_k1, p) as f64 / pf;

            let mut winf_sum = 0i32;
            let mut winf_cnt = 0i32;
            let mut pair_sum = 0i32;
            let mut pair_cnt = 0i32;
            let mut all_p1 = true;
            for j in 1..16 {
                let tv = dot4(&curve.tropes[j], &k, p);
                // Normalize by K1 for projective sign consistency
                let tv_n = mod_mul(tv, inv_k1, p);
                let lg = legendre(tv_n, p);
                if lg == 1 {
                    if is_sub { trope_sub_plus1 += 1; } else { trope_unif_plus1 += 1; }
                } else if lg == -1 {
                    all_p1 = false;
                    if is_sub { trope_sub_neg1 += 1; } else { trope_unif_neg1 += 1; }
                }
                if j <= 5 {
                    if lg != 0 { winf_sum += i32::from(lg); winf_cnt += 1; }
                } else if lg != 0 {
                    pair_sum += i32::from(lg); pair_cnt += 1;
                }
            }
            let f3 = if winf_cnt > 0 { winf_sum as f64 / winf_cnt as f64 } else { 0.0 };
            let f4 = if pair_cnt > 0 { pair_sum as f64 / pair_cnt as f64 } else { 0.0 };
            let f5 = if all_p1 { 1.0 } else { 0.0 };

            let sq = curve.gaudry.from_cf(k);
            let f6 = if sq[0] != 0 {
                mod_mul(sq[1], mod_inv(sq[0], p), p) as f64 / pf
            } else {
                0.0
            };
            // Check whether translating by T1 (nodes_div[1]) shares an x-coordinate (gcd(u_D, u_{D+T1}) != 1)
            let dt = cantor_add(d, &curve.nodes_div[1], &curve.f_c5, p);
            let (g, _, _) = Poly::xgcd(&d.u, &dt.u, p);
            let f7 = if g.deg() >= 1 { 1.0 } else { 0.0 };
            [f0, f1, f2, f3, f4, f5, f6, f7]
        };

        for _ in 0..cfg.p2_kummer_samples {
            let k = 1 + rng_p2.gen_range(curve.r1 - 1);
            let d_sub = curve.hat_phi(curve.ec1.mul(k, curve.g1), EcPt::Inf);
            let fs = extract(&d_sub, true);
            for i in 0..8 {
                sub_feats[i].push(fs[i]);
            }
            k_lsb_labels.push((k & 1) == 1);
            k_msb_labels.push(k > curve.r1 / 2);
            k_norm_vals.push(k as f64 / curve.r1 as f64);

            let p1 = curve.ec1.random_point(&mut rng_p2);
            let p2 = curve.ec2.random_point(&mut rng_p2);
            let d_unif = cantor_add(
                &curve.hat_phi(p1, p2),
                &curve.nodes_div[(rng_p2.next_u64() as usize) & 15],
                &curve.f_c5,
                p,
            );
            let fu = extract(&d_unif, false);
            for i in 0..8 {
                unif_feats[i].push(fu[i]);
            }
        }
    }

    let mut p2b_feature_rows = Vec::new();
    let mut p2b_max_scalar_abs_z = 0.0f64;
    let mut p2b_max_scalar_r2 = 0.0f64;
    let mut p2b_max_auc_dev = 0.0f64;
    let mut p2b_trope_sep_z = 0.0f64;

    for i in 0..8 {
        let n = sub_feats[i].len() as f64;
        let ms = sub_feats[i].iter().sum::<f64>() / n;
        let mu = unif_feats[i].iter().sum::<f64>() / n;
        let vs = sub_feats[i].iter().map(|&v| (v - ms).powi(2)).sum::<f64>() / n;
        let vu = unif_feats[i].iter().map(|&v| (v - mu).powi(2)).sum::<f64>() / n;
        let se_diff = ((vs + vu) / n).sqrt();
        let z_sub_vs_unif = if se_diff > 1e-12 { (ms - mu) / se_diff } else { 0.0 };
        if i == 5 {
            p2b_trope_sep_z = z_sub_vs_unif.abs();
        }
        let auc_lsb = roc_auc(&sub_feats[i], &k_lsb_labels);
        let auc_msb = roc_auc(&sub_feats[i], &k_msb_labels);
        let (r2_k, z_k) = pearson_r2_and_z(&sub_feats[i], &k_norm_vals);
        p2b_max_scalar_abs_z = p2b_max_scalar_abs_z.max(z_k.abs());
        p2b_max_scalar_r2 = p2b_max_scalar_r2.max(r2_k);
        p2b_max_auc_dev = p2b_max_auc_dev.max((auc_lsb - 0.5).abs()).max((auc_msb - 0.5).abs());

        p2b_feature_rows.push(format!(
            "{{\"feature\":\"{}\",\"sub_mean\":{ms:.6},\"unif_mean\":{mu:.6},\"z_sub_vs_unif\":{z_sub_vs_unif:.2},\"auc_k_lsb\":{auc_lsb:.5},\"auc_k_msb\":{auc_msb:.5},\"r2_k\":{r2_k:.6},\"z_k\":{z_k:.3}}}",
            feat_names[i]
        ));
    }

    // ------------------------------------------------------------------------
    // PANEL 2C: Live Reverse-Gluing Gaudry g=2 IC vs Cold E_1 Pollard Rho (12..18b)
    // ------------------------------------------------------------------------
    let mut ic_curves: Vec<SplitGenus2> = Vec::new();
    for &bits in &cfg.p2_ic_bits {
        for _ in 0..cfg.p2_ic_curves_per_bit {
            ic_curves.push(find_split_curve(bits, &mut rng_p2));
        }
    }
    let mut p2c_rows = Vec::new();
    let mut p2c_logp = Vec::new();
    let mut p2c_log_rho = Vec::new();
    let mut p2c_log_opt = Vec::new();
    let mut p2c_log_cls = Vec::new();
    let mut p2c_rho_ok = 0u64;
    let mut p2c_opt_ok = 0u64;
    let mut p2c_cls_ok = 0u64;
    let mut p2c_total = 0u64;
    type IcBitStats = (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>);
    let mut p2c_by_bit: HashMap<u32, IcBitStats> = HashMap::new();

    for (ci, curve) in ic_curves.iter().enumerate() {
        let p = curve.p;
        let opt_fb = ((p as f64) * cfg.p2_opt_fb_frac).round() as u64;
        let cls_fb = (cfg.p2_classic_fb_coeff * (p as f64).powf(2.0 / 3.0)).round() as u64;
        for ti in 0..cfg.p2_ic_targets {
            let k_true = 2 + rng_p2.gen_range(curve.r1 - 3);
            let q1 = curve.ec1.mul(k_true, curve.g1);
            let s_rho = solve_ec_rho(&curve.ec1, curve.g1, q1, curve.r1, cfg.p2_rho_walks, false, &mut rng_p2);
            let s_opt = solve_reverse_gaudry_ic(curve, curve.g1, q1, opt_fb, &mut rng_p2);
            let s_cls = solve_reverse_gaudry_ic(curve, curve.g1, q1, cls_fb, &mut rng_p2);
            p2c_total += 1;
            if s_rho.verified { p2c_rho_ok += 1; }
            if s_opt.verified { p2c_opt_ok += 1; }
            if s_cls.verified { p2c_cls_ok += 1; }

            let rho_tot = s_rho.group_ops as f64;
            let opt_tot = (s_opt.group_ops + s_opt.fb_ops) as f64;
            let cls_tot = (s_cls.group_ops + s_cls.fb_ops) as f64;

            p2c_logp.push((p as f64).log2());
            p2c_log_rho.push(rho_tot.log2());
            p2c_log_opt.push(opt_tot.log2());
            p2c_log_cls.push(cls_tot.log2());

            let entry = p2c_by_bit.entry(curve.bits).or_default();
            entry.0.push(rho_tot);
            entry.1.push(opt_tot);
            entry.2.push(cls_tot);
            entry.3.push(s_rho.wall_us);
            entry.4.push(s_opt.wall_us);
            entry.5.push(s_cls.wall_us);

            p2c_rows.push(format!(
                "{{\"curve_id\":{ci},\"target_id\":{ti},\"bits\":{},\"p\":{p},\"r1\":{},\"rho_ops\":{},\"opt_fb_lim\":{opt_fb},\"opt_trials\":{},\"opt_fb_ops\":{},\"opt_rels\":{},\"cls_fb_lim\":{cls_fb},\"cls_trials\":{},\"cls_fb_ops\":{},\"cls_rels\":{},\"rho_wall_us\":{:.2},\"opt_wall_us\":{:.2},\"cls_wall_us\":{:.2},\"all_verified\":{}}}",
                curve.bits, curve.r1, s_rho.group_ops,
                s_opt.group_ops, s_opt.fb_ops, s_opt.smooth_rels,
                s_cls.group_ops, s_cls.fb_ops, s_cls.smooth_rels,
                s_rho.wall_us, s_opt.wall_us, s_cls.wall_us,
                s_rho.verified && s_opt.verified && s_cls.verified
            ));
        }
    }
    let p2c_rho_ols = ols_fit(&p2c_logp, &p2c_log_rho);
    let p2c_opt_ols = ols_fit(&p2c_logp, &p2c_log_opt);
    let p2c_cls_ols = ols_fit(&p2c_logp, &p2c_log_cls);
    let mut p2c_bit_summary = Vec::new();
    let mut p2c_18b_opt_penalty = 0.0f64;
    let mut p2c_18b_cls_penalty = 0.0f64;
    for &bits in &cfg.p2_ic_bits {
        let (ro, oo, co, rw, ow, cw) = &p2c_by_bit[&bits];
        let mr = ro.iter().sum::<f64>() / ro.len() as f64;
        let mo = oo.iter().sum::<f64>() / oo.len() as f64;
        let mc = co.iter().sum::<f64>() / co.len() as f64;
        let mrw = rw.iter().sum::<f64>() / rw.len() as f64;
        let mow = ow.iter().sum::<f64>() / ow.len() as f64;
        let mcw = cw.iter().sum::<f64>() / cw.len() as f64;
        if bits == *cfg.p2_ic_bits.last().unwrap() {
            p2c_18b_opt_penalty = mo / mr;
            p2c_18b_cls_penalty = mc / mr;
        }
        p2c_bit_summary.push(format!(
            "{{\"bits\":{bits},\"mean_rho_ops\":{mr:.2},\"mean_opt_ops\":{mo:.2},\"mean_cls_ops\":{mc:.2},\"opt_penalty\":{:.3},\"cls_penalty\":{:.3},\"mean_rho_wall_us\":{mrw:.2},\"mean_opt_wall_us\":{mow:.2},\"mean_cls_wall_us\":{mcw:.2}}}",
            mo / mr, mc / mr
        ));
    }

    // ------------------------------------------------------------------------
    // PANEL 3A: 2-Torsion Disjointness & Symmetry Collapse + Live Neg-Quotient
    // ------------------------------------------------------------------------
    let mut rng_p3 = SplitMix64::new(cfg.seed_uint64.wrapping_add(cfg.p3_seed_offset));
    let mut p3_disjoint_curves = 0u64;
    let mut p3_nonid_tors2_hits = 0u64;
    let mut p3_tors2_preserves_subgroup = 0u64;
    let mut p3_tors2_tested = 0u64;

    for curve in &split_curves {
        // Every nonzero T in Jac(C_5)[2] has order 2; since gcd(2, r1) = 1, [r1]T == T != O!
        // Verify explicitly across all 15 nonzero nodes AND across 64 subgroup multiples D = hat_Phi(k*G1, O).
        let mut curve_ok = true;
        for ni in 1..16 {
            let t_node = curve.nodes_div[ni];
            // Check [2]T == O and [r1]T == T != O
            if cantor_add(&t_node, &t_node, &curve.f_c5, curve.p) != Divisor::identity()
                || cantor_mul(curve.r1, t_node, &curve.f_c5, curve.p) != t_node
            {
                curve_ok = false;
            }
            p3_tors2_tested += 1;
            let k = 1 + rng_p3.gen_range(curve.r1 - 1);
            let d = curve.hat_phi(curve.ec1.mul(k, curve.g1), EcPt::Inf);
            if d == t_node {
                p3_nonid_tors2_hits += 1;
                curve_ok = false;
            }
            let dt = cantor_add(&d, &t_node, &curve.f_c5, curve.p);
            // dt is in hat_Phi(<G1>, O) iff [r1]dt == O AND phi_2(dt) == O
            if cantor_mul(curve.r1, dt, &curve.f_c5, curve.p) == Divisor::identity() {
                p3_tors2_preserves_subgroup += 1;
                curve_ok = false;
            }
        }
        // Also check 64 random multiples against all 15 nonzero nodes
        for _ in 0..64 {
            let k = 1 + rng_p3.gen_range(curve.r1 - 1);
            let d = curve.hat_phi(curve.ec1.mul(k, curve.g1), EcPt::Inf);
            for ni in 1..16 {
                if d == curve.nodes_div[ni] {
                    p3_nonid_tors2_hits += 1;
                    curve_ok = false;
                }
            }
        }
        if curve_ok {
            p3_disjoint_curves += 1;
        }
    }

    // Live negation-quotiented vs unquotiented rho (24 targets across 12..18b)
    let mut neg_unq_ops_sum = 0.0f64;
    let mut neg_quo_ops_sum = 0.0f64;
    let mut neg_verified = 0u64;
    let mut neg_total = 0u64;
    for &bits in &cfg.p3_neg_bits {
        let curve = find_split_curve(bits, &mut rng_p3);
        for _ in 0..cfg.p3_neg_targets_per_bit {
            let k_true = 2 + rng_p3.gen_range(curve.r1 - 3);
            let q1 = curve.ec1.mul(k_true, curve.g1);
            let s_unq = solve_ec_rho(&curve.ec1, curve.g1, q1, curve.r1, cfg.p2_rho_walks, false, &mut rng_p3);
            let s_quo = solve_ec_rho(&curve.ec1, curve.g1, q1, curve.r1, cfg.p2_rho_walks, true, &mut rng_p3);
            let norm = (std::f64::consts::FRAC_PI_2 * (curve.r1 as f64)).sqrt();
            neg_unq_ops_sum += s_unq.group_ops as f64 / norm;
            neg_quo_ops_sum += s_quo.group_ops as f64 / norm;
            neg_total += 1;
            if s_unq.verified && s_quo.verified {
                neg_verified += 1;
            }
        }
    }
    let neg_speedup = neg_unq_ops_sum / neg_quo_ops_sum.max(1e-9);

    // ------------------------------------------------------------------------
    // PANEL 3B: Projective Parity (1,000 checks) & 200,000-Step Microbenchmark
    // ------------------------------------------------------------------------
    let bench_curve = split_curves.last().unwrap(); // 22-bit split curve
    let mut parity_mont_ok = 0u64;
    let mut parity_jac_ok = 0u64;
    let mut parity_kummer_ok = 0u64;
    let mut dummy_ops = OpCounter::new();
    let g_sw = bench_curve.sw1.to_sw(bench_curve.g1);
    let g_aff = (g_sw.0, g_sw.1);

    for _ in 0..cfg.p3_parity_checks {
        let k = 2 + rng_p3.gen_range(bench_curve.r1 - 3);
        let p_ref = bench_curve.ec1.mul(k, bench_curve.g1);
        // 1. Montgomery x-only ladder vs affine E1
        let mx_lad = bench_curve.mont1.ladder(k, bench_curve.g1, &mut dummy_ops);
        let mx_ref = bench_curve.mont1.to_mont_x(p_ref);
        if bench_curve.mont1.proj_eq(mx_lad, mx_ref) {
            parity_mont_ok += 1;
        }
        // 2. Jacobian mixed-addition step vs affine E1
        let j_plus = bench_curve.sw1.madd(bench_curve.sw1.to_sw(p_ref), g_aff, &mut dummy_ops);
        if bench_curve.sw1.to_ec(j_plus) == bench_curve.ec1.add(p_ref, bench_curve.g1) {
            parity_jac_ok += 1;
        }
        // 3. Gaudry Squared Kummer ladder vs Cantor scalar mult
        let d_base = bench_curve.hat_phi(bench_curve.g1, EcPt::Inf);
        let k_base = bench_curve.gaudry.from_cf(bench_curve.mumford_to_cf(&d_base));
        if let Some(k_lad) = bench_curve.gaudry.ladder(k, k_base, &mut dummy_ops) {
            let d_ref = cantor_mul(k, d_base, &bench_curve.f_c5, bench_curve.p);
            let k_ref = bench_curve.gaudry.from_cf(bench_curve.mumford_to_cf(&d_ref));
            if bench_curve.gaudry.proj_eq(k_lad, k_ref) {
                parity_kummer_ok += 1;
            }
        }
    }

    // Live 200,000-step projective microbenchmark (exact op counts + wall ns/step)
    let steps = cfg.p3_microbench_steps;
    let (x_base_m, _) = bench_curve.mont1.to_mont_x(bench_curve.g1);
    let mut ops_m_dbladd = OpCounter::new();
    let t_m = Instant::now();
    let mut m0 = bench_curve.mont1.to_mont_x(bench_curve.ec1.mul(3, bench_curve.g1));
    let mut m1 = bench_curve.mont1.to_mont_x(bench_curve.ec1.mul(4, bench_curve.g1));
    for _ in 0..steps {
        let (d, a) = bench_curve.mont1.xdbladd_norm(m0, m1, x_base_m, &mut ops_m_dbladd);
        m0 = d;
        m1 = a;
    }
    let ns_mont_dbladd = t_m.elapsed().as_nanos() as f64 / steps as f64;
    let sink_m = m0.0 ^ m1.1;

    // Native E1 Jacobian mixed-addition r-adding walk step (11 mul+sq/step)
    let mut j_table = [(0u64, 0u64); 16];
    for (idx, slot) in j_table.iter_mut().enumerate() {
        let pt = bench_curve.ec1.mul(3 + idx as u64 * 7, bench_curve.g1);
        let swp = bench_curve.sw1.to_sw(pt);
        *slot = (swp.0, swp.1);
    }
    let mut ops_jac_step = OpCounter::new();
    let t_j = Instant::now();
    let mut j_cur = bench_curve.sw1.to_sw(bench_curve.ec1.mul(19, bench_curve.g1));
    for _ in 0..steps {
        let idx = (j_cur.0 as usize) & 15;
        j_cur = bench_curve.sw1.madd(j_cur, j_table[idx], &mut ops_jac_step);
    }
    let ns_jac_step = t_j.elapsed().as_nanos() as f64 / steps as f64;
    let sink_j = j_cur.0 ^ j_cur.2;

    // Gaudry Fast Squared Kummer xDBLADD (28 mul+sq/step)
    let d_k1 = bench_curve.hat_phi(bench_curve.g1, EcPt::Inf);
    let d_k3 = cantor_mul(3, d_k1, &bench_curve.f_c5, bench_curve.p);
    let d_k4 = cantor_mul(4, d_k1, &bench_curve.f_c5, bench_curve.p);
    let k_base = bench_curve.gaudry.from_cf(bench_curve.mumford_to_cf(&d_k1));
    let diff_w = bench_curve.gaudry.precompute_diff(k_base).unwrap();
    let mut ops_k_dbladd = OpCounter::new();
    let t_k = Instant::now();
    let mut k0 = bench_curve.gaudry.from_cf(bench_curve.mumford_to_cf(&d_k3));
    let mut k1 = bench_curve.gaudry.from_cf(bench_curve.mumford_to_cf(&d_k4));
    for _ in 0..steps {
        let (d, a) = bench_curve.gaudry.xdbladd_precomp(k0, k1, diff_w, &mut ops_k_dbladd);
        k0 = d;
        k1 = a;
    }
    let ns_kummer_dbladd = t_k.elapsed().as_nanos() as f64 / steps as f64;
    let sink_k = k0[0] ^ k1[3];

    // Gaudry Fast Squared Kummer single xADD step (14 mul+sq/step)
    let mut ops_k_xadd = OpCounter::new();
    let t_kx = Instant::now();
    let mut kx0 = k0;
    let mut kx1 = k1;
    for _ in 0..steps {
        let nx = bench_curve.gaudry.xadd_precomp(kx0, kx1, diff_w, &mut ops_k_xadd);
        kx0 = kx1;
        kx1 = nx;
    }
    let ns_kummer_xadd = t_kx.elapsed().as_nanos() as f64 / steps as f64;
    let sink_kx = kx0[1] ^ kx1[2];

    let total_wall_s = total_t0.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // Serialize deterministic results.json
    // ------------------------------------------------------------------------
    let mut out = String::with_capacity(32768);
    let _ = writeln!(out, "{{");
    let _ = writeln!(out, "  \"study_id\": \"PRIME-KUMMER-SURFACE-RICHELOT-DIFFADD-20261225\",");
    let _ = writeln!(out, "  \"spec_id\": \"EXP-PKSR-001\",");
    let _ = writeln!(out, "  \"total_wall_s\": {total_wall_s:.4},");

    // Panel 1 summary
    let _ = writeln!(out, "  \"panel1_summary\": {{");
    let _ = writeln!(out, "    \"algebraic_curves\": {},", split_curves.len());
    let _ = writeln!(out, "    \"total_checks\": {p1a_total_checks},");
    let _ = writeln!(out, "    \"richelot_fwd_ok\": {p1a_richelot_fwd_ok},");
    let _ = writeln!(out, "    \"richelot_dual_ok\": {p1a_richelot_dual_ok},");
    let _ = writeln!(out, "    \"cf_quartic_ok\": {p1a_cf_quartic_ok},");
    let _ = writeln!(out, "    \"gaudry_quartic_ok\": {p1a_gaudry_quartic_ok},");
    let _ = writeln!(out, "    \"xdbl_ok\": {p1a_xdbl_ok},");
    let _ = writeln!(out, "    \"xadd_ok\": {p1a_xadd_ok},");
    let _ = writeln!(out, "    \"xadd_total\": {p1a_xadd_total},");
    let _ = writeln!(out, "    \"incidence_16_6_curves\": {p1a_incidence_16_6_curves},");
    let _ = writeln!(out, "    \"forward_dlp_total\": {p1b_total},");
    let _ = writeln!(out, "    \"forward_dlp_split_verified\": {p1b_split_verified},");
    let _ = writeln!(out, "    \"forward_dlp_generic_verified\": {p1b_gen_verified},");
    let _ = writeln!(out, "    \"forward_split_ols_slope\": {:.5},", p1b_split_ols.slope);
    let _ = writeln!(out, "    \"forward_split_ols_ci95\": [{:.5}, {:.5}],", p1b_split_ols.ci95_lo, p1b_split_ols.ci95_hi);
    let _ = writeln!(out, "    \"forward_generic_ols_slope\": {:.5},", p1b_gen_ols.slope);
    let _ = writeln!(out, "    \"forward_generic_ols_ci95\": [{:.5}, {:.5}],", p1b_gen_ols.ci95_lo, p1b_gen_ols.ci95_hi);
    let _ = writeln!(out, "    \"forward_20b_op_speedup\": {p1b_max_bit_op_speedup:.3},");
    let _ = writeln!(out, "    \"forward_20b_wall_speedup\": {p1b_max_bit_wall_speedup:.3},");
    let _ = writeln!(out, "    \"forward_by_bit\": [{}],", p1b_bit_summary.join(", "));
    let _ = writeln!(out, "    \"algebraic_curve_rows\": [{}],", p1a_curve_rows.join(", "));
    let _ = writeln!(out, "    \"forward_dlp_rows\": [{}]", p1b_rows.join(", "));
    let _ = writeln!(out, "  }},");

    // Panel 2 summary
    let unif_rate = smooth_unif_hits as f64 / smooth_total_samples as f64;
    let comp_rate = smooth_comp_hits as f64 / smooth_total_samples as f64;
    let pp_rate = smooth_pure_prefix_hits as f64 / smooth_total_samples as f64;
    let pi_rate = smooth_pure_iota_hits as f64 / smooth_total_samples as f64;
    let theory_rate = smooth_theory_sum / smooth_total_samples as f64;
    let comp_enrich = comp_rate / theory_rate;
    let unif_enrich = unif_rate / theory_rate;
    let pi_w1_frac = if smooth_pure_iota_hits > 0 {
        smooth_pure_iota_weight1_hits as f64 / smooth_pure_iota_hits as f64
    } else {
        1.0
    };
    let trope_sub_plus1_frac = trope_sub_plus1 as f64 / (trope_sub_plus1 + trope_sub_neg1).max(1) as f64;
    let trope_unif_plus1_frac = trope_unif_plus1 as f64 / (trope_unif_plus1 + trope_unif_neg1).max(1) as f64;

    let _ = writeln!(out, "  \"panel2_summary\": {{");
    let _ = writeln!(out, "    \"smooth_total_samples\": {smooth_total_samples},");
    let _ = writeln!(out, "    \"smooth_theory_rate\": {theory_rate:.6},");
    let _ = writeln!(out, "    \"smooth_unif_rate\": {unif_rate:.6},");
    let _ = writeln!(out, "    \"smooth_comp_rate\": {comp_rate:.6},");
    let _ = writeln!(out, "    \"smooth_pure_prefix_rate\": {pp_rate:.6},");
    let _ = writeln!(out, "    \"smooth_pure_iota_rate\": {pi_rate:.6},");
    let _ = writeln!(out, "    \"smooth_unif_enrichment\": {unif_enrich:.4},");
    let _ = writeln!(out, "    \"smooth_comp_enrichment\": {comp_enrich:.4},");
    let _ = writeln!(out, "    \"smooth_max_abs_z_unif\": {smooth_max_abs_z_unif:.3},");
    let _ = writeln!(out, "    \"smooth_max_abs_z_comp\": {smooth_max_abs_z_comp:.3},");
    let _ = writeln!(out, "    \"smooth_pure_iota_weight1_frac\": {pi_w1_frac:.6},");
    let _ = writeln!(out, "    \"prime_e1_curves\": {},", prime_e1_rows.len());
    let _ = writeln!(out, "    \"prime_e1_total_samples\": {prime_e1_total_samples},");
    let _ = writeln!(out, "    \"prime_e1_asym_prefix_hits\": {prime_e1_asym_hits},");
    let _ = writeln!(out, "    \"prime_e1_sym_hits\": {prime_e1_sym_hits},");
    let _ = writeln!(out, "    \"prime_e1_sym_weight1_hits\": {prime_e1_sym_w1_hits},");
    let _ = writeln!(out, "    \"trope_sub_plus1_frac\": {trope_sub_plus1_frac:.6},");
    let _ = writeln!(out, "    \"trope_unif_plus1_frac\": {trope_unif_plus1_frac:.6},");
    let _ = writeln!(out, "    \"trope_sub_vs_unif_z\": {p2b_trope_sep_z:.2},");
    let _ = writeln!(out, "    \"kummer_max_scalar_abs_z\": {p2b_max_scalar_abs_z:.3},");
    let _ = writeln!(out, "    \"kummer_max_scalar_r2\": {p2b_max_scalar_r2:.6},");
    let _ = writeln!(out, "    \"kummer_max_auc_dev_from_half\": {p2b_max_auc_dev:.5},");
    let _ = writeln!(out, "    \"live_ic_targets\": {p2c_total},");
    let _ = writeln!(out, "    \"live_ic_rho_verified\": {p2c_rho_ok},");
    let _ = writeln!(out, "    \"live_ic_opt_verified\": {p2c_opt_ok},");
    let _ = writeln!(out, "    \"live_ic_cls_verified\": {p2c_cls_ok},");
    let _ = writeln!(out, "    \"live_ic_total_verified\": {},", p2c_rho_ok + p2c_opt_ok + p2c_cls_ok);
    let _ = writeln!(out, "    \"rho_ols_slope\": {:.5},", p2c_rho_ols.slope);
    let _ = writeln!(out, "    \"rho_ols_ci95\": [{:.5}, {:.5}],", p2c_rho_ols.ci95_lo, p2c_rho_ols.ci95_hi);
    let _ = writeln!(out, "    \"opt_fb_ols_slope\": {:.5},", p2c_opt_ols.slope);
    let _ = writeln!(out, "    \"opt_fb_ols_ci95\": [{:.5}, {:.5}],", p2c_opt_ols.ci95_lo, p2c_opt_ols.ci95_hi);
    let _ = writeln!(out, "    \"classic_fb_ols_slope\": {:.5},", p2c_cls_ols.slope);
    let _ = writeln!(out, "    \"classic_fb_ols_ci95\": [{:.5}, {:.5}],", p2c_cls_ols.ci95_lo, p2c_cls_ols.ci95_hi);
    let _ = writeln!(out, "    \"penalty_18b_opt_vs_rho\": {p2c_18b_opt_penalty:.3},");
    let _ = writeln!(out, "    \"penalty_18b_classic_vs_rho\": {p2c_18b_cls_penalty:.3},");
    let _ = writeln!(out, "    \"kummer_features\": [{}],", p2b_feature_rows.join(", "));
    let _ = writeln!(out, "    \"live_ic_by_bit\": [{}],", p2c_bit_summary.join(", "));
    let _ = writeln!(out, "    \"smooth_curve_rows\": [{}],", p2a_rows.join(", "));
    let _ = writeln!(out, "    \"prime_e1_rows\": [{}],", prime_e1_rows.join(", "));
    let _ = writeln!(out, "    \"live_ic_rows\": [{}]", p2c_rows.join(", "));
    let _ = writeln!(out, "  }},");

    // Panel 3 summary
    let m_mulsq = ops_m_dbladd.total_mul_sq() as f64 / steps as f64;
    let j_mulsq = ops_jac_step.total_mul_sq() as f64 / steps as f64;
    let k_mulsq = ops_k_dbladd.total_mul_sq() as f64 / steps as f64;
    let kx_mulsq = ops_k_xadd.total_mul_sq() as f64 / steps as f64;
    let _ = writeln!(out, "  \"panel3_summary\": {{");
    let _ = writeln!(out, "    \"curves_checked\": {},", split_curves.len());
    let _ = writeln!(out, "    \"disjoint_curves\": {p3_disjoint_curves},");
    let _ = writeln!(out, "    \"nonid_tors2_hits\": {p3_nonid_tors2_hits},");
    let _ = writeln!(out, "    \"tors2_preserves_subgroup\": {p3_tors2_preserves_subgroup},");
    let _ = writeln!(out, "    \"tors2_translates_tested\": {p3_tors2_tested},");
    let _ = writeln!(out, "    \"kummer_full_aut_order\": 32,");
    let _ = writeln!(out, "    \"usable_subgroup_sym_order\": 2,");
    let _ = writeln!(out, "    \"neg_quotient_targets\": {neg_total},");
    let _ = writeln!(out, "    \"neg_quotient_verified\": {neg_verified},");
    let _ = writeln!(out, "    \"neg_quotient_speedup\": {neg_speedup:.4},");
    let _ = writeln!(out, "    \"parity_checks\": {},", cfg.p3_parity_checks);
    let _ = writeln!(out, "    \"parity_mont_ok\": {parity_mont_ok},");
    let _ = writeln!(out, "    \"parity_jac_ok\": {parity_jac_ok},");
    let _ = writeln!(out, "    \"parity_kummer_ok\": {parity_kummer_ok},");
    let _ = writeln!(out, "    \"microbench_steps\": {steps},");
    let _ = writeln!(out, "    \"mont_xdbladd_mulsq_per_step\": {m_mulsq:.2},");
    let _ = writeln!(out, "    \"jac_madd_mulsq_per_step\": {j_mulsq:.2},");
    let _ = writeln!(out, "    \"kummer_xdbladd_mulsq_per_step\": {k_mulsq:.2},");
    let _ = writeln!(out, "    \"kummer_xadd_mulsq_per_step\": {kx_mulsq:.2},");
    let _ = writeln!(out, "    \"kummer_vs_mont_mulsq_ratio\": {:.4},", k_mulsq / m_mulsq);
    let _ = writeln!(out, "    \"kummer_vs_jac_mulsq_ratio\": {:.4},", k_mulsq / j_mulsq);
    let _ = writeln!(out, "    \"mont_xdbladd_ns_per_step\": {ns_mont_dbladd:.2},");
    let _ = writeln!(out, "    \"jac_madd_ns_per_step\": {ns_jac_step:.2},");
    let _ = writeln!(out, "    \"kummer_xdbladd_ns_per_step\": {ns_kummer_dbladd:.2},");
    let _ = writeln!(out, "    \"kummer_xadd_ns_per_step\": {ns_kummer_xadd:.2},");
    let _ = writeln!(out, "    \"kummer_vs_mont_wall_ratio\": {:.4},", ns_kummer_dbladd / ns_mont_dbladd.max(1e-6));
    let _ = writeln!(out, "    \"kummer_vs_jac_wall_ratio\": {:.4},", ns_kummer_dbladd / ns_jac_step.max(1e-6));
    let _ = writeln!(out, "    \"bench_sink\": {}", sink_m ^ sink_j ^ sink_k ^ sink_kx);
    let _ = writeln!(out, "  }}");
    let _ = writeln!(out, "}}");
    out
}

// ============================================================================
// 10. Release Unit Tests (< 1 s)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_richelot_and_kummer_identities_exact() {
        let mut rng = SplitMix64::new(123456789);
        let curve = find_split_curve(12, &mut rng);
        let p = curve.p;
        // 16_6 incidence
        for t in &curve.tropes {
            assert_eq!(curve.nodes_cf.iter().filter(|n| dot4(t, n, p) == 0).count(), 6);
        }
        for n in &curve.nodes_cf {
            assert_eq!(curve.tropes.iter().filter(|t| dot4(t, n, p) == 0).count(), 6);
            assert_eq!(curve.cf_quartic(*n), 0);
        }
        // Richelot + Cassels-Flynn + Gaudry xDBL/xADD parity
        let mut ops = OpCounter::new();
        for _ in 0..64 {
            let p1 = curve.ec1.random_point(&mut rng);
            let p2 = curve.ec2.random_point(&mut rng);
            let d = curve.hat_phi(p1, p2);
            let (q1, q2) = curve.phi_forward(&d);
            assert_eq!(q1, curve.ec1.add(p1, p1));
            assert_eq!(q2, curve.ec2.add(p2, p2));
            let d_arb = cantor_add(&d, &curve.nodes_div[(rng.next_u64() as usize) & 15], &curve.f_c5, p);
            let (a1, a2) = curve.phi_forward(&d_arb);
            let d2 = cantor_add(&d_arb, &d_arb, &curve.f_c5, p);
            assert_eq!(curve.hat_phi(a1, a2), d2);
            let cf = curve.mumford_to_cf(&d_arb);
            assert_eq!(curve.cf_quartic(cf), 0);
            let sq = curve.gaudry.from_cf(cf);
            assert_eq!(curve.gaudry.eval_quartic(sq), 0);
            let sq2 = curve.gaudry.xdbl(sq, &mut ops);
            let sq2_ref = curve.gaudry.from_cf(curve.mumford_to_cf(&d2));
            assert!(curve.gaudry.proj_eq(sq2, sq2_ref));
        }
    }

    #[test]
    fn test_forward_split_and_reverse_gaudry_solves() {
        let mut rng = SplitMix64::new(987654321);
        let curve = find_split_curve(12, &mut rng);
        // Forward split-Jacobian DLP
        let ord_jac = curve.r1 * curve.r2;
        let base_d = curve.hat_phi(curve.g1, curve.g2);
        let k_jac = 2 + rng.gen_range(ord_jac - 3);
        let q_jac = cantor_mul(k_jac, base_d, &curve.f_c5, curve.p);
        let fwd = solve_forward_split_jac(&curve, &base_d, &q_jac, 16, &mut rng);
        assert!(fwd.verified);
        assert_eq!(fwd.k_rec, k_jac);

        // Reverse Gaudry g=2 IC + cold E1 rho
        let k_e1 = 2 + rng.gen_range(curve.r1 - 3);
        let q_e1 = curve.ec1.mul(k_e1, curve.g1);
        let rho = solve_ec_rho(&curve.ec1, curve.g1, q_e1, curve.r1, 16, false, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, k_e1);
        let ic = solve_reverse_gaudry_ic(&curve, curve.g1, q_e1, curve.p / 2, &mut rng);
        assert!(ic.verified);
        assert_eq!(ic.k_rec, k_e1);
    }

    #[test]
    fn test_projective_montgomery_jacobian_and_kummer_ladders() {
        let mut rng = SplitMix64::new(55555555);
        let curve = find_split_curve(14, &mut rng);
        let mut ops = OpCounter::new();
        let d_base = curve.hat_phi(curve.g1, EcPt::Inf);
        let k_base = curve.gaudry.from_cf(curve.mumford_to_cf(&d_base));
        let g_sw = curve.sw1.to_sw(curve.g1);
        for _ in 0..32 {
            let k = 2 + rng.gen_range(curve.r1 - 3);
            let p_ref = curve.ec1.mul(k, curve.g1);
            assert!(curve.mont1.proj_eq(
                curve.mont1.ladder(k, curve.g1, &mut ops),
                curve.mont1.to_mont_x(p_ref),
            ));
            let j_next = curve.sw1.madd(curve.sw1.to_sw(p_ref), (g_sw.0, g_sw.1), &mut ops);
            assert_eq!(curve.sw1.to_ec(j_next), curve.ec1.add(p_ref, curve.g1));
            let k_lad = curve.gaudry.ladder(k, k_base, &mut ops).unwrap();
            let k_ref = curve.gaudry.from_cf(curve.mumford_to_cf(&cantor_mul(k, d_base, &curve.f_c5, curve.p)));
            assert!(curve.gaudry.proj_eq(k_lad, k_ref));
        }
    }

    #[test]
    fn test_15_tropes_constant_legendre_and_tors2_disjoint() {
        let mut rng = SplitMix64::new(246813579);
        let curve = find_split_curve(12, &mut rng);
        let p = curve.p;
        for k in 1..curve.r1.min(64) {
            let d = curve.hat_phi(curve.ec1.mul(k, curve.g1), EcPt::Inf);
            let cf = curve.mumford_to_cf(&d);
            let inv_k1 = mod_inv(cf[0], p);
            for j in 1..16 {
                let tv = mod_mul(dot4(&curve.tropes[j], &cf, p), inv_k1, p);
                assert!(legendre(tv, p) >= 0);
            }
            for ni in 1..16 {
                assert_ne!(d, curve.nodes_div[ni]);
            }
        }
    }

    #[test]
    fn test_prime_order_bielliptic_zero_2torsion() {
        let mut rng = SplitMix64::new(135792468);
        let pe = find_prime_order_bielliptic(12, &mut rng);
        assert!(is_prime_u64(pe.ord_r));
        assert_eq!(pe.ec1.mul(pe.ord_r, pe.g1), EcPt::Inf);
        assert_ne!(pe.ec1.mul(2, pe.g1), EcPt::Inf);
    }
}
