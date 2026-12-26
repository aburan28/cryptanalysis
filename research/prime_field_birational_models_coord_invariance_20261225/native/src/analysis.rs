//! Statistical & cryptanalytic engines: F_p Berlekamp-Massey, PGL_2(F_p) Mobius transforms,
//! exact 13-smoothness density, ROC AUC, Miller-Madow MI_bc, OLS regression, and native 4-model
//! W=16 negation Pollard rho.

use crate::fp::{legendre, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, SplitMix64};
use crate::models::{
    EPoint, EdwardsCurve, HPoint, HessianCurve, MPoint, MontgomeryCurve, OpCounter, WPoint,
    WeierstrassCurve,
};
use std::collections::HashMap;

// ============================================================================
// 1. Exact Berlekamp-Massey over F_p
// ============================================================================

/// Exact linear complexity LC(seq) over F_p.
pub fn berlekamp_massey_fp(seq: &[u64], p: u64) -> usize {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l: usize = 0;
    let mut m: usize = 1;
    let mut bb: u64 = 1;

    for i in 0..n {
        let mut d = seq[i] % p;
        for j in 1..=l {
            if c[j] != 0 {
                d = mod_add(d, mod_mul(c[j], seq[i - j], p), p);
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let coef = mod_mul(d, mod_inv(bb, p).expect("nonzero bb"), p);
            let t = c.clone();
            for j in 0..=(n - m) {
                if b[j] != 0 {
                    let sub = mod_mul(coef, b[j], p);
                    c[j + m] = mod_sub(c[j + m], sub, p);
                }
            }
            if 2 * l <= i {
                l = i + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    l
}

// ============================================================================
// 2. PGL_2(F_p) Mobius Coordinate Transforms
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct MobiusMat {
    pub a: u64,
    pub b: u64,
    pub c: u64,
    pub d: u64,
    pub p: u64,
}

impl MobiusMat {
    /// Generate a pole-free PGL_2(F_p) transform on E(F_p):
    /// chooses c != 0 and pole x_pole = -d/c such that x_pole^3 + a*x_pole + b is a non-square in F_p,
    /// guaranteeing c*x + d != 0 for EVERY affine x-coordinate on E(F_p)!
    pub fn random_pole_free(w: &WeierstrassCurve, rng: &mut SplitMix64) -> Self {
        let p = w.p;
        loop {
            let x_pole = rng.range_u64(0, p);
            let x2 = mod_mul(x_pole, x_pole, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x_pole, p), mod_mul(w.a, x_pole, p), p), w.b, p);
            if legendre(rhs, p) != -1 {
                continue;
            }
            let c = rng.range_u64(1, p);
            let d = mod_neg(mod_mul(c, x_pole, p), p);
            let a = rng.range_u64(1, p);
            let b = rng.range_u64(0, p);
            let det = mod_sub(mod_mul(a, d, p), mod_mul(b, c, p), p);
            if det != 0 {
                return Self { a, b, c, d, p };
            }
        }
    }

    pub fn eval(&self, x: u64) -> u64 {
        let num = mod_add(mod_mul(self.a, x, self.p), self.b, self.p);
        let den = mod_add(mod_mul(self.c, x, self.p), self.d, self.p);
        mod_mul(num, mod_inv(den, self.p).expect("pole-free denominator"), self.p)
    }

    pub fn inverse(&self) -> Self {
        Self {
            a: self.d,
            b: mod_neg(self.b, self.p),
            c: mod_neg(self.c, self.p),
            d: self.a,
            p: self.p,
        }
    }
}

// ============================================================================
// 3. Exact 13-Smoothness Density, ROC AUC, Miller-Madow MI_bc, and OLS
// ============================================================================

pub fn is_13_smooth(mut x: u64) -> bool {
    if x == 0 {
        return false;
    }
    for &q in &[2u64, 3, 5, 7, 11, 13] {
        while x.is_multiple_of(q) {
            x /= q;
        }
    }
    x == 1
}

/// Exact count of 13-smooth integers in {1, ..., p-1}.
pub fn count_13_smooth_below(p: u64) -> u64 {
    fn rec(cur: u64, idx: usize, limit: u64) -> u64 {
        const PRIMES: [u64; 6] = [2, 3, 5, 7, 11, 13];
        if idx == PRIMES.len() {
            return 1;
        }
        let mut total = 0u64;
        let mut val = cur;
        let q = PRIMES[idx];
        while val < limit {
            total += rec(val, idx + 1, limit);
            match val.checked_mul(q) {
                Some(next) if next < limit => val = next,
                _ => break,
            }
        }
        total
    }
    if p <= 1 {
        return 0;
    }
    rec(1, 0, p)
}

pub fn uniform_13_smooth_density(p: u64) -> f64 {
    count_13_smooth_below(p) as f64 / (p - 1) as f64
}

pub fn smoothness_z_score(coords: &[u64], p: u64) -> (f64, f64, f64) {
    let n = coords.len() as f64;
    let hits = coords.iter().filter(|&&z| is_13_smooth(z)).count() as f64;
    let obs = hits / n;
    let exp = uniform_13_smooth_density(p);
    let sd = (exp * (1.0 - exp) / n).sqrt().max(1e-12);
    let z = (obs - exp) / sd;
    (obs, exp, z)
}

/// Exact Mann-Whitney ROC AUC for continuous/integer score vs binary label.
pub fn roc_auc(scores: &[u64], labels: &[u8]) -> f64 {
    let n = scores.len();
    debug_assert_eq!(n, labels.len());
    let mut pairs: Vec<(u64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_unstable_by_key(|&(s, _)| s);
    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    for &(_, y) in &pairs {
        if y == 1 {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_tie = pairs[i..j].iter().filter(|&&(_, y)| y == 1).count();
        rank_sum_pos += avg_rank * (pos_in_tie as f64);
        i = j;
    }
    let u = rank_sum_pos - (n_pos * (n_pos + 1)) as f64 * 0.5;
    u / (n_pos * n_neg) as f64
}

/// Miller-Madow bias-corrected mutual information (in bits) between B_x coordinate bins and binary labels.
pub fn mi_bc_bits(coords: &[u64], labels: &[u8], p: u64, num_bins: usize) -> f64 {
    let n = coords.len();
    debug_assert_eq!(n, labels.len());
    let mut joint = vec![[0usize; 2]; num_bins];
    let mut marg_x = vec![0usize; num_bins];
    let mut marg_y = [0usize; 2];
    for (&z, &y) in coords.iter().zip(labels.iter()) {
        let bin = ((u128::from(z) * (num_bins as u128)) / u128::from(p)) as usize;
        let bin = bin.min(num_bins - 1);
        let yi = (y & 1) as usize;
        joint[bin][yi] += 1;
        marg_x[bin] += 1;
        marg_y[yi] += 1;
    }
    let nf = n as f64;
    let mut mi_raw = 0.0f64;
    let mut active_x = 0usize;
    for b in 0..num_bins {
        if marg_x[b] > 0 {
            active_x += 1;
        }
        for yi in 0..2 {
            let c = joint[b][yi];
            if c > 0 {
                let pxy = c as f64 / nf;
                let px = marg_x[b] as f64 / nf;
                let py = marg_y[yi] as f64 / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let active_y = usize::from(marg_y[0] > 0) + usize::from(marg_y[1] > 0);
    let dof = active_x.saturating_sub(1) * active_y.saturating_sub(1);
    let bias = (dof as f64) / (2.0 * nf * std::f64::consts::LN_2);
    (mi_raw - bias).max(0.0)
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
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
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    (slope, intercept, r2)
}

// ============================================================================
// 4. Native 4-Model W=16 Negation Pollard Rho
// ============================================================================

pub trait NativeCurveModel {
    type Point: Copy + Eq;
    fn add_counted(&self, a: Self::Point, b: Self::Point, ctr: &mut OpCounter) -> Self::Point;
    fn neg(&self, a: Self::Point) -> Self::Point;
    fn mul(&self, a: Self::Point, k: u64) -> Self::Point;
    /// Negation-invariant canonical key: canon_key(P) == canon_key(-P).
    fn canon_key(&self, a: Self::Point) -> u64;
}

impl NativeCurveModel for WeierstrassCurve {
    type Point = WPoint;
    fn add_counted(&self, a: WPoint, b: WPoint, ctr: &mut OpCounter) -> WPoint {
        WeierstrassCurve::add_counted(self, a, b, ctr)
    }
    fn neg(&self, a: WPoint) -> WPoint {
        WeierstrassCurve::neg(self, a)
    }
    fn mul(&self, a: WPoint, k: u64) -> WPoint {
        WeierstrassCurve::mul(self, a, k)
    }
    fn canon_key(&self, a: WPoint) -> u64 {
        match a {
            WPoint::Infinity => u64::MAX,
            WPoint::Affine(x, _) => x,
        }
    }
}

impl NativeCurveModel for MontgomeryCurve {
    type Point = MPoint;
    fn add_counted(&self, a: MPoint, b: MPoint, ctr: &mut OpCounter) -> MPoint {
        MontgomeryCurve::add_counted(self, a, b, ctr)
    }
    fn neg(&self, a: MPoint) -> MPoint {
        MontgomeryCurve::neg(self, a)
    }
    fn mul(&self, a: MPoint, k: u64) -> MPoint {
        MontgomeryCurve::mul(self, a, k)
    }
    fn canon_key(&self, a: MPoint) -> u64 {
        match a {
            MPoint::Infinity => u64::MAX,
            MPoint::Affine(u, _) => u,
        }
    }
}

impl NativeCurveModel for EdwardsCurve {
    type Point = EPoint;
    fn add_counted(&self, a: EPoint, b: EPoint, ctr: &mut OpCounter) -> EPoint {
        EdwardsCurve::add_counted(self, a, b, ctr)
    }
    fn neg(&self, a: EPoint) -> EPoint {
        EdwardsCurve::neg(self, a)
    }
    fn mul(&self, a: EPoint, k: u64) -> EPoint {
        EdwardsCurve::mul(self, a, k)
    }
    fn canon_key(&self, a: EPoint) -> u64 {
        // -(x, y) = (-x, y), so y is exact negation-invariant key!
        a.y
    }
}

impl NativeCurveModel for HessianCurve {
    type Point = HPoint;
    fn add_counted(&self, a: HPoint, b: HPoint, ctr: &mut OpCounter) -> HPoint {
        HessianCurve::add_counted(self, a, b, ctr)
    }
    fn neg(&self, a: HPoint) -> HPoint {
        HessianCurve::neg(self, a)
    }
    fn mul(&self, a: HPoint, k: u64) -> HPoint {
        HessianCurve::mul(self, a, k)
    }
    fn canon_key(&self, a: HPoint) -> u64 {
        // -(x, y) = (y, x), so ordered pair (min(x,y), max(x,y)) is exact negation-invariant key!
        match a {
            HPoint::Infinity => u64::MAX,
            HPoint::Affine(x, y) => {
                let lo = x.min(y);
                let hi = x.max(y);
                (hi << 32) | lo
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul: u64,
    pub finv: u64,
}

/// Matched W=16 negation Pollard rho executed natively in any CurveModel.
pub fn pollard_rho_w16_native<C: NativeCurveModel>(
    curve: &C,
    g: C::Point,
    q: C::Point,
    n_prime: u64,
    rng: &mut SplitMix64,
) -> RhoResult {
    let mut ctr = OpCounter::default();
    let mut steps_total = 0u64;

    // Precompute W = 16 r-adding walk table
    let mut walk_u = [0u64; 16];
    let mut walk_v = [0u64; 16];
    let mut walk_pt = [g; 16];
    for j in 0..16 {
        let u = rng.range_u64(1, n_prime);
        let v = rng.range_u64(1, n_prime);
        walk_u[j] = u;
        walk_v[j] = v;
        let ug = curve.mul(g, u);
        let vq = curve.mul(q, v);
        let mut dummy = OpCounter::default();
        walk_pt[j] = curve.add_counted(ug, vq, &mut dummy);
    }

    let mut table: HashMap<u64, (C::Point, u64, u64)> = HashMap::new();
    let max_steps_per_walk = 20 * (n_prime as f64).sqrt() as u64 + 64;

    for _attempt in 0..64 {
        let mut a = rng.range_u64(1, n_prime);
        let mut b = rng.range_u64(1, n_prime);
        let mut dummy = OpCounter::default();
        let mut r = curve.add_counted(curve.mul(g, a), curve.mul(q, b), &mut dummy);

        for _ in 0..max_steps_per_walk {
            let key = curve.canon_key(r);
            if let Some(&(r_old, a_old, b_old)) = table.get(&key) {
                let (a_diff, b_diff) = if r == r_old {
                    (mod_sub(a, a_old, n_prime), mod_sub(b, b_old, n_prime))
                } else if r == curve.neg(r_old) {
                    (mod_add(a, a_old, n_prime), mod_add(b, b_old, n_prime))
                } else {
                    // Hash collision between distinct equivalence classes (cannot happen for W/M/H;
                    // possible on Edwards only for (x, y) vs (-x, y) which are negatives).
                    (0, 0)
                };
                if b_diff != 0 {
                    let inv_b = mod_inv(b_diff, n_prime).expect("prime n_prime");
                    let k_rec = mod_mul(mod_neg(a_diff, n_prime), inv_b, n_prime);
                    let verified = curve.mul(g, k_rec) == q;
                    if verified {
                        return RhoResult {
                            k_rec,
                            verified: true,
                            steps: steps_total,
                            fmul: ctr.fmul,
                            finv: ctr.finv,
                        };
                    }
                }
                // Trivial collision; restart fresh walk preserving table
                break;
            }
            table.insert(key, (r, a, b));

            // Partition using negation-invariant key (mixed via SplitMix avalanche)
            let h = key.wrapping_mul(0x9e37_79b9_7f4a_7c15);
            let idx = ((h ^ (h >> 29)) as usize) & 15;
            r = curve.add_counted(r, walk_pt[idx], &mut ctr);
            a = mod_add(a, walk_u[idx], n_prime);
            b = mod_add(b, walk_v[idx], n_prime);
            steps_total += 1;
        }
    }

    RhoResult {
        k_rec: 0,
        verified: false,
        steps: steps_total,
        fmul: ctr.fmul,
        finv: ctr.finv,
    }
}
