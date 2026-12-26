//! Elliptic-curve arithmetic on `E : Y^2 = X^3 + a2 X^2 + a4 X + a6` over `FK` (`F_{q^4}`)
//! and `FL` (`F_{q^8}`), fast BSGS group-order computation (including fast uniform-cofactor
//! `h = 4` screening + full Hasse-interval BSGS verification), u64/u128 integer factorization
//! with bounded cycle escape, and cold blind 16-lane (`W = 16`) Montgomery-batched
//! distinguished-point `cyclefree_pollard_rho` with bounded stall/self-loop escape.

use crate::field::{E4, EL, FK, FL, Rng, Sqrt4};
use std::collections::HashMap;

pub type Pt4 = Option<(E4, E4)>;
pub type Pt8 = Option<(EL, EL)>;

#[inline(always)]
pub fn mulr(a: u64, b: u64, r: u64) -> u64 {
    ((a as u128 * b as u128) % r as u128) as u64
}

pub fn powr(mut a: u64, mut e: u64, r: u64) -> u64 {
    let mut x = 1u64 % r;
    a %= r;
    while e > 0 {
        if e & 1 == 1 {
            x = mulr(x, a, r);
        }
        a = mulr(a, a, r);
        e >>= 1;
    }
    x
}

#[inline]
pub fn invr(a: u64, r: u64) -> u64 {
    assert!(!a.is_multiple_of(r), "inverse of zero mod r={r}");
    powr(a, r - 2, r)
}

#[inline]
pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Long-Weierstrass elliptic curve `Y^2 = X^3 + a2 X^2 + a4 X + a6` over `FK`.
#[derive(Clone, Debug)]
pub struct Curve4<'a> {
    pub f: &'a FK,
    pub a2: E4,
    pub a4: E4,
    pub a6: E4,
}

impl<'a> Curve4<'a> {
    pub fn rhs(&self, x: &E4) -> E4 {
        let f = self.f;
        let x2 = f.mul(x, x);
        let x3 = f.mul(&x2, x);
        f.add(
            &f.add(&x3, &f.mul(&self.a2, &x2)),
            &f.add(&f.mul(&self.a4, x), &self.a6),
        )
    }

    #[cfg(test)]
    pub fn on_curve(&self, pt: &Pt4) -> bool {
        match pt {
            None => true,
            Some((x, y)) => self.f.mul(y, y) == self.rhs(x),
        }
    }

    /// Standard `c4, disc, j`-invariant of `Y^2 = X^3 + a2 X^2 + a4 X + a6` (odd `p >= 5`).
    pub fn j_invariant_and_smooth(&self) -> Option<E4> {
        let f = self.f;
        let p = f.f.p;
        let b2 = f.scal(4 % p, &self.a2);
        let b4 = f.scal(2 % p, &self.a4);
        let b6 = f.scal(4 % p, &self.a6);
        let b2_sq = f.mul(&b2, &b2);
        let b2_cu = f.mul(&b2_sq, &b2);
        let c4 = f.sub(&b2_sq, &f.scal(24 % p, &b4));
        let c6 = f.sub(
            &f.sub(&f.scal(36 % p, &f.mul(&b2, &b4)), &b2_cu),
            &f.scal(216 % p, &b6),
        );
        let c4_cu = f.mul(&f.mul(&c4, &c4), &c4);
        let c6_sq = f.mul(&c6, &c6);
        let d1728 = f.sub(&c4_cu, &c6_sq);
        if d1728 == [0; 4] {
            return None;
        }
        let inv1728 = f.f.pow(1728 % p, p - 2);
        let disc = f.scal(inv1728, &d1728);
        if disc == [0; 4] {
            return None;
        }
        Some(f.mul(&c4_cu, &f.inv(&disc)))
    }

    pub fn add(&self, p: &Pt4, q: &Pt4) -> Pt4 {
        let f = self.f;
        let (x1, y1) = match p {
            None => return *q,
            Some(v) => *v,
        };
        let (x2, y2) = match q {
            None => return *p,
            Some(v) => *v,
        };
        let lam = if x1 == x2 {
            if f.add(&y1, &y2) == [0; 4] {
                return None;
            }
            let x1s = f.mul(&x1, &x1);
            let three_x1s = f.add(&x1s, &f.add(&x1s, &x1s));
            let two_a2_x1 = f.mul(&f.add(&self.a2, &self.a2), &x1);
            let num = f.add(&f.add(&three_x1s, &two_a2_x1), &self.a4);
            f.mul(&num, &f.inv(&f.add(&y1, &y1)))
        } else {
            f.mul(&f.sub(&y2, &y1), &f.inv(&f.sub(&x2, &x1)))
        };
        let x3 = f.sub(&f.sub(&f.sub(&f.mul(&lam, &lam), &self.a2), &x1), &x2);
        let y3 = f.sub(&f.mul(&lam, &f.sub(&x1, &x3)), &y1);
        Some((x3, y3))
    }

    pub fn mul(&self, p: &Pt4, mut k: u128) -> Pt4 {
        let mut r: Pt4 = None;
        let mut b = *p;
        while k > 0 {
            if k & 1 == 1 {
                r = self.add(&r, &b);
            }
            k >>= 1;
            if k > 0 {
                b = self.add(&b, &b);
            }
        }
        r
    }

    pub fn random_point(&self, sq: &Sqrt4, rng: &mut Rng) -> Pt4 {
        let p = self.f.f.p;
        loop {
            let x = [rng.below(p), rng.below(p), rng.below(p), rng.below(p)];
            let r = self.rhs(&x);
            if let Some(y) = sq.sqrt(self.f, &r) {
                let y = if rng.next_u64() & 1 == 1 {
                    self.f.neg(&y)
                } else {
                    y
                };
                return Some((x, y));
            }
        }
    }
}

/// Long-Weierstrass curve over `FL = F_{q^8}` (used to check `pi_{0*}(T(P)) = [8]P`).
pub struct Curve8<'a> {
    pub f: &'a FL,
    pub a2: EL,
    pub a4: EL,
    pub a6: EL,
}

impl<'a> Curve8<'a> {
    pub fn rhs(&self, x: &EL) -> EL {
        let f = self.f;
        let x2 = f.mul(x, x);
        let x3 = f.mul(&x2, x);
        f.add(
            &f.add(&x3, &f.mul(&self.a2, &x2)),
            &f.add(&f.mul(&self.a4, x), &self.a6),
        )
    }

    pub fn on_curve(&self, pt: &Pt8) -> bool {
        match pt {
            None => true,
            Some((x, y)) => self.f.mul(y, y) == self.rhs(x),
        }
    }

    pub fn add(&self, p: &Pt8, q: &Pt8) -> Pt8 {
        let f = self.f;
        let (x1, y1) = match p {
            None => return *q,
            Some(v) => *v,
        };
        let (x2, y2) = match q {
            None => return *p,
            Some(v) => *v,
        };
        let lam = if x1 == x2 {
            if f.add(&y1, &y2) == f.zero() {
                return None;
            }
            let x1s = f.mul(&x1, &x1);
            let three_x1s = f.add(&x1s, &f.add(&x1s, &x1s));
            let two_a2_x1 = f.mul(&f.add(&self.a2, &self.a2), &x1);
            let num = f.add(&f.add(&three_x1s, &two_a2_x1), &self.a4);
            f.mul(&num, &f.inv(&f.add(&y1, &y1)))
        } else {
            f.mul(&f.sub(&y2, &y1), &f.inv(&f.sub(&x2, &x1)))
        };
        let x3 = f.sub(&f.sub(&f.sub(&f.mul(&lam, &lam), &self.a2), &x1), &x2);
        let y3 = f.sub(&f.mul(&lam, &f.sub(&x1, &x3)), &y1);
        Some((x3, y3))
    }

    pub fn mul(&self, p: &Pt8, mut k: u128) -> Pt8 {
        let mut r: Pt8 = None;
        let mut b = *p;
        while k > 0 {
            if k & 1 == 1 {
                r = self.add(&r, &b);
            }
            k >>= 1;
            if k > 0 {
                b = self.add(&b, &b);
            }
        }
        r
    }
}

// ---- Fast deterministic integer factorization (< 2^63) with bounded rho escape ----

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n.is_multiple_of(sp) {
            return n == sp;
        }
    }
    let s = (n - 1).trailing_zeros();
    let d = (n - 1) >> s;
    'outer: for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powr(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulr(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

fn rho_factor_u64(n: u64) -> u64 {
    for c in 1..=256u64 {
        let f = |x: u64| ((mulr(x, x, n) as u128 + c as u128) % n as u128) as u64;
        let (mut x, mut y, mut g, mut r, mut q) = (2u64, 2u64, 1u64, 1u64, 1u64);
        let mut ys = 2u64;
        let mm = 128u64;
        let mut guard = 0u64;
        while g == 1 && guard < 200_000 {
            x = y;
            for _ in 0..r {
                y = f(y);
            }
            let mut k = 0;
            while k < r && g == 1 {
                ys = y;
                let step_lim = mm.min(r - k);
                for _ in 0..step_lim {
                    y = f(y);
                    q = mulr(q, x.abs_diff(y), n);
                }
                g = gcd_u64(q, n);
                k += mm;
                guard += step_lim;
            }
            r = r.saturating_mul(2);
        }
        if g == n {
            let mut sub_guard = 0u64;
            while sub_guard < 200_000 {
                ys = f(ys);
                g = gcd_u64(x.abs_diff(ys), n);
                sub_guard += 1;
                if g > 1 {
                    break;
                }
            }
        }
        if g > 1 && g < n {
            return g;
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

fn split_u64(n: u64, out: &mut Vec<u64>) {
    if n <= 1 {
        return;
    }
    if is_prime_u64(n) {
        out.push(n);
        return;
    }
    let d = rho_factor_u64(n);
    split_u64(d, out);
    split_u64(n / d, out);
}

pub fn factor_u128(mut n: u128) -> Vec<(u128, u32)> {
    assert!(n < (1u128 << 63), "group order fits in u64 for q <= 65535");
    let mut ps = Vec::new();
    for d in [2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        while n.is_multiple_of(d) {
            ps.push(d as u64);
            n /= d;
        }
    }
    split_u64(n as u64, &mut ps);
    ps.sort_unstable();
    let mut out: Vec<(u128, u32)> = Vec::new();
    for x in ps {
        match out.last_mut() {
            Some((q, e)) if *q == x as u128 => *e += 1,
            _ => out.push((x as u128, 1)),
        }
    }
    out
}

fn order_from_multiple(c: &Curve4, pt: &Pt4, n: u128) -> u128 {
    let mut ord = n;
    for (l, _) in factor_u128(n) {
        while ord.is_multiple_of(l) && c.mul(pt, ord / l).is_none() {
            ord /= l;
        }
    }
    ord
}

fn bsgs_four_div(c: &Curve4, pt: &Pt4, lo: u128, hi: u128) -> Option<u128> {
    let q = c.mul(pt, 4);
    q?;
    let klo = lo.div_ceil(4);
    let khi = hi / 4;
    if khi < klo {
        return None;
    }
    let wk = khi - klo;
    let mm = ((wk as f64 / 2.0).sqrt() as u128) + 1;
    let mut baby: HashMap<E4, u128> = HashMap::with_capacity(mm as usize + 1);
    let mut acc = q;
    for j in 1..=mm {
        match acc {
            None => break,
            Some((x, _)) => {
                baby.entry(x).or_insert(j);
            }
        }
        acc = c.add(&acc, &q);
    }
    let step = c.mul(&q, 2 * mm + 1);
    let mut center = klo + mm;
    let mut g = c.mul(&q, center);
    let check = |k: u128| -> Option<u128> {
        if k < klo || k > khi {
            return None;
        }
        let n = 4 * k;
        if n >= lo && n <= hi && c.mul(pt, n).is_none() {
            Some(n)
        } else {
            None
        }
    };
    while center <= khi + mm + 1 {
        match g {
            None => {
                if let Some(n) = check(center) {
                    return Some(n);
                }
            }
            Some((gx, _)) => {
                if let Some(&j) = baby.get(&gx) {
                    if let Some(n) = check(center + j) {
                        return Some(n);
                    }
                    if center >= j {
                        if let Some(n) = check(center - j) {
                            return Some(n);
                        }
                    }
                }
            }
        }
        if center > khi + mm {
            break;
        }
        center += 2 * mm + 1;
        g = c.add(&g, &step);
    }
    None
}

/// Fast screen + exact verification for uniform-cofactor `h = 4` (`#E(F_{q^4}) = 4 * r`, `r` prime).
pub fn try_uniform_h4_order_fq4(c: &Curve4, sq: &Sqrt4, rng: &mut Rng) -> Option<(u128, u64)> {
    let p = c.f.f.p as u128;
    let q4 = p.pow(4);
    let lo = q4 + 1 - 2 * p * p;
    let width = 4 * p * p;
    let hi = lo + width;

    let pt = c.random_point(sq, rng);
    let n4 = bsgs_four_div(c, &pt, lo, hi)?;
    if !n4.is_multiple_of(4) {
        return None;
    }
    let r128 = n4 / 4;
    if r128 <= width || r128 >= (1u128 << 62) {
        return None;
    }
    let r = r128 as u64;
    if !is_prime_u64(r) {
        return None;
    }
    // Cross-verify against full Hasse-interval BSGS on acceptance
    let exact = group_order_fq4(c, sq, rng);
    if exact == 4 * r128 {
        Some((exact, r))
    } else {
        None
    }
}

/// Exact `#E(F_{q^4})` via `4 | #E` +/-x BSGS over the Hasse interval, with full BSGS fallback.
pub fn group_order_fq4(c: &Curve4, sq: &Sqrt4, rng: &mut Rng) -> u128 {
    let p = c.f.f.p as u128;
    let q4 = p.pow(4);
    let lo = q4 + 1 - 2 * p * p;
    let width = 4 * p * p;
    let hi = lo + width;
    let m = ((width as f64).sqrt() as u128) + 1;
    let guard = 2 * m + 2;

    let saved = *rng;
    let mut fast_cands: Option<Vec<u128>> = None;
    for _ in 0..32 {
        let pt = c.random_point(sq, rng);
        let next = match &fast_cands {
            None => {
                let ord = bsgs_four_div(c, &pt, lo, hi).map(|n| order_from_multiple(c, &pt, n));
                match ord {
                    Some(o) if o > guard && width / o <= 4096 => {
                        let first = lo.div_ceil(o) * o;
                        let mut v = Vec::new();
                        let mut n = first;
                        while n <= hi {
                            v.push(n);
                            n += o;
                        }
                        Some(v)
                    }
                    _ => None,
                }
            }
            Some(prev) => {
                let kept: Vec<u128> = prev
                    .iter()
                    .copied()
                    .filter(|&n| c.mul(&pt, n).is_none())
                    .collect();
                if !kept.is_empty() { Some(kept) } else { None }
            }
        };
        match next {
            Some(v) if v.len() == 1 => return v[0],
            Some(v) => fast_cands = Some(v),
            None => break,
        }
    }

    *rng = saved;
    let mut cands: Option<Vec<u128>> = None;
    for _ in 0..40 {
        let pt = c.random_point(sq, rng);
        let mut baby: HashMap<E4, Vec<(u128, E4)>> = HashMap::new();
        let mut acc: Pt4 = None;
        for j in 0..=m {
            if let Some((x, y)) = acc {
                baby.entry(x).or_default().push((j, y));
            }
            acc = c.add(&acc, &pt);
        }
        let mp = c.mul(&pt, m);
        let mut g = c.mul(&pt, lo);
        let mut found = Vec::new();
        let mut i = 0u128;
        while i * m <= width + m {
            match g {
                None => found.push(lo + i * m),
                Some((gx, gy)) => {
                    if let Some(v) = baby.get(&gx) {
                        for &(j, y) in v {
                            if c.f.add(&y, &gy) == [0; 4] {
                                found.push(lo + i * m + j);
                            }
                        }
                    }
                }
            }
            g = c.add(&g, &mp);
            i += 1;
        }
        found.retain(|&n| n >= lo && n <= hi);
        found.sort_unstable();
        found.dedup();
        let next = match &cands {
            None => found,
            Some(prev) => prev.iter().copied().filter(|n| found.contains(n)).collect(),
        };
        if next.len() == 1 {
            return next[0];
        }
        cands = Some(next);
    }
    panic!("group_order_fq4 failed to isolate #E(F_{{q^4}})");
}

#[derive(Clone, Copy, Debug)]
pub struct RhoMetrics {
    pub x_recovered: Option<u64>,
    pub steps: u64,
    pub ops30: u64,
    pub wall_ns: u64,
    pub dp_stored: usize,
    pub escapes: u64,
}

/// Cold blind 16-branch, 16-lane (`W = 16`) distinguished-point `cyclefree_pollard_rho`
/// with Montgomery batch inversion (`1` `FK::inv` shared across 16 walks) and bounded
/// cycle/stall escape so no walk can ever hang.
pub fn cyclefree_pollard_rho(
    curve: &Curve4,
    g: &Pt4,
    q: &Pt4,
    r: u64,
    seed: u64,
) -> RhoMetrics {
    const BRANCHES: usize = 16;
    const LANES: usize = 16;
    let t0 = std::time::Instant::now();
    curve.f.reset_ops(0);

    let mut rng = Rng(seed);
    let expected = ((std::f64::consts::PI * r as f64 / 2.0).sqrt() as u64).max(32);
    let dp_bits = (expected.ilog2().saturating_sub(6)).min(11);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_between_dp = 24 * (1u64 << dp_bits) + 64;
    let max_batches_per_restart = ((expected * 14) / (LANES as u64)).max(256);

    let mut escapes = 0u64;
    let mut total_steps = 0u64;

    for restart in 0..32u64 {
        let mut add_a = [0u64; BRANCHES];
        let mut add_b = [0u64; BRANCHES];
        let mut add_x = [[0u64; 4]; BRANCHES];
        let mut add_y = [[0u64; 4]; BRANCHES];
        for br in 0..BRANCHES {
            loop {
                let a = rng.below(r - 1) + 1;
                let b = rng.below(r - 1) + 1;
                if let Some((px, py)) =
                    curve.add(&curve.mul(g, a as u128), &curve.mul(q, b as u128))
                {
                    add_a[br] = a;
                    add_b[br] = b;
                    add_x[br] = px;
                    add_y[br] = py;
                    break;
                }
            }
        }

        let mut dp_table: HashMap<E4, (u64, u64, E4)> = HashMap::with_capacity(512);
        let mut lane_a = [0u64; LANES];
        let mut lane_b = [0u64; LANES];
        let mut lane_pt: [Pt4; LANES] = [None; LANES];
        let mut since_dp = [0u64; LANES];

        for l in 0..LANES {
            let a = (rng.below(r - 1) + 1 + restart * 17 + l as u64) % (r - 1) + 1;
            let b = (rng.below(r - 1) + 1 + restart * 31 + l as u64) % (r - 1) + 1;
            lane_a[l] = a;
            lane_b[l] = b;
            lane_pt[l] = curve.add(&curve.mul(g, a as u128), &curve.mul(q, b as u128));
        }

        for _batch in 0..max_batches_per_restart {
            for l in 0..LANES {
                if since_dp[l] > max_between_dp || lane_pt[l].is_none() {
                    escapes += 1;
                    since_dp[l] = 0;
                    if let Some(pt) = lane_pt[l] {
                        lane_pt[l] = curve.add(&Some(pt), &Some(pt));
                        lane_a[l] = (lane_a[l] * 2) % r;
                        lane_b[l] = (lane_b[l] * 2) % r;
                        curve.f.add_ops(2);
                    }
                    if lane_pt[l].is_none() {
                        let a = rng.below(r - 1) + 1;
                        let b = rng.below(r - 1) + 1;
                        lane_a[l] = a;
                        lane_b[l] = b;
                        lane_pt[l] = curve.add(&curve.mul(g, a as u128), &curve.mul(q, b as u128));
                    }
                }
                if let Some((px, py)) = lane_pt[l] {
                    if (px[0] & dp_mask) == 0 {
                        since_dp[l] = 0;
                        if let Some(&(a0, b0, y0)) = dp_table.get(&px) {
                            if py == y0 {
                                let da = (lane_a[l] + r - a0) % r;
                                let db = (b0 + r - lane_b[l]) % r;
                                if db != 0 && gcd_u64(db, r) == 1 {
                                    curve.f.add_ops(32);
                                    let x_rec = mulr(da, invr(db, r), r);
                                    if curve.mul(g, x_rec as u128) == *q {
                                        return RhoMetrics {
                                            x_recovered: Some(x_rec),
                                            steps: total_steps,
                                            ops30: curve.f.get_ops(),
                                            wall_ns: t0.elapsed().as_nanos() as u64,
                                            dp_stored: dp_table.len(),
                                            escapes,
                                        };
                                    }
                                }
                                escapes += 1;
                                let a = rng.below(r - 1) + 1;
                                let b = rng.below(r - 1) + 1;
                                lane_a[l] = a;
                                lane_b[l] = b;
                                lane_pt[l] =
                                    curve.add(&curve.mul(g, a as u128), &curve.mul(q, b as u128));
                            } else if curve.f.add(&py, &y0) == [0; 4] {
                                let da = (lane_a[l] + a0) % r;
                                let db = (r - (lane_b[l] + b0) % r) % r;
                                if db != 0 && gcd_u64(db, r) == 1 {
                                    curve.f.add_ops(32);
                                    let x_rec = mulr(da, invr(db, r), r);
                                    if curve.mul(g, x_rec as u128) == *q {
                                        return RhoMetrics {
                                            x_recovered: Some(x_rec),
                                            steps: total_steps,
                                            ops30: curve.f.get_ops(),
                                            wall_ns: t0.elapsed().as_nanos() as u64,
                                            dp_stored: dp_table.len(),
                                            escapes,
                                        };
                                    }
                                }
                            }
                        } else {
                            dp_table.insert(px, (lane_a[l], lane_b[l], py));
                        }
                    }
                }
            }

            let mut br_idx = [0usize; LANES];
            let mut dx = [[0u64; 4]; LANES];
            let mut special = [false; LANES];
            let mut pref = [[1u64, 0, 0, 0]; LANES];
            let mut run = [1u64, 0, 0, 0];

            for l in 0..LANES {
                total_steps += 1;
                since_dp[l] += 1;
                if let Some((px, _py)) = lane_pt[l] {
                    let h = ((px[0]
                        .wrapping_mul(0x9E37)
                        .wrapping_add(px[1].wrapping_mul(31))
                        .wrapping_add(px[2].wrapping_mul(17))
                        .wrapping_add(px[3].wrapping_mul(7)))
                        as usize)
                        & (BRANCHES - 1);
                    br_idx[l] = h;
                    let d = curve.f.sub(&add_x[h], &px);
                    if d == [0; 4] {
                        special[l] = true;
                        pref[l] = run;
                    } else {
                        dx[l] = d;
                        pref[l] = run;
                        run = curve.f.mul(&run, &d);
                    }
                } else {
                    special[l] = true;
                    pref[l] = run;
                }
            }

            let mut inv_acc = curve.f.inv(&run);
            for l in (0..LANES).rev() {
                let h = br_idx[l];
                if special[l] {
                    escapes += 1;
                    let step_pt = Some((add_x[h], add_y[h]));
                    lane_pt[l] = curve.add(&lane_pt[l], &step_pt);
                    lane_a[l] = (lane_a[l] + add_a[h]) % r;
                    lane_b[l] = (lane_b[l] + add_b[h]) % r;
                } else if let Some((px, py)) = lane_pt[l] {
                    let dx_inv = curve.f.mul(&inv_acc, &pref[l]);
                    inv_acc = curve.f.mul(&inv_acc, &dx[l]);
                    let dy = curve.f.sub(&add_y[h], &py);
                    let lam = curve.f.mul(&dy, &dx_inv);
                    let x3 = curve.f.sub(
                        &curve
                            .f
                            .sub(&curve.f.sub(&curve.f.mul(&lam, &lam), &curve.a2), &px),
                        &add_x[h],
                    );
                    let y3 = curve
                        .f
                        .sub(&curve.f.mul(&lam, &curve.f.sub(&px, &x3)), &py);
                    lane_pt[l] = Some((x3, y3));
                    lane_a[l] = (lane_a[l] + add_a[h]) % r;
                    lane_b[l] = (lane_b[l] + add_b[h]) % r;
                }
            }
        }
    }

    RhoMetrics {
        x_recovered: None,
        steps: total_steps,
        ops30: curve.f.get_ops(),
        wall_ns: t0.elapsed().as_nanos() as u64,
        dp_stored: 0,
        escapes,
    }
}
