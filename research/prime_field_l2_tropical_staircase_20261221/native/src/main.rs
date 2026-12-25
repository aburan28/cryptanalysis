#![forbid(unsafe_code)]
//! L2-STAIRCASE-SLOPE-20261221: Pure-Rust tropical initial-ideal, weighted
//! tower-quotient Macaulay filtration, and `msolve` 0.11.0 schedule driver for
//! Kummer/QRS Semaev `S_3` (`m = 2`) and chained `S_4` (`m = 3`) systems.

use std::cmp::Ordering;
use std::collections::BTreeSet;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::io::Write as IoWrite;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};
use std::thread;
use std::time::Instant;

const STUDY_ID: &str = "L2-STAIRCASE-SLOPE-20261221";
const ROOT_SEED: u64 = 2_026_122_108;
const DEFAULT_MSOLVE: &str = "/home/adamburan/.local/bin/msolve";
const MAX_VARS: usize = 16;

type Exp = [u8; MAX_VARS];

// ── Deterministic PRNG (FNV-1a-64 + SplitMix64) ──────────────────────

#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn from_tuple(tag: &str, root_seed: u64, p: u64, m: usize, t: usize, idx: u64) -> Self {
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        let mut feed = |bytes: &[u8]| {
            for &b in bytes {
                h ^= u64::from(b);
                h = h.wrapping_mul(0x0100_0000_01b3);
            }
            h ^= 0xff;
            h = h.wrapping_mul(0x0100_0000_01b3);
        };
        feed(STUDY_ID.as_bytes());
        feed(&root_seed.to_le_bytes());
        feed(tag.as_bytes());
        feed(&p.to_le_bytes());
        feed(&(m as u64).to_le_bytes());
        feed(&(t as u64).to_le_bytes());
        feed(&idx.to_le_bytes());
        Self { state: h }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn below(&mut self, bound: u64) -> u64 {
        assert!(bound > 0, "SplitMix64::below(0)");
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    fn range_incl(&mut self, lo: u32, hi: u32) -> u32 {
        lo + (self.below(u64::from(hi - lo + 1)) as u32)
    }
}

// ── Prime Field F_p ──────────────────────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Fp {
    p: u64,
}

impl Fp {
    fn new(p: u64) -> Self {
        assert!((5..(1 << 31)).contains(&p), "p out of supported range");
        Self { p }
    }

    #[inline]
    fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline]
    fn neg(self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    fn mul(self, a: u64, b: u64) -> u64 {
        (a * b) % self.p
    }

    fn pow(self, mut base: u64, mut exp: u64) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    fn inv(self, a: u64) -> u64 {
        assert!(!a.is_multiple_of(self.p), "Fp::inv(0)");
        self.pow(a, self.p - 2)
    }
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

// ── Elliptic Curve E: y^2 = x^3 + 3x + b_E over F_p ──────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Debug)]
struct Curve {
    fp: Fp,
    a: u64,
    b: u64,
    order: u64,
    mu4_on_curve: usize,
}

impl Curve {
    fn rhs(&self, x: u64) -> u64 {
        let x2 = self.fp.mul(x, x);
        let x3 = self.fp.mul(x2, x);
        let ax = self.fp.mul(self.a, x);
        self.fp.add(self.fp.add(x3, ax), self.b)
    }

    fn lift_x(&self, x: u64) -> Option<Point> {
        let r = self.rhs(x);
        if r == 0 {
            return Some(Point::Affine { x, y: 0 });
        }
        if self.fp.pow(r, (self.fp.p - 1) / 2) != 1 {
            return None;
        }
        // Deterministic canonical square root y = min(y, p - y) via Tonelli-Shanks / scan.
        let y = sqrt_mod_prime(r, self.fp)?;
        let y_can = y.min(self.fp.p - y);
        Some(Point::Affine { x, y: y_can })
    }

    fn on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => self.fp.mul(y, y) == self.rhs(x),
        }
    }

    fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => Point::Affine {
                x,
                y: self.fp.neg(y),
            },
        }
    }

    fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if self.fp.add(y1, y2) == 0 {
                        return Point::Infinity;
                    }
                    let num = self.fp.add(self.fp.mul(3, self.fp.mul(x1, x1)), self.a);
                    let den = self.fp.inv(self.fp.mul(2, y1));
                    let lam = self.fp.mul(num, den);
                    let x3 = self.fp.sub(self.fp.mul(lam, lam), self.fp.mul(2, x1));
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3)), y1);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = self.fp.sub(y2, y1);
                    let den = self.fp.inv(self.fp.sub(x2, x1));
                    let lam = self.fp.mul(num, den);
                    let x3 = self
                        .fp
                        .sub(self.fp.sub(self.fp.mul(lam, lam), x1), x2);
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3)), y1);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }
}

fn sqrt_mod_prime(a: u64, fp: Fp) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    let p = fp.p;
    if fp.pow(a, (p - 1) / 2) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp.pow(a, (p + 1) / 4));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp.pow(z, (p - 1) / 2) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp.pow(z, q);
    let mut t = fp.pow(a, q);
    let mut r = fp.pow(a, q.div_ceil(2));
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = fp.mul(t, t);
        while tmp != 1 {
            tmp = fp.mul(tmp, tmp);
            i += 1;
            assert!(i < m, "Tonelli-Shanks failed");
        }
        let b = fp.pow(c, 1u64 << (m - i - 1));
        m = i;
        c = fp.mul(b, b);
        t = fp.mul(t, c);
        r = fp.mul(r, b);
    }
    Some(r)
}

fn primitive_root(fp: Fp) -> u64 {
    let n = fp.p - 1;
    let mut factors = Vec::new();
    let mut rem = n;
    let mut d = 2u64;
    while d * d <= rem {
        if rem.is_multiple_of(d) {
            factors.push(d);
            while rem.is_multiple_of(d) {
                rem /= d;
            }
        }
        d += 1;
    }
    if rem > 1 {
        factors.push(rem);
    }
    for g in 2..fp.p {
        if factors.iter().all(|&f| fp.pow(g, n / f) != 1) {
            return g;
        }
    }
    panic!("no primitive root found for p = {}", fp.p);
}

fn kummer_subgroup(fp: Fp, t: usize) -> Vec<u64> {
    let size = 1usize << t;
    assert!(
        (fp.p - 1).is_multiple_of(size as u64),
        "2^{t} does not divide p - 1 for p = {}",
        fp.p
    );
    let g = primitive_root(fp);
    let zeta = fp.pow(g, (fp.p - 1) / (size as u64));
    let mut v = Vec::with_capacity(size);
    let mut cur = 1u64;
    for _ in 0..size {
        assert_eq!(fp.pow(cur, size as u64), 1);
        v.push(cur);
        cur = fp.mul(cur, zeta);
    }
    v.sort_unstable();
    v.dedup();
    assert_eq!(v.len(), size, "mu_{{2^{t}}} size mismatch");
    v
}

fn select_curve(p: u64) -> Curve {
    assert!(is_prime_u64(p), "p = {p} is not prime");
    let fp = Fp::new(p);
    let a = 3u64;
    // Precompute quadratic character table in O(p): chi[0]=0, chi[sq]=1, chi[nonsq]=-1.
    let mut chi = vec![-1i8; p as usize];
    chi[0] = 0;
    for y in 1..=((p - 1) / 2) {
        let sq = fp.mul(y, y) as usize;
        chi[sq] = 1;
    }
    let mu4 = kummer_subgroup(fp, 2);
    for b in 1..p {
        // Discriminant check: 4*a^3 + 27*b^2 != 0 mod p, and j != 0, 1728 (a=3 != 0, b != 0).
        let disc = fp.add(
            fp.mul(4, fp.pow(a, 3)),
            fp.mul(27, fp.mul(b, b)),
        );
        if disc == 0 {
            continue;
        }
        let mu4_cnt = mu4
            .iter()
            .filter(|&&x| {
                let r = fp.add(fp.add(fp.pow(x, 3), fp.mul(a, x)), b);
                chi[r as usize] >= 0
            })
            .count();
        if mu4_cnt < 3 {
            continue;
        }
        let mut pts = 1i64; // point at infinity
        for x in 0..p {
            let r = fp.add(fp.add(fp.pow(x, 3), fp.mul(a, x)), b);
            pts += 1 + i64::from(chi[r as usize]);
        }
        let order = pts as u64;
        if order != p && is_prime_u64(order) {
            return Curve {
                fp,
                a,
                b,
                order,
                mu4_on_curve: mu4_cnt,
            };
        }
    }
    panic!("no admissible prime-order curve found for p = {p}");
}

// ── Semaev S_3 & Exact CRT Algebraic-Closure Oracle ──────────────────

fn s3_eval(a: u64, b: u64, x1: u64, x2: u64, x3: u64, fp: Fp) -> u64 {
    let sum = fp.add(x1, x2);
    let prod = fp.mul(x1, x2);
    let diff = fp.sub(x1, x2);
    let c2 = fp.mul(diff, diff);
    let inner = fp.add(fp.mul(sum, fp.add(prod, a)), fp.mul(2, b));
    let c1 = fp.neg(fp.mul(2, inner));
    let pm_a = fp.sub(prod, a);
    let c0 = fp.sub(fp.mul(pm_a, pm_a), fp.mul(fp.mul(4, b), sum));
    fp.add(fp.add(fp.mul(c2, fp.mul(x3, x3)), fp.mul(c1, x3)), c0)
}

/// Univariate polynomial over F_p in ascending degree `coeffs[0] + coeffs[1]*U + ...`
fn trim_uni(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn s3_univariate_in_last(a: u64, b: u64, x1: u64, x2: u64, fp: Fp) -> Vec<u64> {
    let sum = fp.add(x1, x2);
    let prod = fp.mul(x1, x2);
    let diff = fp.sub(x1, x2);
    let c2 = fp.mul(diff, diff);
    let inner = fp.add(fp.mul(sum, fp.add(prod, a)), fp.mul(2, b));
    let c1 = fp.neg(fp.mul(2, inner));
    let pm_a = fp.sub(prod, a);
    let c0 = fp.sub(fp.mul(pm_a, pm_a), fp.mul(fp.mul(4, b), sum));
    let mut p = vec![c0, c1, c2];
    trim_uni(&mut p);
    assert!(!p.is_empty(), "S_3 univariate identically zero on nonsingular curve");
    p
}

fn uni_gcd_degree(mut f: Vec<u64>, mut g: Vec<u64>, fp: Fp) -> usize {
    trim_uni(&mut f);
    trim_uni(&mut g);
    while !g.is_empty() {
        let dg = g.len() - 1;
        let inv_lg = fp.inv(g[dg]);
        while f.len() >= g.len() && !f.is_empty() {
            let df = f.len() - 1;
            let factor = fp.mul(f[df], inv_lg);
            let shift = df - dg;
            for i in 0..=dg {
                let sub = fp.mul(factor, g[i]);
                f[shift + i] = fp.sub(f[shift + i], sub);
            }
            trim_uni(&mut f);
        }
        std::mem::swap(&mut f, &mut g);
    }
    assert!(!f.is_empty(), "gcd(0, 0) encountered");
    f.len() - 1
}

/// Exact quotient dimension `dim_{F_p}(R / I_full)` via Chinese Remainder Theorem over `V^m`.
fn closure_oracle_dim(curve: &Curve, v: &[u64], m: usize, xr: u64) -> usize {
    let fp = curve.fp;
    if m == 2 {
        let mut cnt = 0usize;
        for &v1 in v {
            for &v2 in v {
                if s3_eval(curve.a, curve.b, v1, v2, xr, fp) == 0 {
                    cnt += 1;
                }
            }
        }
        cnt
    } else if m == 3 {
        let q_by_v3: Vec<Vec<u64>> = v
            .iter()
            .map(|&v3| s3_univariate_in_last(curve.a, curve.b, v3, xr, fp))
            .collect();
        let mut total = 0usize;
        for &v1 in v {
            for &v2 in v {
                let p12 = s3_univariate_in_last(curve.a, curve.b, v1, v2, fp);
                for q3 in &q_by_v3 {
                    total += uni_gcd_degree(p12.clone(), q3.clone(), fp);
                }
            }
        }
        total
    } else {
        panic!("unsupported arity m = {m}");
    }
}

#[derive(Clone, Debug)]
struct TargetInstance {
    xr: u64,
    d_sol: usize,
    planted_abscissae: Vec<u64>,
}

fn build_target(
    curve: &Curve,
    v: &[u64],
    m: usize,
    t: usize,
    kind: &'static str,
    seed_offset: u64,
) -> TargetInstance {
    let on_curve_pts: Vec<Point> = v.iter().filter_map(|&x| curve.lift_x(x)).collect();
    assert!(
        on_curve_pts.len() >= 3,
        "need >= 3 on-curve Kummer points, got {}",
        on_curve_pts.len()
    );
    if kind == "planted" {
        let mut rng = SplitMix64::from_tuple("planted", ROOT_SEED, curve.fp.p, m, t, seed_offset);
        for _ in 0..10_000 {
            let mut chosen = Vec::with_capacity(m);
            let mut xs = Vec::with_capacity(m);
            while chosen.len() < m {
                let idx = rng.below(on_curve_pts.len() as u64) as usize;
                let mut pt = on_curve_pts[idx];
                if rng.below(2) == 1 {
                    pt = curve.neg(pt);
                }
                let Point::Affine { x, .. } = pt else {
                    continue;
                };
                if !xs.contains(&x) {
                    xs.push(x);
                    chosen.push(pt);
                }
            }
            let p12 = curve.add(chosen[0], chosen[1]);
            if p12 == Point::Infinity {
                continue;
            }
            let sum = if m == 2 {
                p12
            } else {
                curve.add(p12, chosen[2])
            };
            if let Point::Affine { x: xr, .. } = curve.neg(sum) {
                assert!(curve.on_curve(sum));
                let d_sol = closure_oracle_dim(curve, v, m, xr);
                assert!(d_sol >= 2, "planted target must have d_sol >= 2, got {d_sol}");
                return TargetInstance {
                    xr,
                    d_sol,
                    planted_abscissae: xs,
                };
            }
        }
        panic!("failed to construct planted target");
    } else if kind == "random" {
        let mut rng = SplitMix64::from_tuple("random", ROOT_SEED, curve.fp.p, m, t, seed_offset);
        for _ in 0..50_000 {
            let xr = rng.below(curve.fp.p);
            let d_sol = closure_oracle_dim(curve, v, m, xr);
            if d_sol == 0 {
                return TargetInstance {
                    xr,
                    d_sol: 0,
                    planted_abscissae: Vec::new(),
                };
            }
        }
        panic!("failed to construct unsatisfiable random target");
    } else {
        panic!("unknown target kind {kind}");
    }
}

// ── Monomials, Weighted Order `<_w`, and Multivariate Polynomials ────

#[inline]
fn wdeg_of(e: &Exp, w: &[u32], n: usize) -> u32 {
    let mut s = 0u32;
    for i in 0..n {
        s += w[i] * u32::from(e[i]);
    }
    s
}

#[inline]
fn tdeg_of(e: &Exp, n: usize) -> u32 {
    let mut s = 0u32;
    for &ei in &e[..n] {
        s += u32::from(ei);
    }
    s
}

/// Compare two exponent vectors under `<_w` (`wdeg_w` first, then `degrevlex`).
#[inline]
fn cmp_weighted(a: &Exp, b: &Exp, w: &[u32], n: usize) -> Ordering {
    let wa = wdeg_of(a, w, n);
    let wb = wdeg_of(b, w, n);
    if wa != wb {
        return wa.cmp(&wb);
    }
    let ta = tdeg_of(a, n);
    let tb = tdeg_of(b, n);
    if ta != tb {
        return ta.cmp(&tb);
    }
    for k in (0..n).rev() {
        if a[k] != b[k] {
            return b[k].cmp(&a[k]);
        }
    }
    Ordering::Equal
}

#[inline]
fn exp_add(a: &Exp, b: &Exp, n: usize) -> Exp {
    let mut out = [0u8; MAX_VARS];
    for i in 0..n {
        out[i] = a[i].checked_add(b[i]).expect("exponent overflow");
    }
    out
}

#[inline]
fn exp_divides(a: &Exp, b: &Exp, n: usize) -> bool {
    for i in 0..n {
        if a[i] > b[i] {
            return false;
        }
    }
    true
}

#[inline]
fn exp_sub(a: &Exp, b: &Exp, n: usize) -> Exp {
    let mut out = [0u8; MAX_VARS];
    for i in 0..n {
        out[i] = a[i] - b[i];
    }
    out
}

#[inline]
fn exp_lcm(a: &Exp, b: &Exp, n: usize) -> Exp {
    let mut out = [0u8; MAX_VARS];
    for i in 0..n {
        out[i] = a[i].max(b[i]);
    }
    out
}

#[inline]
fn exp_coprime(a: &Exp, b: &Exp, n: usize) -> bool {
    for i in 0..n {
        if a[i] > 0 && b[i] > 0 {
            return false;
        }
    }
    true
}

fn format_monom(e: &Exp, names: &[String], n: usize) -> String {
    let mut parts = Vec::new();
    for i in 0..n {
        if e[i] == 1 {
            parts.push(names[i].clone());
        } else if e[i] > 1 {
            parts.push(format!("{}^{}", names[i], e[i]));
        }
    }
    if parts.is_empty() {
        "1".to_string()
    } else {
        parts.join("*")
    }
}

/// Multivariate polynomial sorted in `<_w`-DESCENDING order (`terms[0]` is `LT_{<_w}`).
#[derive(Clone, Debug, PartialEq, Eq)]
struct Poly {
    n: usize,
    terms: Vec<(Exp, u64)>,
}

impl Poly {
    fn zero(n: usize) -> Self {
        Self {
            n,
            terms: Vec::new(),
        }
    }

    fn constant(n: usize, c: u64, fp: Fp) -> Self {
        let c = c % fp.p;
        if c == 0 {
            Self::zero(n)
        } else {
            Self {
                n,
                terms: vec![([0u8; MAX_VARS], c)],
            }
        }
    }

    fn var(n: usize, idx: usize) -> Self {
        let mut e = [0u8; MAX_VARS];
        e[idx] = 1;
        Self {
            n,
            terms: vec![(e, 1)],
        }
    }

    fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    fn normalize(&mut self, w: &[u32], fp: Fp) {
        let n = self.n;
        self.terms
            .sort_by(|(ea, _), (eb, _)| cmp_weighted(eb, ea, w, n));
        let mut merged: Vec<(Exp, u64)> = Vec::with_capacity(self.terms.len());
        for (e, c) in self.terms.drain(..) {
            let c = c % fp.p;
            if c == 0 {
                continue;
            }
            if let Some((last_e, last_c)) = merged.last_mut() {
                if last_e[..n] == e[..n] {
                    *last_c = fp.add(*last_c, c);
                    if *last_c == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((e, c));
        }
        self.terms = merged;
    }

    fn resorted(&self, w: &[u32], fp: Fp) -> Self {
        let mut c = self.clone();
        c.normalize(w, fp);
        c
    }

    fn make_monic(&mut self, fp: Fp) {
        if let Some((_, lc)) = self.terms.first() {
            if *lc != 1 {
                let inv = fp.inv(*lc);
                for (_, c) in &mut self.terms {
                    *c = fp.mul(*c, inv);
                }
            }
        }
    }

    fn lt(&self) -> &Exp {
        &self.terms[0].0
    }

    fn lc(&self) -> u64 {
        self.terms[0].1
    }

    fn max_wdeg(&self, w: &[u32]) -> u32 {
        self.terms
            .first()
            .map_or(0, |(e, _)| wdeg_of(e, w, self.n))
    }

    fn max_tdeg(&self) -> u32 {
        self.terms
            .iter()
            .map(|(e, _)| tdeg_of(e, self.n))
            .max()
            .unwrap_or(0)
    }

    /// Tropical initial form `in_w(f)`: sum of all terms achieving `max_{term} wdeg_w(term)`.
    fn initial_form_w(&self, w: &[u32]) -> Self {
        if self.is_zero() {
            return Self::zero(self.n);
        }
        let top_w = self.max_wdeg(w);
        let terms: Vec<(Exp, u64)> = self
            .terms
            .iter()
            .take_while(|(e, _)| wdeg_of(e, w, self.n) == top_w)
            .copied()
            .collect();
        Self { n: self.n, terms }
    }

    fn add(&self, other: &Self, w: &[u32], fp: Fp) -> Self {
        let mut terms = Vec::with_capacity(self.terms.len() + other.terms.len());
        terms.extend_from_slice(&self.terms);
        terms.extend_from_slice(&other.terms);
        let mut p = Self { n: self.n, terms };
        p.normalize(w, fp);
        p
    }

    fn sub(&self, other: &Self, w: &[u32], fp: Fp) -> Self {
        let mut terms = Vec::with_capacity(self.terms.len() + other.terms.len());
        terms.extend_from_slice(&self.terms);
        for &(e, c) in &other.terms {
            terms.push((e, fp.neg(c)));
        }
        let mut p = Self { n: self.n, terms };
        p.normalize(w, fp);
        p
    }

    fn scale(&self, s: u64, fp: Fp) -> Self {
        let s = s % fp.p;
        if s == 0 {
            return Self::zero(self.n);
        }
        Self {
            n: self.n,
            terms: self
                .terms
                .iter()
                .map(|&(e, c)| (e, fp.mul(c, s)))
                .collect(),
        }
    }

    fn mul_monom(&self, m: &Exp, c_scale: u64, fp: Fp) -> Self {
        let c_scale = c_scale % fp.p;
        if c_scale == 0 || self.is_zero() {
            return Self::zero(self.n);
        }
        // Multiplying every exponent by `m` preserves `<_w` ordering strictly!
        Self {
            n: self.n,
            terms: self
                .terms
                .iter()
                .map(|&(e, c)| (exp_add(&e, m, self.n), fp.mul(c, c_scale)))
                .collect(),
        }
    }

    fn mul(&self, other: &Self, w: &[u32], fp: Fp) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.n);
        }
        let mut terms = Vec::with_capacity(self.terms.len() * other.terms.len());
        for &(ea, ca) in &self.terms {
            for &(eb, cb) in &other.terms {
                terms.push((exp_add(&ea, &eb, self.n), fp.mul(ca, cb)));
            }
        }
        let mut p = Self { n: self.n, terms };
        p.normalize(w, fp);
        p
    }

    fn to_msolve(&self, names: &[String]) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut out = String::new();
        for (idx, &(e, c)) in self.terms.iter().enumerate() {
            if idx > 0 {
                out.push('+');
            }
            let mon = format_monom(&e, names, self.n);
            if mon == "1" {
                let _ = write!(out, "{c}");
            } else if c == 1 {
                out.push_str(&mon);
            } else {
                let _ = write!(out, "{c}*{mon}");
            }
        }
        out
    }
}

// ── Buchberger Reduced `<_w`-Groebner Basis Engine ───────────────────

fn reduce_poly(f: &Poly, basis: &[Poly], w: &[u32], fp: Fp) -> Poly {
    let n = f.n;
    let mut p = f.resorted(w, fp);
    let mut rem_terms: Vec<(Exp, u64)> = Vec::new();
    while !p.is_zero() {
        let lt_p = *p.lt();
        let lc_p = p.lc();
        let mut reduced = false;
        for g in basis {
            if exp_divides(g.lt(), &lt_p, n) {
                let shift = exp_sub(&lt_p, g.lt(), n);
                let factor = fp.mul(lc_p, fp.inv(g.lc()));
                let sub = g.mul_monom(&shift, factor, fp);
                p = p.sub(&sub, w, fp);
                reduced = true;
                break;
            }
        }
        if !reduced {
            rem_terms.push((lt_p, lc_p));
            p.terms.remove(0);
        }
    }
    Poly {
        n,
        terms: rem_terms,
    }
}

fn spoly(f: &Poly, g: &Poly, w: &[u32], fp: Fp) -> Poly {
    let n = f.n;
    let lcm = exp_lcm(f.lt(), g.lt(), n);
    let sf = exp_sub(&lcm, f.lt(), n);
    let sg = exp_sub(&lcm, g.lt(), n);
    let tf = f.mul_monom(&sf, fp.inv(f.lc()), fp);
    let tg = g.mul_monom(&sg, fp.inv(g.lc()), fp);
    tf.sub(&tg, w, fp)
}

fn buchberger_reduced_gb(gens: &[Poly], w: &[u32], n: usize, fp: Fp) -> Vec<Poly> {
    let mut basis: Vec<Poly> = Vec::new();
    for g in gens {
        let mut c = g.resorted(w, fp);
        if !c.is_zero() {
            c.make_monic(fp);
            basis.push(c);
        }
    }
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for i in 0..basis.len() {
        for j in (i + 1)..basis.len() {
            pairs.push((i, j));
        }
    }
    while let Some((i, j)) = pairs.pop() {
        if exp_coprime(basis[i].lt(), basis[j].lt(), n) {
            continue;
        }
        let sp = spoly(&basis[i], &basis[j], w, fp);
        let mut rem = reduce_poly(&sp, &basis, w, fp);
        if !rem.is_zero() {
            rem.make_monic(fp);
            if rem.lt()[..n].iter().all(|&x| x == 0) {
                return vec![Poly::constant(n, 1, fp)];
            }
            let new_idx = basis.len();
            for k in 0..new_idx {
                pairs.push((k, new_idx));
            }
            basis.push(rem);
        }
    }

    // Minimalize leading monomials.
    let mut keep = vec![true; basis.len()];
    for i in 0..basis.len() {
        if !keep[i] {
            continue;
        }
        for j in 0..basis.len() {
            if i == j || !keep[j] {
                continue;
            }
            if exp_divides(basis[j].lt(), basis[i].lt(), n) {
                keep[i] = false;
                break;
            }
        }
    }
    let minimal: Vec<Poly> = basis
        .into_iter()
        .enumerate()
        .filter_map(|(i, g)| if keep[i] { Some(g) } else { None })
        .collect();

    // Auto-reduce tails and sort canonically by `<_w`-ascending leading monomial.
    let mut reduced = Vec::with_capacity(minimal.len());
    for i in 0..minimal.len() {
        let others: Vec<Poly> = minimal
            .iter()
            .enumerate()
            .filter_map(|(j, h)| if i != j { Some(h.clone()) } else { None })
            .collect();
        let mut g = reduce_poly(&minimal[i], &others, w, fp);
        g.make_monic(fp);
        reduced.push(g);
    }
    reduced.sort_by(|a, b| cmp_weighted(a.lt(), b.lt(), w, n));
    reduced
}

fn verify_gb_spairs_zero(gb: &[Poly], w: &[u32], fp: Fp) -> bool {
    for i in 0..gb.len() {
        for j in (i + 1)..gb.len() {
            let sp = spoly(&gb[i], &gb[j], w, fp);
            let rem = reduce_poly(&sp, gb, w, fp);
            if !rem.is_zero() {
                return false;
            }
        }
    }
    true
}

// ── Kummer Squaring-Chain + Semaev System Construction ───────────────

#[derive(Clone, Debug)]
struct DecompositionSystem {
    n: usize,
    m: usize,
    t: usize,
    has_u: bool,
    u_idx: usize,
    names: Vec<String>,
    tower_eqs: Vec<Poly>,
    semaev_eqs: Vec<Poly>,
}

impl DecompositionSystem {
    fn summand_var_indices(&self, i: usize) -> Vec<usize> {
        let mut idxs = Vec::with_capacity(self.t);
        idxs.push(i); // x_{i+1}
        let aux_base = self.m + usize::from(self.has_u) + i * (self.t - 1);
        for k in 0..(self.t - 1) {
            idxs.push(aux_base + k);
        }
        idxs
    }

    fn all_eqs(&self) -> Vec<Poly> {
        let mut v = Vec::with_capacity(self.tower_eqs.len() + self.semaev_eqs.len());
        v.extend_from_slice(&self.semaev_eqs);
        v.extend_from_slice(&self.tower_eqs);
        v
    }
}

#[allow(clippy::too_many_arguments)]
fn s3_poly(
    n: usize,
    slot1: Result<usize, u64>,
    slot2: Result<usize, u64>,
    slot3: Result<usize, u64>,
    a: u64,
    b: u64,
    w_unif: &[u32],
    fp: Fp,
) -> Poly {
    let to_poly = |s: Result<usize, u64>| match s {
        Ok(idx) => Poly::var(n, idx),
        Err(c) => Poly::constant(n, c, fp),
    };
    let x1 = to_poly(slot1);
    let x2 = to_poly(slot2);
    let x3 = to_poly(slot3);
    let ap = Poly::constant(n, a, fp);
    let bp = Poly::constant(n, b, fp);

    let sum = x1.add(&x2, w_unif, fp);
    let prod = x1.mul(&x2, w_unif, fp);
    let diff = x1.sub(&x2, w_unif, fp);

    let c2 = diff.mul(&diff, w_unif, fp);
    let inner = sum
        .mul(&prod.add(&ap, w_unif, fp), w_unif, fp)
        .add(&bp.scale(2, fp), w_unif, fp);
    let c1 = inner.scale(fp.p - 2, fp);
    let pm_a = prod.sub(&ap, w_unif, fp);
    let c0 = pm_a
        .mul(&pm_a, w_unif, fp)
        .sub(&sum.scale(fp.mul(4, b), fp), w_unif, fp);

    let x3_sq = x3.mul(&x3, w_unif, fp);
    c2.mul(&x3_sq, w_unif, fp)
        .add(&c1.mul(&x3, w_unif, fp), w_unif, fp)
        .add(&c0, w_unif, fp)
}

fn build_kummer_system(m: usize, t: usize, a: u64, b: u64, xr: u64, fp: Fp) -> DecompositionSystem {
    assert!(m == 2 || m == 3);
    assert!((2..=6).contains(&t));
    let has_u = m == 3;
    let n = m * t + usize::from(has_u);
    assert!(n <= MAX_VARS);

    let mut names = Vec::with_capacity(n);
    for i in 1..=m {
        names.push(format!("x{i}"));
    }
    let u_idx = m;
    if has_u {
        names.push("u".to_string());
    }
    for i in 1..=m {
        for k in 1..t {
            names.push(format!("y{i}_{k}"));
        }
    }
    assert_eq!(names.len(), n);

    let w_unif = vec![1u32; n];
    let mut semaev_eqs = Vec::new();
    if m == 2 {
        semaev_eqs.push(s3_poly(n, Ok(0), Ok(1), Err(xr), a, b, &w_unif, fp));
    } else {
        semaev_eqs.push(s3_poly(n, Ok(0), Ok(1), Ok(u_idx), a, b, &w_unif, fp));
        semaev_eqs.push(s3_poly(n, Ok(u_idx), Ok(2), Err(xr), a, b, &w_unif, fp));
    }

    let aux_base = m + usize::from(has_u);
    let mut tower_eqs = Vec::with_capacity(m * t);
    for i in 0..m {
        let y_idx = |k: usize| aux_base + i * (t - 1) + (k - 1);
        let x = Poly::var(n, i);
        let x2 = x.mul(&x, &w_unif, fp);
        tower_eqs.push(Poly::var(n, y_idx(1)).sub(&x2, &w_unif, fp));
        for k in 1..=(t - 2) {
            let yk = Poly::var(n, y_idx(k));
            let yk2 = yk.mul(&yk, &w_unif, fp);
            tower_eqs.push(Poly::var(n, y_idx(k + 1)).sub(&yk2, &w_unif, fp));
        }
        let ytop = Poly::var(n, y_idx(t - 1));
        let ytop2 = ytop.mul(&ytop, &w_unif, fp);
        tower_eqs.push(ytop2.sub(&Poly::constant(n, 1, fp), &w_unif, fp));
    }

    DecompositionSystem {
        n,
        m,
        t,
        has_u,
        u_idx,
        names,
        tower_eqs,
        semaev_eqs,
    }
}

// ── 35 Tropical Weight Schedules ─────────────────────────────────────

#[derive(Clone, Debug)]
struct WeightScheduleSpec {
    name: String,
    kind: &'static str,
    // Per-summand level profiles (3 summands x 6 levels) + u weight; dynamic schedules compute from t.
    profiles: [[u32; 6]; 3],
    u_weight: u32,
}

fn all_weight_specs() -> Vec<WeightScheduleSpec> {
    let mut out = Vec::with_capacity(35);
    out.push(WeightScheduleSpec {
        name: "uniform".to_string(),
        kind: "uniform",
        profiles: [[1; 6]; 3],
        u_weight: 1,
    });
    out.push(WeightScheduleSpec {
        name: "pole".to_string(),
        kind: "pole",
        profiles: [[1, 2, 4, 8, 16, 32]; 3],
        u_weight: 1,
    });
    out.push(WeightScheduleSpec {
        name: "reverse_tower".to_string(),
        kind: "reverse_tower",
        profiles: [[0; 6]; 3],
        u_weight: 0,
    });

    // 16 S_m-symmetric searched profiles in {1..8}: 8 extremal + 8 PRNG draws.
    let fixed_sym: [([u32; 6], u32); 8] = [
        ([1, 2, 3, 4, 5, 6], 1), // linear upward ramp
        ([6, 5, 4, 3, 2, 1], 6), // linear downward ramp
        ([1, 3, 7, 8, 8, 8], 1), // super-doubling bottom collapse -> mixed-radix (8,2,2,2)
        ([1, 4, 8, 8, 8, 8], 2), // strong bottom collapse + wall
        ([2, 3, 5, 8, 8, 8], 2), // Fibonacci sub-doubling
        ([1, 8, 1, 8, 1, 8], 1), // alternating odd-level collapse
        ([8, 1, 8, 1, 8, 1], 8), // alternating even-level collapse
        ([8, 4, 2, 1, 2, 4], 4), // V-shaped convex profile
    ];
    for (idx, &(prof, uw)) in fixed_sym.iter().enumerate() {
        out.push(WeightScheduleSpec {
            name: format!("search_{idx:02}"),
            kind: "searched_sym",
            profiles: [prof; 3],
            u_weight: uw,
        });
    }
    let mut rng_sym = SplitMix64::from_tuple("searched_weights_sym", ROOT_SEED, 0, 0, 0, 0);
    for idx in 8..16 {
        let mut prof = [1u32; 6];
        for v in &mut prof {
            *v = rng_sym.range_incl(1, 8);
        }
        let uw = rng_sym.range_incl(1, 8);
        out.push(WeightScheduleSpec {
            name: format!("search_{idx:02}"),
            kind: "searched_sym",
            profiles: [prof; 3],
            u_weight: uw,
        });
    }

    // 16 summand-asymmetric searched profiles in {1..8}^n.
    let mut rng_asym = SplitMix64::from_tuple("searched_weights_asym", ROOT_SEED, 0, 0, 0, 0);
    for idx in 16..32 {
        let mut profiles = [[1u32; 6]; 3];
        if idx == 16 {
            profiles[0] = [1, 2, 4, 8, 8, 8];
            profiles[1] = [8, 4, 2, 1, 1, 1];
            profiles[2] = [1, 1, 1, 1, 1, 1];
        } else if idx == 17 {
            profiles[0] = [1, 5, 8, 8, 8, 8];
            profiles[1] = [2, 3, 4, 5, 6, 7];
            profiles[2] = [7, 5, 3, 1, 2, 4];
        } else {
            for s in &mut profiles {
                for v in s.iter_mut() {
                    *v = rng_asym.range_incl(1, 8);
                }
            }
        }
        let uw = rng_asym.range_incl(1, 8);
        out.push(WeightScheduleSpec {
            name: format!("search_{idx:02}"),
            kind: "searched_asym",
            profiles,
            u_weight: uw,
        });
    }
    assert_eq!(out.len(), 35);
    out
}

impl WeightScheduleSpec {
    fn instantiate(&self, sys: &DecompositionSystem) -> Vec<u32> {
        let mut w = vec![1u32; sys.n];
        if self.kind == "reverse_tower" {
            let top = 1u32 << (sys.t - 1);
            for i in 0..sys.m {
                let idxs = sys.summand_var_indices(i);
                for (lvl, &v_idx) in idxs.iter().enumerate() {
                    w[v_idx] = 1u32 << (sys.t - 1 - lvl);
                }
            }
            if sys.has_u {
                w[sys.u_idx] = top;
            }
            return w;
        }
        for i in 0..sys.m {
            let idxs = sys.summand_var_indices(i);
            for (lvl, &v_idx) in idxs.iter().enumerate() {
                w[v_idx] = self.profiles[i][lvl];
            }
        }
        if sys.has_u {
            w[sys.u_idx] = self.u_weight;
        }
        w
    }
}

// ── Tower Groebner Basis, Staircase Enumeration & Quotient Macaulay ──

#[derive(Clone, Debug)]
struct TowerGbData {
    gb: Vec<Poly>,
    std_monoms: Vec<Exp>, // sorted in `<_w`-ASCENDING order
    n_monomial_in_w: usize,
    n_wall_in_w: usize,
    cone_signature: String,
    initial_forms_rendered: Vec<String>,
}

fn compute_tower_gb_and_staircase(
    sys: &DecompositionSystem,
    w: &[u32],
    fp: Fp,
    cross_check_full_buchberger: bool,
) -> TowerGbData {
    // Compute reduced `<_w`-Groebner basis per summand (t <= 6 vars each) and merge.
    let mut merged_gb: Vec<Poly> = Vec::new();
    let mut per_summand_stds: Vec<Vec<Exp>> = Vec::with_capacity(sys.m);

    for i in 0..sys.m {
        let var_idxs = sys.summand_var_indices(i);
        let eq_slice = &sys.tower_eqs[(i * sys.t)..((i + 1) * sys.t)];
        // Run Buchberger in the full n-variable ring on summand i's t equations.
        let gb_i = buchberger_reduced_gb(eq_slice, w, sys.n, fp);

        // Find univariate pure-power ceiling for each of summand i's t variables.
        let mut ceilings = vec![0u8; sys.t];
        for (loc, &v_idx) in var_idxs.iter().enumerate() {
            for g in &gb_i {
                let lt = g.lt();
                let is_pure = (0..sys.n).all(|k| k == v_idx || lt[k] == 0) && lt[v_idx] > 0;
                if is_pure {
                    ceilings[loc] = if ceilings[loc] == 0 {
                        lt[v_idx]
                    } else {
                        ceilings[loc].min(lt[v_idx])
                    };
                }
            }
            assert!(
                ceilings[loc] > 0,
                "summand {i} var {} lacks pure-power leading monomial in zero-dim tower GB",
                sys.names[v_idx]
            );
        }

        // Enumerate standard monomials of summand i outside LT(gb_i).
        let mut std_i: Vec<Exp> = Vec::new();
        let mut cur = [0u8; MAX_VARS];
        fn rec_enum(
            loc: usize,
            var_idxs: &[usize],
            ceilings: &[u8],
            gb_i: &[Poly],
            n: usize,
            cur: &mut Exp,
            out: &mut Vec<Exp>,
        ) {
            if loc == var_idxs.len() {
                if gb_i.iter().all(|g| !exp_divides(g.lt(), cur, n)) {
                    out.push(*cur);
                }
                return;
            }
            let v_idx = var_idxs[loc];
            for deg in 0..ceilings[loc] {
                cur[v_idx] = deg;
                rec_enum(loc + 1, var_idxs, ceilings, gb_i, n, cur, out);
            }
            cur[v_idx] = 0;
        }
        rec_enum(0, &var_idxs, &ceilings, &gb_i, sys.n, &mut cur, &mut std_i);
        assert_eq!(
            std_i.len(),
            1usize << sys.t,
            "summand {i} staircase must have 2^t = {} monomials, got {}",
            1usize << sys.t,
            std_i.len()
        );
        per_summand_stds.push(std_i);
        merged_gb.extend(gb_i);
    }

    merged_gb.sort_by(|a, b| cmp_weighted(a.lt(), b.lt(), w, sys.n));
    if cross_check_full_buchberger {
        let full_gb = buchberger_reduced_gb(&sys.tower_eqs, w, sys.n, fp);
        assert_eq!(
            merged_gb, full_gb,
            "per-summand tower GB must match full multivariate Buchberger exactly"
        );
    } else {
        assert!(
            verify_gb_spairs_zero(&merged_gb, w, fp),
            "merged tower GB failed Buchberger S-pair check"
        );
    }

    // Cartesian product of per-summand standard monomials -> 2^(m*t) tower staircase.
    let expected_dim = 1usize << (sys.m * sys.t);
    let mut std_monoms: Vec<Exp> = Vec::with_capacity(expected_dim);
    if sys.m == 2 {
        for a in &per_summand_stds[0] {
            for b in &per_summand_stds[1] {
                let prod = exp_add(a, b, sys.n);
                std_monoms.push(prod);
            }
        }
    } else {
        for a in &per_summand_stds[0] {
            for b in &per_summand_stds[1] {
                let ab = exp_add(a, b, sys.n);
                for c in &per_summand_stds[2] {
                    std_monoms.push(exp_add(&ab, c, sys.n));
                }
            }
        }
    }
    assert_eq!(std_monoms.len(), expected_dim);
    // Double-check every Cartesian monomial is indeed outside LT(merged_gb).
    for m_exp in &std_monoms {
        debug_assert!(merged_gb.iter().all(|g| !exp_divides(g.lt(), m_exp, sys.n)));
    }
    std_monoms.sort_by(|a, b| cmp_weighted(a, b, w, sys.n));

    let mut n_monomial_in_w = 0usize;
    let mut n_wall_in_w = 0usize;
    let mut lt_parts = Vec::with_capacity(merged_gb.len());
    let mut initial_forms_rendered = Vec::with_capacity(merged_gb.len());
    for g in &merged_gb {
        let in_g = g.initial_form_w(w);
        if in_g.terms.len() == 1 {
            n_monomial_in_w += 1;
        } else {
            n_wall_in_w += 1;
        }
        lt_parts.push(format_monom(g.lt(), &sys.names, sys.n));
        initial_forms_rendered.push(in_g.to_msolve(&sys.names));
    }
    let cone_signature = lt_parts.join(",");

    TowerGbData {
        gb: merged_gb,
        std_monoms,
        n_monomial_in_w,
        n_wall_in_w,
        cone_signature,
        initial_forms_rendered,
    }
}

/// Pure monic binomial rewrite rules extracted from `G_w(I_tower)`: `lt -> tail_exp` (coeff 1).
#[derive(Clone, Debug)]
struct BinomialTowerReducer {
    n: usize,
    rules: Vec<(Exp, Exp)>,
}

impl BinomialTowerReducer {
    fn from_tower_gb(gb: &[Poly], n: usize, fp: Fp) -> Self {
        let mut rules = Vec::with_capacity(gb.len());
        for g in gb {
            assert_eq!(
                g.terms.len(),
                2,
                "Kummer tower GB element must be a pure binomial"
            );
            assert_eq!(g.terms[0].1, 1);
            assert_eq!(
                g.terms[1].1,
                fp.p - 1,
                "Kummer tower binomial must have form LT - tail"
            );
            rules.push((g.terms[0].0, g.terms[1].0));
        }
        Self { n, rules }
    }

    #[inline]
    fn reduce_exp(&self, mut e: Exp) -> Exp {
        loop {
            let mut changed = false;
            for (lt, tail) in &self.rules {
                if exp_divides(lt, &e, self.n) {
                    for k in 0..self.n {
                        e[k] = e[k] - lt[k] + tail[k];
                    }
                    changed = true;
                }
            }
            if !changed {
                return e;
            }
        }
    }
}

#[derive(Clone, Debug)]
struct WeightedMacaulayOutcome {
    tower_staircase_dim: usize,
    tower_gb_size: usize,
    tower_in_w_monomial: usize,
    tower_in_w_wall: usize,
    tower_cone_signature: String,
    tower_initial_forms: Vec<String>,
    w_solve: u32,
    d_fall: Option<u32>,
    macaulay_cols: usize,
    macaulay_rows: usize,
    macaulay_rank: usize,
    full_staircase_dim: usize,
    full_gb_size: usize,
    full_in_w_monomial: usize,
    full_in_w_wall: usize,
    full_initial_forms: Vec<String>,
    full_leading_monomials: Vec<String>,
    full_gb_polys: Vec<Poly>,
}

fn find_highest_set_bit(mask: &[u64], mut top_word: usize) -> Option<usize> {
    loop {
        let word = mask[top_word];
        if word != 0 {
            let bit = 63 - (word.leading_zeros() as usize);
            return Some((top_word << 6) | bit);
        }
        if top_word == 0 {
            return None;
        }
        top_word -= 1;
    }
}

#[derive(Clone, Debug)]
struct PivotRow {
    epoch: u32,
    /// Monic pivot tail entries strictly `< lead_col` in ascending column order.
    tail: Vec<(u32, u16)>,
}

/// Lazily path-compresses `pivots[c_idx]` only when `row.epoch < cur_epoch` (i.e. a
/// lower-column pivot arrived after `pivots[c_idx]` was last reduced) and a tail
/// entry actually hits an existing pivot.
fn ensure_pivot_rref(
    c_idx: usize,
    cur_epoch: u32,
    pivots: &mut [Option<PivotRow>],
    comp_acc: &mut [u64],
    comp_mask: &mut [u64],
    fp: Fp,
) {
    let mut mark_fresh = false;
    let needs_compress = match pivots[c_idx].as_ref() {
        Some(prow) => {
            if prow.epoch == cur_epoch {
                false
            } else if prow
                .tail
                .iter()
                .any(|&(pc, _)| pivots[pc as usize].is_some())
            {
                true
            } else {
                mark_fresh = true;
                false
            }
        }
        None => false,
    };
    if mark_fresh {
        if let Some(prow) = pivots[c_idx].as_mut() {
            prow.epoch = cur_epoch;
        }
    }
    if !needs_compress {
        return;
    }
    let old_prow = pivots[c_idx].take().expect("pivot exists");
    let mut top_word = 0usize;
    for &(pc, pv) in &old_prow.tail {
        let idx = pc as usize;
        comp_acc[idx] += u64::from(pv);
        let w_idx = idx >> 6;
        comp_mask[w_idx] |= 1u64 << (idx & 63);
        if w_idx > top_word {
            top_word = w_idx;
        }
    }
    let mut kept_tail: Vec<(u32, u16)> = Vec::new();
    while let Some(tc) = find_highest_set_bit(comp_mask, top_word) {
        top_word = tc >> 6;
        let val = comp_acc[tc] % fp.p;
        comp_acc[tc] = 0;
        comp_mask[top_word] &= !(1u64 << (tc & 63));
        if val == 0 {
            continue;
        }
        if let Some(ref sub_piv) = pivots[tc] {
            let factor = fp.p - val;
            for &(pc, pv) in &sub_piv.tail {
                let idx = pc as usize;
                comp_acc[idx] += factor * u64::from(pv);
                comp_mask[idx >> 6] |= 1u64 << (idx & 63);
            }
        } else {
            kept_tail.push((tc as u32, val as u16));
        }
    }
    kept_tail.reverse();
    pivots[c_idx] = Some(PivotRow {
        epoch: cur_epoch,
        tail: kept_tail,
    });
}

fn solve_weighted_macaulay(
    sys: &DecompositionSystem,
    w: &[u32],
    d_sol: usize,
    fp: Fp,
    cross_check_tower_buchberger: bool,
) -> WeightedMacaulayOutcome {
    let tower = compute_tower_gb_and_staircase(sys, w, fp, cross_check_tower_buchberger);
    let n_std = tower.std_monoms.len();
    let reducer = BinomialTowerReducer::from_tower_gb(&tower.gb, sys.n, fp);

    let std_wdeg: Vec<u32> = tower
        .std_monoms
        .iter()
        .map(|e| wdeg_of(e, w, sys.n))
        .collect();
    let w_u = if sys.has_u { w[sys.u_idx] } else { 0 };

    // Normalize Semaev generators modulo G_w(I_tower), decomposing each term into (tau_id, u_exp, coeff).
    type NormGen = (u32, Vec<(usize, u16, u64)>);
    let mut unique_patterns: Vec<Exp> = Vec::new();
    // Each generator becomes Vec<(pattern_idx, u_exp, coeff)> + top_wdeg.
    let mut norm_gens: Vec<NormGen> = Vec::with_capacity(sys.semaev_eqs.len());

    for f in &sys.semaev_eqs {
        let nf = reduce_poly(f, &tower.gb, w, fp);
        assert!(!nf.is_zero(), "Semaev generator reduced to 0 modulo I_tower");
        let gen_wdeg = nf.max_wdeg(w);
        let mut terms_enc = Vec::with_capacity(nf.terms.len());
        for &(e, coeff) in &nf.terms {
            let mut tower_part = e;
            let u_exp = if sys.has_u {
                let r = u16::from(tower_part[sys.u_idx]);
                tower_part[sys.u_idx] = 0;
                r
            } else {
                0
            };
            let pat_idx = if let Some(pos) = unique_patterns
                .iter()
                .position(|p| p[..sys.n] == tower_part[..sys.n])
            {
                pos
            } else {
                unique_patterns.push(tower_part);
                unique_patterns.len() - 1
            };
            terms_enc.push((pat_idx, u_exp, coeff));
        }
        norm_gens.push((gen_wdeg, terms_enc));
    }

    // Precompute `mul_table[pat_idx][tau] -> new_tau` in O(|patterns| * 2^(m*t)).
    let mut mul_table: Vec<Vec<u16>> = Vec::with_capacity(unique_patterns.len());
    for pat in &unique_patterns {
        let mut row = Vec::with_capacity(n_std);
        for std_e in &tower.std_monoms {
            let prod = exp_add(std_e, pat, sys.n);
            let red = reducer.reduce_exp(prod);
            let tau_idx = tower
                .std_monoms
                .binary_search_by(|probe| cmp_weighted(probe, &red, w, sys.n))
                .expect("reduced tower product must lie in Std_{<_w}(I_tower)");
            row.push(tau_idx as u16);
        }
        mul_table.push(row);
    }

    // Divisibility table / helper on tower standard monomials for instant staircase tracking.
    // Note: in `std_monoms`, `u_idx` exponent is always 0, so `exp_divides` checks tower vars.

    // Incremental filtration by weighted degree `W`.
    let mut cols: Vec<(u16, u16)> = Vec::new(); // (tau_id, u_exp), globally sorted `<_w`-ASCENDING
    let mut col_wdeg: Vec<u32> = Vec::new();
    let mut col_of: Vec<Vec<u32>> = Vec::new(); // col_of[r][tau] = col_idx (u32::MAX if unallocated)

    let mut pivots: Vec<Option<PivotRow>> = Vec::new();
    let mut highest_pivot_col: usize = 0;
    let mut cur_epoch: u32 = 0;
    let mut acc: Vec<u64> = Vec::new();
    let mut mask: Vec<u64> = Vec::new();
    let mut comp_acc: Vec<u64> = Vec::new();
    let mut comp_mask: Vec<u64> = Vec::new();

    let mut alive_m2 = if !sys.has_u {
        vec![1u8; n_std]
    } else {
        Vec::new()
    };
    let mut rem_dim_m2 = n_std;
    let mut r_min_m3 = if sys.has_u {
        vec![u16::MAX; n_std]
    } else {
        Vec::new()
    };

    let min_gen_wdeg = norm_gens.iter().map(|&(gw, _)| gw).min().unwrap_or(0);
    let max_std_wdeg = std_wdeg.iter().copied().max().unwrap_or(0);
    let max_gen_wdeg = norm_gens.iter().map(|&(gw, _)| gw).max().unwrap_or(0);
    let w_upper_cap = if !sys.has_u {
        max_std_wdeg + max_gen_wdeg
    } else {
        // Safe generous upper cap; m=3 always solves well below this.
        max_std_wdeg + max_gen_wdeg + 64 * w_u.max(1)
    };

    let mut d_fall: Option<u32> = None;
    let mut total_rows = 0usize;
    let mut rank = 0usize;
    let mut w_solve_found: Option<u32> = None;

    for w_cur in 0..=w_upper_cap {
        // 1. Allocate all new standard columns of exact weighted degree `w_cur`.
        let mut new_cols: Vec<(Exp, u16, u16)> = Vec::new();
        if !sys.has_u {
            for (tau, &tw) in std_wdeg.iter().enumerate() {
                if tw == w_cur {
                    new_cols.push((tower.std_monoms[tau], tau as u16, 0));
                }
            }
        } else {
            let max_r = (w_cur / w_u) as usize;
            for r in 0..=max_r {
                let rem_w = w_cur - (r as u32) * w_u;
                for (tau, &tw) in std_wdeg.iter().enumerate() {
                    if tw == rem_w {
                        let mut full_e = tower.std_monoms[tau];
                        full_e[sys.u_idx] = u8::try_from(r).expect("u degree >= 256");
                        new_cols.push((full_e, tau as u16, r as u16));
                    }
                }
            }
        }

        if !new_cols.is_empty() {
            new_cols.sort_by(|(ea, _, _), (eb, _, _)| cmp_weighted(ea, eb, w, sys.n));
            for (_, tau, r) in new_cols {
                let r_idx = r as usize;
                if col_of.len() <= r_idx {
                    col_of.resize_with(r_idx + 1, || vec![u32::MAX; n_std]);
                }
                let c_idx = cols.len() as u32;
                col_of[r_idx][tau as usize] = c_idx;
                cols.push((tau, r));
                col_wdeg.push(w_cur);
            }
            pivots.resize(cols.len(), None);
            acc.resize(cols.len(), 0);
            mask.resize((cols.len() + 63) >> 6, 0);
            comp_acc.resize(cols.len(), 0);
            comp_mask.resize((cols.len() + 63) >> 6, 0);
        }

        if w_cur < min_gen_wdeg {
            continue;
        }

        // 2. Generate and echelonize all multiplier rows with `wdeg(mu) + wdeg(gen) == w_cur`.
        for (gen_wdeg, terms_enc) in &norm_gens {
            if w_cur < *gen_wdeg {
                continue;
            }
            let target_mu_w = w_cur - *gen_wdeg;
            let max_r = if sys.has_u {
                (target_mu_w / w_u) as usize
            } else {
                0
            };
            for r in 0..=max_r {
                let needed_tw = target_mu_w - (r as u32) * w_u;
                for (tau, &tw) in std_wdeg.iter().enumerate() {
                    if tw != needed_tw {
                        continue;
                    }
                    total_rows += 1;

                    let mut top_word = 0usize;
                    for &(pat_idx, r_term, coeff) in terms_enc {
                        let new_tau = mul_table[pat_idx][tau] as usize;
                        let new_r = r + (r_term as usize);
                        let c_idx = col_of[new_r][new_tau] as usize;
                        assert!(
                            c_idx < cols.len(),
                            "NF exceeded weighted degree bound at W = {w_cur}"
                        );
                        acc[c_idx] += coeff;
                        let w_idx = c_idx >> 6;
                        mask[w_idx] |= 1u64 << (c_idx & 63);
                        if w_idx > top_word {
                            top_word = w_idx;
                        }
                    }

                    // Reduce ALL columns against existing pivots from highest column index downwards
                    // (immediate RREF tail reduction prevents triangular cascade fill-in!).
                    let mut kept_nonpivots: Vec<(u32, u64)> = Vec::new();
                    while let Some(c_idx) = find_highest_set_bit(&mask, top_word) {
                        top_word = c_idx >> 6;
                        let val = acc[c_idx] % fp.p;
                        acc[c_idx] = 0;
                        mask[top_word] &= !(1u64 << (c_idx & 63));
                        if val == 0 {
                            continue;
                        }
                        if pivots[c_idx].is_some() {
                            ensure_pivot_rref(
                                c_idx,
                                cur_epoch,
                                &mut pivots,
                                &mut comp_acc,
                                &mut comp_mask,
                                fp,
                            );
                        }
                        if let Some(ref piv_row) = pivots[c_idx] {
                            // `piv_row` is monic (`lc == 1` at `c_idx`), so subtract `val * piv_row.tail` on `< c_idx`.
                            let factor = fp.p - val;
                            for &(pc, pv) in &piv_row.tail {
                                let idx = pc as usize;
                                acc[idx] += factor * u64::from(pv);
                                mask[idx >> 6] |= 1u64 << (idx & 63);
                            }
                        } else {
                            kept_nonpivots.push((c_idx as u32, val));
                        }
                    }

                    if !kept_nonpivots.is_empty() {
                        let (lead_col_u32, lead_val) = kept_nonpivots[0];
                        let lead_col = lead_col_u32 as usize;
                        let inv_lead = fp.inv(lead_val);
                        let piv_tail: Vec<(u32, u16)> = kept_nonpivots[1..]
                            .iter()
                            .rev()
                            .map(|&(idx, v)| (idx, fp.mul(v, inv_lead) as u16))
                            .collect();
                        if lead_col < highest_pivot_col {
                            cur_epoch = cur_epoch.wrapping_add(1);
                        } else {
                            highest_pivot_col = lead_col;
                        }

                        if col_wdeg[lead_col] < w_cur && d_fall.is_none() {
                            d_fall = Some(w_cur);
                        }
                        rank += 1;
                        let (tau_p, r_p) = cols[lead_col];
                        let tau_p_usize = tau_p as usize;
                        if !sys.has_u {
                            if alive_m2[tau_p_usize] == 1 {
                                let e_p = &tower.std_monoms[tau_p_usize];
                                for (tau_q, alive_slot) in alive_m2.iter_mut().enumerate().take(n_std) {
                                    if *alive_slot == 1
                                        && exp_divides(e_p, &tower.std_monoms[tau_q], sys.n)
                                    {
                                        *alive_slot = 0;
                                        rem_dim_m2 -= 1;
                                    }
                                }
                            }
                        } else if r_p < r_min_m3[tau_p_usize] {
                            let e_p = &tower.std_monoms[tau_p_usize];
                            for (tau_q, r_slot) in r_min_m3.iter_mut().enumerate().take(n_std) {
                                if r_p < *r_slot
                                    && exp_divides(e_p, &tower.std_monoms[tau_q], sys.n)
                                {
                                    *r_slot = r_p;
                                }
                            }
                        }
                        pivots[lead_col] = Some(PivotRow {
                            epoch: cur_epoch,
                            tail: piv_tail,
                        });
                    }
                }
            }
        }

        // 3. Check Macaulay quotient-dimension closure at the end of degree `w_cur`.
        let cur_staircase = if !sys.has_u {
            Some(rem_dim_m2)
        } else if r_min_m3.iter().all(|&v| v < u16::MAX) {
            Some(r_min_m3.iter().map(|&v| usize::from(v)).sum::<usize>())
        } else {
            None
        };

        if let Some(dim) = cur_staircase {
            assert!(
                dim >= d_sol,
                "staircase dimension {dim} dropped strictly below oracle d_sol = {d_sol}"
            );
            if dim == d_sol {
                w_solve_found = Some(w_cur);
                break;
            }
        }
    }

    let w_solve = w_solve_found.expect("weighted Macaulay filtration failed to reach d_sol");
    let macaulay_cols = cols.len();

    // Verify Macaulay dimension bound inside C_{<= W_solve}: non-pivot columns >= standard monomials with wdeg <= W_solve
    // (strict inequality occurs when a degree-fallen pivot p of wdeg < W_solve eliminates multiples m*LT(p) in J_{W_solve}
    // before m*p enters the linear vector-space span of higher-W Macaulay matrices).
    let non_pivot_cols = macaulay_cols - rank;
    let std_in_cols = (0..macaulay_cols)
        .filter(|&c| {
            let (tau, r) = cols[c];
            if !sys.has_u {
                alive_m2[tau as usize] == 1
            } else {
                r < r_min_m3[tau as usize]
            }
        })
        .count();
    assert!(
        non_pivot_cols >= std_in_cols,
        "Macaulay rank exceeded theoretical quotient nullity inside C_{{<= W_solve}}"
    );

    // Reconstruct the unique reduced `<_w`-Groebner basis `G_w(I_full)` in `R`
    // by selecting the minimal leading-monomial generators from `pivots union G_w(I_tower)`
    // and auto-reducing their tails modulo each other.
    let col_to_exp = |c_idx: usize| -> Exp {
        let (tau, r) = cols[c_idx];
        let mut e = tower.std_monoms[tau as usize];
        if sys.has_u {
            e[sys.u_idx] = r as u8;
        }
        e
    };

    // Collect `(lt_exp, source)` before materializing only the minimal generators!
    enum MinSource {
        Pivot(usize),
        Tower(usize),
    }
    let mut all_lts: Vec<(Exp, MinSource)> = Vec::new();
    for (c_idx, maybe_row) in pivots.iter().enumerate() {
        if maybe_row.is_some() {
            all_lts.push((col_to_exp(c_idx), MinSource::Pivot(c_idx)));
        }
    }
    for (t_idx, g) in tower.gb.iter().enumerate() {
        all_lts.push((*g.lt(), MinSource::Tower(t_idx)));
    }

    let mut keep = vec![true; all_lts.len()];
    for i in 0..all_lts.len() {
        if !keep[i] {
            continue;
        }
        for j in 0..all_lts.len() {
            if i == j || !keep[j] {
                continue;
            }
            if exp_divides(&all_lts[j].0, &all_lts[i].0, sys.n) {
                if all_lts[j].0[..sys.n] == all_lts[i].0[..sys.n] && j > i {
                    continue;
                }
                keep[i] = false;
                break;
            }
        }
    }

    let mut minimal_polys: Vec<Poly> = Vec::new();
    for (i, (_, src)) in all_lts.into_iter().enumerate() {
        if !keep[i] {
            continue;
        }
        let mut p_i = match src {
            MinSource::Pivot(c_idx) => {
                // Fast flat-accumulator back-reduction of this single minimal pivot row against lower pivots!
                let prow = pivots[c_idx].as_ref().expect("pivot exists");
                let mut top_word = 0usize;
                for &(pc, pv) in &prow.tail {
                    let idx = pc as usize;
                    acc[idx] += u64::from(pv);
                    let w_idx = idx >> 6;
                    mask[w_idx] |= 1u64 << (idx & 63);
                    if w_idx > top_word {
                        top_word = w_idx;
                    }
                }
                let mut kept_tail: Vec<(u32, u16)> = Vec::new();
                while let Some(tc) = find_highest_set_bit(&mask, top_word) {
                    top_word = tc >> 6;
                    let val = acc[tc] % fp.p;
                    acc[tc] = 0;
                    mask[top_word] &= !(1u64 << (tc & 63));
                    if val == 0 {
                        continue;
                    }
                    if let Some(ref sub_piv) = pivots[tc] {
                        let factor = fp.p - val;
                        for &(pc, pv) in &sub_piv.tail {
                            let idx = pc as usize;
                            acc[idx] += factor * u64::from(pv);
                            mask[idx >> 6] |= 1u64 << (idx & 63);
                        }
                    } else {
                        kept_tail.push((tc as u32, val as u16));
                    }
                }
                let mut terms: Vec<(Exp, u64)> = Vec::with_capacity(kept_tail.len() + 1);
                terms.push((col_to_exp(c_idx), 1u64));
                for (tc, tv) in kept_tail {
                    terms.push((col_to_exp(tc as usize), u64::from(tv)));
                }
                Poly { n: sys.n, terms }
            }
            MinSource::Tower(t_idx) => tower.gb[t_idx].clone(),
        };
        p_i.normalize(w, fp);
        p_i.make_monic(fp);
        minimal_polys.push(p_i);
    }

    // Sort minimal generators in `<_w`-ASCENDING order and auto-reduce bottom-up
    // against already-reduced lower generators (whose tails have <= d_sol terms, preventing DAG blowup!).
    minimal_polys.sort_by(|a, b| cmp_weighted(a.lt(), b.lt(), w, sys.n));
    let mut full_gb: Vec<Poly> = Vec::with_capacity(minimal_polys.len());
    for poly_i in minimal_polys {
        let mut g = reduce_poly(&poly_i, &full_gb, w, fp);
        g.make_monic(fp);
        full_gb.push(g);
    }
    full_gb.sort_by(|a, b| cmp_weighted(a.lt(), b.lt(), w, sys.n));

    let mut full_in_w_monomial = 0usize;
    let mut full_in_w_wall = 0usize;
    let mut full_initial_forms = Vec::with_capacity(full_gb.len());
    let mut full_leading_monomials = Vec::with_capacity(full_gb.len());
    for g in &full_gb {
        let in_g = g.initial_form_w(w);
        if in_g.terms.len() == 1 {
            full_in_w_monomial += 1;
        } else {
            full_in_w_wall += 1;
        }
        full_initial_forms.push(in_g.to_msolve(&sys.names));
        full_leading_monomials.push(format_monom(g.lt(), &sys.names, sys.n));
    }

    WeightedMacaulayOutcome {
        tower_staircase_dim: n_std,
        tower_gb_size: tower.gb.len(),
        tower_in_w_monomial: tower.n_monomial_in_w,
        tower_in_w_wall: tower.n_wall_in_w,
        tower_cone_signature: tower.cone_signature,
        tower_initial_forms: tower.initial_forms_rendered,
        w_solve,
        d_fall,
        macaulay_cols,
        macaulay_rows: total_rows,
        macaulay_rank: rank,
        full_staircase_dim: d_sol,
        full_gb_size: full_gb.len(),
        full_in_w_monomial,
        full_in_w_wall,
        full_initial_forms,
        full_leading_monomials,
        full_gb_polys: full_gb,
    }
}

// ── `msolve` 0.11.0 7-Schedule Driver ────────────────────────────────

#[derive(Clone, Debug)]
struct MsolveScheduleResult {
    schedule: &'static str,
    first_gb_rounds: usize,
    first_gb_solving_deg: u32,
    first_gb_max_cols: u64,
    first_gb_max_rows: u64,
    basis_size: u64,
    elapsed_s: f64,
    leading_staircase_dim: Option<usize>,
}

fn permute_and_render_msolve(
    sys: &DecompositionSystem,
    perm: &[usize], // new_pos -> old_var_idx
    homogenize: bool,
    p: u64,
    fp: Fp,
) -> (String, Vec<String>, u32) {
    let mut inv_perm = vec![0usize; sys.n];
    for (new_i, &old_i) in perm.iter().enumerate() {
        inv_perm[old_i] = new_i;
    }
    let total_vars = sys.n + usize::from(homogenize);
    let mut names: Vec<String> = perm.iter().map(|&old_i| sys.names[old_i].clone()).collect();
    if homogenize {
        names.push("h".to_string());
    }
    let w_unif = vec![1u32; total_vars];
    let eqs_orig = sys.all_eqs();
    let mut max_deg = 0u32;
    let mut rendered_eqs = Vec::with_capacity(eqs_orig.len());

    for eq in &eqs_orig {
        let d = eq.max_tdeg();
        max_deg = max_deg.max(d);
        let mut terms = Vec::with_capacity(eq.terms.len());
        for &(e, c) in &eq.terms {
            let mut ne = [0u8; MAX_VARS];
            for old_i in 0..sys.n {
                ne[inv_perm[old_i]] = e[old_i];
            }
            if homogenize {
                let td = tdeg_of(&e, sys.n);
                ne[sys.n] = (d - td) as u8;
            }
            terms.push((ne, c));
        }
        let mut peq = Poly {
            n: total_vars,
            terms,
        };
        peq.normalize(&w_unif, fp);
        rendered_eqs.push(peq.to_msolve(&names));
    }

    let mut text = String::new();
    text.push_str(&names.join(","));
    text.push('\n');
    let _ = writeln!(text, "{p}");
    text.push_str(&rendered_eqs.join(",\n"));
    text.push('\n');
    (text, names, max_deg)
}

fn parse_leading_ideal_staircase(out_text: &str, names: &[String]) -> Option<usize> {
    let lb = out_text.find('[')?;
    let rb = out_text[lb..].find(']')? + lb;
    let body = out_text[(lb + 1)..rb].trim();
    if body.is_empty() {
        return None;
    }
    if body == "1" {
        return Some(0);
    }
    let n = names.len();
    let mut lms: Vec<Exp> = Vec::new();
    for tok in body.split(',') {
        let tok = tok.trim();
        if tok.is_empty() {
            continue;
        }
        if tok == "1" {
            return Some(0);
        }
        let mut e = [0u8; MAX_VARS];
        for factor in tok.split('*') {
            let factor = factor.trim();
            let (vname, pow) = if let Some((vn, pw)) = factor.split_once('^') {
                (vn.trim(), pw.trim().parse::<u8>().ok()?)
            } else {
                (factor, 1u8)
            };
            // Skip numeric leading coefficient if present (e.g. in `-e` output).
            if vname.chars().all(|ch| ch.is_ascii_digit()) {
                continue;
            }
            let pos = names.iter().position(|nm| nm == vname)?;
            e[pos] = e[pos].saturating_add(pow);
        }
        lms.push(e);
    }
    // Check pure-power ceiling in every variable (zero-dimensional ideal).
    let mut ceilings = vec![0u8; n];
    for i in 0..n {
        for lm in &lms {
            let pure = (0..n).all(|k| k == i || lm[k] == 0) && lm[i] > 0;
            if pure {
                ceilings[i] = if ceilings[i] == 0 {
                    lm[i]
                } else {
                    ceilings[i].min(lm[i])
                };
            }
        }
        if ceilings[i] == 0 {
            return None;
        }
    }
    fn count_std(
        idx: usize,
        n: usize,
        ceilings: &[u8],
        lms: &[Exp],
        cur: &mut Exp,
    ) -> usize {
        if idx == n {
            return usize::from(lms.iter().all(|lm| !exp_divides(lm, cur, n)));
        }
        let mut acc = 0usize;
        for d in 0..ceilings[idx] {
            cur[idx] = d;
            if lms.iter().all(|lm| {
                // Early pruning on prefix `0..=idx`: if `lm` only uses variables `<= idx` and divides `cur`, prune!
                !((idx + 1..n).all(|k| lm[k] == 0) && exp_divides(lm, cur, idx + 1))
            }) {
                acc += count_std(idx + 1, n, ceilings, lms, cur);
            }
        }
        cur[idx] = 0;
        acc
    }
    let mut cur = [0u8; MAX_VARS];
    Some(count_std(0, n, &ceilings, &lms, &mut cur))
}

fn parse_msolve_log(log: &str, fallback_deg: u32) -> (usize, u32, u64, u64, u64, f64) {
    let mut rounds = 0usize;
    let mut max_deg = 0u32;
    let mut max_cols = 0u64;
    let mut max_rows = 0u64;
    let mut echelon_cols = 0u64;
    let mut echelon_rows = 0u64;
    let mut basis_size = 0u64;
    let mut elapsed_s = 0.0f64;

    for line in log.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("input in echelon form") {
            let toks: Vec<&str> = rest.split_whitespace().collect();
            if toks.len() >= 3 && toks[1] == "x" {
                if let (Ok(r), Ok(c)) = (toks[0].parse::<u64>(), toks[2].parse::<u64>()) {
                    echelon_rows = echelon_rows.max(r);
                    echelon_cols = echelon_cols.max(c);
                }
            }
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix("size of basis") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(v) = tok.parse::<u64>() {
                    basis_size = v;
                }
            }
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix("overall(elapsed)") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(v) = tok.parse::<f64>() {
                    elapsed_s = v;
                }
            }
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix("max. matrix data") {
            let toks: Vec<&str> = rest.split_whitespace().collect();
            if toks.len() >= 3 && toks[1] == "x" {
                if let (Ok(r), Ok(c)) = (toks[0].parse::<u64>(), toks[2].parse::<u64>()) {
                    echelon_rows = echelon_rows.max(r);
                    echelon_cols = echelon_cols.max(c);
                }
            }
            continue;
        }
        let toks: Vec<&str> = trimmed.split_whitespace().collect();
        if toks.len() >= 6 && toks[4] == "x" {
            if let (Ok(d), Ok(_sel), Ok(_pairs), Ok(r), Ok(c)) = (
                toks[0].parse::<u32>(),
                toks[1].parse::<u64>(),
                toks[2].parse::<u64>(),
                toks[3].parse::<u64>(),
                toks[5].parse::<u64>(),
            ) {
                rounds += 1;
                max_deg = max_deg.max(d);
                max_rows = max_rows.max(r);
                max_cols = max_cols.max(c);
            }
        }
    }

    if rounds == 0 {
        max_deg = fallback_deg;
        max_cols = echelon_cols;
        max_rows = echelon_rows;
    }
    (rounds, max_deg, max_cols, max_rows, basis_size, elapsed_s)
}

fn run_msolve_schedules(
    msolve_bin: &str,
    sys: &DecompositionSystem,
    p: u64,
    target_kind: &str,
    d_sol: usize,
    fp: Fp,
    tmp_dir: &Path,
) -> Vec<MsolveScheduleResult> {
    fs::create_dir_all(tmp_dir).expect("create tmp_dir for msolve");

    // Build the 7 permutations / schedules from PROTOCOL.md §3.3.
    let id_perm: Vec<usize> = (0..sys.n).collect();
    let rev_perm: Vec<usize> = (0..sys.n).rev().collect();

    let mut inter_perm: Vec<usize> = (0..sys.m).collect();
    if sys.has_u {
        inter_perm.push(sys.u_idx);
    }
    let aux_base = sys.m + usize::from(sys.has_u);
    for k in 0..(sys.t - 1) {
        for i in 0..sys.m {
            inter_perm.push(aux_base + i * (sys.t - 1) + k);
        }
    }
    assert_eq!(inter_perm.len(), sys.n);

    let mut rand_perm = id_perm.clone();
    let mut rng = SplitMix64::from_tuple("msolve_perm", ROOT_SEED, p, sys.m, sys.t, 0);
    for idx in (1..sys.n).rev() {
        let j = rng.below((idx + 1) as u64) as usize;
        rand_perm.swap(idx, j);
    }

    // Top-y elimination block: put `y_{1,t-1} .. y_{m,t-1}` first, then remaining variables.
    let mut top_y_perm = Vec::with_capacity(sys.n);
    for i in 0..sys.m {
        top_y_perm.push(aux_base + i * (sys.t - 1) + (sys.t - 2));
    }
    for v_idx in 0..sys.n {
        if !top_y_perm.contains(&v_idx) {
            top_y_perm.push(v_idx);
        }
    }
    assert_eq!(top_y_perm.len(), sys.n);

    let x_block_len = sys.m + usize::from(sys.has_u);
    let schedules: [(&'static str, &[usize], Option<usize>, bool); 7] = [
        ("drl_x_first", &id_perm, None, false),
        ("drl_y_top_first", &rev_perm, None, false),
        ("drl_level_interleaved", &inter_perm, None, false),
        ("drl_random_perm", &rand_perm, None, false),
        ("elim_x_block", &id_perm, Some(x_block_len), false),
        ("elim_top_y_block", &top_y_perm, Some(sys.m), false),
        ("homog_drl", &id_perm, None, true),
    ];

    let mut results = Vec::with_capacity(schedules.len());
    for (sched_name, perm, elim_k, homog) in schedules {
        let (input_txt, names, max_gen_deg) =
            permute_and_render_msolve(sys, perm, homog, p, fp);
        let stem = format!("p{p}_m{}_t{}_{target_kind}_{sched_name}", sys.m, sys.t);
        let in_path = tmp_dir.join(format!("{stem}.ms"));
        let out_path = tmp_dir.join(format!("{stem}.out"));
        fs::write(&in_path, input_txt.as_bytes()).expect("write msolve input");

        let mut cmd = Command::new(msolve_bin);
        cmd.arg("-f")
            .arg(&in_path)
            .arg("-o")
            .arg(&out_path)
            .arg("-v")
            .arg("2")
            .arg("-t")
            .arg("1");
        if let Some(k) = elim_k {
            cmd.arg("-e").arg(k.to_string()).arg("--elim-drl").arg("0");
        } else {
            cmd.arg("-g").arg("1");
        }

        let output = cmd.output().expect("invoke msolve");
        assert!(
            output.status.success(),
            "msolve failed on {stem}: status={:?}, stderr={}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
        let mut combined_log = String::from_utf8_lossy(&output.stdout).into_owned();
        combined_log.push_str(&String::from_utf8_lossy(&output.stderr));
        let (rounds, solving_deg, max_cols, max_rows, basis_size, elapsed_s) =
            parse_msolve_log(&combined_log, max_gen_deg);

        let out_content = fs::read_to_string(&out_path).unwrap_or_default();
        let leading_staircase_dim = if !homog && elim_k.is_none() {
            let dim = parse_leading_ideal_staircase(&out_content, &names);
            assert_eq!(
                dim,
                Some(d_sol),
                "msolve -g 1 staircase dim {:?} disagreed with oracle d_sol = {d_sol} on {stem}",
                dim
            );
            dim
        } else {
            None
        };

        let _ = fs::remove_file(&in_path);
        let _ = fs::remove_file(&out_path);

        results.push(MsolveScheduleResult {
            schedule: sched_name,
            first_gb_rounds: rounds,
            first_gb_solving_deg: solving_deg,
            first_gb_max_cols: max_cols,
            first_gb_max_rows: max_rows,
            basis_size,
            elapsed_s,
            leading_staircase_dim,
        });
    }
    results
}

// ── OLS Slope Helper & Full Experiment Sweep ─────────────────────────

/// OLS slope of `log2(y_i)` against `t_i` (`2^{slope}` is the geometric per-level factor).
fn ols_log2_slope(points: &[(f64, f64)]) -> f64 {
    assert!(points.len() >= 2);
    let n = points.len() as f64;
    let mx = points.iter().map(|&(x, _)| x).sum::<f64>() / n;
    let my = points.iter().map(|&(_, y)| y.log2()).sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for &(x, y) in points {
        num += (x - mx) * (y.log2() - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

#[derive(Clone, Debug)]
struct WeightRunRecord {
    schedule: String,
    kind: &'static str,
    weights: Vec<u32>,
    outcome: WeightedMacaulayOutcome,
}

#[derive(Clone, Debug)]
struct CellRecord {
    p: u64,
    curve_b: u64,
    curve_order: u64,
    curve_mu4_on_curve: usize,
    m: usize,
    t: usize,
    v_size: usize,
    n_vars: usize,
    n_eqs: usize,
    target_kind: &'static str,
    xr: u64,
    oracle_d_sol: usize,
    planted_abscissae: Vec<u64>,
    distinct_tower_cones: usize,
    ray_scale_control_ok: bool,
    msolve_drl_lm_exact_match: bool,
    weight_runs: Vec<WeightRunRecord>,
    msolve_runs: Vec<MsolveScheduleResult>,
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 4);
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}

fn run_full_study(msolve_bin: &str, out_json: &Path) {
    let started = Instant::now();
    let specs = all_weight_specs();
    let primes = [12289u64, 40961u64];
    let tmp_dir = env::temp_dir().join(format!("l2_tropical_msolve_{}", std::process::id()));

    let mut cells: Vec<CellRecord> = Vec::new();
    let mut total_weighted_solves = 0usize;
    let mut p1_tower_staircase_checks = 0usize;
    let mut p1_tower_staircase_failures = 0usize;
    let mut p1_full_staircase_checks = 0usize;
    let mut p1_full_staircase_failures = 0usize;
    let mut ray_scale_checks = 0usize;
    let mut ray_scale_failures = 0usize;
    let mut msolve_parity_checks = 0usize;
    let mut msolve_parity_failures = 0usize;

    for &p in &primes {
        let curve = select_curve(p);
        let fp = curve.fp;
        for &(m, depths) in &[(2usize, &[2usize, 3, 4, 5, 6][..]), (3usize, &[2usize, 3, 4][..])] {
            for &t in depths {
                let v = kummer_subgroup(fp, t);
                for &target_kind in &["planted", "random"] {
                    let cell_t0 = Instant::now();
                    let target = build_target(&curve, &v, m, t, target_kind, 0);
                    let sys = build_kummer_system(m, t, curve.a, curve.b, target.xr, fp);
                    let cross_check_tower = t <= 3;

                    let expected_tower_dim = 1usize << (m * t);
                    let n_workers = thread::available_parallelism()
                        .map(|nz| nz.get().min(24))
                        .unwrap_or(8)
                        .min(specs.len());
                    let next_spec = AtomicUsize::new(0);
                    let mut slots: Vec<Option<WeightRunRecord>> = vec![None; specs.len()];

                    thread::scope(|s| {
                        let mut handles = Vec::with_capacity(n_workers);
                        for _ in 0..n_workers {
                            let next_ref = &next_spec;
                            let specs_ref = &specs;
                            let sys_ref = &sys;
                            handles.push(s.spawn(move || {
                                let mut local_done = Vec::new();
                                loop {
                                    let idx = next_ref.fetch_add(1, AtomicOrdering::Relaxed);
                                    if idx >= specs_ref.len() {
                                        break;
                                    }
                                    let spec = &specs_ref[idx];
                                    let w = spec.instantiate(sys_ref);
                                    let outcome = solve_weighted_macaulay(
                                        sys_ref,
                                        &w,
                                        target.d_sol,
                                        fp,
                                        cross_check_tower,
                                    );
                                    if ((m == 2 && t <= 3) || (m == 3 && t == 2))
                                        && spec.kind != "searched_asym"
                                    {
                                        assert!(
                                            verify_gb_spairs_zero(&outcome.full_gb_polys, &w, fp),
                                            "extracted G_w(I_full) failed S-pair check on p={p} m={m} t={t} {}",
                                            spec.name
                                        );
                                    }
                                    local_done.push((
                                        idx,
                                        WeightRunRecord {
                                            schedule: spec.name.clone(),
                                            kind: spec.kind,
                                            weights: w,
                                            outcome,
                                        },
                                    ));
                                }
                                local_done
                            }));
                        }
                        for h in handles {
                            for (idx, rec) in h.join().expect("worker panicked") {
                                slots[idx] = Some(rec);
                            }
                        }
                    });

                    let mut cones = BTreeSet::new();
                    let mut weight_runs = Vec::with_capacity(specs.len());
                    for slot in slots {
                        let rec = slot.expect("every spec completed");
                        total_weighted_solves += 1;
                        p1_tower_staircase_checks += 1;
                        if rec.outcome.tower_staircase_dim != expected_tower_dim {
                            p1_tower_staircase_failures += 1;
                        }
                        p1_full_staircase_checks += 1;
                        if rec.outcome.full_staircase_dim != target.d_sol {
                            p1_full_staircase_failures += 1;
                        }
                        cones.insert(rec.outcome.tower_cone_signature.clone());
                        weight_runs.push(rec);
                    }

                    // Ray-scaling invariance control `scale(3, pole)` on all `t <= 4` cells.
                    let ray_scale_control_ok = if t <= 4 {
                        ray_scale_checks += 1;
                        let pole_rec = &weight_runs[1];
                        assert_eq!(pole_rec.schedule, "pole");
                        let w3: Vec<u32> = pole_rec.weights.iter().map(|&wi| 3 * wi).collect();
                        let out3 = solve_weighted_macaulay(&sys, &w3, target.d_sol, fp, false);
                        let ok = out3.macaulay_cols == pole_rec.outcome.macaulay_cols
                            && out3.macaulay_rows == pole_rec.outcome.macaulay_rows
                            && out3.macaulay_rank == pole_rec.outcome.macaulay_rank
                            && out3.w_solve == 3 * pole_rec.outcome.w_solve
                            && out3.d_fall == pole_rec.outcome.d_fall.map(|d| 3 * d)
                            && out3.full_leading_monomials == pole_rec.outcome.full_leading_monomials;
                        if !ok {
                            ray_scale_failures += 1;
                        }
                        ok
                    } else {
                        true
                    };

                    // Run msolve 0.11.0 across all 7 schedules.
                    let msolve_runs = run_msolve_schedules(
                        msolve_bin,
                        &sys,
                        p,
                        target_kind,
                        target.d_sol,
                        fp,
                        &tmp_dir,
                    );
                    for mr in &msolve_runs {
                        if let Some(ms_dim) = mr.leading_staircase_dim {
                            msolve_parity_checks += 1;
                            if ms_dim != target.d_sol {
                                msolve_parity_failures += 1;
                            }
                        }
                    }

                    // Check that uniform (`degrevlex`) pure-Rust leading monomials match msolve `-g 1` (`drl_x_first`) staircase.
                    let unif_dim = weight_runs[0].outcome.full_staircase_dim;
                    let msolve_drl_lm_exact_match =
                        msolve_runs[0].leading_staircase_dim == Some(unif_dim);
                    eprintln!(
                        "[cell {:02}/32] p={p} m={m} t={t} {target_kind:<7} d_sol={} unif_cols={} pole_cols={} rev_cols={} msolve_drl_cols={} ({:.2}s)",
                        cells.len() + 1,
                        target.d_sol,
                        weight_runs[0].outcome.macaulay_cols,
                        weight_runs[1].outcome.macaulay_cols,
                        weight_runs[2].outcome.macaulay_cols,
                        msolve_runs[0].first_gb_max_cols,
                        cell_t0.elapsed().as_secs_f64()
                    );

                    cells.push(CellRecord {
                        p,
                        curve_b: curve.b,
                        curve_order: curve.order,
                        curve_mu4_on_curve: curve.mu4_on_curve,
                        m,
                        t,
                        v_size: 1usize << t,
                        n_vars: sys.n,
                        n_eqs: sys.tower_eqs.len() + sys.semaev_eqs.len(),
                        target_kind,
                        xr: target.xr,
                        oracle_d_sol: target.d_sol,
                        planted_abscissae: target.planted_abscissae,
                        distinct_tower_cones: cones.len(),
                        ray_scale_control_ok,
                        msolve_drl_lm_exact_match,
                        weight_runs,
                        msolve_runs,
                    });
                }
            }
        }
    }
    let _ = fs::remove_dir_all(&tmp_dir);

    // Evaluate P1, P2, and Falsifier across all 35 schedules.
    let p1_confirmed = p1_tower_staircase_failures == 0
        && p1_full_staircase_failures == 0
        && msolve_parity_failures == 0
        && ray_scale_failures == 0;

    #[derive(Clone, Debug)]
    struct ScheduleScalingSummary {
        schedule: String,
        kind: &'static str,
        m2_min_step_ratio: f64,
        m2_max_step_ratio: f64,
        m2_log2_slope_t3_6: f64,
        m2_geom_factor_t3_6: f64,
        m2_min_vs_uniform_ratio_t3_6: f64,
        m2_max_vs_uniform_ratio_t3_6: f64,
        m3_min_step_ratio: f64,
        m3_max_step_ratio: f64,
        m3_log2_slope_t2_4: f64,
        m3_geom_factor_t2_4: f64,
        m3_min_vs_uniform_ratio_t2_4: f64,
        falsifier_fires: bool,
    }

    // Lookup helper: `(p, m, t, target_kind, sched_idx) -> macaulay_cols`.
    let lookup_cols = |p: u64, m: usize, t: usize, tk: &str, s_idx: usize| -> f64 {
        let cell = cells
            .iter()
            .find(|c| c.p == p && c.m == m && c.t == t && c.target_kind == tk)
            .expect("missing cell");
        cell.weight_runs[s_idx].outcome.macaulay_cols as f64
    };

    let mut unif_m2_slopes = Vec::new();
    for &p in &primes {
        for &tk in &["planted", "random"] {
            let pts: Vec<(f64, f64)> = [3usize, 4, 5, 6]
                .iter()
                .map(|&t| (t as f64, lookup_cols(p, 2, t, tk, 0)))
                .collect();
            unif_m2_slopes.push(ols_log2_slope(&pts));
        }
    }
    let unif_mean_m2_slope =
        unif_m2_slopes.iter().sum::<f64>() / (unif_m2_slopes.len() as f64);

    let mut sched_summaries = Vec::with_capacity(specs.len());
    let mut global_m2_min_step_ratio = f64::INFINITY;
    let mut global_m3_min_step_ratio = f64::INFINITY;
    let mut global_min_vs_uniform_t3_6 = f64::INFINITY;
    let mut any_falsifier_fired = false;

    for (s_idx, spec) in specs.iter().enumerate() {
        let mut m2_ratios = Vec::new();
        let mut m2_slopes = Vec::new();
        let mut m2_vs_unif = Vec::new();
        let mut cuts_2x_all_t3_6 = true;

        for &p in &primes {
            for &tk in &["planted", "random"] {
                for t in [2usize, 3, 4, 5] {
                    let r = lookup_cols(p, 2, t + 1, tk, s_idx)
                        / lookup_cols(p, 2, t, tk, s_idx);
                    m2_ratios.push(r);
                }
                let pts: Vec<(f64, f64)> = [3usize, 4, 5, 6]
                    .iter()
                    .map(|&t| (t as f64, lookup_cols(p, 2, t, tk, s_idx)))
                    .collect();
                m2_slopes.push(ols_log2_slope(&pts));
                for t in [3usize, 4, 5, 6] {
                    let ratio_vs_u =
                        lookup_cols(p, 2, t, tk, s_idx) / lookup_cols(p, 2, t, tk, 0);
                    m2_vs_unif.push(ratio_vs_u);
                    if ratio_vs_u > 0.5 {
                        cuts_2x_all_t3_6 = false;
                    }
                }
            }
        }

        let mut m3_ratios = Vec::new();
        let mut m3_slopes = Vec::new();
        let mut m3_vs_unif = Vec::new();
        for &p in &primes {
            for &tk in &["planted", "random"] {
                for t in [2usize, 3] {
                    let r = lookup_cols(p, 3, t + 1, tk, s_idx)
                        / lookup_cols(p, 3, t, tk, s_idx);
                    m3_ratios.push(r);
                }
                let pts: Vec<(f64, f64)> = [2usize, 3, 4]
                    .iter()
                    .map(|&t| (t as f64, lookup_cols(p, 3, t, tk, s_idx)))
                    .collect();
                m3_slopes.push(ols_log2_slope(&pts));
                for t in [2usize, 3, 4] {
                    m3_vs_unif.push(
                        lookup_cols(p, 3, t, tk, s_idx) / lookup_cols(p, 3, t, tk, 0),
                    );
                }
            }
        }

        let m2_min_step = m2_ratios.iter().copied().fold(f64::INFINITY, f64::min);
        let m2_max_step = m2_ratios.iter().copied().fold(0.0, f64::max);
        let m2_slope = m2_slopes.iter().sum::<f64>() / (m2_slopes.len() as f64);
        let m2_min_vs_u = m2_vs_unif.iter().copied().fold(f64::INFINITY, f64::min);
        let m2_max_vs_u = m2_vs_unif.iter().copied().fold(0.0, f64::max);

        let m3_min_step = m3_ratios.iter().copied().fold(f64::INFINITY, f64::min);
        let m3_max_step = m3_ratios.iter().copied().fold(0.0, f64::max);
        let m3_slope = m3_slopes.iter().sum::<f64>() / (m3_slopes.len() as f64);
        let m3_min_vs_u = m3_vs_unif.iter().copied().fold(f64::INFINITY, f64::min);

        global_m2_min_step_ratio = global_m2_min_step_ratio.min(m2_min_step);
        global_m3_min_step_ratio = global_m3_min_step_ratio.min(m3_min_step);
        global_min_vs_uniform_t3_6 = global_min_vs_uniform_t3_6.min(m2_min_vs_u);

        let falsifier_fires =
            cuts_2x_all_t3_6 && (m2_slope + 1e-9 < unif_mean_m2_slope) && p1_confirmed;
        if falsifier_fires {
            any_falsifier_fired = true;
        }

        sched_summaries.push(ScheduleScalingSummary {
            schedule: spec.name.clone(),
            kind: spec.kind,
            m2_min_step_ratio: m2_min_step,
            m2_max_step_ratio: m2_max_step,
            m2_log2_slope_t3_6: m2_slope,
            m2_geom_factor_t3_6: 2.0f64.powf(m2_slope),
            m2_min_vs_uniform_ratio_t3_6: m2_min_vs_u,
            m2_max_vs_uniform_ratio_t3_6: m2_max_vs_u,
            m3_min_step_ratio: m3_min_step,
            m3_max_step_ratio: m3_max_step,
            m3_log2_slope_t2_4: m3_slope,
            m3_geom_factor_t2_4: 2.0f64.powf(m3_slope),
            m3_min_vs_uniform_ratio_t2_4: m3_min_vs_u,
            falsifier_fires,
        });
    }

    let p2_m2_holds = global_m2_min_step_ratio >= 3.5;
    let p2_m3_holds = global_m3_min_step_ratio >= 12.0;
    let p2_confirmed = p2_m2_holds && p2_m3_holds;
    let wall_s = started.elapsed().as_secs_f64();

    // Emit structured JSON receipt `results-summary.json`.
    let mut j = String::with_capacity(256 * 1024);
    j.push_str("{\n");
    let _ = writeln!(j, "  \"study_id\": \"{STUDY_ID}\",");
    let _ = writeln!(j, "  \"root_seed\": {ROOT_SEED},");
    let _ = writeln!(j, "  \"wall_seconds\": {wall_s:.6},");
    let _ = writeln!(j, "  \"total_cells\": {},", cells.len());
    let _ = writeln!(j, "  \"total_weighted_solves\": {total_weighted_solves},");
    let _ = writeln!(j, "  \"total_msolve_runs\": {},", cells.len() * 7);
    let _ = writeln!(j, "  \"p1_confirmed\": {p1_confirmed},");
    let _ = writeln!(j, "  \"p1_tower_staircase_checks\": {p1_tower_staircase_checks},");
    let _ = writeln!(j, "  \"p1_tower_staircase_failures\": {p1_tower_staircase_failures},");
    let _ = writeln!(j, "  \"p1_full_staircase_checks\": {p1_full_staircase_checks},");
    let _ = writeln!(j, "  \"p1_full_staircase_failures\": {p1_full_staircase_failures},");
    let _ = writeln!(j, "  \"ray_scale_checks\": {ray_scale_checks},");
    let _ = writeln!(j, "  \"ray_scale_failures\": {ray_scale_failures},");
    let _ = writeln!(j, "  \"msolve_parity_checks\": {msolve_parity_checks},");
    let _ = writeln!(j, "  \"msolve_parity_failures\": {msolve_parity_failures},");
    let _ = writeln!(j, "  \"p2_m2_ge_3_5x_holds\": {p2_m2_holds},");
    let _ = writeln!(j, "  \"p2_m3_ge_12x_holds\": {p2_m3_holds},");
    let _ = writeln!(j, "  \"p2_confirmed\": {p2_confirmed},");
    let _ = writeln!(j, "  \"global_m2_min_step_ratio\": {global_m2_min_step_ratio:.6},");
    let _ = writeln!(j, "  \"global_m3_min_step_ratio\": {global_m3_min_step_ratio:.6},");
    let _ = writeln!(j, "  \"global_min_vs_uniform_ratio_m2_t3_6\": {global_min_vs_uniform_t3_6:.6},");
    let _ = writeln!(j, "  \"uniform_mean_m2_log2_slope_t3_6\": {unif_mean_m2_slope:.6},");
    let _ = writeln!(j, "  \"falsifier_fired\": {any_falsifier_fired},");

    j.push_str("  \"schedule_summaries\": [\n");
    for (idx, ss) in sched_summaries.iter().enumerate() {
        j.push_str("    {\n");
        let _ = writeln!(j, "      \"schedule\": \"{}\",", ss.schedule);
        let _ = writeln!(j, "      \"kind\": \"{}\",", ss.kind);
        let _ = writeln!(j, "      \"m2_min_step_ratio\": {:.6},", ss.m2_min_step_ratio);
        let _ = writeln!(j, "      \"m2_max_step_ratio\": {:.6},", ss.m2_max_step_ratio);
        let _ = writeln!(j, "      \"m2_log2_slope_t3_6\": {:.6},", ss.m2_log2_slope_t3_6);
        let _ = writeln!(j, "      \"m2_geom_factor_t3_6\": {:.6},", ss.m2_geom_factor_t3_6);
        let _ = writeln!(
            j,
            "      \"m2_min_vs_uniform_ratio_t3_6\": {:.6},",
            ss.m2_min_vs_uniform_ratio_t3_6
        );
        let _ = writeln!(
            j,
            "      \"m2_max_vs_uniform_ratio_t3_6\": {:.6},",
            ss.m2_max_vs_uniform_ratio_t3_6
        );
        let _ = writeln!(j, "      \"m3_min_step_ratio\": {:.6},", ss.m3_min_step_ratio);
        let _ = writeln!(j, "      \"m3_max_step_ratio\": {:.6},", ss.m3_max_step_ratio);
        let _ = writeln!(j, "      \"m3_log2_slope_t2_4\": {:.6},", ss.m3_log2_slope_t2_4);
        let _ = writeln!(j, "      \"m3_geom_factor_t2_4\": {:.6},", ss.m3_geom_factor_t2_4);
        let _ = writeln!(
            j,
            "      \"m3_min_vs_uniform_ratio_t2_4\": {:.6},",
            ss.m3_min_vs_uniform_ratio_t2_4
        );
        let _ = writeln!(j, "      \"falsifier_fires\": {}", ss.falsifier_fires);
        if idx + 1 < sched_summaries.len() {
            j.push_str("    },\n");
        } else {
            j.push_str("    }\n");
        }
    }
    j.push_str("  ],\n");

    j.push_str("  \"cells\": [\n");
    for (c_idx, cell) in cells.iter().enumerate() {
        j.push_str("    {\n");
        let _ = writeln!(j, "      \"p\": {},", cell.p);
        let _ = writeln!(j, "      \"curve_a\": 3,");
        let _ = writeln!(j, "      \"curve_b\": {},", cell.curve_b);
        let _ = writeln!(j, "      \"curve_order\": {},", cell.curve_order);
        let _ = writeln!(j, "      \"curve_mu4_on_curve\": {},", cell.curve_mu4_on_curve);
        let _ = writeln!(j, "      \"m\": {},", cell.m);
        let _ = writeln!(j, "      \"t\": {},", cell.t);
        let _ = writeln!(j, "      \"v_size\": {},", cell.v_size);
        let _ = writeln!(j, "      \"n_vars\": {},", cell.n_vars);
        let _ = writeln!(j, "      \"n_eqs\": {},", cell.n_eqs);
        let _ = writeln!(j, "      \"target_kind\": \"{}\",", cell.target_kind);
        let _ = writeln!(j, "      \"x_R\": {},", cell.xr);
        let _ = writeln!(j, "      \"oracle_d_sol\": {},", cell.oracle_d_sol);
        let planted_str: Vec<String> = cell
            .planted_abscissae
            .iter()
            .map(u64::to_string)
            .collect();
        let _ = writeln!(
            j,
            "      \"planted_abscissae\": [{}],",
            planted_str.join(", ")
        );
        let _ = writeln!(
            j,
            "      \"distinct_tower_cones_across_35_weights\": {},",
            cell.distinct_tower_cones
        );
        let _ = writeln!(
            j,
            "      \"ray_scale_control_ok\": {},",
            cell.ray_scale_control_ok
        );
        let _ = writeln!(
            j,
            "      \"msolve_drl_lm_exact_match\": {},",
            cell.msolve_drl_lm_exact_match
        );

        // Include full metrics for named arms + compact summary for all 35 weights.
        let best_search = cell.weight_runs[3..]
            .iter()
            .min_by_key(|wr| wr.outcome.macaulay_cols)
            .expect("searched runs");
        let worst_search = cell.weight_runs[3..]
            .iter()
            .max_by_key(|wr| wr.outcome.macaulay_cols)
            .expect("searched runs");
        let _ = writeln!(
            j,
            "      \"best_searched_schedule\": \"{}\",",
            best_search.schedule
        );
        let _ = writeln!(
            j,
            "      \"best_searched_macaulay_cols\": {},",
            best_search.outcome.macaulay_cols
        );
        let _ = writeln!(
            j,
            "      \"worst_searched_macaulay_cols\": {},",
            worst_search.outcome.macaulay_cols
        );

        j.push_str("      \"weight_runs\": [\n");
        for (w_idx, wr) in cell.weight_runs.iter().enumerate() {
            let wstr: Vec<String> = wr.weights.iter().map(u32::to_string).collect();
            let df_str = wr
                .outcome
                .d_fall
                .map_or_else(|| "null".to_string(), |v| v.to_string());
            j.push_str("        {");
            let _ = write!(
                j,
                "\"schedule\": \"{}\", \"kind\": \"{}\", \"weights\": [{}], \"tower_staircase_dim\": {}, \"tower_gb_size\": {}, \"tower_in_w_monomial\": {}, \"tower_in_w_wall\": {}, \"w_solve\": {}, \"d_fall\": {}, \"macaulay_cols\": {}, \"macaulay_rows\": {}, \"macaulay_rank\": {}, \"full_staircase_dim\": {}, \"full_gb_size\": {}, \"full_in_w_monomial\": {}, \"full_in_w_wall\": {}",
                wr.schedule,
                wr.kind,
                wstr.join(","),
                wr.outcome.tower_staircase_dim,
                wr.outcome.tower_gb_size,
                wr.outcome.tower_in_w_monomial,
                wr.outcome.tower_in_w_wall,
                wr.outcome.w_solve,
                df_str,
                wr.outcome.macaulay_cols,
                wr.outcome.macaulay_rows,
                wr.outcome.macaulay_rank,
                wr.outcome.full_staircase_dim,
                wr.outcome.full_gb_size,
                wr.outcome.full_in_w_monomial,
                wr.outcome.full_in_w_wall,
            );
            // Emit explicit `in_w(G_w)` generators on small `t <= 3` named arms for inspection.
            if cell.t <= 3 && w_idx < 3 {
                let tow_in: Vec<String> = wr
                    .outcome
                    .tower_initial_forms
                    .iter()
                    .map(|s| format!("\"{}\"", json_escape(s)))
                    .collect();
                let full_in: Vec<String> = wr
                    .outcome
                    .full_initial_forms
                    .iter()
                    .map(|s| format!("\"{}\"", json_escape(s)))
                    .collect();
                let _ = write!(
                    j,
                    ", \"tower_in_w\": [{}], \"full_in_w\": [{}]",
                    tow_in.join(","),
                    full_in.join(",")
                );
            }
            if w_idx + 1 < cell.weight_runs.len() {
                j.push_str("},\n");
            } else {
                j.push_str("}\n");
            }
        }
        j.push_str("      ],\n");

        j.push_str("      \"msolve_runs\": [\n");
        for (m_idx, mr) in cell.msolve_runs.iter().enumerate() {
            let ldim = mr
                .leading_staircase_dim
                .map_or_else(|| "null".to_string(), |v| v.to_string());
            j.push_str("        {");
            let _ = write!(
                j,
                "\"schedule\": \"{}\", \"first_gb_rounds\": {}, \"first_gb_solving_deg\": {}, \"first_gb_max_cols\": {}, \"first_gb_max_rows\": {}, \"basis_size\": {}, \"elapsed_s\": {:.4}, \"leading_staircase_dim\": {}",
                mr.schedule,
                mr.first_gb_rounds,
                mr.first_gb_solving_deg,
                mr.first_gb_max_cols,
                mr.first_gb_max_rows,
                mr.basis_size,
                mr.elapsed_s,
                ldim,
            );
            if m_idx + 1 < cell.msolve_runs.len() {
                j.push_str("},\n");
            } else {
                j.push_str("}\n");
            }
        }
        j.push_str("      ]\n");

        if c_idx + 1 < cells.len() {
            j.push_str("    },\n");
        } else {
            j.push_str("    }\n");
        }
    }
    j.push_str("  ]\n}\n");

    if let Some(parent) = out_json.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    let mut fh = fs::File::create(out_json).expect("create results-summary.json");
    fh.write_all(j.as_bytes()).expect("write results-summary.json");

    println!(
        "L2-STAIRCASE-SLOPE complete in {wall_s:.3}s: cells={}, weighted_solves={total_weighted_solves}, P1={p1_confirmed}, P2_m2={p2_m2_holds} (min={global_m2_min_step_ratio:.4}x), P2_m3={p2_m3_holds} (min={global_m3_min_step_ratio:.4}x), min_vs_unif_m2_t3_6={global_min_vs_uniform_t3_6:.4}x, falsifier={any_falsifier_fired}",
        cells.len()
    );
}

// ── Otto Paired Multi-Seed Mode (`--otto --arm <arm> --seed <seed>`) ─

fn run_otto_arm(arm: &str, seed: u64) {
    let specs = all_weight_specs();
    let primes = [12289u64, 40961u64];
    let eff_seed = if arm == "uniform_aa" {
        seed + 1000
    } else {
        seed
    };

    let mut macaulay_cols_m2_t3_6_sum: u64 = 0;
    let mut macaulay_cols_m3_t2_3_sum: u64 = 0;
    let mut macaulay_rank_sum: u64 = 0;
    let mut w_solve_sum: u64 = 0;
    let mut tower_staircase_sum: u64 = 0;
    let mut staircase_mismatches: u64 = 0;

    for &p in &primes {
        let curve = select_curve(p);
        let fp = curve.fp;
        // m = 2 across t in {3, 4, 5, 6} (planted + random paired on eff_seed).
        for t in [3usize, 4, 5, 6] {
            let v = kummer_subgroup(fp, t);
            for tk in ["planted", "random"] {
                let target = build_target(&curve, &v, 2, t, tk, eff_seed);
                let sys = build_kummer_system(2, t, curve.a, curve.b, target.xr, fp);
                let out = eval_otto_single(&sys, &specs, arm, target.d_sol, fp);
                if out.tower_staircase_dim != (1usize << (2 * t))
                    || out.full_staircase_dim != target.d_sol
                {
                    staircase_mismatches += 1;
                }
                macaulay_cols_m2_t3_6_sum += out.macaulay_cols as u64;
                macaulay_rank_sum += out.macaulay_rank as u64;
                w_solve_sum += u64::from(out.w_solve);
                tower_staircase_sum += out.tower_staircase_dim as u64;
            }
        }
        // m = 3 across t in {2, 3} (planted + random paired on eff_seed).
        for t in [2usize, 3] {
            let v = kummer_subgroup(fp, t);
            for tk in ["planted", "random"] {
                let target = build_target(&curve, &v, 3, t, tk, eff_seed);
                let sys = build_kummer_system(3, t, curve.a, curve.b, target.xr, fp);
                let out = eval_otto_single(&sys, &specs, arm, target.d_sol, fp);
                if out.tower_staircase_dim != (1usize << (3 * t))
                    || out.full_staircase_dim != target.d_sol
                {
                    staircase_mismatches += 1;
                }
                macaulay_cols_m3_t2_3_sum += out.macaulay_cols as u64;
                macaulay_rank_sum += out.macaulay_rank as u64;
                w_solve_sum += u64::from(out.w_solve);
                tower_staircase_sum += out.tower_staircase_dim as u64;
            }
        }
    }

    let total_cols = macaulay_cols_m2_t3_6_sum + macaulay_cols_m3_t2_3_sum;
    println!(
        "{{\"macaulay_cols_m2_t3_6\": {macaulay_cols_m2_t3_6_sum}, \"macaulay_cols_m3_t2_3\": {macaulay_cols_m3_t2_3_sum}, \"macaulay_cols_total\": {total_cols}, \"macaulay_rank_total\": {macaulay_rank_sum}, \"w_solve_sum\": {w_solve_sum}, \"tower_staircase_sum\": {tower_staircase_sum}, \"staircase_mismatches\": {staircase_mismatches}}}"
    );
}

fn eval_otto_single(
    sys: &DecompositionSystem,
    specs: &[WeightScheduleSpec],
    arm: &str,
    d_sol: usize,
    fp: Fp,
) -> WeightedMacaulayOutcome {
    match arm {
        "uniform" | "uniform_aa" => {
            let w = specs[0].instantiate(sys);
            solve_weighted_macaulay(sys, &w, d_sol, fp, false)
        }
        "pole" => {
            let w = specs[1].instantiate(sys);
            solve_weighted_macaulay(sys, &w, d_sol, fp, false)
        }
        "reverse_tower" => {
            let w = specs[2].instantiate(sys);
            solve_weighted_macaulay(sys, &w, d_sol, fp, false)
        }
        "ray_scale_3x_uniform" => {
            let w: Vec<u32> = specs[0].instantiate(sys).into_iter().map(|v| 3 * v).collect();
            solve_weighted_macaulay(sys, &w, d_sol, fp, false)
        }
        "best_searched" => {
            let mut best: Option<WeightedMacaulayOutcome> = None;
            for spec in &specs[3..] {
                let w = spec.instantiate(sys);
                let cand = solve_weighted_macaulay(sys, &w, d_sol, fp, false);
                if best
                    .as_ref()
                    .is_none_or(|b| cand.macaulay_cols < b.macaulay_cols)
                {
                    best = Some(cand);
                }
            }
            best.expect("32 searched weight specs")
        }
        _ => panic!("unknown Otto arm: {arm}"),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.iter().any(|a| a == "--otto") {
        let mut arm = "uniform".to_string();
        let mut seed = 0u64;
        let mut i = 1usize;
        while i < args.len() {
            match args[i].as_str() {
                "--otto" => i += 1,
                "--arm" => {
                    arm = args[i + 1].clone();
                    i += 2;
                }
                "--seed" => {
                    seed = args[i + 1].parse().expect("valid u64 seed");
                    i += 2;
                }
                other => panic!("unexpected argument in --otto mode: {other}"),
            }
        }
        run_otto_arm(&arm, seed);
        return;
    }

    let mut out_path = PathBuf::from("results-summary.json");
    let mut msolve_bin = DEFAULT_MSOLVE.to_string();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                out_path = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--msolve" => {
                msolve_bin = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unexpected argument: {other}"),
        }
    }
    run_full_study(&msolve_bin, &out_path);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fp_and_frozen_curves_satisfy_protocol_gates() {
        for p in [12289u64, 40961u64] {
            let c = select_curve(p);
            assert_eq!(c.a, 3);
            assert!(c.b >= 1 && c.b < p);
            assert!(is_prime_u64(c.order));
            assert_ne!(c.order, p);
            assert!(c.mu4_on_curve >= 3);
            for t in 2..=6 {
                let v = kummer_subgroup(c.fp, t);
                assert_eq!(v.len(), 1usize << t);
            }
        }
    }

    #[test]
    fn semaev_s3_vanishes_on_collinear_curve_triples() {
        let c = select_curve(12289);
        let fp = c.fp;
        let v = kummer_subgroup(fp, 4);
        let pts: Vec<Point> = v.iter().filter_map(|&x| c.lift_x(x)).collect();
        assert!(pts.len() >= 4);
        let w_unif = [1u32; 3];
        let s3p = s3_poly(3, Ok(0), Ok(1), Ok(2), c.a, c.b, &w_unif, fp);
        for i in 0..pts.len() {
            for j in (i + 1)..pts.len() {
                let p3 = c.neg(c.add(pts[i], pts[j]));
                if let (
                    Point::Affine { x: x1, .. },
                    Point::Affine { x: x2, .. },
                    Point::Affine { x: x3, .. },
                ) = (pts[i], pts[j], p3)
                {
                    assert_eq!(s3_eval(c.a, c.b, x1, x2, x3, fp), 0);
                    // Also check abstract Poly evaluation at (x1, x2, x3).
                    let mut val = 0u64;
                    for &(e, coeff) in &s3p.terms {
                        let term = fp.mul(
                            coeff,
                            fp.mul(
                                fp.pow(x1, u64::from(e[0])),
                                fp.mul(
                                    fp.pow(x2, u64::from(e[1])),
                                    fp.pow(x3, u64::from(e[2])),
                                ),
                            ),
                        );
                        val = fp.add(val, term);
                    }
                    assert_eq!(val, 0);
                }
            }
        }
    }

    #[test]
    fn tower_staircase_is_strictly_2_pow_mt_across_all_35_weights_and_cones() {
        let c = select_curve(12289);
        let specs = all_weight_specs();
        for &(m, t) in &[(2usize, 2usize), (2, 3), (2, 4), (3, 2), (3, 3)] {
            let sys = build_kummer_system(m, t, c.a, c.b, 7, c.fp);
            let mut cones = BTreeSet::new();
            let mut saw_wall = false;
            for spec in &specs {
                let w = spec.instantiate(&sys);
                let td = compute_tower_gb_and_staircase(&sys, &w, c.fp, true);
                assert_eq!(td.std_monoms.len(), 1usize << (m * t));
                if td.n_wall_in_w > 0 {
                    saw_wall = true;
                }
                cones.insert(td.cone_signature);
            }
            assert!(saw_wall, "pole weights must hit tropical binomial walls");
            if t >= 3 {
                assert!(
                    cones.len() >= 3,
                    "35 weights at m={m}, t={t} must traverse >= 3 distinct Groebner cones, got {}",
                    cones.len()
                );
            }
        }
    }

    #[test]
    fn weighted_macaulay_matches_full_buchberger_and_crt_oracle() {
        let c = select_curve(12289);
        let specs = all_weight_specs();
        for &(m, t) in &[(2usize, 2usize), (2, 3), (3, 2)] {
            let v = kummer_subgroup(c.fp, t);
            let test_indices: &[usize] = if m == 2 {
                &[0, 1, 2, 5, 8, 19]
            } else {
                &[0, 1, 2]
            };
            for tk in ["planted", "random"] {
                let target = build_target(&c, &v, m, t, tk, 0);
                let sys = build_kummer_system(m, t, c.a, c.b, target.xr, c.fp);
                let all_eqs = sys.all_eqs();
                for &s_idx in test_indices {
                    let w = specs[s_idx].instantiate(&sys);
                    let out = solve_weighted_macaulay(&sys, &w, target.d_sol, c.fp, true);
                    let direct_gb = buchberger_reduced_gb(&all_eqs, &w, sys.n, c.fp);
                    assert_eq!(
                        out.full_gb_polys, direct_gb,
                        "weighted quotient-Macaulay extracted GB disagreed with direct Buchberger on m={m} t={t} {tk} {}",
                        specs[s_idx].name
                    );
                }
            }
        }
    }

    #[test]
    fn positive_ray_scaling_preserves_staircase_and_macaulay_dimensions() {
        let c = select_curve(40961);
        let specs = all_weight_specs();
        let v = kummer_subgroup(c.fp, 3);
        let target = build_target(&c, &v, 2, 3, "planted", 0);
        let sys = build_kummer_system(2, 3, c.a, c.b, target.xr, c.fp);
        for &s_idx in &[0usize, 1, 2, 5] {
            let w = specs[s_idx].instantiate(&sys);
            let base = solve_weighted_macaulay(&sys, &w, target.d_sol, c.fp, false);
            for scale_c in [3u32, 5u32] {
                let wc: Vec<u32> = w.iter().map(|&wi| scale_c * wi).collect();
                let scaled = solve_weighted_macaulay(&sys, &wc, target.d_sol, c.fp, false);
                assert_eq!(scaled.macaulay_cols, base.macaulay_cols);
                assert_eq!(scaled.macaulay_rows, base.macaulay_rows);
                assert_eq!(scaled.macaulay_rank, base.macaulay_rank);
                assert_eq!(scaled.w_solve, scale_c * base.w_solve);
                assert_eq!(scaled.d_fall, base.d_fall.map(|d| scale_c * d));
                assert_eq!(scaled.full_gb_polys, base.full_gb_polys);
            }
        }
    }

    #[test]
    fn msolve_driver_agrees_with_rust_staircase_and_leading_monomials() {
        if !Path::new(DEFAULT_MSOLVE).exists() {
            return;
        }
        let c = select_curve(12289);
        let v = kummer_subgroup(c.fp, 2);
        let tmp = env::temp_dir().join(format!("l2_tropical_test_{}", std::process::id()));
        for tk in ["planted", "random"] {
            let target = build_target(&c, &v, 2, 2, tk, 0);
            let sys = build_kummer_system(2, 2, c.a, c.b, target.xr, c.fp);
            let w_unif = vec![1u32; sys.n];
            let rust_out = solve_weighted_macaulay(&sys, &w_unif, target.d_sol, c.fp, true);
            let ms_runs = run_msolve_schedules(
                DEFAULT_MSOLVE,
                &sys,
                12289,
                tk,
                target.d_sol,
                c.fp,
                &tmp,
            );
            assert_eq!(ms_runs.len(), 7);
            assert_eq!(
                ms_runs[0].leading_staircase_dim,
                Some(rust_out.full_staircase_dim)
            );
            assert!(ms_runs[0].first_gb_max_cols > 0);
        }
        let _ = fs::remove_dir_all(&tmp);
    }
}
