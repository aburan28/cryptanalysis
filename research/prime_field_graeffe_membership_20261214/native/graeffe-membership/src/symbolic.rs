//! The two **symbolic** towers, over `F_p[e_0, ..., e_{m-1}]` with
//! `C = x^m + e_{m-1} x^(m-1) + ... + e_0`.
//!
//! This answers the second half of the lead's question directly, by exact expansion: after each
//! level, what is the total degree in the unknown coefficients, and how many monomials does it
//! take? Both presentations are expanded with the same sparse arithmetic and the same counters.

use std::collections::HashMap;
use std::time::Instant;

/// Exponent vector over at most 8 unknowns.
pub type Mono = [u8; 8];

/// A sparse multivariate polynomial over `F_p`.
#[derive(Clone, Debug, Default)]
pub struct MPoly {
    pub terms: HashMap<Mono, u64>,
    pub p: u64,
}

impl MPoly {
    pub fn zero(p: u64) -> Self {
        Self {
            terms: HashMap::new(),
            p,
        }
    }

    pub fn constant(p: u64, c: u64) -> Self {
        let mut t = HashMap::new();
        let c = c % p;
        if c != 0 {
            t.insert([0u8; 8], c);
        }
        Self { terms: t, p }
    }

    /// The single variable `e_i`.
    pub fn var(p: u64, i: usize) -> Self {
        let mut m = [0u8; 8];
        m[i] = 1;
        let mut t = HashMap::new();
        t.insert(m, 1u64);
        Self { terms: t, p }
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn n_terms(&self) -> usize {
        self.terms.len()
    }

    /// Total degree; the zero polynomial has degree `None`.
    pub fn total_degree(&self) -> Option<u32> {
        self.terms
            .keys()
            .map(|m| m.iter().map(|&e| e as u32).sum::<u32>())
            .max()
    }

    pub fn add_assign(&mut self, other: &MPoly) {
        for (m, c) in &other.terms {
            let e = self.terms.entry(*m).or_insert(0);
            *e = (*e + c) % self.p;
            if *e == 0 {
                self.terms.remove(m);
            }
        }
    }

    pub fn sub_assign(&mut self, other: &MPoly) {
        for (m, c) in &other.terms {
            let e = self.terms.entry(*m).or_insert(0);
            *e = (*e + self.p - c % self.p) % self.p;
            if *e == 0 {
                self.terms.remove(m);
            }
        }
    }

    pub fn neg(&self) -> MPoly {
        let mut out = MPoly::zero(self.p);
        for (m, c) in &self.terms {
            out.terms.insert(*m, (self.p - c % self.p) % self.p);
        }
        out
    }

    pub fn scale(&self, k: u64) -> MPoly {
        let mut out = MPoly::zero(self.p);
        let k = k % self.p;
        if k == 0 {
            return out;
        }
        for (m, c) in &self.terms {
            let v = (c * k) % self.p;
            if v != 0 {
                out.terms.insert(*m, v);
            }
        }
        out
    }

    /// Counted sparse multiplication; `mul_counter` accumulates coefficient multiplications.
    ///
    /// The guard is consulted **inside** the double loop (every `CHECK_INTERVAL` products), so a
    /// single product of two large coefficients cannot overshoot the level limits: when the guard
    /// fires, the partial result is returned and `guard.reason` is set; the caller discards it.
    pub fn mul(&self, other: &MPoly, mul_counter: &mut u64, guard: &mut Guard) -> MPoly {
        let mut out = MPoly::zero(self.p);
        if self.is_zero() || other.is_zero() {
            return out;
        }
        'products: for (ma, ca) in &self.terms {
            for (mb, cb) in &other.terms {
                let mut m = [0u8; 8];
                for i in 0..8 {
                    m[i] = ma[i]
                        .checked_add(mb[i])
                        .expect("monomial exponent overflowed u8");
                }
                *mul_counter += 1;
                if !guard.tick(*mul_counter) {
                    break 'products;
                }
                let v = (ca * cb) % self.p;
                if v == 0 {
                    continue;
                }
                let e = out.terms.entry(m).or_insert(0);
                *e = (*e + v) % self.p;
                if *e == 0 {
                    out.terms.remove(&m);
                }
            }
        }
        out
    }
}

/// One level of a symbolic tower.
#[derive(Clone, Debug)]
pub struct Level {
    pub k: u32,
    /// Max total degree over the `x`-coefficients; `None` only if every coefficient is zero.
    pub total_degree: Option<u32>,
    /// Summed monomial count over the `x`-coefficients.
    pub monomials: usize,
    pub coeff_muls: u64,
    pub elapsed_ms: u128,
}

/// The outcome of expanding one tower.
#[derive(Clone, Debug)]
pub struct TowerGrowth {
    pub presentation: &'static str,
    pub m: usize,
    pub levels: Vec<Level>,
    /// `Some(reason)` when the sequence was stopped by a resource limit; the level reached is
    /// the last entry of `levels`.
    pub censored: Option<String>,
    /// The level `k` at which the expansion was stopped (that level is **not** in `levels`).
    pub censored_at_level: Option<u32>,
}

fn stats(coeffs: &[MPoly]) -> (Option<u32>, usize) {
    let deg = coeffs.iter().filter_map(|c| c.total_degree()).max();
    let mons = coeffs.iter().map(|c| c.n_terms()).sum();
    (deg, mons)
}

/// The symbolic monic `C = x^m + e_{m-1} x^(m-1) + ... + e_0` as `x`-coefficients.
fn symbolic_c(p: u64, m: usize) -> Vec<MPoly> {
    let mut c: Vec<MPoly> = (0..m).map(|i| MPoly::var(p, i)).collect();
    c.push(MPoly::constant(p, 1));
    c
}

/// Limits frozen in `PROTOCOL.md`: 120 s per level, and a monomial budget standing in for the
/// 4 GiB RSS cap (recorded as such; it is not a separate gate on the science).
pub const LEVEL_TIME_LIMIT_MS: u128 = 120_000;
pub const MONOMIAL_BUDGET: usize = 20_000_000;
/// The resident-set cap that stops a level from inside. `PROTOCOL.md` section 4 names 4 GiB; the
/// guard fires at 3 GiB so that the process stays strictly under the shared-host 4 GiB rule even
/// accounting for the allocator's lag. The value actually applied is recorded in the output.
pub const RSS_LIMIT_BYTES: u64 = 3 * 1024 * 1024 * 1024;
/// x86_64 page size; `resident` in `/proc/self/statm` is counted in pages.
pub const PAGE_SIZE: u64 = 4096;
/// The guard is consulted after this many coefficient multiplications.
pub const CHECK_INTERVAL: u64 = 1 << 20;

/// Resident set size of this process in bytes, from `/proc/self/statm` (`None` if unreadable).
pub fn resident_bytes() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/statm").ok()?;
    let mut it = s.split_whitespace();
    it.next()?;
    let pages: u64 = it.next()?.parse().ok()?;
    Some(pages * PAGE_SIZE)
}

/// Mid-level resource guard. A level is censored **at** 120 s wall or at the RSS cap, whichever
/// comes first (`PROTOCOL.md` section 4): the expansion loops call `tick` with their running
/// coefficient-multiplication count and stop as soon as it returns `false`.
#[derive(Debug)]
pub struct Guard {
    t0: Instant,
    limited: bool,
    next_check: u64,
    pub reason: Option<String>,
}

impl Default for Guard {
    fn default() -> Self {
        Self::new()
    }
}

impl Guard {
    /// A guarded level started now.
    pub fn new() -> Self {
        Self {
            t0: Instant::now(),
            limited: true,
            next_check: CHECK_INTERVAL,
            reason: None,
        }
    }

    /// No limits (used by the small msolve-stage expansions).
    pub fn unlimited() -> Self {
        let mut g = Self::new();
        g.limited = false;
        g
    }

    /// `false` once the level must be abandoned; the reason is in `reason`.
    pub fn tick(&mut self, muls: u64) -> bool {
        if self.reason.is_some() {
            return false;
        }
        if !self.limited {
            return true;
        }
        if muls >= self.next_check {
            self.next_check = muls.saturating_add(CHECK_INTERVAL);
            let ms = self.t0.elapsed().as_millis();
            if ms > LEVEL_TIME_LIMIT_MS {
                self.reason = Some(format!(
                    "level time limit: {ms} ms > {LEVEL_TIME_LIMIT_MS} ms, abandoned inside the level"
                ));
                return false;
            }
            if let Some(rss) = resident_bytes() {
                if rss > RSS_LIMIT_BYTES {
                    self.reason = Some(format!(
                        "rss limit: {rss} bytes > {RSS_LIMIT_BYTES} bytes, abandoned inside the level"
                    ));
                    return false;
                }
            }
        }
        true
    }
}

/// Expand the Graeffe tower symbolically: `G(C)(x^2) = (-1)^m C(x) C(-x)`, repeated.
pub fn graeffe_growth(p: u64, m: usize, max_level: u32, dickson: bool) -> TowerGrowth {
    let mut coeffs = symbolic_c(p, m);
    let mut levels = Vec::new();
    let mut censored = None;
    let mut censored_at = None;
    let (d0, n0) = stats(&coeffs);
    levels.push(Level {
        k: 0,
        total_degree: d0,
        monomials: n0,
        coeff_muls: 0,
        elapsed_ms: 0,
    });

    for k in 1..=max_level {
        let t0 = Instant::now();
        let mut muls = 0u64;
        let mut guard = Guard::new();
        // C(-x)
        let cneg: Vec<MPoly> = coeffs
            .iter()
            .enumerate()
            .map(|(i, c)| if i % 2 == 1 { c.neg() } else { c.clone() })
            .collect();
        // product
        let mut prod: Vec<MPoly> = vec![MPoly::zero(p); 2 * m + 1];
        for (i, a) in coeffs.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in cneg.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let t = a.mul(b, &mut muls, &mut guard);
                prod[i + j].add_assign(&t);
                if !guard.tick(muls) {
                    break;
                }
            }
            if guard.reason.is_some() {
                break;
            }
        }
        if let Some(r) = guard.reason.take() {
            censored = Some(r);
            censored_at = Some(k);
            break;
        }
        let mut next: Vec<MPoly> = Vec::with_capacity(m + 1);
        for j in 0..=m {
            let v = &prod[2 * j];
            next.push(if m % 2 == 1 { v.neg() } else { v.clone() });
        }
        if dickson {
            next = symbolic_taylor_shift_2(&next, p, &mut muls, &mut guard);
            if let Some(r) = guard.reason.take() {
                censored = Some(r);
                censored_at = Some(k);
                break;
            }
        }
        coeffs = next;
        let (d, n) = stats(&coeffs);
        let ms = t0.elapsed().as_millis();
        levels.push(Level {
            k,
            total_degree: d,
            monomials: n,
            coeff_muls: muls,
            elapsed_ms: ms,
        });
        if ms > LEVEL_TIME_LIMIT_MS {
            censored = Some(format!("level time limit: {ms} ms > {LEVEL_TIME_LIMIT_MS} ms"));
            censored_at = Some(k + 1);
            break;
        }
        if n > MONOMIAL_BUDGET {
            censored = Some(format!(
                "monomial budget (RSS proxy for the 4 GiB cap): {n} > {MONOMIAL_BUDGET}"
            ));
            censored_at = Some(k + 1);
            break;
        }
    }
    TowerGrowth {
        presentation: if dickson {
            "graeffe_dickson"
        } else {
            "graeffe_kummer"
        },
        m,
        levels,
        censored,
        censored_at_level: censored_at,
    }
}

/// Symbolic Taylor shift by `+2` (the Dickson step), by repeated synthetic division. Returns an
/// empty vector when the guard fires; the caller then reads `guard.reason`.
fn symbolic_taylor_shift_2(g: &[MPoly], p: u64, muls: &mut u64, guard: &mut Guard) -> Vec<MPoly> {
    let n = g.len();
    let two = MPoly::constant(p, 2);
    let mut out = vec![MPoly::zero(p); n];
    let mut cur = g.to_vec();
    for item in out.iter_mut().take(n) {
        let d = cur.len() - 1;
        if d == 0 {
            *item = cur[0].clone();
            break;
        }
        let mut q = vec![MPoly::zero(p); d];
        q[d - 1] = cur[d].clone();
        for j in (0..d - 1).rev() {
            let t = two.mul(&q[j + 1], muls, guard);
            let mut s = cur[j + 1].clone();
            s.add_assign(&t);
            q[j] = s;
            if !guard.tick(*muls) {
                return Vec::new();
            }
        }
        let t = two.mul(&q[0], muls, guard);
        let mut s = cur[0].clone();
        s.add_assign(&t);
        *item = s;
        cur = q;
        if !guard.tick(*muls) {
            return Vec::new();
        }
    }
    out
}

/// Expand the quotient-ring tower symbolically: `R^(k+1) = (R^(k))^2 (-2) mod C`.
pub fn qring_growth(p: u64, m: usize, max_level: u32, dickson: bool) -> TowerGrowth {
    let c = symbolic_c(p, m);
    // R^(0) = x mod C
    let mut r: Vec<MPoly> = (0..m).map(|_| MPoly::zero(p)).collect();
    if m >= 2 {
        r[1] = MPoly::constant(p, 1);
    } else {
        // m = 1: x mod (x + e_0) = -e_0
        r[0] = MPoly::var(p, 0).neg();
    }
    let mut levels = Vec::new();
    let mut censored = None;
    let mut censored_at = None;
    let (d0, n0) = stats(&r);
    levels.push(Level {
        k: 0,
        total_degree: d0,
        monomials: n0,
        coeff_muls: 0,
        elapsed_ms: 0,
    });

    for k in 1..=max_level {
        let t0 = Instant::now();
        let mut muls = 0u64;
        let mut guard = Guard::new();
        // square
        let mut sq: Vec<MPoly> = vec![MPoly::zero(p); 2 * m - 1];
        for (i, a) in r.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in r.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let t = a.mul(b, &mut muls, &mut guard);
                sq[i + j].add_assign(&t);
                if !guard.tick(muls) {
                    break;
                }
            }
            if guard.reason.is_some() {
                break;
            }
        }
        if guard.reason.is_none() {
            // reduce mod the monic symbolic C
            for i in (m..sq.len()).rev() {
                let coeff = std::mem::replace(&mut sq[i], MPoly::zero(p));
                if coeff.is_zero() {
                    continue;
                }
                for (j, cj) in c.iter().enumerate().take(m) {
                    let t = coeff.mul(cj, &mut muls, &mut guard);
                    let idx = i - m + j;
                    let mut cur = std::mem::replace(&mut sq[idx], MPoly::zero(p));
                    cur.sub_assign(&t);
                    sq[idx] = cur;
                    if !guard.tick(muls) {
                        break;
                    }
                }
                if guard.reason.is_some() {
                    break;
                }
            }
        }
        if let Some(rr) = guard.reason.take() {
            censored = Some(rr);
            censored_at = Some(k);
            break;
        }
        sq.truncate(m);
        if dickson {
            let two = MPoly::constant(p, 2);
            sq[0].sub_assign(&two);
        }
        r = sq;
        let (d, n) = stats(&r);
        let ms = t0.elapsed().as_millis();
        levels.push(Level {
            k,
            total_degree: d,
            monomials: n,
            coeff_muls: muls,
            elapsed_ms: ms,
        });
        if ms > LEVEL_TIME_LIMIT_MS {
            censored = Some(format!("level time limit: {ms} ms > {LEVEL_TIME_LIMIT_MS} ms"));
            censored_at = Some(k + 1);
            break;
        }
        if n > MONOMIAL_BUDGET {
            censored = Some(format!(
                "monomial budget (RSS proxy for the 4 GiB cap): {n} > {MONOMIAL_BUDGET}"
            ));
            censored_at = Some(k + 1);
            break;
        }
    }
    TowerGrowth {
        presentation: if dickson {
            "qring_dickson"
        } else {
            "qring_kummer"
        },
        m,
        levels,
        censored,
        censored_at_level: censored_at,
    }
}


/// The symbolic `x`-coefficients of the Graeffe tower after `t` levels (for the msolve stage).
pub fn graeffe_coeffs(p: u64, m: usize, t: u32, dickson: bool) -> (Vec<MPoly>, u64) {
    let mut coeffs = symbolic_c(p, m);
    let mut muls = 0u64;
    let mut guard = Guard::unlimited();
    for _ in 0..t {
        let cneg: Vec<MPoly> = coeffs
            .iter()
            .enumerate()
            .map(|(i, c)| if i % 2 == 1 { c.neg() } else { c.clone() })
            .collect();
        let mut prod: Vec<MPoly> = vec![MPoly::zero(p); 2 * m + 1];
        for (i, a) in coeffs.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in cneg.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let tt = a.mul(b, &mut muls, &mut guard);
                prod[i + j].add_assign(&tt);
            }
        }
        let mut next: Vec<MPoly> = Vec::with_capacity(m + 1);
        for j in 0..=m {
            let v = &prod[2 * j];
            next.push(if m % 2 == 1 { v.neg() } else { v.clone() });
        }
        coeffs = if dickson {
            let r = symbolic_taylor_shift_2(&next, p, &mut muls, &mut guard);
            debug_assert!(guard.reason.is_none());
            r
        } else {
            next
        };
    }
    (coeffs, muls)
}

/// The symbolic residue `R^(t)` of the quotient-ring tower (for the msolve stage).
pub fn qring_coeffs(p: u64, m: usize, t: u32, dickson: bool) -> (Vec<MPoly>, u64) {
    let c = symbolic_c(p, m);
    let mut r: Vec<MPoly> = (0..m).map(|_| MPoly::zero(p)).collect();
    if m >= 2 {
        r[1] = MPoly::constant(p, 1);
    } else {
        r[0] = MPoly::var(p, 0).neg();
    }
    let mut muls = 0u64;
    let mut guard = Guard::unlimited();
    for _ in 0..t {
        let mut sq: Vec<MPoly> = vec![MPoly::zero(p); 2 * m - 1];
        for (i, a) in r.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in r.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let tt = a.mul(b, &mut muls, &mut guard);
                sq[i + j].add_assign(&tt);
            }
        }
        for i in (m..sq.len()).rev() {
            let coeff = std::mem::replace(&mut sq[i], MPoly::zero(p));
            if coeff.is_zero() {
                continue;
            }
            for (j, cj) in c.iter().enumerate().take(m) {
                let tt = coeff.mul(cj, &mut muls, &mut guard);
                let idx = i - m + j;
                let mut cur = std::mem::replace(&mut sq[idx], MPoly::zero(p));
                cur.sub_assign(&tt);
                sq[idx] = cur;
            }
        }
        sq.truncate(m);
        if dickson {
            let two = MPoly::constant(p, 2);
            sq[0].sub_assign(&two);
        }
        r = sq;
    }
    (r, muls)
}

/// Render one `MPoly` in msolve's input syntax over the variables `e0..e{m-1}`.
pub fn render_msolve(poly: &MPoly, m: usize) -> String {
    if poly.is_zero() {
        return "0".to_string();
    }
    let mut keys: Vec<(&Mono, &u64)> = poly.terms.iter().collect();
    // Deterministic order: descending total degree, then lexicographic on the exponent vector.
    keys.sort_by(|a, b| {
        let da: u32 = a.0.iter().map(|&e| e as u32).sum();
        let db: u32 = b.0.iter().map(|&e| e as u32).sum();
        db.cmp(&da).then(a.0.cmp(b.0))
    });
    let mut parts = Vec::with_capacity(keys.len());
    for (mono, coef) in keys {
        let mut term = format!("{coef}");
        for (i, &e) in mono.iter().enumerate().take(m) {
            if e == 1 {
                term.push_str(&format!("*e{i}"));
            } else if e > 1 {
                term.push_str(&format!("*e{i}^{e}"));
            }
        }
        parts.push(term);
    }
    parts.join("+")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Fp;
    use crate::poly;

    const P: u64 = 12289;

    #[test]
    fn mpoly_arithmetic_is_consistent() {
        let mut muls = 0;
        let mut guard = Guard::unlimited();
        let a = MPoly::var(P, 0);
        let b = MPoly::var(P, 1);
        let mut s = a.clone();
        s.add_assign(&b);
        assert_eq!(s.n_terms(), 2);
        assert_eq!(s.total_degree(), Some(1));
        let prod = s.mul(&s, &mut muls, &mut guard);
        // (e0 + e1)^2 = e0^2 + 2 e0 e1 + e1^2
        assert_eq!(prod.n_terms(), 3);
        assert_eq!(prod.total_degree(), Some(2));
        let mut z = prod.clone();
        z.sub_assign(&prod);
        assert!(z.is_zero());
    }

    #[test]
    fn symbolic_graeffe_matches_the_numeric_step_under_substitution() {
        // Substituting values for e_i into the symbolic level-1 coefficients must reproduce the
        // numeric Graeffe step on the same polynomial.
        let mut f = Fp::new(P);
        for m in 2..=4usize {
            let g = graeffe_growth(P, m, 1, false);
            assert_eq!(g.levels.len(), 2);
            // Rebuild the symbolic coefficients at level 1 by re-running one step.
            let mut coeffs = symbolic_c(P, m);
            let mut muls = 0;
            let mut guard = Guard::unlimited();
            let cneg: Vec<MPoly> = coeffs
                .iter()
                .enumerate()
                .map(|(i, c)| if i % 2 == 1 { c.neg() } else { c.clone() })
                .collect();
            let mut prod: Vec<MPoly> = vec![MPoly::zero(P); 2 * m + 1];
            for (i, a) in coeffs.iter().enumerate() {
                for (j, b) in cneg.iter().enumerate() {
                    let t = a.mul(b, &mut muls, &mut guard);
                    prod[i + j].add_assign(&t);
                }
            }
            coeffs = (0..=m)
                .map(|j| {
                    let v = &prod[2 * j];
                    if m % 2 == 1 {
                        v.neg()
                    } else {
                        v.clone()
                    }
                })
                .collect();

            let mut rng = crate::hash::SplitMix64::from_state(5);
            for _ in 0..20 {
                let e: Vec<u64> = (0..m).map(|_| rng.below(P)).collect();
                let cnum: Vec<u64> = e.iter().copied().chain([1]).collect();
                let want = poly::graeffe_full(&mut f, &cnum).unwrap();
                for (j, sym) in coeffs.iter().enumerate() {
                    let mut acc = 0u64;
                    for (mono, coef) in &sym.terms {
                        let mut term = *coef;
                        for (i, &ex) in mono.iter().enumerate().take(m) {
                            for _ in 0..ex {
                                term = f.raw_mul(term, e[i]);
                            }
                        }
                        acc = f.raw_add(acc, term);
                    }
                    assert_eq!(acc, want[j], "m={m} j={j} e={e:?}");
                }
            }
        }
    }

    #[test]
    fn graeffe_total_degree_doubles_per_level() {
        for m in 2..=4usize {
            let g = graeffe_growth(P, m, 4, false);
            assert!(g.censored.is_none(), "unexpected censor: {:?}", g.censored);
            for lv in &g.levels {
                assert_eq!(
                    lv.total_degree,
                    Some(1u32 << lv.k),
                    "m={m} level {}: expected degree 2^k",
                    lv.k
                );
            }
        }
    }

    #[test]
    fn qring_total_degree_for_m2_is_two_to_the_k_minus_one() {
        let q = qring_growth(P, 2, 4, false);
        assert!(q.censored.is_none());
        for lv in &q.levels {
            assert_eq!(
                lv.total_degree,
                Some((1u32 << lv.k) - 1).filter(|&d| d > 0).or(Some(0)),
                "level {}",
                lv.k
            );
        }
    }

    #[test]
    fn symbolic_qring_matches_the_numeric_tower_under_substitution() {
        let mut f = Fp::new(P);
        let m = 3usize;
        let c = symbolic_c(P, m);
        let mut r: Vec<MPoly> = (0..m).map(|_| MPoly::zero(P)).collect();
        r[1] = MPoly::constant(P, 1);
        let mut muls = 0;
        let mut guard = Guard::unlimited();
        for _ in 0..3 {
            let mut sq: Vec<MPoly> = vec![MPoly::zero(P); 2 * m - 1];
            for (i, a) in r.iter().enumerate() {
                for (j, b) in r.iter().enumerate() {
                    let t = a.mul(b, &mut muls, &mut guard);
                    sq[i + j].add_assign(&t);
                }
            }
            for i in (m..sq.len()).rev() {
                let coeff = std::mem::replace(&mut sq[i], MPoly::zero(P));
                if coeff.is_zero() {
                    continue;
                }
                for (j, cj) in c.iter().enumerate().take(m) {
                    let t = coeff.mul(cj, &mut muls, &mut guard);
                    let idx = i - m + j;
                    let mut cur = std::mem::replace(&mut sq[idx], MPoly::zero(P));
                    cur.sub_assign(&t);
                    sq[idx] = cur;
                }
            }
            sq.truncate(m);
            r = sq;
        }
        let mut rng = crate::hash::SplitMix64::from_state(909);
        for _ in 0..20 {
            let e: Vec<u64> = (0..m).map(|_| rng.below(P)).collect();
            let cnum: Vec<u64> = e.iter().copied().chain([1]).collect();
            let mut rn = poly::rem_monic(&mut f, &[0, 1], &cnum);
            for _ in 0..3 {
                let s = poly::square(&mut f, &rn);
                rn = poly::rem_monic(&mut f, &s, &cnum);
            }
            for (j, sym) in r.iter().enumerate() {
                let mut acc = 0u64;
                for (mono, coef) in &sym.terms {
                    let mut term = *coef;
                    for (i, &ex) in mono.iter().enumerate().take(m) {
                        for _ in 0..ex {
                            term = f.raw_mul(term, e[i]);
                        }
                    }
                    acc = f.raw_add(acc, term);
                }
                assert_eq!(acc, rn[j], "j={j} e={e:?}");
            }
        }
    }
}
