//! Standalone Rank-3 ECDLP index-calculus experiment:
//! Guarded cyclic-index orbit sweep (PR #3094) + narrow-base 1LP exact merging (`C1_cyc`)
//! vs optimal-base pair-table IC (`B0`), cold automorphism-aware Pollard rho (`R_cold`),
//! and equal-memory Bernstein-Lange precomputed-table rho (`R_precomp`, PR #3092).
//!
//! Run tests:
//!   CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 \
//!   cargo test --release --manifest-path suite/Cargo.toml --example cyclic_1lp_vs_precomputed_rho
//!
//! Run ladder:
//!   CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 \
//!   cargo run --release --manifest-path suite/Cargo.toml --example cyclic_1lp_vs_precomputed_rho -- \
//!     ladder --out research/cyclic_1lp_vs_precomputed_rho_20261221/results-ladder.jsonl
//!
//! Verify bit-exact replay:
//!   CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 \
//!   cargo run --release --manifest-path suite/Cargo.toml --example cyclic_1lp_vs_precomputed_rho -- \
//!     replay --in research/cyclic_1lp_vs_precomputed_rho_20261221/results-ladder.jsonl

#![allow(dead_code)]

use std::cell::Cell;
use std::collections::{HashMap, HashSet};
use std::env;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::time::Instant;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

// ── Frozen Constants (matching SEEDS.json) ─────────────────────────────────

const SEED_ROOT: &str = "7b4e91c3a8d205f6e1c4b9a027d38e5f1a6c904b2d7e3f8a5c1b0e9d4f2a6c31";
const SWEEP_BLOCK: usize = 64;
const EXTRA_RELATIONS: usize = 6;
const RHO_BUCKETS: usize = 32;
const TARGETS_PER_CURVE: usize = 10;
const BOOTSTRAP_RESAMPLES: usize = 2000;
const AMORTIZATION_KS: [usize; 4] = [1, 10, 100, 1000];
const LADDER_BITS: [u32; 5] = [12, 14, 16, 18, 20];

// ── Deterministic PRNG & Seed Derivation ───────────────────────────────────

#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline(always)]
    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline(always)]
    fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        // Rejection sampling for unbiased range generation.
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

fn derive_seed(stream: &str, cell: &str, replicate: usize) -> u64 {
    let mut h = Sha256::new();
    h.update(stream.as_bytes());
    h.update(SEED_ROOT.as_bytes());
    h.update(b"|");
    h.update(cell.as_bytes());
    h.update(b"|");
    h.update(replicate.to_string().as_bytes());
    let digest = h.finalize();
    u64::from_be_bytes([
        digest[0], digest[1], digest[2], digest[3], digest[4], digest[5], digest[6], digest[7],
    ])
}

// ── Counted Modular Field Arithmetic ───────────────────────────────────────

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
struct OpCounts {
    mul: u64,
    sqr: u64,
    add: u64,
    inv: u64,
}

impl OpCounts {
    #[inline]
    fn fop(&self) -> f64 {
        self.mul as f64 + 0.8 * (self.sqr as f64) + 0.1 * (self.add as f64) + 10.0 * (self.inv as f64)
    }

    #[inline]
    fn add_assign(&mut self, other: OpCounts) {
        self.mul += other.mul;
        self.sqr += other.sqr;
        self.add += other.add;
        self.inv += other.inv;
    }

    #[inline]
    fn delta_since(&self, earlier: OpCounts) -> OpCounts {
        OpCounts {
            mul: self.mul - earlier.mul,
            sqr: self.sqr - earlier.sqr,
            add: self.add - earlier.add,
            inv: self.inv - earlier.inv,
        }
    }
}

#[derive(Clone, Debug)]
struct CountedField {
    p: u64,
    mul: Cell<u64>,
    sqr: Cell<u64>,
    add: Cell<u64>,
    inv: Cell<u64>,
}

impl CountedField {
    fn new(p: u64) -> Self {
        Self {
            p,
            mul: Cell::new(0),
            sqr: Cell::new(0),
            add: Cell::new(0),
            inv: Cell::new(0),
        }
    }

    fn ops(&self) -> OpCounts {
        OpCounts {
            mul: self.mul.get(),
            sqr: self.sqr.get(),
            add: self.add.get(),
            inv: self.inv.get(),
        }
    }

    #[inline(always)]
    fn add(&self, a: u64, b: u64) -> u64 {
        self.add.set(self.add.get() + 1);
        let s = (a as u128) + (b as u128);
        let p = self.p as u128;
        if s >= p { (s - p) as u64 } else { s as u64 }
    }

    #[inline(always)]
    fn sub(&self, a: u64, b: u64) -> u64 {
        self.add.set(self.add.get() + 1);
        if a >= b { a - b } else { a + (self.p - b) }
    }

    #[inline(always)]
    fn neg(&self, a: u64) -> u64 {
        self.add.set(self.add.get() + 1);
        if a == 0 { 0 } else { self.p - a }
    }

    #[inline(always)]
    fn mul(&self, a: u64, b: u64) -> u64 {
        self.mul.set(self.mul.get() + 1);
        (((a as u128) * (b as u128)) % (self.p as u128)) as u64
    }

    #[inline(always)]
    fn sqr(&self, a: u64) -> u64 {
        self.sqr.set(self.sqr.get() + 1);
        (((a as u128) * (a as u128)) % (self.p as u128)) as u64
    }

    fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base);
            }
        }
        res
    }

    /// Modular inverse via extended Euclidean algorithm; charged as 1 I.
    fn inv(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return None;
        }
        self.inv.set(self.inv.get() + 1);
        let mut t = 0i128;
        let mut new_t = 1i128;
        let mut r = self.p as i128;
        let mut new_r = (a % self.p) as i128;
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
            t += self.p as i128;
        }
        Some(t as u64)
    }

    /// Legendre symbol (a/p) in {0, 1, p-1}, counted through pow.
    fn legendre(&self, a: u64) -> u64 {
        if a == 0 {
            return 0;
        }
        self.pow(a, (self.p - 1) >> 1)
    }

    /// Tonelli-Shanks square root mod odd prime p, fully counted.
    fn sqrt(&self, n: u64) -> Option<u64> {
        if n == 0 {
            return Some(0);
        }
        if self.legendre(n) != 1 {
            return None;
        }
        if self.p % 4 == 3 {
            return Some(self.pow(n, (self.p + 1) >> 2));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        // Find quadratic non-residue z.
        let mut z = 2u64;
        while self.legendre(z) != self.p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.pow(z, q);
        let mut t = self.pow(n, q);
        let mut r = self.pow(n, (q + 1) >> 1);
        while t != 1 {
            let mut i = 1u32;
            let mut t2 = self.sqr(t);
            while t2 != 1 {
                t2 = self.sqr(t2);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b);
            }
            m = i;
            c = self.sqr(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }

    /// Montgomery batched inversion: replaces nonzero entries in `vals` with their inverses,
    /// leaving zero entries as 0. Charged with exact M + 1 I.
    fn batch_inv(&self, vals: &mut [u64], prefix: &mut Vec<u64>) {
        let len = vals.len();
        if len == 0 {
            return;
        }
        prefix.clear();
        prefix.reserve(len);
        let mut acc = 1u64;
        for &v in vals.iter() {
            prefix.push(acc);
            if v != 0 {
                acc = self.mul(acc, v);
            }
        }
        let mut inv_acc = self.inv(acc).unwrap_or(1);
        for i in (0..len).rev() {
            let v = vals[i];
            if v != 0 {
                vals[i] = self.mul(inv_acc, prefix[i]);
                inv_acc = self.mul(inv_acc, v);
            }
        }
    }
}

// ── Short Weierstrass Curve & Automorphisms ────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
enum CurveKind {
    Generic,
    J1728,
    J0,
}

impl CurveKind {
    fn as_str(&self) -> &'static str {
        match self {
            CurveKind::Generic => "generic",
            CurveKind::J1728 => "j1728",
            CurveKind::J0 => "j0",
        }
    }

    fn orbit_size(&self) -> usize {
        match self {
            CurveKind::Generic => 2,
            CurveKind::J1728 => 4,
            CurveKind::J0 => 6,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Point {
    x: u64,
    y: u64,
    inf: bool,
}

impl Point {
    const INF: Point = Point {
        x: 0,
        y: 0,
        inf: true,
    };

    fn affine(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[derive(Clone, Copy, Debug)]
struct AutElem {
    cx: u64,
    cy: u64,
    eig: u64,
}

#[derive(Clone, Debug)]
struct Curve {
    kind: CurveKind,
    p: u64,
    a: u64,
    b: u64,
    n: u64,
    cofactor: u64,
    g: Point,
    aut: Vec<AutElem>,
}

impl Curve {
    fn is_on_curve(&self, f: &mut CountedField, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = f.sqr(pt.y);
        let x2 = f.sqr(pt.x);
        let x3 = f.mul(x2, pt.x);
        let ax = f.mul(self.a, pt.x);
        let rhs = f.add(f.add(x3, ax), self.b);
        lhs == rhs
    }

    #[inline]
    fn neg(&self, f: &mut CountedField, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::affine(pt.x, f.neg(pt.y))
        }
    }

    fn double(&self, f: &mut CountedField, p1: Point) -> Point {
        if p1.inf || p1.y == 0 {
            return Point::INF;
        }
        let x2 = f.sqr(p1.x);
        let two_x2 = f.add(x2, x2);
        let three_x2 = f.add(two_x2, x2);
        let num = f.add(three_x2, self.a);
        let den = f.add(p1.y, p1.y);
        let Some(inv_den) = f.inv(den) else {
            return Point::INF;
        };
        let lam = f.mul(num, inv_den);
        let lam2 = f.sqr(lam);
        let two_x = f.add(p1.x, p1.x);
        let x3 = f.sub(lam2, two_x);
        let dx = f.sub(p1.x, x3);
        let y3 = f.sub(f.mul(lam, dx), p1.y);
        Point::affine(x3, y3)
    }

    fn add(&self, f: &mut CountedField, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double(f, p1);
            } else {
                return Point::INF;
            }
        }
        let dy = f.sub(p2.y, p1.y);
        let dx = f.sub(p2.x, p1.x);
        let Some(inv_dx) = f.inv(dx) else {
            return Point::INF;
        };
        let lam = f.mul(dy, inv_dx);
        let lam2 = f.sqr(lam);
        let x3 = f.sub(f.sub(lam2, p1.x), p2.x);
        let dx3 = f.sub(p1.x, x3);
        let y3 = f.sub(f.mul(lam, dx3), p1.y);
        Point::affine(x3, y3)
    }

    fn scalar_mul(&self, f: &mut CountedField, mut base: Point, mut k: u64) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(f, acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(f, base);
            }
        }
        acc
    }

    #[inline]
    fn apply_aut(&self, f: &mut CountedField, aut: &AutElem, pt: Point) -> Point {
        if pt.inf {
            return Point::INF;
        }
        let x = if aut.cx == 1 { pt.x } else { f.mul(aut.cx, pt.x) };
        let y = if aut.cy == 1 {
            pt.y
        } else if aut.cy == self.p - 1 {
            f.neg(pt.y)
        } else {
            f.mul(aut.cy, pt.y)
        };
        Point::affine(x, y)
    }

    /// Returns `Some(eig)` if `pt = aut(rep) = [eig]rep`.
    fn image_eig(&self, f: &mut CountedField, rep: Point, pt: Point) -> Option<u64> {
        for a in &self.aut {
            if self.apply_aut(f, a, rep) == pt {
                return Some(a.eig);
            }
        }
        None
    }

    /// Returns `(canon_rep, eig_from_canon)` such that `pt = [eig_from_canon]canon_rep`
    /// and `canon_rep` has minimal `(x, y)` in the `Aut`-orbit of `pt`.
    fn canonical_orbit(&self, f: &mut CountedField, pt: Point) -> (Point, u64) {
        if pt.inf {
            return (Point::INF, 1);
        }
        let mut best_pt = pt;
        let mut best_eig_to_best = 1u64;
        for a in &self.aut {
            let cand = self.apply_aut(f, a, pt);
            if cand.x < best_pt.x || (cand.x == best_pt.x && cand.y < best_pt.y) {
                best_pt = cand;
                best_eig_to_best = a.eig;
            }
        }
        // best_pt = [best_eig_to_best] pt => pt = [best_eig_to_best^-1] best_pt.
        let inv_eig = mod_inv_u64(best_eig_to_best, self.n).unwrap();
        (best_pt, inv_eig)
    }
}

// ── Uncounted Setup Helpers (Primality, Curve Generation) ──────────────────

fn mod_mul_u64(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul_u64(res, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mod_mul_u64(base, base, m);
        }
    }
    res
}

fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = m as i128;
    let mut new_r = (a % m) as i128;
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

fn is_prime_u64(n: u64) -> bool {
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul_u64(x, x, n);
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

fn count_curve_order(p: u64, a: u64, b: u64, leg_table: &[i8]) -> u64 {
    let mut total: i64 = 1; // point at infinity
    let pm = p as u128;
    for x in 0..p {
        let x2 = ((x as u128) * (x as u128)) % pm;
        let x3 = (x2 * (x as u128)) % pm;
        let ax = ((a as u128) * (x as u128)) % pm;
        let rhs = ((x3 + ax + (b as u128)) % pm) as usize;
        total += 1 + (leg_table[rhs] as i64);
    }
    total as u64
}

fn build_legendre_table(p: u64) -> Vec<i8> {
    let mut tab = vec![-1i8; p as usize];
    tab[0] = 0;
    let pm = p as u128;
    for x in 1..=((p - 1) / 2) {
        let sq = (((x as u128) * (x as u128)) % pm) as usize;
        tab[sq] = 1;
    }
    tab
}

fn find_root_of_unity(p: u64, order: u64) -> u64 {
    assert!((p - 1).is_multiple_of(order));
    let exp = (p - 1) / order;
    for g in 2..p {
        let w = mod_pow_u64(g, exp, p);
        if w != 1 && (order != 4 || mod_pow_u64(w, 2, p) == p - 1) {
            return w;
        }
    }
    unreachable!("root of unity must exist");
}

fn generate_curve(bits: u32, kind: CurveKind, seed: u64) -> Curve {
    let mut rng = SplitMix64::new(seed);
    // Pick a b-bit prime p == 1 (mod 12) near the upper half of [2^{b-1}, 2^b).
    let lo = (1u64 << (bits - 1)) + (1u64 << (bits - 2));
    let hi = (1u64 << bits) - 1;
    let mut p = lo + (rng.gen_range((hi - lo) / 12) * 12);
    p = p - (p % 12) + 1;
    while p <= hi && !is_prime_u64(p) {
        p += 12;
    }
    if p > hi || !is_prime_u64(p) {
        p = lo - (lo % 12) + 1;
        while !is_prime_u64(p) {
            p += 12;
        }
    }

    loop {
        let leg_table = build_legendre_table(p);
        let mut f = CountedField::new(p);

        for _ in 0..128 {
            let (a, b) = match kind {
                CurveKind::Generic => {
                    let a = 1 + rng.gen_range(p - 1);
                    let b = 1 + rng.gen_range(p - 1);
                    (a, b)
                }
                CurveKind::J1728 => {
                    let a = 1 + rng.gen_range(p - 1);
                    (a, 0)
                }
                CurveKind::J0 => {
                    let b = 1 + rng.gen_range(p - 1);
                    (0, b)
                }
            };
            // Non-singular check: 4a^3 + 27b^2 != 0 mod p.
            let a3 = mod_pow_u64(a, 3, p);
            let b2 = mod_mul_u64(b, b, p);
            let disc = (4u128 * (a3 as u128) + 27u128 * (b2 as u128)) % (p as u128);
            if disc == 0 {
                continue;
            }
            let order = count_curve_order(p, a, b, &leg_table);
            let (n, cofactor) = match kind {
                CurveKind::J1728 => {
                    if !order.is_multiple_of(2) {
                        continue;
                    }
                    (order / 2, 2u64)
                }
                _ => (order, 1u64),
            };
            if n == p || !is_prime_u64(n) {
                continue;
            }
            // Check CM eigenvalue requirements mod N.
            if kind == CurveKind::J1728 && !(n - 1).is_multiple_of(4) {
                continue;
            }
            if kind == CurveKind::J0 && !(n - 1).is_multiple_of(3) {
                continue;
            }

            // Build base curve with trivial negation aut first to lift and clear cofactor into <G>.
            let mut curve = Curve {
                kind,
                p,
                a,
                b,
                n,
                cofactor,
                g: Point::INF,
                aut: vec![
                    AutElem { cx: 1, cy: 1, eig: 1 },
                    AutElem { cx: 1, cy: p - 1, eig: n - 1 },
                ],
            };

            // Find generator G of prime-order subgroup <G> with x != 0, y != 0.
            let mut g_opt = None;
            for _ in 0..256 {
                let x = 1 + rng.gen_range(p - 1);
                let x3 = mod_pow_u64(x, 3, p);
                let rhs = ((x3 as u128 + (a as u128) * (x as u128) + b as u128) % (p as u128)) as u64;
                if rhs == 0 {
                    continue;
                }
                if let Some(y) = f.sqrt(rhs) {
                    if y != 0 {
                        let raw_pt = Point::affine(x, y);
                        let pt = if cofactor == 1 {
                            raw_pt
                        } else {
                            curve.scalar_mul(&mut f, raw_pt, cofactor)
                        };
                        if !pt.inf && pt.x != 0 && pt.y != 0 && curve.scalar_mul(&mut f, pt, n).inf {
                            g_opt = Some(pt);
                            break;
                        }
                    }
                }
            }
            let Some(g) = g_opt else { continue };
            curve.g = g;

            match kind {
                CurveKind::Generic => {}
                CurveKind::J1728 => {
                    let i_p = find_root_of_unity(p, 4);
                    let mut i_n = find_root_of_unity(n, 4);
                    let phi_g = Point::affine(p - g.x, mod_mul_u64(i_p, g.y, p));
                    if curve.scalar_mul(&mut f, g, i_n) != phi_g {
                        i_n = n - i_n;
                    }
                    assert_eq!(curve.scalar_mul(&mut f, g, i_n), phi_g);
                    curve.aut = vec![
                        AutElem { cx: 1, cy: 1, eig: 1 },
                        AutElem { cx: 1, cy: p - 1, eig: n - 1 },
                        AutElem { cx: p - 1, cy: i_p, eig: i_n },
                        AutElem { cx: p - 1, cy: p - i_p, eig: n - i_n },
                    ];
                }
                CurveKind::J0 => {
                    let w_p = find_root_of_unity(p, 3);
                    let mut w_n = find_root_of_unity(n, 3);
                    let phi_g = Point::affine(mod_mul_u64(w_p, g.x, p), g.y);
                    if curve.scalar_mul(&mut f, g, w_n) != phi_g {
                        w_n = mod_mul_u64(w_n, w_n, n);
                    }
                    assert_eq!(curve.scalar_mul(&mut f, g, w_n), phi_g);
                    let w_p2 = mod_mul_u64(w_p, w_p, p);
                    let w_n2 = mod_mul_u64(w_n, w_n, n);
                    curve.aut = vec![
                        AutElem { cx: 1, cy: 1, eig: 1 },
                        AutElem { cx: 1, cy: p - 1, eig: n - 1 },
                        AutElem { cx: w_p, cy: 1, eig: w_n },
                        AutElem { cx: w_p, cy: p - 1, eig: n - w_n },
                        AutElem { cx: w_p2, cy: 1, eig: w_n2 },
                        AutElem { cx: w_p2, cy: p - 1, eig: n - w_n2 },
                    ];
                }
            }
            return curve;
        }
        // Advance to next b-bit prime p == 1 (mod 12).
        p += 12;
        if p > hi {
            p = lo - (lo % 12) + 1;
        }
        while !is_prime_u64(p) {
            p += 12;
            if p > hi {
                p = lo - (lo % 12) + 1;
            }
        }
    }
}

// ── Guarded Cyclic-Index Helper (PR #3094) ─────────────────────────────────

#[inline(always)]
fn cyclic_index(j: usize, m: usize) -> usize {
    debug_assert!(m > 0 && j < 2 * m);
    if j >= m { j - m } else { j }
}

// ── Orbit Factor Base ──────────────────────────────────────────────────────

#[derive(Clone, Debug)]
struct OrbitFactorBase {
    reps: Vec<Point>,
    index: HashMap<u64, u32>,
    draws: u64,
    rejected_non_residues: u64,
}

impl OrbitFactorBase {
    fn build(curve: &Curve, f: &mut CountedField, target_orbits: usize, seed: u64) -> Self {
        let mut rng = SplitMix64::new(seed);
        let mut reps = Vec::with_capacity(target_orbits);
        let mut index = HashMap::with_capacity(target_orbits * curve.aut.len());
        let mut draws = 0u64;
        let mut rejected_non_residues = 0u64;

        while reps.len() < target_orbits {
            draws += 1;
            let x = 1 + rng.gen_range(curve.p - 1);
            if index.contains_key(&x) {
                continue;
            }
            let x2 = f.sqr(x);
            let x3 = f.mul(x2, x);
            let ax = f.mul(curve.a, x);
            let rhs = f.add(f.add(x3, ax), curve.b);
            if rhs == 0 {
                rejected_non_residues += 1;
                continue;
            }
            let Some(y) = f.sqrt(rhs) else {
                rejected_non_residues += 1;
                continue;
            };
            if y == 0 {
                rejected_non_residues += 1;
                continue;
            }
            let raw_pt = Point::affine(x, y);
            let pt = if curve.cofactor == 1 {
                raw_pt
            } else {
                curve.scalar_mul(f, raw_pt, curve.cofactor)
            };
            if pt.inf || pt.x == 0 || pt.y == 0 {
                continue;
            }
            let (rep, _) = curve.canonical_orbit(f, pt);
            // Ensure full-size orbit with distinct abscissae.
            let mut orbit_xs = Vec::with_capacity(curve.aut.len());
            let mut collide = false;
            for a in &curve.aut {
                let q = curve.apply_aut(f, a, rep);
                if q.x == 0 || q.y == 0 || index.contains_key(&q.x) {
                    collide = true;
                    break;
                }
                orbit_xs.push(q.x);
            }
            if collide {
                continue;
            }
            let oid = reps.len() as u32;
            for ox in orbit_xs {
                index.insert(ox, oid);
            }
            reps.push(rep);
        }

        Self {
            reps,
            index,
            draws,
            rejected_non_residues,
        }
    }
}

// ── Relations, Exact F_N Linear Algebra & Pivot-Certificate Replay ─────────

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct Relation {
    /// Sorted by column index, nonzero coefficients mod N.
    terms: Vec<(u32, u64)>,
    rhs: u64,
}

impl Relation {
    /// Canonicalize `(terms, rhs)` mod N: combine like columns, drop zeros,
    /// normalize so the first term has coefficient 1. Returns `None` if all terms cancel.
    fn canonicalize(mut raw: Vec<(u32, u64)>, rhs: u64, n: u64) -> Option<Self> {
        raw.sort_by_key(|&(col, _)| col);
        let mut combined: Vec<(u32, u64)> = Vec::with_capacity(raw.len());
        for (col, coeff) in raw {
            let c = coeff % n;
            if c == 0 {
                continue;
            }
            if let Some(last) = combined.last_mut() {
                if last.0 == col {
                    last.1 = (last.1 + c) % n;
                    if last.1 == 0 {
                        combined.pop();
                    }
                    continue;
                }
            }
            combined.push((col, c));
        }
        if combined.is_empty() {
            return None;
        }
        let inv0 = mod_inv_u64(combined[0].1, n)?;
        for (_, c) in &mut combined {
            *c = mod_mul_u64(*c, inv0, n);
        }
        let rhs_norm = mod_mul_u64(rhs % n, inv0, n);
        Some(Self {
            terms: combined,
            rhs: rhs_norm,
        })
    }
}

#[derive(Clone, Debug)]
struct LaResult {
    logs: Vec<Option<u64>>,
    rank: usize,
    pivot_rows: Vec<Relation>,
    pivot_cert_ok: bool,
    point_cert_ok: bool,
    la_ops: OpCounts,
}

fn solve_linear_system_fn(
    curve: &Curve,
    fb: &OrbitFactorBase,
    relations: &[Relation],
    f_curve: &mut CountedField,
) -> LaResult {
    let m = fb.reps.len();
    let n = curve.n;
    let fn_field = CountedField::new(n);

    // Dense augmented matrix over F_N (m <= 512, so m^2 <= 262k entries, < 2 MB).
    let nrows = relations.len();
    let mut mat = vec![vec![0u64; m + 1]; nrows];
    for (r, rel) in relations.iter().enumerate() {
        for &(col, c) in &rel.terms {
            mat[r][col as usize] = c;
        }
        mat[r][m] = rel.rhs;
    }

    let mut pivot_col_for_row = vec![None; nrows];
    let mut pivot_row_for_col = vec![None; m];
    let mut pivot_orig_indices = Vec::with_capacity(m);
    let mut row = 0usize;

    for col in 0..m {
        let mut piv = None;
        for r in row..nrows {
            if mat[r][col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p_r) = piv else { continue };
        mat.swap(row, p_r);
        let pval = mat[row][col];
        let inv_p = fn_field.inv(pval).unwrap();
        for c in col..=m {
            if mat[row][c] != 0 {
                mat[row][c] = fn_field.mul(mat[row][c], inv_p);
            }
        }
        for r in 0..nrows {
            if r != row && mat[r][col] != 0 {
                let factor = mat[r][col];
                mat[r][col] = 0;
                for c in (col + 1)..=m {
                    if mat[row][c] != 0 {
                        let prod = fn_field.mul(factor, mat[row][c]);
                        mat[r][c] = fn_field.sub(mat[r][c], prod);
                    }
                }
            }
        }
        pivot_col_for_row[row] = Some(col);
        pivot_row_for_col[col] = Some(row);
        pivot_orig_indices.push(row);
        row += 1;
        if row == nrows {
            break;
        }
    }

    let rank = row;
    let mut logs = vec![None; m];
    for col in 0..m {
        if let Some(r) = pivot_row_for_col[col] {
            // Column `col` is uniquely determined iff no other nonzero entry exists in row `r`.
            let unique = (0..m).all(|c| c == col || mat[r][c] == 0);
            if unique {
                logs[col] = Some(mat[r][m]);
            }
        }
    }

    // Independent pivot-certificate replay on all input relations whose columns are solved.
    let mut pivot_rows = Vec::with_capacity(rank);
    let mut pivot_cert_ok = true;
    for rel in relations {
        if rel.terms.iter().all(|&(c, _)| logs[c as usize].is_some()) {
            let mut acc = 0u64;
            for &(c, coeff) in &rel.terms {
                let term = fn_field.mul(coeff, logs[c as usize].unwrap());
                acc = fn_field.add(acc, term);
            }
            if acc != rel.rhs {
                pivot_cert_ok = false;
            }
            if pivot_rows.len() < rank {
                pivot_rows.push(rel.clone());
            }
        }
    }

    // Independent curve-point certificate: [logs[o]]G == fb.reps[o].
    let mut point_cert_ok = true;
    for (o, log_opt) in logs.iter().enumerate() {
        if let Some(l) = *log_opt {
            if curve.scalar_mul(f_curve, curve.g, l) != fb.reps[o] {
                point_cert_ok = false;
            }
        }
    }

    LaResult {
        logs,
        rank,
        pivot_rows,
        pivot_cert_ok,
        point_cert_ok,
        la_ops: fn_field.ops(),
    }
}

// ── Arm B0: Optimal-Base Pair-Table IC (Modulo Indexing, No 1LP) ───────────

#[derive(Clone, Debug)]
struct IcOfflineResult {
    fb: OrbitFactorBase,
    la: LaResult,
    lp_table: HashMap<u64, LpEntry>,
    offline_ops: OpCounts,
    offline_ns: u64,
    peak_table_entries: usize,
    peak_table_bytes: usize,
    relations_collected: usize,
    lp_merges: usize,
    duplicates_rejected: usize,
    cancellations_rejected: usize,
}

#[derive(Clone, Copy, Debug)]
struct LpEntry {
    a: u64,
    o: u32,
    gamma_eig: u64,
}

#[derive(Clone, Debug)]
struct TargetSolveResult {
    solved: bool,
    censored: bool,
    recovered_log: Option<u64>,
    online_ops: OpCounts,
    online_ns: u64,
    steps_or_checks: u64,
    dp_hits: u64,
    restarts: u32,
}

fn optimal_m(n: u64, w: usize) -> usize {
    let raw = ((n as f64 / w as f64).cbrt() * 1.5).round() as usize;
    raw.clamp(12, 512)
}

fn run_b0_offline(curve: &Curve, fb_seed: u64, sweep_seed: u64) -> IcOfflineResult {
    let t0 = Instant::now();
    let mut f = CountedField::new(curve.p);
    let m = optimal_m(curve.n, curve.aut.len());
    let fb = OrbitFactorBase::build(curve, &mut f, m, fb_seed);

    let target_rels = m + EXTRA_RELATIONS;
    let mut relations: Vec<Relation> = Vec::with_capacity(target_rels);
    let mut seen: HashSet<Relation> = HashSet::with_capacity(target_rels * 2);
    let mut rng = SplitMix64::new(sweep_seed);
    let mut den = Vec::with_capacity(SWEEP_BLOCK);
    let mut prefix = Vec::with_capacity(SWEEP_BLOCK);
    let mut duplicates_rejected = 0usize;
    let mut cancellations_rejected = 0usize;
    let max_sweeps = (curve.n as usize / m).max(200) * 16;

    'outer: for _ in 0..max_sweeps {
        if relations.len() >= target_rels {
            break;
        }
        let a = 1 + rng.gen_range(curve.n - 1);
        let r_pt = curve.scalar_mul(&mut f, curve.g, a);
        if r_pt.inf {
            continue;
        }
        // Check 1-summand hit.
        if let Some(&o) = fb.index.get(&r_pt.x) {
            if let Some(eig) = curve.image_eig(&mut f, fb.reps[o as usize], r_pt) {
                if let Some(rel) = Relation::canonicalize(vec![(o, eig)], a, curve.n) {
                    if seen.insert(rel.clone()) {
                        relations.push(rel);
                    } else {
                        duplicates_rejected += 1;
                    }
                } else {
                    cancellations_rejected += 1;
                }
                continue;
            }
        }

        let rep_off = rng.gen_range(m as u64) as usize;
        for start in (0..m).step_by(SWEEP_BLOCK) {
            let len = SWEEP_BLOCK.min(m - start);
            den.clear();
            for i in 0..len {
                // B0 baseline: standard modulo indexing.
                let idx = (rep_off + start + i) % m;
                let d = f.sub(r_pt.x, fb.reps[idx].x);
                den.push(d);
            }
            f.batch_inv(&mut den, &mut prefix);
            for i in 0..len {
                if den[i] == 0 {
                    continue;
                }
                let idx = (rep_off + start + i) % m;
                let q = fb.reps[idx];
                // D = R - P_idx = R + (-P_idx): lambda = (y_R + y_q) / (x_R - x_q)
                let num = f.add(r_pt.y, q.y);
                let lam = f.mul(num, den[i]);
                let xd = f.sub(f.sub(f.sqr(lam), r_pt.x), q.x);
                if let Some(&o2) = fb.index.get(&xd) {
                    let dx = f.sub(r_pt.x, xd);
                    let yd = f.sub(f.mul(lam, dx), r_pt.y);
                    let d_pt = Point::affine(xd, yd);
                    if let Some(e2) = curve.image_eig(&mut f, fb.reps[o2 as usize], d_pt) {
                        if let Some(rel) = Relation::canonicalize(vec![(idx as u32, 1), (o2, e2)], a, curve.n) {
                            if seen.insert(rel.clone()) {
                                relations.push(rel);
                                if relations.len() >= target_rels {
                                    break 'outer;
                                }
                            } else {
                                duplicates_rejected += 1;
                            }
                        } else {
                            cancellations_rejected += 1;
                        }
                    }
                }
            }
        }
    }

    let la = solve_linear_system_fn(curve, &fb, &relations, &mut f);
    let mut offline_ops = f.ops();
    offline_ops.add_assign(la.la_ops);
    let offline_ns = t0.elapsed().as_nanos() as u64;
    let peak_table_entries = fb.index.len();
    let peak_table_bytes = peak_table_entries * 16;

    IcOfflineResult {
        fb,
        la,
        lp_table: HashMap::new(),
        offline_ops,
        offline_ns,
        peak_table_entries,
        peak_table_bytes,
        relations_collected: relations.len(),
        lp_merges: 0,
        duplicates_rejected,
        cancellations_rejected,
    }
}

fn run_b0_online(curve: &Curve, off: &IcOfflineResult, target_q: Point, seed: u64) -> TargetSolveResult {
    let t0 = Instant::now();
    let mut f = CountedField::new(curve.p);
    let m = off.fb.reps.len();
    let mut rng = SplitMix64::new(seed);
    let mut den = Vec::with_capacity(SWEEP_BLOCK);
    let mut prefix = Vec::with_capacity(SWEEP_BLOCK);
    let mut checks = 0u64;
    let max_attempts = (curve.n as usize / m).max(200) * 16;

    for attempt in 0..max_attempts {
        let (r_pt, r_scalar) = if attempt == 0 {
            (target_q, 0u64)
        } else {
            let r = 1 + rng.gen_range(curve.n - 1);
            let rg = curve.scalar_mul(&mut f, curve.g, r);
            (curve.add(&mut f, target_q, rg), r)
        };
        if r_pt.inf {
            continue;
        }
        if let Some(&o) = off.fb.index.get(&r_pt.x) {
            if let (Some(log_o), Some(eig)) = (
                off.la.logs[o as usize],
                curve.image_eig(&mut f, off.fb.reps[o as usize], r_pt),
            ) {
                let cand = (mod_mul_u64(eig, log_o, curve.n) + curve.n - r_scalar) % curve.n;
                if curve.scalar_mul(&mut f, curve.g, cand) == target_q {
                    return TargetSolveResult {
                        solved: true,
                        censored: false,
                        recovered_log: Some(cand),
                        online_ops: f.ops(),
                        online_ns: t0.elapsed().as_nanos() as u64,
                        steps_or_checks: checks,
                        dp_hits: 1,
                        restarts: attempt as u32,
                    };
                }
            }
        }
        let rep_off = rng.gen_range(m as u64) as usize;
        for start in (0..m).step_by(SWEEP_BLOCK) {
            let len = SWEEP_BLOCK.min(m - start);
            den.clear();
            for i in 0..len {
                let idx = (rep_off + start + i) % m;
                den.push(f.sub(r_pt.x, off.fb.reps[idx].x));
            }
            f.batch_inv(&mut den, &mut prefix);
            for i in 0..len {
                checks += 1;
                if den[i] == 0 {
                    continue;
                }
                let idx = (rep_off + start + i) % m;
                let Some(log_idx) = off.la.logs[idx] else { continue };
                let q = off.fb.reps[idx];
                let lam = f.mul(f.add(r_pt.y, q.y), den[i]);
                let xd = f.sub(f.sub(f.sqr(lam), r_pt.x), q.x);
                if let Some(&o2) = off.fb.index.get(&xd) {
                    let Some(log_o2) = off.la.logs[o2 as usize] else { continue };
                    let yd = f.sub(f.mul(lam, f.sub(r_pt.x, xd)), r_pt.y);
                    let d_pt = Point::affine(xd, yd);
                    if let Some(e2) = curve.image_eig(&mut f, off.fb.reps[o2 as usize], d_pt) {
                        let sum_log = (log_idx + mod_mul_u64(e2, log_o2, curve.n)) % curve.n;
                        let cand = (sum_log + curve.n - r_scalar) % curve.n;
                        if curve.scalar_mul(&mut f, curve.g, cand) == target_q {
                            return TargetSolveResult {
                                solved: true,
                                censored: false,
                                recovered_log: Some(cand),
                                online_ops: f.ops(),
                                online_ns: t0.elapsed().as_nanos() as u64,
                                steps_or_checks: checks,
                                dp_hits: 1,
                                restarts: attempt as u32,
                            };
                        }
                    }
                }
            }
        }
    }

    TargetSolveResult {
        solved: false,
        censored: true,
        recovered_log: None,
        online_ops: f.ops(),
        online_ns: t0.elapsed().as_nanos() as u64,
        steps_or_checks: checks,
        dp_hits: 0,
        restarts: max_attempts as u32,
    }
}

// ── Arm C1_cyc: Narrow-Base (alpha=0.50) 1LP + Guarded Cyclic-Index ───────

fn run_c1_cyc_offline(curve: &Curve, fb_seed: u64, sweep_seed: u64) -> IcOfflineResult {
    let t0 = Instant::now();
    let mut f = CountedField::new(curve.p);
    let m_opt = optimal_m(curve.n, curve.aut.len());
    let m = (m_opt / 2).max(8);
    let fb = OrbitFactorBase::build(curve, &mut f, m, fb_seed);

    let target_rels = m + EXTRA_RELATIONS;
    let u_est = (curve.n as f64) / (curve.aut.len() as f64);
    let lp_cap = ((2.0 * (m as f64) * u_est).sqrt() * 3.0).ceil() as usize;
    let lp_cap = lp_cap.clamp(64, 65536);

    let mut relations: Vec<Relation> = Vec::with_capacity(target_rels);
    let mut seen: HashSet<Relation> = HashSet::with_capacity(target_rels * 2);
    let mut lp_table: HashMap<u64, LpEntry> = HashMap::with_capacity(lp_cap.min(16384));
    let mut rng = SplitMix64::new(sweep_seed);
    let mut den = Vec::with_capacity(SWEEP_BLOCK);
    let mut prefix = Vec::with_capacity(SWEEP_BLOCK);
    let mut lp_merges = 0usize;
    let mut duplicates_rejected = 0usize;
    let mut cancellations_rejected = 0usize;
    let max_sweeps = (curve.n as usize / m).max(200) * 8;

    'outer: for _ in 0..max_sweeps {
        if relations.len() >= target_rels {
            break;
        }
        let a = 1 + rng.gen_range(curve.n - 1);
        let r_pt = curve.scalar_mul(&mut f, curve.g, a);
        if r_pt.inf {
            continue;
        }
        if let Some(&o) = fb.index.get(&r_pt.x) {
            if let Some(eig) = curve.image_eig(&mut f, fb.reps[o as usize], r_pt) {
                if let Some(rel) = Relation::canonicalize(vec![(o, eig)], a, curve.n) {
                    if seen.insert(rel.clone()) {
                        relations.push(rel);
                    } else {
                        duplicates_rejected += 1;
                    }
                } else {
                    cancellations_rejected += 1;
                }
                continue;
            }
        }

        let rep_off = rng.gen_range(m as u64) as usize;
        for start in (0..m).step_by(SWEEP_BLOCK) {
            let len = SWEEP_BLOCK.min(m - start);
            den.clear();
            for i in 0..len {
                // PR #3094 guarded cyclic-index: zero division/modulo in inner loop.
                let idx = cyclic_index(rep_off + start + i, m);
                den.push(f.sub(r_pt.x, fb.reps[idx].x));
            }
            f.batch_inv(&mut den, &mut prefix);
            for i in 0..len {
                if den[i] == 0 {
                    continue;
                }
                let idx = cyclic_index(rep_off + start + i, m);
                let q = fb.reps[idx];
                let lam = f.mul(f.add(r_pt.y, q.y), den[i]);
                let xd = f.sub(f.sub(f.sqr(lam), r_pt.x), q.x);
                let yd = f.sub(f.mul(lam, f.sub(r_pt.x, xd)), r_pt.y);
                let d_pt = Point::affine(xd, yd);

                if let Some(&o2) = fb.index.get(&xd) {
                    if let Some(e2) = curve.image_eig(&mut f, fb.reps[o2 as usize], d_pt) {
                        if let Some(rel) = Relation::canonicalize(vec![(idx as u32, 1), (o2, e2)], a, curve.n) {
                            if seen.insert(rel.clone()) {
                                relations.push(rel);
                                if relations.len() >= target_rels {
                                    break 'outer;
                                }
                            } else {
                                duplicates_rejected += 1;
                            }
                        } else {
                            cancellations_rejected += 1;
                        }
                    }
                } else if xd != 0 && yd != 0 {
                    // 1LP exact merging via canonical Aut-orbit abscissa.
                    let (d_canon, gamma_eig) = curve.canonical_orbit(&mut f, d_pt);
                    if let Some(&prev) = lp_table.get(&d_canon.x) {
                        // prev: [prev.a]G = P_{prev.o} + [prev.gamma_eig] D_canon
                        // curr: [a]G      = P_{idx}    + [gamma_eig]      D_canon
                        // Eliminate D_canon:
                        // [gamma_eig * prev.a - prev.gamma_eig * a]G = [gamma_eig]P_{prev.o} - [prev.gamma_eig]P_{idx}
                        let rhs_1 = mod_mul_u64(gamma_eig, prev.a, curve.n);
                        let rhs_2 = mod_mul_u64(prev.gamma_eig, a, curve.n);
                        let rhs = (rhs_1 + curve.n - rhs_2) % curve.n;
                        let c_prev = gamma_eig;
                        let c_curr = (curve.n - prev.gamma_eig) % curve.n;
                        if let Some(rel) = Relation::canonicalize(vec![(prev.o, c_prev), (idx as u32, c_curr)], rhs, curve.n) {
                            if seen.insert(rel.clone()) {
                                relations.push(rel);
                                lp_merges += 1;
                                if relations.len() >= target_rels {
                                    break 'outer;
                                }
                            } else {
                                duplicates_rejected += 1;
                            }
                        } else {
                            cancellations_rejected += 1;
                        }
                    } else if lp_table.len() < lp_cap {
                        lp_table.insert(
                            d_canon.x,
                            LpEntry {
                                a,
                                o: idx as u32,
                                gamma_eig,
                            },
                        );
                    }
                }
            }
        }
    }

    let la = solve_linear_system_fn(curve, &fb, &relations, &mut f);
    let mut offline_ops = f.ops();
    offline_ops.add_assign(la.la_ops);
    let offline_ns = t0.elapsed().as_nanos() as u64;
    let peak_table_entries = fb.index.len() + lp_table.len();
    let peak_table_bytes = fb.index.len() * 16 + lp_table.len() * 32;

    IcOfflineResult {
        fb,
        la,
        lp_table,
        offline_ops,
        offline_ns,
        peak_table_entries,
        peak_table_bytes,
        relations_collected: relations.len(),
        lp_merges,
        duplicates_rejected,
        cancellations_rejected,
    }
}

fn run_c1_cyc_online(curve: &Curve, off: &IcOfflineResult, target_q: Point, seed: u64) -> TargetSolveResult {
    let t0 = Instant::now();
    let mut f = CountedField::new(curve.p);
    let m = off.fb.reps.len();
    let mut rng = SplitMix64::new(seed);
    let mut den = Vec::with_capacity(SWEEP_BLOCK);
    let mut prefix = Vec::with_capacity(SWEEP_BLOCK);
    let mut checks = 0u64;
    let max_attempts = (curve.n as usize / m).max(200) * 16;

    for attempt in 0..max_attempts {
        let (r_pt, r_scalar) = if attempt == 0 {
            (target_q, 0u64)
        } else {
            let r = 1 + rng.gen_range(curve.n - 1);
            let rg = curve.scalar_mul(&mut f, curve.g, r);
            (curve.add(&mut f, target_q, rg), r)
        };
        if r_pt.inf {
            continue;
        }
        // Check direct FB or LP hit on R itself.
        if let Some(&o) = off.fb.index.get(&r_pt.x) {
            if let (Some(log_o), Some(eig)) = (
                off.la.logs[o as usize],
                curve.image_eig(&mut f, off.fb.reps[o as usize], r_pt),
            ) {
                let cand = (mod_mul_u64(eig, log_o, curve.n) + curve.n - r_scalar) % curve.n;
                if curve.scalar_mul(&mut f, curve.g, cand) == target_q {
                    return TargetSolveResult {
                        solved: true,
                        censored: false,
                        recovered_log: Some(cand),
                        online_ops: f.ops(),
                        online_ns: t0.elapsed().as_nanos() as u64,
                        steps_or_checks: checks,
                        dp_hits: 1,
                        restarts: attempt as u32,
                    };
                }
            }
        } else if r_pt.x != 0 && r_pt.y != 0 {
            let (r_canon, gamma_r) = curve.canonical_orbit(&mut f, r_pt);
            if let Some(&lp) = off.lp_table.get(&r_canon.x) {
                if let Some(log_lp_o) = off.la.logs[lp.o as usize] {
                    if let Some(inv_g) = mod_inv_u64(lp.gamma_eig, curve.n) {
                        let log_d_canon = mod_mul_u64((lp.a + curve.n - log_lp_o) % curve.n, inv_g, curve.n);
                        let cand = (mod_mul_u64(gamma_r, log_d_canon, curve.n) + curve.n - r_scalar) % curve.n;
                        if curve.scalar_mul(&mut f, curve.g, cand) == target_q {
                            return TargetSolveResult {
                                solved: true,
                                censored: false,
                                recovered_log: Some(cand),
                                online_ops: f.ops(),
                                online_ns: t0.elapsed().as_nanos() as u64,
                                steps_or_checks: checks,
                                dp_hits: 1,
                                restarts: attempt as u32,
                            };
                        }
                    }
                }
            }
        }

        let rep_off = rng.gen_range(m as u64) as usize;
        for start in (0..m).step_by(SWEEP_BLOCK) {
            let len = SWEEP_BLOCK.min(m - start);
            den.clear();
            for i in 0..len {
                let idx = cyclic_index(rep_off + start + i, m);
                den.push(f.sub(r_pt.x, off.fb.reps[idx].x));
            }
            f.batch_inv(&mut den, &mut prefix);
            for i in 0..len {
                checks += 1;
                if den[i] == 0 {
                    continue;
                }
                let idx = cyclic_index(rep_off + start + i, m);
                let Some(log_idx) = off.la.logs[idx] else { continue };
                let q = off.fb.reps[idx];
                let lam = f.mul(f.add(r_pt.y, q.y), den[i]);
                let xd = f.sub(f.sub(f.sqr(lam), r_pt.x), q.x);
                let yd = f.sub(f.mul(lam, f.sub(r_pt.x, xd)), r_pt.y);
                let d_pt = Point::affine(xd, yd);

                if let Some(&o2) = off.fb.index.get(&xd) {
                    if let (Some(log_o2), Some(e2)) = (
                        off.la.logs[o2 as usize],
                        curve.image_eig(&mut f, off.fb.reps[o2 as usize], d_pt),
                    ) {
                        let sum_log = (log_idx + mod_mul_u64(e2, log_o2, curve.n)) % curve.n;
                        let cand = (sum_log + curve.n - r_scalar) % curve.n;
                        if curve.scalar_mul(&mut f, curve.g, cand) == target_q {
                            return TargetSolveResult {
                                solved: true,
                                censored: false,
                                recovered_log: Some(cand),
                                online_ops: f.ops(),
                                online_ns: t0.elapsed().as_nanos() as u64,
                                steps_or_checks: checks,
                                dp_hits: 1,
                                restarts: attempt as u32,
                            };
                        }
                    }
                } else if xd != 0 && yd != 0 {
                    let (d_canon, gamma_d) = curve.canonical_orbit(&mut f, d_pt);
                    if let Some(&lp) = off.lp_table.get(&d_canon.x) {
                        if let Some(log_lp_o) = off.la.logs[lp.o as usize] {
                            if let Some(inv_g) = mod_inv_u64(lp.gamma_eig, curve.n) {
                                let log_d_canon = mod_mul_u64((lp.a + curve.n - log_lp_o) % curve.n, inv_g, curve.n);
                                let log_d = mod_mul_u64(gamma_d, log_d_canon, curve.n);
                                let sum_log = (log_idx + log_d) % curve.n;
                                let cand = (sum_log + curve.n - r_scalar) % curve.n;
                                if curve.scalar_mul(&mut f, curve.g, cand) == target_q {
                                    return TargetSolveResult {
                                        solved: true,
                                        censored: false,
                                        recovered_log: Some(cand),
                                        online_ops: f.ops(),
                                        online_ns: t0.elapsed().as_nanos() as u64,
                                        steps_or_checks: checks,
                                        dp_hits: 1,
                                        restarts: attempt as u32,
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    TargetSolveResult {
        solved: false,
        censored: true,
        recovered_log: None,
        online_ops: f.ops(),
        online_ns: t0.elapsed().as_nanos() as u64,
        steps_or_checks: checks,
        dp_hits: 0,
        restarts: max_attempts as u32,
    }
}

// ── Arm R_cold: Automorphism-Aware Pollard Rho (r = 32) ────────────────────

#[inline(always)]
fn hash_point_u64(pt: Point) -> u64 {
    let mut z = if pt.inf { 0u64 } else { pt.x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ pt.y };
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn run_r_cold(curve: &Curve, target_q: Point, seed: u64, max_steps: u64) -> TargetSolveResult {
    let t0 = Instant::now();
    let mut f = CountedField::new(curve.p);
    let mut rng = SplitMix64::new(seed);

    // Precompute r = 32 step points S_j = [u_j]G + [v_j]Q.
    let mut u_step = [0u64; RHO_BUCKETS];
    let mut v_step = [0u64; RHO_BUCKETS];
    let mut s_pts = [Point::INF; RHO_BUCKETS];
    for j in 0..RHO_BUCKETS {
        let u = 1 + rng.gen_range(curve.n - 1);
        let v = 1 + rng.gen_range(curve.n - 1);
        u_step[j] = u;
        v_step[j] = v;
        let ug = curve.scalar_mul(&mut f, curve.g, u);
        let vq = curve.scalar_mul(&mut f, target_q, v);
        s_pts[j] = curve.add(&mut f, ug, vq);
    }

    let dp_bits = ((64 - curve.n.leading_zeros()) / 4).saturating_sub(1).max(1);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_walk_len = (1u64 << (dp_bits + 4)).max(64);
    let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut steps = 0u64;
    let max_restarts = (max_steps.min(u32::MAX as u64) as u32).max(1);
    let mut restarts = 0u32;

    while steps < max_steps && restarts < max_restarts {
        let mut a = 1 + rng.gen_range(curve.n - 1);
        let mut b = 1 + rng.gen_range(curve.n - 1);
        let ag = curve.scalar_mul(&mut f, curve.g, a);
        let bq = curve.scalar_mul(&mut f, target_q, b);
        let mut x = curve.add(&mut f, ag, bq);
        // Canonicalize onto Aut-orbit.
        let (xc, eig_from_canon) = curve.canonical_orbit(&mut f, x);
        let to_canon = mod_inv_u64(eig_from_canon, curve.n).unwrap();
        x = xc;
        a = mod_mul_u64(a, to_canon, curve.n);
        b = mod_mul_u64(b, to_canon, curve.n);

        let mut walk_steps = 0u64;
        while walk_steps < max_walk_len && steps < max_steps {
            let h = hash_point_u64(x);
            if (h & dp_mask) == 0 && !x.inf {
                if let Some(&(a0, b0)) = dp_table.get(&x.x) {
                    if b0 != b {
                        let num = (a + curve.n - a0) % curve.n;
                        let den = (b0 + curve.n - b) % curve.n;
                        if let Some(inv_den) = mod_inv_u64(den, curve.n) {
                            let cand = mod_mul_u64(num, inv_den, curve.n);
                            if curve.scalar_mul(&mut f, curve.g, cand) == target_q {
                                return TargetSolveResult {
                                    solved: true,
                                    censored: false,
                                    recovered_log: Some(cand),
                                    online_ops: f.ops(),
                                    online_ns: t0.elapsed().as_nanos() as u64,
                                    steps_or_checks: steps,
                                    dp_hits: 1,
                                    restarts,
                                };
                            }
                        }
                    }
                    // Fruitless collision: restart walk.
                    restarts += 1;
                    break;
                } else {
                    dp_table.insert(x.x, (a, b));
                }
            }
            let bucket = ((h >> dp_bits) as usize) & (RHO_BUCKETS - 1);
            x = curve.add(&mut f, x, s_pts[bucket]);
            a = (a + u_step[bucket]) % curve.n;
            b = (b + v_step[bucket]) % curve.n;
            // Fold back to canonical Aut-orbit representative.
            if !x.inf {
                let (xc, eig_from_canon) = curve.canonical_orbit(&mut f, x);
                let to_canon = mod_inv_u64(eig_from_canon, curve.n).unwrap();
                x = xc;
                a = mod_mul_u64(a, to_canon, curve.n);
                b = mod_mul_u64(b, to_canon, curve.n);
            }
            steps += 1;
            walk_steps += 1;
        }
        restarts += 1;
    }

    TargetSolveResult {
        solved: false,
        censored: true,
        recovered_log: None,
        online_ops: f.ops(),
        online_ns: t0.elapsed().as_nanos() as u64,
        steps_or_checks: steps,
        dp_hits: 0,
        restarts,
    }
}

// ── Arm R_precomp: Equal-Memory Bernstein-Lange Precomputed-Table Rho ──────

#[derive(Clone, Debug)]
struct PrecompRhoTable {
    dp_bits: u32,
    step_s: [u64; RHO_BUCKETS],
    step_pts: [Point; RHO_BUCKETS],
    entries: HashMap<(u8, u64, u64), u64>,
    offline_ops: OpCounts,
    offline_ns: u64,
    offline_steps: u64,
    duplicate_dps: u64,
    peak_table_bytes: usize,
}

#[inline(always)]
fn precomp_key(pt: Point) -> (u8, u64, u64) {
    if pt.inf {
        (0, 0, 0)
    } else {
        (1, pt.x, pt.y)
    }
}

#[inline(always)]
fn precomp_hash(k: (u8, u64, u64)) -> u64 {
    let mut z = (k.0 as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
        ^ k.1.wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ k.2.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[inline(always)]
fn precomp_is_dp(k: (u8, u64, u64), dp_bits: u32) -> bool {
    if dp_bits == 0 {
        return true;
    }
    let mask = (1u64 << dp_bits) - 1;
    (precomp_hash(k) & mask) == 0
}

#[inline(always)]
fn precomp_bucket(k: (u8, u64, u64), dp_bits: u32) -> usize {
    let h = precomp_hash(k);
    ((h >> dp_bits.min(63)) as usize) & (RHO_BUCKETS - 1)
}

fn choose_precomp_dp_bits(n: u64, max_entries: usize) -> u32 {
    if max_entries == 0 {
        return 0;
    }
    let denom = 4u64.saturating_mul(max_entries as u64);
    if n <= denom {
        return 0;
    }
    let ratio = n / denom;
    (63 - ratio.leading_zeros()).min(16)
}

fn run_r_precomp_offline(curve: &Curve, max_entries: usize, seed: u64) -> PrecompRhoTable {
    let t0 = Instant::now();
    let mut f = CountedField::new(curve.p);
    let dp_bits = choose_precomp_dp_bits(curve.n, max_entries);

    let mut step_rng = SplitMix64::new(seed ^ 0x9E37_79B9_7F4A_7C15);
    let mut step_s = [0u64; RHO_BUCKETS];
    let mut step_pts = [Point::INF; RHO_BUCKETS];
    for j in 0..RHO_BUCKETS {
        let s = 1 + step_rng.gen_range(curve.n - 1);
        step_s[j] = s;
        step_pts[j] = curve.scalar_mul(&mut f, curve.g, s);
    }

    let mut rng = SplitMix64::new(seed ^ 0xA076_1D64_78BD_642F);
    let mut entries: HashMap<(u8, u64, u64), u64> = HashMap::with_capacity(max_entries);
    let expected_walk = 1u64 << dp_bits;
    let max_walk_steps = (expected_walk * 16).max(64);
    let max_offline_steps = (max_entries as u64).saturating_mul(expected_walk).saturating_mul(8).max(512);
    let mut offline_steps = 0u64;
    let mut duplicate_dps = 0u64;

    let max_walks = (max_entries as u64).saturating_mul(16).max(512);
    let mut walks = 0u64;

    'walks: while offline_steps < max_offline_steps && entries.len() < max_entries && walks < max_walks {
        walks += 1;
        let a0 = rng.gen_range(curve.n);
        let mut x = curve.scalar_mul(&mut f, curve.g, a0);
        let mut a = a0;
        let mut w_steps = 0u64;
        loop {
            let k = precomp_key(x);
            if precomp_is_dp(k, dp_bits) {
                if let std::collections::hash_map::Entry::Vacant(e) = entries.entry(k) {
                    e.insert(a);
                } else {
                    duplicate_dps += 1;
                }
                break;
            }
            if w_steps >= max_walk_steps {
                break;
            }
            if offline_steps >= max_offline_steps {
                break 'walks;
            }
            let j = precomp_bucket(k, dp_bits);
            x = curve.add(&mut f, x, step_pts[j]);
            a = (a + step_s[j]) % curve.n;
            w_steps += 1;
            offline_steps += 1;
        }
    }

    let peak_table_bytes = entries.len() * 32;
    PrecompRhoTable {
        dp_bits,
        step_s,
        step_pts,
        entries,
        offline_ops: f.ops(),
        offline_ns: t0.elapsed().as_nanos() as u64,
        offline_steps,
        duplicate_dps,
        peak_table_bytes,
    }
}

fn run_r_precomp_online(
    curve: &Curve,
    table: &PrecompRhoTable,
    target_q: Point,
    seed: u64,
    max_online_steps: u64,
) -> TargetSolveResult {
    let t0 = Instant::now();
    let mut f = CountedField::new(curve.p);
    if table.entries.is_empty() {
        return TargetSolveResult {
            solved: false,
            censored: true,
            recovered_log: None,
            online_ops: f.ops(),
            online_ns: t0.elapsed().as_nanos() as u64,
            steps_or_checks: 0,
            dp_hits: 0,
            restarts: 0,
        };
    }

    let mut rng = SplitMix64::new(seed ^ 0x2545_F491_4F6C_DD1D);
    let expected_walk = 1u64 << table.dp_bits;
    let max_walk_steps = (expected_walk * 16).max(64);
    let mut total_steps = 0u64;
    let mut dp_hits = 0u64;
    let max_restarts = (max_online_steps.min(u32::MAX as u64) as u32).max(1);
    let mut attempt = 0u32;

    while total_steps < max_online_steps && attempt < max_restarts {
        let (mut x, mut c) = if attempt == 0 {
            (target_q, 0u64)
        } else {
            let c0 = 1 + rng.gen_range(curve.n - 1);
            let c0g = curve.scalar_mul(&mut f, curve.g, c0);
            (curve.add(&mut f, target_q, c0g), c0)
        };
        let mut w_steps = 0u64;
        loop {
            let k = precomp_key(x);
            if precomp_is_dp(k, table.dp_bits) {
                if let Some(&stored_a) = table.entries.get(&k) {
                    dp_hits += 1;
                    let cand = (stored_a + curve.n - c) % curve.n;
                    if curve.scalar_mul(&mut f, curve.g, cand) == target_q {
                        return TargetSolveResult {
                            solved: true,
                            censored: false,
                            recovered_log: Some(cand),
                            online_ops: f.ops(),
                            online_ns: t0.elapsed().as_nanos() as u64,
                            steps_or_checks: total_steps,
                            dp_hits,
                            restarts: attempt,
                        };
                    }
                }
                break; // DP miss (or wrong log): restart from fresh offset.
            }
            if w_steps >= max_walk_steps || total_steps >= max_online_steps {
                break;
            }
            let j = precomp_bucket(k, table.dp_bits);
            x = curve.add(&mut f, x, table.step_pts[j]);
            c = (c + table.step_s[j]) % curve.n;
            w_steps += 1;
            total_steps += 1;
        }
        attempt += 1;
    }

    TargetSolveResult {
        solved: false,
        censored: true,
        recovered_log: None,
        online_ops: f.ops(),
        online_ns: t0.elapsed().as_nanos() as u64,
        steps_or_checks: total_steps,
        dp_hits,
        restarts: attempt,
    }
}

// ── Experiment Records & Cluster Bootstrap ─────────────────────────────────

#[derive(Clone, Debug, Serialize, Deserialize)]
struct CurveArmRecord {
    bits: u32,
    family: String,
    p: u64,
    n: u64,
    arm: String,
    m_orbits: usize,
    rank: usize,
    pivot_cert_ok: bool,
    point_cert_ok: bool,
    peak_table_entries: usize,
    peak_table_bytes: usize,
    offline_ops: OpCounts,
    offline_fop: f64,
    offline_ns: u64,
    solved_count: usize,
    censored_count: usize,
    online_fops: Vec<f64>,
    online_ns: Vec<u64>,
    target_logs_digest: String,
}

#[derive(Clone, Debug)]
struct RungComparison {
    bits: u32,
    baseline: String,
    k: usize,
    gmean_fop_ratio: f64,
    ci95_lo: f64,
    ci95_hi: f64,
    gmean_ns_ratio: f64,
}

fn amort_fop(rec: &CurveArmRecord, target_idx: usize, k: usize) -> f64 {
    rec.offline_fop / (k as f64) + rec.online_fops[target_idx]
}

fn amort_ns(rec: &CurveArmRecord, target_idx: usize, k: usize) -> f64 {
    (rec.offline_ns as f64) / (k as f64) + (rec.online_ns[target_idx] as f64)
}

fn cluster_bootstrap_ratio(
    c1_recs: &[&CurveArmRecord],
    base_recs: &[&CurveArmRecord],
    k: usize,
    seed: u64,
) -> (f64, f64, f64, f64) {
    assert_eq!(c1_recs.len(), base_recs.len());
    let n_curves = c1_recs.len();
    let mut sum_log_fop = 0.0f64;
    let mut sum_log_ns = 0.0f64;
    let mut count = 0usize;
    for c in 0..n_curves {
        let nt = c1_recs[c].online_fops.len().min(base_recs[c].online_fops.len());
        for t in 0..nt {
            let r_f = amort_fop(c1_recs[c], t, k) / amort_fop(base_recs[c], t, k).max(1.0);
            let r_n = amort_ns(c1_recs[c], t, k) / amort_ns(base_recs[c], t, k).max(1.0);
            sum_log_fop += r_f.ln();
            sum_log_ns += r_n.ln();
            count += 1;
        }
    }
    let point_fop = (sum_log_fop / (count.max(1) as f64)).exp();
    let point_ns = (sum_log_ns / (count.max(1) as f64)).exp();

    let mut rng = SplitMix64::new(seed);
    let mut boot = Vec::with_capacity(BOOTSTRAP_RESAMPLES);
    for _ in 0..BOOTSTRAP_RESAMPLES {
        let mut acc = 0.0f64;
        let mut cnt = 0usize;
        for _ in 0..n_curves {
            let c = rng.gen_range(n_curves as u64) as usize;
            let nt = c1_recs[c].online_fops.len().min(base_recs[c].online_fops.len());
            for _ in 0..nt {
                let t = rng.gen_range(nt as u64) as usize;
                let r_f = amort_fop(c1_recs[c], t, k) / amort_fop(base_recs[c], t, k).max(1.0);
                acc += r_f.ln();
                cnt += 1;
            }
        }
        boot.push((acc / (cnt.max(1) as f64)).exp());
    }
    boot.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let lo = boot[(BOOTSTRAP_RESAMPLES as f64 * 0.025) as usize];
    let hi = boot[(BOOTSTRAP_RESAMPLES as f64 * 0.975) as usize];
    (point_fop, lo, hi, point_ns)
}

fn digest_logs(logs: &[Option<u64>]) -> String {
    let mut h = Sha256::new();
    for l in logs {
        match l {
            Some(v) => h.update(v.to_be_bytes()),
            None => h.update([0xFFu8; 8]),
        }
    }
    let d = h.finalize();
    hex::encode(&d[..8])
}

fn run_single_curve(bits: u32, kind: CurveKind, n_targets: usize) -> Vec<CurveArmRecord> {
    let cell = format!("b{}-{}", bits, kind.as_str());
    let curve_seed = derive_seed("curve", &cell, 0);
    let curve = generate_curve(bits, kind, curve_seed);

    // Evaluator-custody natural arbitrary targets (distinct, out-of-base).
    let mut setup_f = CountedField::new(curve.p);
    let mut target_scalars = Vec::with_capacity(n_targets);
    let mut target_points = Vec::with_capacity(n_targets);
    let mut used_d = HashSet::new();
    for t in 0..n_targets {
        let mut rng = SplitMix64::new(derive_seed("targets", &cell, t));
        let d = loop {
            let cand = 2 + rng.gen_range(curve.n - 3);
            if used_d.insert(cand) {
                break cand;
            }
        };
        target_scalars.push(d);
        target_points.push(curve.scalar_mul(&mut setup_f, curve.g, d));
    }

    // 1. Run C1_cyc first to establish equal-memory parity W = peak_table_entries.
    let c1_fb_seed = derive_seed("factor_base", &format!("{cell}-C1_cyc"), 0);
    let c1_sw_seed = derive_seed("relation_sweep", &format!("{cell}-C1_cyc"), 0);
    let c1_off = run_c1_cyc_offline(&curve, c1_fb_seed, c1_sw_seed);
    let w_parity = c1_off.peak_table_entries;

    let mut c1_fops = Vec::with_capacity(n_targets);
    let mut c1_ns = Vec::with_capacity(n_targets);
    let mut c1_logs = Vec::with_capacity(n_targets);
    let mut c1_solved = 0usize;
    let mut c1_censored = 0usize;
    for (t, &q) in target_points.iter().enumerate() {
        let res = run_c1_cyc_online(&curve, &c1_off, q, derive_seed("descent", &format!("{cell}-C1_cyc"), t));
        if res.solved {
            assert_eq!(res.recovered_log, Some(target_scalars[t]));
            c1_solved += 1;
        } else {
            c1_censored += 1;
        }
        c1_fops.push(res.online_ops.fop());
        c1_ns.push(res.online_ns);
        c1_logs.push(res.recovered_log);
    }

    // 2. Run B0 (optimal-base pair-table IC, modulo indexing, no 1LP).
    let b0_fb_seed = derive_seed("factor_base", &format!("{cell}-B0"), 0);
    let b0_sw_seed = derive_seed("relation_sweep", &format!("{cell}-B0"), 0);
    let b0_off = run_b0_offline(&curve, b0_fb_seed, b0_sw_seed);

    let mut b0_fops = Vec::with_capacity(n_targets);
    let mut b0_ns = Vec::with_capacity(n_targets);
    let mut b0_logs = Vec::with_capacity(n_targets);
    let mut b0_solved = 0usize;
    let mut b0_censored = 0usize;
    for (t, &q) in target_points.iter().enumerate() {
        let res = run_b0_online(&curve, &b0_off, q, derive_seed("descent", &format!("{cell}-B0"), t));
        if res.solved {
            assert_eq!(res.recovered_log, Some(target_scalars[t]));
            b0_solved += 1;
        } else {
            b0_censored += 1;
        }
        b0_fops.push(res.online_ops.fop());
        b0_ns.push(res.online_ns);
        b0_logs.push(res.recovered_log);
    }

    // 3. Run R_cold (cold automorphism-aware Pollard rho).
    let rho_cap = ((curve.n as f64).sqrt() * 32.0) as u64 + 1024;
    let mut rc_fops = Vec::with_capacity(n_targets);
    let mut rc_ns = Vec::with_capacity(n_targets);
    let mut rc_logs = Vec::with_capacity(n_targets);
    let mut rc_solved = 0usize;
    let mut rc_censored = 0usize;
    for (t, &q) in target_points.iter().enumerate() {
        let res = run_r_cold(&curve, q, derive_seed("rho_cold", &cell, t), rho_cap);
        if res.solved {
            assert_eq!(res.recovered_log, Some(target_scalars[t]));
            rc_solved += 1;
        } else {
            rc_censored += 1;
        }
        rc_fops.push(res.online_ops.fop());
        rc_ns.push(res.online_ns);
        rc_logs.push(res.recovered_log);
    }

    // 4. Run R_precomp (equal-memory Bernstein-Lange precomputed-table rho with max_entries = W).
    let rp_off_seed = derive_seed("rho_precomp_offline", &cell, 0);
    let rp_table = run_r_precomp_offline(&curve, w_parity, rp_off_seed);
    let rp_online_cap = 16 * (curve.n / (w_parity as u64).max(1)).max(64);
    let mut rp_fops = Vec::with_capacity(n_targets);
    let mut rp_ns = Vec::with_capacity(n_targets);
    let mut rp_logs = Vec::with_capacity(n_targets);
    let mut rp_solved = 0usize;
    let mut rp_censored = 0usize;
    for (t, &q) in target_points.iter().enumerate() {
        let res = run_r_precomp_online(
            &curve,
            &rp_table,
            q,
            derive_seed("rho_precomp_online", &cell, t),
            rp_online_cap,
        );
        if res.solved {
            assert_eq!(res.recovered_log, Some(target_scalars[t]));
            rp_solved += 1;
        } else {
            rp_censored += 1;
        }
        rp_fops.push(res.online_ops.fop());
        rp_ns.push(res.online_ns);
        rp_logs.push(res.recovered_log);
    }

    vec![
        CurveArmRecord {
            bits,
            family: kind.as_str().to_string(),
            p: curve.p,
            n: curve.n,
            arm: "B0".to_string(),
            m_orbits: b0_off.fb.reps.len(),
            rank: b0_off.la.rank,
            pivot_cert_ok: b0_off.la.pivot_cert_ok,
            point_cert_ok: b0_off.la.point_cert_ok,
            peak_table_entries: b0_off.peak_table_entries,
            peak_table_bytes: b0_off.peak_table_bytes,
            offline_ops: b0_off.offline_ops,
            offline_fop: b0_off.offline_ops.fop(),
            offline_ns: b0_off.offline_ns,
            solved_count: b0_solved,
            censored_count: b0_censored,
            online_fops: b0_fops,
            online_ns: b0_ns,
            target_logs_digest: digest_logs(&b0_logs),
        },
        CurveArmRecord {
            bits,
            family: kind.as_str().to_string(),
            p: curve.p,
            n: curve.n,
            arm: "C1_cyc".to_string(),
            m_orbits: c1_off.fb.reps.len(),
            rank: c1_off.la.rank,
            pivot_cert_ok: c1_off.la.pivot_cert_ok,
            point_cert_ok: c1_off.la.point_cert_ok,
            peak_table_entries: c1_off.peak_table_entries,
            peak_table_bytes: c1_off.peak_table_bytes,
            offline_ops: c1_off.offline_ops,
            offline_fop: c1_off.offline_ops.fop(),
            offline_ns: c1_off.offline_ns,
            solved_count: c1_solved,
            censored_count: c1_censored,
            online_fops: c1_fops,
            online_ns: c1_ns,
            target_logs_digest: digest_logs(&c1_logs),
        },
        CurveArmRecord {
            bits,
            family: kind.as_str().to_string(),
            p: curve.p,
            n: curve.n,
            arm: "R_cold".to_string(),
            m_orbits: 0,
            rank: 0,
            pivot_cert_ok: true,
            point_cert_ok: true,
            peak_table_entries: 0,
            peak_table_bytes: 0,
            offline_ops: OpCounts::default(),
            offline_fop: 0.0,
            offline_ns: 0,
            solved_count: rc_solved,
            censored_count: rc_censored,
            online_fops: rc_fops,
            online_ns: rc_ns,
            target_logs_digest: digest_logs(&rc_logs),
        },
        CurveArmRecord {
            bits,
            family: kind.as_str().to_string(),
            p: curve.p,
            n: curve.n,
            arm: "R_precomp".to_string(),
            m_orbits: 0,
            rank: 0,
            pivot_cert_ok: true,
            point_cert_ok: true,
            peak_table_entries: rp_table.entries.len(),
            peak_table_bytes: rp_table.peak_table_bytes,
            offline_ops: rp_table.offline_ops,
            offline_fop: rp_table.offline_ops.fop(),
            offline_ns: rp_table.offline_ns,
            solved_count: rp_solved,
            censored_count: rp_censored,
            online_fops: rp_fops,
            online_ns: rp_ns,
            target_logs_digest: digest_logs(&rp_logs),
        },
    ]
}

fn deterministic_replay_digest(records: &[CurveArmRecord]) -> String {
    let mut h = Sha256::new();
    for r in records {
        let line = format!(
            "{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{:.2}|{}|{}|{}\n",
            r.bits,
            r.family,
            r.p,
            r.n,
            r.arm,
            r.m_orbits,
            r.rank,
            r.peak_table_entries,
            r.offline_ops.mul,
            r.offline_ops.inv,
            r.offline_fop,
            r.solved_count,
            r.censored_count,
            r.target_logs_digest,
        );
        h.update(line.as_bytes());
        for &fop in &r.online_fops {
            h.update(format!("{fop:.2},").as_bytes());
        }
    }
    hex::encode(h.finalize())
}

fn run_ladder_records() -> Vec<CurveArmRecord> {
    let mut all = Vec::new();
    for &bits in &LADDER_BITS {
        for kind in [CurveKind::Generic, CurveKind::J1728, CurveKind::J0] {
            let mut recs = run_single_curve(bits, kind, TARGETS_PER_CURVE);
            all.append(&mut recs);
        }
    }
    all
}

fn print_summary(records: &[CurveArmRecord]) {
    println!("=== PER-RUNG ARM SUMMARY (mean across 3 families x 10 targets) ===");
    println!(
        "{:<4} {:<10} {:>6} {:>7} {:>11} {:>10} {:>10} {:>10} {:>10} {:>6}",
        "bits", "arm", "W_avg", "solved", "off_FOP", "K=1_FOP", "K=10_FOP", "K=100_FOP", "K=1000_FOP", "cens"
    );
    for &bits in &LADDER_BITS {
        for arm in ["B0", "C1_cyc", "R_cold", "R_precomp"] {
            let sub: Vec<&CurveArmRecord> = records.iter().filter(|r| r.bits == bits && r.arm == arm).collect();
            let w_avg = sub.iter().map(|r| r.peak_table_entries as f64).sum::<f64>() / (sub.len() as f64);
            let solved: usize = sub.iter().map(|r| r.solved_count).sum();
            let cens: usize = sub.iter().map(|r| r.censored_count).sum();
            let off_avg = sub.iter().map(|r| r.offline_fop).sum::<f64>() / (sub.len() as f64);
            let mut k_avgs = [0.0f64; 4];
            for (ki, &k) in AMORTIZATION_KS.iter().enumerate() {
                let mut sum = 0.0;
                let mut cnt = 0usize;
                for r in &sub {
                    for t in 0..r.online_fops.len() {
                        sum += amort_fop(r, t, k);
                        cnt += 1;
                    }
                }
                k_avgs[ki] = sum / (cnt.max(1) as f64);
            }
            println!(
                "{:<4} {:<10} {:>6.0} {:>7} {:>11.0} {:>10.0} {:>10.0} {:>10.0} {:>10.0} {:>6}",
                bits, arm, w_avg, solved, off_avg, k_avgs[0], k_avgs[1], k_avgs[2], k_avgs[3], cens
            );
        }
    }

    println!("\n=== CLUSTER-BOOTSTRAP 95% CI: FOP(C1_cyc, K) / FOP(baseline, K) (< 1.0 favors C1_cyc) ===");
    println!(
        "{:<4} {:<10} {:>5} {:>10} {:>21} {:>10}",
        "bits", "baseline", "K", "gmean_FOP", "95% CI", "gmean_ns"
    );
    let mut comps = Vec::new();
    for &bits in &LADDER_BITS {
        let c1: Vec<&CurveArmRecord> = records.iter().filter(|r| r.bits == bits && r.arm == "C1_cyc").collect();
        for base_name in ["B0", "R_cold", "R_precomp"] {
            let base: Vec<&CurveArmRecord> = records.iter().filter(|r| r.bits == bits && r.arm == base_name).collect();
            for &k in &AMORTIZATION_KS {
                let bseed = derive_seed("bootstrap", &format!("b{bits}-{base_name}-K{k}"), 0);
                let (gm, lo, hi, gm_ns) = cluster_bootstrap_ratio(&c1, &base, k, bseed);
                comps.push(RungComparison {
                    bits,
                    baseline: base_name.to_string(),
                    k,
                    gmean_fop_ratio: gm,
                    ci95_lo: lo,
                    ci95_hi: hi,
                    gmean_ns_ratio: gm_ns,
                });
                println!(
                    "{:<4} {:<10} {:>5} {:>10.3} [{:>8.3}, {:>8.3}] {:>10.3}",
                    bits, base_name, k, gm, lo, hi, gm_ns
                );
            }
        }
    }
    let _ = comps;
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("Usage: {} <ladder --out FILE | replay --in FILE>", args[0]);
        std::process::exit(1);
    }
    match args[1].as_str() {
        "ladder" => {
            let out_path = args
                .windows(2)
                .find(|w| w[0] == "--out")
                .map(|w| w[1].clone())
                .unwrap_or_else(|| "research/cyclic_1lp_vs_precomputed_rho_20261221/results-ladder.jsonl".to_string());
            let records = run_ladder_records();
            let digest = deterministic_replay_digest(&records);
            let mut file = File::create(&out_path).expect("create output jsonl");
            for r in &records {
                let line = serde_json::to_string(r).expect("serialize record");
                writeln!(file, "{line}").expect("write record");
            }
            print_summary(&records);
            println!("\nREPLAY_DIGEST={digest}");
            println!("RECORDS_WRITTEN={} PATH={out_path}", records.len());
        }
        "replay" => {
            let in_path = args
                .windows(2)
                .find(|w| w[0] == "--in")
                .map(|w| w[1].clone())
                .unwrap_or_else(|| "research/cyclic_1lp_vs_precomputed_rho_20261221/results-ladder.jsonl".to_string());
            let file = File::open(&in_path).expect("open recorded jsonl");
            let recorded: Vec<CurveArmRecord> = BufReader::new(file)
                .lines()
                .map(|l| serde_json::from_str(&l.expect("read line")).expect("parse record"))
                .collect();
            let replayed = run_ladder_records();
            let d_rec = deterministic_replay_digest(&recorded);
            let d_rep = deterministic_replay_digest(&replayed);
            assert_eq!(recorded.len(), replayed.len(), "record count mismatch");
            assert_eq!(d_rec, d_rep, "BIT-EXACT REPLAY MISMATCH: recorded={d_rec} replayed={d_rep}");
            println!("REPLAY_OK BIT_EXACT=true RECORDS={} DIGEST={d_rep}", replayed.len());
        }
        other => {
            eprintln!("Unknown subcommand: {other}");
            std::process::exit(1);
        }
    }
}

// ── Comprehensive Unit Tests ───────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn guarded_cyclic_index_matches_modulo_across_boundaries() {
        for m in 1..=300usize {
            for rep_off in [0, 1, m / 2, m - 1] {
                for start in [0, 1, m / 2, m - 1] {
                    let len = SWEEP_BLOCK.min(m - start);
                    for i in [0, 1, len / 2, len - 1].into_iter().filter(|&i| i < len) {
                        let j = rep_off + start + i;
                        assert!(j < 2 * m);
                        assert_eq!(cyclic_index(j, m), j % m, "m={m} j={j}");
                    }
                }
            }
        }
    }

    #[test]
    fn one_lp_merging_and_self_cancellation_detection() {
        let n = 1009u64;
        // Exact non-trivial merge of two partials on different orbits.
        let rel = Relation::canonicalize(vec![(3, 5), (7, n - 2)], 19, n).expect("valid relation");
        assert_eq!(rel.terms.len(), 2);
        assert_eq!(rel.terms[0].1, 1);

        // Self-cancellation: same orbit with opposite coefficients mod N must return None.
        let cancelled = Relation::canonicalize(vec![(4, 17), (4, n - 17)], 0, n);
        assert!(cancelled.is_none(), "self-cancelling 1LP merge must be rejected");

        // Duplicate unit-scaled relation normalizes identically.
        let rel_scaled = Relation::canonicalize(vec![(3, (5 * 13) % n), (7, ((n - 2) * 13) % n)], (19 * 13) % n, n).unwrap();
        assert_eq!(rel, rel_scaled, "unit-scaled relation must canonicalize identically");

        // End-to-end C1_cyc on a b=12 curve produces verified LA certificates and LP merges.
        let curve = generate_curve(12, CurveKind::J0, derive_seed("curve", "test-lp", 0));
        let off = run_c1_cyc_offline(&curve, 101, 202);
        assert!(off.la.pivot_cert_ok, "pivot certificate failed");
        assert!(off.la.point_cert_ok, "point certificate failed");
        assert_eq!(off.la.rank, off.fb.reps.len(), "expected full rank on b=12");
        assert!(off.lp_merges > 0, "expected at least one 1LP merge");
    }

    #[test]
    fn precomp_rho_offline_online_hit_accounting_and_wrong_log_rejection() {
        let curve = generate_curve(12, CurveKind::Generic, derive_seed("curve", "test-precomp", 0));
        let mut f = CountedField::new(curve.p);

        // Empty table must refuse cleanly with censored = true.
        let empty = PrecompRhoTable {
            dp_bits: 2,
            step_s: [1; RHO_BUCKETS],
            step_pts: [curve.g; RHO_BUCKETS],
            entries: HashMap::new(),
            offline_ops: OpCounts::default(),
            offline_ns: 0,
            offline_steps: 0,
            duplicate_dps: 0,
            peak_table_bytes: 0,
        };
        let target = curve.scalar_mul(&mut f, curve.g, 42);
        let rep_empty = run_r_precomp_online(&curve, &empty, target, 7, 100);
        assert!(!rep_empty.solved && rep_empty.censored);

        // Lying table (wrong scalar at dp_bits=0) must be rejected by [l_Q]G == Q verifier.
        let mut bad_entries = HashMap::new();
        bad_entries.insert(precomp_key(target), 999_999 % curve.n);
        let lying = PrecompRhoTable {
            dp_bits: 0,
            step_s: [1; RHO_BUCKETS],
            step_pts: [curve.g; RHO_BUCKETS],
            entries: bad_entries,
            offline_ops: OpCounts::default(),
            offline_ns: 0,
            offline_steps: 0,
            duplicate_dps: 0,
            peak_table_bytes: 32,
        };
        let rep_lying = run_r_precomp_online(&curve, &lying, target, 9, 10);
        assert!(!rep_lying.solved, "wrong stored log must not verify");

        // Honest precomputation recovers planted targets with verified [l_Q]G == Q.
        let table = run_r_precomp_offline(&curve, 128, 333);
        assert!(!table.entries.is_empty());
        assert!(table.entries.len() <= 128);
        for (&k, &scalar) in &table.entries {
            let pt = curve.scalar_mul(&mut f, curve.g, scalar);
            assert_eq!(precomp_key(pt), k);
            assert!(precomp_is_dp(k, table.dp_bits));
        }
        for d in [3u64, 19, 127, 500] {
            let q = curve.scalar_mul(&mut f, curve.g, d % curve.n);
            let res = run_r_precomp_online(&curve, &table, q, 1000 + d, 20_000);
            assert!(res.solved, "honest precomp table missed target d={d}");
            assert_eq!(res.recovered_log, Some(d % curve.n));
            assert!(res.dp_hits >= 1);
        }
    }

    #[test]
    fn exceptional_branches_2_torsion_repeated_abscissae_and_censoring() {
        // Curve with a 2-torsion point: y^2 = x^3 - x over F_101 (x=0, y=0 is 2-torsion).
        let mut f = CountedField::new(101);
        let curve_2t = Curve {
            kind: CurveKind::J1728,
            p: 101,
            a: 100,
            b: 0,
            n: 100,
            cofactor: 2,
            g: Point::affine(0, 0),
            aut: vec![AutElem { cx: 1, cy: 1, eig: 1 }],
        };
        let t2 = Point::affine(0, 0);
        assert!(curve_2t.is_on_curve(&mut f, t2));
        assert!(curve_2t.double(&mut f, t2).inf, "2 * (2-torsion) must be infinity");
        assert!(curve_2t.add(&mut f, t2, t2).inf, "T + T must be infinity");

        // Repeated abscissae P + (-P) = O and P + O = P.
        let curve = generate_curve(12, CurveKind::J1728, derive_seed("curve", "test-exc", 0));
        let mut fc = CountedField::new(curve.p);
        let neg_g = curve.neg(&mut fc, curve.g);
        assert!(curve.add(&mut fc, curve.g, neg_g).inf, "G + (-G) must be infinity");
        assert_eq!(curve.add(&mut fc, curve.g, Point::INF), curve.g);
        assert_eq!(curve.add(&mut fc, Point::INF, curve.g), curve.g);

        // Tight budget triggers explicit censoring (never panics or returns bogus log).
        let q = curve.scalar_mul(&mut fc, curve.g, 123);
        let cens = run_r_cold(&curve, q, 55, 1);
        assert!(cens.censored && !cens.solved && cens.recovered_log.is_none());
    }

    #[test]
    fn bit_exact_replay_determinism_on_b12_rung() {
        let r1 = run_single_curve(12, CurveKind::Generic, 4);
        let r2 = run_single_curve(12, CurveKind::Generic, 4);
        assert_eq!(deterministic_replay_digest(&r1), deterministic_replay_digest(&r2));
        for rec in &r1 {
            assert!(rec.pivot_cert_ok);
            assert!(rec.point_cert_ok);
            assert_eq!(rec.solved_count, 4, "arm {} missed target on b=12", rec.arm);
        }
    }
}
