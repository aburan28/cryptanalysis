#![forbid(unsafe_code)]

//! M5-MOLIEN-SLOPE (`research/prime_field_m5_molien_slope_20261221/native`):
//! Symmetry and monodromy-reduced Semaev F4 slope spectroscopy across
//! `generic`, `j0`, `j1728`, and `full_e2` curve families over prime fields
//! `F_p` with `p = 1 mod 48`, comparing unquotiented `point_level` against
//! `S_m`-symmetric `molien_sym` presentations in `msolve -v 2 -t 1`.

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

const ROOT_SEED_DEFAULT: u64 = 2026122105;
const PRIMES_DEFAULT: [u64; 3] = [769, 12289, 40897];
const ARITIES_M: [usize; 2] = [2, 3];
const BASE_SIZES_V: [usize; 4] = [6, 12, 18, 24];
const DEFAULT_MSOLVE: &str = "/home/adamburan/.local/bin/msolve";

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

// ---------------------------------------------------------------------------
// Deterministic PRNG (SplitMix64) and pure-Rust SHA-256
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn range(&mut self, upper_exclusive: u64) -> u64 {
        assert!(upper_exclusive > 0);
        self.next_u64() % upper_exclusive
    }
}

fn sha256_hex(data: &[u8]) -> String {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let bit_len = (data.len() as u64) * 8;
    let mut msg = data.to_vec();
    msg.push(0x80);
    while (msg.len() % 64) != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bit_len.to_be_bytes());
    for chunk in msg.as_chunks::<64>().0 {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([
                chunk[4 * i],
                chunk[4 * i + 1],
                chunk[4 * i + 2],
                chunk[4 * i + 3],
            ]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let (mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh) =
            (h[0], h[1], h[2], h[3], h[4], h[5], h[6], h[7]);
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let temp1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let temp2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(temp1);
            d = c;
            c = b;
            b = a;
            a = temp1.wrapping_add(temp2);
        }
        h[0] = h[0].wrapping_add(a);
        h[1] = h[1].wrapping_add(b);
        h[2] = h[2].wrapping_add(c);
        h[3] = h[3].wrapping_add(d);
        h[4] = h[4].wrapping_add(e);
        h[5] = h[5].wrapping_add(f);
        h[6] = h[6].wrapping_add(g);
        h[7] = h[7].wrapping_add(hh);
    }
    let mut out = String::with_capacity(64);
    for word in h {
        let _ = write!(out, "{word:08x}");
    }
    out
}

// ---------------------------------------------------------------------------
// Finite-field F_p arithmetic
// ---------------------------------------------------------------------------

#[inline]
fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = (a % p) + (b % p);
    if s >= p { s - p } else { s }
}

#[inline]
fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    let aa = a % p;
    let bb = b % p;
    if aa >= bb { aa - bb } else { aa + p - bb }
}

#[inline]
fn neg_mod(a: u64, p: u64) -> u64 {
    let aa = a % p;
    if aa == 0 { 0 } else { p - aa }
}

#[inline]
fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    (((a % p) as u128 * (b % p) as u128) % (p as u128)) as u64
}

fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

fn inv_mod(a: u64, p: u64) -> u64 {
    let aa = a % p;
    assert!(aa != 0, "division by zero mod {p}");
    pow_mod(aa, p - 2, p)
}

fn legendre(a: u64, p: u64) -> i32 {
    let aa = a % p;
    if aa == 0 {
        0
    } else if pow_mod(aa, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let aa = a % p;
    if aa == 0 {
        return Some(0);
    }
    if legendre(aa, p) != 1 {
        return None;
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(aa, q, p);
    let mut r = pow_mod(aa, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
            assert!(i < m);
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    let r_alt = neg_mod(r, p);
    Some(r.min(r_alt))
}

fn find_roots_of_unity_mod48(p: u64) -> (u64, u64, u64) {
    assert!((p - 1).is_multiple_of(48), "prime {p} is not 1 mod 48");
    let mut g = 2u64;
    let beta = loop {
        let b = pow_mod(g, (p - 1) / 3, p);
        if b != 1 {
            break b;
        }
        g += 1;
    };
    g = 2;
    let iota = loop {
        let i = pow_mod(g, (p - 1) / 4, p);
        if mul_mod(i, i, p) == p - 1 {
            break i;
        }
        g += 1;
    };
    g = 2;
    let zeta16 = loop {
        let z = pow_mod(g, (p - 1) / 16, p);
        if pow_mod(z, 8, p) == p - 1 {
            break z;
        }
        g += 1;
    };
    assert_eq!(pow_mod(beta, 3, p), 1);
    assert_eq!(add_mod(add_mod(1, beta, p), mul_mod(beta, beta, p), p), 0);
    assert_eq!(mul_mod(iota, iota, p), p - 1);
    assert_eq!(pow_mod(zeta16, 16, p), 1);
    (beta, iota, zeta16)
}

// ---------------------------------------------------------------------------
// Short-Weierstrass elliptic curves and the four curve strata
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Stratum {
    Generic,
    J0,
    J1728,
    FullE2,
}

impl Stratum {
    fn all() -> [Stratum; 4] {
        [Stratum::Generic, Stratum::J0, Stratum::J1728, Stratum::FullE2]
    }

    fn name(self) -> &'static str {
        match self {
            Stratum::Generic => "generic",
            Stratum::J0 => "j0",
            Stratum::J1728 => "j1728",
            Stratum::FullE2 => "full_e2",
        }
    }

    fn idx(self) -> u64 {
        match self {
            Stratum::Generic => 0,
            Stratum::J0 => 1,
            Stratum::J1728 => 2,
            Stratum::FullE2 => 3,
        }
    }

    fn gamma_order(self) -> usize {
        match self {
            Stratum::Generic => 1,
            Stratum::J0 => 3,
            Stratum::J1728 => 2,
            Stratum::FullE2 => 4,
        }
    }

    fn parse(s: &str) -> Option<Self> {
        match s {
            "generic" => Some(Stratum::Generic),
            "j0" => Some(Stratum::J0),
            "j1728" => Some(Stratum::J1728),
            "full_e2" => Some(Stratum::FullE2),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
struct E2Data {
    roots: [u64; 3],
    d: [u64; 3],
    orbit2: [u64; 2],
}

#[derive(Clone, Debug)]
struct CurveFixture {
    p: u64,
    stratum: Stratum,
    a: u64,
    b: u64,
    j_inv: u64,
    beta: u64,
    e2: Option<E2Data>,
    orbit2_for_e2: Option<[u64; 2]>,
    orbits_general: Vec<Vec<u64>>,
}

impl CurveFixture {
    fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    fn lift_x(&self, x: u64) -> Option<(u64, u64)> {
        let y = sqrt_mod(self.rhs(x), self.p)?;
        Some((x % self.p, y))
    }

    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
        }
    }

    fn ec_neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, neg_mod(y, self.p)),
        }
    }

    fn ec_add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = inv_mod(mul_mod(2, y1, self.p), self.p);
                    let lam = mul_mod(num, den, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = inv_mod(sub_mod(x2, x1, self.p), self.p);
                    let lam = mul_mod(num, den, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    fn base_of_size(&self, n: usize) -> Vec<u64> {
        assert!(BASE_SIZES_V.contains(&n), "unsupported |V| = {n}");
        let mut xs = Vec::with_capacity(n);
        match self.stratum {
            Stratum::Generic => {
                for orb in self.orbits_general.iter().take(n) {
                    xs.extend_from_slice(orb);
                }
            }
            Stratum::J0 => {
                for orb in self.orbits_general.iter().take(n / 3) {
                    xs.extend_from_slice(orb);
                }
            }
            Stratum::J1728 => {
                for orb in self.orbits_general.iter().take(n / 2) {
                    xs.extend_from_slice(orb);
                }
            }
            Stratum::FullE2 => {
                if n % 4 == 2 {
                    let o2 = self.orbit2_for_e2.expect("full_e2 orbit2");
                    xs.extend_from_slice(&o2);
                }
                let n_orbits4 = n / 4;
                for orb in self.orbits_general.iter().take(n_orbits4) {
                    xs.extend_from_slice(orb);
                }
            }
        }
        assert_eq!(xs.len(), n);
        xs
    }

    fn verify_gamma_invariance(&self, v: &[u64]) -> bool {
        let set: BTreeSet<u64> = v.iter().copied().collect();
        if set.len() != v.len() {
            return false;
        }
        for &x in v {
            let Some((_, y)) = self.lift_x(x) else {
                return false;
            };
            if y == 0 {
                return false;
            }
            match self.stratum {
                Stratum::Generic => {}
                Stratum::J0 => {
                    let bx = mul_mod(self.beta, x, self.p);
                    let b2x = mul_mod(self.beta, bx, self.p);
                    if !set.contains(&bx) || !set.contains(&b2x) {
                        return false;
                    }
                }
                Stratum::J1728 => {
                    let nx = neg_mod(x, self.p);
                    if !set.contains(&nx) {
                        return false;
                    }
                }
                Stratum::FullE2 => {
                    let e2 = self.e2.as_ref().expect("e2 data");
                    for i in 0..3 {
                        if x == e2.roots[i] {
                            return false;
                        }
                        let tx = add_mod(
                            e2.roots[i],
                            mul_mod(e2.d[i], inv_mod(sub_mod(x, e2.roots[i], self.p), self.p), self.p),
                            self.p,
                        );
                        if !set.contains(&tx) {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }
}

fn compute_j_invariant(a: u64, b: u64, p: u64) -> Option<u64> {
    let a3 = pow_mod(a, 3, p);
    let b2 = mul_mod(b, b, p);
    let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
    if disc == 0 {
        return None;
    }
    let num = mul_mod(1728 % p, mul_mod(4, a3, p), p);
    Some(mul_mod(num, inv_mod(disc, p), p))
}

fn cubic_has_fp_root(a: u64, b: u64, p: u64) -> bool {
    // Check gcd(X^p - X, X^3 + a X + b) in F_p[X] using 3-element remainder arithmetic!
    // Working mod f(X) = X^3 + a X + b: X^3 = -a X - b.
    let neg_a = neg_mod(a, p);
    let neg_b = neg_mod(b, p);
    let poly_mul_mod_cubic = |u: [u64; 3], v: [u64; 3]| -> [u64; 3] {
        let mut prod = [0u64; 5];
        for i in 0..3 {
            for j in 0..3 {
                prod[i + j] = add_mod(prod[i + j], mul_mod(u[i], v[j], p), p);
            }
        }
        for deg in (3..=4).rev() {
            let c = prod[deg];
            if c != 0 {
                prod[deg - 2] = add_mod(prod[deg - 2], mul_mod(c, neg_a, p), p);
                prod[deg - 3] = add_mod(prod[deg - 3], mul_mod(c, neg_b, p), p);
                prod[deg] = 0;
            }
        }
        [prod[0], prod[1], prod[2]]
    };
    let mut base = [0u64, 1, 0]; // X
    let mut acc = [1u64, 0, 0]; // 1
    let mut exp = p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = poly_mul_mod_cubic(acc, base);
        }
        base = poly_mul_mod_cubic(base, base);
        exp >>= 1;
    }
    // acc = X^p mod (X^3 + a X + b); subtract X
    let mut h = vec![acc[0], sub_mod(acc[1], 1, p), acc[2]];
    let mut f = vec![b % p, a % p, 0, 1];
    let trim = |v: &mut Vec<u64>| {
        while v.last() == Some(&0) {
            v.pop();
        }
    };
    trim(&mut h);
    while !h.is_empty() {
        let dh = h.len() - 1;
        let inv_lc = inv_mod(h[dh], p);
        while f.len() > dh && !f.is_empty() {
            let df = f.len() - 1;
            let coef = mul_mod(f[df], inv_lc, p);
            let shift = df - dh;
            for i in 0..=dh {
                f[shift + i] = sub_mod(f[shift + i], mul_mod(coef, h[i], p), p);
            }
            trim(&mut f);
        }
        std::mem::swap(&mut f, &mut h);
    }
    // f is gcd; degree >= 1 means at least one root in F_p
    f.len() > 1
}

fn build_curve_fixture(p: u64, stratum: Stratum, rng: &mut SplitMix64) -> CurveFixture {
    let (beta, _iota, _zeta16) = find_roots_of_unity_mod48(p);
    match stratum {
        Stratum::Generic => {
            let a = 3 % p;
            let start_b = 1 + rng.range(p - 1);
            let mut chosen_b = 0;
            let mut chosen_j = 0;
            for off in 0..(p - 1) {
                let b = 1 + ((start_b - 1 + off) % (p - 1));
                let Some(j) = compute_j_invariant(a, b, p) else {
                    continue;
                };
                if j == 0 || j == (1728 % p) {
                    continue;
                }
                if !cubic_has_fp_root(a, b, p) {
                    chosen_b = b;
                    chosen_j = j;
                    break;
                }
            }
            assert!(chosen_b != 0, "no generic curve found over F_{p}");
            let mut fix = CurveFixture {
                p,
                stratum,
                a,
                b: chosen_b,
                j_inv: chosen_j,
                beta,
                e2: None,
                orbit2_for_e2: None,
                orbits_general: Vec::new(),
            };
            let mut used = BTreeSet::new();
            let start_x = 1 + rng.range(p - 1);
            for off in 0..(p - 1) {
                let x = 1 + ((start_x - 1 + off) % (p - 1));
                if let Some((_, y)) = fix.lift_x(x) {
                    if y != 0 && used.insert(x) {
                        fix.orbits_general.push(vec![x]);
                        if fix.orbits_general.len() == 24 {
                            break;
                        }
                    }
                }
            }
            assert_eq!(fix.orbits_general.len(), 24);
            fix
        }
        Stratum::J0 => {
            let start_b = 1 + rng.range(p - 1);
            let mut chosen_b = 0;
            for off in 0..(p - 1) {
                let b = 1 + ((start_b - 1 + off) % (p - 1));
                if pow_mod(b, (p - 1) / 3, p) != 1 {
                    chosen_b = b;
                    break;
                }
            }
            assert!(chosen_b != 0);
            let j_inv = compute_j_invariant(0, chosen_b, p).expect("nonsingular j=0");
            assert_eq!(j_inv, 0);
            let mut fix = CurveFixture {
                p,
                stratum,
                a: 0,
                b: chosen_b,
                j_inv,
                beta,
                e2: None,
                orbit2_for_e2: None,
                orbits_general: Vec::new(),
            };
            let mut used = BTreeSet::new();
            let start_x = 1 + rng.range(p - 1);
            for off in 0..(p - 1) {
                let x = 1 + ((start_x - 1 + off) % (p - 1));
                if used.contains(&x) {
                    continue;
                }
                if let Some((_, y)) = fix.lift_x(x) {
                    if y != 0 {
                        let bx = mul_mod(beta, x, p);
                        let b2x = mul_mod(beta, bx, p);
                        let mut orb = vec![x, bx, b2x];
                        orb.sort_unstable();
                        orb.dedup();
                        if orb.len() == 3 {
                            for &ox in &orb {
                                used.insert(ox);
                            }
                            fix.orbits_general.push(orb);
                            if fix.orbits_general.len() == 8 {
                                break;
                            }
                        }
                    }
                }
            }
            assert_eq!(fix.orbits_general.len(), 8);
            fix
        }
        Stratum::J1728 => {
            let start_a = 1 + rng.range(p - 1);
            let mut chosen_a = 0;
            for off in 0..(p - 1) {
                let a = 1 + ((start_a - 1 + off) % (p - 1));
                if legendre(a, p) == -1 {
                    chosen_a = a;
                    break;
                }
            }
            assert!(chosen_a != 0);
            let j_inv = compute_j_invariant(chosen_a, 0, p).expect("nonsingular j=1728");
            assert_eq!(j_inv, 1728 % p);
            let mut fix = CurveFixture {
                p,
                stratum,
                a: chosen_a,
                b: 0,
                j_inv,
                beta,
                e2: None,
                orbit2_for_e2: None,
                orbits_general: Vec::new(),
            };
            let mut used = BTreeSet::new();
            let start_x = 1 + rng.range(p - 1);
            for off in 0..(p - 1) {
                let x = 1 + ((start_x - 1 + off) % (p - 1));
                if used.contains(&x) {
                    continue;
                }
                if let Some((_, y)) = fix.lift_x(x) {
                    let nx = neg_mod(x, p);
                    if y != 0 && nx != x {
                        let mut orb = vec![x, nx];
                        orb.sort_unstable();
                        used.insert(x);
                        used.insert(nx);
                        fix.orbits_general.push(orb);
                        if fix.orbits_general.len() == 12 {
                            break;
                        }
                    }
                }
            }
            assert_eq!(fix.orbits_general.len(), 12);
            fix
        }
        Stratum::FullE2 => {
            let start_r1 = 1 + rng.range(p - 1);
            let start_r2 = 1 + rng.range(p - 1);
            let mut found = None;
            'outer: for o1 in 0..(p - 1) {
                let r1 = 1 + ((start_r1 - 1 + o1) % (p - 1));
                for o2 in 0..(p - 1) {
                    let r2 = 1 + ((start_r2 - 1 + o2) % (p - 1));
                    if r2 == r1 {
                        continue;
                    }
                    let r3 = neg_mod(add_mod(r1, r2, p), p);
                    if r3 == r1 || r3 == r2 {
                        continue;
                    }
                    let a = add_mod(
                        add_mod(mul_mod(r1, r2, p), mul_mod(r1, r3, p), p),
                        mul_mod(r2, r3, p),
                        p,
                    );
                    let b = neg_mod(mul_mod(mul_mod(r1, r2, p), r3, p), p);
                    if a == 0 || b == 0 {
                        continue;
                    }
                    let Some(j_inv) = compute_j_invariant(a, b, p) else {
                        continue;
                    };
                    if j_inv == 0 || j_inv == (1728 % p) {
                        continue;
                    }
                    let d1 = mul_mod(sub_mod(r1, r2, p), sub_mod(r1, r3, p), p);
                    let Some(s) = sqrt_mod(d1, p) else {
                        continue;
                    };
                    if s == 0 {
                        continue;
                    }
                    let xp = add_mod(r1, s, p);
                    let xm = sub_mod(r1, s, p);
                    let d2 = mul_mod(sub_mod(r2, r1, p), sub_mod(r2, r3, p), p);
                    let d3 = mul_mod(sub_mod(r3, r1, p), sub_mod(r3, r2, p), p);
                    let rhs_xp =
                        add_mod(add_mod(pow_mod(xp, 3, p), mul_mod(a, xp, p), p), b, p);
                    let rhs_xm =
                        add_mod(add_mod(pow_mod(xm, 3, p), mul_mod(a, xm, p), p), b, p);
                    if rhs_xp != 0
                        && rhs_xm != 0
                        && legendre(rhs_xp, p) == 1
                        && legendre(rhs_xm, p) == 1
                    {
                        let mut o2_pair = [xp, xm];
                        o2_pair.sort_unstable();
                        found = Some((
                            a,
                            b,
                            j_inv,
                            E2Data {
                                roots: [r1, r2, r3],
                                d: [d1, d2, d3],
                                orbit2: o2_pair,
                            },
                        ));
                        break 'outer;
                    }
                }
            }
            let (a, b, j_inv, e2) = found.expect("full_e2 curve exists");
            let o2_pair = e2.orbit2;
            let mut fix = CurveFixture {
                p,
                stratum,
                a,
                b,
                j_inv,
                beta,
                e2: Some(e2.clone()),
                orbit2_for_e2: Some(o2_pair),
                orbits_general: Vec::new(),
            };
            let mut used: BTreeSet<u64> = BTreeSet::new();
            for r in e2.roots {
                used.insert(r);
            }
            for ox in o2_pair {
                used.insert(ox);
            }
            let start_x = 1 + rng.range(p - 1);
            for off in 0..(p - 1) {
                let x = 1 + ((start_x - 1 + off) % (p - 1));
                if used.contains(&x) {
                    continue;
                }
                if let Some((_, y)) = fix.lift_x(x) {
                    if y == 0 {
                        continue;
                    }
                    let mut orb = vec![x];
                    for i in 0..3 {
                        let tx = add_mod(
                            e2.roots[i],
                            mul_mod(e2.d[i], inv_mod(sub_mod(x, e2.roots[i], p), p), p),
                            p,
                        );
                        orb.push(tx);
                    }
                    orb.sort_unstable();
                    orb.dedup();
                    if orb.len() == 4 && orb.iter().all(|ox| !used.contains(ox)) {
                        for &ox in &orb {
                            used.insert(ox);
                        }
                        fix.orbits_general.push(orb);
                        if fix.orbits_general.len() == 6 {
                            break;
                        }
                    }
                }
            }
            assert_eq!(fix.orbits_general.len(), 6);
            fix
        }
    }
}

// ---------------------------------------------------------------------------
// Multivariate polynomials in <= 4 variables over F_p
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
struct MPoly {
    p: u64,
    terms: BTreeMap<[u8; 4], u64>,
}

impl MPoly {
    fn zero(p: u64) -> Self {
        Self {
            p,
            terms: BTreeMap::new(),
        }
    }

    fn constant(c: u64, p: u64) -> Self {
        let cc = c % p;
        let mut terms = BTreeMap::new();
        if cc != 0 {
            terms.insert([0, 0, 0, 0], cc);
        }
        Self { p, terms }
    }

    fn var(idx: usize, p: u64) -> Self {
        assert!(idx < 4);
        let mut m = [0u8; 4];
        m[idx] = 1;
        let mut terms = BTreeMap::new();
        terms.insert(m, 1);
        Self { p, terms }
    }

    fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    fn total_degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|m| (m[0] as u32) + (m[1] as u32) + (m[2] as u32) + (m[3] as u32))
            .max()
            .unwrap_or(0)
    }

    fn scale(&self, c: u64) -> Self {
        let cc = c % self.p;
        if cc == 0 || self.is_zero() {
            return Self::zero(self.p);
        }
        let mut terms = BTreeMap::new();
        for (&m, &v) in &self.terms {
            let nv = mul_mod(v, cc, self.p);
            if nv != 0 {
                terms.insert(m, nv);
            }
        }
        Self { p: self.p, terms }
    }

    fn add(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let mut terms = self.terms.clone();
        for (&m, &v) in &other.terms {
            let entry = terms.entry(m).or_insert(0);
            *entry = add_mod(*entry, v, self.p);
            if *entry == 0 {
                terms.remove(&m);
            }
        }
        Self { p: self.p, terms }
    }

    fn sub(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let mut terms = self.terms.clone();
        for (&m, &v) in &other.terms {
            let entry = terms.entry(m).or_insert(0);
            *entry = sub_mod(*entry, v, self.p);
            if *entry == 0 {
                terms.remove(&m);
            }
        }
        Self { p: self.p, terms }
    }

    fn mul(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        if self.is_zero() || other.is_zero() {
            return Self::zero(self.p);
        }
        let mut terms = BTreeMap::new();
        for (&m1, &v1) in &self.terms {
            for (&m2, &v2) in &other.terms {
                let m = [
                    m1[0] + m2[0],
                    m1[1] + m2[1],
                    m1[2] + m2[2],
                    m1[3] + m2[3],
                ];
                let prod = mul_mod(v1, v2, self.p);
                if prod != 0 {
                    let entry = terms.entry(m).or_insert(0);
                    *entry = add_mod(*entry, prod, self.p);
                    if *entry == 0 {
                        terms.remove(&m);
                    }
                }
            }
        }
        Self { p: self.p, terms }
    }

    fn pow(&self, mut exp: u32) -> Self {
        let mut acc = Self::constant(1, self.p);
        let mut base = self.clone();
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(&base);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base);
            }
        }
        acc
    }

    #[cfg(test)]
    fn eval(&self, vals: &[u64; 4]) -> u64 {
        let mut acc = 0u64;
        for (&m, &c) in &self.terms {
            let mut t = c;
            for i in 0..4 {
                if m[i] > 0 {
                    t = mul_mod(t, pow_mod(vals[i], m[i] as u64, self.p), self.p);
                }
            }
            acc = add_mod(acc, t, self.p);
        }
        acc
    }

    fn to_msolve(&self, names: &[&str]) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for (&m, &c) in self.terms.iter().rev() {
            let mut factors = vec![c.to_string()];
            for (i, &name) in names.iter().enumerate() {
                let d = m[i];
                if d == 1 {
                    factors.push(name.to_string());
                } else if d > 1 {
                    factors.push(format!("{name}^{d}"));
                }
            }
            parts.push(factors.join("*"));
        }
        parts.join("+")
    }
}

/// Monic vanishing polynomial `f_V(X) = prod_{v in V} (X - v)` as coefficients `[c_0, ..., c_N]`.
fn vanishing_poly_coeffs(v: &[u64], p: u64) -> Vec<u64> {
    let mut coeffs = vec![1u64];
    for &root in v {
        let neg_r = neg_mod(root, p);
        let mut next = vec![0u64; coeffs.len() + 1];
        for (i, &c) in coeffs.iter().enumerate() {
            next[i] = add_mod(next[i], mul_mod(c, neg_r, p), p);
            next[i + 1] = add_mod(next[i + 1], c, p);
        }
        coeffs = next;
    }
    coeffs
}

fn univariate_as_mpoly(coeffs: &[u64], var_idx: usize, p: u64) -> MPoly {
    let mut terms = BTreeMap::new();
    for (deg, &c) in coeffs.iter().enumerate() {
        let cc = c % p;
        if cc != 0 {
            let mut m = [0u8; 4];
            m[var_idx] = deg as u8;
            terms.insert(m, cc);
        }
    }
    MPoly { p, terms }
}

/// Remainder of `f_V(X)` modulo `C_e(X) = X^m - e_1 X^(m-1) + ... + (-1)^m e_m`
/// in `(F_p[e_1, ..., e_m])[X]`, returning `[r_0(e), ..., r_{m-1}(e)]`.
fn quotient_remainder_molien(f_coeffs: &[u64], m: usize, p: u64) -> Vec<MPoly> {
    assert!(m == 2 || m == 3);
    let e1 = MPoly::var(0, p);
    let e2 = MPoly::var(1, p);
    let e3 = if m == 3 {
        MPoly::var(2, p)
    } else {
        MPoly::zero(p)
    };
    let mut rem: Vec<MPoly> = (0..m).map(|_| MPoly::zero(p)).collect();
    for &ck in f_coeffs.iter().rev() {
        let top = rem[m - 1].clone();
        for j in (1..m).rev() {
            rem[j] = rem[j - 1].clone();
        }
        rem[0] = MPoly::constant(ck, p);
        if !top.is_zero() {
            if m == 2 {
                // X^2 == e1 * X - e2
                rem[1] = rem[1].add(&top.mul(&e1));
                rem[0] = rem[0].sub(&top.mul(&e2));
            } else {
                // X^3 == e1 * X^2 - e2 * X + e3
                rem[2] = rem[2].add(&top.mul(&e1));
                rem[1] = rem[1].sub(&top.mul(&e2));
                rem[0] = rem[0].add(&top.mul(&e3));
            }
        }
    }
    rem
}

// ---------------------------------------------------------------------------
// Semaev S_3, S_4, and exact constructive S_m Molien symmetric reductions
// ---------------------------------------------------------------------------

fn semaev_s3_numeric(x1: u64, x2: u64, xr: u64, a: u64, b: u64, p: u64) -> u64 {
    let s1 = add_mod(x1, x2, p);
    let s2 = mul_mod(x1, x2, p);
    semaev_s3_molien_numeric(s1, s2, xr, a, b, p)
}

fn semaev_s3_molien_numeric(s1: u64, s2: u64, xr: u64, a: u64, b: u64, p: u64) -> u64 {
    let xr2 = mul_mod(xr, xr, p);
    let t1 = mul_mod(sub_mod(mul_mod(s1, s1, p), mul_mod(4, s2, p), p), xr2, p);
    let inner = add_mod(mul_mod(s1, add_mod(s2, a, p), p), mul_mod(2, b, p), p);
    let t2 = mul_mod(mul_mod(2, inner, p), xr, p);
    let s2ma = sub_mod(s2, a, p);
    let t3 = sub_mod(mul_mod(s2ma, s2ma, p), mul_mod(mul_mod(4, b, p), s1, p), p);
    add_mod(sub_mod(t1, t2, p), t3, p)
}

fn semaev_s4_numeric(x1: u64, x2: u64, x3: u64, xr: u64, a: u64, b: u64, p: u64) -> u64 {
    let quad = |u: u64, v: u64| -> (u64, u64, u64) {
        let d = sub_mod(u, v, p);
        let a2 = mul_mod(d, d, p);
        let upv = add_mod(u, v, p);
        let uv = mul_mod(u, v, p);
        let a1 = neg_mod(
            mul_mod(
                2,
                add_mod(mul_mod(upv, add_mod(uv, a, p), p), mul_mod(2, b, p), p),
                p,
            ),
            p,
        );
        let uvma = sub_mod(uv, a, p);
        let a0 = sub_mod(mul_mod(uvma, uvma, p), mul_mod(mul_mod(4, b, p), upv, p), p);
        (a2, a1, a0)
    };
    let (a2, a1, a0) = quad(x1, x2);
    let (b2, b1, b0) = quad(x3, xr);
    let p20 = sub_mod(mul_mod(a2, b0, p), mul_mod(a0, b2, p), p);
    let p21 = sub_mod(mul_mod(a2, b1, p), mul_mod(a1, b2, p), p);
    let p10 = sub_mod(mul_mod(a1, b0, p), mul_mod(a0, b1, p), p);
    sub_mod(mul_mod(p20, p20, p), mul_mod(p21, p10, p), p)
}

fn s3_point_poly(xr: u64, a: u64, b: u64, p: u64) -> MPoly {
    let x1 = MPoly::var(0, p);
    let x2 = MPoly::var(1, p);
    let xr_c = MPoly::constant(xr, p);
    let a_c = MPoly::constant(a, p);
    let d = x1.sub(&x2);
    let xpy = x1.add(&x2);
    let xy = x1.mul(&x2);
    let t1 = d.mul(&d).mul(&xr_c.mul(&xr_c));
    let t2 = xpy
        .mul(&xy.add(&a_c))
        .add(&MPoly::constant(mul_mod(2, b, p), p))
        .scale(2)
        .mul(&xr_c);
    let xya = xy.sub(&a_c);
    let t3 = xya.mul(&xya).sub(&xpy.scale(mul_mod(4, b, p)));
    t1.sub(&t2).add(&t3)
}

fn s3_molien_poly(xr: u64, a: u64, b: u64, p: u64) -> MPoly {
    let e1 = MPoly::var(0, p);
    let e2 = MPoly::var(1, p);
    let xr2 = mul_mod(xr, xr, p);
    let a_c = MPoly::constant(a, p);
    let t1 = e1.mul(&e1).sub(&e2.scale(4)).scale(xr2);
    let t2 = e1
        .mul(&e2.add(&a_c))
        .add(&MPoly::constant(mul_mod(2, b, p), p))
        .scale(mul_mod(2, xr, p));
    let e2ma = e2.sub(&a_c);
    let t3 = e2ma.mul(&e2ma).sub(&e1.scale(mul_mod(4, b, p)));
    t1.sub(&t2).add(&t3)
}

/// Construct `S_4(x_1, x_2, x_3, x_R)` and constructively reduce it into
/// `tilde(S)_4(e_1, e_2, e_3; x_R)` via the Fundamental Theorem of Symmetric Polynomials.
fn s4_point_and_molien_polys(xr: u64, a: u64, b: u64, p: u64) -> (MPoly, MPoly) {
    let x1 = MPoly::var(0, p);
    let x2 = MPoly::var(1, p);
    let x3 = MPoly::var(2, p);
    let xr_c = MPoly::constant(xr, p);
    let a_c = MPoly::constant(a, p);

    let quad = |u: &MPoly, v: &MPoly| -> (MPoly, MPoly, MPoly) {
        let d = u.sub(v);
        let q2 = d.mul(&d);
        let upv = u.add(v);
        let uv = u.mul(v);
        let q1 = MPoly::zero(p).sub(
            &upv.mul(&uv.add(&a_c))
                .add(&MPoly::constant(mul_mod(2, b, p), p))
                .scale(2),
        );
        let uvma = uv.sub(&a_c);
        let q0 = uvma.mul(&uvma).sub(&upv.scale(mul_mod(4, b, p)));
        (q2, q1, q0)
    };
    let (a2, a1, a0) = quad(&x1, &x2);
    let (b2, b1, b0) = quad(&x3, &xr_c);
    let p20 = a2.mul(&b0).sub(&a0.mul(&b2));
    let p21 = a2.mul(&b1).sub(&a1.mul(&b2));
    let p10 = a1.mul(&b0).sub(&a0.mul(&b1));
    let s4_pt = p20.mul(&p20).sub(&p21.mul(&p10));

    // Elementary symmetric polynomials in (x1, x2, x3)
    let sym1 = x1.add(&x2).add(&x3);
    let sym2 = x1.mul(&x2).add(&x1.mul(&x3)).add(&x2.mul(&x3));
    let sym3 = x1.mul(&x2).mul(&x3);

    // Target variables (e1, e2, e3)
    let e1 = MPoly::var(0, p);
    let e2 = MPoly::var(1, p);
    let e3 = MPoly::var(2, p);

    let mut rem = s4_pt.clone();
    let mut s4_molien = MPoly::zero(p);
    while let Some((&lead_m, &lead_c)) = rem.terms.iter().next_back() {
        let (d1, d2, d3) = (lead_m[0], lead_m[1], lead_m[2]);
        assert_eq!(lead_m[3], 0);
        assert!(
            d1 >= d2 && d2 >= d3,
            "S_4 remainder lost S_3 symmetry at monomial {lead_m:?}"
        );
        let p1 = (d1 - d2) as u32;
        let p2 = (d2 - d3) as u32;
        let p3 = d3 as u32;
        let e_term = e1.pow(p1).mul(&e2.pow(p2)).mul(&e3.pow(p3)).scale(lead_c);
        s4_molien = s4_molien.add(&e_term);
        let sub_x = sym1
            .pow(p1)
            .mul(&sym2.pow(p2))
            .mul(&sym3.pow(p3))
            .scale(lead_c);
        rem = rem.sub(&sub_x);
    }
    assert!(rem.is_zero());
    assert!(s4_molien.total_degree() <= 4);
    (s4_pt, s4_molien)
}

// ---------------------------------------------------------------------------
// Polynomial system builders and exhaustive distinct-abscissa Semaev oracle
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Presentation {
    PointLevel,
    MolienSym,
}

impl Presentation {
    fn all() -> [Presentation; 2] {
        [Presentation::PointLevel, Presentation::MolienSym]
    }

    fn name(self) -> &'static str {
        match self {
            Presentation::PointLevel => "point_level",
            Presentation::MolienSym => "molien_sym",
        }
    }
}

struct PolySystem {
    p: u64,
    var_names: Vec<&'static str>,
    eqs: Vec<MPoly>,
}

impl PolySystem {
    fn max_in_deg(&self) -> u32 {
        self.eqs.iter().map(MPoly::total_degree).max().unwrap_or(0)
    }

    fn to_msolve_text(&self) -> String {
        let eq_strs: Vec<String> = self
            .eqs
            .iter()
            .filter(|e| !e.is_zero())
            .map(|e| e.to_msolve(&self.var_names))
            .collect();
        format!(
            "{}\n{}\n{}\n",
            self.var_names.join(", "),
            self.p,
            eq_strs.join(",\n")
        )
    }
}

fn build_system(
    fix: &CurveFixture,
    v: &[u64],
    m: usize,
    xr: u64,
    pres: Presentation,
) -> PolySystem {
    let p = fix.p;
    let f_coeffs = vanishing_poly_coeffs(v, p);
    match (m, pres) {
        (2, Presentation::PointLevel) => {
            let fx1 = univariate_as_mpoly(&f_coeffs, 0, p);
            let fx2 = univariate_as_mpoly(&f_coeffs, 1, p);
            let x1 = MPoly::var(0, p);
            let x2 = MPoly::var(1, p);
            let u = MPoly::var(2, p);
            let vand = u.mul(&x1.sub(&x2)).sub(&MPoly::constant(1, p));
            let s3 = s3_point_poly(xr, fix.a, fix.b, p);
            PolySystem {
                p,
                var_names: vec!["x1", "x2", "u"],
                eqs: vec![fx1, fx2, vand, s3],
            }
        }
        (2, Presentation::MolienSym) => {
            let mut eqs = quotient_remainder_molien(&f_coeffs, 2, p);
            eqs.push(s3_molien_poly(xr, fix.a, fix.b, p));
            PolySystem {
                p,
                var_names: vec!["e1", "e2"],
                eqs,
            }
        }
        (3, Presentation::PointLevel) => {
            let fx1 = univariate_as_mpoly(&f_coeffs, 0, p);
            let fx2 = univariate_as_mpoly(&f_coeffs, 1, p);
            let fx3 = univariate_as_mpoly(&f_coeffs, 2, p);
            let x1 = MPoly::var(0, p);
            let x2 = MPoly::var(1, p);
            let x3 = MPoly::var(2, p);
            let u = MPoly::var(3, p);
            let vand = u
                .mul(&x1.sub(&x2))
                .mul(&x1.sub(&x3))
                .mul(&x2.sub(&x3))
                .sub(&MPoly::constant(1, p));
            let (s4_pt, _) = s4_point_and_molien_polys(xr, fix.a, fix.b, p);
            PolySystem {
                p,
                var_names: vec!["x1", "x2", "x3", "u"],
                eqs: vec![fx1, fx2, fx3, vand, s4_pt],
            }
        }
        (3, Presentation::MolienSym) => {
            let mut eqs = quotient_remainder_molien(&f_coeffs, 3, p);
            let (_, s4_molien) = s4_point_and_molien_polys(xr, fix.a, fix.b, p);
            eqs.push(s4_molien);
            PolySystem {
                p,
                var_names: vec!["e1", "e2", "e3"],
                eqs,
            }
        }
        _ => panic!("unsupported arity m = {m}"),
    }
}

/// Independent exhaustive `binom(|V|, m)` distinct-abscissa ground-truth oracle,
/// cross-checking Semaev polynomial vanishing against exact signed EC point sums.
fn exhaustive_distinct_oracle(fix: &CurveFixture, v: &[u64], m: usize, xr: u64) -> (bool, usize) {
    let p = fix.p;
    let pts: Vec<(u64, u64)> = v
        .iter()
        .map(|&x| fix.lift_x(x).expect("factor base x on curve"))
        .collect();
    let r_on_curve = fix.lift_x(xr).is_some();
    let mut witness_count = 0usize;

    if m == 2 {
        for i in 0..v.len() {
            for j in (i + 1)..v.len() {
                let sem_zero = semaev_s3_numeric(v[i], v[j], xr, fix.a, fix.b, p) == 0;
                if r_on_curve {
                    let p1 = Point::Affine(pts[i].0, pts[i].1);
                    let p2 = Point::Affine(pts[j].0, pts[j].1);
                    let s_plus = fix.ec_add(p1, p2);
                    let s_minus = fix.ec_add(p1, fix.ec_neg(p2));
                    let ec_hit = matches!(s_plus, Point::Affine(x, _) if x == xr)
                        || matches!(s_minus, Point::Affine(x, _) if x == xr);
                    assert_eq!(
                        sem_zero, ec_hit,
                        "m=2 Semaev vs EC addition mismatch at x1={}, x2={}, xr={xr}",
                        v[i], v[j]
                    );
                } else {
                    assert!(
                        !sem_zero,
                        "twist target xr={xr} unexpectedly vanished S_3 on F_p points"
                    );
                }
                if sem_zero {
                    witness_count += 1;
                }
            }
        }
    } else if m == 3 {
        for i in 0..v.len() {
            let p1 = Point::Affine(pts[i].0, pts[i].1);
            for j in (i + 1)..v.len() {
                let p2 = Point::Affine(pts[j].0, pts[j].1);
                let p1_plus_p2 = fix.ec_add(p1, p2);
                let p1_minus_p2 = fix.ec_add(p1, fix.ec_neg(p2));
                for k in (j + 1)..v.len() {
                    let sem_zero = semaev_s4_numeric(v[i], v[j], v[k], xr, fix.a, fix.b, p) == 0;
                    if r_on_curve {
                        let p3 = Point::Affine(pts[k].0, pts[k].1);
                        let p3_neg = fix.ec_neg(p3);
                        let cands = [
                            fix.ec_add(p1_plus_p2, p3),
                            fix.ec_add(p1_plus_p2, p3_neg),
                            fix.ec_add(p1_minus_p2, p3),
                            fix.ec_add(p1_minus_p2, p3_neg),
                        ];
                        let ec_hit = cands
                            .iter()
                            .any(|&pt| matches!(pt, Point::Affine(x, _) if x == xr));
                        assert_eq!(
                            sem_zero, ec_hit,
                            "m=3 Semaev vs EC addition mismatch at ({}, {}, {}), xr={xr}",
                            v[i], v[j], v[k]
                        );
                    } else {
                        assert!(
                            !sem_zero,
                            "twist target xr={xr} unexpectedly vanished S_4 on F_p points"
                        );
                    }
                    if sem_zero {
                        witness_count += 1;
                    }
                }
            }
        }
    } else {
        panic!("unsupported m = {m}");
    }
    (witness_count > 0, witness_count)
}

#[derive(Clone, Debug)]
struct TargetPair {
    sat_xr: u64,
    sat_witnesses: usize,
    unsat_xr: u64,
    unsat_twist_fallback: bool,
}

fn select_targets(
    fix: &CurveFixture,
    v: &[u64],
    m: usize,
    rng: &mut SplitMix64,
) -> TargetPair {
    let p = fix.p;
    let v_set: BTreeSet<u64> = v.iter().copied().collect();
    let pts: Vec<Point> = v
        .iter()
        .map(|&x| {
            let (px, py) = fix.lift_x(x).expect("on curve");
            Point::Affine(px, py)
        })
        .collect();

    // 1. Planted SAT target R = -(P_{i1} +- ... +- P_{im}) with distinct indices and x_R not in V
    let mut planted_xr = None;
    for attempt in 0..512u64 {
        let i0 = (rng.range(v.len() as u64) as usize + attempt as usize) % v.len();
        let mut i1 = (rng.range((v.len() - 1) as u64) as usize + 1 + i0) % v.len();
        if i1 == i0 {
            i1 = (i0 + 1) % v.len();
        }
        let s1 = if (rng.next_u64() & 1) == 0 {
            pts[i0]
        } else {
            fix.ec_neg(pts[i0])
        };
        let s2 = if (rng.next_u64() & 1) == 0 {
            pts[i1]
        } else {
            fix.ec_neg(pts[i1])
        };
        let sum = if m == 2 {
            fix.ec_add(s1, s2)
        } else {
            let mut i2 = (rng.range(v.len() as u64) as usize + attempt as usize) % v.len();
            while i2 == i0 || i2 == i1 {
                i2 = (i2 + 1) % v.len();
            }
            let s3 = if (rng.next_u64() & 1) == 0 {
                pts[i2]
            } else {
                fix.ec_neg(pts[i2])
            };
            fix.ec_add(fix.ec_add(s1, s2), s3)
        };
        if let Point::Affine(xr, yr) = sum {
            if yr != 0 && !v_set.contains(&xr) {
                assert!(fix.is_on_curve(sum));
                planted_xr = Some(xr);
                break;
            }
        }
    }
    let sat_xr = planted_xr.expect("planted SAT target outside V");
    let (sat_ok, sat_witnesses) = exhaustive_distinct_oracle(fix, v, m, sat_xr);
    assert!(sat_ok && sat_witnesses >= 1);

    // 2. Certified UNSAT target: scan on-curve x_R not in V first; fallback to twist only if saturated
    let start_x = 1 + rng.range(p - 1);
    let mut unsat_on_curve = None;
    for off in 0..(p - 1) {
        let xr = 1 + ((start_x - 1 + off) % (p - 1));
        if v_set.contains(&xr) || xr == sat_xr {
            continue;
        }
        if let Some((_, yr)) = fix.lift_x(xr) {
            if yr == 0 {
                continue;
            }
            let (is_sat, _) = exhaustive_distinct_oracle(fix, v, m, xr);
            if !is_sat {
                unsat_on_curve = Some(xr);
                break;
            }
        }
    }

    let (unsat_xr, unsat_twist_fallback) = if let Some(xr) = unsat_on_curve {
        (xr, false)
    } else {
        // E(F_p) \ V is 100% SAT-saturated; select deterministic quadratic-twist abscissa
        let mut twist_xr = None;
        for off in 0..(p - 1) {
            let xr = 1 + ((start_x - 1 + off) % (p - 1));
            if v_set.contains(&xr) {
                continue;
            }
            if legendre(fix.rhs(xr), p) == -1 {
                let (is_sat, _) = exhaustive_distinct_oracle(fix, v, m, xr);
                assert!(!is_sat);
                twist_xr = Some(xr);
                break;
            }
        }
        (twist_xr.expect("quadratic-twist UNSAT target"), true)
    };

    TargetPair {
        sat_xr,
        sat_witnesses,
        unsat_xr,
        unsat_twist_fallback,
    }
}

// ---------------------------------------------------------------------------
// msolve -v 2 -t 1 execution and first-Gröbner-basis F4 telemetry parser
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct MsolveMetrics {
    sat: bool,
    solving_degree: u32,
    first_gb_max_cols: u64,
    first_gb_max_rows: u64,
    rounds_count: usize,
    wall_ms: u64,
    nvars: usize,
    neqs: usize,
    max_in_deg: u32,
    input_sha256: String,
}

fn parse_first_gb_telemetry(log: &str, max_in_deg: u32) -> (u32, u64, u64, usize) {
    let mut max_deg = 0u32;
    let mut max_cols = 0u64;
    let mut max_rows = 0u64;
    let mut rounds_count = 0usize;
    let mut saw_f4_header = false;

    for line in log.lines() {
        let trimmed = line.trim();
        if trimmed.starts_with("deg") && trimmed.contains("pairs") && trimmed.contains("mat") {
            saw_f4_header = true;
            continue;
        }
        if trimmed.starts_with("input in echelon form") {
            let toks: Vec<&str> = trimmed.split_whitespace().collect();
            if let Some(xpos) = toks.iter().position(|&t| t == "x") {
                if xpos >= 1 && xpos + 1 < toks.len() {
                    let r = toks[xpos - 1].parse::<u64>().unwrap_or(0);
                    let c = toks[xpos + 1].parse::<u64>().unwrap_or(0);
                    max_rows = max_rows.max(r);
                    max_cols = max_cols.max(c);
                }
            }
            continue;
        }
        let toks: Vec<&str> = trimmed.split_whitespace().collect();
        if toks.len() >= 10
            && toks[4] == "x"
            && toks[0].parse::<u32>().is_ok()
            && toks[6].ends_with('%')
        {
            let d = toks[0].parse::<u32>().unwrap_or(0);
            let r = toks[3].parse::<u64>().unwrap_or(0);
            let c = toks[5].parse::<u64>().unwrap_or(0);
            max_deg = max_deg.max(d);
            max_rows = max_rows.max(r);
            max_cols = max_cols.max(c);
            rounds_count += 1;
        } else if trimmed.starts_with("max. matrix data") {
            if let Some(xpos) = toks.iter().position(|&t| t == "x") {
                if xpos >= 1 && xpos + 1 < toks.len() {
                    let r = toks[xpos - 1].parse::<u64>().unwrap_or(0);
                    let c = toks[xpos + 1].parse::<u64>().unwrap_or(0);
                    max_rows = max_rows.max(r);
                    max_cols = max_cols.max(c);
                }
            }
            if saw_f4_header {
                break;
            }
        }
    }
    if max_deg == 0 {
        max_deg = max_in_deg;
    }
    (max_deg, max_cols, max_rows, rounds_count)
}

fn run_msolve(msolve_bin: &str, sys: &PolySystem) -> MsolveMetrics {
    let text = sys.to_msolve_text();
    let input_sha256 = sha256_hex(text.as_bytes());
    let seq = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let tmp_dir = env::temp_dir();
    let in_path = tmp_dir.join(format!("m5_molien_{pid}_{seq}.ms"));
    let out_path = tmp_dir.join(format!("m5_molien_{pid}_{seq}.out"));

    fs::write(&in_path, &text).expect("write msolve input");
    let t0 = Instant::now();
    let output = Command::new(msolve_bin)
        .args(["-v", "2", "-t", "1", "-f"])
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .output()
        .expect("execute msolve");
    let wall_ms = t0.elapsed().as_millis() as u64;

    let stdout_s = String::from_utf8_lossy(&output.stdout);
    let stderr_s = String::from_utf8_lossy(&output.stderr);
    let combined_log = format!("{stdout_s}\n{stderr_s}");
    let out_text = fs::read_to_string(&out_path).unwrap_or_default();

    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);

    assert!(
        output.status.success(),
        "msolve exited {:?}: {}",
        output.status.code(),
        combined_log
    );
    let out_trimmed = out_text.trim();
    assert!(
        out_trimmed.ends_with(':'),
        "unexpected msolve output: {out_trimmed}"
    );
    let unsat = out_trimmed.starts_with("[-1]") || out_trimmed.starts_with("[1]:");
    let max_in_deg = sys.max_in_deg();
    let (solving_degree, first_gb_max_cols, first_gb_max_rows, rounds_count) =
        parse_first_gb_telemetry(&combined_log, max_in_deg);
    assert!(
        first_gb_max_cols > 0,
        "failed to parse positive first_gb_max_cols from msolve log:\n{combined_log}"
    );

    MsolveMetrics {
        sat: !unsat,
        solving_degree,
        first_gb_max_cols,
        first_gb_max_rows,
        rounds_count,
        wall_ms,
        nvars: sys.var_names.len(),
        neqs: sys.eqs.len(),
        max_in_deg,
        input_sha256,
    }
}

// ---------------------------------------------------------------------------
// OLS regression helpers and full preregistered sweep
// ---------------------------------------------------------------------------

fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = num / den;
    let intercept = my - slope * mx;
    let ss_tot: f64 = ys.iter().map(|&y| (y - my) * (y - my)).sum();
    let ss_res: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| {
            let pred = intercept + slope * x;
            (y - pred) * (y - pred)
        })
        .sum();
    let r2 = if ss_tot <= 1e-15 {
        1.0
    } else {
        1.0 - ss_res / ss_tot
    };
    (slope, intercept, r2)
}

#[derive(Clone, Debug)]
struct PairedCellRecord {
    p: u64,
    rep: usize,
    stratum: Stratum,
    m: usize,
    v_size: usize,
    target_kind: &'static str,
    xr: u64,
    unsat_twist_fallback: bool,
    oracle_sat: bool,
    oracle_witnesses: usize,
    point: MsolveMetrics,
    molien: MsolveMetrics,
    three_way_agree: bool,
}

#[derive(Clone, Debug)]
struct SeriesSlopeRecord {
    p: u64,
    stratum: Stratum,
    m: usize,
    pres: Presentation,
    beta_col_rep0: f64,
    beta_col_rep1: f64,
    beta_col_mean: f64,
    beta_col_r2: f64,
    beta_deg_mean: f64,
    aa_rel_gap_col: f64,
    cols_by_v: [f64; 4],
    deg_by_v: [f64; 4],
}

fn stream_seed(root_seed: u64, p: u64, stratum: Stratum, rep: usize) -> u64 {
    root_seed
        ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ (stratum.idx() << 16)
        ^ (rep as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
}

fn run_otto_arm(msolve_bin: &str, arm_name: &str) {
    let seed_str = env::var("OTTO_SEED").expect("OTTO_SEED must be set for --otto-arm");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS must be set for --otto-arm");
    let otto_seed: u64 = seed_str.trim().parse().expect("integer OTTO_SEED");

    let (stratum, extra_salt) = if arm_name == "generic_aa" {
        (Stratum::Generic, 0xA5A5_5A5A_F0F0_0F0Fu64)
    } else {
        (
            Stratum::parse(arm_name).unwrap_or_else(|| panic!("unknown --otto-arm {arm_name}")),
            0u64,
        )
    };

    // Stratified mapping across 3 primes x 2 arities x 2 target kinds = 12 canonical strata
    let idx = (otto_seed.saturating_sub(1)) as usize;
    let p = PRIMES_DEFAULT[idx % PRIMES_DEFAULT.len()];
    let m = ARITIES_M[(idx / PRIMES_DEFAULT.len()) % ARITIES_M.len()];
    let want_sat = (idx / (PRIMES_DEFAULT.len() * ARITIES_M.len())).is_multiple_of(2);
    let rep_cycle = (idx / 12) as u64;

    let mut rng = SplitMix64::new(
        ROOT_SEED_DEFAULT
            ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ (stratum.idx() << 16)
            ^ otto_seed.wrapping_mul(0x94D0_49BB_1331_11EB)
            ^ rep_cycle
            ^ extra_salt,
    );
    let fix = build_curve_fixture(p, stratum, &mut rng);

    let xs_num: Vec<f64> = BASE_SIZES_V.iter().map(|&n| n as f64).collect();
    let mut ln_cols = Vec::with_capacity(4);
    let mut degs = Vec::with_capacity(4);
    let mut sum_cols = 0u64;
    let mut mismatches = 0u64;

    for &n in &BASE_SIZES_V {
        let v = fix.base_of_size(n);
        assert!(fix.verify_gamma_invariance(&v));
        let targets = select_targets(&fix, &v, m, &mut rng);
        let (xr, expected_sat) = if want_sat {
            (targets.sat_xr, true)
        } else {
            (targets.unsat_xr, false)
        };
        let sys = build_system(&fix, &v, m, xr, Presentation::MolienSym);
        let met = run_msolve(msolve_bin, &sys);
        if met.sat != expected_sat {
            mismatches += 1;
        }
        sum_cols += met.first_gb_max_cols;
        ln_cols.push((met.first_gb_max_cols as f64).ln());
        degs.push(met.solving_degree as f64);
    }

    let (beta_col, _, _) = ols_slope(&xs_num, &ln_cols);
    let (beta_deg, _, _) = ols_slope(&xs_num, &degs);
    let beta_col_micro = (beta_col * 1_000_000.0).round() as i64;
    let beta_deg_micro = (beta_deg * 1_000_000.0).round() as i64;

    let json = format!(
        "{{\"beta_col_micro\":{beta_col_micro},\"beta_deg_micro\":{beta_deg_micro},\"sum_first_gb_cols\":{sum_cols},\"bijection_mismatches\":{mismatches}}}\n"
    );
    fs::write(&metrics_path, json).expect("write OTTO_METRICS");
}

fn run_full_sweep(msolve_bin: &str, out_path: &PathBuf) {
    let t_start = Instant::now();
    let root_seed = ROOT_SEED_DEFAULT;

    let mut cells: Vec<PairedCellRecord> = Vec::with_capacity(384);
    let mut gamma_checks_passed = 0usize;
    let mut gamma_violations = 0usize;
    let mut sparsity_checks_passed = 0usize;

    let mut j_inv_sum = 0u64;
    for &p in &PRIMES_DEFAULT {
        for rep in 0..2usize {
            for stratum in Stratum::all() {
                let mut rng = SplitMix64::new(stream_seed(root_seed, p, stratum, rep));
                let fix = build_curve_fixture(p, stratum, &mut rng);
                j_inv_sum = j_inv_sum.wrapping_add(fix.j_inv);

                for &v_size in &BASE_SIZES_V {
                    let v = fix.base_of_size(v_size);
                    if fix.verify_gamma_invariance(&v) {
                        gamma_checks_passed += 1;
                    } else {
                        gamma_violations += 1;
                    }
                    // Verify f_V coefficient sparsity on j0 and j1728
                    let f_coeffs = vanishing_poly_coeffs(&v, p);
                    match stratum {
                        Stratum::J0 => {
                            let ok = f_coeffs
                                .iter()
                                .enumerate()
                                .all(|(deg, &c)| deg.is_multiple_of(3) || c == 0);
                            assert!(ok, "j0 f_V failed X^3 sparsity");
                            sparsity_checks_passed += 1;
                        }
                        Stratum::J1728 => {
                            let ok = f_coeffs
                                .iter()
                                .enumerate()
                                .all(|(deg, &c)| deg.is_multiple_of(2) || c == 0);
                            assert!(ok, "j1728 f_V failed X^2 sparsity");
                            sparsity_checks_passed += 1;
                        }
                        _ => {}
                    }

                    for &m in &ARITIES_M {
                        let targets = select_targets(&fix, &v, m, &mut rng);
                        let cases = [
                            ("planted_sat", targets.sat_xr, true, targets.sat_witnesses, false),
                            ("verified_unsat", targets.unsat_xr, false, 0usize, targets.unsat_twist_fallback),
                        ];
                        for (tkind, xr, oracle_sat, witnesses, twist_fb) in cases {
                            let sys_pt =
                                build_system(&fix, &v, m, xr, Presentation::PointLevel);
                            let sys_mol =
                                build_system(&fix, &v, m, xr, Presentation::MolienSym);
                            let pt_m = run_msolve(msolve_bin, &sys_pt);
                            let mol_m = run_msolve(msolve_bin, &sys_mol);
                            let agree = pt_m.sat == oracle_sat && mol_m.sat == oracle_sat;
                            cells.push(PairedCellRecord {
                                p,
                                rep,
                                stratum,
                                m,
                                v_size,
                                target_kind: tkind,
                                xr,
                                unsat_twist_fallback: twist_fb,
                                oracle_sat,
                                oracle_witnesses: witnesses,
                                point: pt_m,
                                molien: mol_m,
                                three_way_agree: agree,
                            });
                        }
                    }
                }
            }
        }
    }

    assert_eq!(cells.len(), 384);
    assert_eq!(gamma_violations, 0);
    let bijection_agreements = cells.iter().filter(|c| c.three_way_agree).count();

    // 32-cell deterministic replay control (every 12th cell across the 384-cell table)
    let mut replay_tested = 0usize;
    let mut replay_exact = 0usize;
    for idx in (0..cells.len()).step_by(12) {
        let c = &cells[idx];
        let mut rng = SplitMix64::new(stream_seed(root_seed, c.p, c.stratum, c.rep));
        let fix = build_curve_fixture(c.p, c.stratum, &mut rng);
        let v = fix.base_of_size(c.v_size);
        let sys_mol = build_system(&fix, &v, c.m, c.xr, Presentation::MolienSym);
        let rerun = run_msolve(msolve_bin, &sys_mol);
        replay_tested += 1;
        if rerun.input_sha256 == c.molien.input_sha256
            && rerun.sat == c.molien.sat
            && rerun.solving_degree == c.molien.solving_degree
            && rerun.first_gb_max_cols == c.molien.first_gb_max_cols
        {
            replay_exact += 1;
        }
    }
    assert_eq!(replay_tested, 32);

    // Negative control: broken Gamma-invariance on j0 at p = 12289 (arbitrary non-orbit-closed base)
    let mut neg_ctrl_rng = SplitMix64::new(root_seed ^ 0xCAFE_BABE_1228_9001);
    let mut j0_shuf_fix = build_curve_fixture(12289, Stratum::J0, &mut neg_ctrl_rng);
    // Replace orbits_general with 24 singletons avoiding complete beta-orbits
    let mut shuf_xs = Vec::new();
    let mut forbidden = BTreeSet::new();
    for x in 1..12289u64 {
        if forbidden.contains(&x) {
            continue;
        }
        if let Some((_, y)) = j0_shuf_fix.lift_x(x) {
            if y != 0 {
                shuf_xs.push(x);
                let bx = mul_mod(j0_shuf_fix.beta, x, 12289);
                let b2x = mul_mod(j0_shuf_fix.beta, bx, 12289);
                forbidden.insert(x);
                forbidden.insert(bx);
                forbidden.insert(b2x);
                if shuf_xs.len() == 24 {
                    break;
                }
            }
        }
    }
    assert_eq!(shuf_xs.len(), 24);
    j0_shuf_fix.stratum = Stratum::Generic; // treat as 24 singletons on the j=0 curve
    j0_shuf_fix.orbits_general = shuf_xs.into_iter().map(|x| vec![x]).collect();
    let xs_f64: Vec<f64> = BASE_SIZES_V.iter().map(|&n| n as f64).collect();
    let mut neg_ctrl_slopes = [0.0f64; 2];
    for (mi, &m) in ARITIES_M.iter().enumerate() {
        let mut ln_c = Vec::with_capacity(4);
        for &n in &BASE_SIZES_V {
            let v = j0_shuf_fix.base_of_size(n);
            let tpair = select_targets(&j0_shuf_fix, &v, m, &mut neg_ctrl_rng);
            let sys = build_system(&j0_shuf_fix, &v, m, tpair.sat_xr, Presentation::MolienSym);
            let met = run_msolve(msolve_bin, &sys);
            ln_c.push((met.first_gb_max_cols as f64).ln());
        }
        let (sl, _, _) = ols_slope(&xs_f64, &ln_c);
        neg_ctrl_slopes[mi] = sl;
    }

    // Intercept reduction ratios (point_level / molien_sym)
    let geomean_ratio = |filter_m: Option<usize>| -> f64 {
        let mut sum_ln = 0.0;
        let mut cnt = 0usize;
        for c in &cells {
            if filter_m.is_none_or(|fm| c.m == fm) {
                sum_ln += (c.point.first_gb_max_cols as f64 / c.molien.first_gb_max_cols as f64).ln();
                cnt += 1;
            }
        }
        (sum_ln / (cnt as f64)).exp()
    };
    let ratio_m2 = geomean_ratio(Some(2));
    let ratio_m3 = geomean_ratio(Some(3));
    let ratio_all = geomean_ratio(None);

    // Compute SeriesSlopeRecord per (p, stratum, m, pres)
    let mut slopes: Vec<SeriesSlopeRecord> = Vec::new();
    for &p in &PRIMES_DEFAULT {
        for stratum in Stratum::all() {
            for &m in &ARITIES_M {
                for pres in Presentation::all() {
                    let mut rep_slopes_col = [0.0f64; 2];
                    let mut mean_cols_v = [0.0f64; 4];
                    let mut mean_deg_v = [0.0f64; 4];

                    for (rep, rep_slope_slot) in rep_slopes_col.iter_mut().enumerate() {
                        let mut rep_ln_cols = [0.0f64; 4];
                        for (vi, &v_size) in BASE_SIZES_V.iter().enumerate() {
                            let matching: Vec<&PairedCellRecord> = cells
                                .iter()
                                .filter(|c| {
                                    c.p == p
                                        && c.rep == rep
                                        && c.stratum == stratum
                                        && c.m == m
                                        && c.v_size == v_size
                                })
                                .collect();
                            assert_eq!(matching.len(), 2);
                            let cols_avg = matching
                                .iter()
                                .map(|c| match pres {
                                    Presentation::PointLevel => c.point.first_gb_max_cols as f64,
                                    Presentation::MolienSym => c.molien.first_gb_max_cols as f64,
                                })
                                .sum::<f64>()
                                / 2.0;
                            let deg_avg = matching
                                .iter()
                                .map(|c| match pres {
                                    Presentation::PointLevel => c.point.solving_degree as f64,
                                    Presentation::MolienSym => c.molien.solving_degree as f64,
                                })
                                .sum::<f64>()
                                / 2.0;
                            rep_ln_cols[vi] = cols_avg.ln();
                            mean_cols_v[vi] += cols_avg / 2.0;
                            mean_deg_v[vi] += deg_avg / 2.0;
                        }
                        let (sl_rep, _, _) = ols_slope(&xs_f64, &rep_ln_cols);
                        *rep_slope_slot = sl_rep;
                    }
                    let mean_ln_cols: Vec<f64> = mean_cols_v.iter().map(|c| c.ln()).collect();
                    let (beta_col_mean, _, beta_col_r2) = ols_slope(&xs_f64, &mean_ln_cols);
                    let (beta_deg_mean, _, _) = ols_slope(&xs_f64, &mean_deg_v);
                    let aa_rel_gap_col = (rep_slopes_col[0] - rep_slopes_col[1]).abs()
                        / beta_col_mean.abs().max(1e-12);

                    slopes.push(SeriesSlopeRecord {
                        p,
                        stratum,
                        m,
                        pres,
                        beta_col_rep0: rep_slopes_col[0],
                        beta_col_rep1: rep_slopes_col[1],
                        beta_col_mean,
                        beta_col_r2,
                        beta_deg_mean,
                        aa_rel_gap_col,
                        cols_by_v: mean_cols_v,
                        deg_by_v: mean_deg_v,
                    });
                }
            }
        }
    }

    // Compare special strata against generic and evaluate falsifier
    let find_slope = |p: u64, st: Stratum, m: usize, pr: Presentation| -> &SeriesSlopeRecord {
        slopes
            .iter()
            .find(|s| s.p == p && s.stratum == st && s.m == m && s.pres == pr)
            .expect("slope entry")
    };

    let mut max_abs_rel_col_diff_molien = 0.0f64;
    let mut max_abs_rel_deg_diff_molien = 0.0f64;
    let mut max_aa_rel_gap = 0.0f64;
    for s in &slopes {
        max_aa_rel_gap = max_aa_rel_gap.max(s.aa_rel_gap_col);
    }

    let mut falsifier_fired = false;
    let mut stratum_comparisons_json = Vec::new();
    for special in [Stratum::J0, Stratum::J1728, Stratum::FullE2] {
        for pres in Presentation::all() {
            let mut primes_dropping_gt_15pct_both_m = 0usize;
            for &p in &PRIMES_DEFAULT {
                let mut drops_both_m = true;
                for &m in &ARITIES_M {
                    let sp = find_slope(p, special, m, pres);
                    let gn = find_slope(p, Stratum::Generic, m, pres);
                    let rel_col = (sp.beta_col_mean - gn.beta_col_mean) / gn.beta_col_mean;
                    let rel_deg = (sp.beta_deg_mean - gn.beta_deg_mean) / gn.beta_deg_mean;
                    if pres == Presentation::MolienSym {
                        max_abs_rel_col_diff_molien =
                            max_abs_rel_col_diff_molien.max(rel_col.abs());
                        max_abs_rel_deg_diff_molien =
                            max_abs_rel_deg_diff_molien.max(rel_deg.abs());
                    }
                    let drop_15 = (rel_col < -0.15) || (rel_deg < -0.15);
                    if !drop_15 {
                        drops_both_m = false;
                    }
                    stratum_comparisons_json.push(format!(
                        "    {{\"prime\":{},\"stratum\":\"{}\",\"gamma_order\":{},\"m\":{},\"presentation\":\"{}\",\"beta_col\":{:.6},\"generic_beta_col\":{:.6},\"rel_diff_col_pct\":{:.4},\"beta_deg\":{:.6},\"generic_beta_deg\":{:.6},\"rel_diff_deg_pct\":{:.4},\"r2_col\":{:.6},\"cols_by_v\":[{:.1},{:.1},{:.1},{:.1}],\"deg_by_v\":[{:.2},{:.2},{:.2},{:.2}]}}",
                        p,
                        special.name(),
                        special.gamma_order(),
                        m,
                        pres.name(),
                        sp.beta_col_mean,
                        gn.beta_col_mean,
                        rel_col * 100.0,
                        sp.beta_deg_mean,
                        gn.beta_deg_mean,
                        rel_deg * 100.0,
                        sp.beta_col_r2,
                        sp.cols_by_v[0],
                        sp.cols_by_v[1],
                        sp.cols_by_v[2],
                        sp.cols_by_v[3],
                        sp.deg_by_v[0],
                        sp.deg_by_v[1],
                        sp.deg_by_v[2],
                        sp.deg_by_v[3],
                    ));
                }
                if drops_both_m {
                    primes_dropping_gt_15pct_both_m += 1;
                }
            }
            if primes_dropping_gt_15pct_both_m >= 2 {
                falsifier_fired = true;
            }
        }
    }

    let gen_12289_m2 = find_slope(12289, Stratum::Generic, 2, Presentation::MolienSym).beta_col_mean;
    let gen_12289_m3 = find_slope(12289, Stratum::Generic, 3, Presentation::MolienSym).beta_col_mean;
    let neg_ctrl_rel_m2 = (neg_ctrl_slopes[0] - gen_12289_m2) / gen_12289_m2;
    let neg_ctrl_rel_m3 = (neg_ctrl_slopes[1] - gen_12289_m3) / gen_12289_m3;

    let total_wall_s = t_start.elapsed().as_secs_f64();

    // Format full deterministic JSON summary
    let mut series_json = Vec::with_capacity(slopes.len());
    for s in &slopes {
        series_json.push(format!(
            "    {{\"prime\":{},\"stratum\":\"{}\",\"gamma_order\":{},\"m\":{},\"presentation\":\"{}\",\"beta_col_rep0\":{:.6},\"beta_col_rep1\":{:.6},\"beta_col_mean\":{:.6},\"beta_col_r2\":{:.6},\"beta_deg_mean\":{:.6},\"aa_rel_gap_col\":{:.6},\"cols_by_v\":[{:.1},{:.1},{:.1},{:.1}],\"deg_by_v\":[{:.2},{:.2},{:.2},{:.2}]}}",
            s.p,
            s.stratum.name(),
            s.stratum.gamma_order(),
            s.m,
            s.pres.name(),
            s.beta_col_rep0,
            s.beta_col_rep1,
            s.beta_col_mean,
            s.beta_col_r2,
            s.beta_deg_mean,
            s.aa_rel_gap_col,
            s.cols_by_v[0],
            s.cols_by_v[1],
            s.cols_by_v[2],
            s.cols_by_v[3],
            s.deg_by_v[0],
            s.deg_by_v[1],
            s.deg_by_v[2],
            s.deg_by_v[3],
        ));
    }

    let mut sample_cells_json = Vec::new();
    for c in cells.iter().filter(|c| c.rep == 0 && c.target_kind == "planted_sat") {
        sample_cells_json.push(format!(
            "    {{\"prime\":{},\"stratum\":\"{}\",\"m\":{},\"v_size\":{},\"xr\":{},\"oracle_sat\":{},\"oracle_witnesses\":{},\"point_nvars\":{},\"point_neqs\":{},\"point_in_deg\":{},\"point_D\":{},\"point_rows\":{},\"point_cols\":{},\"point_rounds\":{},\"point_wall_ms\":{},\"molien_nvars\":{},\"molien_neqs\":{},\"molien_in_deg\":{},\"molien_D\":{},\"molien_rows\":{},\"molien_cols\":{},\"molien_rounds\":{},\"molien_wall_ms\":{},\"col_ratio\":{:.4},\"j_checksum\":{},\"agree\":{}}}",
            c.p,
            c.stratum.name(),
            c.m,
            c.v_size,
            c.xr,
            c.oracle_sat,
            c.oracle_witnesses,
            c.point.nvars,
            c.point.neqs,
            c.point.max_in_deg,
            c.point.solving_degree,
            c.point.first_gb_max_rows,
            c.point.first_gb_max_cols,
            c.point.rounds_count,
            c.point.wall_ms,
            c.molien.nvars,
            c.molien.neqs,
            c.molien.max_in_deg,
            c.molien.solving_degree,
            c.molien.first_gb_max_rows,
            c.molien.first_gb_max_cols,
            c.molien.rounds_count,
            c.molien.wall_ms,
            c.point.first_gb_max_cols as f64 / c.molien.first_gb_max_cols as f64,
            j_inv_sum,
            c.three_way_agree,
        ));
    }

    let twist_fallback_cells = cells.iter().filter(|c| c.unsat_twist_fallback).count();

    let summary_json = format!(
        "{{\n  \"schema\": \"m5-molien-slope-results/v1\",\n  \"study_id\": \"M5-MOLIEN-SLOPE-20261221\",\n  \"root_seed\": {},\n  \"msolve_bin\": \"{}\",\n  \"total_paired_cells\": {},\n  \"total_msolve_runs_main\": {},\n  \"total_wall_s\": {:.3},\n  \"p1_bijection\": {{\n    \"agreed_cells\": {},\n    \"total_cells\": {},\n    \"disagreements\": {},\n    \"unsat_twist_fallback_cells_at_p769_m3\": {}\n  }},\n  \"p2_intercept_and_slopes\": {{\n    \"geomean_col_ratio_point_over_molien_m2\": {:.4},\n    \"geomean_col_ratio_point_over_molien_m3\": {:.4},\n    \"geomean_col_ratio_point_over_molien_all\": {:.4},\n    \"max_abs_rel_col_slope_diff_vs_generic_molien_pct\": {:.4}\n  }},\n  \"p3_degree_and_controls\": {{\n    \"max_abs_rel_deg_slope_diff_vs_generic_molien_pct\": {:.4},\n    \"gamma_invariance_checks_passed\": {},\n    \"gamma_invariance_violations\": {},\n    \"sparsity_checks_passed\": {},\n    \"max_aa_rel_gap_col_pct\": {:.4},\n    \"replay_exact_matches\": {},\n    \"replay_tested\": {},\n    \"negative_control_j0_shuffled_p12289\": {{\n      \"beta_col_m2\": {:.6},\n      \"generic_beta_col_m2\": {:.6},\n      \"rel_diff_m2_pct\": {:.4},\n      \"beta_col_m3\": {:.6},\n      \"generic_beta_col_m3\": {:.6},\n      \"rel_diff_m3_pct\": {:.4}\n    }}\n  }},\n  \"falsifier_fired\": {},\n  \"series_slopes\": [\n{}\n  ],\n  \"special_vs_generic\": [\n{}\n  ],\n  \"rep0_planted_sat_cells\": [\n{}\n  ]\n}}\n",
        root_seed,
        msolve_bin,
        cells.len(),
        cells.len() * 2,
        total_wall_s,
        bijection_agreements,
        cells.len(),
        cells.len() - bijection_agreements,
        twist_fallback_cells,
        ratio_m2,
        ratio_m3,
        ratio_all,
        max_abs_rel_col_diff_molien * 100.0,
        max_abs_rel_deg_diff_molien * 100.0,
        gamma_checks_passed,
        gamma_violations,
        sparsity_checks_passed,
        max_aa_rel_gap * 100.0,
        replay_exact,
        replay_tested,
        neg_ctrl_slopes[0],
        gen_12289_m2,
        neg_ctrl_rel_m2 * 100.0,
        neg_ctrl_slopes[1],
        gen_12289_m3,
        neg_ctrl_rel_m3 * 100.0,
        falsifier_fired,
        series_json.join(",\n"),
        stratum_comparisons_json.join(",\n"),
        sample_cells_json.join(",\n"),
    );

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output parent dir");
        }
    }
    fs::write(out_path, summary_json).expect("write results-summary.json");

    println!(
        "M5-MOLIEN-SLOPE complete in {:.2}s: P1={}/{} exact, geomean col ratio m=2 {:.2}x / m=3 {:.2}x / overall {:.2}x, max |delta beta_col| = {:.2}%, max |delta beta_deg| = {:.2}%, replay {}/{}, falsifier_fired={}",
        total_wall_s,
        bijection_agreements,
        cells.len(),
        ratio_m2,
        ratio_m3,
        ratio_all,
        max_abs_rel_col_diff_molien * 100.0,
        max_abs_rel_deg_diff_molien * 100.0,
        replay_exact,
        replay_tested,
        falsifier_fired,
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results-summary.json");
    let mut msolve_bin = DEFAULT_MSOLVE.to_string();
    let mut otto_arm: Option<String> = None;

    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = PathBuf::from(&args[i]);
            }
            "--msolve" => {
                i += 1;
                msolve_bin = args[i].clone();
            }
            "--otto-arm" => {
                i += 1;
                otto_arm = Some(args[i].clone());
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    if let Some(arm) = otto_arm {
        run_otto_arm(&msolve_bin, &arm);
    } else {
        run_full_sweep(&msolve_bin, &out_path);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_s3_molien_and_cm_invariances() {
        for &p in &PRIMES_DEFAULT {
            let (beta, _, _) = find_roots_of_unity_mod48(p);
            let mut rng = SplitMix64::new(p ^ 0x1234_5678);
            for _ in 0..128 {
                let a = rng.range(p);
                let b = rng.range(p);
                let x1 = rng.range(p);
                let x2 = rng.range(p);
                let xr = rng.range(p);
                let s1 = add_mod(x1, x2, p);
                let s2 = mul_mod(x1, x2, p);

                let pt_poly = s3_point_poly(xr, a, b, p);
                let mol_poly = s3_molien_poly(xr, a, b, p);
                let v_pt = pt_poly.eval(&[x1, x2, 0, 0]);
                let v_mol = mol_poly.eval(&[s1, s2, 0, 0]);
                let v_num = semaev_s3_numeric(x1, x2, xr, a, b, p);
                assert_eq!(v_pt, v_mol);
                assert_eq!(v_pt, v_num);

                // j = 0 (A = 0): diagonal scaling by beta multiplies S_3 by beta^4 = beta
                let v_j0 = semaev_s3_numeric(x1, x2, xr, 0, b, p);
                let v_j0_scaled = semaev_s3_numeric(
                    mul_mod(beta, x1, p),
                    mul_mod(beta, x2, p),
                    mul_mod(beta, xr, p),
                    0,
                    b,
                    p,
                );
                assert_eq!(v_j0_scaled, mul_mod(beta, v_j0, p));

                // j = 1728 (B = 0): diagonal negation leaves S_3 strictly invariant
                let v_j1728 = semaev_s3_numeric(x1, x2, xr, a, 0, p);
                let v_j1728_neg = semaev_s3_numeric(
                    neg_mod(x1, p),
                    neg_mod(x2, p),
                    neg_mod(xr, p),
                    a,
                    0,
                    p,
                );
                assert_eq!(v_j1728_neg, v_j1728);
            }
        }
    }

    #[test]
    fn test_s4_molien_polynomial_identity_and_symmetry() {
        let p = 12289u64;
        let mut rng = SplitMix64::new(0x5454_2026);
        for _ in 0..16 {
            let a = rng.range(p);
            let b = rng.range(p);
            let xr = rng.range(p);
            let (s4_pt, s4_mol) = s4_point_and_molien_polys(xr, a, b, p);
            assert_eq!(s4_pt.total_degree(), 12);
            assert!(s4_mol.total_degree() <= 4);

            for _ in 0..32 {
                let x1 = rng.range(p);
                let x2 = rng.range(p);
                let x3 = rng.range(p);
                let e1 = add_mod(add_mod(x1, x2, p), x3, p);
                let e2 = add_mod(
                    add_mod(mul_mod(x1, x2, p), mul_mod(x1, x3, p), p),
                    mul_mod(x2, x3, p),
                    p,
                );
                let e3 = mul_mod(mul_mod(x1, x2, p), x3, p);
                let val_pt = s4_pt.eval(&[x1, x2, x3, 0]);
                let val_mol = s4_mol.eval(&[e1, e2, e3, 0]);
                let val_num = semaev_s4_numeric(x1, x2, x3, xr, a, b, p);
                assert_eq!(val_pt, val_mol);
                assert_eq!(val_pt, val_num);
                // All S_3 permutations
                assert_eq!(val_pt, s4_pt.eval(&[x2, x1, x3, 0]));
                assert_eq!(val_pt, s4_pt.eval(&[x3, x2, x1, 0]));
                assert_eq!(val_pt, s4_pt.eval(&[x2, x3, x1, 0]));
            }
        }
    }

    #[test]
    fn test_gamma_invariant_bases_all_strata() {
        for &p in &PRIMES_DEFAULT {
            for stratum in Stratum::all() {
                let mut rng = SplitMix64::new(stream_seed(ROOT_SEED_DEFAULT, p, stratum, 0));
                let fix = build_curve_fixture(p, stratum, &mut rng);
                for &n in &BASE_SIZES_V {
                    let v = fix.base_of_size(n);
                    assert_eq!(v.len(), n);
                    assert!(
                        fix.verify_gamma_invariance(&v),
                        "Gamma invariance failed for p={p}, stratum={}",
                        stratum.name()
                    );
                }
            }
        }
    }

    #[test]
    fn test_msolve_three_way_bijection_all_strata_smoke() {
        let p = 769u64;
        for stratum in Stratum::all() {
            let mut rng = SplitMix64::new(stream_seed(ROOT_SEED_DEFAULT, p, stratum, 0));
            let fix = build_curve_fixture(p, stratum, &mut rng);
            let v = fix.base_of_size(6);
            for &m in &ARITIES_M {
                let tpair = select_targets(&fix, &v, m, &mut rng);
                for (xr, want_sat) in [(tpair.sat_xr, true), (tpair.unsat_xr, false)] {
                    let (ora_sat, _) = exhaustive_distinct_oracle(&fix, &v, m, xr);
                    assert_eq!(ora_sat, want_sat);
                    let m_pt = run_msolve(
                        DEFAULT_MSOLVE,
                        &build_system(&fix, &v, m, xr, Presentation::PointLevel),
                    );
                    let m_mol = run_msolve(
                        DEFAULT_MSOLVE,
                        &build_system(&fix, &v, m, xr, Presentation::MolienSym),
                    );
                    assert_eq!(m_pt.sat, want_sat);
                    assert_eq!(m_mol.sat, want_sat);
                }
            }
        }
    }
}
