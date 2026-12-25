#![forbid(unsafe_code)]

//! Mythos M3 (`M3-EPSILON-PARITY-20261221`):
//! Exact denominator-cleared two-point integral Weierstrass lifts `E_0 / Z` of
//! `(G, Q = [k]G)` on ordinary prime-order curves `E / F_p` (`p in {4099, 16411, 65537}`),
//! evaluating global root numbers `w(E_0) in {-1, +1}` and algebraic 2-descent /
//! 2-torsion invariants via batched PARI/GP (`/usr/bin/gp -q`) against 19 hardcore
//! predicates of `k`.

use std::env;
use std::fmt;
use std::fs;
use std::io::Write;
use std::process::{Command, Stdio};
use std::time::Instant;

const ROOT_SEED: u64 = 2026122103;
const CONFIRM_ROOT_SEED: u64 = 2026122199;
const PLANTED_CONTROL_SEED: u64 = 2026122177;
const OTTO_SHUFFLE_SEED: u64 = 2026122155;

const PRIMES: [u64; 3] = [4099, 16411, 65537];
const CURVES_PER_PRIME: usize = 2;
const SAMPLES_PER_CELL: usize = 1000;
const CONFIRM_SAMPLES_PER_CURVE: usize = 3000;
const PANEL_4099_SAMPLES_PER_RULE: usize = 100;
const LINEAR_MASK_COUNT: usize = 16;
const PREDICATE_COUNT: usize = 3 + LINEAR_MASK_COUNT;
const GP_BATCH_SIZE: usize = 500;
const PLANTED_AGREE_PPM: u64 = 850_000;

/// Exact 512-bit signed two's-complement integer (`[u64; 8]`, little-endian limbs).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct I512([u64; 8]);

impl I512 {
    const ZERO: Self = Self([0; 8]);

    fn from_i64(v: i64) -> Self {
        Self::from_i128(i128::from(v))
    }

    fn from_i128(v: i128) -> Self {
        let sign_ext = if v < 0 { u64::MAX } else { 0 };
        let bits = v as u128;
        Self([
            bits as u64,
            (bits >> 64) as u64,
            sign_ext,
            sign_ext,
            sign_ext,
            sign_ext,
            sign_ext,
            sign_ext,
        ])
    }

    fn is_zero(self) -> bool {
        self == Self::ZERO
    }

    fn is_negative(self) -> bool {
        (self.0[7] >> 63) != 0
    }

    fn signum(self) -> i32 {
        if self.is_zero() {
            0
        } else if self.is_negative() {
            -1
        } else {
            1
        }
    }

    fn bit_not(self) -> Self {
        let mut out = [0u64; 8];
        for (i, &w) in self.0.iter().enumerate() {
            out[i] = !w;
        }
        Self(out)
    }

    fn add(self, rhs: Self) -> Self {
        let mut out = [0u64; 8];
        let mut carry = 0u128;
        for (i, slot) in out.iter_mut().enumerate() {
            let sum = u128::from(self.0[i]) + u128::from(rhs.0[i]) + carry;
            *slot = sum as u64;
            carry = sum >> 64;
        }
        Self(out)
    }

    fn neg(self) -> Self {
        self.bit_not().add(Self([1, 0, 0, 0, 0, 0, 0, 0]))
    }

    fn sub(self, rhs: Self) -> Self {
        self.add(rhs.neg())
    }

    fn abs_unsigned(self) -> [u64; 8] {
        if self.is_negative() {
            self.neg().0
        } else {
            self.0
        }
    }

    fn mul(self, rhs: Self) -> Self {
        let mut out = [0u64; 8];
        for i in 0..8 {
            let mut carry = 0u128;
            for j in 0..(8 - i) {
                let prod = u128::from(self.0[i]) * u128::from(rhs.0[j])
                    + u128::from(out[i + j])
                    + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
        }
        Self(out)
    }

    fn pow_u32(self, mut exp: u32) -> Self {
        let mut base = self;
        let mut acc = Self::from_i64(1);
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = acc.mul(base);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(base);
            }
        }
        acc
    }

    fn rem_euclid_u64(self, m: u64) -> u64 {
        assert!(m > 0, "modulus must be positive");
        let limbs = self.abs_unsigned();
        let mut rem = 0u128;
        let m128 = u128::from(m);
        for i in (0..8).rev() {
            rem = ((rem << 64) | u128::from(limbs[i])) % m128;
        }
        let r = rem as u64;
        if self.is_negative() && r != 0 {
            m - r
        } else {
            r
        }
    }

    fn to_decimal_string(self) -> String {
        if self.is_zero() {
            return "0".to_string();
        }
        let neg = self.is_negative();
        let mut limbs = self.abs_unsigned();
        let mut chunks: Vec<u64> = Vec::new();
        let base: u128 = 10_000_000_000_000_000_000; // 10^19 < 2^64
        loop {
            if limbs == [0; 8] {
                break;
            }
            let mut rem = 0u128;
            for i in (0..8).rev() {
                let cur = (rem << 64) | u128::from(limbs[i]);
                limbs[i] = (cur / base) as u64;
                rem = cur % base;
            }
            chunks.push(rem as u64);
        }
        let mut s = String::new();
        if neg {
            s.push('-');
        }
        if let Some(&top) = chunks.last() {
            s.push_str(&top.to_string());
            for &c in chunks[..chunks.len() - 1].iter().rev() {
                s.push_str(&format!("{c:019}"));
            }
        }
        s
    }
}

impl fmt::Display for I512 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_decimal_string())
    }
}

/// Deterministic SplitMix64 PRNG.
#[derive(Clone)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn from_stream(root: u64, tag1: u64, tag2: u64, tag3: u64) -> Self {
        let mut sm = Self::new(root);
        let a = sm.next_u64() ^ tag1.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let b = sm.next_u64() ^ tag2.wrapping_mul(0xBF58_476D_1CE4_E5B9);
        let c = sm.next_u64() ^ tag3.wrapping_mul(0x94D0_49BB_1331_11EB);
        Self::new(a ^ b.rotate_left(21) ^ c.rotate_left(43))
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform unbiased draw in `[0, bound)`.
    fn next_below(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let x = self.next_u64();
            if x < zone {
                return x % bound;
            }
        }
    }
}

fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { m - (b - a) }
}

fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

fn mod_inv(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "cannot invert zero mod p");
    mod_pow(a % p, p - 2, p)
}

fn legendre_symbol(a: u64, p: u64) -> i32 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = mod_pow(r, (p - 1) / 2, p);
    if e == 1 { 1 } else { -1 }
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

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
struct CurveFp {
    id: String,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    trace: i64,
    j_inv: u64,
    gx: u64,
    gy: u64,
}

impl CurveFp {
    fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    fn contains(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine(x, y) => x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x),
        }
    }

    fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Infinity, q) => q,
            (p, EcPoint::Infinity) => p,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return EcPoint::Infinity;
                    }
                    let three_x1_sq = mod_mul(3 % self.p, mod_mul(x1, x1, self.p), self.p);
                    let num = mod_add(three_x1_sq, self.a, self.p);
                    let den = mod_inv(mod_mul(2 % self.p, y1, self.p), self.p);
                    let lam = mod_mul(num, den, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_inv(mod_sub(x2, x1, self.p), self.p);
                    let lam = mod_mul(num, den, self.p);
                    let x3 = mod_sub(
                        mod_sub(mod_mul(lam, lam, self.p), x1, self.p),
                        x2,
                        self.p,
                    );
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    fn scalar_mul(&self, mut k: u64, pt: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        let mut base = pt;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    fn generator(&self) -> EcPoint {
        EcPoint::Affine(self.gx, self.gy)
    }
}

fn curve_cardinality_fp(p: u64, a: u64, b: u64) -> u64 {
    let mut count = 1i64;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let x3 = mod_mul(x2, x, p);
        let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
        count += 1 + i64::from(legendre_symbol(rhs, p));
    }
    count as u64
}

fn find_sqrt_mod_p(rhs: u64, p: u64) -> Option<u64> {
    if rhs == 0 || legendre_symbol(rhs, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let y = mod_pow(rhs, (p + 1) / 4, p);
        let y_min = y.min(p - y);
        return Some(y_min);
    }
    // Deterministic Tonelli-Shanks for p = 1 mod 4 (e.g. p = 65537).
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(rhs, q, p);
    let mut r = mod_pow(rhs, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
            assert!(i < m);
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r.min(p - r))
}

fn discover_curve_panel() -> Vec<CurveFp> {
    let mut panel = Vec::with_capacity(PRIMES.len() * CURVES_PER_PRIME);
    for &p in &PRIMES {
        assert!(is_prime_u64(p));
        let mut seen_j: Vec<u64> = Vec::new();
        let mut found = 0usize;
        'outer: for a in 1..=20 {
            for b in 1..=50 {
                let a3 = mod_mul(mod_mul(a, a, p), a, p);
                let b2 = mod_mul(b, b, p);
                let disc_core = mod_add(mod_mul(4 % p, a3, p), mod_mul(27 % p, b2, p), p);
                if disc_core == 0 {
                    continue;
                }
                let j_num = mod_mul(1728 % p, mod_mul(4 % p, a3, p), p);
                let j_inv = mod_mul(j_num, mod_inv(disc_core, p), p);
                if j_inv == 0 || j_inv == (1728 % p) || seen_j.contains(&j_inv) {
                    continue;
                }
                let r = curve_cardinality_fp(p, a, b);
                if r == p || !is_prime_u64(r) {
                    continue;
                }
                let mut gx = 0u64;
                let mut gy = 0u64;
                for x in 1..p {
                    let x2 = mod_mul(x, x, p);
                    let x3 = mod_mul(x2, x, p);
                    let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
                    if let Some(y) = find_sqrt_mod_p(rhs, p) {
                        gx = x;
                        gy = y;
                        break;
                    }
                }
                assert!(gx > 0 && gy > 0);
                let id = format!("p{p}-c{found}");
                let trace = (p as i64) + 1 - (r as i64);
                let curve = CurveFp {
                    id,
                    p,
                    a,
                    b,
                    r,
                    trace,
                    j_inv,
                    gx,
                    gy,
                };
                assert!(curve.contains(curve.generator()));
                assert_eq!(curve.scalar_mul(r, curve.generator()), EcPoint::Infinity);
                seen_j.push(j_inv);
                panel.push(curve);
                found += 1;
                if found >= CURVES_PER_PRIME {
                    break 'outer;
                }
            }
        }
        assert_eq!(found, CURVES_PER_PRIME);
    }
    panel
}

fn bit_length_u64(v: u64) -> u32 {
    64 - v.leading_zeros()
}

fn generate_linear_masks(root_seed: u64, curve_idx: usize, r: u64) -> [u64; LINEAR_MASK_COUNT] {
    let mut rng = SplitMix64::from_stream(root_seed, 0x4D41_534B, curve_idx as u64, r);
    let bits = bit_length_u64(r - 1);
    let max_mask = (1u64 << bits) - 1;
    assert!(max_mask >= 2 + LINEAR_MASK_COUNT as u64);
    let span = max_mask - 1; // masks in [2, max_mask]
    let mut out = [0u64; LINEAR_MASK_COUNT];
    let mut idx = 0usize;
    while idx < LINEAR_MASK_COUNT {
        let cand = 2 + rng.next_below(span);
        if !out[..idx].contains(&cand) {
            out[idx] = cand;
            idx += 1;
        }
    }
    out
}

fn predicate_names(masks: &[u64; LINEAR_MASK_COUNT]) -> Vec<String> {
    let mut names = Vec::with_capacity(PREDICATE_COUNT);
    names.push("LSB(k)".to_string());
    names.push("MSB(k)".to_string());
    names.push("Legendre(k/r)".to_string());
    for (j, &m) in masks.iter().enumerate() {
        names.push(format!("GL_{j:02}(mask=0x{m:x})"));
    }
    names
}

fn evaluate_predicates(k: u64, r: u64, masks: &[u64; LINEAR_MASK_COUNT]) -> [i32; PREDICATE_COUNT] {
    let mut preds = [0i32; PREDICATE_COUNT];
    preds[0] = if (k & 1) != 0 { 1 } else { -1 };
    preds[1] = if 2 * k > r { 1 } else { -1 };
    preds[2] = legendre_symbol(k, r);
    assert!(preds[2] == 1 || preds[2] == -1);
    for (j, &m) in masks.iter().enumerate() {
        let parity = (k & m).count_ones() & 1;
        preds[3 + j] = if parity == 1 { 1 } else { -1 };
    }
    preds
}

#[derive(Clone, Debug)]
struct IntegralLift {
    k: u64,
    xg: i64,
    yg: i64,
    xq: i64,
    yq: i64,
    d: i64,
    a4: I512,
    a6: I512,
    pg_x: I512,
    pg_y: I512,
    pq_x: I512,
    pq_y: I512,
    disc_sign: i32,
}

impl IntegralLift {
    fn construct(k: u64, xg: i64, yg: i64, xq: i64, yq: i64) -> Self {
        let d = xg - xq;
        assert!(d != 0, "lifted points must have distinct x-coordinates");
        let xg128 = i128::from(xg);
        let yg128 = i128::from(yg);
        let xq128 = i128::from(xq);
        let yq128 = i128::from(yq);
        let rg = yg128 * yg128 - xg128 * xg128 * xg128;
        let rq = yq128 * yq128 - xq128 * xq128 * xq128;

        let d_big = I512::from_i64(d);
        let d2 = d_big.pow_u32(2);
        let d3 = d_big.pow_u32(3);
        let d5 = d_big.pow_u32(5);

        let rg_big = I512::from_i128(rg);
        let rq_big = I512::from_i128(rq);
        let xg_big = I512::from_i64(xg);
        let yg_big = I512::from_i64(yg);
        let xq_big = I512::from_i64(xq);
        let yq_big = I512::from_i64(yq);

        let a4 = d3.mul(rg_big.sub(rq_big));
        let a6 = d5.mul(xg_big.mul(rq_big).sub(xq_big.mul(rg_big)));
        let pg_x = d2.mul(xg_big);
        let pg_y = d3.mul(yg_big);
        let pq_x = d2.mul(xq_big);
        let pq_y = d3.mul(yq_big);

        // disc(E_0) = -16 * (4 * A4^3 + 27 * A6^2).
        let core = I512::from_i64(4)
            .mul(a4.pow_u32(3))
            .add(I512::from_i64(27).mul(a6.pow_u32(2)));
        let disc_sign = -core.signum();

        Self {
            k,
            xg,
            yg,
            xq,
            yq,
            d,
            a4,
            a6,
            pg_x,
            pg_y,
            pq_x,
            pq_y,
            disc_sign,
        }
    }

    fn verify_algebra(&self, curve: &CurveFp) -> bool {
        let lhs_g = self.pg_y.pow_u32(2);
        let rhs_g = self
            .pg_x
            .pow_u32(3)
            .add(self.a4.mul(self.pg_x))
            .add(self.a6);
        if lhs_g != rhs_g {
            return false;
        }
        let lhs_q = self.pq_y.pow_u32(2);
        let rhs_q = self
            .pq_x
            .pow_u32(3)
            .add(self.a4.mul(self.pq_x))
            .add(self.a6);
        if lhs_q != rhs_q {
            return false;
        }
        if self.disc_sign == 0 {
            return false;
        }
        let p = curve.p;
        let d_mod = I512::from_i64(self.d).rem_euclid_u64(p);
        if d_mod == 0 {
            return false;
        }
        if I512::from_i64(self.xg).rem_euclid_u64(p) != curve.gx
            || I512::from_i64(self.yg).rem_euclid_u64(p) != curve.gy
        {
            return false;
        }
        let xq_mod = I512::from_i64(self.xq).rem_euclid_u64(p);
        let yq_mod = I512::from_i64(self.yq).rem_euclid_u64(p);
        if !curve.contains(EcPoint::Affine(xq_mod, yq_mod)) {
            return false;
        }
        let d4 = mod_pow(d_mod, 4, p);
        let d6 = mod_pow(d_mod, 6, p);
        let want_a4 = mod_mul(d4, curve.a, p);
        let want_a6 = mod_mul(d6, curve.b, p);
        self.a4.rem_euclid_u64(p) == want_a4 && self.a6.rem_euclid_u64(p) == want_a6
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum LiftRule {
    Minimal,
    Randomized,
}

impl LiftRule {
    fn as_str(self) -> &'static str {
        match self {
            Self::Minimal => "minimal_lift",
            Self::Randomized => "randomized_lift",
        }
    }

    fn tag(self) -> u64 {
        match self {
            Self::Minimal => 1,
            Self::Randomized => 2,
        }
    }
}

fn sample_lifts(
    curve: &CurveFp,
    curve_idx: usize,
    rule: LiftRule,
    base_seed: u64,
    stream_kind: u64,
    count: usize,
) -> Vec<IntegralLift> {
    let mut rng = SplitMix64::from_stream(
        base_seed,
        stream_kind,
        curve_idx as u64,
        rule.tag(),
    );
    let p_i64 = curve.p as i64;
    let shifts = [-2i64, -1, 0, 1, 2];
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        // Uniform scalar k in {2, 3, ..., r - 2} so Q != O, +-G and x_Q != x_G mod p.
        let k = 2 + rng.next_below(curve.r - 3);
        let q = curve.scalar_mul(k, curve.generator());
        let EcPoint::Affine(xq_mod, yq_mod) = q else {
            panic!("k in [2, r-2] cannot produce Infinity on prime-order curve");
        };
        assert_ne!(xq_mod, curve.gx);
        let (xg, yg, xq, yq) = match rule {
            LiftRule::Minimal => (
                curve.gx as i64,
                curve.gy as i64,
                xq_mod as i64,
                yq_mod as i64,
            ),
            LiftRule::Randomized => {
                let m1 = shifts[rng.next_below(5) as usize];
                let m2 = shifts[rng.next_below(5) as usize];
                let m3 = shifts[rng.next_below(5) as usize];
                let m4 = shifts[rng.next_below(5) as usize];
                (
                    (curve.gx as i64) + m1 * p_i64,
                    (curve.gy as i64) + m2 * p_i64,
                    (xq_mod as i64) + m3 * p_i64,
                    (yq_mod as i64) + m4 * p_i64,
                )
            }
        };
        out.push(IntegralLift::construct(k, xg, yg, xq, yq));
    }
    out
}

fn eval_root_numbers_gp(lifts: &[IntegralLift], batch_size: usize) -> Vec<i32> {
    let mut all = Vec::with_capacity(lifts.len());
    for chunk in lifts.chunks(batch_size) {
        let mut script = String::with_capacity(chunk.len() * 140 + 32);
        for lift in chunk {
            script.push_str("print(ellrootno(ellinit([0,0,0,");
            script.push_str(&lift.a4.to_decimal_string());
            script.push(',');
            script.push_str(&lift.a6.to_decimal_string());
            script.push_str("])));\n");
        }
        script.push_str("quit;\n");

        let mut child = Command::new("/usr/bin/gp")
            .arg("-q")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .expect("failed to spawn /usr/bin/gp");
        child
            .stdin
            .as_mut()
            .expect("gp stdin missing")
            .write_all(script.as_bytes())
            .expect("failed writing gp script");
        let output = child.wait_with_output().expect("failed waiting on gp");
        assert!(
            output.status.success(),
            "gp -q failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let stdout = String::from_utf8(output.stdout).expect("non-utf8 gp output");
        let lines: Vec<&str> = stdout.lines().map(str::trim).filter(|s| !s.is_empty()).collect();
        assert_eq!(
            lines.len(),
            chunk.len(),
            "gp output line count mismatch ({} vs {})",
            lines.len(),
            chunk.len()
        );
        for line in lines {
            let w: i32 = line.parse().expect("invalid ellrootno integer");
            assert!(w == 1 || w == -1, "unexpected root number {w}");
            all.push(w);
        }
    }
    all
}

#[derive(Clone, Debug)]
struct Panel2DescentRow {
    w: i32,
    r_min: i32,
    r_max: i32,
    two_torsion_roots: i32,
    torsion_order: i32,
    indep_rank_ge_2: bool,
    conductor_bits: u32,
}

fn eval_panel_2descent_gp(lifts: &[IntegralLift]) -> (Vec<Panel2DescentRow>, bool) {
    let mut rows = Vec::with_capacity(lifts.len());
    let mut analytic_overflowed_8mb = false;
    if let Some(first) = lifts.first() {
        let diag_script = format!(
            "E=ellinit([0,0,0,{},{}]); Em=ellminimalmodel(E); \
             ar=iferr(ellanalyticrank(Em), e, [-999, 0]); print(ar[1]); quit;\n",
            first.a4, first.a6
        );
        let mut child = Command::new("/usr/bin/gp")
            .arg("-q")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .expect("failed spawning gp for analytic rank diagnostic");
        child
            .stdin
            .as_mut()
            .expect("gp stdin")
            .write_all(diag_script.as_bytes())
            .expect("write gp diag");
        let out = child.wait_with_output().expect("wait gp diag");
        let text = String::from_utf8_lossy(&out.stdout);
        if text.trim() == "-999" {
            analytic_overflowed_8mb = true;
        }
    }

    for chunk in lifts.chunks(50) {
        let mut script = String::with_capacity(chunk.len() * 420 + 64);
        for lift in chunk {
            script.push_str(&format!(
                "E=ellinit([0,0,0,{a4},{a6}]); \
                 Em=ellminimalmodel(E,&urst); \
                 pts=ellchangepoint([[{pgx},{pgy}],[{pqx},{pqy}]],urst); \
                 hm=matdet(ellheightmatrix(Em,pts)); \
                 cond_bits=logint(ellglobalred(Em)[1],2)+1; \
                 t2=#nfroots(,x^3+({a4})*x+({a6})); \
                 tors=elltors(Em)[1]; \
                 w=ellrootno(Em); \
                 rk_raw=alarm(1,iferr(ellrank(Em,0,pts),e,[-1,-1,0,[]])); \
                 rk=if(type(rk_raw)==\"t_ERROR\",[-1,-1,0,[]],rk_raw); \
                 print(w,\" \",rk[1],\" \",rk[2],\" \",t2,\" \",tors,\" \",if(hm>1e-6,1,0),\" \",cond_bits);\n",
                a4 = lift.a4,
                a6 = lift.a6,
                pgx = lift.pg_x,
                pgy = lift.pg_y,
                pqx = lift.pq_x,
                pqy = lift.pq_y,
            ));
        }
        script.push_str("quit;\n");
        let mut child = Command::new("/usr/bin/gp")
            .args(["-q", "-s", "128M"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .expect("failed spawning gp for 2-descent panel");
        child
            .stdin
            .as_mut()
            .expect("gp stdin")
            .write_all(script.as_bytes())
            .expect("write gp 2-descent");
        let out = child.wait_with_output().expect("wait gp 2-descent");
        assert!(
            out.status.success(),
            "gp 2-descent failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let stdout = String::from_utf8(out.stdout).expect("utf8");
        let lines: Vec<&str> = stdout.lines().map(str::trim).filter(|s| !s.is_empty()).collect();
        assert_eq!(lines.len(), chunk.len());
        for line in lines {
            let parts: Vec<&str> = line.split_whitespace().collect();
            assert_eq!(parts.len(), 7, "unexpected 2-descent line: {line}");
            rows.push(Panel2DescentRow {
                w: parts[0].parse().unwrap(),
                r_min: parts[1].parse().unwrap(),
                r_max: parts[2].parse().unwrap(),
                two_torsion_roots: parts[3].parse().unwrap(),
                torsion_order: parts[4].parse().unwrap(),
                indep_rank_ge_2: parts[5] == "1",
                conductor_bits: parts[6].parse().unwrap(),
            });
        }
    }
    (rows, analytic_overflowed_8mb)
}

fn pearson_corr(xs: &[i32], ys: &[i32]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.is_empty() {
        return 0.0;
    }
    let mx = xs.iter().map(|&v| f64::from(v)).sum::<f64>() / n;
    let my = ys.iter().map(|&v| f64::from(v)).sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = f64::from(x) - mx;
        let dy = f64::from(y) - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    let denom = (dx2 * dy2).sqrt();
    if denom <= 1e-15 {
        0.0
    } else {
        num / denom
    }
}

fn generate_planted_lsb_channel(
    lifts: &[IntegralLift],
    curve_idx: usize,
    rule: LiftRule,
    seed: u64,
) -> Vec<i32> {
    let mut rng = SplitMix64::from_stream(seed, 0x504C_414E, curve_idx as u64, rule.tag());
    let mut out = Vec::with_capacity(lifts.len());
    for lift in lifts {
        let lsb = if (lift.k & 1) != 0 { 1 } else { -1 };
        let agree = rng.next_below(1_000_000) < PLANTED_AGREE_PPM;
        out.push(if agree { lsb } else { -lsb });
    }
    out
}

#[derive(Clone, Debug)]
struct CellSummary {
    curve_id: String,
    p: u64,
    r: u64,
    rule: LiftRule,
    samples: usize,
    algebraic_mismatches: usize,
    w_plus_count: usize,
    w_minus_count: usize,
    corrs: [f64; PREDICATE_COUNT],
    max_abs_rho: f64,
    max_pred_idx: usize,
    disc_sign_rho: f64,
    planted_lsb_rho: f64,
}

fn evaluate_cell(
    curve: &CurveFp,
    curve_idx: usize,
    masks: &[u64; LINEAR_MASK_COUNT],
    rule: LiftRule,
    lifts: &[IntegralLift],
    ws: &[i32],
    planted_seed: u64,
) -> CellSummary {
    let mut algebraic_mismatches = 0usize;
    let mut disc_signs = Vec::with_capacity(lifts.len());
    let mut pred_cols: Vec<Vec<i32>> = (0..PREDICATE_COUNT)
        .map(|_| Vec::with_capacity(lifts.len()))
        .collect();
    for lift in lifts {
        if !lift.verify_algebra(curve) {
            algebraic_mismatches += 1;
        }
        disc_signs.push(lift.disc_sign);
        let pvals = evaluate_predicates(lift.k, curve.r, masks);
        for j in 0..PREDICATE_COUNT {
            pred_cols[j].push(pvals[j]);
        }
    }
    let mut corrs = [0.0f64; PREDICATE_COUNT];
    let mut max_abs_rho = 0.0f64;
    let mut max_pred_idx = 0usize;
    for j in 0..PREDICATE_COUNT {
        let rho = pearson_corr(ws, &pred_cols[j]);
        corrs[j] = rho;
        if rho.abs() > max_abs_rho {
            max_abs_rho = rho.abs();
            max_pred_idx = j;
        }
    }
    let disc_sign_rho = pearson_corr(ws, &disc_signs);
    let planted = generate_planted_lsb_channel(lifts, curve_idx, rule, planted_seed);
    let planted_lsb_rho = pearson_corr(&planted, &pred_cols[0]);
    let w_plus_count = ws.iter().filter(|&&w| w == 1).count();
    let w_minus_count = ws.len() - w_plus_count;
    CellSummary {
        curve_id: curve.id.clone(),
        p: curve.p,
        r: curve.r,
        rule,
        samples: lifts.len(),
        algebraic_mismatches,
        w_plus_count,
        w_minus_count,
        corrs,
        max_abs_rho,
        max_pred_idx,
        disc_sign_rho,
        planted_lsb_rho,
    }
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 4);
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            _ => out.push(ch),
        }
    }
    out
}

fn run_otto_arm(arm: &str, seed: u64, metrics_path: &str) {
    let panel = discover_curve_panel();
    let samples_per_curve = 40usize; // 6 * 40 = 240 global lifts per Otto seed
    let mut total_mismatches = 0usize;
    let mut max_abs_rho_ppm = 0i64;
    let mut sum_abs_lsb_rho_ppm = 0i64;

    for (cidx, curve) in panel.iter().enumerate() {
        let masks = generate_linear_masks(ROOT_SEED, cidx, curve.r);
        let lifts = sample_lifts(
            curve,
            cidx,
            LiftRule::Randomized,
            ROOT_SEED ^ seed.wrapping_mul(0x517C_C1B7_2722_0A95),
            0x4F54_544F,
            samples_per_curve,
        );
        for lift in &lifts {
            if !lift.verify_algebra(curve) {
                total_mismatches += 1;
            }
        }
        let mut pred_cols: Vec<Vec<i32>> = (0..PREDICATE_COUNT)
            .map(|_| Vec::with_capacity(samples_per_curve))
            .collect();
        for lift in &lifts {
            let pv = evaluate_predicates(lift.k, curve.r, &masks);
            for j in 0..PREDICATE_COUNT {
                pred_cols[j].push(pv[j]);
            }
        }

        let obs: Vec<i32> = match arm {
            "planted_baseline" | "planted_aa_control" | "planted_base" | "planted_aa" => {
                generate_planted_lsb_channel(
                    &lifts,
                    cidx,
                    LiftRule::Randomized,
                    PLANTED_CONTROL_SEED ^ seed.wrapping_mul(0x9E37_79B9_7F4A_7C15),
                )
            }
            "randomized_lift" => eval_root_numbers_gp(&lifts, GP_BATCH_SIZE),
            "shuffled_null_control" | "shuffled_base" | "shuffled_aa" => {
                let mut ws = eval_root_numbers_gp(&lifts, GP_BATCH_SIZE);
                let mut shuf = SplitMix64::from_stream(OTTO_SHUFFLE_SEED, seed, cidx as u64, 99);
                for i in (1..ws.len()).rev() {
                    let j = shuf.next_below((i + 1) as u64) as usize;
                    ws.swap(i, j);
                }
                ws
            }
            other => panic!("unknown otto arm: {other}"),
        };

        let lsb_rho = pearson_corr(&obs, &pred_cols[0]);
        sum_abs_lsb_rho_ppm += (lsb_rho.abs() * 1_000_000.0).round() as i64;
        for col in &pred_cols {
            let rho = pearson_corr(&obs, col);
            let ppm = (rho.abs() * 1_000_000.0).round() as i64;
            if ppm > max_abs_rho_ppm {
                max_abs_rho_ppm = ppm;
            }
        }
    }

    let mean_abs_lsb_rho_ppm = sum_abs_lsb_rho_ppm / (panel.len() as i64);
    let json = format!(
        "{{\"algebraic_mismatches\":{},\"max_abs_rho_ppm\":{},\"mean_abs_lsb_rho_ppm\":{}}}\n",
        total_mismatches, max_abs_rho_ppm, mean_abs_lsb_rho_ppm
    );
    fs::write(metrics_path, json).expect("failed writing OTTO_METRICS");
}

fn run_full_study(out_path: &str) {
    let t0 = Instant::now();
    let panel = discover_curve_panel();
    let mut curve_masks: Vec<[u64; LINEAR_MASK_COUNT]> = Vec::with_capacity(panel.len());
    for (cidx, curve) in panel.iter().enumerate() {
        curve_masks.push(generate_linear_masks(ROOT_SEED, cidx, curve.r));
    }

    let mut cells: Vec<CellSummary> = Vec::with_capacity(panel.len() * 2);
    let mut panel_4099_lifts_min: Vec<IntegralLift> = Vec::new();
    let mut panel_4099_lifts_rnd: Vec<IntegralLift> = Vec::new();

    for (cidx, curve) in panel.iter().enumerate() {
        for &rule in &[LiftRule::Minimal, LiftRule::Randomized] {
            let lifts = sample_lifts(
                curve,
                cidx,
                rule,
                ROOT_SEED,
                0x5343_524E,
                SAMPLES_PER_CELL,
            );
            if cidx == 0 {
                match rule {
                    LiftRule::Minimal => {
                        panel_4099_lifts_min = lifts[..PANEL_4099_SAMPLES_PER_RULE].to_vec();
                    }
                    LiftRule::Randomized => {
                        panel_4099_lifts_rnd = lifts[..PANEL_4099_SAMPLES_PER_RULE].to_vec();
                    }
                }
            }
            let ws = eval_root_numbers_gp(&lifts, GP_BATCH_SIZE);
            let summary = evaluate_cell(
                curve,
                cidx,
                &curve_masks[cidx],
                rule,
                &lifts,
                &ws,
                PLANTED_CONTROL_SEED,
            );
            cells.push(summary);
        }
    }

    // Check Stage-1 consistent-sign |rho| > 0.05 across >= 2 curves under randomized_lift.
    let rnd_cells: Vec<(usize, &CellSummary)> = cells
        .iter()
        .filter(|c| c.rule == LiftRule::Randomized)
        .enumerate()
        .collect();

    #[derive(Clone, Debug)]
    struct Stage1Flag {
        pred_idx: usize,
        sign: i32,
        flagged_curves: Vec<usize>,
    }

    let mut stage1_flags: Vec<Stage1Flag> = Vec::new();
    let mut curves_needing_confirm: Vec<usize> = Vec::new();
    for pidx in 0..PREDICATE_COUNT {
        let pos_curves: Vec<usize> = rnd_cells
            .iter()
            .filter(|(_, c)| c.corrs[pidx] > 0.05)
            .map(|(cidx, _)| *cidx)
            .collect();
        let neg_curves: Vec<usize> = rnd_cells
            .iter()
            .filter(|(_, c)| c.corrs[pidx] < -0.05)
            .map(|(cidx, _)| *cidx)
            .collect();
        if pos_curves.len() >= 2 {
            for &ci in &pos_curves {
                if !curves_needing_confirm.contains(&ci) {
                    curves_needing_confirm.push(ci);
                }
            }
            stage1_flags.push(Stage1Flag {
                pred_idx: pidx,
                sign: 1,
                flagged_curves: pos_curves,
            });
        }
        if neg_curves.len() >= 2 {
            for &ci in &neg_curves {
                if !curves_needing_confirm.contains(&ci) {
                    curves_needing_confirm.push(ci);
                }
            }
            stage1_flags.push(Stage1Flag {
                pred_idx: pidx,
                sign: -1,
                flagged_curves: neg_curves,
            });
        }
    }
    curves_needing_confirm.sort_unstable();

    // Stage 2 held-out confirmation on any flagged curves (N_confirm = 3,000 fresh scalars).
    let mut confirm_cells: Vec<(usize, CellSummary)> = Vec::new();
    for &cidx in &curves_needing_confirm {
        let curve = &panel[cidx];
        let lifts = sample_lifts(
            curve,
            cidx,
            LiftRule::Randomized,
            CONFIRM_ROOT_SEED,
            0x434F_4E46,
            CONFIRM_SAMPLES_PER_CURVE,
        );
        let ws = eval_root_numbers_gp(&lifts, GP_BATCH_SIZE);
        let summary = evaluate_cell(
            curve,
            cidx,
            &curve_masks[cidx],
            LiftRule::Randomized,
            &lifts,
            &ws,
            PLANTED_CONTROL_SEED ^ 0xFFFF,
        );
        confirm_cells.push((cidx, summary));
    }

    let mut replicated_predicates: Vec<(usize, i32, Vec<usize>)> = Vec::new();
    for flag in &stage1_flags {
        let mut confirmed_curves = Vec::new();
        for &cidx in &flag.flagged_curves {
            if let Some((_, csum)) = confirm_cells.iter().find(|(ci, _)| *ci == cidx) {
                let rho2 = csum.corrs[flag.pred_idx];
                if (flag.sign == 1 && rho2 > 0.05) || (flag.sign == -1 && rho2 < -0.05) {
                    confirmed_curves.push(cidx);
                }
            }
        }
        if confirmed_curves.len() >= 2 {
            replicated_predicates.push((flag.pred_idx, flag.sign, confirmed_curves));
        }
    }

    // Also inspect minimal_lift Stage-1 consistent-sign > 0.05 counts for diagnostic reporting.
    let min_cells: Vec<(usize, &CellSummary)> = cells
        .iter()
        .filter(|c| c.rule == LiftRule::Minimal)
        .enumerate()
        .collect();
    let mut minimal_stage1_gt_005_pairs = 0usize;
    for pidx in 0..PREDICATE_COUNT {
        let pos = min_cells.iter().filter(|(_, c)| c.corrs[pidx] > 0.05).count();
        let neg = min_cells.iter().filter(|(_, c)| c.corrs[pidx] < -0.05).count();
        if pos >= 2 || neg >= 2 {
            minimal_stage1_gt_005_pairs += 1;
        }
    }

    // Run 200-lift 2-descent / 2-torsion / height-independence panel on p4099-c0.
    let mut panel_4099_all = Vec::with_capacity(2 * PANEL_4099_SAMPLES_PER_RULE);
    panel_4099_all.extend(panel_4099_lifts_min.iter().cloned());
    panel_4099_all.extend(panel_4099_lifts_rnd.iter().cloned());
    let (panel_rows, analytic_overflowed_8mb) = eval_panel_2descent_gp(&panel_4099_all);

    let mut converged_2descent = 0usize;
    let mut exact_rank_pinned = 0usize;
    let mut selmer_parity_matches = 0usize;
    let mut nontrivial_2torsion = 0usize;
    let mut nontrivial_full_torsion = 0usize;
    let mut indep_height_rank_ge_2 = 0usize;
    let mut r_max_even_eq_2 = 0usize;
    let mut r_max_even_ge_4 = 0usize;
    let mut r_max_odd_eq_3 = 0usize;
    let mut r_max_other = 0usize;
    let mut conductor_bits_list: Vec<u32> = Vec::with_capacity(panel_rows.len());

    let mut conv_selmer_signs_min: Vec<i32> = Vec::new();
    let mut conv_preds_min: Vec<[i32; PREDICATE_COUNT]> = Vec::new();
    let mut conv_selmer_signs_rnd: Vec<i32> = Vec::new();
    let mut conv_preds_rnd: Vec<[i32; PREDICATE_COUNT]> = Vec::new();

    for (idx, (lift, row)) in panel_4099_all.iter().zip(panel_rows.iter()).enumerate() {
        conductor_bits_list.push(row.conductor_bits);
        if row.two_torsion_roots > 0 {
            nontrivial_2torsion += 1;
        }
        if row.torsion_order > 1 {
            nontrivial_full_torsion += 1;
        }
        if row.indep_rank_ge_2 {
            indep_height_rank_ge_2 += 1;
        }
        if row.r_max >= 0 {
            converged_2descent += 1;
            if row.r_min == row.r_max {
                exact_rank_pinned += 1;
            }
            let selmer_sign = if row.r_max % 2 == 0 { 1 } else { -1 };
            if selmer_sign == row.w {
                selmer_parity_matches += 1;
            }
            match row.r_max {
                2 => r_max_even_eq_2 += 1,
                3 => r_max_odd_eq_3 += 1,
                r if r >= 4 && r % 2 == 0 => r_max_even_ge_4 += 1,
                _ => r_max_other += 1,
            }
            let pv = evaluate_predicates(lift.k, panel[0].r, &curve_masks[0]);
            if idx < PANEL_4099_SAMPLES_PER_RULE {
                conv_selmer_signs_min.push(selmer_sign);
                conv_preds_min.push(pv);
            } else {
                conv_selmer_signs_rnd.push(selmer_sign);
                conv_preds_rnd.push(pv);
            }
        }
    }
    conductor_bits_list.sort_unstable();
    let median_conductor_bits = conductor_bits_list[conductor_bits_list.len() / 2];

    let mut conv_w_vec: Vec<i32> = Vec::with_capacity(converged_2descent);
    let mut conv_selmer_vec: Vec<i32> = Vec::with_capacity(converged_2descent);
    for row in &panel_rows {
        if row.r_max >= 0 {
            conv_w_vec.push(row.w);
            conv_selmer_vec.push(if row.r_max % 2 == 0 { 1 } else { -1 });
        }
    }
    let selmer_vs_rootno_rho = pearson_corr(&conv_w_vec, &conv_selmer_vec);

    let max_2descent_pred_rho = |signs: &[i32], preds: &[[i32; PREDICATE_COUNT]]| -> f64 {
        let mut best = 0.0f64;
        for j in 0..PREDICATE_COUNT {
            let col: Vec<i32> = preds.iter().map(|p| p[j]).collect();
            let r = pearson_corr(signs, &col).abs();
            if r > best {
                best = r;
            }
        }
        best
    };
    let max_abs_rho_2descent_min = max_2descent_pred_rho(&conv_selmer_signs_min, &conv_preds_min);
    let max_abs_rho_2descent_rnd = max_2descent_pred_rho(&conv_selmer_signs_rnd, &conv_preds_rnd);

    let total_screen_lifts: usize = cells.iter().map(|c| c.samples).sum();
    let total_confirm_lifts: usize = confirm_cells.iter().map(|(_, c)| c.samples).sum();
    let total_algebraic_mismatches: usize = cells.iter().map(|c| c.algebraic_mismatches).sum::<usize>()
        + confirm_cells.iter().map(|(_, c)| c.algebraic_mismatches).sum::<usize>();

    let max_abs_rho_screen = cells
        .iter()
        .map(|c| c.max_abs_rho)
        .fold(0.0f64, f64::max);
    let max_abs_rho_minimal = cells
        .iter()
        .filter(|c| c.rule == LiftRule::Minimal)
        .map(|c| c.max_abs_rho)
        .fold(0.0f64, f64::max);
    let max_abs_rho_randomized = cells
        .iter()
        .filter(|c| c.rule == LiftRule::Randomized)
        .map(|c| c.max_abs_rho)
        .fold(0.0f64, f64::max);
    let max_abs_disc_sign_rho = cells
        .iter()
        .map(|c| c.disc_sign_rho.abs())
        .fold(0.0f64, f64::max);
    let min_planted_lsb_rho = cells
        .iter()
        .map(|c| c.planted_lsb_rho.abs())
        .fold(1.0f64, f64::min);
    let mean_planted_lsb_rho =
        cells.iter().map(|c| c.planted_lsb_rho.abs()).sum::<f64>() / (cells.len() as f64);

    let falsifier_fired = !replicated_predicates.is_empty();
    let wall_s = t0.elapsed().as_secs_f64();

    // Serialize deterministic JSON summary.
    let mut j = String::with_capacity(32_768);
    j.push_str("{\n");
    j.push_str("  \"schema\": \"m3-epsilon-parity-results/v1\",\n");
    j.push_str("  \"study_id\": \"M3-EPSILON-PARITY-20261221\",\n");
    j.push_str(&format!("  \"wall_seconds\": {wall_s:.4},\n"));
    j.push_str(&format!("  \"falsifier_fired\": {falsifier_fired},\n"));
    j.push_str(&format!("  \"total_screen_lifts\": {total_screen_lifts},\n"));
    j.push_str(&format!("  \"total_confirm_lifts\": {total_confirm_lifts},\n"));
    j.push_str(&format!(
        "  \"total_algebraic_mismatches\": {total_algebraic_mismatches},\n"
    ));
    j.push_str(&format!(
        "  \"max_abs_rho_all_228_cells\": {max_abs_rho_screen:.6},\n"
    ));
    j.push_str(&format!(
        "  \"max_abs_rho_minimal_114_cells\": {max_abs_rho_minimal:.6},\n"
    ));
    j.push_str(&format!(
        "  \"max_abs_rho_randomized_114_cells\": {max_abs_rho_randomized:.6},\n"
    ));
    j.push_str(&format!(
        "  \"stage1_randomized_consistent_sign_gt_005_predicates\": {},\n",
        stage1_flags.len()
    ));
    j.push_str(&format!(
        "  \"stage1_minimal_consistent_sign_gt_005_predicates\": {minimal_stage1_gt_005_pairs},\n"
    ));
    j.push_str(&format!(
        "  \"stage2_confirmed_replicated_gt_005_predicates\": {},\n",
        replicated_predicates.len()
    ));
    j.push_str(&format!(
        "  \"max_abs_archimedean_disc_sign_rho\": {max_abs_disc_sign_rho:.6},\n"
    ));
    j.push_str(&format!(
        "  \"min_planted_lsb_control_rho\": {min_planted_lsb_rho:.6},\n"
    ));
    j.push_str(&format!(
        "  \"mean_planted_lsb_control_rho\": {mean_planted_lsb_rho:.6},\n"
    ));

    // Panel curves metadata
    j.push_str("  \"curves\": [\n");
    for (i, c) in panel.iter().enumerate() {
        let masks_hex: Vec<String> = curve_masks[i].iter().map(|m| format!("\"0x{m:x}\"")).collect();
        j.push_str(&format!(
            "    {{\"id\": \"{}\", \"p\": {}, \"a\": {}, \"b\": {}, \"r\": {}, \"trace\": {}, \"j_inv\": {}, \"gx\": {}, \"gy\": {}, \"linear_masks\": [{}]}}{}\n",
            json_escape(&c.id),
            c.p,
            c.a,
            c.b,
            c.r,
            c.trace,
            c.j_inv,
            c.gx,
            c.gy,
            masks_hex.join(", "),
            if i + 1 < panel.len() { "," } else { "" }
        ));
    }
    j.push_str("  ],\n");

    // 12 primary cells
    j.push_str("  \"screen_cells\": [\n");
    for (idx, cell) in cells.iter().enumerate() {
        let cidx = panel.iter().position(|c| c.id == cell.curve_id).unwrap();
        let pnames = predicate_names(&curve_masks[cidx]);
        let corr_strs: Vec<String> = cell
            .corrs
            .iter()
            .enumerate()
            .map(|(pi, &v)| format!("{{\"predicate\": \"{}\", \"rho\": {v:.6}}}", json_escape(&pnames[pi])))
            .collect();
        j.push_str(&format!(
            "    {{\"curve_id\": \"{}\", \"p\": {}, \"r\": {}, \"rule\": \"{}\", \"samples\": {}, \"algebraic_mismatches\": {}, \"w_plus_count\": {}, \"w_minus_count\": {}, \"lsb_rho\": {:.6}, \"msb_rho\": {:.6}, \"legendre_rho\": {:.6}, \"max_abs_rho\": {:.6}, \"max_predicate\": \"{}\", \"disc_sign_rho\": {:.6}, \"planted_lsb_rho\": {:.6}, \"predicates\": [{}]}}{}\n",
            json_escape(&cell.curve_id),
            cell.p,
            cell.r,
            cell.rule.as_str(),
            cell.samples,
            cell.algebraic_mismatches,
            cell.w_plus_count,
            cell.w_minus_count,
            cell.corrs[0],
            cell.corrs[1],
            cell.corrs[2],
            cell.max_abs_rho,
            json_escape(&pnames[cell.max_pred_idx]),
            cell.disc_sign_rho,
            cell.planted_lsb_rho,
            corr_strs.join(", "),
            if idx + 1 < cells.len() { "," } else { "" }
        ));
    }
    j.push_str("  ],\n");

    // Stage-1 flags & Stage-2 confirmation details
    j.push_str("  \"stage1_flags\": [\n");
    for (i, fl) in stage1_flags.iter().enumerate() {
        let cnames: Vec<String> = fl
            .flagged_curves
            .iter()
            .map(|&ci| format!("\"{}\"", panel[ci].id))
            .collect();
        j.push_str(&format!(
            "    {{\"predicate_index\": {}, \"sign\": {}, \"flagged_curves\": [{}]}}{}\n",
            fl.pred_idx,
            fl.sign,
            cnames.join(", "),
            if i + 1 < stage1_flags.len() { "," } else { "" }
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"stage2_confirm_cells\": [\n");
    for (idx, (cidx, cell)) in confirm_cells.iter().enumerate() {
        let pnames = predicate_names(&curve_masks[*cidx]);
        let corr_strs: Vec<String> = cell
            .corrs
            .iter()
            .enumerate()
            .map(|(pi, &v)| format!("{{\"predicate\": \"{}\", \"rho\": {v:.6}}}", json_escape(&pnames[pi])))
            .collect();
        j.push_str(&format!(
            "    {{\"curve_id\": \"{}\", \"samples\": {}, \"algebraic_mismatches\": {}, \"max_abs_rho\": {:.6}, \"max_predicate\": \"{}\", \"predicates\": [{}]}}{}\n",
            json_escape(&cell.curve_id),
            cell.samples,
            cell.algebraic_mismatches,
            cell.max_abs_rho,
            json_escape(&pnames[cell.max_pred_idx]),
            corr_strs.join(", "),
            if idx + 1 < confirm_cells.len() { "," } else { "" }
        ));
    }
    j.push_str("  ],\n");

    // Panel 4099 2-descent & 2-torsion summary
    j.push_str("  \"panel_4099_2descent\": {\n");
    j.push_str("    \"curve_id\": \"p4099-c0\",\n");
    j.push_str(&format!(
        "    \"total_samples\": {},\n",
        panel_rows.len()
    ));
    j.push_str(&format!(
        "    \"converged_2descent_count\": {converged_2descent},\n"
    ));
    j.push_str(&format!(
        "    \"exact_rank_pinned_count\": {exact_rank_pinned},\n"
    ));
    j.push_str(&format!(
        "    \"selmer_parity_matches_rootno\": {selmer_parity_matches},\n"
    ));
    j.push_str(&format!(
        "    \"selmer_vs_rootno_rho\": {selmer_vs_rootno_rho:.6},\n"
    ));
    j.push_str(&format!(
        "    \"indep_height_rank_ge_2_count\": {indep_height_rank_ge_2},\n"
    ));
    j.push_str(&format!(
        "    \"nontrivial_2torsion_count\": {nontrivial_2torsion},\n"
    ));
    j.push_str(&format!(
        "    \"nontrivial_full_torsion_count\": {nontrivial_full_torsion},\n"
    ));
    j.push_str(&format!(
        "    \"r_max_eq_2_count\": {r_max_even_eq_2},\n"
    ));
    j.push_str(&format!(
        "    \"r_max_eq_3_count\": {r_max_odd_eq_3},\n"
    ));
    j.push_str(&format!(
        "    \"r_max_even_ge_4_count\": {r_max_even_ge_4},\n"
    ));
    j.push_str(&format!(
        "    \"r_max_other_count\": {r_max_other},\n"
    ));
    j.push_str(&format!(
        "    \"median_conductor_bits\": {median_conductor_bits},\n"
    ));
    j.push_str(&format!(
        "    \"ellanalyticrank_default_8mb_overflowed\": {analytic_overflowed_8mb},\n"
    ));
    j.push_str(&format!(
        "    \"max_abs_rho_2descent_parity_minimal\": {max_abs_rho_2descent_min:.6},\n"
    ));
    j.push_str(&format!(
        "    \"max_abs_rho_2descent_parity_randomized\": {max_abs_rho_2descent_rnd:.6}\n"
    ));
    j.push_str("  }\n");
    j.push_str("}\n");

    fs::write(out_path, j).expect("failed writing results-summary.json");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut otto_seed: Option<u64> = None;
    let mut otto_metrics: Option<String> = None;

    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            "--otto-arm" => {
                i += 1;
                otto_arm = Some(args[i].clone());
            }
            "--otto-seed" => {
                i += 1;
                otto_seed = Some(args[i].parse().expect("invalid --otto-seed"));
            }
            "--otto-metrics" => {
                i += 1;
                otto_metrics = Some(args[i].clone());
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    if let (Some(arm), Some(seed), Some(mpath)) = (otto_arm, otto_seed, otto_metrics) {
        run_otto_arm(&arm, seed, &mpath);
        return;
    }

    if let Some(path) = out_path {
        run_full_study(&path);
        return;
    }

    panic!("usage: m3-epsilon-parity --out <results-summary.json> | --otto-arm <arm> --otto-seed <seed> --otto-metrics <path>");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn i512_arithmetic_and_decimal_roundtrip() {
        let a = I512::from_i128(-123_456_789_012_345_678_901_234_567_890i128);
        let b = I512::from_i128(987_654_321_098_765_432_109_876_543_211i128);
        let prod = a.mul(b);
        assert!(prod.is_negative());
        // Verify mod-p homomorphism on negative 200-bit product:
        for &p in &[4099u64, 16411, 65537] {
            let lhs = prod.rem_euclid_u64(p);
            let rhs = mod_mul(a.rem_euclid_u64(p), b.rem_euclid_u64(p), p);
            assert_eq!(lhs, rhs);
        }
        // Verify (a + b) * (a - b) == a^2 - b^2 at ~200 bits and cube at ~300 bits:
        let diff_sq = a.add(b).mul(a.sub(b));
        let want = a.pow_u32(2).sub(b.pow_u32(2));
        assert_eq!(diff_sq, want);
        let cube = prod.mul(a);
        assert!(!cube.is_negative());
        assert_eq!(
            cube.rem_euclid_u64(65537),
            mod_mul(prod.rem_euclid_u64(65537), a.rem_euclid_u64(65537), 65537)
        );
        assert_eq!(I512::from_i64(-42).to_decimal_string(), "-42");
        assert_eq!(I512::ZERO.to_decimal_string(), "0");
    }

    #[test]
    fn panel_discovery_matches_protocol() {
        let panel = discover_curve_panel();
        assert_eq!(panel.len(), 6);
        let expected: [(u64, u64, u64, u64, i64, u64); 6] = [
            (4099, 1, 34, 4049, 51, 4053),
            (4099, 1, 35, 4157, -57, 1538),
            (16411, 1, 36, 16657, -245, 2917),
            (16411, 1, 45, 16381, 31, 6685),
            (65537, 2, 25, 65371, 167, 45709),
            (65537, 2, 31, 65419, 119, 53796),
        ];
        for (c, &(p, a, b, r, trace, j)) in panel.iter().zip(expected.iter()) {
            assert_eq!((c.p, c.a, c.b, c.r, c.trace, c.j_inv), (p, a, b, r, trace, j));
            assert!(c.contains(c.generator()));
            assert_eq!(c.scalar_mul(c.r, c.generator()), EcPoint::Infinity);
        }
    }

    #[test]
    fn two_point_weierstrass_lift_algebra_across_all_primes() {
        let panel = discover_curve_panel();
        for (cidx, curve) in panel.iter().enumerate() {
            for &rule in &[LiftRule::Minimal, LiftRule::Randomized] {
                let lifts = sample_lifts(curve, cidx, rule, ROOT_SEED, 0x5445_5354, 32);
                for lift in &lifts {
                    assert!(
                        lift.verify_algebra(curve),
                        "algebraic lift check failed on {} ({})",
                        curve.id,
                        rule.as_str()
                    );
                }
            }
        }
    }

    #[test]
    fn pari_gp_small_conductor_analytic_and_2descent_parity() {
        // On small toy prime p = 7, y^2 = x^3 + x + 3 has points (1, sqrt(5) no), let's take
        // two explicit small integer points (1, 2) and (3, 6) -> R1 = 4 - 1 = 3, R2 = 36 - 27 = 9,
        // d = -2, A4 = -8 * (-6) = 48, A6 = -32 * (9 - 9) = 0 -> y^2 = x^3 + 48 x (tiny conductor!).
        // Also test (0, 1) and (2, 3): R1 = 1, R2 = 1, d = -2 -> A4 = 0, A6 = -32 * (-2) = 64 -> y^2 = x^3 + 64,
        // and (1, 3) and (2, 5): R1 = 8, R2 = 17, d = -1 -> A4 = -1*(8-17) = 9, A6 = -1*(17-16) = -1.
        let pairs = [(1i64, 2i64, 3i64, 6i64), (0, 1, 2, 3), (1, 3, 2, 5), (-1, 2, 2, 4)];
        let mut lifts = Vec::new();
        for (idx, &(x1, y1, x2, y2)) in pairs.iter().enumerate() {
            let l = IntegralLift::construct((idx + 2) as u64, x1, y1, x2, y2);
            assert_eq!(
                l.pg_y.pow_u32(2),
                l.pg_x.pow_u32(3).add(l.a4.mul(l.pg_x)).add(l.a6)
            );
            assert_eq!(
                l.pq_y.pow_u32(2),
                l.pq_x.pow_u32(3).add(l.a4.mul(l.pq_x)).add(l.a6)
            );
            lifts.push(l);
        }
        let ws = eval_root_numbers_gp(&lifts, 10);
        assert_eq!(ws.len(), pairs.len());

        // Cross-check exact parity (-1)^ellanalyticrank == (-1)^ellrank[2] == ellrootno on tiny conductors!
        let mut script = String::new();
        for l in &lifts {
            script.push_str(&format!(
                "E=ellinit([0,0,0,{},{}]); Em=ellminimalmodel(E); \
                 w=ellrootno(Em); ar=ellanalyticrank(Em)[1]; rk=ellrank(Em); \
                 print(w,\" \",ar,\" \",rk[1],\" \",rk[2]);\n",
                l.a4, l.a6
            ));
        }
        script.push_str("quit;\n");
        let mut child = Command::new("/usr/bin/gp")
            .arg("-q")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child
            .stdin
            .as_mut()
            .unwrap()
            .write_all(script.as_bytes())
            .unwrap();
        let out = child.wait_with_output().unwrap();
        assert!(out.status.success());
        for line in String::from_utf8(out.stdout).unwrap().lines() {
            let cols: Vec<i32> = line
                .split_whitespace()
                .map(|s| s.parse::<i32>().unwrap())
                .collect();
            let (w, ar, r1, r2) = (cols[0], cols[1], cols[2], cols[3]);
            assert_eq!(r1, r2, "2-descent must determine exact rank on small lifts");
            assert_eq!(ar, r2, "analytic rank must equal Mordell-Weil rank on small lifts");
            let parity = if ar % 2 == 0 { 1 } else { -1 };
            assert_eq!(parity, w, "analytic/Mordell-Weil parity must match ellrootno");
        }
    }

    #[test]
    fn planted_control_and_null_correlation_calibration() {
        let panel = discover_curve_panel();
        let curve = &panel[0];
        let masks = generate_linear_masks(ROOT_SEED, 0, curve.r);
        let lifts = sample_lifts(curve, 0, LiftRule::Randomized, ROOT_SEED, 0x4341_4C42, 500);
        let lsb_col: Vec<i32> = lifts
            .iter()
            .map(|l| evaluate_predicates(l.k, curve.r, &masks)[0])
            .collect();
        let planted = generate_planted_lsb_channel(&lifts, 0, LiftRule::Randomized, PLANTED_CONTROL_SEED);
        let rho_planted = pearson_corr(&planted, &lsb_col);
        assert!(
            rho_planted > 0.55,
            "planted 85% LSB control must fire > 0.55, got {rho_planted}"
        );
    }
}
