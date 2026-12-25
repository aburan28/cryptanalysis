#![forbid(unsafe_code)]

//! FAREY-NOWRAP-INTEGER-SEMAEV-20261221
//! Standalone zero-dependency measurement and Otto instrument for Half-GCD Farey
//! rational-fraction factor bases `x = u/v mod p` and the exact no-wrap / bounded-wrap
//! integer Semaev `S_3` equation `F_Z(u_1, v_1, u_2, v_2, u_R, v_R) = k * p` over `Z`.

use std::collections::HashMap;
use std::env;
use std::fs;
use std::time::Instant;

pub type Pt = Option<(u64, u64)>;

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub ops: u64,
}

impl OpCounter {
    #[inline]
    pub fn add(&mut self, n: u64) {
        self.ops = self.ops.saturating_add(n);
    }
}

#[derive(Clone, Copy, Debug)]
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

    pub fn range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct CurveSpec {
    pub idx: usize,
    pub p: u64,
    pub a: i64,
    pub b: i64,
    pub order: u64,
    pub family: &'static str,
}

#[derive(Clone, Copy, Debug)]
pub struct ScaledGridSpec {
    pub p: u64,
    pub h: i64,
    pub m_low: i64,
    pub m_mid: i64,
    pub walk_samples: usize,
}

pub const ROOT_SEED: u64 = 2_026_122_101;
pub const STRICT_NOWRAP_WALK_CAP: usize = 100_000;

pub const CURVE_PANEL: [CurveSpec; 8] = [
    CurveSpec {
        idx: 0,
        p: 100_003,
        a: 0,
        b: 2,
        order: 99_667,
        family: "y^2 = x^3 + b",
    },
    CurveSpec {
        idx: 1,
        p: 100_003,
        a: 3,
        b: 13,
        order: 100_519,
        family: "y^2 = x^3 + 3x + b",
    },
    CurveSpec {
        idx: 2,
        p: 262_147,
        a: 0,
        b: 2,
        order: 262_657,
        family: "y^2 = x^3 + b",
    },
    CurveSpec {
        idx: 3,
        p: 262_147,
        a: 3,
        b: -15,
        order: 261_329,
        family: "y^2 = x^3 + 3x + b",
    },
    CurveSpec {
        idx: 4,
        p: 1_048_583,
        a: 3,
        b: 6,
        order: 1_047_667,
        family: "y^2 = x^3 + 3x + b",
    },
    CurveSpec {
        idx: 5,
        p: 1_048_583,
        a: -3,
        b: -3,
        order: 1_046_867,
        family: "y^2 = x^3 - 3x + b (p = 2 mod 3)",
    },
    CurveSpec {
        idx: 6,
        p: 4_194_319,
        a: -3,
        b: -6,
        order: 4_193_171,
        family: "y^2 = x^3 - 3x + b (|A|,|B| <= 20)",
    },
    CurveSpec {
        idx: 7,
        p: 4_194_319,
        a: 3,
        b: 22,
        order: 4_194_599,
        family: "y^2 = x^3 + 3x + b (minimal |b| prime order)",
    },
];

pub const SCALED_GRID: [ScaledGridSpec; 4] = [
    ScaledGridSpec {
        p: 100_003,
        h: 7,
        m_low: 55,
        m_mid: 110,
        walk_samples: 40_000,
    },
    ScaledGridSpec {
        p: 262_147,
        h: 8,
        m_low: 75,
        m_mid: 150,
        walk_samples: 50_000,
    },
    ScaledGridSpec {
        p: 1_048_583,
        h: 11,
        m_low: 120,
        m_mid: 250,
        walk_samples: 80_000,
    },
    ScaledGridSpec {
        p: 4_194_319,
        h: 15,
        m_low: 190,
        m_mid: 420,
        walk_samples: 120_000,
    },
];

pub fn grid_for_prime(p: u64) -> ScaledGridSpec {
    for g in SCALED_GRID {
        if g.p == p {
            return g;
        }
    }
    panic!("missing scaled grid for p={p}");
}

// ---------- Modular and elementary number-theory primitives ----------

#[inline]
pub fn i64_mod_p(val: i64, p: u64) -> u64 {
    let rem = val.rem_euclid(p as i64);
    rem as u64
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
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
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.add(1);
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_inv(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    debug_assert!(a > 0 && a < p);
    let mut r0 = p as i64;
    let mut r1 = a as i64;
    let mut t0 = 0i64;
    let mut t1 = 1i64;
    while r1 != 0 {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        ops.add(2);
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
    }
    debug_assert_eq!(r0, 1);
    if t0 < 0 {
        (t0 + p as i64) as u64
    } else {
        t0 as u64
    }
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 1u64;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul(base, base, p, ops);
        }
    }
    acc
}

pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    let mut dummy = OpCounter::default();
    if fp_pow(n, (p - 1) / 2, p, &mut dummy) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = fp_pow(n, (p + 1) / 4, p, &mut dummy);
        let r_canon = r.min(p - r);
        return Some(r_canon);
    }
    // Tonelli-Shanks for general odd primes (used in unit tests such as p = 97).
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow(z, (p - 1) / 2, p, &mut dummy) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p, &mut dummy);
    let mut t = fp_pow(n, q, p, &mut dummy);
    let mut r = fp_pow(n, q.div_ceil(2), p, &mut dummy);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = fp_mul(t, t, p, &mut dummy);
        while tmp != 1 {
            tmp = fp_mul(tmp, tmp, p, &mut dummy);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_mul(b, b, p, &mut dummy);
        }
        m = i;
        c = fp_mul(b, b, p, &mut dummy);
        t = fp_mul(t, c, p, &mut dummy);
        r = fp_mul(r, b, p, &mut dummy);
    }
    Some(r.min(p - r))
}

/// Montgomery batch inversion of non-zero field elements (zeros map to 0).
pub fn fp_batch_inv(vals: &[u64], out: &mut [u64], p: u64, ops: &mut OpCounter) {
    assert_eq!(vals.len(), out.len());
    let mut prefix = Vec::with_capacity(vals.len());
    let mut acc = 1u64;
    let mut nonzeros = 0usize;
    for &v in vals {
        prefix.push(acc);
        if v != 0 {
            if nonzeros > 0 {
                acc = fp_mul(acc, v, p, ops);
            } else {
                acc = v;
            }
            nonzeros += 1;
        }
    }
    if nonzeros == 0 {
        out.fill(0);
        return;
    }
    let mut inv_acc = fp_inv(acc, p, ops);
    let mut seen_tail = 0usize;
    for idx in (0..vals.len()).rev() {
        let v = vals[idx];
        if v == 0 {
            out[idx] = 0;
        } else {
            seen_tail += 1;
            if seen_tail == nonzeros {
                out[idx] = inv_acc;
            } else {
                out[idx] = fp_mul(inv_acc, prefix[idx], p, ops);
                inv_acc = fp_mul(inv_acc, v, p, ops);
            }
        }
    }
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn is_prime_u64(n: u64) -> bool {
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

// ---------- Elliptic curve arithmetic ----------

#[inline]
pub fn curve_rhs(p: u64, a_mod: u64, b_mod: u64, x: u64, ops: &mut OpCounter) -> u64 {
    let x2 = fp_mul(x, x, p, ops);
    let x3 = fp_mul(x2, x, p, ops);
    let ax = fp_mul(a_mod, x, p, ops);
    fp_add(fp_add(x3, ax, p), b_mod, p)
}

pub fn on_curve(p: u64, a_mod: u64, b_mod: u64, pt: Pt) -> bool {
    match pt {
        None => true,
        Some((x, y)) => {
            let mut dummy = OpCounter::default();
            let lhs = fp_mul(y, y, p, &mut dummy);
            let rhs = curve_rhs(p, a_mod, b_mod, x, &mut dummy);
            lhs == rhs
        }
    }
}

#[inline]
pub fn ec_neg(p: u64, pt: Pt) -> Pt {
    pt.map(|(x, y)| (x, fp_neg(y, p)))
}

pub fn ec_add(p: u64, a_mod: u64, p1: Pt, p2: Pt, ops: &mut OpCounter) -> Pt {
    let (x1, y1) = match p1 {
        None => return p2,
        Some(v) => v,
    };
    let (x2, y2) = match p2 {
        None => return p1,
        Some(v) => v,
    };
    let lam = if x1 == x2 {
        if fp_add(y1, y2, p) == 0 {
            return None;
        }
        let x1_sq = fp_mul(x1, x1, p, ops);
        let three_x1_sq = fp_add(fp_add(x1_sq, x1_sq, p), x1_sq, p);
        let num = fp_add(three_x1_sq, a_mod, p);
        let den = fp_inv(fp_add(y1, y1, p), p, ops);
        fp_mul(num, den, p, ops)
    } else {
        let num = fp_sub(y2, y1, p);
        let den = fp_inv(fp_sub(x2, x1, p), p, ops);
        fp_mul(num, den, p, ops)
    };
    let lam2 = fp_mul(lam, lam, p, ops);
    let x3 = fp_sub(fp_sub(lam2, x1, p), x2, p);
    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p, ops), y1, p);
    Some((x3, y3))
}

pub fn ec_mul(p: u64, a_mod: u64, mut k: u64, mut base: Pt, ops: &mut OpCounter) -> Pt {
    let mut acc = None;
    while k > 0 {
        if k & 1 == 1 {
            acc = ec_add(p, a_mod, acc, base, ops);
        }
        k >>= 1;
        if k > 0 {
            base = ec_add(p, a_mod, base, base, ops);
        }
    }
    acc
}

pub fn deterministic_generator(spec: &CurveSpec) -> (u64, u64) {
    let a_mod = i64_mod_p(spec.a, spec.p);
    let b_mod = i64_mod_p(spec.b, spec.p);
    assert!(is_prime_u64(spec.p));
    assert!(is_prime_u64(spec.order));
    let mut dummy = OpCounter::default();
    for x in 1..spec.p {
        let rhs = curve_rhs(spec.p, a_mod, b_mod, x, &mut dummy);
        if let Some(y) = fp_sqrt(rhs, spec.p) {
            if y != 0 {
                let g = Some((x, y));
                assert_eq!(ec_mul(spec.p, a_mod, spec.order, g, &mut dummy), None);
                return (x, y);
            }
        }
    }
    panic!("no generator found on curve {}", spec.idx);
}

// ---------- Half-GCD Farey Rational Reconstruction & Factor Base ----------

/// Early-abort Euclidean Half-GCD rational reconstruction.
/// Inside the Wang-Guy-Davenport uniqueness domain `2 * m^2 < p`, returns `Some((u, v))`
/// iff `x == u / v (mod p)` has a reduced representation with `1 <= v <= m` and `|u| <= m`.
#[inline]
pub fn farey_hgcd(x: u64, p: u64, m: i64, ops: &mut OpCounter) -> Option<(i64, i64)> {
    debug_assert!(m >= 1 && x < p);
    if x == 0 {
        ops.add(1);
        return Some((0, 1));
    }
    let mut r0 = p as i64;
    let mut r1 = x as i64;
    let mut t0 = 0i64;
    let mut t1 = 1i64;
    while r1 > m {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        ops.add(2);
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
        if t1.abs() > m {
            return None;
        }
    }
    let (u, v) = if t1 >= 0 { (r1, t1) } else { (-r1, -t1) };
    if v >= 1 && v <= m && u.abs() <= m {
        Some((u, v))
    } else {
        None
    }
}

/// Exact number of reduced Farey fractions `u / v` with `1 <= v <= m` and `|u| <= m`.
pub fn farey_phi2(m: i64) -> usize {
    if m < 1 {
        return 0;
    }
    let mut count = 1usize; // (0, 1)
    for v in 1..=(m as u64) {
        for u_abs in 1..=(m as u64) {
            if gcd_u64(u_abs, v) == 1 {
                count += 2; // +u_abs/v and -u_abs/v
            }
        }
    }
    count
}

#[derive(Clone, Copy, Debug)]
pub struct FareyFbPoint {
    pub idx: usize,
    pub u: i64,
    pub v: i64,
    pub x: u64,
    pub y: u64,
    pub w_scaled: i128, // 2 * v * W(u, v)
}

pub struct FareyFactorBase {
    pub h: i64,
    pub points: Vec<FareyFbPoint>,
    pub by_uv: HashMap<(i64, i64), usize>,
    pub by_x: HashMap<u64, usize>,
}

#[inline]
pub fn box_const(a: i64, b: i64) -> i128 {
    let aa = (a as i128).abs() + 3;
    let bb = (b as i128).abs();
    aa * aa + 12 * bb
}

#[inline]
pub fn weierstrass_hom(a: i64, b: i64, u: i64, v: i64) -> i128 {
    let u = u as i128;
    let v = v as i128;
    let v2 = v * v;
    u * u * u + (a as i128) * u * v2 + (b as i128) * v2 * v
}

pub fn build_farey_fb(p: u64, a: i64, b: i64, h: i64) -> FareyFactorBase {
    assert!(2 * (h as u128) * (h as u128) < p as u128);
    let a_mod = i64_mod_p(a, p);
    let b_mod = i64_mod_p(b, p);
    let mut points = Vec::new();
    let mut by_uv = HashMap::new();
    let mut by_x = HashMap::new();
    let mut dummy = OpCounter::default();

    for v in 1..=h {
        let v_inv = fp_inv(v as u64, p, &mut dummy);
        for u in -h..=h {
            if gcd_u64(u.unsigned_abs(), v as u64) != 1 {
                continue;
            }
            let x = fp_mul(i64_mod_p(u, p), v_inv, p, &mut dummy);
            let rhs = curve_rhs(p, a_mod, b_mod, x, &mut dummy);
            if let Some(y) = fp_sqrt(rhs, p) {
                if y == 0 {
                    continue;
                }
                let idx = points.len();
                let w_scaled = 2 * (v as i128) * weierstrass_hom(a, b, u, v);
                points.push(FareyFbPoint {
                    idx,
                    u,
                    v,
                    x,
                    y,
                    w_scaled,
                });
                by_uv.insert((u, v), idx);
                by_x.insert(x, idx);
            }
        }
    }
    FareyFactorBase {
        h,
        points,
        by_uv,
        by_x,
    }
}

// ---------- Integer Semaev F_Z and exact i128 squareness / root solvers ----------

#[allow(clippy::too_many_arguments)]
pub fn f_z_i128(a: i64, b: i64, u1: i64, v1: i64, u2: i64, v2: i64, ur: i64, vr: i64) -> i128 {
    let (a, b) = (a as i128, b as i128);
    let (u1, v1) = (u1 as i128, v1 as i128);
    let (u2, v2) = (u2 as i128, v2 as i128);
    let (ur, vr) = (ur as i128, vr as i128);

    let t1 = u1 * u1 * u2 * u2 * vr * vr + u1 * u1 * v2 * v2 * ur * ur + v1 * v1 * u2 * u2 * ur * ur;
    let sym_uvv = u1 * v2 * vr + v1 * u2 * vr + v1 * v2 * ur;
    let sym_uuv = u1 * u2 * vr + u1 * v2 * ur + v1 * u2 * ur;
    let t2 = -2 * (u1 * u2 * ur) * sym_uvv;
    let t3 = -2 * a * (v1 * v2 * vr) * sym_uuv;
    let t4 = -4 * b * (v1 * v2 * vr) * sym_uvv;
    let t5 = a * a * (v1 * v1 * v2 * v2 * vr * vr);
    t1 + t2 + t3 + t4 + t5
}

/// Returns `(alpha, beta_half, gamma)` such that
/// `F_Z = alpha * u2^2 + 2 * beta_half * u2 * v2 + gamma * v2^2`.
#[inline]
pub fn biquad_coeffs_i128(
    a: i64,
    b: i64,
    u1: i64,
    v1: i64,
    ur: i64,
    vr: i64,
) -> (i128, i128, i128) {
    let (a, b) = (a as i128, b as i128);
    let (u1, v1) = (u1 as i128, v1 as i128);
    let (ur, vr) = (ur as i128, vr as i128);
    let diff = u1 * vr - v1 * ur;
    let sum = u1 * vr + v1 * ur;
    let uu = u1 * ur;
    let vv = v1 * vr;
    let alpha = diff * diff;
    let beta_half = -((uu + a * vv) * sum + 2 * b * vv * vv);
    let um = uu - a * vv;
    let gamma = um * um - 4 * b * vv * sum;
    (alpha, beta_half, gamma)
}

const fn build_qr_mask(modulus: usize) -> u128 {
    let mut mask = 0u128;
    let mut i = 0usize;
    while i < modulus {
        let r = (i * i) % modulus;
        mask |= 1u128 << r;
        i += 1;
    }
    mask
}

const QR_MASK_64: u64 = build_qr_mask(64) as u64;
const QR_MASK_63: u64 = build_qr_mask(63) as u64;
const QR_MASK_65: u128 = build_qr_mask(65);

#[inline]
pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let shift = (128 - n.leading_zeros()).div_ceil(2);
    let mut x = 1u128 << shift;
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            return x;
        }
        x = nx;
    }
}

#[inline]
pub fn is_square_i128(n: i128, ops: &mut OpCounter) -> Option<i128> {
    if n < 0 {
        return None;
    }
    let u = n as u128;
    if u == 0 {
        ops.add(1);
        return Some(0);
    }
    ops.add(1);
    if (QR_MASK_64 >> ((u as u64) & 63)) & 1 == 0 {
        return None;
    }
    let r63 = (u % 63) as u32;
    if (QR_MASK_63 >> r63) & 1 == 0 {
        return None;
    }
    let r65 = (u % 65) as u32;
    if (QR_MASK_65 >> r65) & 1 == 0 {
        return None;
    }
    ops.add(2);
    let s = isqrt_u128(u);
    if s * s == u {
        Some(s as i128)
    } else {
        None
    }
}

/// Resolves exact signs `(eps1, eps2)` in `{+1, -1}^2` such that
/// `eps1 * P_i + eps2 * P_j == target` on `E(F_p)`.
pub fn resolve_relation_signs(
    p: u64,
    a_mod: u64,
    fb: &FareyFactorBase,
    i: usize,
    j: usize,
    target: (u64, u64),
    ops: &mut OpCounter,
) -> Option<(usize, i8, usize, i8)> {
    let pi = (fb.points[i].x, fb.points[i].y);
    let pj = (fb.points[j].x, fb.points[j].y);
    for eps1 in [1i8, -1i8] {
        let p1 = if eps1 == 1 { Some(pi) } else { ec_neg(p, Some(pi)) };
        for eps2 in [1i8, -1i8] {
            if i == j && eps1 != eps2 {
                continue; // P_i - P_i = O
            }
            let p2 = if eps2 == 1 { Some(pj) } else { ec_neg(p, Some(pj)) };
            if ec_add(p, a_mod, p1, p2, ops) == Some(target) {
                return Some((i, eps1, j, eps2));
            }
        }
    }
    None
}

fn reduce_fraction_i128(num: i128, den: i128) -> Option<(i64, i64)> {
    if den == 0 {
        return None;
    }
    let (n, d) = if den > 0 { (num, den) } else { (-num, -den) };
    let g = gcd_u128(n.unsigned_abs(), d as u128) as i128;
    let u = n / g;
    let v = d / g;
    if let (Ok(u64_i), Ok(v64_i)) = (i64::try_from(u), i64::try_from(v)) {
        Some((u64_i, v64_i))
    } else {
        None
    }
}

/// Strict No-Wrap (`k = 0`) integer Semaev solver:
/// Uses `beta_half^2 - alpha * gamma = (2 v1 W1) * (2 vR WR) = s^2` over `Z`.
#[allow(clippy::too_many_arguments)]
pub fn solve_strict_nowrap_k0(
    p: u64,
    a: i64,
    b: i64,
    a_mod: u64,
    fb: &FareyFactorBase,
    ur: i64,
    vr: i64,
    target: (u64, u64),
    ops: &mut OpCounter,
) -> Option<(usize, i8, usize, i8)> {
    let wr_scaled = 2 * (vr as i128) * weierstrass_hom(a, b, ur, vr);
    ops.add(4);
    for pt1 in &fb.points {
        ops.add(1);
        let disc_q = pt1.w_scaled * wr_scaled;
        let Some(s) = is_square_i128(disc_q, ops) else {
            continue;
        };
        let (alpha, beta_half, gamma) = biquad_coeffs_i128(a, b, pt1.u, pt1.v, ur, vr);
        ops.add(6);
        if alpha == 0 {
            if let Some((u2, v2)) = reduce_fraction_i128(-gamma, 2 * beta_half) {
                if u2.abs() <= fb.h && (1..=fb.h).contains(&v2) {
                    ops.add(1);
                    if let Some(&j) = fb.by_uv.get(&(u2, v2)) {
                        if let Some(rel) =
                            resolve_relation_signs(p, a_mod, fb, pt1.idx, j, target, ops)
                        {
                            return Some(rel);
                        }
                    }
                }
            }
        } else {
            for num in [-beta_half + s, -beta_half - s] {
                if let Some((u2, v2)) = reduce_fraction_i128(num, alpha) {
                    if u2.abs() <= fb.h && (1..=fb.h).contains(&v2) {
                        ops.add(1);
                        if let Some(&j) = fb.by_uv.get(&(u2, v2)) {
                            if let Some(rel) =
                                resolve_relation_signs(p, a_mod, fb, pt1.idx, j, target, ops)
                            {
                                return Some(rel);
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

#[inline]
fn div_ceil_pos(a: i128, b: i128) -> i128 {
    debug_assert!(b > 0);
    let q = a / b;
    let r = a % b;
    if r > 0 {
        q + 1
    } else {
        q
    }
}

#[inline]
fn div_floor_pos(a: i128, b: i128) -> i128 {
    debug_assert!(b > 0);
    let q = a / b;
    let r = a % b;
    if r < 0 {
        q - 1
    } else {
        q
    }
}

/// Exact bounded-wrap integer `F_Z(u_1, v_1, u_2, v_2, u_R, v_R) = k * p` solver over `Z`.
/// Simultaneously accumulates `ideal_k0_ops` (what `k = 0` homogeneous single-discriminant
/// solving would charge if wrap-around did not break degree-2 homogeneity).
#[allow(clippy::too_many_arguments)]
pub fn solve_bounded_wrap_fz(
    p: u64,
    a: i64,
    b: i64,
    a_mod: u64,
    fb: &FareyFactorBase,
    ur: i64,
    vr: i64,
    target: (u64, u64),
    ops: &mut OpCounter,
    ideal_k0_ops: &mut OpCounter,
) -> Option<(usize, i8, usize, i8)> {
    let p_i128 = p as i128;
    let h_i128 = fb.h as i128;
    let wr_scaled = 2 * (vr as i128) * weierstrass_hom(a, b, ur, vr);
    ops.add(4);
    ideal_k0_ops.add(4);

    for pt1 in &fb.points {
        ideal_k0_ops.add(2); // 1 mul + 1 QR-mask check in idealized k=0 solver
        let (alpha, beta_half, gamma) = biquad_coeffs_i128(a, b, pt1.u, pt1.v, ur, vr);
        ops.add(6);

        // First test k = 0 homogeneously across all v2 at once.
        ops.add(1);
        let disc_q0 = pt1.w_scaled * wr_scaled;
        if let Some(s0) = is_square_i128(disc_q0, ops) {
            if alpha == 0 {
                if let Some((u2, v2)) = reduce_fraction_i128(-gamma, 2 * beta_half) {
                    if u2.abs() <= fb.h && (1..=fb.h).contains(&v2) {
                        ops.add(1);
                        if let Some(&j) = fb.by_uv.get(&(u2, v2)) {
                            if let Some(rel) =
                                resolve_relation_signs(p, a_mod, fb, pt1.idx, j, target, ops)
                            {
                                return Some(rel);
                            }
                        }
                    }
                }
            } else {
                for num in [-beta_half + s0, -beta_half - s0] {
                    if let Some((u2, v2)) = reduce_fraction_i128(num, alpha) {
                        if u2.abs() <= fb.h && (1..=fb.h).contains(&v2) {
                            ops.add(1);
                            if let Some(&j) = fb.by_uv.get(&(u2, v2)) {
                                if let Some(rel) =
                                    resolve_relation_signs(p, a_mod, fb, pt1.idx, j, target, ops)
                                {
                                    return Some(rel);
                                }
                            }
                        }
                    }
                }
            }
        }

        // Now test k != 0 wrap branches per denominator v2 in 1..=H.
        if alpha == 0 {
            for v2 in 1..=h_i128 {
                let lin = 2 * beta_half * v2;
                let c0 = gamma * v2 * v2;
                ops.add(3);
                if lin == 0 {
                    continue;
                }
                let z_a = c0 - lin * h_i128;
                let z_b = c0 + lin * h_i128;
                let (z_min, z_max) = if z_a <= z_b { (z_a, z_b) } else { (z_b, z_a) };
                let k_min = div_ceil_pos(z_min, p_i128);
                let k_max = div_floor_pos(z_max, p_i128);
                for k in k_min..=k_max {
                    if k == 0 {
                        continue;
                    }
                    ops.add(2);
                    let rhs_num = k * p_i128 - c0;
                    if rhs_num % lin == 0 {
                        let u2 = (rhs_num / lin) as i64;
                        let v2_i64 = v2 as i64;
                        if u2.abs() <= fb.h {
                            ops.add(1);
                            if let Some(&j) = fb.by_uv.get(&(u2, v2_i64)) {
                                if let Some(rel) =
                                    resolve_relation_signs(p, a_mod, fb, pt1.idx, j, target, ops)
                                {
                                    return Some(rel);
                                }
                            }
                        }
                    }
                }
            }
            continue;
        }

        let step_p = alpha * p_i128;
        ops.add(1);
        for v2 in 1..=h_i128 {
            let bh_v = beta_half * v2;
            let v2_sq = v2 * v2;
            let gv2 = gamma * v2_sq;
            let ah2 = alpha * h_i128 * h_i128;
            let bh_vh = bh_v * h_i128;
            ops.add(5);

            let z_neg = ah2 - 2 * bh_vh + gv2;
            let z_pos = ah2 + 2 * bh_vh + gv2;
            let z_max = z_neg.max(z_pos);
            // Vertex of alpha * u^2 + 2 * bh_v * u + gv2 is at u = -bh_v / alpha.
            let u_vert = (-bh_v / alpha).clamp(-h_i128, h_i128);
            let mut z_min = z_neg.min(z_pos);
            for u_cand in [
                (u_vert - 1).clamp(-h_i128, h_i128),
                u_vert,
                (u_vert + 1).clamp(-h_i128, h_i128),
            ] {
                let z_c = alpha * u_cand * u_cand + 2 * bh_v * u_cand + gv2;
                if z_c < z_min {
                    z_min = z_c;
                }
            }
            let k_min = div_ceil_pos(z_min, p_i128);
            let k_max = div_floor_pos(z_max, p_i128);
            if k_min > k_max {
                continue;
            }
            let k_span = k_max - k_min + 1;
            if k_span > 4 * h_i128 + 2 {
                // High-wrap regime: charge the exact integer wrap-branch count `nonzero_k`
                // (`1` QR-mask op per non-zero wrap `k in k_min..=k_max`), and check the
                // mathematically identical set of integer numerators `u2 in -H..=H` where
                // `z(u2) != 0` and `p | z(u2)` (`k = z(u2) / p in [k_min, k_max]`).
                let has_zero = i128::from(k_min <= 0 && 0 <= k_max);
                let nonzero_k = (k_span - has_zero).max(0) as u64;
                ops.add(2 + nonzero_k);
                for u2_i in -h_i128..=h_i128 {
                    let z_val = alpha * u2_i * u2_i + 2 * bh_v * u2_i + gv2;
                    if z_val != 0 && z_val % p_i128 == 0 {
                        ops.add(3); // survivor isqrt + root check
                        let u2 = u2_i as i64;
                        if let Some(&j) = fb.by_uv.get(&(u2, v2 as i64)) {
                            if let Some(rel) =
                                resolve_relation_signs(p, a_mod, fb, pt1.idx, j, target, ops)
                            {
                                return Some(rel);
                            }
                        }
                    }
                }
                continue;
            }
            let base_disc = disc_q0 * v2_sq;
            let mut disc_k = base_disc + k_min * step_p;
            ops.add(2);
            for k in k_min..=k_max {
                if k != 0 {
                    if let Some(s) = is_square_i128(disc_k, ops) {
                        for num in [-bh_v + s, -bh_v - s] {
                            if num % alpha == 0 {
                                let u2 = (num / alpha) as i64;
                                if u2.abs() <= fb.h {
                                    ops.add(1);
                                    if let Some(&j) = fb.by_uv.get(&(u2, v2 as i64)) {
                                        if let Some(rel) = resolve_relation_signs(
                                            p, a_mod, fb, pt1.idx, j, target, ops,
                                        ) {
                                            return Some(rel);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                disc_k += step_p;
            }
        }
    }
    None
}

// ---------- Walk table & Online Modulo-n Echelon Linear Algebra ----------

#[derive(Clone, Copy)]
pub struct WalkStep {
    pub pt: (u64, u64),
    pub c: u64,
    pub d: u64,
}

pub const WALK_PARTITIONS: usize = 32;

pub fn build_walk_state(
    spec: &CurveSpec,
    g: (u64, u64),
    q: (u64, u64),
    seed: u64,
) -> (Vec<WalkStep>, (u64, u64), u64, u64) {
    let a_mod = i64_mod_p(spec.a, spec.p);
    let mut rng = SplitMix64::new(
        ROOT_SEED
            ^ (spec.p.wrapping_mul(0x517C_C1B7_2722_0A95))
            ^ ((spec.idx as u64 + 1).wrapping_mul(0x9E37_79B9))
            ^ seed.wrapping_mul(0xBF58_476D_1CE4_E5B9),
    );
    let mut dummy = OpCounter::default();
    let mut table = Vec::with_capacity(WALK_PARTITIONS);
    for _ in 0..WALK_PARTITIONS {
        let c = rng.range(1, spec.order);
        let d = rng.range(1, spec.order);
        let cg = ec_mul(spec.p, a_mod, c, Some(g), &mut dummy);
        let dq = ec_mul(spec.p, a_mod, d, Some(q), &mut dummy);
        let pt = ec_add(spec.p, a_mod, cg, dq, &mut dummy)
            .unwrap_or(g);
        let (c_eff, d_eff) = if pt == g && ec_add(spec.p, a_mod, cg, dq, &mut dummy).is_none() {
            (1, 0)
        } else {
            (c, d)
        };
        table.push(WalkStep {
            pt,
            c: c_eff,
            d: d_eff,
        });
    }
    loop {
        let a0 = rng.range(1, spec.order);
        let b0 = rng.range(1, spec.order);
        let ag = ec_mul(spec.p, a_mod, a0, Some(g), &mut dummy);
        let bq = ec_mul(spec.p, a_mod, b0, Some(q), &mut dummy);
        if let Some(start) = ec_add(spec.p, a_mod, ag, bq, &mut dummy) {
            return (table, start, a0, b0);
        }
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
pub fn advance_ergodic_walk(
    spec: &CurveSpec,
    a_mod: u64,
    table: &[WalkStep],
    cur: &mut (u64, u64),
    a_sc: &mut u64,
    b_sc: &mut u64,
    step_rng: &mut SplitMix64,
    g: (u64, u64),
    q: (u64, u64),
    ops: &mut OpCounter,
) {
    let j = (step_rng.next_u64() as usize) & (WALK_PARTITIONS - 1);
    let step = table[j];
    if let Some(nxt) = ec_add(spec.p, a_mod, Some(*cur), Some(step.pt), ops) {
        *cur = nxt;
        *a_sc = fp_add(*a_sc, step.c, spec.order);
        *b_sc = fp_add(*b_sc, step.d, spec.order);
    } else {
        loop {
            let na = step_rng.range(1, spec.order);
            let nb = step_rng.range(1, spec.order);
            let ag = ec_mul(spec.p, a_mod, na, Some(g), ops);
            let bq = ec_mul(spec.p, a_mod, nb, Some(q), ops);
            if let Some(pt) = ec_add(spec.p, a_mod, ag, bq, ops) {
                *cur = pt;
                *a_sc = na;
                *b_sc = nb;
                break;
            }
        }
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
pub fn advance_functional_walk(
    spec: &CurveSpec,
    a_mod: u64,
    table: &[WalkStep],
    cur: &mut (u64, u64),
    a_sc: &mut u64,
    b_sc: &mut u64,
    last_j: &mut usize,
    reseed_rng: &mut SplitMix64,
    g: (u64, u64),
    q: (u64, u64),
    ops: &mut OpCounter,
) {
    let mut j = (cur.0 as usize) & (WALK_PARTITIONS - 1);
    if j == *last_j {
        j = (j + 1) & (WALK_PARTITIONS - 1);
    }
    *last_j = j;
    let step = table[j];
    if let Some(nxt) = ec_add(spec.p, a_mod, Some(*cur), Some(step.pt), ops) {
        *cur = nxt;
        *a_sc = fp_add(*a_sc, step.c, spec.order);
        *b_sc = fp_add(*b_sc, step.d, spec.order);
    } else {
        // Landed on O: deterministic fresh restart.
        loop {
            let na = reseed_rng.range(1, spec.order);
            let nb = reseed_rng.range(1, spec.order);
            let ag = ec_mul(spec.p, a_mod, na, Some(g), ops);
            let bq = ec_mul(spec.p, a_mod, nb, Some(q), ops);
            if let Some(pt) = ec_add(spec.p, a_mod, ag, bq, ops) {
                *cur = pt;
                *a_sc = na;
                *b_sc = nb;
                *last_j = WALK_PARTITIONS;
                break;
            }
        }
    }
}

/// Online Gaussian elimination over `F_n` (`n` prime).
/// Columns `0..n_fb` are `log_G(P_j)`, column `n_fb` is `x_secret` (`coeff = -b_r mod n`),
/// and column `n_fb + 1` is the RHS `a_r mod n`.
/// Because pivots in `0..n_fb` are eliminated before column `n_fb`, any pivot in column
/// `n_fb` immediately reads `1 * x_secret = rhs (mod n)`.
pub struct OnlineEchelonModN {
    pub n: u64,
    pub n_fb: usize,
    pub pivots: Vec<Option<Vec<u64>>>,
    pub indep_fb_rows: usize,
    pub solved_x: Option<u64>,
}

impl OnlineEchelonModN {
    pub fn new(n: u64, n_fb: usize) -> Self {
        Self {
            n,
            n_fb,
            pivots: vec![None; n_fb + 1],
            indep_fb_rows: 0,
            solved_x: None,
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub fn insert_relation(
        &mut self,
        i: usize,
        eps1: i8,
        j: usize,
        eps2: i8,
        a_r: u64,
        b_r: u64,
        la_ops: &mut OpCounter,
    ) -> bool {
        let width = self.n_fb + 2;
        let mut row = vec![0u64; width];
        let add_coeff = |slot: &mut u64, sgn: i8, n: u64| {
            let delta = if sgn > 0 { 1 } else { n - 1 };
            *slot = fp_add(*slot, delta, n);
        };
        add_coeff(&mut row[i], eps1, self.n);
        add_coeff(&mut row[j], eps2, self.n);
        row[self.n_fb] = fp_neg(b_r % self.n, self.n);
        row[self.n_fb + 1] = a_r % self.n;

        for col in 0..=self.n_fb {
            let c = row[col];
            if c == 0 {
                continue;
            }
            if let Some(piv) = &self.pivots[col] {
                for k in col..width {
                    let pk = piv[k];
                    if pk != 0 {
                        let prod = fp_mul(c, pk, self.n, la_ops);
                        row[k] = fp_sub(row[k], prod, self.n);
                    }
                }
            } else {
                let inv = fp_inv(c, self.n, la_ops);
                row[col] = 1;
                for val in row.iter_mut().take(width).skip(col + 1) {
                    if *val != 0 {
                        *val = fp_mul(*val, inv, self.n, la_ops);
                    }
                }
                if col == self.n_fb {
                    self.solved_x = Some(row[self.n_fb + 1]);
                } else {
                    self.indep_fb_rows += 1;
                }
                self.pivots[col] = Some(row);
                return true;
            }
        }
        // Dependent row: algebraic consistency demands RHS == 0 mod n!
        assert_eq!(
            row[self.n_fb + 1],
            0,
            "inconsistent dependent relation mod n"
        );
        false
    }
}

// ---------- Arm 1: Strict No-Wrap Box Verification & Starvation Census ----------

#[derive(Clone, Debug)]
pub struct StrictNoWrapCurveSummary {
    pub p: u64,
    pub a: i64,
    pub b: i64,
    pub c_ab: i128,
    pub subboxes_swept: usize,
    pub strict_triples_checked: usize,
    pub strict_wrap_exceptions: usize,
    pub strict_disc_nonsquare_exceptions: usize,
    pub strict_solver_recalls: usize,
    pub h_nw: i64,
    pub m_nw: i64,
    pub n_fb_nw: usize,
    pub curve_total_farey_m_nw: usize,
    pub curve_decomp_all_nw: usize,
    pub curve_decomp_nondoubling_nw: usize,
    pub walk_steps_nw: usize,
    pub walk_hgcd_survivors_nw: usize,
    pub walk_relations_nw: usize,
    pub walk_charged_ops_nw: u64,
    pub analytical_expected_ops_per_rel_nw: f64,
}

pub fn run_strict_nowrap_arm(spec: &CurveSpec) -> StrictNoWrapCurveSummary {
    let c_ab = box_const(spec.a, spec.b);
    let p_i128 = spec.p as i128;
    let a_mod = i64_mod_p(spec.a, spec.p);
    let b_mod = i64_mod_p(spec.b, spec.p);

    // 1. Exhaustive sweep of all strict sub-boxes (H >= 1, M_max(H) >= 1) with C(A,B)*H^4*M^2 < p.
    let mut subboxes_swept = 0usize;
    let mut strict_triples_checked = 0usize;
    let mut strict_wrap_exceptions = 0usize;
    let mut strict_disc_nonsquare_exceptions = 0usize;
    let mut strict_solver_recalls = 0usize;

    let mut h = 1i64;
    loop {
        let h4 = (h as i128).pow(4);
        let max_m2 = (p_i128 - 1) / (c_ab * h4);
        if max_m2 < 1 {
            break;
        }
        let mut m_max = isqrt_u128(max_m2 as u128) as i64;
        // Also enforce 2 * M^2 < p for strict Half-GCD bijection.
        while 2 * (m_max as i128) * (m_max as i128) >= p_i128 {
            m_max -= 1;
        }
        if m_max < 1 {
            break;
        }
        assert!(c_ab * h4 * (m_max as i128) * (m_max as i128) < p_i128);
        subboxes_swept += 1;

        let fb = build_farey_fb(spec.p, spec.a, spec.b, h);
        let mut dummy = OpCounter::default();
        for i in 0..fb.points.len() {
            let pi = fb.points[i];
            for j in i..fb.points.len() {
                let pj = fb.points[j];
                let signs: &[i8] = if i == j { &[1] } else { &[1, -1] };
                for &sgn in signs {
                    let p2 = if sgn == 1 {
                        Some((pj.x, pj.y))
                    } else {
                        ec_neg(spec.p, Some((pj.x, pj.y)))
                    };
                    let Some(r_pt) = ec_add(spec.p, a_mod, Some((pi.x, pi.y)), p2, &mut dummy)
                    else {
                        continue;
                    };
                    let Some((ur, vr)) = farey_hgcd(r_pt.0, spec.p, m_max, &mut dummy) else {
                        continue;
                    };
                    strict_triples_checked += 1;
                    let fz = f_z_i128(spec.a, spec.b, pi.u, pi.v, pj.u, pj.v, ur, vr);
                    assert_eq!(fz.rem_euclid(p_i128), 0);
                    if fz != 0 {
                        strict_wrap_exceptions += 1;
                    }
                    let wr_scaled = 2 * (vr as i128) * weierstrass_hom(spec.a, spec.b, ur, vr);
                    if is_square_i128(pi.w_scaled * wr_scaled, &mut dummy).is_none() {
                        strict_disc_nonsquare_exceptions += 1;
                    }
                    if let Some((ri, e1, rj, e2)) = solve_strict_nowrap_k0(
                        spec.p,
                        spec.a,
                        spec.b,
                        a_mod,
                        &fb,
                        ur,
                        vr,
                        r_pt,
                        &mut dummy,
                    ) {
                        let lhs1 = if e1 == 1 {
                            Some((fb.points[ri].x, fb.points[ri].y))
                        } else {
                            ec_neg(spec.p, Some((fb.points[ri].x, fb.points[ri].y)))
                        };
                        let lhs2 = if e2 == 1 {
                            Some((fb.points[rj].x, fb.points[rj].y))
                        } else {
                            ec_neg(spec.p, Some((fb.points[rj].x, fb.points[rj].y)))
                        };
                        assert_eq!(ec_add(spec.p, a_mod, lhs1, lhs2, &mut dummy), Some(r_pt));
                        strict_solver_recalls += 1;
                    }
                }
            }
        }
        h += 1;
    }

    // 2. Balanced strict no-wrap box (H_nw, M_nw) with C(A, B) * H_nw^4 * M_nw^2 < p.
    let mut h_nw = (((spec.p as f64) / (c_ab as f64)).powf(1.0 / 6.0).floor() as i64).max(2);
    while c_ab * (h_nw as i128).pow(4) * 4 >= p_i128 && h_nw > 1 {
        h_nw -= 1;
    }
    let m_nw_sq = ((p_i128 - 1) / (c_ab * (h_nw as i128).pow(4))).max(1);
    let m_nw = (isqrt_u128(m_nw_sq as u128) as i64).max(1);
    assert!(c_ab * (h_nw as i128).pow(4) * (m_nw as i128).pow(2) < p_i128);

    let fb_nw = build_farey_fb(spec.p, spec.a, spec.b, h_nw);
    let n_fb_nw = fb_nw.points.len();
    let mut decomp_all = HashMap::<u64, bool>::new(); // x -> has_nondoubling
    let mut dummy = OpCounter::default();
    for i in 0..n_fb_nw {
        let pi = fb_nw.points[i];
        for j in i..n_fb_nw {
            let pj = fb_nw.points[j];
            let signs: &[i8] = if i == j { &[1] } else { &[1, -1] };
            for &sgn in signs {
                let p2 = if sgn == 1 {
                    Some((pj.x, pj.y))
                } else {
                    ec_neg(spec.p, Some((pj.x, pj.y)))
                };
                if let Some(r_pt) = ec_add(spec.p, a_mod, Some((pi.x, pi.y)), p2, &mut dummy) {
                    let entry = decomp_all.entry(r_pt.0).or_insert(false);
                    if i != j {
                        *entry = true;
                    }
                }
            }
        }
    }

    let mut curve_total_farey_m_nw = 0usize;
    let mut curve_decomp_all_nw = 0usize;
    let mut curve_decomp_nondoubling_nw = 0usize;
    for v in 1..=m_nw {
        let v_inv = fp_inv(v as u64, spec.p, &mut dummy);
        for u in -m_nw..=m_nw {
            if gcd_u64(u.unsigned_abs(), v as u64) != 1 {
                continue;
            }
            let x = fp_mul(i64_mod_p(u, spec.p), v_inv, spec.p, &mut dummy);
            let rhs = curve_rhs(spec.p, a_mod, b_mod, x, &mut dummy);
            if fp_sqrt(rhs, spec.p).is_some() {
                curve_total_farey_m_nw += 1;
                if let Some(&is_nondoub) = decomp_all.get(&x) {
                    curve_decomp_all_nw += 1;
                    if is_nondoub {
                        curve_decomp_nondoubling_nw += 1;
                    }
                }
            }
        }
    }

    // 3. Walk collector in balanced strict no-wrap box (primary seeds 1 and 2).
    let g = deterministic_generator(spec);
    let mut walk_steps_nw = 0usize;
    let mut walk_hgcd_survivors_nw = 0usize;
    let mut walk_relations_nw = 0usize;
    let mut ops_nw = OpCounter::default();

    for seed in [1u64, 2u64] {
        let mut srng = SplitMix64::new(ROOT_SEED ^ (spec.p << 7) ^ seed);
        let x_sec = srng.range(2, spec.order - 1);
        let q = ec_mul(spec.p, a_mod, x_sec, Some(g), &mut dummy).unwrap();
        let (table, mut cur, mut a_sc, mut b_sc) = build_walk_state(spec, g, q, seed);
        let mut step_rng = SplitMix64::new(seed ^ 0xA5A5_5A5A);

        for _ in 0..STRICT_NOWRAP_WALK_CAP {
            advance_ergodic_walk(
                spec,
                a_mod,
                &table,
                &mut cur,
                &mut a_sc,
                &mut b_sc,
                &mut step_rng,
                g,
                q,
                &mut ops_nw,
            );
            walk_steps_nw += 1;
            if let Some((ur, vr)) = farey_hgcd(cur.0, spec.p, m_nw, &mut ops_nw) {
                walk_hgcd_survivors_nw += 1;
                if let Some((ri, e1, rj, e2)) = solve_strict_nowrap_k0(
                    spec.p,
                    spec.a,
                    spec.b,
                    a_mod,
                    &fb_nw,
                    ur,
                    vr,
                    cur,
                    &mut ops_nw,
                ) {
                    // Verify exact group relation [a_sc]G + [b_sc]Q == e1*P_ri + e2*P_rj.
                    let mut vops = OpCounter::default();
                    let lhs = ec_add(
                        spec.p,
                        a_mod,
                        ec_mul(spec.p, a_mod, a_sc, Some(g), &mut vops),
                        ec_mul(spec.p, a_mod, b_sc, Some(q), &mut vops),
                        &mut vops,
                    );
                    let p1 = if e1 == 1 {
                        Some((fb_nw.points[ri].x, fb_nw.points[ri].y))
                    } else {
                        ec_neg(spec.p, Some((fb_nw.points[ri].x, fb_nw.points[ri].y)))
                    };
                    let p2 = if e2 == 1 {
                        Some((fb_nw.points[rj].x, fb_nw.points[rj].y))
                    } else {
                        ec_neg(spec.p, Some((fb_nw.points[rj].x, fb_nw.points[rj].y)))
                    };
                    let rhs = ec_add(spec.p, a_mod, p1, p2, &mut vops);
                    assert!(on_curve(spec.p, a_mod, b_mod, lhs));
                    assert_eq!(lhs, rhs);
                    walk_relations_nw += 1;
                }
            }
        }
    }

    let step_ops_avg = (ops_nw.ops as f64) / (walk_steps_nw.max(1) as f64);
    let p_farey_nw = (farey_phi2(m_nw) as f64) / (spec.p as f64);
    let p_decomp_nw = (decomp_all.len().max(1) as f64) / (((spec.order - 1) / 2) as f64);
    let analytical_expected_ops_per_rel_nw = step_ops_avg / (p_farey_nw * p_decomp_nw);

    StrictNoWrapCurveSummary {
        p: spec.p,
        a: spec.a,
        b: spec.b,
        c_ab,
        subboxes_swept,
        strict_triples_checked,
        strict_wrap_exceptions,
        strict_disc_nonsquare_exceptions,
        strict_solver_recalls,
        h_nw,
        m_nw,
        n_fb_nw,
        curve_total_farey_m_nw,
        curve_decomp_all_nw,
        curve_decomp_nondoubling_nw,
        walk_steps_nw,
        walk_hgcd_survivors_nw,
        walk_relations_nw,
        walk_charged_ops_nw: ops_nw.ops,
        analytical_expected_ops_per_rel_nw,
    }
}

// ---------- Arm 2: Exact Population & Walk-Sampled Smoothness Ratio kappa ----------

#[derive(Clone, Debug)]
pub struct KappaCurveSummary {
    pub p: u64,
    pub a: i64,
    pub b: i64,
    pub h: i64,
    pub n_fb: usize,
    pub curve_abscissas: usize,
    pub decomp_abscissas: usize,
    pub p_decomp_exact: f64,
    pub m_low: i64,
    pub farey_curve_low: usize,
    pub farey_decomp_low: usize,
    pub kappa_exact_low: f64,
    pub m_mid: i64,
    pub phi2_mid: usize,
    pub farey_curve_mid: usize,
    pub farey_decomp_mid: usize,
    pub kappa_exact_mid: f64,
    pub p_farey_theory_mid: f64,
    pub p_farey_walk_mid: f64,
    pub farey_pass_rel_err: f64,
    pub kappa_walk_primary: f64,
    pub kappa_walk_aa: f64,
}

pub fn build_decomp_bitmap(spec: &CurveSpec, fb: &FareyFactorBase) -> (Vec<u8>, usize) {
    let a_mod = i64_mod_p(spec.a, spec.p);
    let mut bitmap = vec![0u8; spec.p as usize];
    let mut count = 0usize;
    let n_fb = fb.points.len();
    // Batch-invert (x_j - x_i) per outer i for fast bitmap construction!
    let mut diffs = Vec::with_capacity(n_fb);
    let mut invs = Vec::with_capacity(n_fb);
    let mut dummy = OpCounter::default();

    for i in 0..n_fb {
        let pi = fb.points[i];
        // Doubling [2]P_i
        if let Some(dpt) = ec_add(spec.p, a_mod, Some((pi.x, pi.y)), Some((pi.x, pi.y)), &mut dummy)
        {
            let slot = &mut bitmap[dpt.0 as usize];
            if *slot == 0 {
                *slot = 1;
                count += 1;
            }
        }
        let tail = n_fb - (i + 1);
        if tail == 0 {
            continue;
        }
        diffs.clear();
        for j in (i + 1)..n_fb {
            diffs.push(fp_sub(fb.points[j].x, pi.x, spec.p));
        }
        invs.resize(tail, 0);
        fp_batch_inv(&diffs, &mut invs, spec.p, &mut dummy);
        for (offset, &inv_dx) in invs.iter().enumerate() {
            let pj = fb.points[i + 1 + offset];
            // P_i + P_j (slope (y_j - y_i) * inv_dx) and P_i - P_j (slope (-y_j - y_i) * inv_dx)
            for y2 in [pj.y, fp_neg(pj.y, spec.p)] {
                let lam = fp_mul(fp_sub(y2, pi.y, spec.p), inv_dx, spec.p, &mut dummy);
                let lam2 = fp_mul(lam, lam, spec.p, &mut dummy);
                let x3 = fp_sub(fp_sub(lam2, pi.x, spec.p), pj.x, spec.p);
                let slot = &mut bitmap[x3 as usize];
                if *slot == 0 {
                    *slot = 1;
                    count += 1;
                }
            }
        }
    }
    (bitmap, count)
}

pub fn run_kappa_arm(spec: &CurveSpec) -> KappaCurveSummary {
    let grid = grid_for_prime(spec.p);
    let a_mod = i64_mod_p(spec.a, spec.p);
    let b_mod = i64_mod_p(spec.b, spec.p);
    let fb = build_farey_fb(spec.p, spec.a, spec.b, grid.h);
    let (decomp_bitmap, decomp_abscissas) = build_decomp_bitmap(spec, &fb);

    // Fast O(p) quadratic-residue table `is_sq[r]` so curve membership takes O(1) per x!
    let mut is_sq = vec![0u8; spec.p as usize];
    for y in 0..=(spec.p / 2) {
        let sq = ((y as u128 * y as u128) % (spec.p as u128)) as usize;
        is_sq[sq] = 1;
    }

    let curve_abscissas = ((spec.order - 1) / 2) as usize;
    let p_decomp_exact = (decomp_abscissas as f64) / (curve_abscissas as f64);

    let eval_exact_farey = |m: i64| -> (usize, usize) {
        let mut farey_curve = 0usize;
        let mut farey_decomp = 0usize;
        let mut dummy = OpCounter::default();
        for v in 1..=m {
            let v_inv = fp_inv(v as u64, spec.p, &mut dummy);
            for u in -m..=m {
                if gcd_u64(u.unsigned_abs(), v as u64) != 1 {
                    continue;
                }
                let x = fp_mul(i64_mod_p(u, spec.p), v_inv, spec.p, &mut dummy);
                let rhs = curve_rhs(spec.p, a_mod, b_mod, x, &mut dummy);
                if rhs != 0 && is_sq[rhs as usize] == 1 {
                    farey_curve += 1;
                    if decomp_bitmap[x as usize] == 1 {
                        farey_decomp += 1;
                    }
                }
            }
        }
        (farey_curve, farey_decomp)
    };

    let (farey_curve_low, farey_decomp_low) = eval_exact_farey(grid.m_low);
    let p_cond_low = (farey_decomp_low as f64) / (farey_curve_low.max(1) as f64);
    let kappa_exact_low = p_cond_low / p_decomp_exact;

    let (farey_curve_mid, farey_decomp_mid) = eval_exact_farey(grid.m_mid);
    let p_cond_mid = (farey_decomp_mid as f64) / (farey_curve_mid.max(1) as f64);
    let kappa_exact_mid = p_cond_mid / p_decomp_exact;

    let phi2_mid = farey_phi2(grid.m_mid);
    let p_farey_theory_mid = (phi2_mid as f64) / (spec.p as f64);

    // Walk-sampled Half-GCD filter rate & conditional decomposition rate
    let g = deterministic_generator(spec);
    let sample_walk_seeds = |seeds: &[u64]| -> (usize, usize, usize, usize) {
        let mut total_steps = 0usize;
        let mut total_uncond_decomp = 0usize;
        let mut total_farey_pass = 0usize;
        let mut total_farey_decomp = 0usize;
        let mut dummy = OpCounter::default();
        for &seed in seeds {
            let mut srng = SplitMix64::new(ROOT_SEED ^ (spec.p << 3) ^ seed);
            let x_sec = srng.range(2, spec.order - 1);
            let q = ec_mul(spec.p, a_mod, x_sec, Some(g), &mut dummy).unwrap();
            let (table, mut cur, mut a_sc, mut b_sc) = build_walk_state(spec, g, q, seed);
            let mut step_rng = SplitMix64::new(seed ^ 0x1357_9BDF);
            for _ in 0..grid.walk_samples {
                advance_ergodic_walk(
                    spec,
                    a_mod,
                    &table,
                    &mut cur,
                    &mut a_sc,
                    &mut b_sc,
                    &mut step_rng,
                    g,
                    q,
                    &mut dummy,
                );
                total_steps += 1;
                let is_dec = decomp_bitmap[cur.0 as usize] == 1;
                if is_dec {
                    total_uncond_decomp += 1;
                }
                if farey_hgcd(cur.0, spec.p, grid.m_mid, &mut dummy).is_some() {
                    total_farey_pass += 1;
                    if is_dec {
                        total_farey_decomp += 1;
                    }
                }
            }
        }
        (
            total_steps,
            total_uncond_decomp,
            total_farey_pass,
            total_farey_decomp,
        )
    };

    let (steps_p, uncond_p, pass_p, fdec_p) = sample_walk_seeds(&[1, 2]);
    let p_farey_walk_mid = (pass_p as f64) / (steps_p as f64);
    let farey_pass_rel_err = (p_farey_walk_mid - p_farey_theory_mid).abs() / p_farey_theory_mid;
    let p_uncond_walk_p = (uncond_p as f64) / (steps_p as f64);
    let p_cond_walk_p = (fdec_p as f64) / (pass_p.max(1) as f64);
    let kappa_walk_primary = p_cond_walk_p / p_uncond_walk_p;

    let (steps_aa, uncond_aa, pass_aa, fdec_aa) = sample_walk_seeds(&[101, 102]);
    let kappa_walk_aa = ((fdec_aa as f64) / (pass_aa.max(1) as f64))
        / ((uncond_aa as f64) / (steps_aa as f64));

    KappaCurveSummary {
        p: spec.p,
        a: spec.a,
        b: spec.b,
        h: grid.h,
        n_fb: fb.points.len(),
        curve_abscissas,
        decomp_abscissas,
        p_decomp_exact,
        m_low: grid.m_low,
        farey_curve_low,
        farey_decomp_low,
        kappa_exact_low,
        m_mid: grid.m_mid,
        phi2_mid,
        farey_curve_mid,
        farey_decomp_mid,
        kappa_exact_mid,
        p_farey_theory_mid,
        p_farey_walk_mid,
        farey_pass_rel_err,
        kappa_walk_primary,
        kappa_walk_aa,
    }
}

// ---------- Arm 3: End-to-End Full-Rank Blind DLP & Charged Ops Comparison ----------

#[derive(Clone, Debug)]
pub struct CollectorRunMetrics {
    pub walk_steps: usize,
    pub hgcd_survivors: usize,
    pub accepted_rels: usize,
    pub indep_rels: usize,
    pub collector_charged_ops: u64,
    pub ideal_k0_charged_ops: u64,
    pub la_charged_ops: u64,
    pub ops_per_indep_rel: u64,
    pub ideal_k0_ops_per_indep_rel: u64,
    pub total_dlp_ops: u64,
    pub dlp_verified: bool,
}

#[allow(clippy::too_many_arguments)]
fn verify_and_record_relation(
    spec: &CurveSpec,
    a_mod: u64,
    b_mod: u64,
    g: (u64, u64),
    q: (u64, u64),
    fb: &FareyFactorBase,
    rel: (usize, i8, usize, i8),
    a_sc: u64,
    b_sc: u64,
    echelon: &mut OnlineEchelonModN,
    la_ops: &mut OpCounter,
) -> bool {
    let (i, e1, j, e2) = rel;
    let mut vops = OpCounter::default();
    let lhs = ec_add(
        spec.p,
        a_mod,
        ec_mul(spec.p, a_mod, a_sc, Some(g), &mut vops),
        ec_mul(spec.p, a_mod, b_sc, Some(q), &mut vops),
        &mut vops,
    );
    let p1 = if e1 == 1 {
        Some((fb.points[i].x, fb.points[i].y))
    } else {
        ec_neg(spec.p, Some((fb.points[i].x, fb.points[i].y)))
    };
    let p2 = if e2 == 1 {
        Some((fb.points[j].x, fb.points[j].y))
    } else {
        ec_neg(spec.p, Some((fb.points[j].x, fb.points[j].y)))
    };
    let rhs = ec_add(spec.p, a_mod, p1, p2, &mut vops);
    assert!(on_curve(spec.p, a_mod, b_mod, lhs));
    assert_eq!(lhs, rhs, "group-law verification failed on emitted relation");
    echelon.insert_relation(i, e1, j, e2, a_sc, b_sc, la_ops)
}

/// Arm FW: Walk + early-abort Half-GCD (`max(|u_R|, v_R) <= M_low`) + exact integer `F_Z = k * p` solver.
pub fn run_farey_integer_collector(
    spec: &CurveSpec,
    fb: &FareyFactorBase,
    m_filter: i64,
    g: (u64, u64),
    q: (u64, u64),
    seed: u64,
) -> CollectorRunMetrics {
    let a_mod = i64_mod_p(spec.a, spec.p);
    let b_mod = i64_mod_p(spec.b, spec.p);
    let n_fb = fb.points.len();
    let target_rels = n_fb + 4;
    let mut echelon = OnlineEchelonModN::new(spec.order, n_fb);
    let (table, mut cur, mut a_sc, mut b_sc) = build_walk_state(spec, g, q, seed);
    let mut step_rng = SplitMix64::new(seed ^ 0xCAFE_BABE);

    let mut ops = OpCounter::default();
    let mut ideal_k0_ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut walk_steps = 0usize;
    let mut hgcd_survivors = 0usize;
    let mut accepted_rels = 0usize;

    while !(accepted_rels >= target_rels && echelon.solved_x.is_some()) {
        let before_walk = ops.ops;
        advance_ergodic_walk(
            spec,
            a_mod,
            &table,
            &mut cur,
            &mut a_sc,
            &mut b_sc,
            &mut step_rng,
            g,
            q,
            &mut ops,
        );
        walk_steps += 1;
        let hgcd_res = farey_hgcd(cur.0, spec.p, m_filter, &mut ops);
        ideal_k0_ops.add(ops.ops - before_walk);

        if let Some((ur, vr)) = hgcd_res {
            hgcd_survivors += 1;
            if let Some(rel) = solve_bounded_wrap_fz(
                spec.p,
                spec.a,
                spec.b,
                a_mod,
                fb,
                ur,
                vr,
                cur,
                &mut ops,
                &mut ideal_k0_ops,
            ) {
                accepted_rels += 1;
                verify_and_record_relation(
                    spec, a_mod, b_mod, g, q, fb, rel, a_sc, b_sc, &mut echelon, &mut la_ops,
                );
            }
        }
    }

    let x_rec = echelon.solved_x.unwrap();
    let mut vops = OpCounter::default();
    let dlp_verified = ec_mul(spec.p, a_mod, x_rec, Some(g), &mut vops) == Some(q);
    assert!(dlp_verified, "blind DLP recovery mismatch in Farey collector");
    let indep_rels = echelon.indep_fb_rows + 1;
    CollectorRunMetrics {
        walk_steps,
        hgcd_survivors,
        accepted_rels,
        indep_rels,
        collector_charged_ops: ops.ops,
        ideal_k0_charged_ops: ideal_k0_ops.ops,
        la_charged_ops: la_ops.ops,
        ops_per_indep_rel: ops.ops / (indep_rels as u64),
        ideal_k0_ops_per_indep_rel: ideal_k0_ops.ops / (indep_rels as u64),
        total_dlp_ops: ops.ops + la_ops.ops,
        dlp_verified,
    }
}

/// Baseline B1 (`unfiltered-mitm-scan`): O(N_FB)-memory Montgomery batch-inverted `x(R_t - P_1) in V_H`.
pub fn run_unfiltered_mitm_scan(
    spec: &CurveSpec,
    fb: &FareyFactorBase,
    g: (u64, u64),
    q: (u64, u64),
    seed: u64,
) -> CollectorRunMetrics {
    let a_mod = i64_mod_p(spec.a, spec.p);
    let b_mod = i64_mod_p(spec.b, spec.p);
    let n_fb = fb.points.len();
    let target_rels = n_fb + 4;
    let mut echelon = OnlineEchelonModN::new(spec.order, n_fb);
    let (table, mut cur, mut a_sc, mut b_sc) = build_walk_state(spec, g, q, seed);
    let mut step_rng = SplitMix64::new(seed ^ 0xCAFE_BABE);

    let mut ops = OpCounter::default();
    let mut la_ops = OpCounter::default();
    let mut walk_steps = 0usize;
    let mut accepted_rels = 0usize;
    let mut diffs = vec![0u64; n_fb];
    let mut invs = vec![0u64; n_fb];

    while !(accepted_rels >= target_rels && echelon.solved_x.is_some()) {
        advance_ergodic_walk(
            spec,
            a_mod,
            &table,
            &mut cur,
            &mut a_sc,
            &mut b_sc,
            &mut step_rng,
            g,
            q,
            &mut ops,
        );
        walk_steps += 1;

        for (idx, pt1) in fb.points.iter().enumerate() {
            diffs[idx] = fp_sub(pt1.x, cur.0, spec.p);
        }
        fp_batch_inv(&diffs, &mut invs, spec.p, &mut ops);

        let mut found_rel = None;
        for (idx, pt1) in fb.points.iter().enumerate() {
            let inv_dx = invs[idx];
            if inv_dx == 0 {
                continue;
            }
            // Test R - P_1 (add cur + (-P_1)) and R + P_1 (add cur + P_1)
            for (eps1, y1_signed) in [(1i8, fp_neg(pt1.y, spec.p)), (-1i8, pt1.y)] {
                let lam = fp_mul(fp_sub(y1_signed, cur.1, spec.p), inv_dx, spec.p, &mut ops);
                let lam2 = fp_mul(lam, lam, spec.p, &mut ops);
                let x2 = fp_sub(fp_sub(lam2, cur.0, spec.p), pt1.x, spec.p);
                ops.add(1);
                if let Some(&j) = fb.by_x.get(&x2) {
                    if let Some(rel) =
                        resolve_relation_signs(spec.p, a_mod, fb, idx, j, cur, &mut ops)
                    {
                        let _ = eps1;
                        found_rel = Some(rel);
                        break;
                    }
                }
            }
            if found_rel.is_some() {
                break;
            }
        }

        if let Some(rel) = found_rel {
            accepted_rels += 1;
            verify_and_record_relation(
                spec, a_mod, b_mod, g, q, fb, rel, a_sc, b_sc, &mut echelon, &mut la_ops,
            );
        }
    }

    let x_rec = echelon.solved_x.unwrap();
    let mut vops = OpCounter::default();
    let dlp_verified = ec_mul(spec.p, a_mod, x_rec, Some(g), &mut vops) == Some(q);
    assert!(dlp_verified, "blind DLP recovery mismatch in MITM scan");
    let indep_rels = echelon.indep_fb_rows + 1;
    CollectorRunMetrics {
        walk_steps,
        hgcd_survivors: walk_steps,
        accepted_rels,
        indep_rels,
        collector_charged_ops: ops.ops,
        ideal_k0_charged_ops: ops.ops,
        la_charged_ops: la_ops.ops,
        ops_per_indep_rel: ops.ops / (indep_rels as u64),
        ideal_k0_ops_per_indep_rel: ops.ops / (indep_rels as u64),
        total_dlp_ops: ops.ops + la_ops.ops,
        dlp_verified,
    }
}

/// Baseline B1-Table (`unfiltered-mitm-table`): precomputes pair-sum hash table `V_H + V_H`
/// (charging full pair-table build ops), then `O(1)` lookup per walk step.
pub fn run_unfiltered_mitm_table(
    spec: &CurveSpec,
    fb: &FareyFactorBase,
    g: (u64, u64),
    q: (u64, u64),
    seed: u64,
) -> CollectorRunMetrics {
    let a_mod = i64_mod_p(spec.a, spec.p);
    let b_mod = i64_mod_p(spec.b, spec.p);
    let n_fb = fb.points.len();
    let target_rels = n_fb + 4;
    let mut echelon = OnlineEchelonModN::new(spec.order, n_fb);

    let mut ops = OpCounter::default();
    let mut pair_table = HashMap::<u64, (usize, usize)>::with_capacity(n_fb * n_fb);
    let mut diffs = Vec::with_capacity(n_fb);
    let mut invs = Vec::with_capacity(n_fb);
    for i in 0..n_fb {
        let pi = fb.points[i];
        if let Some(dpt) = ec_add(spec.p, a_mod, Some((pi.x, pi.y)), Some((pi.x, pi.y)), &mut ops)
        {
            pair_table.entry(dpt.0).or_insert((i, i));
        }
        let tail = n_fb - (i + 1);
        if tail == 0 {
            continue;
        }
        diffs.clear();
        for j in (i + 1)..n_fb {
            diffs.push(fp_sub(fb.points[j].x, pi.x, spec.p));
        }
        invs.resize(tail, 0);
        fp_batch_inv(&diffs, &mut invs, spec.p, &mut ops);
        for (offset, &inv_dx) in invs.iter().enumerate() {
            let j = i + 1 + offset;
            let pj = fb.points[j];
            for y2 in [pj.y, fp_neg(pj.y, spec.p)] {
                let lam = fp_mul(fp_sub(y2, pi.y, spec.p), inv_dx, spec.p, &mut ops);
                let lam2 = fp_mul(lam, lam, spec.p, &mut ops);
                let x3 = fp_sub(fp_sub(lam2, pi.x, spec.p), pj.x, spec.p);
                pair_table.entry(x3).or_insert((i, j));
            }
        }
    }

    let (table, mut cur, mut a_sc, mut b_sc) = build_walk_state(spec, g, q, seed);
    let mut step_rng = SplitMix64::new(seed ^ 0xCAFE_BABE);
    let mut la_ops = OpCounter::default();
    let mut walk_steps = 0usize;
    let mut accepted_rels = 0usize;

    while !(accepted_rels >= target_rels && echelon.solved_x.is_some()) {
        advance_ergodic_walk(
            spec,
            a_mod,
            &table,
            &mut cur,
            &mut a_sc,
            &mut b_sc,
            &mut step_rng,
            g,
            q,
            &mut ops,
        );
        walk_steps += 1;
        ops.add(1);
        if let Some(&(i, j)) = pair_table.get(&cur.0) {
            if let Some(rel) = resolve_relation_signs(spec.p, a_mod, fb, i, j, cur, &mut ops) {
                accepted_rels += 1;
                verify_and_record_relation(
                    spec, a_mod, b_mod, g, q, fb, rel, a_sc, b_sc, &mut echelon, &mut la_ops,
                );
            }
        }
    }

    let x_rec = echelon.solved_x.unwrap();
    let mut vops = OpCounter::default();
    let dlp_verified = ec_mul(spec.p, a_mod, x_rec, Some(g), &mut vops) == Some(q);
    assert!(dlp_verified, "blind DLP recovery mismatch in MITM table");
    let indep_rels = echelon.indep_fb_rows + 1;
    CollectorRunMetrics {
        walk_steps,
        hgcd_survivors: walk_steps,
        accepted_rels,
        indep_rels,
        collector_charged_ops: ops.ops,
        ideal_k0_charged_ops: ops.ops,
        la_charged_ops: la_ops.ops,
        ops_per_indep_rel: ops.ops / (indep_rels as u64),
        ideal_k0_ops_per_indep_rel: ops.ops / (indep_rels as u64),
        total_dlp_ops: ops.ops + la_ops.ops,
        dlp_verified,
    }
}

/// Baseline B2 (`pollard-rho`): 32-partition negation-map collision search on the identical `(G, Q, seed)`.
pub fn run_pollard_rho(
    spec: &CurveSpec,
    g: (u64, u64),
    q: (u64, u64),
    seed: u64,
) -> (usize, u64, bool) {
    let a_mod = i64_mod_p(spec.a, spec.p);
    let (table, mut cur, mut a_sc, mut b_sc) = build_walk_state(spec, g, q, seed ^ 0x5555_AAAA);
    let canon = |pt: &mut (u64, u64), a: &mut u64, b: &mut u64| {
        if pt.1 > (spec.p - 1) / 2 {
            pt.1 = spec.p - pt.1;
            *a = fp_neg(*a, spec.order);
            *b = fp_neg(*b, spec.order);
        }
    };
    canon(&mut cur, &mut a_sc, &mut b_sc);

    let mut seen = HashMap::<u64, (u64, u64, u64)>::new(); // x -> (y_canon, a, b)
    let mut ops = OpCounter::default();
    let mut steps = 0usize;
    let mut last_j = WALK_PARTITIONS;
    let mut reseed_rng = SplitMix64::new(seed ^ 0x9999_1111);

    loop {
        ops.add(1);
        if let Some(&(y_prev, a_prev, b_prev)) = seen.get(&cur.0) {
            if y_prev == cur.1 {
                let db = fp_sub(b_sc, b_prev, spec.order);
                if db != 0 {
                    let da = fp_sub(a_prev, a_sc, spec.order);
                    let x_rec = fp_mul(da, fp_inv(db, spec.order, &mut ops), spec.order, &mut ops);
                    let mut vops = OpCounter::default();
                    let ok = ec_mul(spec.p, a_mod, x_rec, Some(g), &mut vops) == Some(q);
                    assert!(ok, "blind DLP recovery mismatch in Pollard rho");
                    return (steps, ops.ops, ok);
                }
                // Fruitless cycle: deterministic reseed.
                let na = reseed_rng.range(1, spec.order);
                let nb = reseed_rng.range(1, spec.order);
                let ag = ec_mul(spec.p, a_mod, na, Some(g), &mut ops);
                let bq = ec_mul(spec.p, a_mod, nb, Some(q), &mut ops);
                if let Some(pt) = ec_add(spec.p, a_mod, ag, bq, &mut ops) {
                    cur = pt;
                    a_sc = na;
                    b_sc = nb;
                    canon(&mut cur, &mut a_sc, &mut b_sc);
                    last_j = WALK_PARTITIONS;
                    continue;
                }
            }
        }
        seen.insert(cur.0, (cur.1, a_sc, b_sc));
        advance_functional_walk(
            spec,
            a_mod,
            &table,
            &mut cur,
            &mut a_sc,
            &mut b_sc,
            &mut last_j,
            &mut reseed_rng,
            g,
            q,
            &mut ops,
        );
        canon(&mut cur, &mut a_sc, &mut b_sc);
        steps += 1;
    }
}

#[derive(Clone, Debug)]
pub struct EndToEndCurveComparison {
    pub p: u64,
    pub a: i64,
    pub b: i64,
    pub order: u64,
    pub h: i64,
    pub m_low: i64,
    pub n_fb: usize,
    pub farey_ops_per_indep_rel: u64,
    pub farey_ideal_k0_ops_per_indep_rel: u64,
    pub mitm_scan_ops_per_indep_rel: u64,
    pub mitm_table_ops_per_indep_rel: u64,
    pub farey_total_dlp_ops: u64,
    pub mitm_scan_total_dlp_ops: u64,
    pub mitm_table_total_dlp_ops: u64,
    pub rho_total_dlp_ops: u64,
    pub rho_steps: usize,
    pub all_dlp_verified: bool,
}

pub fn run_end_to_end_curve(spec: &CurveSpec, seeds: &[u64]) -> EndToEndCurveComparison {
    let grid = grid_for_prime(spec.p);
    let a_mod = i64_mod_p(spec.a, spec.p);
    let fb = build_farey_fb(spec.p, spec.a, spec.b, grid.h);
    let g = deterministic_generator(spec);

    let mut farey_ops_rel_sum = 0u64;
    let mut farey_k0_ops_rel_sum = 0u64;
    let mut scan_ops_rel_sum = 0u64;
    let mut table_ops_rel_sum = 0u64;
    let mut farey_dlp_sum = 0u64;
    let mut scan_dlp_sum = 0u64;
    let mut table_dlp_sum = 0u64;
    let mut rho_dlp_sum = 0u64;
    let mut rho_steps_sum = 0usize;
    let mut all_ok = true;
    let mut dummy = OpCounter::default();

    for &seed in seeds {
        let mut srng = SplitMix64::new(ROOT_SEED ^ (spec.p << 11) ^ ((spec.idx as u64) << 5) ^ seed);
        let x_secret = srng.range(2, spec.order - 1);
        let q = ec_mul(spec.p, a_mod, x_secret, Some(g), &mut dummy).unwrap();

        let fw = run_farey_integer_collector(spec, &fb, grid.m_low, g, q, seed);
        let ms = run_unfiltered_mitm_scan(spec, &fb, g, q, seed);
        let mt = run_unfiltered_mitm_table(spec, &fb, g, q, seed);
        let (r_steps, r_ops, r_ok) = run_pollard_rho(spec, g, q, seed);

        farey_ops_rel_sum += fw.ops_per_indep_rel;
        farey_k0_ops_rel_sum += fw.ideal_k0_ops_per_indep_rel;
        scan_ops_rel_sum += ms.ops_per_indep_rel;
        table_ops_rel_sum += mt.ops_per_indep_rel;
        farey_dlp_sum += fw.total_dlp_ops;
        scan_dlp_sum += ms.total_dlp_ops;
        table_dlp_sum += mt.total_dlp_ops;
        rho_dlp_sum += r_ops;
        rho_steps_sum += r_steps;
        all_ok &= fw.dlp_verified && ms.dlp_verified && mt.dlp_verified && r_ok;
    }

    let k = seeds.len() as u64;
    EndToEndCurveComparison {
        p: spec.p,
        a: spec.a,
        b: spec.b,
        order: spec.order,
        h: grid.h,
        m_low: grid.m_low,
        n_fb: fb.points.len(),
        farey_ops_per_indep_rel: farey_ops_rel_sum / k,
        farey_ideal_k0_ops_per_indep_rel: farey_k0_ops_rel_sum / k,
        mitm_scan_ops_per_indep_rel: scan_ops_rel_sum / k,
        mitm_table_ops_per_indep_rel: table_ops_rel_sum / k,
        farey_total_dlp_ops: farey_dlp_sum / k,
        mitm_scan_total_dlp_ops: scan_dlp_sum / k,
        mitm_table_total_dlp_ops: table_dlp_sum / k,
        rho_total_dlp_ops: rho_dlp_sum / k,
        rho_steps: rho_steps_sum / (seeds.len()),
        all_dlp_verified: all_ok,
    }
}

// ---------- Otto Single-Seed Instrument Entrypoint ----------

fn run_otto_mode(mode: &str, arm: &str, seed: u64, metrics_path: &str) {
    // Map seed (1..=16 or 101..=116) deterministically onto one of the 8 panel curves + sub-seed.
    let base_idx = ((seed.saturating_sub(1)) as usize) % CURVE_PANEL.len();
    let spec = &CURVE_PANEL[base_idx];
    let grid = grid_for_prime(spec.p);
    let a_mod = i64_mod_p(spec.a, spec.p);
    let fb = build_farey_fb(spec.p, spec.a, spec.b, grid.h);
    let g = deterministic_generator(spec);
    let mut dummy = OpCounter::default();

    let mut srng = SplitMix64::new(ROOT_SEED ^ (spec.p << 9) ^ seed.wrapping_mul(0x9E37_79B9));
    let x_secret = srng.range(2, spec.order - 1);
    let q = ec_mul(spec.p, a_mod, x_secret, Some(g), &mut dummy).unwrap();

    let json = match mode {
        "smoothness" => {
            // Compare per-tested-target decomposition rate (in ppm) of Farey-filtered survivors
            // vs unfiltered random walk targets on equal survivor sample count `n_targets = 2500`.
            let (decomp_bitmap, _) = build_decomp_bitmap(spec, &fb);
            let n_targets = 2_500usize;
            let (table, mut cur, mut a_sc, mut b_sc) = build_walk_state(spec, g, q, seed);
            let mut step_rng = SplitMix64::new(seed ^ 0x4242_4242);
            let mut tested = 0usize;
            let mut hits = 0usize;
            let mut walk_steps = 0usize;
            let use_farey = arm == "farey_filtered";
            while tested < n_targets {
                advance_ergodic_walk(
                    spec,
                    a_mod,
                    &table,
                    &mut cur,
                    &mut a_sc,
                    &mut b_sc,
                    &mut step_rng,
                    g,
                    q,
                    &mut dummy,
                );
                walk_steps += 1;
                if use_farey && farey_hgcd(cur.0, spec.p, grid.m_mid, &mut dummy).is_none() {
                    continue;
                }
                tested += 1;
                if decomp_bitmap[cur.0 as usize] == 1 {
                    hits += 1;
                }
            }
            let decomp_rate_ppm = ((hits as u128) * 1_000_000 / (tested as u128)) as u64;
            format!(
                "{{\"decomp_rate_ppm\":{},\"hits\":{},\"tested_targets\":{},\"walk_steps\":{}}}",
                decomp_rate_ppm, hits, tested, walk_steps
            )
        }
        "collector" => {
            let res = if arm == "farey_collector" {
                run_farey_integer_collector(spec, &fb, grid.m_low, g, q, seed)
            } else {
                run_unfiltered_mitm_scan(spec, &fb, g, q, seed)
            };
            assert!(res.dlp_verified);
            format!(
                "{{\"charged_ops_per_indep_rel\":{},\"ideal_k0_ops_per_indep_rel\":{},\"total_dlp_ops\":{},\"indep_rels\":{},\"walk_steps\":{}}}",
                res.ops_per_indep_rel,
                res.ideal_k0_ops_per_indep_rel,
                res.total_dlp_ops,
                res.indep_rels,
                res.walk_steps
            )
        }
        other => panic!("unknown --otto-mode {other}"),
    };
    fs::write(metrics_path, json).expect("failed to write OTTO_METRICS");
}

// ---------- Full Benchmark Suite Runner & JSON Output ----------

fn run_full_suite(out_path: &str) {
    let t0 = Instant::now();
    let mut strict_rows = Vec::with_capacity(CURVE_PANEL.len());
    let mut kappa_rows = Vec::with_capacity(CURVE_PANEL.len());
    let mut e2e_primary_rows = Vec::with_capacity(CURVE_PANEL.len());
    let mut e2e_aa_rows = Vec::with_capacity(CURVE_PANEL.len());

    for spec in &CURVE_PANEL {
        strict_rows.push(run_strict_nowrap_arm(spec));
        kappa_rows.push(run_kappa_arm(spec));
        e2e_primary_rows.push(run_end_to_end_curve(spec, &[1, 2]));
        e2e_aa_rows.push(run_end_to_end_curve(spec, &[101, 102]));
    }

    let total_strict_triples: usize = strict_rows.iter().map(|r| r.strict_triples_checked).sum();
    let total_strict_wrap_exc: usize = strict_rows.iter().map(|r| r.strict_wrap_exceptions).sum();
    let total_strict_disc_exc: usize = strict_rows
        .iter()
        .map(|r| r.strict_disc_nonsquare_exceptions)
        .sum();
    let total_strict_recalls: usize = strict_rows.iter().map(|r| r.strict_solver_recalls).sum();

    // Per-prime aggregates
    let primes = [100_003u64, 262_147, 1_048_583, 4_194_319];
    let mut prime_summaries_json = Vec::new();
    let mut falsifier_kappa_primes = 0usize;
    let mut falsifier_cost_fired = false;
    let mut p2_all_in_band = true;
    let mut p3_all_pass = true;
    let mut p4_all_pass = true;

    for &p in &primes {
        let ks: Vec<&KappaCurveSummary> = kappa_rows.iter().filter(|r| r.p == p).collect();
        let es: Vec<&EndToEndCurveComparison> =
            e2e_primary_rows.iter().filter(|r| r.p == p).collect();
        let ss: Vec<&StrictNoWrapCurveSummary> = strict_rows.iter().filter(|r| r.p == p).collect();

        let mean = |vals: Vec<f64>| vals.iter().sum::<f64>() / (vals.len() as f64);
        let mean_u64 = |vals: Vec<u64>| vals.iter().sum::<u64>() / (vals.len() as u64);

        let kappa_low = mean(ks.iter().map(|r| r.kappa_exact_low).collect());
        let kappa_mid = mean(ks.iter().map(|r| r.kappa_exact_mid).collect());
        let kappa_walk = mean(ks.iter().map(|r| r.kappa_walk_primary).collect());
        let kappa_aa = mean(ks.iter().map(|r| r.kappa_walk_aa).collect());
        let max_farey_err = ks
            .iter()
            .map(|r| r.farey_pass_rel_err)
            .fold(0.0f64, f64::max);

        if kappa_low >= 2.0 || kappa_mid >= 2.0 || kappa_walk >= 2.0 {
            falsifier_kappa_primes += 1;
        }
        if !(0.80..=1.25).contains(&kappa_low)
            || !(0.80..=1.25).contains(&kappa_mid)
            || !(0.80..=1.25).contains(&kappa_walk)
        {
            p2_all_in_band = false;
        }
        if max_farey_err > 0.10 {
            p3_all_pass = false;
        }
        for srow in &ss {
            if srow.curve_decomp_nondoubling_nw >= srow.n_fb_nw {
                p3_all_pass = false;
            }
        }

        let farey_rel = mean_u64(es.iter().map(|r| r.farey_ops_per_indep_rel).collect());
        let farey_k0_rel =
            mean_u64(es.iter().map(|r| r.farey_ideal_k0_ops_per_indep_rel).collect());
        let scan_rel = mean_u64(es.iter().map(|r| r.mitm_scan_ops_per_indep_rel).collect());
        let table_rel = mean_u64(es.iter().map(|r| r.mitm_table_ops_per_indep_rel).collect());
        let farey_dlp = mean_u64(es.iter().map(|r| r.farey_total_dlp_ops).collect());
        let scan_dlp = mean_u64(es.iter().map(|r| r.mitm_scan_total_dlp_ops).collect());
        let table_dlp = mean_u64(es.iter().map(|r| r.mitm_table_total_dlp_ops).collect());
        let rho_dlp = mean_u64(es.iter().map(|r| r.rho_total_dlp_ops).collect());
        let dlp_ok = es.iter().all(|r| r.all_dlp_verified);

        if farey_rel <= scan_rel || farey_rel <= table_rel || farey_dlp <= rho_dlp {
            falsifier_cost_fired = true;
        }
        if !dlp_ok
            || farey_rel <= scan_rel
            || farey_k0_rel <= scan_rel
            || farey_rel <= table_rel
            || farey_dlp <= rho_dlp
        {
            p4_all_pass = false;
        }

        prime_summaries_json.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"kappa_exact_low_mean\": {:.6},\n",
                "      \"kappa_exact_mid_mean\": {:.6},\n",
                "      \"kappa_walk_primary_mean\": {:.6},\n",
                "      \"kappa_walk_aa_mean\": {:.6},\n",
                "      \"max_hgcd_pass_rel_err\": {:.6},\n",
                "      \"farey_ops_per_indep_rel\": {},\n",
                "      \"farey_ideal_k0_ops_per_indep_rel\": {},\n",
                "      \"mitm_scan_ops_per_indep_rel\": {},\n",
                "      \"mitm_table_ops_per_indep_rel\": {},\n",
                "      \"farey_total_dlp_ops\": {},\n",
                "      \"mitm_scan_total_dlp_ops\": {},\n",
                "      \"mitm_table_total_dlp_ops\": {},\n",
                "      \"rho_total_dlp_ops\": {},\n",
                "      \"farey_vs_mitm_scan_ratio\": {:.4},\n",
                "      \"farey_vs_mitm_table_ratio\": {:.4},\n",
                "      \"farey_dlp_vs_rho_ratio\": {:.4},\n",
                "      \"all_dlp_verified\": {}\n",
                "    }}"
            ),
            p,
            kappa_low,
            kappa_mid,
            kappa_walk,
            kappa_aa,
            max_farey_err,
            farey_rel,
            farey_k0_rel,
            scan_rel,
            table_rel,
            farey_dlp,
            scan_dlp,
            table_dlp,
            rho_dlp,
            (farey_rel as f64) / (scan_rel.max(1) as f64),
            (farey_rel as f64) / (table_rel.max(1) as f64),
            (farey_dlp as f64) / (rho_dlp.max(1) as f64),
            dlp_ok
        ));
    }

    let p1_pass = total_strict_triples > 0
        && total_strict_wrap_exc == 0
        && total_strict_disc_exc == 0
        && total_strict_recalls == total_strict_triples;
    let falsifier_fired = falsifier_kappa_primes >= 2 || falsifier_cost_fired;
    let wall_s = t0.elapsed().as_secs_f64();

    let strict_json: Vec<String> = strict_rows
        .iter()
        .map(|r| {
            format!(
                concat!(
                    "    {{\"p\":{},\"a\":{},\"b\":{},\"c_ab\":{},\"subboxes_swept\":{},",
                    "\"strict_triples_checked\":{},\"strict_wrap_exceptions\":{},",
                    "\"strict_disc_nonsquare_exceptions\":{},\"strict_solver_recalls\":{},",
                    "\"h_nw\":{},\"m_nw\":{},\"n_fb_nw\":{},\"curve_total_farey_m_nw\":{},",
                    "\"curve_decomp_all_nw\":{},\"curve_decomp_nondoubling_nw\":{},",
                    "\"walk_steps_nw\":{},\"walk_hgcd_survivors_nw\":{},",
                    "\"walk_relations_nw\":{},\"walk_charged_ops_nw\":{},",
                    "\"analytical_expected_ops_per_rel_nw\":{:.2}}}"
                ),
                r.p,
                r.a,
                r.b,
                r.c_ab,
                r.subboxes_swept,
                r.strict_triples_checked,
                r.strict_wrap_exceptions,
                r.strict_disc_nonsquare_exceptions,
                r.strict_solver_recalls,
                r.h_nw,
                r.m_nw,
                r.n_fb_nw,
                r.curve_total_farey_m_nw,
                r.curve_decomp_all_nw,
                r.curve_decomp_nondoubling_nw,
                r.walk_steps_nw,
                r.walk_hgcd_survivors_nw,
                r.walk_relations_nw,
                r.walk_charged_ops_nw,
                r.analytical_expected_ops_per_rel_nw
            )
        })
        .collect();

    let kappa_json: Vec<String> = kappa_rows
        .iter()
        .map(|r| {
            format!(
                concat!(
                    "    {{\"p\":{},\"a\":{},\"b\":{},\"h\":{},\"n_fb\":{},",
                    "\"curve_abscissas\":{},\"decomp_abscissas\":{},\"p_decomp_exact\":{:.6},",
                    "\"m_low\":{},\"farey_curve_low\":{},\"farey_decomp_low\":{},\"kappa_exact_low\":{:.6},",
                    "\"m_mid\":{},\"phi2_mid\":{},\"farey_curve_mid\":{},\"farey_decomp_mid\":{},\"kappa_exact_mid\":{:.6},",
                    "\"p_farey_theory_mid\":{:.6},\"p_farey_walk_mid\":{:.6},\"farey_pass_rel_err\":{:.6},",
                    "\"kappa_walk_primary\":{:.6},\"kappa_walk_aa\":{:.6}}}"
                ),
                r.p,
                r.a,
                r.b,
                r.h,
                r.n_fb,
                r.curve_abscissas,
                r.decomp_abscissas,
                r.p_decomp_exact,
                r.m_low,
                r.farey_curve_low,
                r.farey_decomp_low,
                r.kappa_exact_low,
                r.m_mid,
                r.phi2_mid,
                r.farey_curve_mid,
                r.farey_decomp_mid,
                r.kappa_exact_mid,
                r.p_farey_theory_mid,
                r.p_farey_walk_mid,
                r.farey_pass_rel_err,
                r.kappa_walk_primary,
                r.kappa_walk_aa
            )
        })
        .collect();

    let fmt_e2e = |rows: &[EndToEndCurveComparison]| -> Vec<String> {
        rows.iter()
            .map(|r| {
                format!(
                    concat!(
                        "    {{\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"h\":{},\"m_low\":{},\"n_fb\":{},",
                        "\"farey_ops_per_indep_rel\":{},\"farey_ideal_k0_ops_per_indep_rel\":{},",
                        "\"mitm_scan_ops_per_indep_rel\":{},\"mitm_table_ops_per_indep_rel\":{},",
                        "\"farey_total_dlp_ops\":{},\"mitm_scan_total_dlp_ops\":{},",
                        "\"mitm_table_total_dlp_ops\":{},\"rho_total_dlp_ops\":{},",
                        "\"rho_steps\":{},\"all_dlp_verified\":{}}}"
                    ),
                    r.p,
                    r.a,
                    r.b,
                    r.order,
                    r.h,
                    r.m_low,
                    r.n_fb,
                    r.farey_ops_per_indep_rel,
                    r.farey_ideal_k0_ops_per_indep_rel,
                    r.mitm_scan_ops_per_indep_rel,
                    r.mitm_table_ops_per_indep_rel,
                    r.farey_total_dlp_ops,
                    r.mitm_scan_total_dlp_ops,
                    r.mitm_table_total_dlp_ops,
                    r.rho_total_dlp_ops,
                    r.rho_steps,
                    r.all_dlp_verified
                )
            })
            .collect()
    };

    let out_json = format!(
        concat!(
            "{{\n",
            "  \"schema\": \"farey-nowrap-semaev-results/v1\",\n",
            "  \"study_id\": \"FAREY-NOWRAP-INTEGER-SEMAEV-20261221\",\n",
            "  \"root_seed\": {},\n",
            "  \"wall_seconds\": {:.4},\n",
            "  \"verdicts\": {{\n",
            "    \"p1_strict_nowrap_exact\": {},\n",
            "    \"p2_kappa_in_band_all_primes\": {},\n",
            "    \"p3_hgcd_rate_and_starvation\": {},\n",
            "    \"p4_dominated_by_mitm_and_rho\": {},\n",
            "    \"falsifier_fired\": {}\n",
            "  }},\n",
            "  \"totals\": {{\n",
            "    \"strict_triples_checked\": {},\n",
            "    \"strict_wrap_exceptions\": {},\n",
            "    \"strict_disc_nonsquare_exceptions\": {},\n",
            "    \"strict_solver_recalls\": {}\n",
            "  }},\n",
            "  \"prime_summaries\": [\n{}\n  ],\n",
            "  \"strict_nowrap_curves\": [\n{}\n  ],\n",
            "  \"kappa_curves\": [\n{}\n  ],\n",
            "  \"end_to_end_primary\": [\n{}\n  ],\n",
            "  \"end_to_end_aa\": [\n{}\n  ]\n",
            "}}\n"
        ),
        ROOT_SEED,
        wall_s,
        p1_pass,
        p2_all_in_band,
        p3_all_pass,
        p4_all_pass,
        falsifier_fired,
        total_strict_triples,
        total_strict_wrap_exc,
        total_strict_disc_exc,
        total_strict_recalls,
        prime_summaries_json.join(",\n"),
        strict_json.join(",\n"),
        kappa_json.join(",\n"),
        fmt_e2e(&e2e_primary_rows).join(",\n"),
        fmt_e2e(&e2e_aa_rows).join(",\n"),
    );

    fs::write(out_path, &out_json).expect("failed to write results JSON");
    println!(
        "FAREY-NOWRAP-INTEGER-SEMAEV-20261221 complete in {:.3}s -> {} (strict_triples={}, wrap_exc={}, P1={}, P2={}, P3={}, P4={}, falsifier={})",
        wall_s,
        out_path,
        total_strict_triples,
        total_strict_wrap_exc,
        p1_pass,
        p2_all_in_band,
        p3_all_pass,
        p4_all_pass,
        falsifier_fired
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut otto_mode: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut otto_seed: Option<u64> = None;
    let mut otto_metrics: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--otto-mode" => {
                otto_mode = Some(args[i + 1].clone());
                i += 2;
            }
            "--arm" => {
                otto_arm = Some(args[i + 1].clone());
                i += 2;
            }
            "--seed" => {
                otto_seed = Some(args[i + 1].parse().expect("invalid --seed"));
                i += 2;
            }
            "--metrics" => {
                otto_metrics = Some(args[i + 1].clone());
                i += 2;
            }
            other => panic!("unknown argument: {other}"),
        }
    }

    if let Some(mode) = otto_mode {
        run_otto_mode(
            &mode,
            &otto_arm.expect("--arm required"),
            otto_seed.expect("--seed required"),
            &otto_metrics.expect("--metrics required"),
        );
    } else {
        let path = out_path.unwrap_or_else(|| "results-summary.json".to_string());
        run_full_suite(&path);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hgcd_farey_bijection_exhaustive() {
        // Exhaustively verify Half-GCD bijection against direct (u, v) enumeration on 100% of F_p
        // whenever 2 * M^2 < p, including p = 10007 (p = 3 mod 4) and p = 100003.
        for &(p, ms) in &[
            (10_007u64, &[1i64, 7, 30, 70][..]),
            (100_003u64, &[5i64, 55, 110, 223][..]),
        ] {
            for &m in ms {
                assert!(2 * (m as u128) * (m as u128) < p as u128);
                let mut expected = vec![None; p as usize];
                let mut dummy = OpCounter::default();
                let mut count_expected = 0usize;
                for v in 1..=m {
                    let v_inv = fp_inv(v as u64, p, &mut dummy);
                    for u in -m..=m {
                        if gcd_u64(u.unsigned_abs(), v as u64) != 1 {
                            continue;
                        }
                        let x = fp_mul(i64_mod_p(u, p), v_inv, p, &mut dummy);
                        assert!(
                            expected[x as usize].is_none(),
                            "Farey collision inside 2*M^2 < p at x={x}"
                        );
                        expected[x as usize] = Some((u, v));
                        count_expected += 1;
                    }
                }
                assert_eq!(count_expected, farey_phi2(m));
                for (x, &exp) in expected.iter().enumerate() {
                    let got = farey_hgcd(x as u64, p, m, &mut dummy);
                    assert_eq!(got, exp, "Half-GCD mismatch at p={p}, M={m}, x={x}");
                }
            }
        }
    }

    #[test]
    fn test_fz_identities_discriminant_and_box_bound() {
        let p = 100_003u64;
        let mut dummy = OpCounter::default();
        for a in [-3i64, 0, 3] {
            for b in [-6i64, 2, 7] {
                let a_mod = i64_mod_p(a, p);
                let b_mod = i64_mod_p(b, p);
                let c_ab = box_const(a, b);
                let h = 3i64;
                let m = 4i64;
                for v1 in 1..=h {
                    for u1 in -h..=h {
                        for v2 in 1..=h {
                            for u2 in -h..=h {
                                for vr in 1..=m {
                                    for ur in -m..=m {
                                        let fz = f_z_i128(a, b, u1, v1, u2, v2, ur, vr);
                                        let (alpha, bh, gamma) =
                                            biquad_coeffs_i128(a, b, u1, v1, ur, vr);
                                        let bq = alpha * (u2 as i128).pow(2)
                                            + 2 * bh * (u2 as i128) * (v2 as i128)
                                            + gamma * (v2 as i128).pow(2);
                                        assert_eq!(fz, bq);

                                        let disc_lhs = bh * bh - alpha * gamma;
                                        let disc_rhs = 4
                                            * (v1 as i128)
                                            * (vr as i128)
                                            * weierstrass_hom(a, b, u1, v1)
                                            * weierstrass_hom(a, b, ur, vr);
                                        assert_eq!(disc_lhs, disc_rhs);

                                        let bound = c_ab * (h as i128).pow(4) * (m as i128).pow(2);
                                        assert!(fz.abs() <= bound);

                                        // Check modular denominator-clearing identity in F_p
                                        let x1 = fp_mul(
                                            i64_mod_p(u1, p),
                                            fp_inv(v1 as u64, p, &mut dummy),
                                            p,
                                            &mut dummy,
                                        );
                                        let x2 = fp_mul(
                                            i64_mod_p(u2, p),
                                            fp_inv(v2 as u64, p, &mut dummy),
                                            p,
                                            &mut dummy,
                                        );
                                        let xr = fp_mul(
                                            i64_mod_p(ur, p),
                                            fp_inv(vr as u64, p, &mut dummy),
                                            p,
                                            &mut dummy,
                                        );
                                        let dx = fp_sub(x1, x2, p);
                                        let x1x2 = fp_mul(x1, x2, p, &mut dummy);
                                        let x1px2 = fp_add(x1, x2, p);
                                        let t_hi = fp_mul(
                                            fp_mul(dx, dx, p, &mut dummy),
                                            fp_mul(xr, xr, p, &mut dummy),
                                            p,
                                            &mut dummy,
                                        );
                                        let mid_inner = fp_add(
                                            fp_mul(fp_add(x1x2, a_mod, p), x1px2, p, &mut dummy),
                                            fp_add(b_mod, b_mod, p),
                                            p,
                                        );
                                        let t_mid = fp_mul(
                                            fp_add(mid_inner, mid_inner, p),
                                            xr,
                                            p,
                                            &mut dummy,
                                        );
                                        let xm_a = fp_sub(x1x2, a_mod, p);
                                        let t_lo = fp_sub(
                                            fp_mul(xm_a, xm_a, p, &mut dummy),
                                            fp_mul(
                                                fp_mul(4, b_mod, p, &mut dummy),
                                                x1px2,
                                                p,
                                                &mut dummy,
                                            ),
                                            p,
                                        );
                                        let s3_mod = fp_add(fp_sub(t_hi, t_mid, p), t_lo, p);
                                        let v_prod = fp_mul(
                                            fp_mul((v1 * v1) as u64, (v2 * v2) as u64, p, &mut dummy),
                                            (vr * vr) as u64,
                                            p,
                                            &mut dummy,
                                        );
                                        let cleared_mod = fp_mul(v_prod, s3_mod, p, &mut dummy);
                                        let fz_mod = fz.rem_euclid(p as i128) as u64;
                                        assert_eq!(cleared_mod, fz_mod);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn test_strict_and_bounded_wrap_solvers_exact_recall() {
        // Test 100% recall of bounded-wrap F_Z = k * p solver on p = 100003, H = 6, M = 45.
        let spec = &CURVE_PANEL[0]; // p = 100003, y^2 = x^3 + 2
        let a_mod = i64_mod_p(spec.a, spec.p);
        let fb = build_farey_fb(spec.p, spec.a, spec.b, 6);
        let mut dummy = OpCounter::default();
        let mut k0_dummy = OpCounter::default();
        let mut tested_pairs = 0usize;
        for i in 0..fb.points.len() {
            for j in i..fb.points.len() {
                let pi = fb.points[i];
                let pj = fb.points[j];
                let signs: &[i8] = if i == j { &[1] } else { &[1, -1] };
                for &sgn in signs {
                    let p2 = if sgn == 1 {
                        Some((pj.x, pj.y))
                    } else {
                        ec_neg(spec.p, Some((pj.x, pj.y)))
                    };
                    if let Some(r_pt) = ec_add(spec.p, a_mod, Some((pi.x, pi.y)), p2, &mut dummy) {
                        if let Some((ur, vr)) = farey_hgcd(r_pt.0, spec.p, 80, &mut dummy) {
                            tested_pairs += 1;
                            let got = solve_bounded_wrap_fz(
                                spec.p,
                                spec.a,
                                spec.b,
                                a_mod,
                                &fb,
                                ur,
                                vr,
                                r_pt,
                                &mut dummy,
                                &mut k0_dummy,
                            );
                            assert!(
                                got.is_some(),
                                "bounded-wrap integer F_Z solver missed valid pair ({i}, {j})"
                            );
                        }
                    }
                }
            }
        }
        assert!(tested_pairs > 40);
    }

    #[test]
    fn test_blind_dlp_all_four_arms_agree() {
        let r97 = fp_sqrt(2, 97).unwrap();
        assert_eq!((r97 * r97) % 97, 2);

        let spec = &CURVE_PANEL[0];
        let cmp = run_end_to_end_curve(spec, &[1]);
        assert!(cmp.all_dlp_verified);
        assert!(cmp.farey_ops_per_indep_rel > cmp.mitm_scan_ops_per_indep_rel);
        assert!(cmp.farey_total_dlp_ops > cmp.rho_total_dlp_ops);
    }
}
