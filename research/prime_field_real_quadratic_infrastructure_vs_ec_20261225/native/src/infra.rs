//! Exact Shanks Infrastructure of Real Quadratic Fields Q(sqrt(D)) (Delta = 4D, D == 3 mod 4 prime):
//! - Indefinite binary quadratic form arithmetic (rho baby steps, ideal composition + reduction)
//! - Exact BigInt Pell fundamental unit recovery (x^2 - D y^2 == 1)
//! - Giant-step infrastructure exponentiation f_near(d)
//! - Live Buchmann-Vollmer L_D[1/2] Infrastructure Index Calculus (exact BigInt HNF + fixed-point distances)
//! - Matched unknown-order O(sqrt(R_D)) Shanks Infrastructure BSGS

use crate::bigint::BigInt;
use std::collections::HashMap;
use std::time::Instant;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Form {
    pub a: i64,
    pub b: i64,
    pub c: i64,
}

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        self.next_u64() % upper
    }
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while (x as u128 + 1) * (x as u128 + 1) <= n as u128 {
        x += 1;
    }
    while (x as u128) * (x as u128) > n as u128 {
        x -= 1;
    }
    x
}

fn mod_mul_u64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            res = mod_mul_u64(res, base, m);
        }
        base = mod_mul_u64(base, base, m);
        exp >>= 1;
    }
    res
}

/// Deterministic Miller-Rabin primality test valid for all u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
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
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mod_mul_u64(x, x, n);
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

/// Sample a deterministic prime D == 3 (mod 4) such that Delta = 4*D has exact bit-length `delta_bits`.
pub fn sample_disc_prime_3mod4(
    rng: &mut SplitMix64,
    delta_bits: u32,
    used: &mut Vec<u64>,
) -> (u64, i64) {
    assert!((10..=56).contains(&delta_bits));
    let d_bits = delta_bits - 2;
    let lo = 1u64 << (d_bits - 1);
    let span = lo; // [2^{d_bits-1}, 2^{d_bits})
    for _ in 0..500_000 {
        let mut cand = lo + rng.gen_range(span);
        cand = (cand & !3) | 3; // force == 3 mod 4
        if cand < lo {
            cand += 4;
        }
        if cand >= (lo << 1) {
            cand -= 4;
        }
        if is_prime_u64(cand) && !used.contains(&cand) {
            used.push(cand);
            return (cand, (cand * 4) as i64);
        }
    }
    panic!("failed to sample prime D == 3 mod 4 for delta_bits={delta_bits}");
}

pub fn disc_of(f: &Form) -> i128 {
    (f.b as i128) * (f.b as i128) - 4i128 * (f.a as i128) * (f.c as i128)
}

pub fn principal_form(delta: i64) -> Form {
    let s = isqrt_u64(delta as u64) as i64;
    let b0 = if (s & 1) == (delta & 1) { s } else { s - 1 };
    let c0 = (((b0 as i128) * (b0 as i128) - (delta as i128)) / 4) as i64;
    Form { a: 1, b: b0, c: c0 }
}

pub fn is_reduced(f: &Form, s: i64) -> bool {
    f.a > 0 && f.b > 0 && f.b <= s && (s - f.b) < 2 * f.a && 2 * f.a <= (s + f.b)
}

#[inline]
fn floor_div_i128(num: i128, den: i128) -> i128 {
    debug_assert!(den > 0);
    num.div_euclid(den)
}

/// Normalize `b` modulo `2a` without changing the ideal J = Z*a + Z*(b + sqrt(Delta))/2.
/// Distance change is identically 0.
pub fn normalize_form(a: i64, b: i64, delta: i64, s: i64) -> Form {
    assert!(a > 0);
    let two_a = 2i128 * (a as i128);
    let target = if a <= s { s as i128 } else { a as i128 };
    let q = floor_div_i128(target - (b as i128), two_a);
    let b_new = (b as i128) + two_a * q;
    let num = b_new * b_new - (delta as i128);
    debug_assert_eq!(num % (4i128 * (a as i128)), 0);
    let c_new = num / (4i128 * (a as i128));
    Form {
        a,
        b: b_new as i64,
        c: c_new as i64,
    }
}

/// One reduction / rho step on an integral ideal J = (a, b, c) with a > 0.
/// Returns `(next_form, delta_dist, unsigned_q)`.
pub fn rho_step(f: &Form, delta: i64, s: i64, sqrt_d: f64) -> (Form, f64, i64) {
    let a_new = f.c.abs();
    assert!(a_new > 0, "degenerate form with c == 0 (square discriminant?)");
    let bf = f.b as f64;
    let delta_dist = 0.5 * ((bf + sqrt_d) / (bf - sqrt_d)).abs().ln();
    let two_a_new = 2i128 * (a_new as i128);
    let q = if a_new <= s {
        floor_div_i128((f.b as i128) + (s as i128), two_a_new)
    } else {
        floor_div_i128((f.b as i128) + (a_new as i128), two_a_new)
    };
    let b_new = two_a_new * q - (f.b as i128);
    let num = b_new * b_new - (delta as i128);
    debug_assert_eq!(num % (4i128 * (a_new as i128)), 0);
    let c_new = num / (4i128 * (a_new as i128));
    (
        Form {
            a: a_new,
            b: b_new as i64,
            c: c_new as i64,
        },
        delta_dist,
        q as i64,
    )
}

const FP_BITS: usize = 96;
const LN2_FP96: i128 = 54_916_777_467_707_473_351_141_471_128i128;

fn sqrt_delta_fp96(delta: i64) -> u128 {
    let bi = BigInt::from_i64(delta).shl_bits(2 * FP_BITS).isqrt();
    bi.to_i128_checked().expect("sqrt(Delta)*2^96 fits in i128") as u128
}

/// Exact multiply-and-shift `(a * b) >> 96` for signed `|a|, |b| < 2^97` (zero heap alloc).
#[inline]
fn mul_i128_shr96(a: i128, b: i128) -> i128 {
    let neg = (a < 0) ^ (b < 0);
    let ua = a.unsigned_abs();
    let ub = b.unsigned_abs();
    let a_lo = ua & 0xffff_ffff_ffff_ffff;
    let a_hi = ua >> 64;
    let b_lo = ub & 0xffff_ffff_ffff_ffff;
    let b_hi = ub >> 64;
    let p0 = a_lo * b_lo;
    let p1 = a_lo * b_hi;
    let p2 = a_hi * b_lo;
    let p3 = a_hi * b_hi;
    let mid = (p0 >> 64) + (p1 & 0xffff_ffff_ffff_ffff) + (p2 & 0xffff_ffff_ffff_ffff);
    let hi = p3 + (p1 >> 64) + (p2 >> 64) + (mid >> 64);
    let mid_lo = mid & 0xffff_ffff_ffff_ffff;
    let res = (hi << 32) | (mid_lo >> 32);
    if neg { -(res as i128) } else { res as i128 }
}

/// Precomputed round(2^96 / (2*k + 1)) for k = 1..=18 (zero divisions in Taylor loop)
const INV_ODD_FP96: [i128; 19] = [
    79_228_162_514_264_337_593_543_950_336, // 1/1
    26_409_387_504_754_779_197_847_983_445, // 1/3
    15_845_632_502_852_867_518_708_790_067, // 1/5
    11_318_308_930_609_191_084_791_992_905, // 1/7
     8_803_129_168_251_593_065_949_327_815, // 1/9
     7_202_560_228_569_485_235_776_722_758, // 1/11
     6_094_474_039_558_795_199_503_380_795, // 1/13
     5_281_877_500_950_955_839_569_596_689, // 1/15
     4_660_480_147_897_902_211_384_938_255, // 1/17
     4_169_903_290_224_438_820_712_839_491, // 1/19
     3_772_769_643_536_397_028_263_997_635, // 1/21
     3_444_702_718_011_492_938_849_736_971, // 1/23
     3_169_126_500_570_573_503_741_758_013, // 1/25
     2_934_376_389_417_197_688_649_775_938, // 1/27
     2_732_005_603_940_149_572_191_170_701, // 1/29
     2_555_747_177_879_494_761_082_062_914, // 1/31
     2_400_853_409_523_161_745_258_907_586, // 1/33
     2_263_661_786_121_838_216_958_398_581, // 1/35
     2_141_301_689_574_711_826_852_539_198, // 1/37
];

/// Fast Newton-Raphson `((diff << 96) / sum)` for `0 <= diff < sum`, `sum < 2^97` (zero u128 div).
#[inline]
fn div_shl96_newton(diff: u128, sum: u128) -> u128 {
    if diff == 0 {
        return 0;
    }
    // Normalize `sum` to s_norm in [2^95, 2^96) by shifting left or right
    let bl = 128 - sum.leading_zeros() as i32;
    let shift = 96 - bl; // so s_norm = sum << shift has bit_len == 96
    let s_norm = if shift >= 0 {
        sum << (shift as u32)
    } else {
        sum >> ((-shift) as u32)
    };
    // Initial 53-bit reciprocal approximation: r0 ~ 2^192 / s_norm scaled to 2^96
    let s_f = (s_norm as f64) * (2.0_f64).powi(-96); // in [0.5, 1.0)
    let r_f = (1.0 / s_f) * (2.0_f64).powi(95); // in (2^95, 2^96]
    let mut x = (r_f as u128).min((1u128 << 96) - 1);
    // Wait: x represents (2^95 / s_f) = (2^191 / s_norm).
    // One Newton step: x' = x * (2^96 - (s_norm * x >> 95)) >> 95 -> 106-bit accuracy!
    // Compute prod = (s_norm * x) >> 95 in 256-bit via split u64
    let mul_shr = |a: u128, b: u128, sh: u32| -> u128 {
        let al = a & 0xffff_ffff_ffff_ffff;
        let ah = a >> 64;
        let bl_ = b & 0xffff_ffff_ffff_ffff;
        let bh = b >> 64;
        let p0 = al * bl_;
        let p1 = al * bh;
        let p2 = ah * bl_;
        let p3 = ah * bh;
        let mid = (p0 >> 64) + (p1 & 0xffff_ffff_ffff_ffff) + (p2 & 0xffff_ffff_ffff_ffff);
        let hi = p3 + (p1 >> 64) + (p2 >> 64) + (mid >> 64);
        let mid_lo = mid & 0xffff_ffff_ffff_ffff;
        if sh >= 64 {
            let s2 = sh - 64;
            (hi << (64 - s2)) | (mid_lo >> s2)
        } else {
            (hi << (128 - sh)) | (mid_lo << (64 - sh)) | ((p0 & 0xffff_ffff_ffff_ffff) >> sh)
        }
    };
    let sx = mul_shr(s_norm, x, 95); // ~ 2^96
    let two = 2u128 << 95; // 2^96
    let corr = two.wrapping_sub(sx); // ~ 2^95? Wait: 2*2^95 - 2^96 = 0! Need 2*2^96 - sx!
    let _ = corr;
    // Let x_rep = x / 2^95 ~ 1/s_f in (1, 2]. Then s_f * x_rep = (s_norm * x) / 2^191 ~ 1.
    // So sx = (s_norm * x) >> 95 ~ 2^96.
    // Newton step for 1/s_f: x_new = x * (2 - s_f * x_rep) = x * (2 * 2^96 - sx) >> 96!
    let two_96 = 1u128 << 97;
    let factor = two_96 - sx; // ~ 2^96
    x = mul_shr(x, factor, 96);
    // Now x ~ 2^191 / s_norm = 2^(191 - shift) / sum to 105 bits.
    // We want (diff << 96) / sum = (diff * x) >> (95 - shift).
    let d_norm = if shift >= 0 {
        diff << (shift as u32)
    } else {
        diff >> ((-shift) as u32)
    };
    mul_shr(d_norm, x, 95)
}

/// Zero-allocation, division-free stack `u128` computation of
/// `0.5 * ln(|(sqrt(Delta) + b) / (sqrt(Delta) - b)|)` scaled by `2^96`.
#[inline]
fn dd_fp96_from_b(b: i64, sqrt_d96: u128) -> i128 {
    let abs_b = b.unsigned_abs();
    if abs_b >= (1u64 << 30) {
        let s96 = BigInt::from_i128(sqrt_d96 as i128);
        let b96 = BigInt::from_i64(b).shl_bits(FP_BITS);
        let mut num = s96.add(&b96).abs();
        let mut den = s96.sub(&b96).abs();
        let mut e: i32 = (num.bit_len() as i32) - (den.bit_len() as i32);
        if e > 0 {
            den = den.shl_bits(e as usize);
        } else if e < 0 {
            num = num.shl_bits((-e) as usize);
        }
        if num.mul_i64(10) > den.mul_i64(14) {
            den = den.shl_bits(1);
            e += 1;
        } else if num.mul_i64(14) < den.mul_i64(10) {
            num = num.shl_bits(1);
            e -= 1;
        }
        let diff = num.sub(&den).shl_bits(FP_BITS);
        let sum = num.add(&den);
        let (z_bi, _) = diff.div_rem_trunc(&sum);
        let z = z_bi.to_i128_checked().expect("z fits in i128");
        let z2 = mul_i128_shr96(z, z);
        let mut term = z;
        let mut acc = z;
        for &inv_odd in INV_ODD_FP96.iter().skip(1) {
            term = mul_i128_shr96(term, z2);
            if term == 0 {
                break;
            }
            acc += mul_i128_shr96(term, inv_odd);
        }
        return ((e as i128) * LN2_FP96) / 2 + acc;
    }
    let b_mag = (abs_b as u128) << FP_BITS;
    let (mut num, mut den) = if b >= 0 {
        let n = sqrt_d96 + b_mag;
        let d = sqrt_d96.abs_diff(b_mag);
        (n, d)
    } else {
        let n = sqrt_d96.abs_diff(b_mag);
        let d = sqrt_d96 + b_mag;
        (n, d)
    };
    let nl = 128 - num.leading_zeros() as i32;
    let dl = 128 - den.leading_zeros() as i32;
    let mut e = nl - dl;
    if e > 0 {
        if nl > 124 {
            num >>= (nl - 124) as u32;
            let sh = e - (nl - 124);
            if sh > 0 {
                den <<= sh as u32;
            } else {
                den >>= (-sh) as u32;
            }
        } else {
            den <<= e as u32;
        }
    } else if e < 0 {
        let shift = (-e) as u32;
        if dl > 124 {
            den >>= (dl - 124) as u32;
            let sh = (-e) - (dl - 124);
            if sh > 0 {
                num <<= sh as u32;
            } else {
                num >>= (-sh) as u32;
            }
        } else {
            num <<= shift;
        }
    }
    let top = 128 - num.max(den).leading_zeros();
    if top > 95 {
        let s = top - 95;
        num >>= s;
        den >>= s;
    }
    if num * 10 > den * 14 {
        den <<= 1;
        e += 1;
    } else if num * 14 < den * 10 {
        num <<= 1;
        e -= 1;
    }
    let sum = num + den;
    let (z_neg, diff) = if num >= den {
        (false, num - den)
    } else {
        (true, den - num)
    };
    let q_acc = div_shl96_newton(diff, sum);
    let z = if z_neg { -(q_acc as i128) } else { q_acc as i128 };
    let z2 = mul_i128_shr96(z, z);
    let mut term = z;
    let mut acc = z;
    for &inv_odd in INV_ODD_FP96.iter().skip(1) {
        term = mul_i128_shr96(term, z2);
        if term == 0 {
            break;
        }
        acc += mul_i128_shr96(term, inv_odd);
    }
    ((e as i128) * LN2_FP96) / 2 + acc
}

pub fn reduce_form_fp(
    f: Form,
    delta: i64,
    s: i64,
    sqrt_d: f64,
    sqrt_d96: u128,
    max_steps: usize,
) -> (Form, f64, BigInt, usize) {
    let mut cur = normalize_form(f.a, f.b, delta, s);
    let mut dist = 0.0f64;
    let mut dist_fp = 0i128;
    let mut steps = 0usize;
    while !is_reduced(&cur, s) {
        assert!(steps < max_steps, "indefinite form reduction exceeded cap {max_steps}");
        dist_fp += dd_fp96_from_b(cur.b, sqrt_d96);
        let (nxt, dd, _) = rho_step(&cur, delta, s, sqrt_d);
        cur = nxt;
        dist += dd;
        steps += 1;
    }
    (cur, dist, BigInt::from_i128(dist_fp), steps)
}

pub fn reduce_form(
    f: Form,
    delta: i64,
    s: i64,
    sqrt_d: f64,
    max_steps: usize,
) -> (Form, f64, usize) {
    let mut cur = normalize_form(f.a, f.b, delta, s);
    let mut dist = 0.0f64;
    let mut steps = 0usize;
    while !is_reduced(&cur, s) {
        assert!(steps < max_steps, "indefinite form reduction exceeded cap {max_steps}");
        let (nxt, dd, _) = rho_step(&cur, delta, s, sqrt_d);
        cur = nxt;
        dist += dd;
        steps += 1;
    }
    (cur, dist, steps)
}

fn xgcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    let (mut old_r, mut r) = (a, b);
    let (mut old_s, mut s) = (1i128, 0i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r.div_euclid(r);
        let nr = old_r - q * r;
        let ns = old_s - q * s;
        let nt = old_t - q * t;
        old_r = r;
        r = nr;
        old_s = s;
        s = ns;
        old_t = t;
        t = nt;
    }
    if old_r < 0 {
        (-old_r, -old_s, -old_t)
    } else {
        (old_r, old_s, old_t)
    }
}

/// Exact ideal composition of J1 = (a1, b1, c1) and J2 = (a2, b2, c2) with a1, a2 > 0.
/// Returns `(unreduced_normalized_product, g)` where `a3 * g^2 == a1 * a2`.
pub fn compose_forms(f1: &Form, f2: &Form, delta: i64, s: i64) -> (Form, i64) {
    let a1 = f1.a as i128;
    let a2 = f2.a as i128;
    let b1 = f1.b as i128;
    let b2 = f2.b as i128;
    let c2 = f2.c as i128;
    let sb = (b1 + b2) / 2;
    let m = (b1 - b2) / 2;
    let (d1, _u1, v1) = xgcd_i128(a1, a2);
    let (g, u2, v2) = xgcd_i128(d1, sb);
    let a1g = a1 / g;
    let a2g = a2 / g;
    let a3 = a1g * a2g;
    let k = (u2 * v1 % a1g * (m % a1g) - v2 * (c2 % a1g)).rem_euclid(a1g);
    let b3 = b2 + 2 * a2g * k;
    let two_a3 = 2 * a3;
    let b3_mod = b3.rem_euclid(two_a3);
    let norm = normalize_form(a3 as i64, b3_mod as i64, delta, s);
    debug_assert_eq!(disc_of(&norm), delta as i128);
    (norm, g as i64)
}

pub fn compose_reduce_fp(
    f1: &Form,
    f2: &Form,
    delta: i64,
    s: i64,
    sqrt_d: f64,
    sqrt_d96: u128,
    max_steps: usize,
) -> (Form, f64, BigInt, usize, i64) {
    let (prod, g) = compose_forms(f1, f2, delta, s);
    let (red, dd, dd_fp, steps) = reduce_form_fp(prod, delta, s, sqrt_d, sqrt_d96, max_steps);
    (red, dd, dd_fp, steps, g)
}

pub fn compose_reduce(
    f1: &Form,
    f2: &Form,
    delta: i64,
    s: i64,
    sqrt_d: f64,
    max_steps: usize,
) -> (Form, f64, usize, i64) {
    let (prod, g) = compose_forms(f1, f2, delta, s);
    let (red, dd, steps) = reduce_form(prod, delta, s, sqrt_d, max_steps);
    (red, dd, steps, g)
}

pub fn inverse_form(f: &Form, delta: i64, s: i64) -> Form {
    normalize_form(f.a, -f.b, delta, s)
}

/// Panel 1: Exact principal rho-cycle walk + exact BigInt Pell fundamental unit x^2 - D y^2 == 1.
#[derive(Clone, Debug)]
pub struct PellCycleResult {
    pub d_radicand: u64,
    pub delta: i64,
    pub cycle_len: usize,
    pub r_cycle: f64,
    pub r_pell: f64,
    pub r_abs_err: f64,
    pub pell_verified: bool,
    pub x_bits: usize,
    pub y_bits: usize,
    pub all_reduced_norm_compressed: bool,
    pub mean_norm_bit_ratio: f64,
    pub all_steps_strictly_monotone: bool,
    pub lag1_autocorr: f64,
    pub forms: Vec<(Form, f64)>,
}

pub fn walk_pell_cycle(d_radicand: u64, max_steps: usize) -> PellCycleResult {
    let delta = (d_radicand * 4) as i64;
    let s = isqrt_u64(delta as u64) as i64;
    let sqrt_d = (delta as f64).sqrt();
    let f0 = principal_form(delta);
    assert!(is_reduced(&f0, s));
    assert_eq!(disc_of(&f0), delta as i128);

    // 2x2 BigInt matrix M = [[u, v], [w, z]] initially identity.
    // At step idx (0-indexed), signed form has sign = (+1 if idx even else -1),
    // so k = (-sign) * q. M <- M * [[0, -1], [1, k]] = [[v, -u + k*v], [z, -w + k*z]].
    let mut u = BigInt::one();
    let mut v = BigInt::zero();
    let mut w = BigInt::zero();
    let mut z = BigInt::one();

    let mut cur = f0;
    let mut dist = 0.0f64;
    let mut forms = Vec::new();
    let mut all_compressed = true;
    let mut sum_norm_ratio = 0.0f64;
    let mut all_mono = true;
    let log2_delta = (delta as f64).log2();

    for step in 0..max_steps {
        forms.push((cur, dist));
        if (cur.a as f64) >= sqrt_d {
            all_compressed = false;
        }
        sum_norm_ratio += (cur.a as f64).log2() / log2_delta;

        let (nxt, dd, q) = rho_step(&cur, delta, s, sqrt_d);
        if dd <= 0.0 {
            all_mono = false;
        }
        let k = if step % 2 == 0 { -q } else { q };
        let new_u = v.clone();
        let new_v = v.mul_i64(k).sub(&u);
        let new_w = z.clone();
        let new_z = z.mul_i64(k).sub(&w);
        u = new_u;
        v = new_v;
        w = new_w;
        z = new_z;

        cur = nxt;
        dist += dd;
        if cur == f0 && (step + 1) % 2 == 0 {
            let cycle_len = step + 1;
            // Column 0 is (p, q) = (u, w); x = |p + (b0/2)*q|, y = |q|
            let half_b0 = f0.b / 2;
            let x = u.add(&w.mul_i64(half_b0)).abs();
            let y = w.abs();
            let lhs = x.mul(&x).sub(&y.mul(&y).mul(&BigInt::from_u64(d_radicand)));
            let pell_verified = lhs == BigInt::one();
            let r_pell = BigInt::ln_pell_unit(&x, &y, d_radicand);
            let r_abs_err = (dist - r_pell).abs();

            // Lag-1 autocorrelation of distances along the principal cycle
            let ds: Vec<f64> = forms.iter().map(|(_, d)| *d).collect();
            let lag1 = lag1_autocorrelation(&ds);

            return PellCycleResult {
                d_radicand,
                delta,
                cycle_len,
                r_cycle: dist,
                r_pell,
                r_abs_err,
                pell_verified,
                x_bits: x.bit_len(),
                y_bits: y.bit_len(),
                all_reduced_norm_compressed: all_compressed,
                mean_norm_bit_ratio: sum_norm_ratio / (forms.len() as f64),
                all_steps_strictly_monotone: all_mono,
                lag1_autocorr: lag1,
                forms,
            };
        }
    }
    panic!("Pell cycle did not close within {max_steps} steps for D={d_radicand}");
}

pub fn lag1_autocorrelation(xs: &[f64]) -> f64 {
    if xs.len() < 3 {
        return 0.0;
    }
    let n = xs.len() - 1;
    let mx = xs[..n].iter().sum::<f64>() / (n as f64);
    let my = xs[1..].iter().sum::<f64>() / (n as f64);
    let mut num = 0.0;
    let mut vx = 0.0;
    let mut vy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = xs[i + 1] - my;
        num += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    if vx <= 0.0 || vy <= 0.0 {
        0.0
    } else {
        num / (vx * vy).sqrt()
    }
}

/// Giant-step infrastructure exponentiator `f_near(target_d)` via precomputed doubling table.
#[derive(Clone, Debug)]
pub struct InfraExp {
    pub delta: i64,
    pub s: i64,
    pub sqrt_d: f64,
    pub sqrt_d96: u128,
    pub ln_delta: f64,
    pub f0: Form,
    pub powers: Vec<(Form, f64, BigInt)>,
    pub max_reduce_steps: usize,
}

impl InfraExp {
    pub fn new(delta: i64, max_dist: f64, max_reduce_steps: usize) -> Self {
        let s = isqrt_u64(delta as u64) as i64;
        let sqrt_d = (delta as f64).sqrt();
        let sqrt_d96 = sqrt_delta_fp96(delta);
        let ln_delta = (delta as f64).ln();
        let f0 = principal_form(delta);
        let mut powers = Vec::new();
        let mut cur = f0;
        let mut cur_d = 0.0;
        let mut cur_fp = BigInt::zero();
        while cur_d < 1.5 {
            let d96 = dd_fp96_from_b(cur.b, sqrt_d96);
            let (nxt, dd, _) = rho_step(&cur, delta, s, sqrt_d);
            cur = nxt;
            cur_d += dd;
            cur_fp = cur_fp.add(&BigInt::from_i128(d96));
        }
        powers.push((cur, cur_d, cur_fp.clone()));
        let inv96 = (2.0_f64).powi(-(FP_BITS as i32));
        while cur_d < max_dist && powers.len() < 70 {
            let (mut nxt, _dd, dd_fp, _, _) =
                compose_reduce_fp(&cur, &cur, delta, s, sqrt_d, sqrt_d96, max_reduce_steps);
            let mut nxt_fp = cur_fp.add(&cur_fp).add(&dd_fp);
            let mut nxt_d = nxt_fp.to_f64() * inv96;
            while nxt_d < 1.4 * cur_d {
                let d96 = dd_fp96_from_b(nxt.b, sqrt_d96);
                let (s_f, _s_d, _) = rho_step(&nxt, delta, s, sqrt_d);
                nxt = s_f;
                nxt_fp = nxt_fp.add(&BigInt::from_i128(d96));
                nxt_d = nxt_fp.to_f64() * inv96;
            }
            powers.push((nxt, nxt_d, nxt_fp.clone()));
            cur = nxt;
            cur_d = nxt_d;
            cur_fp = nxt_fp;
        }
        Self {
            delta,
            s,
            sqrt_d,
            sqrt_d96,
            ln_delta,
            f0,
            powers,
            max_reduce_steps,
        }
    }

    /// Jump to the reduced principal form closest to `target_d > 0`, returning `(form, exact_d, exact_fp96, ops)`.
    pub fn jump_near(&self, target_d: f64, match_target: Option<&Form>) -> (Form, f64, BigInt, usize) {
        let mut ops = 0usize;
        let inv96 = (2.0_f64).powi(-(FP_BITS as i32));
        if target_d <= 3.0 * self.ln_delta + 6.0 {
            let mut cur = self.f0;
            let mut cur_fp = BigInt::zero();
            let mut cur_d = 0.0;
            let mut best = (cur, cur_d, cur_fp.clone());
            let mut best_err = (target_d - cur_d).abs();
            for _ in 0..4000 {
                if let Some(t) = match_target {
                    if &cur == t && (cur_d - target_d).abs() < self.ln_delta + 4.0 {
                        return (cur, cur_d, cur_fp, ops);
                    }
                }
                if cur_d > target_d + self.ln_delta + 4.0 {
                    break;
                }
                let d96 = dd_fp96_from_b(cur.b, self.sqrt_d96);
                let (nxt, _dd, _) = rho_step(&cur, self.delta, self.s, self.sqrt_d);
                cur = nxt;
                cur_fp = cur_fp.add(&BigInt::from_i128(d96));
                cur_d = cur_fp.to_f64() * inv96;
                ops += 1;
                let err = (target_d - cur_d).abs();
                if err < best_err {
                    best = (cur, cur_d, cur_fp.clone());
                    best_err = err;
                }
            }
            return (best.0, best.1, best.2, ops);
        }

        let aim = (target_d - 2.5 * self.ln_delta - 4.0).max(0.0);
        let mut cur = self.f0;
        let mut cur_fp = BigInt::zero();
        let mut cur_d = 0.0;
        for (pf, pd, pfp) in self.powers.iter().rev() {
            let mut reps = 0;
            while cur_d + *pd <= aim && reps < 4 {
                let (nxt, _dd, dd_fp, rsteps, _) = compose_reduce_fp(
                    &cur,
                    pf,
                    self.delta,
                    self.s,
                    self.sqrt_d,
                    self.sqrt_d96,
                    self.max_reduce_steps,
                );
                cur = nxt;
                cur_fp = cur_fp.add(pfp).add(&dd_fp);
                cur_d = cur_fp.to_f64() * inv96;
                ops += 1 + rsteps;
                reps += 1;
            }
        }
        let mut best = (cur, cur_d, cur_fp.clone());
        let mut best_err = (target_d - cur_d).abs();
        let sweep_limit = target_d + 2.5 * self.ln_delta + 4.0;
        for _ in 0..8000 {
            if let Some(t) = match_target {
                if &cur == t && (cur_d - target_d).abs() < 2.5 * self.ln_delta + 4.0 {
                    return (cur, cur_d, cur_fp, ops);
                }
            }
            if cur_d > sweep_limit {
                break;
            }
            let d96 = dd_fp96_from_b(cur.b, self.sqrt_d96);
            let (nxt, _dd, _) = rho_step(&cur, self.delta, self.s, self.sqrt_d);
            cur = nxt;
            cur_fp = cur_fp.add(&BigInt::from_i128(d96));
            cur_d = cur_fp.to_f64() * inv96;
            ops += 1;
            let err = (target_d - cur_d).abs();
            if err < best_err {
                best = (cur, cur_d, cur_fp.clone());
                best_err = err;
            }
        }
        (best.0, best.1, best.2, ops)
    }
}

/// Legendre symbol (a / p) for odd prime p.
fn legendre_odd(a: u64, p: u64) -> i32 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = mod_pow_u64(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime p.
fn tonelli_shanks_odd(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_odd(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_u64(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_odd(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_u64(z, q, p);
    let mut t = mod_pow_u64(n, q, p);
    let mut r = mod_pow_u64(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul_u64(t, t, p);
        while tt != 1 {
            tt = mod_mul_u64(tt, tt, p);
            i += 1;
        }
        let b = mod_pow_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul_u64(b, b, p);
        t = mod_mul_u64(t, c, p);
        r = mod_mul_u64(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Debug)]
struct FbPrime {
    p: u64,
    bp: i64, // b_p in [0, 2p) with b_p^2 == Delta (mod 4p), ramified iff ramified == true
    ramified: bool,
    form: Form,
    inv_form: Form,
}

fn build_factor_base(delta: i64, bound: u64, min_k: usize, s: i64) -> (Vec<FbPrime>, u64) {
    let mut fb = Vec::new();
    // p = 2: Delta = 4D with D == 3 (mod 4), so 2 is ALWAYS ramified:
    // b_2 = 2 (since 2^2 - 4D = 4(1 - D) == 0 mod 8 because D is odd!)
    {
        let b2 = 2i64;
        let f = normalize_form(2, b2, delta, s);
        debug_assert_eq!(disc_of(&f), delta as i128);
        fb.push(FbPrime {
            p: 2,
            bp: b2,
            ramified: true,
            form: f,
            inv_form: f,
        });
    }
    let d_u64 = (delta as u64) / 4;
    let mut actual_bound = bound;
    let mut p = 3u64;
    while p <= bound || fb.len() < min_k {
        if is_prime_u64(p) {
            if d_u64.is_multiple_of(p) {
                let f = normalize_form(p as i64, 0, delta, s);
                debug_assert_eq!(disc_of(&f), delta as i128);
                fb.push(FbPrime {
                    p,
                    bp: 0,
                    ramified: true,
                    form: f,
                    inv_form: f,
                });
                actual_bound = actual_bound.max(p);
            } else {
                let leg = legendre_odd((delta as u64) % p, p);
                if leg == 1 {
                    let mut r = tonelli_shanks_odd((delta as u64) % p, p).expect("QR root");
                    if (r & 1) != ((delta as u64) & 1) {
                        r = p - r;
                    }
                    let bp = r as i64;
                    let f = normalize_form(p as i64, bp, delta, s);
                    let inv = inverse_form(&f, delta, s);
                    debug_assert_eq!(disc_of(&f), delta as i128);
                    fb.push(FbPrime {
                        p,
                        bp,
                        ramified: false,
                        form: f,
                        inv_form: inv,
                    });
                    actual_bound = actual_bound.max(p);
                }
            }
        }
        p += 2;
    }
    (fb, actual_bound)
}

/// Factor a reduced form's norm `a` over `fb`, returning exact signed exponent vector.
fn factor_form_over_fb(f: &Form, fb: &[FbPrime]) -> Option<Vec<i64>> {
    let mut rem = f.a as u64;
    let mut exps = vec![0i64; fb.len()];
    for (idx, fp) in fb.iter().enumerate() {
        if rem == 1 {
            break;
        }
        let mut e = 0i64;
        while rem.is_multiple_of(fp.p) {
            rem /= fp.p;
            e += 1;
        }
        if e > 0 {
            if fp.ramified {
                exps[idx] = e;
            } else {
                let two_p = 2 * (fp.p as i64);
                let bm = f.b.rem_euclid(two_p);
                let bpm = fp.bp.rem_euclid(two_p);
                if bm == bpm {
                    exps[idx] = e;
                } else {
                    debug_assert_eq!(bm, (two_p - bpm).rem_euclid(two_p));
                    exps[idx] = -e;
                }
            }
        }
    }
    if rem == 1 {
        Some(exps)
    } else {
        None
    }
}

/// Exact BigInt Row HNF on `rows` (each `(vec_of_len_K, fixed_point_dist)`),
/// keeping multipliers small via smallest-magnitude Euclidean pivot selection.
/// Returns `(hnf_rows, kernel_dists, pivot_count, la_ops)`.
type HnfRow = (Vec<BigInt>, BigInt);
type HnfOutput = (Vec<HnfRow>, Vec<BigInt>, Vec<usize>, usize, u64);

fn row_l1_bits(row: &[BigInt], col: usize) -> usize {
    row.iter().skip(col).map(|x| x.bit_len()).sum()
}

/// Exact BigInt Row HNF with Markowitz minimum-degree column ordering to eliminate
/// intermediate coefficient swell on sparse smooth-relation matrices.
fn compute_hnf_bigint(rows: &[(Vec<i64>, BigInt)], k: usize) -> HnfOutput {
    let mut mat: Vec<(Vec<BigInt>, BigInt)> = rows
        .iter()
        .map(|(v, d)| (v.iter().map(|&x| BigInt::from_i64(x)).collect(), d.clone()))
        .collect();
    let m = mat.len();
    let mut col_perm: Vec<usize> = (0..k).collect();
    let mut piv = 0usize;
    let mut la_ops = 0u64;

    for col in 0..k {
        // Markowitz column selection: pick column in col..k with fewest nonzeros in rows piv..m
        let mut best_col = col;
        let mut best_nnz = usize::MAX;
        for c in col..k {
            let nnz = mat.iter().skip(piv).filter(|r| !r.0[c].is_zero()).count();
            if nnz > 0 && nnz < best_nnz {
                best_nnz = nnz;
                best_col = c;
            }
        }
        if best_col != col {
            col_perm.swap(col, best_col);
            for row in &mut mat {
                row.0.swap(col, best_col);
            }
        }

        loop {
            let mut best_idx = None;
            let mut best_l1 = usize::MAX;
            for (r, row) in mat.iter().enumerate().skip(piv) {
                if !row.0[col].is_zero() {
                    let l1 = row_l1_bits(&row.0, col);
                    match best_idx {
                        None => {
                            best_idx = Some(r);
                            best_l1 = l1;
                        }
                        Some(bi) => {
                            let ord = row.0[col].cmp_abs(&mat[bi].0[col]);
                            if ord.is_lt() || (ord.is_eq() && l1 < best_l1) {
                                best_idx = Some(r);
                                best_l1 = l1;
                            }
                        }
                    }
                }
            }
            let Some(bi) = best_idx else {
                break;
            };
            mat.swap(piv, bi);
            if mat[piv].0[col].is_neg() {
                for entry in &mut mat[piv].0[col..k] {
                    *entry = entry.neg();
                }
                mat[piv].1 = mat[piv].1.neg();
            }
            let mut any_rem = false;
            let p_col = mat[piv].0[col].clone();
            let p_row = mat[piv].0.clone();
            let p_dist = mat[piv].1.clone();
            for row in mat.iter_mut().skip(piv + 1) {
                if !row.0[col].is_zero() {
                    let q = row.0[col].div_round(&p_col);
                    if !q.is_zero() {
                        for (c, pc) in p_row.iter().enumerate().take(k).skip(col) {
                            if !pc.is_zero() {
                                row.0[c] = row.0[c].sub(&q.mul(pc));
                                la_ops += 1;
                            }
                        }
                        row.1 = row.1.sub(&q.mul(&p_dist));
                        la_ops += 1;
                    }
                    if !row.0[col].is_zero() {
                        any_rem = true;
                    }
                }
            }
            if !any_rem {
                piv += 1;
                break;
            }
        }
        if piv >= m {
            break;
        }
    }

    let kernel_dists: Vec<BigInt> = mat[piv..].iter().map(|(_, d)| d.abs()).collect();
    (mat[..piv].to_vec(), kernel_dists, col_perm, piv, la_ops)
}

fn real_gcd(mut a: f64, mut b: f64, tol: f64) -> f64 {
    a = a.abs();
    b = b.abs();
    for _ in 0..80 {
        if b < tol {
            return a;
        }
        let q = (a / b).round();
        let r = (a - q * b).abs();
        a = b;
        b = r;
    }
    a
}

#[derive(Clone, Debug)]
pub struct InfraIcResult {
    pub d_radicand: u64,
    pub delta: i64,
    pub fb_bound: u64,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub ideal_ops: u64,
    pub la_ops: u64,
    pub wall_ms: f64,
    pub recovered_regulator: f64,
    pub recovered_target_dist: f64,
    pub regulator_verified: bool,
    pub target_verified: bool,
}

/// Live Buchmann-Vollmer L_D[1/2] Infrastructure Index Calculus (zero oracle R_D!).
pub fn solve_infra_ic(
    d_radicand: u64,
    target: Form,
    extra_relations: usize,
    walk_len: usize,
    max_trials: usize,
    max_reduce_steps: usize,
    rng: &mut SplitMix64,
) -> InfraIcResult {
    let t0 = Instant::now();
    let delta = (d_radicand * 4) as i64;
    let s = isqrt_u64(delta as u64) as i64;
    let sqrt_d = (delta as f64).sqrt();
    let ln_d = (delta as f64).ln();
    let l_half = (0.5 * (ln_d * ln_d.ln()).sqrt()).exp();
    let target_bound = ((0.75 * l_half).floor() as u64).max(29);
    let min_k = 8usize;
    let (fb, fb_bound) = build_factor_base(delta, target_bound, min_k, s);
    let k = fb.len();
    let f0 = principal_form(delta);

    let mut ideal_ops = 0u64;
    let mut relations: Vec<(Vec<i64>, BigInt)> = Vec::new();
    let mut prime_hits = vec![0usize; k];

    // Trivial exact ramified prime relations: 2 * p_i = (p_i), distance = 0
    for (idx, fp) in fb.iter().enumerate() {
        if fp.ramified {
            let mut row = vec![0i64; k];
            row[idx] = 2;
            relations.push((row, BigInt::zero()));
            prime_hits[idx] += 2;
        }
    }

    let fp_scale_pow2: i32 = FP_BITS as i32;
    let inv_scale = (2.0_f64).powi(-fp_scale_pow2);
    let mut target_rel_count = k + extra_relations;

    let exp = InfraExp::new(delta, 1e14, max_reduce_steps);
    let sqrt_d96 = exp.sqrt_d96;
    let usable_pows: Vec<(Form, BigInt)> = exp
        .powers
        .iter()
        .filter(|(_, pd, _)| *pd <= 4.0 * sqrt_d + 100.0)
        .map(|(f, _, pfp)| (*f, pfp.clone()))
        .collect();

    let collect_more = |relations: &mut Vec<(Vec<i64>, BigInt)>,
                        prime_hits: &mut [usize],
                        needed: usize,
                        ideal_ops: &mut u64,
                        rng: &mut SplitMix64| {
        let mut trials = 0usize;
        while relations.len() < needed && trials < max_trials {
            trials += 1;
            let mut v = vec![0i64; k];
            let min_idx = prime_hits
                .iter()
                .enumerate()
                .min_by_key(|&(_, &c)| c)
                .map(|(i, _)| i)
                .unwrap_or(0);
            let mut cur_form = fb[min_idx].form;
            v[min_idx] += 1;
            let mut cur_fp = BigInt::zero();

            if !usable_pows.is_empty() {
                let p_idx = rng.gen_range(usable_pows.len() as u64) as usize;
                let (pf, ref pfp) = usable_pows[p_idx];
                let (nxt, _dd, dd_fp, rsteps, _) = compose_reduce_fp(
                    &cur_form,
                    &pf,
                    delta,
                    s,
                    sqrt_d,
                    sqrt_d96,
                    max_reduce_steps,
                );
                cur_form = nxt;
                cur_fp = cur_fp.add(pfp).add(&dd_fp);
                *ideal_ops += 1 + (rsteps as u64);
            }
            if rng.gen_range(2) == 1 && !usable_pows.is_empty() {
                let p_idx2 = rng.gen_range(usable_pows.len() as u64) as usize;
                let (pf2, ref pfp2) = usable_pows[p_idx2];
                let (nxt, _dd, dd_fp, rsteps, _) = compose_reduce_fp(
                    &cur_form,
                    &pf2,
                    delta,
                    s,
                    sqrt_d,
                    sqrt_d96,
                    max_reduce_steps,
                );
                cur_form = nxt;
                cur_fp = cur_fp.add(pfp2).add(&dd_fp);
                *ideal_ops += 1 + (rsteps as u64);
            }
            if !is_reduced(&cur_form, s) {
                let (red, _dd, dd_fp, rsteps) =
                    reduce_form_fp(cur_form, delta, s, sqrt_d, sqrt_d96, max_reduce_steps);
                cur_form = red;
                cur_fp = cur_fp.add(&dd_fp);
                *ideal_ops += rsteps as u64;
            }

            let mut walk_f = cur_form;
            let mut walk_fp = cur_fp;
            for step in 0..walk_len {
                if let Some(u_exp) = factor_form_over_fb(&walk_f, &fb) {
                    let mut rel = vec![0i64; k];
                    let mut any_nz = false;
                    for i in 0..k {
                        rel[i] = u_exp[i] - v[i];
                        if rel[i] != 0 {
                            any_nz = true;
                        }
                    }
                    if any_nz || (walk_fp.to_f64() * inv_scale).abs() > 0.5 {
                        for i in 0..k {
                            if rel[i] != 0 {
                                prime_hits[i] += 1;
                            }
                        }
                        relations.push((rel, walk_fp.clone()));
                        if relations.len() >= needed {
                            break;
                        }
                    }
                }
                if step + 1 < walk_len {
                    let d96 = dd_fp96_from_b(walk_f.b, sqrt_d96);
                    let (nxt, _dd, _) = rho_step(&walk_f, delta, s, sqrt_d);
                    walk_f = nxt;
                    walk_fp = walk_fp.add(&BigInt::from_i128(d96));
                    *ideal_ops += 1;
                }
            }
        }
    };

    let mut total_la_ops = 0u64;
    let mut hnf_rows: Vec<(Vec<BigInt>, BigInt)> = Vec::new();
    let mut hnf_perm: Vec<usize> = (0..k).collect();
    let mut r_exact = 0.0f64;
    let mut r_fp_exact = BigInt::zero();
    let mut regulator_verified = false;

    for _round in 0..4 {
        collect_more(
            &mut relations,
            &mut prime_hits,
            target_rel_count,
            &mut ideal_ops,
            rng,
        );
        let (hnf, kern, perm, piv, la_ops) = compute_hnf_bigint(&relations, k);
        total_la_ops += la_ops;
        if piv < k {
            target_rel_count = relations.len() + 8;
            continue;
        }
        // Extract candidate regulator via self-verified real GCD of kernel distances
        let mut d_cands: Vec<f64> = kern
            .iter()
            .map(|bi| bi.to_f64() * inv_scale)
            .filter(|&v| v.is_finite() && v > 0.5 && v < 1e13)
            .collect();
        d_cands.sort_by(|a, b| a.partial_cmp(b).unwrap());
        if d_cands.is_empty() {
            target_rel_count = relations.len() + 8;
            continue;
        }
        // Find first self-verified multiple of R_Delta via jump_near
        let mut r_cur: Option<(f64, BigInt)> = None;
        for &v in &d_cands {
            let (lf, ld, lfp, jops) = exp.jump_near(v, Some(&f0));
            ideal_ops += jops as u64;
            if lf == f0 && ld > 0.5 && (ld - v).abs() < 0.25 {
                r_cur = Some((ld, lfp));
                break;
            }
        }
        if let Some((mut r_val, mut r_fp_cur)) = r_cur {
            // Check HNF diagonal product (lattice index); if too large and rounds remain, add relations
            let mut det_prod = BigInt::one();
            for (i, hrow) in hnf.iter().enumerate() {
                det_prod = det_prod.mul(&hrow.0[i]);
            }
            if det_prod.to_i64_checked().map(|d| d > 32).unwrap_or(true) && _round < 3 {
                target_rel_count = relations.len() + 8;
                continue;
            }
            // Refine via pairwise real_gcd with all other kernel candidates, verifying each reduction
            for &v in &d_cands {
                let g_try = real_gcd(r_val, v, 0.05);
                if g_try > 0.5 && g_try < r_val - 0.5 {
                    let (lf, ld, lfp, jops) = exp.jump_near(g_try, Some(&f0));
                    ideal_ops += jops as u64;
                    if lf == f0 && ld > 0.5 && (ld - g_try).abs() < 0.25 {
                        r_val = ld;
                        r_fp_cur = lfp;
                    }
                }
            }
            // Divide out any small prime factor q that still lands on f0
            let max_q: u64 = if r_val > 4.0 * sqrt_d { 2000 } else { 53 };
            loop {
                let mut reduced = false;
                for q in 2..=max_q {
                    if q > 2 && (q.is_multiple_of(2) || !is_prime_u64(q)) {
                        continue;
                    }
                    let cand = r_val / (q as f64);
                    if cand < 0.5 {
                        break;
                    }
                    let (qf, qd, qfp, qops) = exp.jump_near(cand, Some(&f0));
                    ideal_ops += qops as u64;
                    if qf == f0 && (qd - cand).abs() < 0.1 && qd > 0.5 {
                        r_val = qd;
                        r_fp_cur = qfp;
                        reduced = true;
                        break;
                    }
                }
                if !reduced {
                    break;
                }
            }
            r_exact = r_val;
            r_fp_exact = r_fp_cur;
            hnf_perm = perm;
            hnf_rows = hnf
                .into_iter()
                .map(|(vec_row, d_fp)| {
                    let (_, rem) = d_fp.div_rem_euclid(&r_fp_exact);
                    (vec_row, rem)
                })
                .collect();
            regulator_verified = true;
            break;
        }
        target_rel_count = relations.len() + 8;
    }

    assert!(
        regulator_verified,
        "IC failed to self-verify regulator for D={d_radicand} k={k} rels={} max_pow={:.2}",
        relations.len(),
        exp.powers.last().map(|x| x.1).unwrap_or(0.0)
    );

    // Solve target distance by walking from `target` to a B-smooth reduced ideal
    let r_fp = r_fp_exact;
    let mut recovered_target_dist = 0.0f64;
    let mut target_verified = false;

    for attempt in 0..max_trials {
        let mut w = vec![0i64; k];
        let mut cur_f = target;
        let mut cur_fp = BigInt::zero();
        if attempt > 0 {
            if !usable_pows.is_empty() {
                let p_idx = rng.gen_range(usable_pows.len() as u64) as usize;
                let (pf, ref pfp) = usable_pows[p_idx];
                let (nxt, _dd, dd_fp, rsteps, _) = compose_reduce_fp(
                    &cur_f,
                    &pf,
                    delta,
                    s,
                    sqrt_d,
                    sqrt_d96,
                    max_reduce_steps,
                );
                cur_f = nxt;
                cur_fp = cur_fp.add(pfp).add(&dd_fp);
                ideal_ops += 1 + (rsteps as u64);
            }
            let idx = rng.gen_range(k as u64) as usize;
            let sign = if fb[idx].ramified || rng.gen_range(2) == 0 {
                1
            } else {
                -1
            };
            let pf = if sign > 0 { &fb[idx].form } else { &fb[idx].inv_form };
            let (nxt, _dd, dd_fp, rsteps, _) = compose_reduce_fp(
                &cur_f,
                pf,
                delta,
                s,
                sqrt_d,
                sqrt_d96,
                max_reduce_steps,
            );
            cur_f = nxt;
            cur_fp = cur_fp.add(&dd_fp);
            ideal_ops += 1 + (rsteps as u64);
            w[idx] += sign;
        }
        for step in 0..walk_len {
            if let Some(u_exp) = factor_form_over_fb(&cur_f, &fb) {
                let mut rhs: Vec<BigInt> = hnf_perm
                    .iter()
                    .map(|&orig_c| BigInt::from_i64(u_exp[orig_c] - w[orig_c]))
                    .collect();
                let mut scale = BigInt::one();
                let mut acc_d = BigInt::zero();
                let mut mod_d = r_fp.clone();
                for (i, hrow) in hnf_rows.iter().enumerate() {
                    if !rhs[i].is_zero() {
                        let diag = &hrow.0[i];
                        let g = BigInt::gcd(&rhs[i], diag);
                        let (mult, _) = diag.div_rem_euclid(&g);
                        if mult != BigInt::one() {
                            for entry in rhs.iter_mut().skip(i) {
                                *entry = entry.mul(&mult);
                            }
                            scale = scale.mul(&mult);
                            acc_d = acc_d.mul(&mult);
                            mod_d = mod_d.mul(&mult);
                        }
                        let (q, rem) = rhs[i].div_rem_trunc(diag);
                        debug_assert!(rem.is_zero());
                        for (c, r_entry) in rhs.iter_mut().enumerate().take(k).skip(i) {
                            if !hrow.0[c].is_zero() {
                                *r_entry = r_entry.sub(&q.mul(&hrow.0[c]));
                                total_la_ops += 1;
                            }
                        }
                        let (_, acc_rem) = acc_d.add(&q.mul(&hrow.1)).div_rem_euclid(&mod_d);
                        acc_d = acc_rem;
                        total_la_ops += 1;
                    }
                }
                if let Some(sc_i64) = scale.to_i64_checked() {
                    if sc_i64 > 0 && sc_i64 <= 64 {
                        let cur_d = cur_fp.to_f64() * inv_scale;
                        let base_d = acc_d.to_f64() * inv_scale;
                        for j in 0..sc_i64 {
                            let cand = ((base_d + (j as f64) * r_exact) / (sc_i64 as f64) - cur_d)
                                .rem_euclid(r_exact);
                            let (lf, ld, _, jops) = exp.jump_near(cand, Some(&target));
                            ideal_ops += jops as u64;
                            if lf == target {
                                recovered_target_dist = ld.rem_euclid(r_exact);
                                target_verified = true;
                                break;
                            }
                        }
                    }
                }
                if target_verified {
                    break;
                }
            }
            if step + 1 < walk_len {
                let d96 = dd_fp96_from_b(cur_f.b, sqrt_d96);
                let (nxt, _dd, _) = rho_step(&cur_f, delta, s, sqrt_d);
                cur_f = nxt;
                cur_fp = cur_fp.add(&BigInt::from_i128(d96));
                ideal_ops += 1;
            }
        }
        if target_verified {
            break;
        }
    }

    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    InfraIcResult {
        d_radicand,
        delta,
        fb_bound,
        fb_size: k,
        relations_collected: relations.len(),
        ideal_ops,
        la_ops: total_la_ops,
        wall_ms,
        recovered_regulator: r_exact,
        recovered_target_dist,
        regulator_verified,
        target_verified,
    }
}

#[derive(Clone, Debug)]
pub struct InfraBsgsResult {
    pub d_radicand: u64,
    pub delta: i64,
    pub baby_steps: u64,
    pub giant_steps: u64,
    pub ideal_ops: u64,
    pub wall_ms: f64,
    pub recovered_target_dist: f64,
    pub target_verified: bool,
}

/// Matched unknown-order Shanks Infrastructure BSGS (iterative doubling, zero oracle R_D!).
pub fn solve_infra_bsgs(
    d_radicand: u64,
    target: Form,
    max_steps: usize,
    max_reduce_steps: usize,
) -> InfraBsgsResult {
    let t0 = Instant::now();
    let delta = (d_radicand * 4) as i64;
    let s = isqrt_u64(delta as u64) as i64;
    let sqrt_d = (delta as f64).sqrt();
    let ln_delta = (delta as f64).ln();
    let f0 = principal_form(delta);

    let mut baby_table: HashMap<(i64, i64), f64> = HashMap::new();
    let mut baby_list: Vec<(Form, f64)> = Vec::new();
    let mut cur_baby = f0;
    let mut cur_baby_d = 0.0f64;
    baby_table.insert((f0.a, f0.b), 0.0);
    baby_list.push((f0, 0.0));

    let mut baby_steps = 0u64;
    let mut giant_steps = 0u64;
    let mut ideal_ops = 0u64;

    // Immediate trivial check
    if target == f0 {
        return InfraBsgsResult {
            d_radicand,
            delta,
            baby_steps: 0,
            giant_steps: 0,
            ideal_ops: 0,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            recovered_target_dist: 0.0,
            target_verified: true,
        };
    }

    let margin = ln_delta + 6.0;
    let mut span = 2.0 * margin + 32.0;
    let mut recovered_dist = 0.0f64;
    let mut found = false;

    for _stage in 0..24 {
        // Extend baby steps to distance `span`
        while cur_baby_d < span && (baby_steps as usize) < max_steps {
            let (nxt, dd, _) = rho_step(&cur_baby, delta, s, sqrt_d);
            cur_baby = nxt;
            cur_baby_d += dd;
            baby_steps += 1;
            ideal_ops += 1;
            if cur_baby == target {
                recovered_dist = cur_baby_d;
                found = true;
                break;
            }
            if cur_baby == f0 && baby_steps > 1 {
                // Wrapped entire cycle; target must already be in baby_table
                if let Some(&d_hit) = baby_table.get(&(target.a, target.b)) {
                    recovered_dist = d_hit;
                    found = true;
                }
                break;
            }
            baby_table.entry((cur_baby.a, cur_baby.b)).or_insert(cur_baby_d);
            baby_list.push((cur_baby, cur_baby_d));
        }
        if found {
            break;
        }

        // Choose giant-step form at distance ~ (span - margin), so stride in (0, span]
        let stride_target = (cur_baby_d - margin).max(1.0);
        let mut stride_idx = baby_list.len() - 1;
        while stride_idx > 1 && baby_list[stride_idx].1 > stride_target {
            stride_idx -= 1;
        }
        let (g_step, d_step) = baby_list[stride_idx];
        let g_step_inv = inverse_form(&g_step, delta, s);

        // Take up to `stage_giants` giant steps backward from `target`
        // Balance baby steps (1 op) against giant steps (~6 ops): ~1/4 as many giant steps
        let stage_giants = (baby_list.len() / 4 + 4).max(8);
        let mut g_cur = target;
        let mut g_shift = 0.0f64;
        for _ in 0..stage_giants {
            if let Some(&d_hit) = baby_table.get(&(g_cur.a, g_cur.b)) {
                recovered_dist = d_hit + g_shift;
                found = true;
                break;
            }
            let (nxt, dd, rsteps, _) =
                compose_reduce(&g_cur, &g_step_inv, delta, s, sqrt_d, max_reduce_steps);
            g_cur = nxt;
            g_shift += d_step - dd;
            giant_steps += 1;
            ideal_ops += 1 + (rsteps as u64);
            if (giant_steps as usize) >= max_steps {
                break;
            }
        }
        if found {
            break;
        }
        span *= 2.0;
    }

    // Verify by giant-step landing on target
    let exp = InfraExp::new(delta, recovered_dist.max(100.0) * 2.0, max_reduce_steps);
    let (lf, ld, _, _) = exp.jump_near(recovered_dist, Some(&target));
    let target_verified = found && lf == target;
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    InfraBsgsResult {
        d_radicand,
        delta,
        baby_steps,
        giant_steps,
        ideal_ops,
        wall_ms,
        recovered_target_dist: if target_verified { ld } else { recovered_dist },
        target_verified,
    }
}
