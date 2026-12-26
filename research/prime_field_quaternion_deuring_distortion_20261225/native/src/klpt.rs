//! Exact KLPT-style Cornacchia quaternary norm solver vs ordinary rank-2 binary norm wall.

use crate::field::{is_prime_u64, isqrt_u128, isqrt_u64, legendre, mul_mod, pow_mod, SplitMix64};

/// Exact Cornacchia's algorithm solving a^2 + b^2 = q for prime q == 1 mod 4 (or q == 2).
pub fn cornacchia_prime(q: u64) -> Option<(u64, u64)> {
    if q == 2 {
        return Some((1, 1));
    }
    if q % 4 != 1 || !is_prime_u64(q) {
        return None;
    }
    // Find x0 with x0^2 == -1 (mod q)
    let mut z = 2u64;
    while legendre(z, q) != -1 {
        z += 1;
    }
    let mut x0 = pow_mod(z, (q - 1) >> 2, q);
    if mul_mod(x0, x0, q) != q - 1 {
        return None;
    }
    if x0 < q - x0 {
        x0 = q - x0;
    }
    let limit = isqrt_u64(q);
    let mut r0 = q;
    let mut r1 = x0;
    while r1 > limit {
        let r2 = r0 % r1;
        r0 = r1;
        r1 = r2;
    }
    let rem = q - r1 * r1;
    let b = isqrt_u64(rem);
    if b * b == rem {
        let (hi, lo) = if r1 >= b { (r1, b) } else { (b, r1) };
        Some((hi, lo))
    } else {
        None
    }
}

/// Solve a^2 + b^2 = r via KLPT-style small-factor stripping + Cornacchia on the prime cofactor.
/// Strips powers of 2, small 1 mod 4 primes (5..97), and small 3 mod 4 prime squares (3^2, 7^2, ...),
/// then runs Cornacchia on the remaining prime cofactor q == 1 mod 4 (or q == 1).
pub fn cornacchia_pow2_times_prime(r: u64) -> Option<(u64, u64)> {
    if r == 0 {
        return Some((0, 0));
    }
    let mut rem = r;
    let mut a: i128 = 1;
    let mut b: i128 = 0;

    // Strip factors of 2 via (1 + i)
    while rem & 1 == 0 {
        rem >>= 1;
        let na = a - b;
        let nb = a + b;
        a = na.abs();
        b = nb.abs();
    }

    // Strip small 1 mod 4 primes using Brahmagupta-Fibonacci multiplication in Z[i]
    const SMALL_1MOD4: [(u64, i128, i128); 14] = [
        (5, 2, 1),
        (13, 3, 2),
        (17, 4, 1),
        (29, 5, 2),
        (37, 6, 1),
        (41, 5, 4),
        (53, 7, 2),
        (61, 6, 5),
        (73, 8, 3),
        (89, 8, 5),
        (97, 9, 4),
        (101, 10, 1),
        (109, 10, 3),
        (113, 8, 7),
    ];
    for &(q, u, v) in &SMALL_1MOD4 {
        while rem.is_multiple_of(q) {
            rem /= q;
            let na = a * u - b * v;
            let nb = a * v + b * u;
            a = na.abs();
            b = nb.abs();
        }
    }

    // Strip small 3 mod 4 prime squares (if odd power, cannot be sum of 2 squares!)
    const SMALL_3MOD4: [u64; 12] = [3, 7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79];
    for &q in &SMALL_3MOD4 {
        let mut e = 0u32;
        while rem.is_multiple_of(q) {
            rem /= q;
            e += 1;
        }
        if e & 1 == 1 {
            return None;
        }
        for _ in 0..(e / 2) {
            a *= q as i128;
            b *= q as i128;
        }
    }

    if rem > 1 {
        let (u, v) = cornacchia_prime(rem)?;
        let ui = u as i128;
        let vi = v as i128;
        let na = a * ui - b * vi;
        let nb = a * vi + b * ui;
        a = na.abs();
        b = nb.abs();
    }

    if (a * a + b * b) as u64 == r {
        Some((a as u64, b as u64))
    } else {
        None
    }
}

#[derive(Clone, Copy, Debug)]
pub struct QuatNormSol {
    pub a: u64,
    pub b: u64,
    pub c: u64,
    pub d: u64,
    pub trials: usize,
}

/// KLPT-style randomized quaternary norm solver for a^2 + b^2 + p*(c^2 + d^2) = target_m
/// on B_{p, infinity} (p == 3 mod 4, 4 | target_m, target_m > 128 * p).
pub fn solve_klpt_quat_norm(
    p: u64,
    target_m: u64,
    rng: &mut SplitMix64,
    max_trials: usize,
) -> Option<QuatNormSol> {
    let max_cd_sq = target_m / p;
    if max_cd_sq < 2 {
        return None;
    }
    let r_bound = isqrt_u64(max_cd_sq).max(1);
    let mut trials = 0usize;
    while trials < max_trials {
        let mut c = 1 + rng.gen_range(r_bound);
        let mut d = rng.gen_range(r_bound + 1);
        // Ensure c^2 + d^2 < max_cd_sq and opposite parity so r = M - p(c^2+d^2) == 1 mod 4
        if (c + d) & 1 == 0 {
            if d > 0 {
                d -= 1;
            } else {
                d += 1;
            }
        }
        if c == 0 {
            c = 1;
            if (c + d) & 1 == 0 {
                d = if d > 0 { d - 1 } else { d + 1 };
            }
        }
        let cd_sq = c * c + d * d;
        if cd_sq >= max_cd_sq {
            continue;
        }
        let p_cd = (p as u128) * (cd_sq as u128);
        if p_cd >= target_m as u128 {
            continue;
        }
        trials += 1;
        let rem = (target_m as u128 - p_cd) as u64;
        if let Some((a, b)) = cornacchia_pow2_times_prime(rem) {
            let lhs = (a as u128) * (a as u128)
                + (b as u128) * (b as u128)
                + (p as u128) * ((c as u128) * (c as u128) + (d as u128) * (d as u128));
            if lhs == target_m as u128 {
                return Some(QuatNormSol { a, b, c, d, trials });
            }
        }
    }
    None
}

/// Exhaustively check if 4 * target_m = u^2 + abs_d_e * v^2 has any non-scalar solution (v >= 1).
pub fn solve_ord_rank2_norm(abs_d_e: u128, target_m: u128) -> Option<(u128, u128)> {
    let four_m = 4 * target_m;
    if abs_d_e > four_m {
        return None;
    }
    let max_v = isqrt_u128(four_m / abs_d_e);
    for v in 1..=max_v {
        let rem = four_m - abs_d_e * v * v;
        let u = isqrt_u128(rem);
        if u * u == rem {
            return Some((u, v));
        }
    }
    None
}
