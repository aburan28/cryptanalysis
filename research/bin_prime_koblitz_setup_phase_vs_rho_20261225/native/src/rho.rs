//! Matched W = 16 Teske mixed adding+doubling Pollard rho with Brent cycle detection (O(1) RAM):
//! 1) 2n-Frobenius-quotiented Pollard rho on binary Koblitz E_a(F_{2^n}),
//! 2) Negation-only (order 2) Pollard rho on prime-field E(F_p) (n = 1).
//!
//! Uses an adaptive doubling ladder (depth = (log2 r)/2 clamped to [4, 10]) built once outside
//! restarts, combining independent random ladder terms for each of the 13 adding buckets
//! (buckets 3..16) plus 3 doubling buckets (buckets 0..3) and stateless 2-cycle escape.

use crate::fp_curve::{mod_inv, FpCurve, FpPoint};
use crate::koblitz::{KPoint, KoblitzCurve};
use crate::linalg::{m_add, m_mul, m_sub, SplitMix64};

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u64,
    pub ram_bytes: usize,
}

#[inline]
fn bucket16_u32(x: u32, y: u32, salt: u64) -> usize {
    let h = (x as u64)
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ (y as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)
        ^ salt;
    (((h >> 29) ^ (h >> 11) ^ h) & 15) as usize
}

#[inline]
fn bucket16_u64(x: u64, y: u64, salt: u64) -> usize {
    let h = x.wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ y.wrapping_mul(0xBF58_476D_1CE4_E5B9)
        ^ salt;
    (((h >> 29) ^ (h >> 11) ^ h) & 15) as usize
}

/// 2n-Frobenius-quotiented W = 16 Pollard rho on Koblitz E_a(F_{2^n}) with O(1) RAM.
pub fn solve_koblitz_rho_2n(curve: &KoblitzCurve, q: KPoint, seed: u64) -> RhoResult {
    let r = curve.r;
    let lam_pows = curve.lambda_powers();
    let mut ops = 0u64;
    let mut restarts = 0u64;
    let ladder_len = ((64 - r.leading_zeros()) / 2).clamp(4, 10) as usize;
    let ram_bytes = 16 * (core::mem::size_of::<KPoint>() + 16)
        + 2 * (core::mem::size_of::<KPoint>() + 16)
        + lam_pows.len() * 8;

    // Build shared doubling ladder once (2*(ladder_len - 1) group ops)
    let mut g_lad = Vec::with_capacity(ladder_len);
    let mut q_lad = Vec::with_capacity(ladder_len);
    g_lad.push(curve.g);
    q_lad.push(q);
    for _ in 1..ladder_len {
        g_lad.push(curve.add(*g_lad.last().unwrap(), *g_lad.last().unwrap(), &mut ops));
        q_lad.push(curve.add(*q_lad.last().unwrap(), *q_lad.last().unwrap(), &mut ops));
    }

    for attempt in 0..64u64 {
        let mut rng = SplitMix64::new(seed ^ attempt.wrapping_mul(0x517C_C1B7_2722_0A95));
        let salt = rng.next();

        let mut step_pts = [KPoint::Inf; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];

        for w in 3..16 {
            let i1 = (rng.next() as usize) % ladder_len;
            let j1 = (rng.next() as usize) % ladder_len;
            let fg = (rng.next() as u32) % curve.field.deg;
            let fq = (rng.next() as u32) % curve.field.deg;
            let mut pg = g_lad[i1];
            for _ in 0..fg {
                pg = curve.frob(pg);
            }
            let mut pq = q_lad[j1];
            for _ in 0..fq {
                pq = curve.frob(pq);
            }
            step_pts[w] = curve.add(pg, pq, &mut ops);
            step_a[w] = m_mul((1u64 << i1) % r, lam_pows[fg as usize], r);
            step_b[w] = m_mul((1u64 << j1) % r, lam_pows[fq as usize], r);
        }

        let (mut hare_p, s0, j0) = curve.canon_orbit(step_pts[3]);
        let scale0 = signed_lam(s0, lam_pows[j0 as usize], r);
        let mut hare_a = m_mul(step_a[3], scale0, r);
        let mut hare_b = m_mul(step_b[3], scale0, r);

        let mut tort_p = hare_p;
        let mut tort_a = hare_a;
        let mut tort_b = hare_b;

        let mut power = 1u64;
        let mut lam_len = 0u64;
        let max_steps = 25 * (((r / (2 * curve.field.deg as u64)) as f64).sqrt() as u64 + 32);

        let mut collided = false;
        for _ in 0..max_steps {
            if lam_len == power {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam_len = 0;
            }
            if hare_p == KPoint::Inf {
                if hare_b != 0 {
                    let k_rec = m_mul(m_sub(0, hare_a, r), mod_inv(hare_b, r), r);
                    let mut v_ops = 0u64;
                    if curve.mul(k_rec, curve.g, &mut v_ops) == q {
                        return RhoResult {
                            recovered_k: k_rec,
                            verified: true,
                            group_ops: ops,
                            restarts,
                            ram_bytes,
                        };
                    }
                }
                break;
            }
            let w = match hare_p {
                KPoint::Inf => 3,
                KPoint::Aff { x, y } => bucket16_u32(x, y, salt),
            };
            let (raw_next, na, nb) = if w < 3 {
                (
                    curve.add(hare_p, hare_p, &mut ops),
                    m_add(hare_a, hare_a, r),
                    m_add(hare_b, hare_b, r),
                )
            } else {
                let cand = curve.add(hare_p, step_pts[w], &mut ops);
                let (cand_c, cs, _) = curve.canon_orbit(cand);
                let is_two_cycle = cs < 0
                    && match cand_c {
                        KPoint::Inf => false,
                        KPoint::Aff { x, y } => bucket16_u32(x, y, salt) == w,
                    };
                if is_two_cycle {
                    (
                        curve.add(hare_p, hare_p, &mut ops),
                        m_add(hare_a, hare_a, r),
                        m_add(hare_b, hare_b, r),
                    )
                } else {
                    (
                        cand,
                        m_add(hare_a, step_a[w], r),
                        m_add(hare_b, step_b[w], r),
                    )
                }
            };
            let (next_p, ns, nj) = curve.canon_orbit(raw_next);
            let sc = signed_lam(ns, lam_pows[nj as usize], r);
            hare_a = m_mul(na, sc, r);
            hare_b = m_mul(nb, sc, r);
            hare_p = next_p;
            lam_len += 1;

            if hare_p == tort_p {
                collided = true;
                break;
            }
        }

        if collided && hare_b != tort_b {
            let num = m_sub(hare_a, tort_a, r);
            let den = m_sub(tort_b, hare_b, r);
            let k_rec = m_mul(num, mod_inv(den, r), r);
            let mut v_ops = 0u64;
            let verified = curve.mul(k_rec, curve.g, &mut v_ops) == q;
            if verified {
                return RhoResult {
                    recovered_k: k_rec,
                    verified: true,
                    group_ops: ops,
                    restarts,
                    ram_bytes,
                };
            }
        }
        restarts += 1;
    }

    RhoResult {
        recovered_k: 0,
        verified: false,
        group_ops: ops,
        restarts,
        ram_bytes,
    }
}

/// Negation-only (order 2, n = 1) W = 16 Pollard rho on prime-field E(F_p) with O(1) RAM.
pub fn solve_fp_rho_neg(curve: &FpCurve, q: FpPoint, seed: u64) -> RhoResult {
    let r = curve.r;
    let mut ops = 0u64;
    let mut restarts = 0u64;
    let ladder_len = ((64 - r.leading_zeros()) / 2).clamp(4, 10) as usize;
    let ram_bytes = 16 * (core::mem::size_of::<FpPoint>() + 16)
        + 2 * (core::mem::size_of::<FpPoint>() + 16);

    // Build shared doubling ladder once (2*(ladder_len - 1) group ops)
    let mut g_lad = Vec::with_capacity(ladder_len);
    let mut q_lad = Vec::with_capacity(ladder_len);
    g_lad.push(curve.g);
    q_lad.push(q);
    for _ in 1..ladder_len {
        g_lad.push(curve.add(*g_lad.last().unwrap(), *g_lad.last().unwrap(), &mut ops));
        q_lad.push(curve.add(*q_lad.last().unwrap(), *q_lad.last().unwrap(), &mut ops));
    }

    for attempt in 0..64u64 {
        let mut rng = SplitMix64::new(seed ^ attempt.wrapping_mul(0x517C_C1B7_2722_0A95));
        let salt = rng.next();

        let mut step_pts = [FpPoint::Inf; 16];
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];

        for w in 3..16 {
            let i1 = (rng.next() as usize) % ladder_len;
            let mut i2 = (rng.next() as usize) % ladder_len;
            if i2 == i1 {
                i2 = (i1 + 1) % ladder_len;
            }
            let j1 = (rng.next() as usize) % ladder_len;
            let mut j2 = (rng.next() as usize) % ladder_len;
            if j2 == j1 {
                j2 = (j1 + 1) % ladder_len;
            }
            let p_g = curve.add(g_lad[i1], g_lad[i2], &mut ops);
            let p_q = curve.add(q_lad[j1], q_lad[j2], &mut ops);
            step_pts[w] = curve.add(p_g, p_q, &mut ops);
            step_a[w] = m_add((1u64 << i1) % r, (1u64 << i2) % r, r);
            step_b[w] = m_add((1u64 << j1) % r, (1u64 << j2) % r, r);
        }

        let (mut hare_p, s0) = curve.canon_neg(step_pts[3]);
        let mut hare_a = if s0 > 0 { step_a[3] } else { m_sub(0, step_a[3], r) };
        let mut hare_b = if s0 > 0 { step_b[3] } else { m_sub(0, step_b[3], r) };

        let mut tort_p = hare_p;
        let mut tort_a = hare_a;
        let mut tort_b = hare_b;

        let mut power = 1u64;
        let mut lam_len = 0u64;
        let max_steps = 25 * (((r / 2) as f64).sqrt() as u64 + 64);

        let mut collided = false;
        for _ in 0..max_steps {
            if lam_len == power {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam_len = 0;
            }
            if hare_p == FpPoint::Inf {
                if hare_b != 0 {
                    let k_rec = m_mul(m_sub(0, hare_a, r), mod_inv(hare_b, r), r);
                    let mut v_ops = 0u64;
                    if curve.mul(k_rec, curve.g, &mut v_ops) == q {
                        return RhoResult {
                            recovered_k: k_rec,
                            verified: true,
                            group_ops: ops,
                            restarts,
                            ram_bytes,
                        };
                    }
                }
                break;
            }
            let w = match hare_p {
                FpPoint::Inf => 3,
                FpPoint::Aff { x, y } => bucket16_u64(x, y, salt),
            };
            let (raw_next, na, nb) = if w < 3 {
                (
                    curve.add(hare_p, hare_p, &mut ops),
                    m_add(hare_a, hare_a, r),
                    m_add(hare_b, hare_b, r),
                )
            } else {
                let cand = curve.add(hare_p, step_pts[w], &mut ops);
                let (cand_c, cs) = curve.canon_neg(cand);
                let is_two_cycle = cs < 0
                    && match cand_c {
                        FpPoint::Inf => false,
                        FpPoint::Aff { x, y } => bucket16_u64(x, y, salt) == w,
                    };
                if is_two_cycle {
                    (
                        curve.add(hare_p, hare_p, &mut ops),
                        m_add(hare_a, hare_a, r),
                        m_add(hare_b, hare_b, r),
                    )
                } else {
                    (
                        cand,
                        m_add(hare_a, step_a[w], r),
                        m_add(hare_b, step_b[w], r),
                    )
                }
            };
            let (next_p, ns) = curve.canon_neg(raw_next);
            hare_a = if ns > 0 { na } else { m_sub(0, na, r) };
            hare_b = if ns > 0 { nb } else { m_sub(0, nb, r) };
            hare_p = next_p;
            lam_len += 1;

            if hare_p == tort_p {
                collided = true;
                break;
            }
        }

        if collided && hare_b != tort_b {
            let num = m_sub(hare_a, tort_a, r);
            let den = m_sub(tort_b, hare_b, r);
            let k_rec = m_mul(num, mod_inv(den, r), r);
            let mut v_ops = 0u64;
            let verified = curve.mul(k_rec, curve.g, &mut v_ops) == q;
            if verified {
                return RhoResult {
                    recovered_k: k_rec,
                    verified: true,
                    group_ops: ops,
                    restarts,
                    ram_bytes,
                };
            }
        }
        restarts += 1;
    }

    RhoResult {
        recovered_k: 0,
        verified: false,
        group_ops: ops,
        restarts,
        ram_bytes,
    }
}

#[inline]
pub fn signed_lam(s: i8, lam_pow: u64, r: u64) -> u64 {
    if s >= 0 {
        lam_pow % r
    } else {
        m_sub(0, lam_pow % r, r)
    }
}
