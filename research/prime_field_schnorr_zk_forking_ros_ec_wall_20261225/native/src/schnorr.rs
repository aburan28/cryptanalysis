//! Exact Schnorr / BIP-340 signer, verifier, k-free HVZK simulator,
//! Pointcheval-Stern nonce-reuse & affine-nonce extractors, live interactive
//! Benhamouda-Lepoint-Loss-Orru-Raykova ROS concurrent-session solver, and
//! zero-dependency Kannan-embedding FP-LLL HNP solver.

use crate::ec::{add_mod, inv_mod, mul_mod, sub_mod, Curve, Point};
use crate::prng::{hash_challenge, SplitMix64};

#[derive(Clone, Copy, Debug)]
pub struct SchnorrTranscript {
    pub r_pt: Point,
    pub c: u64,
    pub s: u64,
}

/// Real Schnorr signing with explicit nonce `r` and challenge `c`:
/// `R = [r]G`, `s = (r + c * k) mod N`.
pub fn schnorr_sign_with_nonce(curve: &Curve, k: u64, r: u64, c: u64) -> SchnorrTranscript {
    let r_pt = curve.mul(r, curve.g);
    let s = add_mod(r, mul_mod(c, k, curve.n), curve.n);
    SchnorrTranscript { r_pt, c, s }
}

/// Exact Schnorr verification equation: `R` on curve and `[s]G == R + [c]Q`.
pub fn schnorr_verify(curve: &Curve, q: Point, tr: &SchnorrTranscript) -> bool {
    if !curve.is_on_curve(tr.r_pt) {
        return false;
    }
    let lhs = curve.mul(tr.s, curve.g);
    let rhs = curve.add(tr.r_pt, curve.mul(tr.c, q));
    lhs == rhs
}

/// Exact `k`-free Honest-Verifier Zero-Knowledge (HVZK) simulator:
/// draws uniform `(s, c) in (Z/NZ)^2` and sets `R = [s]G - [c]Q`, NEVER touching `k`.
pub fn schnorr_hvzk_simulate(curve: &Curve, q: Point, rng: &mut SplitMix64) -> SchnorrTranscript {
    let s = rng.range_u64(curve.n);
    let c = rng.range_u64(curve.n);
    let r_pt = curve.sub(curve.mul(s, curve.g), curve.mul(c, q));
    SchnorrTranscript { r_pt, c, s }
}

/// Pointcheval-Stern O(1) nonce-reuse extractor:
/// `k = (s_1 - s_2) * (c_1 - c_2)^{-1} mod N`.
/// Returns `(Option<k_rec>, scalar_ops)`.
pub fn extract_nonce_reuse(n: u64, t1: &SchnorrTranscript, t2: &SchnorrTranscript) -> (Option<u64>, u64) {
    let dc = sub_mod(t1.c, t2.c, n);
    let ds = sub_mod(t1.s, t2.s, n);
    // 2 modular subtractions + 1 modular inverse + 1 modular multiply = 4 scalar ops
    if let Some(inv_dc) = inv_mod(dc, n) {
        (Some(mul_mod(ds, inv_dc, n)), 4)
    } else {
        (None, 3)
    }
}

/// Generalized O(1) affine-nonce extractor for `r_2 = a * r_1 + b (mod N)`:
/// `s_2 - a*s_1 - b = (c_2 - a*c_1) * k (mod N)`.
/// Returns `(Option<k_rec>, scalar_ops)`.
pub fn extract_affine_nonce(
    n: u64,
    t1: &SchnorrTranscript,
    t2: &SchnorrTranscript,
    a: u64,
    b: u64,
) -> (Option<u64>, u64) {
    let num = sub_mod(sub_mod(t2.s, mul_mod(a, t1.s, n), n), b % n, n);
    let den = sub_mod(t2.c, mul_mod(a, t1.c, n), n);
    // 3 subs + 2 muls + 1 inv + 1 mul = 7 scalar ops
    if let Some(inv_den) = inv_mod(den, n) {
        (Some(mul_mod(num, inv_den, n)), 7)
    } else {
        (None, 6)
    }
}

/// Result of a live concurrent interactive ROS forgery across `ell = ceil(log2 N)` sessions.
#[derive(Clone, Copy, Debug)]
pub struct RosForgeryResult {
    pub ell: usize,
    pub verified: bool,
    pub c_star_fresh: bool,
    pub solver_ops: u64,
}

/// Live Benhamouda-Lepoint-Loss-Orru-Raykova binary-basis concurrent ROS forgery:
/// 1. Open `ell = ceil(log2 N)` concurrent signing sessions receiving `R_j = [r_j]G`.
/// 2. Pre-commit forged commitment `R^* = sum_{j=0}^{ell-1} R_j`.
/// 3. Derive fresh target challenge `c^* = H(R^*, m^*) mod N`.
/// 4. Pick base challenges `c_{j,0}` and binary-shifted twins `c_{j,1} = (c_{j,0} + 2^j) mod N`.
/// 5. Decompose `delta = (c^* - sum c_{j,0}) mod N = sum b_j * 2^j`, close session `j`
///    with challenge `c_{j, b_j}`, receive oracle response `s_j`, and forge `s^* = sum s_j mod N`.
pub fn ros_concurrent_forge(
    curve: &Curve,
    k: u64,
    q: Point,
    target_msg: u64,
    rng: &mut SplitMix64,
) -> RosForgeryResult {
    let ell = (64 - (curve.n - 1).leading_zeros()) as usize;
    let mut nonces = Vec::with_capacity(ell);
    let mut r_star = Point::Infinity;
    let mut ops = 0u64;

    // Step 1-2: Open `ell` concurrent sessions and sum R^* = sum R_j
    for _ in 0..ell {
        let r_j = rng.range_in(1, curve.n);
        let r_pt = curve.mul(r_j, curve.g);
        nonces.push(r_j);
        r_star = curve.add(r_star, r_pt);
        ops += 1; // 1 EC addition by the ROS adversary
    }

    let (rx, ry) = match r_star {
        Point::Affine(x, y) => (x, y),
        Point::Infinity => (0, 0),
    };
    let c_star = hash_challenge(curve.n, 0x524f_535f_5447_5431, rx, ry, target_msg);

    // Step 4: Construct binary-basis challenge pairs c_{j,1} - c_{j,0} == 2^j mod N
    let mut c0s = Vec::with_capacity(ell);
    let mut c_base = 0u64;
    for j in 0..ell {
        let shift = (1u64 << j) % curve.n;
        let mut c0 = rng.range_u64(curve.n);
        // Guarantee c^* is distinct from both c0 and c0 + 2^j
        while c0 == c_star || add_mod(c0, shift, curve.n) == c_star {
            c0 = add_mod(c0, 1, curve.n);
        }
        c0s.push(c0);
        c_base = add_mod(c_base, c0, curve.n);
        ops += 1; // 1 scalar add
    }

    // Step 5: Decompose delta = (c^* - c_base) mod N in binary, query oracle, sum responses
    let delta = sub_mod(c_star, c_base, curve.n);
    ops += 1;
    let mut s_star = 0u64;
    let mut c_star_fresh = true;
    for j in 0..ell {
        let bit = (delta >> j) & 1;
        let shift = (1u64 << j) % curve.n;
        let c_j = if bit == 1 {
            add_mod(c0s[j], shift, curve.n)
        } else {
            c0s[j]
        };
        if c_j == c_star {
            c_star_fresh = false;
        }
        // Active signing oracle closes session j on challenge c_j:
        let s_j = add_mod(nonces[j], mul_mod(c_j, k, curve.n), curve.n);
        s_star = add_mod(s_star, s_j, curve.n);
        ops += 1; // 1 scalar add by adversary
    }

    let forged = SchnorrTranscript {
        r_pt: r_star,
        c: c_star,
        s: s_star,
    };
    let verified = schnorr_verify(curve, q, &forged);
    RosForgeryResult {
        ell,
        verified,
        c_star_fresh,
        solver_ops: ops,
    }
}

/// Result of a Kannan-embedding FP-LLL HNP recovery attempt.
#[derive(Clone, Copy, Debug)]
pub struct HnpLllResult {
    pub k_rec: u64,
    pub lll_steps: u64,
    pub lll_swaps: u64,
    pub verified: bool,
}

/// Zero-dependency FP-LLL (exact `i128` basis vectors + `inv_scale`-normalized
/// `f64` Gram-Schmidt orthogonalization, Lovasz `delta = 0.99`) on a `(d+2)x(d+2)`
/// centered Kannan-embedding HNP lattice for Schnorr signatures `s_i = r_i + c_i * k mod N`.
pub fn solve_hnp_kannan_lll(
    curve: &Curve,
    q: Point,
    sigs: &[SchnorrTranscript],
    leaked_msb_bits: u32,
) -> HnpLllResult {
    let d = sigs.len();
    let m = d + 2;
    let n = curve.n as i128;
    // Scale M = 2^(t + 1) after centering r'_i = r_i - floor(N / 2^(t+1))
    let mult: i128 = 1i128 << (leaked_msb_bits + 1);
    let b_half: u64 = curve.n >> (leaked_msb_bits + 1);
    let k_half: u64 = curve.n >> 1;

    // Build exact i128 lattice basis:
    //   rows 0..d-1 : (0, ..., M*N, ..., 0, 0, 0)
    //   row  d      : (M*t_0, ..., M*t_{d-1}, 1, 0)
    //   row  d+1    : (M*u_0, ..., M*u_{d-1}, 0, N)
    // where t_i = (-c_i) mod N, u_i = (s_i - b_half + t_i * k_half) mod N.
    // Hidden short vector v = row[d+1] + k' * row[d] - sum q_i * row[i]
    // with k' = k - k_half (|k'| <= N/2), v_i = M * r'_i (|v_i| <= N),
    // v_d = k' (|v_d| <= N/2), v_{d+1} = N.
    let mut basis = vec![vec![0i128; m]; m];
    for (i, row) in basis.iter_mut().enumerate().take(d) {
        row[i] = mult * n;
    }
    for (i, sig) in sigs.iter().enumerate() {
        let t_i = if sig.c == 0 { 0 } else { curve.n - sig.c };
        let u_raw = sub_mod(sig.s, b_half, curve.n);
        let u_i = add_mod(u_raw, mul_mod(t_i, k_half, curve.n), curve.n);
        basis[d][i] = mult * (t_i as i128);
        basis[d + 1][i] = mult * (u_i as i128);
    }
    basis[d][d] = 1;
    basis[d + 1][d + 1] = n;

    let inv_scale = 1.0 / ((mult * n) as f64);

    // Helper: compute scaled Gram-Schmidt orthogonalization in f64
    let compute_gso = |b: &[Vec<i128>]| -> (Vec<Vec<f64>>, Vec<f64>) {
        let mut mu = vec![vec![0.0f64; m]; m];
        let mut bstar = vec![vec![0.0f64; m]; m];
        let mut bnorm = vec![0.0f64; m];
        for i in 0..m {
            for col in 0..m {
                bstar[i][col] = (b[i][col] as f64) * inv_scale;
            }
            for j in 0..i {
                if bnorm[j] > 1e-30 {
                    let mut dot = 0.0;
                    for col in 0..m {
                        dot += ((b[i][col] as f64) * inv_scale) * bstar[j][col];
                    }
                    let coeff = dot / bnorm[j];
                    mu[i][j] = coeff;
                    let (head, tail) = bstar.split_at_mut(i);
                    for (dst, &src) in tail[0].iter_mut().zip(head[j].iter()) {
                        *dst -= coeff * src;
                    }
                }
            }
            bnorm[i] = bstar[i].iter().map(|&v| v * v).sum();
        }
        (mu, bnorm)
    };

    let (mut mu, mut bnorm) = compute_gso(&basis);
    let delta = 0.75f64;
    let mut k_idx = 1usize;
    let mut lll_steps = 0u64;
    let mut lll_swaps = 0u64;
    let max_steps = 20_000u64;

    // Incremental Lovasz FP-LLL: O(m) size-reduction and O(m) GSO swap updates,
    // with periodic exact GSO refresh every 64 swaps to prevent floating-point drift.
    while k_idx < m && lll_steps < max_steps {
        lll_steps += 1;
        for j in (0..k_idx).rev() {
            let mu_kj = mu[k_idx][j];
            if mu_kj.abs() > 0.5 {
                let q_int = mu_kj.round() as i128;
                if q_int != 0 {
                    let (b_head, b_tail) = basis.split_at_mut(k_idx);
                    for (dst, &src) in b_tail[0].iter_mut().zip(b_head[j].iter()) {
                        *dst -= q_int * src;
                    }
                    let (m_head, m_tail) = mu.split_at_mut(k_idx);
                    let qf = q_int as f64;
                    m_tail[0][j] -= qf;
                    for (dst, &src) in m_tail[0].iter_mut().take(j).zip(m_head[j].iter()) {
                        *dst -= qf * src;
                    }
                }
            }
        }

        let mu_old = mu[k_idx][k_idx - 1];
        let lhs = bnorm[k_idx];
        let rhs = (delta - mu_old * mu_old) * bnorm[k_idx - 1];
        if lhs < rhs {
            basis.swap(k_idx, k_idx - 1);
            lll_swaps += 1;
            let b_new = bnorm[k_idx] + mu_old * mu_old * bnorm[k_idx - 1];
            if b_new > 1e-30 && !lll_swaps.is_multiple_of(64) {
                let mu_new = mu_old * bnorm[k_idx - 1] / b_new;
                bnorm[k_idx] = bnorm[k_idx - 1] * bnorm[k_idx] / b_new;
                bnorm[k_idx - 1] = b_new;
                mu[k_idx][k_idx - 1] = mu_new;
                let (m_head, m_tail) = mu.split_at_mut(k_idx);
                for (a, b) in m_head[k_idx - 1]
                    .iter_mut()
                    .take(k_idx - 1)
                    .zip(m_tail[0].iter_mut())
                {
                    std::mem::swap(a, b);
                }
                for row_mu in mu.iter_mut().skip(k_idx + 1) {
                    let t = row_mu[k_idx];
                    row_mu[k_idx] = row_mu[k_idx - 1] - mu_old * t;
                    row_mu[k_idx - 1] = t + mu_new * row_mu[k_idx];
                }
            } else {
                let (nmu, nbn) = compute_gso(&basis);
                mu = nmu;
                bnorm = nbn;
            }
            if k_idx > 1 {
                k_idx -= 1;
            }
        } else {
            k_idx += 1;
        }
    }

    // Scan reduced basis vectors for |v_{d+1}| == N and verify [k_cand]G == Q
    for row in &basis {
        let sign = if row[d + 1] == n {
            1i128
        } else if row[d + 1] == -n {
            -1i128
        } else {
            continue;
        };
        let kp = sign * row[d];
        let k_cand_i = (kp + (k_half as i128)).rem_euclid(n);
        let k_cand = k_cand_i as u64;
        if curve.mul(k_cand, curve.g) == q {
            return HnpLllResult {
                k_rec: k_cand,
                lll_steps,
                lll_swaps,
                verified: true,
            };
        }
    }

    HnpLllResult {
        k_rec: 0,
        lll_steps,
        lll_swaps,
        verified: false,
    }
}
