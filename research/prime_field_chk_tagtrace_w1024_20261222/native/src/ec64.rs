#![forbid(unsafe_code)]

//! 64-bit prime-field elliptic-curve and safe-prime `F_p^*` engines for Panels 2 & 3:
//! - Deterministic `20, 22, 24`-bit ordinary prime-order `E(F_p)` curve generation (`j != 0, 1728`)
//!   certified via Hasse-interval BSGS + prime-order uniqueness (`2n > p + 1 + 2*sqrt(p)`).
//! - Omniscient exact curve-point CHK skip-rate oracle scanning all `n - 1` points of `E(F_p)^*`
//!   across `b in {8, 10, 12, 14}` (`x`-only and `(x, y-sign)` prefixes).
//! - Cold batched Montgomery blind ECDLP solver (`W in {8, 32, 128, 512, 1024}`) across
//!   `plain_batched_affine`, `chk_msb_tag_trace`, `macro_r2_table_walk`, and `macro_r3_table_walk`
//!   with full deterministic Distinguished-Point (DP) replay verification.
//! - End-to-end `20, 22, 24`-bit safe-prime `F_p^*` blind DLP CHK positive control (`p = 2q + 1`)
//!   with sieved mixed multipliers `M_j = g^{alpha_j} h^{beta_j} mod p <= 128` and DP replay.

use crate::SplitMix64;
use std::collections::HashMap;
use std::time::Instant;

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

#[inline]
pub fn mod_inv(a: u64, p: u64) -> u64 {
    debug_assert!(a != 0 && a < p);
    mod_pow(a, p - 2, p)
}

/// Deterministic Miller-Rabin primality test (exact for all `u64 < 3.4e14`, covering all `< 2^48`).
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &small in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let d_raw = n - 1;
    let s = d_raw.trailing_zeros();
    let d = d_raw >> s;
    for &a in &[2u64, 3, 5, 7, 11, 13, 17] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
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

/// Tonelli-Shanks modular square root in `F_p` (`p` odd prime).
pub fn mod_sqrt(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if mod_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(mod_pow(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(a, q, p);
    let mut r = mod_pow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

/// Montgomery batch inversion in `F_p` (`3*(count - 1)` multiplications + `1` inversion).
#[inline]
pub fn batch_inv_64(vals: &[u64], pref: &mut [u64], out: &mut [u64], count: usize, p: u64) {
    if count == 0 {
        return;
    }
    pref[0] = vals[0];
    for i in 1..count {
        pref[i] = mod_mul(pref[i - 1], vals[i], p);
    }
    let mut acc = mod_inv(pref[count - 1], p);
    for i in (1..count).rev() {
        out[i] = mod_mul(acc, pref[i - 1], p);
        acc = mod_mul(acc, vals[i], p);
    }
    out[0] = acc;
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Point64 {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point64 {
    pub const INF: Point64 = Point64 {
        x: 0,
        y: 0,
        inf: true,
    };
}

#[derive(Clone, Copy, Debug)]
pub struct Curve64 {
    pub bits: usize,
    pub stream: &'static str,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub j_inv: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub g: Point64,
}

impl Curve64 {
    #[inline]
    pub fn is_on_curve(&self, pt: Point64) -> bool {
        if pt.inf {
            return true;
        }
        let p = self.p;
        let lhs = mod_mul(pt.y, pt.y, p);
        let x2 = mod_mul(pt.x, pt.x, p);
        let x3 = mod_mul(x2, pt.x, p);
        let ax = mod_mul(self.a, pt.x, p);
        let rhs = mod_add(mod_add(x3, ax, p), self.b, p);
        lhs == rhs
    }

    #[inline]
    pub fn neg(&self, pt: Point64) -> Point64 {
        if pt.inf {
            Point64::INF
        } else {
            Point64 {
                x: pt.x,
                y: mod_neg(pt.y, self.p),
                inf: false,
            }
        }
    }

    pub fn double(&self, pt: Point64) -> Point64 {
        if pt.inf || pt.y == 0 {
            return Point64::INF;
        }
        let p = self.p;
        let x2 = mod_mul(pt.x, pt.x, p);
        let num = mod_add(mod_add(mod_add(x2, x2, p), x2, p), self.a, p);
        let den = mod_add(pt.y, pt.y, p);
        let lam = mod_mul(num, mod_inv(den, p), p);
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), pt.x, p), pt.x, p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(pt.x, x3, p), p), pt.y, p);
        Point64 {
            x: x3,
            y: y3,
            inf: false,
        }
    }

    pub fn add(&self, p1: Point64, p2: Point64) -> Point64 {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let p = self.p;
        if p1.x == p2.x {
            if p1.y == p2.y {
                return self.double(p1);
            } else {
                return Point64::INF;
            }
        }
        let dy = mod_sub(p2.y, p1.y, p);
        let dx = mod_sub(p2.x, p1.x, p);
        let lam = mod_mul(dy, mod_inv(dx, p), p);
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), p1.x, p), p2.x, p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, p), p), p1.y, p);
        Point64 {
            x: x3,
            y: y3,
            inf: false,
        }
    }

    pub fn scalar_mul(&self, mut base: Point64, mut k: u64) -> Point64 {
        let mut acc = Point64::INF;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    /// Uniform contiguous `b`-bit MSB interval prefix in `0..(1 << b)` on `[0, p)`.
    #[inline]
    pub fn prefix_msb(&self, x: u64, b: usize) -> usize {
        (((x as u128) << b) / (self.p as u128)) as usize
    }

    /// Uniform contiguous 4-bit MSB partition tag in `0..16` on `[0, p)`.
    /// Identically equals `prefix_msb(x, b) >> (b - 4)` for all `b >= 4`.
    #[inline]
    pub fn tag4_msb(&self, x: u64) -> usize {
        ((x * 16) / self.p) as usize
    }

    /// MSB Distinguished-Point predicate of density `2^{-dp_bits}`.
    #[inline]
    pub fn is_dp(&self, pt: Point64, dp_bits: usize) -> bool {
        !pt.inf && (((pt.x << dp_bits) / self.p) == 0)
    }
}

/// Batched pairwise curve addition `out[i] = lhs[i] + rhs[i]` using a single Montgomery inversion.
pub fn batch_add_pairs_64(
    curve: &Curve64,
    lhs: &[Point64],
    rhs: &[Point64],
    dx_buf: &mut [u64],
    pref_buf: &mut [u64],
    inv_buf: &mut [u64],
    out: &mut [Point64],
) {
    let n = lhs.len();
    let p = curve.p;
    for i in 0..n {
        let a = lhs[i];
        let b = rhs[i];
        if !a.inf && !b.inf && a.x != b.x {
            dx_buf[i] = mod_sub(b.x, a.x, p);
        } else {
            dx_buf[i] = 1;
        }
    }
    batch_inv_64(dx_buf, pref_buf, inv_buf, n, p);
    for i in 0..n {
        let a = lhs[i];
        let b = rhs[i];
        if !a.inf && !b.inf && a.x != b.x {
            let dy = mod_sub(b.y, a.y, p);
            let lam = mod_mul(dy, inv_buf[i], p);
            let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), a.x, p), b.x, p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(a.x, x3, p), p), a.y, p);
            out[i] = Point64 {
                x: x3,
                y: y3,
                inf: false,
            };
        } else {
            out[i] = curve.add(a, b);
        }
    }
}

/// Deterministically generates an ordinary, non-anomalous, prime-order curve `E_{a,b} / F_p`
/// with `j != 0, 1728` and `2^{bits-1} <= n < 2^{bits}`, distinct in `j` from `forbid_j`.
pub fn generate_prime_order_curve(
    seed: u64,
    bits: usize,
    stream: &'static str,
    forbid_j: Option<u64>,
) -> Curve64 {
    let mut rng = SplitMix64::new(seed ^ ((bits as u64) << 32));
    let p_lo = 3u64 << (bits - 2);
    let p_hi = (1u64 << bits) - 1;
    let span = p_hi - p_lo + 1;

    loop {
        let mut p = p_lo + rng.next_range(span);
        p |= 1;
        if p > p_hi || !is_prime_u64(p) {
            continue;
        }

        // Try up to 16 `(a, b)` pairs on prime `p`.
        for _ in 0..16 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc_core = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc_core == 0 {
                continue;
            }
            let j_inv = mod_mul(
                1728 % p,
                mod_mul(mod_mul(4, a3, p), mod_inv(disc_core, p), p),
                p,
            );
            if j_inv == 0 || j_inv == (1728 % p) {
                continue;
            }
            if let Some(fj) = forbid_j {
                if j_inv == fj {
                    continue;
                }
            }

            let tmp_curve = Curve64 {
                bits,
                stream,
                p,
                a,
                b,
                j_inv,
                order_n: 0,
                trace_t: 0,
                g: Point64::INF,
            };

            // Find first deterministic non-identity point `G` with `y_G != 0`.
            let mut g_opt = None;
            for _ in 0..32 {
                let x = rng.next_range(p);
                let x2 = mod_mul(x, x, p);
                let x3 = mod_mul(x2, x, p);
                let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
                if rhs == 0 {
                    continue;
                }
                if let Some(y) = mod_sqrt(rhs, p) {
                    let pt = Point64 { x, y, inf: false };
                    debug_assert!(tmp_curve.is_on_curve(pt));
                    g_opt = Some(pt);
                    break;
                }
            }
            let Some(g) = g_opt else {
                continue;
            };

            // Hasse interval BSGS: `#E(F_p) in [p + 1 - H, p + 1 + H]`, `H <= 8194` for `bits <= 24`.
            let h_bound = ((p as f64).sqrt() * 2.0).ceil() as u64 + 2;
            let n_min = (p + 1).saturating_sub(h_bound);
            let n_max = p + 1 + h_bound;
            let m_baby = 96usize;
            let mut baby_map: HashMap<Point64, usize> = HashMap::with_capacity(m_baby * 2);
            let mut cur = Point64::INF;
            for j in 0..m_baby {
                baby_map.entry(tmp_curve.neg(cur)).or_insert(j);
                cur = tmp_curve.add(cur, g);
            }
            let giant_stride = cur; // `+[m_baby]G`
            let mut giant = tmp_curve.scalar_mul(g, n_min);
            let max_steps = ((n_max - n_min) as usize / m_baby) + 2;
            let mut cand_prime_n: Option<u64> = None;

            for step in 0..max_steps {
                if let Some(&rem) = baby_map.get(&giant) {
                    let k = n_min + (step as u64) * (m_baby as u64) + (rem as u64);
                    if k >= n_min && k <= n_max && is_prime_u64(k) {
                        // Double-check `[k]G == INF`: since `G != INF`, `k` is prime, and
                        // `2*k > p + 1 + 2*sqrt(p) >= #E(F_p)`, `#E(F_p)` MUST equal `k`!
                        if tmp_curve.scalar_mul(g, k).inf {
                            cand_prime_n = Some(k);
                            break;
                        }
                    }
                }
                giant = tmp_curve.add(giant, giant_stride);
            }

            if let Some(n) = cand_prime_n {
                let trace_t = (p as i64) + 1 - (n as i64);
                if n >= (1u64 << (bits - 1))
                    && n < (1u64 << bits)
                    && n != p
                    && !trace_t.unsigned_abs().is_multiple_of(p)
                    && 2 * n > n_max
                {
                    return Curve64 {
                        bits,
                        stream,
                        p,
                        a,
                        b,
                        j_inv,
                        order_n: n,
                        trace_t,
                        g,
                    };
                }
            }
        }
    }
}

// ============================================================================
// Panel 2c: Omniscient Exact Curve-Point CHK Range Oracle (`20, 22, 24`-bit `E(F_p)`)
// ============================================================================

#[derive(Clone, Debug)]
pub struct OmniscientOracleRow {
    pub bits: usize,
    pub stream: &'static str,
    pub p: u64,
    pub order_n: u64,
    pub prefix_b: usize,
    pub buckets_total: usize,
    pub nonempty_buckets_x: usize,
    pub unambiguous_buckets_x: usize,
    pub skip_rate_points_x: f64,
    pub nonempty_buckets_xy: usize,
    pub unambiguous_buckets_xy: usize,
    pub skip_rate_points_xy: f64,
}

/// Scans ALL `n - 1` points `P in E(F_p)^*` using batched Montgomery curve additions
/// and computes the exact omniscient CHK 2-step skip rate across `b in {8, 10, 12, 14}`
/// for both `x`-only prefixes and `(b-1)`-bit `x` + `1`-bit `y`-sign prefixes.
pub fn run_ec_omniscient_oracle(
    curve: &Curve64,
    seed: u64,
    b_list: &[usize],
) -> Vec<OmniscientOracleRow> {
    let mut rng = SplitMix64::new(seed ^ 0x0FAC_1E00);
    let q_pub = curve.scalar_mul(curve.g, 2 + rng.next_range(curve.order_n - 3));
    let mut s1 = [Point64::INF; 16];
    for item in &mut s1 {
        let da = 1 + rng.next_range(curve.order_n - 1);
        let db = 1 + rng.next_range(curve.order_n - 1);
        let pt = curve.add(
            curve.scalar_mul(curve.g, da),
            curve.scalar_mul(q_pub, db),
        );
        assert!(!pt.inf);
        *item = pt;
    }

    let dp_bits = match curve.bits {
        20 => 5,
        22 => 6,
        _ => 7,
    };

    // Per `b`: track `(tag_mask_x, has_dp_x, count_x)` and `(tag_mask_xy, has_dp_xy, count_xy)`.
    let mut masks_x: Vec<Vec<u16>> = b_list.iter().map(|&b| vec![0u16; 1 << b]).collect();
    let mut dp_x: Vec<Vec<bool>> = b_list.iter().map(|&b| vec![false; 1 << b]).collect();
    let mut cnt_x: Vec<Vec<u64>> = b_list.iter().map(|&b| vec![0u64; 1 << b]).collect();

    let mut masks_xy: Vec<Vec<u16>> = b_list.iter().map(|&b| vec![0u16; 1 << b]).collect();
    let mut dp_xy: Vec<Vec<bool>> = b_list.iter().map(|&b| vec![false; 1 << b]).collect();
    let mut cnt_xy: Vec<Vec<u64>> = b_list.iter().map(|&b| vec![0u64; 1 << b]).collect();

    // Generate all `n - 1` non-identity points `[1..n-1]G` in `1024`-wide parallel Montgomery lanes!
    let lanes = 1024usize;
    let total_pts = (curve.order_n - 1) as usize;
    let full_chunks = total_pts / lanes;
    let rem_pts = total_pts % lanes;

    let mut cur_pts = Vec::with_capacity(lanes);
    let mut p_acc = Point64::INF;
    for _ in 0..lanes {
        p_acc = curve.add(p_acc, curve.g);
        cur_pts.push(p_acc);
    }
    let stride_pt = p_acc; // `[1024]G`
    let stride_vec = vec![stride_pt; lanes];

    let mut step_rhs = vec![Point64::INF; lanes];
    let mut next_pts = vec![Point64::INF; lanes];
    let mut adv_pts = vec![Point64::INF; lanes];
    let mut dx_buf = vec![1u64; lanes];
    let mut pref_buf = vec![1u64; lanes];
    let mut inv_buf = vec![1u64; lanes];

    let mut process_slice =
        |pts: &[Point64], dx_b: &mut [u64], pref_b: &mut [u64], inv_b: &mut [u64]| {
            let len = pts.len();
            for i in 0..len {
                let j1 = curve.tag4_msb(pts[i].x);
                step_rhs[i] = s1[j1];
            }
            batch_add_pairs_64(
                curve,
                pts,
                &step_rhs[..len],
                &mut dx_b[..len],
                &mut pref_b[..len],
                &mut inv_b[..len],
                &mut next_pts[..len],
            );

            for i in 0..len {
                let pt = pts[i];
                let nxt = next_pts[i];
                let is_inf_or_dp = nxt.inf || curve.is_dp(nxt, dp_bits);
                let tag_bit: u16 = if nxt.inf {
                    1u16 << 0
                } else {
                    1u16 << curve.tag4_msb(nxt.x)
                };
                let y_hi = usize::from(2 * pt.y >= curve.p);

                for (bi, &b) in b_list.iter().enumerate() {
                    let ux = curve.prefix_msb(pt.x, b);
                    masks_x[bi][ux] |= tag_bit;
                    if is_inf_or_dp {
                        dp_x[bi][ux] = true;
                    }
                    cnt_x[bi][ux] += 1;

                    let uxy = (curve.prefix_msb(pt.x, b - 1) << 1) | y_hi;
                    masks_xy[bi][uxy] |= tag_bit;
                    if is_inf_or_dp {
                        dp_xy[bi][uxy] = true;
                    }
                    cnt_xy[bi][uxy] += 1;
                }
            }
        };

    for chunk in 0..full_chunks {
        process_slice(&cur_pts, &mut dx_buf, &mut pref_buf, &mut inv_buf);
        if chunk + 1 < full_chunks || rem_pts > 0 {
            batch_add_pairs_64(
                curve,
                &cur_pts,
                &stride_vec,
                &mut dx_buf,
                &mut pref_buf,
                &mut inv_buf,
                &mut adv_pts,
            );
            cur_pts.copy_from_slice(&adv_pts);
        }
    }
    if rem_pts > 0 {
        process_slice(&cur_pts[..rem_pts], &mut dx_buf, &mut pref_buf, &mut inv_buf);
    }

    let mut rows = Vec::with_capacity(b_list.len());
    for (bi, &b) in b_list.iter().enumerate() {
        let nb = 1usize << b;
        let mut nonempty_x = 0usize;
        let mut unamb_x = 0usize;
        let mut hit_pts_x = 0u64;

        let mut nonempty_xy = 0usize;
        let mut unamb_xy = 0usize;
        let mut hit_pts_xy = 0u64;

        for u in 0..nb {
            if cnt_x[bi][u] > 0 {
                nonempty_x += 1;
                if masks_x[bi][u].count_ones() == 1 && !dp_x[bi][u] {
                    unamb_x += 1;
                    hit_pts_x += cnt_x[bi][u];
                }
            }
            if cnt_xy[bi][u] > 0 {
                nonempty_xy += 1;
                if masks_xy[bi][u].count_ones() == 1 && !dp_xy[bi][u] {
                    unamb_xy += 1;
                    hit_pts_xy += cnt_xy[bi][u];
                }
            }
        }

        rows.push(OmniscientOracleRow {
            bits: curve.bits,
            stream: curve.stream,
            p: curve.p,
            order_n: curve.order_n,
            prefix_b: b,
            buckets_total: nb,
            nonempty_buckets_x: nonempty_x,
            unambiguous_buckets_x: unamb_x,
            skip_rate_points_x: (hit_pts_x as f64) / (total_pts as f64),
            nonempty_buckets_xy: nonempty_xy,
            unambiguous_buckets_xy: unamb_xy,
            skip_rate_points_xy: (hit_pts_xy as f64) / (total_pts as f64),
        });
    }
    rows
}

// ============================================================================
// Panel 3: Cold Batched Blind ECDLP Solver with Full DP Replay (`W in {8..1024}`)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EcdlpArm {
    PlainBatchedAffine,
    ChkMsbTagTrace,
    MacroR2TableWalk,
    MacroR3TableWalk,
}

impl EcdlpArm {
    pub fn as_str(self) -> &'static str {
        match self {
            EcdlpArm::PlainBatchedAffine => "plain_batched_affine",
            EcdlpArm::ChkMsbTagTrace => "chk_msb_tag_trace",
            EcdlpArm::MacroR2TableWalk => "macro_r2_table_walk",
            EcdlpArm::MacroR3TableWalk => "macro_r3_table_walk",
        }
    }

    pub fn all() -> [EcdlpArm; 4] {
        [
            EcdlpArm::PlainBatchedAffine,
            EcdlpArm::ChkMsbTagTrace,
            EcdlpArm::MacroR2TableWalk,
            EcdlpArm::MacroR3TableWalk,
        ]
    }
}

#[derive(Clone, Copy, Debug)]
struct StepEntry64 {
    pt: Point64,
    da: u64,
    db: u64,
}

#[derive(Clone, Copy, Debug)]
struct ChkEcEntry64 {
    hit: bool,
    j1: u8,
    j2: u8,
}

struct ColdSolverTables64 {
    s1: [StepEntry64; 16],
    t2: Vec<StepEntry64>,
    t3: Vec<StepEntry64>,
    chk12: Vec<ChkEcEntry64>,
    table_ec_adds: u64,
}

impl ColdSolverTables64 {
    fn build(curve: &Curve64, q_target: Point64, arm: EcdlpArm, table_seed: u64) -> Self {
        let mut rng = SplitMix64::new(table_seed);
        let n = curve.order_n;
        let mut s1 = [StepEntry64 {
            pt: Point64::INF,
            da: 0,
            db: 0,
        }; 16];
        for item in &mut s1 {
            loop {
                let da = 1 + rng.next_range(n - 1);
                let db = 1 + rng.next_range(n - 1);
                let pt = curve.add(curve.scalar_mul(curve.g, da), curve.scalar_mul(q_target, db));
                if !pt.inf {
                    *item = StepEntry64 { pt, da, db };
                    break;
                }
            }
        }

        if arm == EcdlpArm::PlainBatchedAffine {
            return Self {
                s1,
                t2: Vec::new(),
                t3: Vec::new(),
                chk12: Vec::new(),
                table_ec_adds: 0,
            };
        }

        // Batched construction of `r^2 = 256` 2-step table `T_{j1, j2} = S_{j1} + S_{j2}`.
        let mut lhs2 = Vec::with_capacity(256);
        let mut rhs2 = Vec::with_capacity(256);
        let mut meta2 = Vec::with_capacity(256);
        for j1 in 0..16 {
            for j2 in 0..16 {
                lhs2.push(s1[j1].pt);
                rhs2.push(s1[j2].pt);
                meta2.push((
                    mod_add(s1[j1].da, s1[j2].da, n),
                    mod_add(s1[j1].db, s1[j2].db, n),
                ));
            }
        }
        let mut dx2 = vec![1u64; 256];
        let mut pref2 = vec![1u64; 256];
        let mut inv2 = vec![1u64; 256];
        let mut out2 = vec![Point64::INF; 256];
        batch_add_pairs_64(curve, &lhs2, &rhs2, &mut dx2, &mut pref2, &mut inv2, &mut out2);
        let mut t2 = Vec::with_capacity(256);
        for k in 0..256 {
            t2.push(StepEntry64 {
                pt: out2[k],
                da: meta2[k].0,
                db: meta2[k].1,
            });
        }

        if arm == EcdlpArm::MacroR2TableWalk {
            return Self {
                s1,
                t2,
                t3: Vec::new(),
                chk12: Vec::new(),
                table_ec_adds: 256,
            };
        }

        if arm == EcdlpArm::ChkMsbTagTrace {
            // Build `b = 12` (`4096`-entry) sound CHK interval predictor on `[0, p)`.
            let mut chk12 = Vec::with_capacity(4096);
            let p128 = curve.p as u128;
            for u in 0..4096usize {
                let j1 = ((u >> 8) & 0xF) as u8;
                // Bucket `u` consists of `x` with `(x << 12) / p == u`, i.e.
                // `x in [ceil(u * p / 4096), ceil((u + 1) * p / 4096) - 1]`.
                let x_lo = ((u as u128 * p128).div_ceil(4096)) as u64;
                let x_hi = ((((u + 1) as u128) * p128).div_ceil(4096) - 1) as u64;
                // Sound modular-inverse + `±y` branch interval check:
                // Only unambiguous if `x_lo == x_hi` AND `y == 0` (single point on `x`-fiber).
                let hit = if x_lo == x_hi {
                    let x2 = mod_mul(x_lo, x_lo, curve.p);
                    let rhs = mod_add(
                        mod_add(mod_mul(x2, x_lo, curve.p), mod_mul(curve.a, x_lo, curve.p), curve.p),
                        curve.b,
                        curve.p,
                    );
                    rhs == 0
                } else {
                    false
                };
                let j2 = if hit {
                    let pt0 = Point64 {
                        x: x_lo,
                        y: 0,
                        inf: false,
                    };
                    let nxt = curve.add(pt0, s1[j1 as usize].pt);
                    if !nxt.inf {
                        curve.tag4_msb(nxt.x) as u8
                    } else {
                        0
                    }
                } else {
                    0
                };
                chk12.push(ChkEcEntry64 { hit, j1, j2 });
            }
            return Self {
                s1,
                t2,
                t3: Vec::new(),
                chk12,
                table_ec_adds: 256,
            };
        }

        // `MacroR3TableWalk`: batched construction of `r^3 = 4096` 3-step table.
        let mut lhs3 = Vec::with_capacity(4096);
        let mut rhs3 = Vec::with_capacity(4096);
        let mut meta3 = Vec::with_capacity(4096);
        for t2_e in &t2 {
            for s1_e in &s1 {
                lhs3.push(t2_e.pt);
                rhs3.push(s1_e.pt);
                meta3.push((
                    mod_add(t2_e.da, s1_e.da, n),
                    mod_add(t2_e.db, s1_e.db, n),
                ));
            }
        }
        let mut dx3 = vec![1u64; 4096];
        let mut pref3 = vec![1u64; 4096];
        let mut inv3 = vec![1u64; 4096];
        let mut out3 = vec![Point64::INF; 4096];
        batch_add_pairs_64(curve, &lhs3, &rhs3, &mut dx3, &mut pref3, &mut inv3, &mut out3);
        let mut t3 = Vec::with_capacity(4096);
        for k in 0..4096 {
            t3.push(StepEntry64 {
                pt: out3[k],
                da: meta3[k].0,
                db: meta3[k].1,
            });
        }
        Self {
            s1,
            t2,
            t3,
            chk12: Vec::new(),
            table_ec_adds: 256 + 4096,
        }
    }

    #[inline]
    fn select_step(&self, curve: &Curve64, arm: EcdlpArm, pt: Point64) -> (StepEntry64, u64, bool) {
        if pt.inf {
            return (self.s1[0], 1, false);
        }
        match arm {
            EcdlpArm::PlainBatchedAffine => (self.s1[curve.tag4_msb(pt.x)], 1, false),
            EcdlpArm::ChkMsbTagTrace => {
                let u = curve.prefix_msb(pt.x, 12);
                let ce = self.chk12[u];
                if ce.hit {
                    let idx2 = ((ce.j1 as usize) << 4) | (ce.j2 as usize);
                    (self.t2[idx2], 2, true)
                } else {
                    (self.s1[ce.j1 as usize], 1, false)
                }
            }
            EcdlpArm::MacroR2TableWalk => {
                let idx2 = curve.prefix_msb(pt.x, 8);
                (self.t2[idx2], 2, false)
            }
            EcdlpArm::MacroR3TableWalk => {
                let idx3 = curve.prefix_msb(pt.x, 12);
                (self.t3[idx3], 3, false)
            }
        }
    }
}

/// Precomputed bit-powers `{O, [2^i]G, [2^i]Q, [2^i](G+Q)}` for fast batched initialization
/// of `W` independent uniform starting walkers `(P_{w,0}, a_{w,0}, b_{w,0})`.
pub struct ShamirInitTables64 {
    pub bits: usize,
    pub combos: Vec<[Point64; 4]>,
}

impl ShamirInitTables64 {
    pub fn new(curve: &Curve64, q_target: Point64) -> Self {
        let bits = curve.bits;
        let mut g_pow = curve.g;
        let mut q_pow = q_target;
        let mut combos = Vec::with_capacity(bits);
        for i in 0..bits {
            let gq = curve.add(g_pow, q_pow);
            combos.push([Point64::INF, g_pow, q_pow, gq]);
            if i + 1 < bits {
                g_pow = curve.double(g_pow);
                q_pow = curve.double(q_pow);
            }
        }
        Self { bits, combos }
    }

    pub fn init_walkers_batched(
        &self,
        curve: &Curve64,
        rng: &mut SplitMix64,
        w: usize,
    ) -> Vec<WalkerSeg64> {
        let n = curve.order_n;
        let mut a_vals = Vec::with_capacity(w);
        let mut b_vals = Vec::with_capacity(w);
        for _ in 0..w {
            a_vals.push(1 + rng.next_range(n - 1));
            b_vals.push(1 + rng.next_range(n - 1));
        }
        let mut cur_pts = vec![Point64::INF; w];
        let mut add_pts = vec![Point64::INF; w];
        let mut out_pts = vec![Point64::INF; w];
        let mut dx = vec![1u64; w];
        let mut pref = vec![1u64; w];
        let mut inv = vec![1u64; w];

        for bit in 0..self.bits {
            for i in 0..w {
                let sel = (((a_vals[i] >> bit) & 1) | (((b_vals[i] >> bit) & 1) << 1)) as usize;
                add_pts[i] = self.combos[bit][sel];
            }
            batch_add_pairs_64(
                curve,
                &cur_pts,
                &add_pts,
                &mut dx,
                &mut pref,
                &mut inv,
                &mut out_pts,
            );
            cur_pts.copy_from_slice(&out_pts);
        }

        let mut walkers = Vec::with_capacity(w);
        for i in 0..w {
            walkers.push(WalkerSeg64 {
                start_pt: cur_pts[i],
                start_a: a_vals[i],
                start_b: b_vals[i],
                pt: cur_pts[i],
                a: a_vals[i],
                b: b_vals[i],
                seg_steps: 0,
            });
        }
        walkers
    }
}

#[derive(Clone, Copy, Debug)]
pub struct WalkerSeg64 {
    pub start_pt: Point64,
    pub start_a: u64,
    pub start_b: u64,
    pub pt: Point64,
    pub a: u64,
    pub b: u64,
    pub seg_steps: u64,
}

#[derive(Clone, Copy, Debug)]
struct DpStored64 {
    start_pt: Point64,
    start_a: u64,
    start_b: u64,
    end_a: u64,
    end_b: u64,
    seg_steps: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct BlindSolveOutcome {
    pub recovered_x: u64,
    pub verified: bool,
    pub dp_replay_verified: bool,
    pub walk_ec_adds: u64,
    pub cold_total_ec_adds: u64,
    pub nominal_steps: u64,
    pub tag_hits: u64,
    pub replay_steps: u64,
    pub cold_wall_ns: u64,
    pub warm_wall_ns: u64,
    pub table_build_ns: u64,
}

/// Deterministic 1-step trajectory replay from two colliding DP segments:
/// 1. Aligns remaining distance to the DP, locates the exact first colliding state `p1 == p2`,
/// 2. Steps both trajectories to their end to assert `p1_end == dp_pt == p2_end` (`100%` DP replay check),
/// 3. Extracts `x_rec = (a1 - a2) * (b2 - b1)^{-1} mod n`.
fn replay_dp_collision(
    curve: &Curve64,
    tables: &ColdSolverTables64,
    arm: EcdlpArm,
    dp_pt: Point64,
    seg1: DpStored64,
    seg2: DpStored64,
) -> Option<(u64, u64, bool)> {
    let n = curve.order_n;
    let step_once = |pt: Point64, a: u64, b: u64| -> (Point64, u64, u64) {
        let (se, _nom, _hit) = tables.select_step(curve, arm, pt);
        let nxt = curve.add(pt, se.pt);
        (nxt, mod_add(a, se.da, n), mod_add(b, se.db, n))
    };

    let mut p1 = seg1.start_pt;
    let mut a1 = seg1.start_a;
    let mut b1 = seg1.start_b;
    let mut l1 = seg1.seg_steps;

    let mut p2 = seg2.start_pt;
    let mut a2 = seg2.start_a;
    let mut b2 = seg2.start_b;
    let mut l2 = seg2.seg_steps;

    let mut replay_ops = 0u64;
    while l1 > l2 {
        (p1, a1, b1) = step_once(p1, a1, b1);
        l1 -= 1;
        replay_ops += 1;
    }
    while l2 > l1 {
        (p2, a2, b2) = step_once(p2, a2, b2);
        l2 -= 1;
        replay_ops += 1;
    }

    let mut merge_pair: Option<(u64, u64, u64, u64)> = None;
    if p1 == p2 {
        merge_pair = Some((a1, b1, a2, b2));
    }
    for _ in 0..l1 {
        (p1, a1, b1) = step_once(p1, a1, b1);
        (p2, a2, b2) = step_once(p2, a2, b2);
        replay_ops += 2;
        if merge_pair.is_none() && p1 == p2 {
            merge_pair = Some((a1, b1, a2, b2));
        }
    }

    let endpoints_match = (p1 == dp_pt)
        && (p2 == dp_pt)
        && (a1 == seg1.end_a)
        && (b1 == seg1.end_b)
        && (a2 == seg2.end_a)
        && (b2 == seg2.end_b);
    let (ma1, mb1, ma2, mb2) = merge_pair?;
    if !endpoints_match || mb1 == mb2 {
        return None;
    }
    let num = mod_sub(ma1, ma2, n);
    let den = mod_sub(mb2, mb1, n);
    let x_rec = mod_mul(num, mod_inv(den, n), n);
    Some((x_rec, replay_ops, endpoints_match))
}

/// Solves a single blind ECDLP target `Q` (`Q = [secret_x]G`, secret unseen!) from cold start.
pub fn solve_blind_ecdlp(
    curve: &Curve64,
    q_target: Point64,
    arm: EcdlpArm,
    w: usize,
    dp_bits: usize,
    table_seed: u64,
    walker_seed: u64,
) -> BlindSolveOutcome {
    let t_cold_start = Instant::now();
    let shamir = ShamirInitTables64::new(curve, q_target);
    let tables = ColdSolverTables64::build(curve, q_target, arm, table_seed);
    let mut rng = SplitMix64::new(walker_seed);
    let mut walkers = shamir.init_walkers_batched(curve, &mut rng, w);
    let table_build_ns = t_cold_start.elapsed().as_nanos() as u64;

    let t_warm_start = Instant::now();
    let n = curve.order_n;
    let max_seg_steps = 32u64 * (1u64 << dp_bits);

    let mut dp_map: HashMap<Point64, DpStored64> = HashMap::with_capacity(256);
    let mut lhs = vec![Point64::INF; w];
    let mut rhs = vec![Point64::INF; w];
    let mut out = vec![Point64::INF; w];
    let mut da_arr = vec![0u64; w];
    let mut db_arr = vec![0u64; w];
    let mut nom_arr = vec![1u64; w];
    let mut hit_arr = vec![false; w];
    let mut dx = vec![1u64; w];
    let mut pref = vec![1u64; w];
    let mut inv = vec![1u64; w];

    let mut walk_ec_adds = 0u64;
    let mut nominal_steps = 0u64;
    let mut tag_hits = 0u64;
    let mut reseed_queue: Vec<usize> = Vec::new();

    loop {
        if !reseed_queue.is_empty() {
            let k = reseed_queue.len();
            let fresh = shamir.init_walkers_batched(curve, &mut rng, k);
            for (idx, fw) in reseed_queue.drain(..).zip(fresh) {
                walkers[idx] = fw;
            }
        }

        for (i, wk) in walkers.iter().enumerate() {
            let (se, nom, hit) = tables.select_step(curve, arm, wk.pt);
            lhs[i] = wk.pt;
            rhs[i] = se.pt;
            da_arr[i] = se.da;
            db_arr[i] = se.db;
            nom_arr[i] = nom;
            hit_arr[i] = hit;
        }

        batch_add_pairs_64(curve, &lhs, &rhs, &mut dx, &mut pref, &mut inv, &mut out);

        for i in 0..w {
            let wk = &mut walkers[i];
            wk.pt = out[i];
            wk.a = mod_add(wk.a, da_arr[i], n);
            wk.b = mod_add(wk.b, db_arr[i], n);
            wk.seg_steps += 1;
            walk_ec_adds += 1;
            nominal_steps += nom_arr[i];
            if hit_arr[i] {
                tag_hits += 1;
            }

            if curve.is_dp(wk.pt, dp_bits) {
                let cur_seg = DpStored64 {
                    start_pt: wk.start_pt,
                    start_a: wk.start_a,
                    start_b: wk.start_b,
                    end_a: wk.a,
                    end_b: wk.b,
                    seg_steps: wk.seg_steps,
                };
                if let Some(&prev_seg) = dp_map.get(&wk.pt) {
                    if prev_seg.end_b != cur_seg.end_b {
                        if let Some((x_rec, replay_steps, ep_ok)) =
                            replay_dp_collision(curve, &tables, arm, wk.pt, prev_seg, cur_seg)
                        {
                            let warm_wall_ns = t_warm_start.elapsed().as_nanos() as u64;
                            let cold_wall_ns = t_cold_start.elapsed().as_nanos() as u64;
                            let verified = curve.scalar_mul(curve.g, x_rec) == q_target;
                            return BlindSolveOutcome {
                                recovered_x: x_rec,
                                verified,
                                dp_replay_verified: ep_ok,
                                walk_ec_adds,
                                cold_total_ec_adds: tables.table_ec_adds + walk_ec_adds,
                                nominal_steps,
                                tag_hits,
                                replay_steps,
                                cold_wall_ns,
                                warm_wall_ns,
                                table_build_ns,
                            };
                        }
                    }
                    reseed_queue.push(i);
                } else {
                    dp_map.insert(wk.pt, cur_seg);
                    // Start a fresh segment from current DP without needing scalar-mul re-init!
                    wk.start_pt = wk.pt;
                    wk.start_a = wk.a;
                    wk.start_b = wk.b;
                    wk.seg_steps = 0;
                }
            } else if wk.seg_steps >= max_seg_steps || wk.pt.inf {
                reseed_queue.push(i);
            }
        }
    }
}

// ============================================================================
// Panel 2b: End-to-End `20, 22, 24`-Bit Safe-Prime `F_p^*` Blind DLP CHK Control
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct SafePrimeGroup {
    pub bits: usize,
    pub stream: &'static str,
    pub p: u64,
    pub q: u64,
    pub g: u64, // `g = 4`, exact generator of prime-order-`q` subgroup `(F_p^*)^2`
}

pub fn generate_safe_prime_group(seed: u64, bits: usize, stream: &'static str) -> SafePrimeGroup {
    let mut rng = SplitMix64::new(seed ^ 0x5AFE_0000 ^ ((bits as u64) << 24));
    let q_lo = 3u64 << (bits - 3);
    let q_hi = (1u64 << (bits - 1)) - 1;
    let span = q_hi - q_lo + 1;
    loop {
        let mut q = q_lo + rng.next_range(span);
        q |= 1;
        if q > q_hi || (q % 3) == 1 || !is_prime_u64(q) {
            continue;
        }
        let p = 2 * q + 1;
        if is_prime_u64(p) {
            // `g = 4 = 2^2 mod p` is always a non-identity quadratic residue, hence order `q`.
            debug_assert_eq!(mod_pow(4, q, p), 1);
            return SafePrimeGroup {
                bits,
                stream,
                p,
                q,
                g: 4,
            };
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct FpStarDlpSummary {
    pub bits: usize,
    pub stream: &'static str,
    pub p: u64,
    pub q: u64,
    pub n_targets: usize,
    pub verified_plain: usize,
    pub verified_chk: usize,
    pub mean_muls_plain: f64,
    pub mean_muls_chk: f64,
    pub muls_ratio_chk_over_plain: f64,
    pub mean_useful_steps_chk: f64,
    pub empirical_skip_rate: f64,
    pub table_skip_rate_mean: f64,
}

#[derive(Clone, Copy)]
struct FpChkEntry64 {
    hit: bool,
    j1: u8,
    j2: u8,
}

#[derive(Clone, Copy)]
struct FpDpSeg64 {
    start_x: u64,
    start_a: u64,
    start_b: u64,
    end_a: u64,
    end_b: u64,
    steps: u64,
}

/// Runs `n_targets` paired blind DLP solves in `(F_p^*)^2` (order `q`) comparing plain 1-step
/// multiplicative rho vs `b_bits = 14` CHK tag-tracing rho with sieved mixed multipliers `M_j <= sieve_bound`.
pub fn run_safe_prime_fp_star_dlp_cell(
    grp: &SafePrimeGroup,
    seed: u64,
    n_targets: usize,
    sieve_bound: u64,
    b_bits: usize,
) -> FpStarDlpSummary {
    let mut target_rng = SplitMix64::new(seed ^ 0xD190_F957);
    let p = grp.p;
    let q = grp.q;
    let dp_bits = match grp.bits {
        20 => 5,
        22 => 6,
        _ => 7,
    };

    let tag4 = |x: u64| -> usize { ((x * 16) / p) as usize };
    let prefix_b = |x: u64| -> usize { (((x as u128) << b_bits) / (p as u128)) as usize };
    let is_dp = |x: u64| -> bool { x != 0 && (((x << dp_bits) / p) == 0) };
    let dp_min_non_dp = (p as u128).div_ceil(1u128 << dp_bits) as u64;

    let mut verified_plain = 0usize;
    let mut verified_chk = 0usize;
    let mut total_muls_plain = 0u64;
    let mut total_muls_chk = 0u64;
    let mut total_useful_chk = 0u64;
    let mut total_hits_chk = 0u64;
    let mut total_decisions_chk = 0u64;
    let mut sum_table_skip = 0.0f64;

    for t_idx in 0..n_targets {
        let secret_x = 1 + target_rng.next_range(q - 1);
        let h_target = mod_pow(grp.g, secret_x, p);

        // Blind solver only sees `(grp, h_target, t_idx)`: sieve `r = 16` distinct small mixed
        // multipliers `M_j = g^{alpha_j} * h^{beta_j} mod p in [2, sieve_bound]`.
        let mut s_rng = SplitMix64::new(seed ^ ((t_idx as u64) << 16) ^ 0x4D55_4C53);
        let mut m1 = [0u64; 16];
        let mut da1 = [0u64; 16];
        let mut db1 = [0u64; 16];
        let mut found = 0usize;
        while found < 16 {
            let mut alpha = 1 + s_rng.next_range(q - 1);
            let beta = 1 + s_rng.next_range(q - 1);
            let mut z = mod_mul(mod_pow(grp.g, alpha, p), mod_pow(h_target, beta, p), p);
            for _ in 0..262_144 {
                if z >= 2 && z <= sieve_bound && !m1[..found].contains(&z) {
                    m1[found] = z;
                    da1[found] = alpha;
                    db1[found] = beta;
                    found += 1;
                    break;
                }
                // Multiply by `g = 4 mod p` without integer division!
                z <<= 2;
                while z >= p {
                    z -= p;
                }
                alpha += 1;
                if alpha >= q {
                    alpha -= q;
                }
            }
        }

        let mut m2 = [[0u64; 16]; 16];
        let mut da2 = [[0u64; 16]; 16];
        let mut db2 = [[0u64; 16]; 16];
        for j1 in 0..16 {
            for j2 in 0..16 {
                m2[j1][j2] = mod_mul(m1[j1], m1[j2], p);
                da2[j1][j2] = mod_add(da1[j1], da1[j2], q);
                db2[j1][j2] = mod_add(db1[j1], db1[j2], q);
            }
        }

        // Build `2^{b_bits}` sound CHK interval table on `[0, p)`.
        let nb = 1usize << b_bits;
        let p128 = p as u128;
        let mut chk_tbl = Vec::with_capacity(nb);
        let mut hit_buckets = 0usize;
        for u in 0..nb {
            let j1 = (u >> (b_bits - 4)) & 0xF;
            let x_lo = ((u as u128 * p128).div_ceil(nb as u128)).max(1) as u64;
            let x_hi = ((((u + 1) as u128) * p128).div_ceil(nb as u128) - 1) as u64;
            if x_lo > x_hi || x_lo >= p {
                chk_tbl.push(FpChkEntry64 {
                    hit: false,
                    j1: j1 as u8,
                    j2: 0,
                });
                continue;
            }
            let prod_lo = (x_lo as u128) * (m1[j1] as u128);
            let prod_hi = (x_hi as u128) * (m1[j1] as u128);
            let q_lo = prod_lo / p128;
            let q_hi = prod_hi / p128;
            let r_lo = (prod_lo % p128) as u64;
            let r_hi = (prod_hi % p128) as u64;
            let hit = (q_lo == q_hi) && (r_lo >= dp_min_non_dp) && (tag4(r_lo) == tag4(r_hi));
            let j2 = if hit { tag4(r_lo) as u8 } else { 0 };
            if hit {
                hit_buckets += 1;
            }
            chk_tbl.push(FpChkEntry64 {
                hit,
                j1: j1 as u8,
                j2,
            });
        }
        sum_table_skip += (hit_buckets as f64) / (nb as f64);

        // Solve via DP replay under plain (`use_chk = false`) and CHK (`use_chk = true`)
        // from identical starting seeds!
        for &use_chk in &[false, true] {
            let mut w_rng = SplitMix64::new(seed ^ ((t_idx as u64) << 20) ^ 0x7777_8888);
            let mut dp_map: HashMap<u64, FpDpSeg64> = HashMap::with_capacity(128);
            let max_seg = 32u64 * (1u64 << dp_bits);
            let mut muls = 0u64;
            let mut useful = 0u64;
            let mut hits = 0u64;
            let mut decisions = 0u64;

            let step_fn = |x: u64, a: u64, b: u64| -> (u64, u64, u64, u64, bool) {
                if use_chk {
                    let u = prefix_b(x);
                    let ce = chk_tbl[u];
                    if ce.hit {
                        let j1 = ce.j1 as usize;
                        let j2 = ce.j2 as usize;
                        (
                            mod_mul(x, m2[j1][j2], p),
                            mod_add(a, da2[j1][j2], q),
                            mod_add(b, db2[j1][j2], q),
                            2,
                            true,
                        )
                    } else {
                        let j1 = ce.j1 as usize;
                        (
                            mod_mul(x, m1[j1], p),
                            mod_add(a, da1[j1], q),
                            mod_add(b, db1[j1], q),
                            1,
                            false,
                        )
                    }
                } else {
                    let j1 = tag4(x);
                    (
                        mod_mul(x, m1[j1], p),
                        mod_add(a, da1[j1], q),
                        mod_add(b, db1[j1], q),
                        1,
                        false,
                    )
                }
            };

            let recovered_x = 'solve: loop {
                let mut start_a = 1 + w_rng.next_range(q - 1);
                let mut start_b = 1 + w_rng.next_range(q - 1);
                let mut start_x =
                    mod_mul(mod_pow(grp.g, start_a, p), mod_pow(h_target, start_b, p), p);
                let mut x = start_x;
                let mut a = start_a;
                let mut b = start_b;
                let mut seg_steps = 0u64;

                loop {
                    let (nx, na, nb_acc, adv, hit) = step_fn(x, a, b);
                    x = nx;
                    a = na;
                    b = nb_acc;
                    seg_steps += 1;
                    muls += 1;
                    useful += adv;
                    decisions += 1;
                    if hit {
                        hits += 1;
                    }

                    if is_dp(x) {
                        let cur = FpDpSeg64 {
                            start_x,
                            start_a,
                            start_b,
                            end_a: a,
                            end_b: b,
                            steps: seg_steps,
                        };
                        if let Some(&prev) = dp_map.get(&x) {
                            if prev.end_b != cur.end_b {
                                // Replay both segments to verify exact DP endpoint and recover `x`!
                                let mut rx1 = prev.start_x;
                                let mut ra1 = prev.start_a;
                                let mut rb1 = prev.start_b;
                                for _ in 0..prev.steps {
                                    let (tx, ta, tb, _, _) = step_fn(rx1, ra1, rb1);
                                    rx1 = tx;
                                    ra1 = ta;
                                    rb1 = tb;
                                }
                                let mut rx2 = cur.start_x;
                                let mut ra2 = cur.start_a;
                                let mut rb2 = cur.start_b;
                                for _ in 0..cur.steps {
                                    let (tx, ta, tb, _, _) = step_fn(rx2, ra2, rb2);
                                    rx2 = tx;
                                    ra2 = ta;
                                    rb2 = tb;
                                }
                                assert_eq!(rx1, x);
                                assert_eq!(rx2, x);
                                assert_eq!(ra1, prev.end_a);
                                assert_eq!(ra2, cur.end_a);
                                let num = mod_sub(ra1, ra2, q);
                                let den = mod_sub(rb2, rb1, q);
                                break 'solve mod_mul(num, mod_inv(den, q), q);
                            }
                            break; // trivial self-merge -> reseed
                        } else {
                            dp_map.insert(x, cur);
                            start_x = x;
                            start_a = a;
                            start_b = b;
                            seg_steps = 0;
                        }
                    } else if seg_steps >= max_seg {
                        break;
                    }
                }
            };

            let ok = mod_pow(grp.g, recovered_x, p) == h_target;
            if use_chk {
                if ok {
                    verified_chk += 1;
                }
                total_muls_chk += muls;
                total_useful_chk += useful;
                total_hits_chk += hits;
                total_decisions_chk += decisions;
            } else {
                if ok {
                    verified_plain += 1;
                }
                total_muls_plain += muls;
            }
        }
    }

    let nf = n_targets as f64;
    let mean_muls_plain = total_muls_plain as f64 / nf;
    let mean_muls_chk = total_muls_chk as f64 / nf;
    FpStarDlpSummary {
        bits: grp.bits,
        stream: grp.stream,
        p,
        q,
        n_targets,
        verified_plain,
        verified_chk,
        mean_muls_plain,
        mean_muls_chk,
        muls_ratio_chk_over_plain: mean_muls_chk / mean_muls_plain,
        mean_useful_steps_chk: total_useful_chk as f64 / nf,
        empirical_skip_rate: (total_hits_chk as f64) / (total_decisions_chk as f64),
        table_skip_rate_mean: sum_table_skip / nf,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curve_generation_exact_prime_order_verified_against_legendre_scan() {
        // Verify on a 14-bit prime curve that our Hasse-BSGS prime-order finder matches
        // an exhaustive `O(p)` Legendre scan `1 + sum_x (1 + ((x^3 + a*x + b)/p))`!
        let c = generate_prime_order_curve(0x2026_1222_AAAA, 14, "A", None);
        assert!(is_prime_u64(c.p));
        assert!(is_prime_u64(c.order_n));
        assert!(c.is_on_curve(c.g) && !c.g.inf);
        assert!(c.scalar_mul(c.g, c.order_n).inf);

        let mut exact_count = 1u64; // point at infinity
        for x in 0..c.p {
            let x2 = mod_mul(x, x, c.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, c.p), mod_mul(c.a, x, c.p), c.p),
                c.b,
                c.p,
            );
            if rhs == 0 {
                exact_count += 1;
            } else if mod_pow(rhs, (c.p - 1) / 2, c.p) == 1 {
                exact_count += 2;
            }
        }
        assert_eq!(exact_count, c.order_n);
    }

    #[test]
    fn blind_ecdlp_all_arms_and_dp_replay_exact_20bit() {
        let curve = generate_prime_order_curve(0x2026_1222_4348_4B41, 20, "A", None);
        let mut rng = SplitMix64::new(0x9999_8888_7777);
        for t in 0..4u64 {
            let secret_x = 1 + rng.next_range(curve.order_n - 1);
            let q = curve.scalar_mul(curve.g, secret_x);
            for arm in EcdlpArm::all() {
                let res = solve_blind_ecdlp(
                    &curve,
                    q,
                    arm,
                    32,
                    5,
                    0x1111_0000 ^ t,
                    0x2222_0000 ^ t,
                );
                assert!(res.verified, "failed solve on {:?}", arm);
                assert!(res.dp_replay_verified, "failed DP replay on {:?}", arm);
                assert_eq!(res.recovered_x, secret_x);
            }
        }
    }

    #[test]
    fn safe_prime_fp_star_dlp_chk_control_exact_and_high_skip_rate() {
        let grp = generate_safe_prime_group(0x2026_1222_4348_4B41, 20, "A");
        let sum = run_safe_prime_fp_star_dlp_cell(&grp, 0x2026_1222_5555, 8, 128, 14);
        assert_eq!(sum.verified_plain, 8);
        assert_eq!(sum.verified_chk, 8);
        assert!(
            sum.empirical_skip_rate > 0.80,
            "skip rate {} <= 0.80",
            sum.empirical_skip_rate
        );
        assert!(
            sum.muls_ratio_chk_over_plain < 0.75,
            "muls ratio {} >= 0.75",
            sum.muls_ratio_chk_over_plain
        );
    }
}
