//! Panel 2 — Cryptographic E(F_p) Global Lift Conductor & Naive-Height Floor
//! Exhausts all minimal non-singular y^2 = x^3 + A x + B in H = max(4|A|^3, 27 B^2) <= H_max,
//! deduplicates by exact rational j-invariant over Q, and reduces mod 30 primes (8..17b).

use crate::bigint::{gcd_u64, is_prime_u64, ols_fit, SplitMix64};

#[derive(Clone, Copy, Debug)]
struct BoxCurve {
    h: u64,
    a: i32,
    /// |4 A^3 + 27 B^2|
    abs_d_part: u64,
    /// sign of (4 A^3 + 27 B^2)
    d_neg: bool,
}

#[derive(Clone, Debug)]
pub struct CoveragePoint {
    pub h_max: u64,
    pub unique_j_q: usize,
    pub covered_fp: usize,
    pub coverage_frac: f64,
}

#[derive(Clone, Debug)]
pub struct PrimeLiftSummary {
    pub bits: u32,
    pub p: u64,
    pub h50: u64,
    pub final_coverage_frac: f64,
    pub targets_total: usize,
    pub targets_hit: usize,
    pub mean_h_min: f64,
    pub median_h_min: f64,
    pub mean_abs_delta_min_h: f64,
    pub mean_rad_min_h: f64,
    pub mean_psi_min_h: f64,
    pub mean_rad_min_overall: f64,
    pub mean_psi_min_overall: f64,
    pub psi_min_overall_over_sqrtp: f64,
    pub coverage_ladder: Vec<CoveragePoint>,
}

#[derive(Clone, Debug)]
pub struct BitRungSummary {
    pub bits: u32,
    pub mean_p: f64,
    pub mean_h50: f64,
    pub mean_h_min: f64,
    pub mean_abs_delta_min_h: f64,
    pub mean_rad_min_overall: f64,
    pub mean_psi_min_overall: f64,
    pub psi_over_sqrtp: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub height_box_max: u64,
    pub total_minimal_curves: usize,
    pub total_unique_j_q: usize,
    pub primes_total: usize,
    pub targets_total: usize,
    pub targets_hit_total: usize,
    pub h50_log_slope: f64,
    pub h50_log_r2: f64,
    pub h_min_log_slope: f64,
    pub abs_delta_log_slope: f64,
    pub rad_min_log_slope: f64,
    pub psi_min_log_slope: f64,
    pub psi_over_sqrtp_log_slope: f64,
    pub bit17_psi_over_sqrtp: f64,
    pub bit8_psi_over_sqrtp: f64,
    pub prime_summaries: Vec<PrimeLiftSummary>,
    pub bit_summaries: Vec<BitRungSummary>,
}

fn build_small_primes(limit: usize) -> Vec<u64> {
    let mut is_p = vec![true; limit + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= limit {
        if is_p[i] {
            let mut j = i * i;
            while j <= limit {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=limit).filter(|&x| is_p[x]).map(|x| x as u64).collect()
}

/// Exact radical rad(|Delta|) and Dedekind psi(rad(|Delta|)) for |Delta| = 16 * abs_d_part.
fn rad_and_psi_of_delta(abs_d_part: u64, small_primes: &[u64]) -> (u64, u64) {
    // Delta = -16 * (4A^3 + 27B^2), so 2 always divides Delta.
    let mut n = abs_d_part;
    while n.is_multiple_of(2) {
        n /= 2;
    }
    let mut rad = 2u64;
    let mut psi = 3u64; // 2 + 1
    for &q in small_primes {
        if q == 2 {
            continue;
        }
        if q * q > n {
            break;
        }
        if n.is_multiple_of(q) {
            rad = rad.saturating_mul(q);
            psi = psi.saturating_mul(q + 1);
            while n.is_multiple_of(q) {
                n /= q;
            }
        }
    }
    if n > 1 {
        rad = rad.saturating_mul(n);
        psi = psi.saturating_mul(n + 1);
    }
    (rad, psi)
}

/// Precompute modular inverse table inv[x] = x^{-1} mod p for 1 <= x < p in O(p).
fn build_inv_table(p: u64) -> Vec<u32> {
    let pu = p as usize;
    let mut inv = vec![0u32; pu];
    inv[1] = 1;
    for i in 2..pu {
        let q = p / (i as u64);
        let r = (p % (i as u64)) as usize;
        inv[i] = (p - (q * (inv[r] as u64)) % p) as u32;
    }
    inv
}

/// Exact point count #E(F_p) for y^2 = x^3 + a x + b using precomputed Legendre table (O(p), zero mod_pow).
fn build_legendre_table(p: u64) -> Vec<i8> {
    let mut leg = vec![-1i8; p as usize];
    leg[0] = 0;
    for i in 1..=(p - 1) / 2 {
        let sq = ((i * i) % p) as usize;
        leg[sq] = 1;
    }
    leg
}

fn count_short_weierstrass_fp(a: u64, b: u64, p: u64, leg: &[i8]) -> u64 {
    let mut count = (p + 1) as i64;
    for x in 0..p {
        let x2 = (x * x) % p;
        let rhs = ((x2 * x) % p + (a * x) % p + b) % p;
        count += leg[rhs as usize] as i64;
    }
    count as u64
}

fn j_invariant_short_weierstrass_mod_p(a: u64, b: u64, p: u64, inv: &[u32]) -> Option<u64> {
    let a3 = (((a * a) % p) * a) % p;
    let b2 = (b * b) % p;
    let num = (4 * a3) % p;
    let den = (num + (27 * b2) % p) % p;
    if den == 0 {
        return None;
    }
    let j = ((((1728 % p) * num) % p) * (inv[den as usize] as u64)) % p;
    Some(j)
}

fn is_minimal_ab(a: i32, b: u32) -> bool {
    // Check primes q with q^4 <= |a| and q^6 <= b (for |a|<=300, b<=2000 only q=2,3 apply,
    // plus q=5 if a==0 and b divisible by 5^6=15625; checked generally up to q=5).
    const CHECK_Q: [(i32, u32); 3] = [(16, 64), (81, 729), (625, 15625)];
    for &(q4, q6) in &CHECK_Q {
        if a % q4 == 0 && b.is_multiple_of(q6) {
            return false;
        }
    }
    true
}

/// Enumerate all minimal curves in H(A,B) = max(4|A|^3, 27 B^2) <= h_max with B >= 0,
/// returning (total_minimal_curves, unique_j_curves_sorted_by_h).
fn enumerate_unique_j_box(h_max: u64, a_max: i32, b_max: u32) -> (usize, Vec<BoxCurve>) {
    let mut entries: Vec<(u64, BoxCurve)> = Vec::with_capacity(1_200_000);
    let mut total_minimal = 0usize;

    for a in -a_max..=a_max {
        let a_abs = a.unsigned_abs() as u64;
        let four_a3 = 4u64 * a_abs * a_abs * a_abs;
        if four_a3 > h_max {
            continue;
        }
        let a3_signed: i64 = (a as i64) * (a as i64) * (a as i64);
        let four_a3_signed: i64 = 4 * a3_signed;
        let a_neg_bit: u64 = if a < 0 { 1u64 << 62 } else { 0 };
        let a3_mag = a_abs * a_abs * a_abs; // <= 2.7e7 < 2^25

        for b in 0..=b_max {
            let b64 = b as u64;
            let b2 = b64 * b64; // <= 4e6 < 2^22
            let tw7_b2 = 27u64 * b2;
            if tw7_b2 > h_max {
                break;
            }
            if !is_minimal_ab(a, b) {
                continue;
            }
            let disc_part: i64 = four_a3_signed + (tw7_b2 as i64);
            if disc_part == 0 {
                continue;
            }
            total_minimal += 1;
            let h = four_a3.max(tw7_b2);

            // Exact canonical rational j-invariant key:
            // - A == 0 -> j = 0 (key = 0)
            // - B == 0 -> j = 1728 (key = 1)
            // - A != 0, B > 0 -> reduced ratio (sgn(A), |A|^3/g, B^2/g) uniquely determines j in Q!
            let key = if a == 0 {
                0u64
            } else if b == 0 {
                1u64
            } else {
                let g = gcd_u64(a3_mag, b2);
                let num_r = a3_mag / g;
                let den_r = b2 / g;
                (1u64 << 63) | a_neg_bit | (num_r << 28) | den_r
            };

            entries.push((
                key,
                BoxCurve {
                    h,
                    a,
                    abs_d_part: disc_part.unsigned_abs(),
                    d_neg: disc_part < 0,
                },
            ));
        }
    }

    // Deduplicate by exact rational j-invariant, retaining the minimum-height representative.
    entries.sort_unstable_by(|x, y| x.0.cmp(&y.0).then_with(|| x.1.h.cmp(&y.1.h)));
    let mut unique: Vec<BoxCurve> = Vec::with_capacity(entries.len());
    let mut prev_key = u64::MAX;
    for (key, curve) in entries {
        if key != prev_key {
            unique.push(curve);
            prev_key = key;
        }
    }
    unique.sort_unstable_by_key(|c| (c.h, c.abs_d_part));
    (total_minimal, unique)
}

fn select_primes(prime_bits: &[u32], primes_per_bit: usize, seed: u64) -> Vec<(u32, u64)> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::new();
    for &bits in prime_bits {
        let lo = (1u64 << (bits - 1)) + 1;
        let hi = (1u64 << bits) - 1;
        let span = (hi - lo) / 2;
        let mut chosen = Vec::new();
        while chosen.len() < primes_per_bit {
            let cand = lo + 2 * rng.gen_range(span);
            if cand > 3 && is_prime_u64(cand) && !chosen.contains(&cand) {
                chosen.push(cand);
            }
        }
        chosen.sort_unstable();
        for p in chosen {
            out.push((bits, p));
        }
    }
    out
}

fn select_prime_order_targets(
    p: u64,
    inv: &[u32],
    leg: &[i8],
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<u64> {
    let mut target_js = Vec::with_capacity(count);
    let mut attempts = 0usize;
    while target_js.len() < count && attempts < 200_000 {
        attempts += 1;
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        let Some(j) = j_invariant_short_weierstrass_mod_p(a, b, p, inv) else {
            continue;
        };
        if j == 0 || j == 1728 % p || target_js.contains(&j) {
            continue;
        }
        let ord = count_short_weierstrass_fp(a, b, p, leg);
        if is_prime_u64(ord) {
            target_js.push(j);
        }
    }
    assert_eq!(target_js.len(), count, "failed to find target prime-order curves for p={p}");
    target_js
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    height_box_max: u64,
    a_abs_max: i32,
    b_abs_max: u32,
    height_ladder: &[u64],
    prime_bits: &[u32],
    primes_per_bit: usize,
    targets_per_prime: usize,
    prime_seed: u64,
    target_seed: u64,
) -> Panel2Report {
    let (total_minimal_curves, unique_curves) =
        enumerate_unique_j_box(height_box_max, a_abs_max, b_abs_max);
    let small_primes = build_small_primes(100_000);
    let primes = select_primes(prime_bits, primes_per_bit, prime_seed);
    let mut target_rng = SplitMix64::new(target_seed);

    let mut prime_summaries = Vec::with_capacity(primes.len());
    let mut targets_total = 0usize;
    let mut targets_hit_total = 0usize;

    for &(bits, p) in &primes {
        let inv = build_inv_table(p);
        let leg = build_legendre_table(p);
        let target_js = select_prime_order_targets(p, &inv, &leg, targets_per_prime, &mut target_rng);
        let mut target_lookup = vec![u16::MAX; p as usize];
        for (idx, &tj) in target_js.iter().enumerate() {
            target_lookup[tj as usize] = idx as u16;
        }

        let mut seen = vec![false; p as usize];
        let mut covered = 0usize;
        let half_p = (p as usize).div_ceil(2);
        let mut h50 = 0u64;

        let mut min_h_hit: Vec<Option<BoxCurve>> = vec![None; targets_per_prime];
        let mut min_rad_hit: Vec<Option<(u64, u64, u64)>> = vec![None; targets_per_prime]; // (rad, psi, h)

        let mut ladder_idx = 0usize;
        let mut ladder_pts = Vec::with_capacity(height_ladder.len());

        let c1728 = 1728 % p;

        for (curve_idx, c) in unique_curves.iter().enumerate() {
            while ladder_idx < height_ladder.len() && c.h > height_ladder[ladder_idx] {
                ladder_pts.push(CoveragePoint {
                    h_max: height_ladder[ladder_idx],
                    unique_j_q: curve_idx,
                    covered_fp: covered,
                    coverage_frac: covered as f64 / p as f64,
                });
                ladder_idx += 1;
            }

            // Compute j mod p using O(1) inv table.
            let d_mod = c.abs_d_part % p;
            if d_mod == 0 {
                continue; // bad reduction at p
            }
            let den_mod = if c.d_neg { p - d_mod } else { d_mod };
            let a_mod = (c.a as i64).rem_euclid(p as i64) as u64;
            let a3_mod = (((a_mod * a_mod) % p) * a_mod) % p;
            let num_mod = (4 * a3_mod) % p;
            let j_mod = (((c1728 * num_mod) % p) * (inv[den_mod as usize] as u64)) % p;

            let j_u = j_mod as usize;
            if !seen[j_u] {
                seen[j_u] = true;
                covered += 1;
                if h50 == 0 && covered >= half_p {
                    h50 = c.h;
                }
            }

            let t_idx = target_lookup[j_u];
            if t_idx != u16::MAX {
                let ti = t_idx as usize;
                if min_h_hit[ti].is_none() {
                    min_h_hit[ti] = Some(*c);
                }
                let (rad, psi) = rad_and_psi_of_delta(c.abs_d_part, &small_primes);
                match min_rad_hit[ti] {
                    None => min_rad_hit[ti] = Some((rad, psi, c.h)),
                    Some((best_rad, _, _)) if rad < best_rad => {
                        min_rad_hit[ti] = Some((rad, psi, c.h));
                    }
                    _ => {}
                }
            }
        }

        while ladder_idx < height_ladder.len() {
            ladder_pts.push(CoveragePoint {
                h_max: height_ladder[ladder_idx],
                unique_j_q: unique_curves.len(),
                covered_fp: covered,
                coverage_frac: covered as f64 / p as f64,
            });
            ladder_idx += 1;
        }

        let mut h_mins = Vec::new();
        let mut delta_mins = Vec::new();
        let mut rad_min_hs = Vec::new();
        let mut psi_min_hs = Vec::new();
        let mut rad_min_overalls = Vec::new();
        let mut psi_min_overalls = Vec::new();

        for i in 0..targets_per_prime {
            targets_total += 1;
            if let (Some(ch), Some((r_best, psi_best, _))) = (min_h_hit[i], min_rad_hit[i]) {
                targets_hit_total += 1;
                let (r_h, psi_h) = rad_and_psi_of_delta(ch.abs_d_part, &small_primes);
                h_mins.push(ch.h as f64);
                delta_mins.push((16u128 * ch.abs_d_part as u128) as f64);
                rad_min_hs.push(r_h as f64);
                psi_min_hs.push(psi_h as f64);
                rad_min_overalls.push(r_best as f64);
                psi_min_overalls.push(psi_best as f64);
            }
        }

        let hits = h_mins.len();
        let mean = |v: &[f64]| if v.is_empty() { 0.0 } else { v.iter().sum::<f64>() / v.len() as f64 };
        let mut h_sorted = h_mins.clone();
        h_sorted.sort_by(|a, b| a.total_cmp(b));
        let median_h = if h_sorted.is_empty() {
            0.0
        } else {
            h_sorted[h_sorted.len() / 2]
        };

        let mean_psi_ov = mean(&psi_min_overalls);
        prime_summaries.push(PrimeLiftSummary {
            bits,
            p,
            h50,
            final_coverage_frac: covered as f64 / p as f64,
            targets_total: targets_per_prime,
            targets_hit: hits,
            mean_h_min: mean(&h_mins),
            median_h_min: median_h,
            mean_abs_delta_min_h: mean(&delta_mins),
            mean_rad_min_h: mean(&rad_min_hs),
            mean_psi_min_h: mean(&psi_min_hs),
            mean_rad_min_overall: mean(&rad_min_overalls),
            mean_psi_min_overall: mean_psi_ov,
            psi_min_overall_over_sqrtp: mean_psi_ov / (p as f64).sqrt(),
            coverage_ladder: ladder_pts,
        });
    }

    // Aggregate per-bit summaries and OLS log-log fits across all 30 primes.
    let mut bit_summaries = Vec::new();
    for &bits in prime_bits {
        let slice: Vec<&PrimeLiftSummary> =
            prime_summaries.iter().filter(|s| s.bits == bits).collect();
        let cnt = slice.len() as f64;
        let mean_p = slice.iter().map(|s| s.p as f64).sum::<f64>() / cnt;
        let mean_h50 = slice.iter().map(|s| s.h50 as f64).sum::<f64>() / cnt;
        let mean_h_min = slice.iter().map(|s| s.mean_h_min).sum::<f64>() / cnt;
        let mean_abs_delta = slice.iter().map(|s| s.mean_abs_delta_min_h).sum::<f64>() / cnt;
        let mean_rad = slice.iter().map(|s| s.mean_rad_min_overall).sum::<f64>() / cnt;
        let mean_psi = slice.iter().map(|s| s.mean_psi_min_overall).sum::<f64>() / cnt;
        let psi_over_sqrtp = slice
            .iter()
            .map(|s| s.psi_min_overall_over_sqrtp)
            .sum::<f64>()
            / cnt;
        bit_summaries.push(BitRungSummary {
            bits,
            mean_p,
            mean_h50,
            mean_h_min,
            mean_abs_delta_min_h: mean_abs_delta,
            mean_rad_min_overall: mean_rad,
            mean_psi_min_overall: mean_psi,
            psi_over_sqrtp,
        });
    }

    let log_p: Vec<f64> = prime_summaries.iter().map(|s| (s.p as f64).ln()).collect();
    let log_h50: Vec<f64> = prime_summaries.iter().map(|s| (s.h50 as f64).ln()).collect();
    let log_hmin: Vec<f64> = prime_summaries.iter().map(|s| s.mean_h_min.ln()).collect();
    let log_delta: Vec<f64> = prime_summaries
        .iter()
        .map(|s| s.mean_abs_delta_min_h.ln())
        .collect();
    let log_rad: Vec<f64> = prime_summaries
        .iter()
        .map(|s| s.mean_rad_min_overall.ln())
        .collect();
    let log_psi: Vec<f64> = prime_summaries
        .iter()
        .map(|s| s.mean_psi_min_overall.ln())
        .collect();
    let log_ratio: Vec<f64> = prime_summaries
        .iter()
        .map(|s| s.psi_min_overall_over_sqrtp.ln())
        .collect();

    let (h50_log_slope, _, h50_log_r2) = ols_fit(&log_p, &log_h50);
    let (h_min_log_slope, _, _) = ols_fit(&log_p, &log_hmin);
    let (abs_delta_log_slope, _, _) = ols_fit(&log_p, &log_delta);
    let (rad_min_log_slope, _, _) = ols_fit(&log_p, &log_rad);
    let (psi_min_log_slope, _, _) = ols_fit(&log_p, &log_psi);
    let (psi_over_sqrtp_log_slope, _, _) = ols_fit(&log_p, &log_ratio);

    let bit8_psi_over_sqrtp = bit_summaries
        .first()
        .map(|b| b.psi_over_sqrtp)
        .unwrap_or(0.0);
    let bit17_psi_over_sqrtp = bit_summaries
        .last()
        .map(|b| b.psi_over_sqrtp)
        .unwrap_or(0.0);

    Panel2Report {
        height_box_max,
        total_minimal_curves,
        total_unique_j_q: unique_curves.len(),
        primes_total: primes.len(),
        targets_total,
        targets_hit_total,
        h50_log_slope,
        h50_log_r2,
        h_min_log_slope,
        abs_delta_log_slope,
        rad_min_log_slope,
        psi_min_log_slope,
        psi_over_sqrtp_log_slope,
        bit17_psi_over_sqrtp,
        bit8_psi_over_sqrtp,
        prime_summaries,
        bit_summaries,
    }
}
