#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use crate::math::{
    gcd_u64, is_prime_u64, isqrt_u128, isqrt_u64, legendre, mod_add, mod_inv, mod_mul, mod_pow,
    mod_sub, ols_log2_scaling, periodicity_metrics, pollard_rho_w, poly_roots_mod_p, primes_up_to,
    random_prime_bits, sqrt_mod_p, EcCurve, OlsFit, Point, SplitMix64,
};

fn is_smooth_u128(mut v: u128, primes: &[u64]) -> bool {
    if v == 0 {
        return false;
    }
    for &p in primes {
        let p128 = p as u128;
        while v.is_multiple_of(p128) {
            v /= p128;
        }
        if v == 1 {
            return true;
        }
    }
    v == 1
}

/// Factorize `val` over factor base `fb` (where fb[0] = -1 sign bit handled separately).
/// Returns Some(exponents) if completely smooth over `fb`.
fn factor_over_fb(val: i128, fb_primes: &[u64]) -> Option<(bool, Vec<u32>)> {
    if val == 0 {
        return None;
    }
    let neg = val < 0;
    let mut rem = val.unsigned_abs();
    let mut exps = vec![0u32; fb_primes.len()];
    for (idx, &p) in fb_primes.iter().enumerate() {
        let p128 = p as u128;
        while rem.is_multiple_of(p128) {
            rem /= p128;
            exps[idx] += 1;
        }
        if rem == 1 {
            return Some((neg, exps));
        }
    }
    if rem == 1 {
        Some((neg, exps))
    } else {
        None
    }
}

/// Live QS / multi-multiplier MPQS factoring of a semiprime N using F_2 Gaussian elimination.
fn factor_semiprime_mpqs(n: u64, b_fact: u64, m_fact: i64) -> (Option<u64>, usize, usize) {
    let all_primes = primes_up_to(b_fact);
    let fb: Vec<u64> = all_primes
        .into_iter()
        .filter(|&p| p == 2 || legendre(n % p, p) == 1)
        .collect();
    let ncols = fb.len() + 1; // col 0 = sign (-1), col i+1 = fb[i]
    let target_rels = ncols + 24;

    struct Rel {
        x_mod_n: u64,
        neg: bool,
        exps: Vec<u32>,
    }

    let mut rels: Vec<Rel> = Vec::with_capacity(target_rels);
    let mut seen_x: HashSet<u64> = HashSet::new();
    let n128 = n as u128;

    for k in 1u64..=64 {
        if rels.len() >= target_rels {
            break;
        }
        let kn = (k as u128) * n128;
        let s = (isqrt_u128(kn) + 1) as i128;
        let len = (2 * m_fact + 1) as usize;
        let mut log_sieve = vec![0.0f32; len];

        for &p in &fb {
            let kn_mod_p = (kn % p as u128) as u64;
            let lp = (p as f32).ln();
            let s_mod_p = (s.rem_euclid(p as i128)) as u64;
            if p == 2 {
                let r = (kn_mod_p ^ s_mod_p) & 1;
                let mut t = -m_fact + ((r as i64 - (-m_fact)).rem_euclid(2));
                while t <= m_fact {
                    log_sieve[(t + m_fact) as usize] += lp;
                    t += 2;
                }
            } else if let Some(root) = sqrt_mod_p(kn_mod_p, p) {
                let r1 = mod_sub(root, s_mod_p, p);
                let r2 = mod_sub(mod_sub(0, root, p), s_mod_p, p);
                let roots = if r1 == r2 { vec![r1] } else { vec![r1, r2] };
                for r in roots {
                    let p_i = p as i64;
                    let mut t = -m_fact + ((r as i64 - (-m_fact)).rem_euclid(p_i));
                    while t <= m_fact {
                        log_sieve[(t + m_fact) as usize] += lp;
                        t += p_i;
                    }
                }
            }
        }

        // Approximate threshold for candidate smoothness
        let max_q = (2.0 * (s as f64) * (m_fact as f64) + (m_fact as f64).powi(2)).max(2.0);
        let thresh = (max_q.ln() as f32) * 0.52;

        for (idx, &ls_val) in log_sieve.iter().enumerate() {
            if ls_val < thresh {
                continue;
            }
            let t = idx as i64 - m_fact;
            let x_val = s + (t as i128);
            let q_val = x_val * x_val - (kn as i128);
            if q_val == 0 {
                continue;
            }
            if let Some((neg, exps)) = factor_over_fb(q_val, &fb) {
                let x_mod_n = (x_val.rem_euclid(n as i128)) as u64;
                if seen_x.insert(x_mod_n) {
                    rels.push(Rel { x_mod_n, neg, exps });
                    if rels.len() >= target_rels {
                        break;
                    }
                }
            }
        }
    }

    let nrels = rels.len();
    if nrels <= ncols {
        return (None, fb.len(), nrels);
    }

    // F_2 Gaussian elimination on rows = relations, tracking combinations via bitsets
    let mat_words = ncols.div_ceil(64);
    let comb_words = nrels.div_ceil(64);
    let mut mat = vec![vec![0u64; mat_words]; nrels];
    let mut comb = vec![vec![0u64; comb_words]; nrels];
    for (r, rel) in rels.iter().enumerate() {
        if rel.neg {
            mat[r][0] |= 1;
        }
        for (j, &e) in rel.exps.iter().enumerate() {
            if e & 1 == 1 {
                let col = j + 1;
                mat[r][col / 64] |= 1u64 << (col % 64);
            }
        }
        comb[r][r / 64] |= 1u64 << (r % 64);
    }

    let mut pivot_for_col: Vec<Option<usize>> = vec![None; ncols];
    let mut null_vecs: Vec<Vec<u64>> = Vec::new();

    for r in 0..nrels {
        let mut row = mat[r].clone();
        let mut cvec = comb[r].clone();
        let mut piv_col = None;
        for col in 0..ncols {
            if (row[col / 64] >> (col % 64)) & 1 == 1 {
                if let Some(pr) = pivot_for_col[col] {
                    for w in 0..mat_words {
                        row[w] ^= mat[pr][w];
                    }
                    for w in 0..comb_words {
                        cvec[w] ^= comb[pr][w];
                    }
                } else {
                    piv_col = Some(col);
                    break;
                }
            }
        }
        if let Some(col) = piv_col {
            mat[r] = row;
            comb[r] = cvec;
            pivot_for_col[col] = Some(r);
        } else {
            null_vecs.push(cvec);
        }
    }

    for nv in &null_vecs {
        let mut x_prod = 1u64;
        let mut exp_sum = vec![0u64; fb.len()];
        let mut sign_cnt = 0u64;
        let mut used = 0usize;
        for r in 0..nrels {
            if (nv[r / 64] >> (r % 64)) & 1 == 1 {
                used += 1;
                x_prod = mod_mul(x_prod, rels[r].x_mod_n, n);
                if rels[r].neg {
                    sign_cnt += 1;
                }
                for (j, &e) in rels[r].exps.iter().enumerate() {
                    exp_sum[j] += e as u64;
                }
            }
        }
        if used == 0 || !sign_cnt.is_multiple_of(2) {
            continue;
        }
        let mut y_prod = 1u64;
        for (j, &es) in exp_sum.iter().enumerate() {
            debug_assert_eq!(es % 2, 0);
            if es > 0 {
                y_prod = mod_mul(y_prod, mod_pow(fb[j] % n, es / 2, n), n);
            }
        }
        debug_assert_eq!(mod_mul(x_prod, x_prod, n), mod_mul(y_prod, y_prod, n));
        let diff = x_prod.abs_diff(y_prod);
        let d = gcd_u64(diff, n);
        if d > 1 && d < n {
            debug_assert_eq!(n % d, 0);
            return (Some(d), fb.len(), nrels);
        }
    }

    (None, fb.len(), nrels)
}

#[derive(Clone, Debug)]
pub struct MpqsRecord {
    pub bits: u32,
    pub n: u64,
    pub p1: u64,
    pub p2: u64,
    pub periodicity_checks: u64,
    pub periodicity_mismatches: u64,
    pub max_q_over_n: f64,
    pub mean_log2_q_over_log2_n: f64,
    pub norm_bound_verified: bool,
    pub q_smooth_count: u64,
    pub q_total_count: u64,
    pub rand_smooth_count: u64,
    pub rand_total_count: u64,
    pub smoothness_enrichment: f64,
    pub max_div_dft_amp: f64,
    pub max_div_chi2_z: f64,
    pub max_smooth_chi2_z: f64,
    pub factored: bool,
    pub factor_found: u64,
    pub fb_size: usize,
    pub relations_collected: usize,
}

#[derive(Clone, Debug)]
pub struct MpqsSummary {
    pub total_semiprimes: usize,
    pub total_periodicity_checks: u64,
    pub total_periodicity_mismatches: u64,
    pub all_norm_bounds_verified: bool,
    pub factored_24_36b: usize,
    pub total_24_36b: usize,
    pub factored_all: usize,
    pub mean_enrichment_32_40b: f64,
    pub min_enrichment_32_40b: f64,
    pub max_enrichment_all: f64,
    pub min_div_dft_amp: f64,
    pub min_div_chi2_z: f64,
    pub records: Vec<MpqsRecord>,
}

pub struct MpqsConfig {
    pub bit_lengths: Vec<u32>,
    pub semiprimes_per_bit: usize,
    pub smooth_prime_bounds: Vec<u64>,
    pub smooth_half_widths: Vec<i64>,
    pub smooth_multipliers: u64,
    pub smooth_random_samples: usize,
    pub factor_prime_bounds: Vec<u64>,
    pub factor_half_widths: Vec<i64>,
    pub periodicity_primes: Vec<usize>,
    pub periodicity_window: usize,
    pub seed_semiprimes: u64,
    pub seed_rand_int: u64,
}

pub fn run_panel2a_mpqs(cfg: &MpqsConfig) -> MpqsSummary {
    let mut rng_sp = SplitMix64::new(cfg.seed_semiprimes);
    let mut rng_ri = SplitMix64::new(cfg.seed_rand_int);
    let mut records = Vec::new();

    for (b_idx, &bits) in cfg.bit_lengths.iter().enumerate() {
        let half = bits / 2;
        let b_sm = cfg.smooth_prime_bounds[b_idx];
        let m_sm = cfg.smooth_half_widths[b_idx];
        let b_fact = cfg.factor_prime_bounds[b_idx];
        let m_fact = cfg.factor_half_widths[b_idx];
        let sm_primes = primes_up_to(b_sm);
        let fact_primes = primes_up_to(b_fact);

        for _ in 0..cfg.semiprimes_per_bit {
            let p1 = random_prime_bits(&mut rng_sp, half);
            let mut p2 = random_prime_bits(&mut rng_sp, bits - half);
            while p2 == p1 {
                p2 = random_prime_bits(&mut rng_sp, bits - half);
            }
            let n = p1 * p2;
            let s = (isqrt_u64(n) + 1) as i128;

            // 1. Exact ell-periodicity verification across all QR primes ell <= b_fact
            let mut per_checks = 0u64;
            let mut per_mismatch = 0u64;
            for &ell in &fact_primes {
                if ell > 2 && legendre(n % ell, ell) != 1 {
                    continue;
                }
                let ell_i = ell as i128;
                // Check Q(t + k*ell) == Q(t) (mod ell) and exact root-progression divisibility
                let s_mod = s.rem_euclid(ell_i) as u64;
                let roots: Vec<u64> = if ell == 2 {
                    vec![((n & 1) ^ s_mod) & 1]
                } else {
                    let r = sqrt_mod_p(n % ell, ell).expect("QR");
                    let r1 = mod_sub(r, s_mod, ell);
                    let r2 = mod_sub(mod_sub(0, r, ell), s_mod, ell);
                    if r1 == r2 { vec![r1] } else { vec![r1, r2] }
                };
                for t in -32i128..=32i128 {
                    let q0 = (s + t) * (s + t) - (n as i128);
                    let q1 = (s + t + 3 * ell_i) * (s + t + 3 * ell_i) - (n as i128);
                    let r0 = q0.rem_euclid(ell_i);
                    let r1 = q1.rem_euclid(ell_i);
                    let t_mod = t.rem_euclid(ell_i) as u64;
                    let expected_div = roots.contains(&t_mod);
                    let actual_div = r0 == 0;
                    per_checks += 1;
                    if r0 != r1 || expected_div != actual_div {
                        per_mismatch += 1;
                    }
                }
            }

            // 2. Norm compression + B_smooth enrichment via Q_k(t) = (s_k + t)^2 - k*N
            let mut max_q_over_n = 0.0f64;
            let mut log2_q_sum = 0.0f64;
            let mut norm_bound_ok = true;
            let mut q_smooth = 0u64;
            let mut q_total = 0u64;
            for k in 1..=cfg.smooth_multipliers {
                let kn = (k as u128) * (n as u128);
                let sk = (isqrt_u128(kn) + 1) as i128;
                for t in -m_sm..=m_sm {
                    let ti = t as i128;
                    let qv = (sk + ti) * (sk + ti) - (kn as i128);
                    let qa = qv.unsigned_abs();
                    if k == 1 {
                        let bound = (2 * sk * ti.abs() + ti * ti + 2 * sk) as u128;
                        if qa > bound {
                            norm_bound_ok = false;
                        }
                        let ratio = qa as f64 / n as f64;
                        if ratio > max_q_over_n {
                            max_q_over_n = ratio;
                        }
                        log2_q_sum += (qa.max(1) as f64).log2();
                    }
                    if is_smooth_u128(qa, &sm_primes) {
                        q_smooth += 1;
                    }
                    q_total += 1;
                }
            }
            let mean_log2_ratio =
                (log2_q_sum / ((2 * m_sm + 1) as f64)) / (n as f64).log2();

            let mut rand_smooth = 0u64;
            for _ in 0..cfg.smooth_random_samples {
                let u = rng_ri.gen_range_inclusive(1, n - 1) as u128;
                if is_smooth_u128(u, &sm_primes) {
                    rand_smooth += 1;
                }
            }
            let q_rate = q_smooth as f64 / q_total as f64;
            let r_rate = rand_smooth as f64 / cfg.smooth_random_samples as f64;
            let enrich = q_rate / r_rate.max(1e-12);

            // 3. Periodicity positive control on Q(t) over t in [0..periodicity_window)
            let w_len = cfg.periodicity_window;
            let mut smooth_seq = vec![0u8; w_len];
            let mut max_div_dft = 0.0f64;
            let mut max_div_z = 0.0f64;
            let mut max_sm_z = f64::NEG_INFINITY;
            for (t, slot) in smooth_seq.iter_mut().enumerate() {
                let ti = t as i128;
                let qa = ((s + ti) * (s + ti) - (n as i128)).unsigned_abs();
                if is_smooth_u128(qa, &fact_primes) {
                    *slot = 1;
                }
            }
            for &ell in &cfg.periodicity_primes {
                let ell_u = ell as u64;
                if legendre(n % ell_u, ell_u) == 1 {
                    let mut div_seq = vec![0u8; w_len];
                    for (t, slot) in div_seq.iter_mut().enumerate() {
                        let ti = t as i128;
                        let qv = (s + ti) * (s + ti) - (n as i128);
                        if qv.rem_euclid(ell as i128) == 0 {
                            *slot = 1;
                        }
                    }
                    let dm = periodicity_metrics(&div_seq, ell);
                    if dm.dft_max_amp > max_div_dft {
                        max_div_dft = dm.dft_max_amp;
                    }
                    if dm.chi2_z > max_div_z {
                        max_div_z = dm.chi2_z;
                    }
                    let sm_m = periodicity_metrics(&smooth_seq, ell);
                    if sm_m.chi2_z > max_sm_z {
                        max_sm_z = sm_m.chi2_z;
                    }
                }
            }
            if max_sm_z == f64::NEG_INFINITY {
                max_sm_z = 0.0;
            }

            // 4. Live end-to-end factorization via F_2 Gaussian elimination
            let (fac_opt, fb_sz, rels_cnt) = factor_semiprime_mpqs(n, b_fact, m_fact);
            let (factored, factor_found) = match fac_opt {
                Some(d) if d > 1 && d < n && n.is_multiple_of(d) => (true, d),
                _ => (false, 0),
            };

            records.push(MpqsRecord {
                bits,
                n,
                p1,
                p2,
                periodicity_checks: per_checks,
                periodicity_mismatches: per_mismatch,
                max_q_over_n,
                mean_log2_q_over_log2_n: mean_log2_ratio,
                norm_bound_verified: norm_bound_ok,
                q_smooth_count: q_smooth,
                q_total_count: q_total,
                rand_smooth_count: rand_smooth,
                rand_total_count: cfg.smooth_random_samples as u64,
                smoothness_enrichment: enrich,
                max_div_dft_amp: max_div_dft,
                max_div_chi2_z: max_div_z,
                max_smooth_chi2_z: max_sm_z,
                factored,
                factor_found,
                fb_size: fb_sz,
                relations_collected: rels_cnt,
            });
        }
    }

    let tot_per: u64 = records.iter().map(|r| r.periodicity_checks).sum();
    let tot_mis: u64 = records.iter().map(|r| r.periodicity_mismatches).sum();
    let all_nb = records.iter().all(|r| r.norm_bound_verified);
    let r_24_36: Vec<&MpqsRecord> = records.iter().filter(|r| r.bits <= 36).collect();
    let fac_24_36 = r_24_36.iter().filter(|r| r.factored).count();
    let fac_all = records.iter().filter(|r| r.factored).count();
    let r_32_40: Vec<f64> = records
        .iter()
        .filter(|r| r.bits >= 32)
        .map(|r| r.smoothness_enrichment)
        .collect();
    let mean_enr_32_40 = r_32_40.iter().sum::<f64>() / r_32_40.len().max(1) as f64;
    let min_enr_32_40 = r_32_40.iter().copied().fold(f64::INFINITY, f64::min);
    let max_enr_all = records
        .iter()
        .map(|r| r.smoothness_enrichment)
        .fold(0.0f64, f64::max);
    let min_div_dft = records
        .iter()
        .map(|r| r.max_div_dft_amp)
        .filter(|&v| v > 0.0)
        .fold(f64::INFINITY, f64::min);
    let min_div_z = records
        .iter()
        .map(|r| r.max_div_chi2_z)
        .filter(|&v| v > 0.0)
        .fold(f64::INFINITY, f64::min);

    MpqsSummary {
        total_semiprimes: records.len(),
        total_periodicity_checks: tot_per,
        total_periodicity_mismatches: tot_mis,
        all_norm_bounds_verified: all_nb,
        factored_24_36b: fac_24_36,
        total_24_36b: r_24_36.len(),
        factored_all: fac_all,
        mean_enrichment_32_40b: mean_enr_32_40,
        min_enrichment_32_40b: min_enr_32_40,
        max_enrichment_all: max_enr_all,
        min_div_dft_amp: min_div_dft,
        min_div_chi2_z: min_div_z,
        records,
    }
}

/// Build S2 = { +/- F[i] +/- F[j] : 0 <= i <= j < B }.
fn build_s2_set(curve: &EcCurve, fb: &[Point]) -> HashSet<Point> {
    let b = fb.len();
    let mut s2 = HashSet::with_capacity(2 * b * b);
    let neg_fb: Vec<Point> = fb.iter().map(|&pt| curve.neg(pt)).collect();
    for i in 0..b {
        for j in i..b {
            s2.insert(curve.add(fb[i], fb[j]));
            s2.insert(curve.add(fb[i], neg_fb[j]));
            s2.insert(curve.add(neg_fb[i], fb[j]));
            s2.insert(curve.add(neg_fb[i], neg_fb[j]));
        }
    }
    s2
}

/// Check if R decomposes as +/- F[i] +/- F[j] +/- F[k] using S2(F_3).
fn in_s3(curve: &EcCurve, pt: Point, fb3: &[Point], neg_fb3: &[Point], s2_3: &HashSet<Point>) -> bool {
    for k in 0..fb3.len() {
        if s2_3.contains(&curve.add(pt, fb3[k])) || s2_3.contains(&curve.add(pt, neg_fb3[k])) {
            return true;
        }
    }
    false
}

/// E2E 2-point known-log factor-base sieve solver: B = ceil(N^(1/4)).
/// Builds F = { [a_i]P }, S2 = { +/- F_i +/- F_j }, and sieves Q + [t]P in S2.
fn solve_sieve_2pt_mitm(
    curve: &EcCurve,
    gen: Point,
    target: Point,
    order: u64,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    let b = ((order as f64).powf(0.25).ceil() as usize).max(4);
    let mut ops = 0u64;
    let mut fb_pts = Vec::with_capacity(b);
    let mut fb_logs = Vec::with_capacity(b);
    for _ in 0..b {
        let a = rng.gen_range_inclusive(1, order - 1);
        let pt = curve.mul(a, gen);
        ops += 2;
        fb_pts.push(pt);
        fb_logs.push(a);
    }
    let neg_pts: Vec<Point> = fb_pts.iter().map(|&p| curve.neg(p)).collect();
    let mut s2: HashMap<Point, u64> = HashMap::with_capacity(2 * b * b);
    for i in 0..b {
        let li = fb_logs[i];
        let nli = mod_sub(0, li, order);
        for j in i..b {
            let lj = fb_logs[j];
            let nlj = mod_sub(0, lj, order);
            let p_pp = curve.add(fb_pts[i], fb_pts[j]);
            s2.entry(p_pp).or_insert(mod_add(li, lj, order));
            let p_pm = curve.add(fb_pts[i], neg_pts[j]);
            s2.entry(p_pm).or_insert(mod_add(li, nlj, order));
            let p_mp = curve.add(neg_pts[i], fb_pts[j]);
            s2.entry(p_mp).or_insert(mod_add(nli, lj, order));
            let p_mm = curve.add(neg_pts[i], neg_pts[j]);
            s2.entry(p_mm).or_insert(mod_add(nli, nlj, order));
            ops += 4;
        }
    }
    // Sieve Q + [t]P
    let mut cur = target;
    let mut t = 0u64;
    loop {
        if let Some(&s_log) = s2.get(&cur) {
            let x_rec = mod_sub(s_log, t, order);
            if curve.mul(x_rec, gen) == target {
                return (x_rec, ops);
            }
        }
        cur = curve.add(cur, gen);
        ops += 1;
        t = (t + 1) % order;
    }
}

/// E2E 3-point IC-style factor-base decomposition solver: B = ceil(0.65 * N^(1/3)).
/// Builds S2 of size ~2*B^2 ~ Theta(N^(2/3)), then sieves Q + [t]P +/- F_k in S2.
fn solve_sieve_3pt_ic(
    curve: &EcCurve,
    gen: Point,
    target: Point,
    order: u64,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    let b = ((0.65 * (order as f64).cbrt()).ceil() as usize).max(6);
    let mut ops = 0u64;
    let mut fb_pts = Vec::with_capacity(b);
    let mut fb_logs = Vec::with_capacity(b);
    for _ in 0..b {
        let a = rng.gen_range_inclusive(1, order - 1);
        let pt = curve.mul(a, gen);
        ops += 2;
        fb_pts.push(pt);
        fb_logs.push(a);
    }
    let neg_pts: Vec<Point> = fb_pts.iter().map(|&p| curve.neg(p)).collect();
    let mut s2: HashMap<Point, u64> = HashMap::with_capacity(2 * b * b);
    for i in 0..b {
        let li = fb_logs[i];
        let nli = mod_sub(0, li, order);
        for j in i..b {
            let lj = fb_logs[j];
            let nlj = mod_sub(0, lj, order);
            s2.entry(curve.add(fb_pts[i], fb_pts[j]))
                .or_insert(mod_add(li, lj, order));
            s2.entry(curve.add(fb_pts[i], neg_pts[j]))
                .or_insert(mod_add(li, nlj, order));
            s2.entry(curve.add(neg_pts[i], fb_pts[j]))
                .or_insert(mod_add(nli, lj, order));
            s2.entry(curve.add(neg_pts[i], neg_pts[j]))
                .or_insert(mod_add(nli, nlj, order));
            ops += 4;
        }
    }
    let mut cur = target;
    let mut t = 0u64;
    loop {
        for k in 0..b {
            let p_plus = curve.add(cur, fb_pts[k]);
            ops += 1;
            if let Some(&s_log) = s2.get(&p_plus) {
                let x_rec = mod_sub(mod_sub(s_log, fb_logs[k], order), t, order);
                if curve.mul(x_rec, gen) == target {
                    return (x_rec, ops);
                }
            }
            let p_minus = curve.add(cur, neg_pts[k]);
            ops += 1;
            if let Some(&s_log) = s2.get(&p_minus) {
                let x_rec = mod_sub(mod_add(s_log, fb_logs[k], order), t, order);
                if curve.mul(x_rec, gen) == target {
                    return (x_rec, ops);
                }
            }
        }
        cur = curve.add(cur, gen);
        ops += 1;
        t = (t + 1) % order;
    }
}

#[derive(Clone, Debug)]
pub struct FamilyCurveStats {
    pub on_curve_pts: u64,
    pub hit_2pt: u64,
    pub hit_3pt: u64,
    pub rate_2pt: f64,
    pub rate_3pt: f64,
    pub max_dft_2pt: f64,
    pub max_chi2_z_2pt: f64,
    pub max_dft_3pt: f64,
    pub max_chi2_z_3pt: f64,
    pub per_ell_z_2pt: Vec<f64>,
    pub per_ell_z_3pt: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct Panel2CurveRecord {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub b2_size: usize,
    pub b3_size: usize,
    pub deg1: FamilyCurveStats,
    pub deg2: FamilyCurveStats,
    pub deg3: FamilyCurveStats,
    pub cut2: FamilyCurveStats,
    pub cut2_full_4pt_bezout_checks: u64,
    pub cut2_full_4pt_bezout_ok: u64,
    pub cut2_full_4pt_in_fb2: u64,
    pub null_rate_2pt: f64,
    pub null_rate_3pt: f64,
    pub rho_mean_ops: f64,
    pub rho_mean_s: f64,
    pub rho_wall_ms: f64,
    pub sieve2_mean_ops: f64,
    pub sieve2_mean_s: f64,
    pub sieve2_wall_ms: f64,
    pub sieve3_mean_ops: f64,
    pub sieve3_mean_s: f64,
    pub sieve3_wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct FamilyAggregate {
    pub name: String,
    pub total_on_curve: u64,
    pub total_hit_2pt: u64,
    pub total_hit_3pt: u64,
    pub pooled_rate_2pt: f64,
    pub pooled_rate_3pt: f64,
    pub ratio_2pt_vs_null: f64,
    pub ratio_3pt_vs_null: f64,
    pub z_2pt_vs_null: f64,
    pub z_3pt_vs_null: f64,
    pub max_dft_2pt: f64,
    pub max_chi2_z_2pt: f64,
    pub max_dft_3pt: f64,
    pub max_chi2_z_3pt: f64,
    pub mean_chi2_z_2pt: f64,
    pub max_pooled_ell_z: f64,
}

#[derive(Clone, Debug)]
pub struct E2eMethodSummary {
    pub name: String,
    pub total_solves: usize,
    pub verified_solves: usize,
    pub total_restarts: u64,
    pub mean_s_all: f64,
    pub mean_s_18b: f64,
    pub total_wall_ms: f64,
    pub ols_ops: OlsFit,
}

#[derive(Clone, Debug)]
pub struct Panel2EllipticSummary {
    pub total_curves: usize,
    pub null_pooled_rate_2pt: f64,
    pub null_pooled_rate_3pt: f64,
    pub families: Vec<FamilyAggregate>,
    pub overall_max_dft: f64,
    pub overall_max_chi2_z: f64,
    pub overall_max_pooled_ell_z: f64,
    pub total_cut_4pt_bezout_checks: u64,
    pub total_cut_4pt_bezout_ok: u64,
    pub total_cut_4pt_in_fb2: u64,
    pub e2e_rho: E2eMethodSummary,
    pub e2e_sieve2: E2eMethodSummary,
    pub e2e_sieve3: E2eMethodSummary,
    pub curves: Vec<Panel2CurveRecord>,
}

pub struct Panel2EllipticConfig {
    pub bit_schedule: Vec<u32>,
    pub sieve_length: usize,
    pub b2_sqrt_scale: f64,
    pub b3_cbrt_scale: f64,
    pub random_null_replicates: usize,
    pub periodicity_primes: Vec<usize>,
    pub e2e_targets_per_curve: usize,
    pub rho_walk_width: usize,
    pub seed_curve_gen: u64,
    pub seed_poly_coeffs: u64,
    pub seed_random_targets: u64,
    pub seed_e2e_targets: u64,
    pub seed_rho_walks: u64,
}

struct SieveEvalCtx<'a> {
    curve: &'a EcCurve,
    sieve_len: usize,
    s2: &'a HashSet<Point>,
    fb3: &'a [Point],
    neg_fb3: &'a [Point],
    s2_3: &'a HashSet<Point>,
    periodicity_primes: &'a [usize],
}

fn eval_x_sieve_family<F>(ctx: &SieveEvalCtx<'_>, mut gen_x: F) -> FamilyCurveStats
where
    F: FnMut(u64) -> u64,
{
    let mut seq2 = vec![0u8; ctx.sieve_len];
    let mut seq3 = vec![0u8; ctx.sieve_len];
    let mut on_cnt = 0u64;
    let mut h2 = 0u64;
    let mut h3 = 0u64;
    for t in 0..ctx.sieve_len {
        let x = gen_x((t + 1) as u64);
        if let Some(pt) = ctx.curve.lift_x(x) {
            on_cnt += 1;
            if ctx.s2.contains(&pt) {
                h2 += 1;
                seq2[t] = 1;
            }
            if in_s3(ctx.curve, pt, ctx.fb3, ctx.neg_fb3, ctx.s2_3) {
                h3 += 1;
                seq3[t] = 1;
            }
        }
    }
    let mut max_dft2 = 0.0f64;
    let mut max_z2 = f64::NEG_INFINITY;
    let mut max_dft3 = 0.0f64;
    let mut max_z3 = f64::NEG_INFINITY;
    let mut per_ell_z_2pt = Vec::with_capacity(ctx.periodicity_primes.len());
    let mut per_ell_z_3pt = Vec::with_capacity(ctx.periodicity_primes.len());
    for &ell in ctx.periodicity_primes {
        let m2 = periodicity_metrics(&seq2, ell);
        per_ell_z_2pt.push(m2.chi2_z);
        if m2.dft_max_amp > max_dft2 {
            max_dft2 = m2.dft_max_amp;
        }
        if m2.chi2_z > max_z2 {
            max_z2 = m2.chi2_z;
        }
        let m3 = periodicity_metrics(&seq3, ell);
        per_ell_z_3pt.push(m3.chi2_z);
        if m3.dft_max_amp > max_dft3 {
            max_dft3 = m3.dft_max_amp;
        }
        if m3.chi2_z > max_z3 {
            max_z3 = m3.chi2_z;
        }
    }
    FamilyCurveStats {
        on_curve_pts: on_cnt,
        hit_2pt: h2,
        hit_3pt: h3,
        rate_2pt: if on_cnt > 0 { h2 as f64 / on_cnt as f64 } else { 0.0 },
        rate_3pt: if on_cnt > 0 { h3 as f64 / on_cnt as f64 } else { 0.0 },
        max_dft_2pt: max_dft2,
        max_chi2_z_2pt: max_z2,
        max_dft_3pt: max_dft3,
        max_chi2_z_3pt: max_z3,
        per_ell_z_2pt,
        per_ell_z_3pt,
    }
}

pub fn run_panel2b_elliptic(cfg: &Panel2EllipticConfig) -> Panel2EllipticSummary {
    let mut rng_curve = SplitMix64::new(cfg.seed_curve_gen);
    let mut rng_poly = SplitMix64::new(cfg.seed_poly_coeffs);
    let mut rng_null = SplitMix64::new(cfg.seed_random_targets);
    let mut rng_e2e = SplitMix64::new(cfg.seed_e2e_targets);
    let mut rng_rho = SplitMix64::new(cfg.seed_rho_walks);

    let mut used_primes: HashSet<u64> = HashSet::new();
    let mut records = Vec::with_capacity(cfg.bit_schedule.len());

    let mut null_tot_pts = 0u64;
    let mut null_tot_h2 = 0u64;
    let mut null_tot_h3 = 0u64;

    let mut rho_log_ns = Vec::new();
    let mut rho_log_ops = Vec::new();
    let mut s2_log_ns = Vec::new();
    let mut s2_log_ops = Vec::new();
    let mut s3_log_ns = Vec::new();
    let mut s3_log_ops = Vec::new();

    let mut rho_verified = 0usize;
    let mut rho_restarts = 0u64;
    let mut rho_s_all = Vec::new();
    let mut rho_s_18 = Vec::new();
    let mut rho_wall_tot = 0.0f64;

    let mut s2_verified = 0usize;
    let mut s2_s_all = Vec::new();
    let mut s2_s_18 = Vec::new();
    let mut s2_wall_tot = 0.0f64;

    let mut s3_verified = 0usize;
    let mut s3_s_all = Vec::new();
    let mut s3_s_18 = Vec::new();
    let mut s3_wall_tot = 0.0f64;

    for &bits in &cfg.bit_schedule {
        let (curve, order) = loop {
            let p = random_prime_bits(&mut rng_curve, bits);
            if !used_primes.insert(p) {
                continue;
            }
            let mut hit = None;
            for _ in 0..200 {
                let a = rng_curve.gen_range_inclusive(1, p - 1);
                let b = rng_curve.gen_range_inclusive(1, p - 1);
                if let Some(c) = EcCurve::new(p, a, b) {
                    let j = c.j_invariant();
                    if j == 0 || j == 1728 % p {
                        continue;
                    }
                    let n = c.order_exact();
                    if is_prime_u64(n) {
                        hit = Some((c, n));
                        break;
                    }
                }
            }
            if let Some(res) = hit {
                break res;
            }
        };

        let p = curve.p;
        let gen = curve.random_generator(&mut rng_curve);
        let b2 = ((cfg.b2_sqrt_scale * (order as f64).sqrt()).floor() as usize).max(12);
        let b3 = ((cfg.b3_cbrt_scale * (order as f64).cbrt()).floor() as usize).max(8);

        let fb2 = curve.interval_x_factor_base(b2);
        let fb3 = curve.interval_x_factor_base(b3);
        let fb2_set: HashSet<Point> = fb2
            .iter()
            .flat_map(|&pt| [pt, curve.neg(pt)])
            .collect();
        let neg_fb3: Vec<Point> = fb3.iter().map(|&pt| curve.neg(pt)).collect();
        let s2 = build_s2_set(&curve, &fb2);
        let s2_3 = build_s2_set(&curve, &fb3);

        // Random polynomial coefficients per curve
        let x0 = rng_poly.gen_range(p);
        let c1 = rng_poly.gen_range_inclusive(1, p - 1);
        let s0 = rng_poly.gen_range(p);
        let c0_2 = rng_poly.gen_range(p);
        let d2 = rng_poly.gen_range(p);
        let d1 = rng_poly.gen_range(p);
        let d0 = rng_poly.gen_range(p);

        let eval_ctx = SieveEvalCtx {
            curve: &curve,
            sieve_len: cfg.sieve_length,
            s2: &s2,
            fb3: &fb3,
            neg_fb3: &neg_fb3,
            s2_3: &s2_3,
            periodicity_primes: &cfg.periodicity_primes,
        };

        let deg1 = eval_x_sieve_family(&eval_ctx, |t| mod_add(x0, mod_mul(c1, t % p, p), p));
        let deg2 = eval_x_sieve_family(&eval_ctx, |t| {
            let u = mod_add(s0, t % p, p);
            mod_add(mod_mul(u, u, p), c0_2, p)
        });
        let deg3 = eval_x_sieve_family(&eval_ctx, |t| {
            let tm = t % p;
            let t2 = mod_mul(tm, tm, p);
            let t3 = mod_mul(t2, tm, p);
            mod_add(
                mod_add(t3, mod_mul(d2, t2, p), p),
                mod_add(mod_mul(d1, tm, p), d0, p),
                p,
            )
        });

        // Parabolic curve cuts y = a0*x^2 + t*x + c0 intersected with E: y^2 = x^3 + A*x + B
        let a0 = rng_poly.gen_range_inclusive(1, p - 1);
        let c0_cut = rng_poly.gen_range(p);
        let a0_sq = mod_mul(a0, a0, p);
        let inv_a0_sq = mod_inv(a0_sq, p).expect("a0 != 0");
        let mut cut_seq2 = vec![0u8; cfg.sieve_length];
        let mut cut_seq3 = vec![0u8; cfg.sieve_length];
        let mut cut_on = 0u64;
        let mut cut_h2 = 0u64;
        let mut cut_h3 = 0u64;
        let mut bezout_checks = 0u64;
        let mut bezout_ok = 0u64;
        let mut full_4pt_in_fb2 = 0u64;

        for t_idx in 0..cfg.sieve_length {
            let t = ((t_idx + 1) as u64) % p;
            let k4 = a0_sq;
            let k3 = mod_sub(mod_mul(2, mod_mul(a0, t, p), p), 1, p);
            let k2 = mod_add(mod_mul(t, t, p), mod_mul(2, mod_mul(a0, c0_cut, p), p), p);
            let k1 = mod_sub(mod_mul(2, mod_mul(t, c0_cut, p), p), curve.a, p);
            let k0 = mod_sub(mod_mul(c0_cut, c0_cut, p), curve.b, p);
            let f = [
                mod_mul(k0, inv_a0_sq, p),
                mod_mul(k1, inv_a0_sq, p),
                mod_mul(k2, inv_a0_sq, p),
                mod_mul(k3, inv_a0_sq, p),
                mod_mul(k4, inv_a0_sq, p),
            ];
            let roots = poly_roots_mod_p(&f, p, &mut rng_poly);
            let mut any_h2 = false;
            let mut any_h3 = false;
            let mut cut_pts = Vec::with_capacity(roots.len());
            for rx in roots {
                let y = mod_add(
                    mod_add(mod_mul(a0, mod_mul(rx, rx, p), p), mod_mul(t, rx, p), p),
                    c0_cut,
                    p,
                );
                let pt = Point::Affine(rx, y);
                debug_assert!(curve.is_on_curve(pt));
                cut_pts.push(pt);
                cut_on += 1;
                if s2.contains(&pt) {
                    cut_h2 += 1;
                    any_h2 = true;
                }
                if in_s3(&curve, pt, &fb3, &neg_fb3, &s2_3) {
                    cut_h3 += 1;
                    any_h3 = true;
                }
            }
            if any_h2 {
                cut_seq2[t_idx] = 1;
            }
            if any_h3 {
                cut_seq3[t_idx] = 1;
            }
            if cut_pts.len() == 4 {
                bezout_checks += 1;
                let mut sum4 = Point::Inf;
                for &pt in &cut_pts {
                    sum4 = curve.add(sum4, pt);
                }
                if sum4 == Point::Inf {
                    bezout_ok += 1;
                }
                if cut_pts.iter().all(|pt| fb2_set.contains(pt)) {
                    full_4pt_in_fb2 += 1;
                }
            }
        }
        let mut cut_max_dft2 = 0.0f64;
        let mut cut_max_z2 = f64::NEG_INFINITY;
        let mut cut_max_dft3 = 0.0f64;
        let mut cut_max_z3 = f64::NEG_INFINITY;
        let mut cut_per_ell_z2 = Vec::with_capacity(cfg.periodicity_primes.len());
        let mut cut_per_ell_z3 = Vec::with_capacity(cfg.periodicity_primes.len());
        for &ell in &cfg.periodicity_primes {
            let m2 = periodicity_metrics(&cut_seq2, ell);
            cut_per_ell_z2.push(m2.chi2_z);
            cut_max_dft2 = cut_max_dft2.max(m2.dft_max_amp);
            cut_max_z2 = cut_max_z2.max(m2.chi2_z);
            let m3 = periodicity_metrics(&cut_seq3, ell);
            cut_per_ell_z3.push(m3.chi2_z);
            cut_max_dft3 = cut_max_dft3.max(m3.dft_max_amp);
            cut_max_z3 = cut_max_z3.max(m3.chi2_z);
        }
        let cut2 = FamilyCurveStats {
            on_curve_pts: cut_on,
            hit_2pt: cut_h2,
            hit_3pt: cut_h3,
            rate_2pt: if cut_on > 0 { cut_h2 as f64 / cut_on as f64 } else { 0.0 },
            rate_3pt: if cut_on > 0 { cut_h3 as f64 / cut_on as f64 } else { 0.0 },
            max_dft_2pt: cut_max_dft2,
            max_chi2_z_2pt: cut_max_z2,
            max_dft_3pt: cut_max_dft3,
            max_chi2_z_3pt: cut_max_z3,
            per_ell_z_2pt: cut_per_ell_z2,
            per_ell_z_3pt: cut_per_ell_z3,
        };

        // Random target null (random_null_replicates * sieve_length random points [k]P)
        let mut c_null_pts = 0u64;
        let mut c_null_h2 = 0u64;
        let mut c_null_h3 = 0u64;
        for _ in 0..(cfg.random_null_replicates * cfg.sieve_length) {
            let k = rng_null.gen_range_inclusive(1, order - 1);
            let pt = curve.mul(k, gen);
            c_null_pts += 1;
            if s2.contains(&pt) {
                c_null_h2 += 1;
            }
            if in_s3(&curve, pt, &fb3, &neg_fb3, &s2_3) {
                c_null_h3 += 1;
            }
        }
        null_tot_pts += c_null_pts;
        null_tot_h2 += c_null_h2;
        null_tot_h3 += c_null_h3;
        let null_r2 = c_null_h2 as f64 / c_null_pts as f64;
        let null_r3 = c_null_h3 as f64 / c_null_pts as f64;

        // Panel 2C: Matched E2E solves on 4 scalar-blind targets per curve
        let mut targets = Vec::with_capacity(cfg.e2e_targets_per_curve);
        for _ in 0..cfg.e2e_targets_per_curve {
            let x_true = rng_e2e.gen_range_inclusive(1, order - 1);
            targets.push((x_true, curve.mul(x_true, gen)));
        }

        let sqrt_n = (order as f64).sqrt();
        let log_n = (order as f64).log2();

        let t_rho = Instant::now();
        let mut c_rho_ops = 0u64;
        for &(x_true, q) in &targets {
            let (x_rec, ops, rst) =
                pollard_rho_w(&curve, gen, q, order, cfg.rho_walk_width, &mut rng_rho);
            assert_eq!(x_rec, x_true);
            assert_eq!(curve.mul(x_rec, gen), q);
            rho_verified += 1;
            rho_restarts += rst;
            c_rho_ops += ops;
            let s_val = ops as f64 / sqrt_n;
            rho_s_all.push(s_val);
            if bits == 18 {
                rho_s_18.push(s_val);
            }
            rho_log_ns.push(log_n);
            rho_log_ops.push((ops as f64).log2());
        }
        let rho_ms = t_rho.elapsed().as_secs_f64() * 1000.0;
        rho_wall_tot += rho_ms;

        let t_s2 = Instant::now();
        let mut c_s2_ops = 0u64;
        for &(x_true, q) in &targets {
            let (x_rec, ops) = solve_sieve_2pt_mitm(&curve, gen, q, order, &mut rng_rho);
            assert_eq!(x_rec, x_true);
            assert_eq!(curve.mul(x_rec, gen), q);
            s2_verified += 1;
            c_s2_ops += ops;
            let s_val = ops as f64 / sqrt_n;
            s2_s_all.push(s_val);
            if bits == 18 {
                s2_s_18.push(s_val);
            }
            s2_log_ns.push(log_n);
            s2_log_ops.push((ops as f64).log2());
        }
        let s2_ms = t_s2.elapsed().as_secs_f64() * 1000.0;
        s2_wall_tot += s2_ms;

        let t_s3 = Instant::now();
        let mut c_s3_ops = 0u64;
        for &(x_true, q) in &targets {
            let (x_rec, ops) = solve_sieve_3pt_ic(&curve, gen, q, order, &mut rng_rho);
            assert_eq!(x_rec, x_true);
            assert_eq!(curve.mul(x_rec, gen), q);
            s3_verified += 1;
            c_s3_ops += ops;
            let s_val = ops as f64 / sqrt_n;
            s3_s_all.push(s_val);
            if bits == 18 {
                s3_s_18.push(s_val);
            }
            s3_log_ns.push(log_n);
            s3_log_ops.push((ops as f64).log2());
        }
        let s3_ms = t_s3.elapsed().as_secs_f64() * 1000.0;
        s3_wall_tot += s3_ms;

        let nt = targets.len() as f64;
        records.push(Panel2CurveRecord {
            bits,
            p,
            order,
            b2_size: b2,
            b3_size: b3,
            deg1,
            deg2,
            deg3,
            cut2,
            cut2_full_4pt_bezout_checks: bezout_checks,
            cut2_full_4pt_bezout_ok: bezout_ok,
            cut2_full_4pt_in_fb2: full_4pt_in_fb2,
            null_rate_2pt: null_r2,
            null_rate_3pt: null_r3,
            rho_mean_ops: c_rho_ops as f64 / nt,
            rho_mean_s: (c_rho_ops as f64 / nt) / sqrt_n,
            rho_wall_ms: rho_ms,
            sieve2_mean_ops: c_s2_ops as f64 / nt,
            sieve2_mean_s: (c_s2_ops as f64 / nt) / sqrt_n,
            sieve2_wall_ms: s2_ms,
            sieve3_mean_ops: c_s3_ops as f64 / nt,
            sieve3_mean_s: (c_s3_ops as f64 / nt) / sqrt_n,
            sieve3_wall_ms: s3_ms,
        });
    }

    let null_r2 = null_tot_h2 as f64 / null_tot_pts as f64;
    let null_r3 = null_tot_h3 as f64 / null_tot_pts as f64;

    let agg_family = |name: &str, extract: fn(&Panel2CurveRecord) -> &FamilyCurveStats| -> FamilyAggregate {
        let mut tot_on = 0u64;
        let mut tot_h2 = 0u64;
        let mut tot_h3 = 0u64;
        let mut max_dft2 = 0.0f64;
        let mut max_z2 = f64::NEG_INFINITY;
        let mut max_dft3 = 0.0f64;
        let mut max_z3 = f64::NEG_INFINITY;
        let mut sum_z2 = 0.0f64;
        // Exact per-curve null-matched expectation to avoid Simpson bias across bit-lengths
        let mut exp_h2 = 0.0f64;
        let mut var_h2 = 0.0f64;
        let mut exp_h3 = 0.0f64;
        let mut var_h3 = 0.0f64;

        let n_ell = cfg.periodicity_primes.len();
        let mut sum_ell_z2 = vec![0.0f64; n_ell];
        let mut sum_ell_z3 = vec![0.0f64; n_ell];

        for rec in &records {
            let f = extract(rec);
            tot_on += f.on_curve_pts;
            tot_h2 += f.hit_2pt;
            tot_h3 += f.hit_3pt;
            max_dft2 = max_dft2.max(f.max_dft_2pt);
            max_z2 = max_z2.max(f.max_chi2_z_2pt);
            max_dft3 = max_dft3.max(f.max_dft_3pt);
            max_z3 = max_z3.max(f.max_chi2_z_3pt);
            sum_z2 += f.max_chi2_z_2pt;
            for (i, (&z2v, &z3v)) in f
                .per_ell_z_2pt
                .iter()
                .zip(f.per_ell_z_3pt.iter())
                .enumerate()
            {
                sum_ell_z2[i] += z2v;
                sum_ell_z3[i] += z3v;
            }
            let on = f.on_curve_pts as f64;
            exp_h2 += on * rec.null_rate_2pt;
            var_h2 += on * rec.null_rate_2pt * (1.0 - rec.null_rate_2pt);
            exp_h3 += on * rec.null_rate_3pt;
            var_h3 += on * rec.null_rate_3pt * (1.0 - rec.null_rate_3pt);
        }
        let sqrt_nc = (records.len() as f64).sqrt();
        let max_pooled_ell_z = sum_ell_z2
            .iter()
            .chain(sum_ell_z3.iter())
            .map(|&s| (s / sqrt_nc).abs())
            .fold(0.0f64, f64::max);
        let pr2 = tot_h2 as f64 / tot_on as f64;
        let pr3 = tot_h3 as f64 / tot_on as f64;
        let z2 = (tot_h2 as f64 - exp_h2) / var_h2.sqrt().max(1.0);
        let z3 = (tot_h3 as f64 - exp_h3) / var_h3.sqrt().max(1.0);
        FamilyAggregate {
            name: name.to_string(),
            total_on_curve: tot_on,
            total_hit_2pt: tot_h2,
            total_hit_3pt: tot_h3,
            pooled_rate_2pt: pr2,
            pooled_rate_3pt: pr3,
            ratio_2pt_vs_null: (tot_h2 as f64) / exp_h2.max(1.0),
            ratio_3pt_vs_null: (tot_h3 as f64) / exp_h3.max(1.0),
            z_2pt_vs_null: z2,
            z_3pt_vs_null: z3,
            max_dft_2pt: max_dft2,
            max_chi2_z_2pt: max_z2,
            max_dft_3pt: max_dft3,
            max_chi2_z_3pt: max_z3,
            mean_chi2_z_2pt: sum_z2 / records.len() as f64,
            max_pooled_ell_z,
        }
    };

    let families = vec![
        agg_family("poly_deg1", |r| &r.deg1),
        agg_family("poly_deg2", |r| &r.deg2),
        agg_family("poly_deg3", |r| &r.deg3),
        agg_family("curve_cut_deg2", |r| &r.cut2),
    ];

    let overall_max_dft = families
        .iter()
        .map(|f| f.max_dft_2pt.max(f.max_dft_3pt))
        .fold(0.0f64, f64::max);
    let overall_max_chi2_z = families
        .iter()
        .map(|f| f.max_chi2_z_2pt.max(f.max_chi2_z_3pt))
        .fold(f64::NEG_INFINITY, f64::max);
    let overall_max_pooled_ell_z = families
        .iter()
        .map(|f| f.max_pooled_ell_z)
        .fold(0.0f64, f64::max);

    let tot_bez_chk: u64 = records.iter().map(|r| r.cut2_full_4pt_bezout_checks).sum();
    let tot_bez_ok: u64 = records.iter().map(|r| r.cut2_full_4pt_bezout_ok).sum();
    let tot_4pt_fb: u64 = records.iter().map(|r| r.cut2_full_4pt_in_fb2).sum();

    let total_e2e = records.len() * cfg.e2e_targets_per_curve;
    let e2e_rho = E2eMethodSummary {
        name: "pollard_rho_w16".to_string(),
        total_solves: total_e2e,
        verified_solves: rho_verified,
        total_restarts: rho_restarts,
        mean_s_all: rho_s_all.iter().sum::<f64>() / rho_s_all.len() as f64,
        mean_s_18b: rho_s_18.iter().sum::<f64>() / rho_s_18.len().max(1) as f64,
        total_wall_ms: rho_wall_tot,
        ols_ops: ols_log2_scaling(&rho_log_ns, &rho_log_ops),
    };
    let e2e_sieve2 = E2eMethodSummary {
        name: "sieve_2pt_mitm".to_string(),
        total_solves: total_e2e,
        verified_solves: s2_verified,
        total_restarts: 0,
        mean_s_all: s2_s_all.iter().sum::<f64>() / s2_s_all.len() as f64,
        mean_s_18b: s2_s_18.iter().sum::<f64>() / s2_s_18.len().max(1) as f64,
        total_wall_ms: s2_wall_tot,
        ols_ops: ols_log2_scaling(&s2_log_ns, &s2_log_ops),
    };
    let e2e_sieve3 = E2eMethodSummary {
        name: "sieve_3pt_ic_style".to_string(),
        total_solves: total_e2e,
        verified_solves: s3_verified,
        total_restarts: 0,
        mean_s_all: s3_s_all.iter().sum::<f64>() / s3_s_all.len() as f64,
        mean_s_18b: s3_s_18.iter().sum::<f64>() / s3_s_18.len().max(1) as f64,
        total_wall_ms: s3_wall_tot,
        ols_ops: ols_log2_scaling(&s3_log_ns, &s3_log_ops),
    };

    Panel2EllipticSummary {
        total_curves: records.len(),
        null_pooled_rate_2pt: null_r2,
        null_pooled_rate_3pt: null_r3,
        families,
        overall_max_dft,
        overall_max_chi2_z,
        overall_max_pooled_ell_z,
        total_cut_4pt_bezout_checks: tot_bez_chk,
        total_cut_4pt_bezout_ok: tot_bez_ok,
        total_cut_4pt_in_fb2: tot_4pt_fb,
        e2e_rho,
        e2e_sieve2,
        e2e_sieve3,
        curves: records,
    }
}
