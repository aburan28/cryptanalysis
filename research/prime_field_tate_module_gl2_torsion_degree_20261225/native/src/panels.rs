//! Panels 1–4 for Wave 86A (`PRIME-TATE-MODULE-GL2-GALOIS-TORSION-DEGREE-20261225`).

use crate::fp2::{CurveFp, Fp2, GlobalCurveQ, PointFp, PointFp2, VeluIsogeny};
use crate::rng::{
    is_prime_u64, legendre_u64, median_f64, mul_mod, mult_order_mod_prime, mutual_info_bc,
    ols_fit, primes_up_to, roc_auc, welch_z, OlsFit, SplitMix64,
};
use crate::solvers::{mov_weil_zi_ic_solve, pollard_rho_w16_neg};

// ============================================================================
// Seeds & Config Struct
// ============================================================================

#[derive(Clone, Debug)]
pub struct StudyConfig {
    pub panel2_curve_gen: u64,
    pub panel2_pairing_pairs: u64,
    pub panel2_mov_targets: u64,
    pub panel2_mov_ic_walk: u64,
    pub panel2_rho_walks: u64,
    pub panel3_cold_curves: u64,
    pub panel3_self_pairing: u64,
    pub panel3_borel_11a1_scan: u64,
    pub panel3_surj_37a1_scan: u64,
    pub panel3_borel_leakage_samples: u64,
    pub panel4_cold_rho_targets: u64,
    pub panel4_cold_rho_walks: u64,
    pub panel4_11a1_rho_targets: u64,
    pub panel4_11a1_rho_walks: u64,
    pub panel4_37a1_rho_targets: u64,
    pub panel4_37a1_rho_walks: u64,
    pub max_prime_core: u64,
    pub max_prime_extended: u64,
    pub panel2_bits: Vec<u32>,
    pub panel2_pairs_per_curve: usize,
    pub panel2_rho_seeds: usize,
    pub panel3_cold_bits: Vec<u32>,
    pub panel3_self_pairs_per_curve: usize,
    pub panel3_small_k_threshold: u64,
    pub panel3_global_bits: Vec<u32>,
    pub panel3_borel_samples_per_curve: usize,
    pub panel3_mi_bins: usize,
    pub panel4_cold_bench_curves: usize,
    pub panel4_rho_seeds: usize,
}

// ============================================================================
// Panel 1: Exact GL_2(F_ell) Chebotarev Dichotomy
// ============================================================================

#[derive(Clone, Debug)]
pub struct Gl2ExactDensities {
    pub ell: u64,
    pub group_order: u64,
    pub split_count: u64,
    pub nonsplit_count: u64,
    pub ramified_count: u64,
    pub trace_zero_count: u64,
    pub p_split: f64,
    pub p_nonsplit: f64,
    pub p_ramified: f64,
    pub p_trace_zero: f64,
}

/// Exhaustively enumerate all invertible 2x2 matrices over F_ell to certify exact
/// Chebotarev proportions without relying on hand-typed fractions alone.
pub fn enumerate_gl2(ell: u64) -> Gl2ExactDensities {
    let mut group_order = 0u64;
    let mut split_count = 0u64;
    let mut nonsplit_count = 0u64;
    let mut ramified_count = 0u64;
    let mut trace_zero_count = 0u64;
    for a in 0..ell {
        for b in 0..ell {
            for c in 0..ell {
                for d in 0..ell {
                    let det = (a * d + ell * ell - b * c) % ell;
                    if det == 0 {
                        continue;
                    }
                    group_order += 1;
                    let tr = (a + d) % ell;
                    if tr == 0 {
                        trace_zero_count += 1;
                    }
                    let disc = (tr * tr + 4 * ell * ell - 4 * det) % ell;
                    match legendre_u64(disc, ell) {
                        1 => split_count += 1,
                        -1 => nonsplit_count += 1,
                        _ => ramified_count += 1,
                    }
                }
            }
        }
    }
    let expected_order = (ell * ell - 1) * (ell * ell - ell);
    assert_eq!(group_order, expected_order);
    let g = group_order as f64;
    Gl2ExactDensities {
        ell,
        group_order,
        split_count,
        nonsplit_count,
        ramified_count,
        trace_zero_count,
        p_split: (split_count as f64) / g,
        p_nonsplit: (nonsplit_count as f64) / g,
        p_ramified: (ramified_count as f64) / g,
        p_trace_zero: (trace_zero_count as f64) / g,
    }
}

#[derive(Clone, Debug)]
pub struct Panel1CurveEllRow {
    pub label: String,
    pub role: String,
    pub ell: u64,
    pub max_prime: u64,
    pub good_primes: usize,
    pub split: usize,
    pub nonsplit: usize,
    pub ramified: usize,
    pub trace_zero: usize,
    pub split_or_ram_frac: f64,
    pub nonsplit_frac: f64,
    pub trace_zero_frac: f64,
    pub chi2_3cat: f64,
    pub chi2_p_val: f64,
    pub sqrt_chi2: f64,
    pub z_nonsplit: f64,
    pub z_trace_zero: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub gl2_exact: Vec<Gl2ExactDensities>,
    pub rows_core_3500: Vec<Panel1CurveEllRow>,
    pub rows_ext_4500: Vec<Panel1CurveEllRow>,
}

fn global_curves() -> Vec<GlobalCurveQ> {
    vec![
        GlobalCurveQ {
            label: "11a1",
            role: "borel_5_isogeny",
            a1: 0,
            a2: -1,
            a3: 1,
            a4: -10,
            a6: -20,
            conductor: 11,
        },
        GlobalCurveQ {
            label: "32a1",
            role: "cm_normalizer_cartan",
            a1: 0,
            a2: 0,
            a3: 0,
            a4: -1,
            a6: 0,
            conductor: 32,
        },
        GlobalCurveQ {
            label: "37a1",
            role: "non_cm_surjective",
            a1: 0,
            a2: 0,
            a3: 1,
            a4: -1,
            a6: 0,
            conductor: 37,
        },
        GlobalCurveQ {
            label: "389a1",
            role: "non_cm_surjective",
            a1: 0,
            a2: 1,
            a3: 1,
            a4: -2,
            a6: 0,
            conductor: 389,
        },
    ]
}

fn eval_panel1_slice(
    curves: &[GlobalCurveQ],
    primes: &[u64],
    traces: &[Vec<i64>],
    gl2_map: &[Gl2ExactDensities],
    max_prime: u64,
) -> Vec<Panel1CurveEllRow> {
    let mut rows = Vec::new();
    for (ci, curve) in curves.iter().enumerate() {
        for gl2 in gl2_map {
            let ell = gl2.ell;
            let mut good = 0usize;
            let mut split = 0usize;
            let mut nonsplit = 0usize;
            let mut ramified = 0usize;
            let mut trace_zero = 0usize;
            for (pi, &p) in primes.iter().enumerate() {
                if p > max_prime {
                    break;
                }
                if p < 5 || curve.conductor.is_multiple_of(p) || p == ell {
                    continue;
                }
                let ap = traces[ci][pi];
                let ap_mod = ap.rem_euclid(ell as i64) as u64;
                let p_mod = p % ell;
                good += 1;
                if ap_mod == 0 {
                    trace_zero += 1;
                }
                let disc = (ap_mod * ap_mod + 4 * ell * ell - 4 * p_mod) % ell;
                match legendre_u64(disc, ell) {
                    1 => split += 1,
                    -1 => nonsplit += 1,
                    _ => ramified += 1,
                }
            }
            let nf = good as f64;
            let e_sp = nf * gl2.p_split;
            let e_ns = nf * gl2.p_nonsplit;
            let e_rm = nf * gl2.p_ramified;
            let chi2 = ((split as f64) - e_sp).powi(2) / e_sp
                + ((nonsplit as f64) - e_ns).powi(2) / e_ns
                + ((ramified as f64) - e_rm).powi(2) / e_rm;
            // Exact df=2 chi-squared survival function is exp(-chi2 / 2)
            let p_val = (-0.5 * chi2).exp();
            let ns_frac = (nonsplit as f64) / nf;
            let tz_frac = (trace_zero as f64) / nf;
            let se_ns = (gl2.p_nonsplit * (1.0 - gl2.p_nonsplit) / nf).sqrt();
            let se_tz = (gl2.p_trace_zero * (1.0 - gl2.p_trace_zero) / nf).sqrt();
            rows.push(Panel1CurveEllRow {
                label: curve.label.to_string(),
                role: curve.role.to_string(),
                ell,
                max_prime,
                good_primes: good,
                split,
                nonsplit,
                ramified,
                trace_zero,
                split_or_ram_frac: ((split + ramified) as f64) / nf,
                nonsplit_frac: ns_frac,
                trace_zero_frac: tz_frac,
                chi2_3cat: chi2,
                chi2_p_val: p_val,
                sqrt_chi2: chi2.sqrt(),
                z_nonsplit: (ns_frac - gl2.p_nonsplit) / se_ns,
                z_trace_zero: (tz_frac - gl2.p_trace_zero) / se_tz,
            });
        }
    }
    rows
}

pub fn run_panel1(cfg: &StudyConfig) -> Panel1Output {
    let gl2_exact = vec![enumerate_gl2(5), enumerate_gl2(7)];
    let curves = global_curves();
    let primes = primes_up_to(cfg.max_prime_extended);
    let mut traces: Vec<Vec<i64>> = Vec::with_capacity(curves.len());
    for curve in &curves {
        let mut tvec = Vec::with_capacity(primes.len());
        for &p in &primes {
            if p < 5 || curve.conductor.is_multiple_of(p) {
                tvec.push(0);
            } else {
                tvec.push(curve.frobenius_trace_small_p(p));
            }
        }
        traces.push(tvec);
    }
    let rows_core_3500 = eval_panel1_slice(&curves, &primes, &traces, &gl2_exact, cfg.max_prime_core);
    let rows_ext_4500 =
        eval_panel1_slice(&curves, &primes, &traces, &gl2_exact, cfg.max_prime_extended);
    Panel1Output {
        gl2_exact,
        rows_core_3500,
        rows_ext_4500,
    }
}

// ============================================================================
// Panel 2: Positive Control B (k = 2 Supersingular Basis + Weil Pairing MOV)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2Record {
    pub index: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub cofactor: u64,
    pub k_embed: u64,
    pub frob_matrix_ok: bool,
    pub nondeg_ok: bool,
    pub alt_ok: usize,
    pub bilin_ok: usize,
    pub shifted_unshifted_ok: usize,
    pub pairs_checked: usize,
    pub mov_verified: bool,
    pub mov_fb_size: usize,
    pub mov_fb_bound: u64,
    pub mov_rels_collected: usize,
    pub mov_rels_verified: usize,
    pub mov_trials: u64,
    pub mov_total_ops: u64,
    pub mov_pairing_ops: u64,
    pub mov_relation_ops: u64,
    pub mov_la_ops: u64,
    pub mov_descent_ops: u64,
    pub rho_verified_count: usize,
    pub rho_mean_walk_ops: f64,
    pub rho_mean_group_ops: f64,
    pub rho_mean_s: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub records: Vec<Panel2Record>,
    pub total_curves: usize,
    pub frob_matrix_ok_count: usize,
    pub total_pairs_checked: usize,
    pub total_alt_ok: usize,
    pub total_bilin_ok: usize,
    pub total_shifted_unshifted_ok: usize,
    pub mov_verified_count: usize,
    pub rho_verified_count: usize,
    pub rho_total_runs: usize,
    pub mov_ops_ols: OlsFit,
    pub rho_walk_ops_ols: OlsFit,
    pub rho_group_ops_ols: OlsFit,
}

/// Deterministically generate a supersingular k = 2 curve y^2 = x^3 + x over F_p
/// with p == 3 (mod 4) and #E(F_p) = p + 1 = cofactor * N for an odd prime N of `bits` bits.
fn sample_k2_curve(bits: u32, rng: &mut SplitMix64, used_p: &mut Vec<u64>) -> (CurveFp, u64, u64, PointFp) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    for _ in 0..50_000 {
        let mut n = rng.gen_range_inclusive(lo, hi) | 1;
        while n <= hi && !is_prime_u64(n) {
            n += 2;
        }
        if n > hi || n < 5 {
            continue;
        }
        // Try small cofactors c = 4 * m so p = c * n - 1 == 3 (mod 4) is prime
        for m in 1u64..=64 {
            let cof = 4 * m;
            let p = cof * n - 1;
            if p % 4 == 3 && is_prime_u64(p) && !used_p.contains(&p) {
                let curve = CurveFp::new(p, 1, 0);
                // Sample point of exact order n
                for _ in 0..128 {
                    let pt = curve.random_point(rng);
                    let g = curve.mul(pt, cof);
                    if !matches!(g, PointFp::Inf) && matches!(curve.mul(g, n), PointFp::Inf) {
                        used_p.push(p);
                        return (curve, n, cof, g);
                    }
                }
            }
        }
    }
    panic!("failed to generate k=2 curve of {bits} bits");
}

pub fn run_panel2(cfg: &StudyConfig) -> Panel2Output {
    let mut rng_curve = SplitMix64::new(cfg.panel2_curve_gen);
    let mut rng_pair = SplitMix64::new(cfg.panel2_pairing_pairs);
    let mut rng_target = SplitMix64::new(cfg.panel2_mov_targets);
    let mut rng_mov = SplitMix64::new(cfg.panel2_mov_ic_walk);
    let mut rng_rho = SplitMix64::new(cfg.panel2_rho_walks);

    let mut used_p = Vec::new();
    let mut records = Vec::with_capacity(cfg.panel2_bits.len());

    let mut frob_matrix_ok_count = 0usize;
    let mut total_pairs_checked = 0usize;
    let mut total_alt_ok = 0usize;
    let mut total_bilin_ok = 0usize;
    let mut total_shifted_unshifted_ok = 0usize;
    let mut mov_verified_count = 0usize;
    let mut rho_verified_count = 0usize;
    let mut rho_total_runs = 0usize;

    let mut xs_logn = Vec::new();
    let mut ys_mov = Vec::new();
    let mut ys_rho_walk = Vec::new();
    let mut ys_rho_grp = Vec::new();

    for (idx, &bits) in cfg.panel2_bits.iter().enumerate() {
        let (curve, n, cof, g) = sample_k2_curve(bits, &mut rng_curve, &mut used_p);
        let k_embed = mult_order_mod_prime(curve.p, n);
        assert_eq!(k_embed, 2);

        let g2 = curve.lift_fp2(g);
        let p2 = curve.distortion_iota(g);
        assert!(curve.is_on_curve_fp2(p2));
        assert_eq!(curve.mul_fp2(p2, n), PointFp2::Inf);

        // Verify exact 2x2 Frob_p matrix [[1, 0], [0, p]] on basis {G, P_2}:
        // Frob(G) == G, Frob(P_2) == [p mod n]P_2 == -P_2, Frob^2(P_2) == P_2.
        let frob_g = curve.frob_fp2(g2);
        let frob_p2 = curve.frob_fp2(p2);
        let frob2_p2 = curve.frob_fp2(frob_p2);
        let p_mod_n = curve.p % n;
        let frob_ok = frob_g == g2
            && frob_p2 == curve.mul_fp2(p2, p_mod_n)
            && frob_p2 == curve.neg_fp2(p2)
            && frob2_p2 == p2;
        assert!(frob_ok);
        frob_matrix_ok_count += 1;

        // Non-degeneracy of base pairing e_N(G, P_2)
        let (base_e, _) = curve
            .weil_pairing_fp2_unshifted(n, g2, p2)
            .expect("base unshifted Weil pairing");
        let (base_e_shifted, _) = curve.weil_pairing_fp2(n, g2, p2, &mut rng_pair);
        assert_eq!(base_e, base_e_shifted);
        let nondeg_ok = base_e != Fp2::ONE && base_e.pow(n, curve.p) == Fp2::ONE;
        assert!(nondeg_ok);

        // 100 pairs per curve: alternating e_N(P, P) == 1, bilinearity, shifted==unshifted
        let mut alt_ok = 0usize;
        let mut bilin_ok = 0usize;
        let mut shifted_unshifted_ok = 0usize;
        for _ in 0..cfg.panel2_pairs_per_curve {
            let a = rng_pair.gen_range_inclusive(1, n - 1);
            let b = rng_pair.gen_range_inclusive(1, n - 1);
            let ag = curve.mul_fp2(g2, a);
            let bp2 = curve.mul_fp2(p2, b);

            let (e_self, _) = curve.weil_pairing_fp2(n, ag, ag, &mut rng_pair);
            if e_self == Fp2::ONE {
                alt_ok += 1;
            }
            let (e_unsh, _) = curve
                .weil_pairing_fp2_unshifted(n, ag, bp2)
                .expect("unshifted bilinear pair");
            let (e_sh, _) = curve.weil_pairing_fp2(n, ag, bp2, &mut rng_pair);
            if e_unsh == e_sh {
                shifted_unshifted_ok += 1;
            }
            let expected = base_e.pow(mul_mod(a, b, n), curve.p);
            if e_unsh == expected && e_sh == expected {
                bilin_ok += 1;
            }
        }
        total_pairs_checked += cfg.panel2_pairs_per_curve;
        total_alt_ok += alt_ok;
        total_bilin_ok += bilin_ok;
        total_shifted_unshifted_ok += shifted_unshifted_ok;

        // Live MOV solve on target Q = [k_secret]G
        let k_secret = rng_target.gen_range_inclusive(2, n - 2);
        let q_pt = curve.mul(g, k_secret);
        let mov_seed = rng_mov.next_u64();
        let mov = mov_weil_zi_ic_solve(&curve, g, q_pt, p2, n, mov_seed);
        assert!(mov.verified && mov.k_recovered == k_secret);
        mov_verified_count += 1;

        // Matched W = 16 <-1>-rho (4 seeds)
        let mut r_ok = 0usize;
        let mut sum_w = 0.0;
        let mut sum_g = 0.0;
        let mut sum_s = 0.0;
        for _ in 0..cfg.panel2_rho_seeds {
            let r_seed = rng_rho.next_u64();
            let r = pollard_rho_w16_neg(&curve, g, q_pt, n, r_seed);
            assert!(r.verified && r.k_recovered == k_secret);
            r_ok += 1;
            rho_verified_count += 1;
            rho_total_runs += 1;
            sum_w += r.walk_ops as f64;
            sum_g += r.group_ops as f64;
            sum_s += r.s_factor;
        }
        let rs = cfg.panel2_rho_seeds as f64;
        let mean_w = sum_w / rs;
        let mean_g = sum_g / rs;
        let mean_s = sum_s / rs;

        xs_logn.push((n as f64).log2());
        ys_mov.push((mov.total_ops as f64).log2());
        ys_rho_walk.push(mean_w.log2());
        ys_rho_grp.push(mean_g.log2());

        records.push(Panel2Record {
            index: idx,
            bits,
            p: curve.p,
            n,
            cofactor: cof,
            k_embed,
            frob_matrix_ok: frob_ok,
            nondeg_ok,
            alt_ok,
            bilin_ok,
            shifted_unshifted_ok,
            pairs_checked: cfg.panel2_pairs_per_curve,
            mov_verified: mov.verified,
            mov_fb_size: mov.fb_size,
            mov_fb_bound: mov.fb_bound,
            mov_rels_collected: mov.relations_collected,
            mov_rels_verified: mov.relations_verified,
            mov_trials: mov.trials,
            mov_total_ops: mov.total_ops,
            mov_pairing_ops: mov.pairing_ops,
            mov_relation_ops: mov.relation_ops,
            mov_la_ops: mov.la_ops,
            mov_descent_ops: mov.descent_ops,
            rho_verified_count: r_ok,
            rho_mean_walk_ops: mean_w,
            rho_mean_group_ops: mean_g,
            rho_mean_s: mean_s,
        });
    }

    Panel2Output {
        total_curves: records.len(),
        records,
        frob_matrix_ok_count,
        total_pairs_checked,
        total_alt_ok,
        total_bilin_ok,
        total_shifted_unshifted_ok,
        mov_verified_count,
        rho_verified_count,
        rho_total_runs,
        mov_ops_ols: ols_fit(&xs_logn, &ys_mov),
        rho_walk_ops_ols: ols_fit(&xs_logn, &ys_rho_walk),
        rho_group_ops_ols: ols_fit(&xs_logn, &ys_rho_grp),
    }
}

// ============================================================================
// Panel 3: Core Cold Prime-Field E(F_p) Torsion-Field & Self-Pairing Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct ColdCurveInstance {
    pub index: usize,
    pub family: String,
    pub bits: u32,
    pub curve: CurveFp,
    pub group_order: u64,
    pub n: u64,
    pub cofactor: u64,
    pub g: PointFp,
    pub n2_not_div_order: bool,
    pub k_embed: u64,
    pub k_over_n: f64,
    pub self_pairing_checked: usize,
    pub self_pairing_eq1: usize,
}

#[derive(Clone, Debug)]
pub struct Borel11a1AuditRecord {
    pub index: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub k_embed: u64,
    pub k_over_n: f64,
    pub velu5_equiv_ok: usize,
    pub velu5_equiv_total: usize,
    pub velu5_j_match_11a2: bool,
    pub samples: usize,
    pub auc_parity: f64,
    pub mi_raw_bits: f64,
    pub mi_bc_bits: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Output {
    pub cold_curves: Vec<ColdCurveInstance>,
    pub borel_11a1_curves: Vec<ColdCurveInstance>,
    pub surj_37a1_curves: Vec<ColdCurveInstance>,
    pub borel_audit_records: Vec<Borel11a1AuditRecord>,
    // 3A summaries
    pub cold_n2_not_div_count: usize,
    pub cold_small_k_count: usize,
    pub cold_median_k_over_n: f64,
    pub cold_min_k: u64,
    pub cold_max_k: u64,
    pub cold_logk_vs_logn_ols: OlsFit,
    // 3B summaries
    pub self_pairing_total: usize,
    pub self_pairing_trivial_ok: usize,
    pub self_pairing_mi_bits: f64,
    // 3C summaries
    pub borel_11a1_median_k_over_n: f64,
    pub borel_11a1_logk_ols: OlsFit,
    pub borel_11a1_small_k_count: usize,
    pub surj_37a1_median_k_over_n: f64,
    pub surj_37a1_logk_ols: OlsFit,
    pub surj_37a1_small_k_count: usize,
    pub matched_cold16_median_k_over_n: f64,
    pub matched_cold16_logk_ols: OlsFit,
    pub borel_velu5_equiv_ok: usize,
    pub borel_velu5_equiv_total: usize,
    pub borel_velu5_j_match_count: usize,
    pub borel_pooled_samples: usize,
    pub borel_pooled_auc_parity: f64,
    pub borel_pooled_auc_msb: f64,
    pub borel_pooled_mi_raw_bits: f64,
    pub borel_pooled_mi_bc_bits: f64,
}

fn sample_cold_prime_curve(bits: u32, rng: &mut SplitMix64, used_p: &mut Vec<u64>) -> (CurveFp, u64, PointFp) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    for _ in 0..50_000 {
        let mut p = rng.gen_range_inclusive(lo, hi) | 1;
        while p <= hi && !is_prime_u64(p) {
            p += 2;
        }
        if p > hi || p < 37 || used_p.contains(&p) {
            continue;
        }
        for _ in 0..32 {
            let a = rng.gen_range_inclusive(1, p - 1);
            let b = rng.gen_range_inclusive(1, p - 1);
            let curve = CurveFp::new(p, a, b);
            if !curve.is_nonsingular() {
                continue;
            }
            let ord = curve.count_points_exact();
            // Cold prime-order non-anomalous curve: #E(F_p) = N prime, N != p, N != p + 1
            if ord != p && ord != p + 1 && is_prime_u64(ord) {
                let g = curve.random_point(rng);
                if !matches!(g, PointFp::Inf) && matches!(curve.mul(g, ord), PointFp::Inf) {
                    used_p.push(p);
                    return (curve, ord, g);
                }
            }
        }
    }
    panic!("failed to generate cold prime-order curve of {bits} bits");
}

/// Sample a prime reduction of a global curve Q with exact target cofactor (5 for 11a1, 1 for 37a1)
/// such that prime subgroup order N has `bits` bits.
fn sample_global_reduction(
    global: &GlobalCurveQ,
    target_cofactor: u64,
    bits: u32,
    rng: &mut SplitMix64,
    used_p: &mut Vec<u64>,
) -> (CurveFp, u64, u64, PointFp) {
    let n_lo = 1u64 << (bits - 1);
    let n_hi = (1u64 << bits) - 1;
    let p_lo = (target_cofactor * n_lo).saturating_sub(4096).max(37);
    let p_hi = target_cofactor * n_hi + 4096;
    for _ in 0..200_000 {
        let mut p = rng.gen_range_inclusive(p_lo, p_hi) | 1;
        while p <= p_hi && !is_prime_u64(p) {
            p += 2;
        }
        if p > p_hi || global.conductor.is_multiple_of(p) || used_p.contains(&p) {
            continue;
        }
        let curve = global.reduce_short_weierstrass(p);
        let ord = curve.count_points_exact();
        if !ord.is_multiple_of(target_cofactor) {
            continue;
        }
        let n = ord / target_cofactor;
        if n >= n_lo && n <= n_hi && n != p && n > 7 && is_prime_u64(n) {
            for _ in 0..64 {
                let pt = curve.random_point(rng);
                let g = curve.mul(pt, target_cofactor);
                if !matches!(g, PointFp::Inf) && matches!(curve.mul(g, n), PointFp::Inf) {
                    used_p.push(p);
                    return (curve, ord, n, g);
                }
            }
        }
    }
    panic!(
        "failed to find reduction of {} with cofactor {} and {bits}b prime subgroup",
        global.label, target_cofactor
    );
}

pub fn run_panel3(cfg: &StudyConfig) -> Panel3Output {
    let mut rng_cold = SplitMix64::new(cfg.panel3_cold_curves);
    let mut rng_sp = SplitMix64::new(cfg.panel3_self_pairing);
    let mut rng_11a1 = SplitMix64::new(cfg.panel3_borel_11a1_scan);
    let mut rng_37a1 = SplitMix64::new(cfg.panel3_surj_37a1_scan);
    let mut rng_leak = SplitMix64::new(cfg.panel3_borel_leakage_samples);

    // 3A + 3B: 32 cold prime-order curves
    let mut used_cold_p = Vec::new();
    let mut cold_curves = Vec::with_capacity(cfg.panel3_cold_bits.len());
    let mut cold_n2_not_div_count = 0usize;
    let mut cold_small_k_count = 0usize;
    let mut self_pairing_total = 0usize;
    let mut self_pairing_trivial_ok = 0usize;

    // Track MI counts of Weil self-pairing output vs secret parity (will be 100% single bin => 0.0 bits)
    let mut sp_mi_counts = vec![vec![0u64; 2]; 2];

    for (idx, &bits) in cfg.panel3_cold_bits.iter().enumerate() {
        let (curve, n, g) = sample_cold_prime_curve(bits, &mut rng_cold, &mut used_cold_p);
        let n2_not_div = u128::from(n) % (u128::from(n) * u128::from(n)) != 0;
        assert!(n2_not_div);
        cold_n2_not_div_count += 1;

        let k_embed = mult_order_mod_prime(curve.p, n);
        if k_embed <= cfg.panel3_small_k_threshold {
            cold_small_k_count += 1;
        }

        let mut eq1 = 0usize;
        for _ in 0..cfg.panel3_self_pairs_per_curve {
            let k_sec = rng_sp.gen_range_inclusive(1, n - 1);
            let q = curve.mul(g, k_sec);
            let e_val = curve.weil_pairing_fp(n, g, q, &mut rng_sp);
            let out_bin = usize::from(e_val != 1);
            let par_bin = (k_sec & 1) as usize;
            sp_mi_counts[out_bin][par_bin] += 1;
            if e_val == 1 {
                eq1 += 1;
            }
        }
        self_pairing_total += cfg.panel3_self_pairs_per_curve;
        self_pairing_trivial_ok += eq1;

        cold_curves.push(ColdCurveInstance {
            index: idx,
            family: "cold_random".to_string(),
            bits,
            curve,
            group_order: n,
            n,
            cofactor: 1,
            g,
            n2_not_div_order: n2_not_div,
            k_embed,
            k_over_n: (k_embed as f64) / (n as f64),
            self_pairing_checked: cfg.panel3_self_pairs_per_curve,
            self_pairing_eq1: eq1,
        });
    }

    let cold_xs: Vec<f64> = cold_curves.iter().map(|c| (c.n as f64).log2()).collect();
    let cold_ys: Vec<f64> = cold_curves.iter().map(|c| (c.k_embed as f64).log2()).collect();
    let cold_ratios: Vec<f64> = cold_curves.iter().map(|c| c.k_over_n).collect();
    let cold_min_k = cold_curves.iter().map(|c| c.k_embed).min().unwrap();
    let cold_max_k = cold_curves.iter().map(|c| c.k_embed).max().unwrap();
    let (sp_mi_raw, _) = mutual_info_bc(&sp_mi_counts);

    // 3C: 16 Borel 11a1 reductions (#E = 5*N) vs 16 Surjective 37a1 reductions (#E = N)
    let g_11a1 = GlobalCurveQ {
        label: "11a1",
        role: "borel_5_isogeny",
        a1: 0,
        a2: -1,
        a3: 1,
        a4: -10,
        a6: -20,
        conductor: 11,
    };
    // 11a2 is the 5-isogenous quotient of 11a1 by its rational 5-torsion:
    // y^2 + y = x^3 - x^2 - 7820*x - 263580
    let g_11a2 = GlobalCurveQ {
        label: "11a2",
        role: "borel_5_isogenous_codomain",
        a1: 0,
        a2: -1,
        a3: 1,
        a4: -7820,
        a6: -263580,
        conductor: 11,
    };
    let g_37a1 = GlobalCurveQ {
        label: "37a1",
        role: "non_cm_surjective",
        a1: 0,
        a2: 0,
        a3: 1,
        a4: -1,
        a6: 0,
        conductor: 37,
    };

    let mut used_11a1_p = Vec::new();
    let mut borel_11a1_curves = Vec::with_capacity(cfg.panel3_global_bits.len());
    let mut borel_audit_records = Vec::with_capacity(cfg.panel3_global_bits.len());
    let mut borel_small_k = 0usize;
    let mut borel_velu5_equiv_ok = 0usize;
    let mut borel_velu5_equiv_total = 0usize;
    let mut borel_velu5_j_match_count = 0usize;

    let mut pooled_scores_par =
        Vec::with_capacity(cfg.panel3_global_bits.len() * cfg.panel3_borel_samples_per_curve);
    let mut pooled_scores_msb =
        Vec::with_capacity(cfg.panel3_global_bits.len() * cfg.panel3_borel_samples_per_curve);
    let mut pooled_mi_counts = vec![vec![0u64; 2]; cfg.panel3_mi_bins];

    for (idx, &bits) in cfg.panel3_global_bits.iter().enumerate() {
        let (curve, ord, n, g) =
            sample_global_reduction(&g_11a1, 5, bits, &mut rng_11a1, &mut used_11a1_p);
        let n2_not_div = u128::from(ord) % (u128::from(n) * u128::from(n)) != 0;
        assert!(n2_not_div);
        let k_embed = mult_order_mod_prime(curve.p, n);
        if k_embed <= cfg.panel3_small_k_threshold {
            borel_small_k += 1;
        }

        // Find exact 5-torsion kernel generator T in E(F_p)[5]
        let mut t5 = PointFp::Inf;
        for _ in 0..256 {
            let pt = curve.random_point(&mut rng_leak);
            let cand = curve.mul(pt, n);
            if !matches!(cand, PointFp::Inf) && matches!(curve.mul(cand, 5), PointFp::Inf) {
                t5 = cand;
                break;
            }
        }
        assert!(!matches!(t5, PointFp::Inf));
        let phi5 = VeluIsogeny::from_kernel(curve, t5, 5);
        let c_11a2 = g_11a2.reduce_short_weierstrass(curve.p);
        let j_match = phi5.codomain.j_invariant() == c_11a2.j_invariant();
        if j_match {
            borel_velu5_j_match_count += 1;
        }
        // Check Velu 5-isogeny homomorphism equivariance phi5([k]G) == [k]phi5(G) on 20 random scalars
        let phi_g = phi5.eval(g);
        assert!(phi5.codomain.is_on_curve(phi_g));
        let mut eq_ok = 0usize;
        for _ in 0..20 {
            let k_t = rng_leak.gen_range_inclusive(1, n - 1);
            let lhs = phi5.eval(curve.mul(g, k_t));
            let rhs = phi5.codomain.mul(phi_g, k_t);
            if lhs == rhs {
                eq_ok += 1;
            }
        }
        borel_velu5_equiv_ok += eq_ok;
        borel_velu5_equiv_total += 20;

        // Sample 4,000 cold points Q = [k]G, evaluate x(phi_5(Q))/p, measure AUC & MI_bc vs parity/MSB of k
        let mut local_scores_par = Vec::with_capacity(cfg.panel3_borel_samples_per_curve);
        let mut local_mi_counts = vec![vec![0u64; 2]; cfg.panel3_mi_bins];
        let half_n = n / 2;
        for _ in 0..cfg.panel3_borel_samples_per_curve {
            let k_sec = rng_leak.gen_range_inclusive(1, n - 1);
            let q_pt = curve.mul(g, k_sec);
            let img = phi5.eval(q_pt);
            let x_norm = match img {
                PointFp::Aff(x, _) => (x as f64) / (curve.p as f64),
                PointFp::Inf => 0.0,
            };
            let par = (k_sec & 1) as u8;
            let msb = u8::from(k_sec > half_n);
            let bin = ((x_norm * (cfg.panel3_mi_bins as f64)).floor() as usize)
                .min(cfg.panel3_mi_bins - 1);
            local_scores_par.push((x_norm, par));
            pooled_scores_par.push((x_norm, par));
            pooled_scores_msb.push((x_norm, msb));
            local_mi_counts[bin][par as usize] += 1;
            pooled_mi_counts[bin][par as usize] += 1;
        }
        let auc_par = roc_auc(&local_scores_par);
        let (mi_raw, mi_bc) = mutual_info_bc(&local_mi_counts);

        borel_audit_records.push(Borel11a1AuditRecord {
            index: idx,
            bits,
            p: curve.p,
            n,
            k_embed,
            k_over_n: (k_embed as f64) / (n as f64),
            velu5_equiv_ok: eq_ok,
            velu5_equiv_total: 20,
            velu5_j_match_11a2: j_match,
            samples: cfg.panel3_borel_samples_per_curve,
            auc_parity: auc_par,
            mi_raw_bits: mi_raw,
            mi_bc_bits: mi_bc,
        });

        borel_11a1_curves.push(ColdCurveInstance {
            index: idx,
            family: "borel_11a1".to_string(),
            bits,
            curve,
            group_order: ord,
            n,
            cofactor: 5,
            g,
            n2_not_div_order: n2_not_div,
            k_embed,
            k_over_n: (k_embed as f64) / (n as f64),
            self_pairing_checked: 0,
            self_pairing_eq1: 0,
        });
    }

    let mut used_37a1_p = Vec::new();
    let mut surj_37a1_curves = Vec::with_capacity(cfg.panel3_global_bits.len());
    let mut surj_small_k = 0usize;
    for (idx, &bits) in cfg.panel3_global_bits.iter().enumerate() {
        let (curve, ord, n, g) =
            sample_global_reduction(&g_37a1, 1, bits, &mut rng_37a1, &mut used_37a1_p);
        let n2_not_div = u128::from(ord) % (u128::from(n) * u128::from(n)) != 0;
        let k_embed = mult_order_mod_prime(curve.p, n);
        if k_embed <= cfg.panel3_small_k_threshold {
            surj_small_k += 1;
        }
        surj_37a1_curves.push(ColdCurveInstance {
            index: idx,
            family: "surj_37a1".to_string(),
            bits,
            curve,
            group_order: ord,
            n,
            cofactor: 1,
            g,
            n2_not_div_order: n2_not_div,
            k_embed,
            k_over_n: (k_embed as f64) / (n as f64),
            self_pairing_checked: 0,
            self_pairing_eq1: 0,
        });
    }

    // Matched 16-curve subset of cold_curves (first 2 per bit size 12..15, 3 at 16..17, 2 at 18 => 16 curves)
    let matched_cold16: Vec<&ColdCurveInstance> = {
        let mut out = Vec::new();
        let mut need_counts = [0usize; 21];
        for &b in &cfg.panel3_global_bits {
            need_counts[b as usize] += 1;
        }
        let mut got = [0usize; 21];
        for c in &cold_curves {
            let b = c.bits as usize;
            if got[b] < need_counts[b] {
                out.push(c);
                got[b] += 1;
            }
        }
        out
    };

    let b11_xs: Vec<f64> = borel_11a1_curves.iter().map(|c| (c.n as f64).log2()).collect();
    let b11_ys: Vec<f64> = borel_11a1_curves.iter().map(|c| (c.k_embed as f64).log2()).collect();
    let b11_ratios: Vec<f64> = borel_11a1_curves.iter().map(|c| c.k_over_n).collect();

    let s37_xs: Vec<f64> = surj_37a1_curves.iter().map(|c| (c.n as f64).log2()).collect();
    let s37_ys: Vec<f64> = surj_37a1_curves.iter().map(|c| (c.k_embed as f64).log2()).collect();
    let s37_ratios: Vec<f64> = surj_37a1_curves.iter().map(|c| c.k_over_n).collect();

    let mc_xs: Vec<f64> = matched_cold16.iter().map(|c| (c.n as f64).log2()).collect();
    let mc_ys: Vec<f64> = matched_cold16.iter().map(|c| (c.k_embed as f64).log2()).collect();
    let mc_ratios: Vec<f64> = matched_cold16.iter().map(|c| c.k_over_n).collect();

    let pooled_auc_par = roc_auc(&pooled_scores_par);
    let pooled_auc_msb = roc_auc(&pooled_scores_msb);
    let (pooled_mi_raw, pooled_mi_bc) = mutual_info_bc(&pooled_mi_counts);

    Panel3Output {
        cold_curves,
        borel_11a1_curves,
        surj_37a1_curves,
        borel_audit_records,
        cold_n2_not_div_count,
        cold_small_k_count,
        cold_median_k_over_n: median_f64(&cold_ratios),
        cold_min_k,
        cold_max_k,
        cold_logk_vs_logn_ols: ols_fit(&cold_xs, &cold_ys),
        self_pairing_total,
        self_pairing_trivial_ok,
        self_pairing_mi_bits: sp_mi_raw,
        borel_11a1_median_k_over_n: median_f64(&b11_ratios),
        borel_11a1_logk_ols: ols_fit(&b11_xs, &b11_ys),
        borel_11a1_small_k_count: borel_small_k,
        surj_37a1_median_k_over_n: median_f64(&s37_ratios),
        surj_37a1_logk_ols: ols_fit(&s37_xs, &s37_ys),
        surj_37a1_small_k_count: surj_small_k,
        matched_cold16_median_k_over_n: median_f64(&mc_ratios),
        matched_cold16_logk_ols: ols_fit(&mc_xs, &mc_ys),
        borel_velu5_equiv_ok,
        borel_velu5_equiv_total,
        borel_velu5_j_match_count,
        borel_pooled_samples: pooled_scores_par.len(),
        borel_pooled_auc_parity: pooled_auc_par,
        borel_pooled_auc_msb: pooled_auc_msb,
        borel_pooled_mi_raw_bits: pooled_mi_raw,
        borel_pooled_mi_bc_bits: pooled_mi_bc,
    }
}

// ============================================================================
// Panel 4: End-to-End Live Benchmarks
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel4RhoCurveRow {
    pub index: usize,
    pub family: String,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub k_embed: u64,
    pub seeds_verified: usize,
    pub seeds_total: usize,
    pub mean_walk_ops: f64,
    pub mean_group_ops: f64,
    pub mean_s_factor: f64,
    pub total_restarts: u64,
    pub fpk_single_mul_floor: u64,
    pub fpk_miller_floor: u64,
}

#[derive(Clone, Debug)]
pub struct Panel4Output {
    pub cold_random_rows: Vec<Panel4RhoCurveRow>,
    pub borel_11a1_rows: Vec<Panel4RhoCurveRow>,
    pub surj_37a1_rows: Vec<Panel4RhoCurveRow>,
    pub cold_random_verified: usize,
    pub cold_random_total: usize,
    pub cold_random_mean_s: f64,
    pub cold_random_walk_ols: OlsFit,
    pub cold_random_group_ols: OlsFit,
    pub borel_11a1_verified: usize,
    pub borel_11a1_total: usize,
    pub borel_11a1_mean_s: f64,
    pub borel_11a1_walk_ols: OlsFit,
    pub borel_11a1_group_ols: OlsFit,
    pub surj_37a1_verified: usize,
    pub surj_37a1_total: usize,
    pub surj_37a1_mean_s: f64,
    pub surj_37a1_walk_ols: OlsFit,
    pub surj_37a1_group_ols: OlsFit,
    pub ratio_11a1_vs_37a1_s: f64,
    pub welch_z_11a1_vs_37a1: f64,
    pub ratio_11a1_vs_cold_s: f64,
    pub welch_z_11a1_vs_cold: f64,
    pub fpk_floor_curves_total: usize,
    pub fpk_floor_worse_than_rho_count: usize,
    pub fpk_single_mul_ols: OlsFit,
    pub fpk_miller_floor_ols: OlsFit,
    pub fpk_median_floor_over_sqrt_n: f64,
}

fn bench_rho_family(
    curves: &[ColdCurveInstance],
    seeds_per_curve: usize,
    target_seed: u64,
    walk_seed: u64,
) -> (Vec<Panel4RhoCurveRow>, Vec<f64>, usize, usize, OlsFit, OlsFit) {
    let mut rng_t = SplitMix64::new(target_seed);
    let mut rng_w = SplitMix64::new(walk_seed);
    let mut rows = Vec::with_capacity(curves.len());
    let mut all_s = Vec::with_capacity(curves.len() * seeds_per_curve);
    let mut xs = Vec::with_capacity(curves.len());
    let mut ys_w = Vec::with_capacity(curves.len());
    let mut ys_g = Vec::with_capacity(curves.len());
    let mut ver = 0usize;
    let mut tot = 0usize;

    for c in curves {
        let mut s_ok = 0usize;
        let mut sum_w = 0.0;
        let mut sum_g = 0.0;
        let mut sum_s = 0.0;
        let mut restarts = 0u64;
        for _ in 0..seeds_per_curve {
            let k_sec = rng_t.gen_range_inclusive(2, c.n - 2);
            let q = c.curve.mul(c.g, k_sec);
            let r = pollard_rho_w16_neg(&c.curve, c.g, q, c.n, rng_w.next_u64());
            assert!(r.verified && r.k_recovered == k_sec);
            s_ok += 1;
            ver += 1;
            tot += 1;
            sum_w += r.walk_ops as f64;
            sum_g += r.group_ops as f64;
            sum_s += r.s_factor;
            restarts += r.restarts;
            all_s.push(r.s_factor);
        }
        let sf = seeds_per_curve as f64;
        let mw = sum_w / sf;
        let mg = sum_g / sf;
        let ms = sum_s / sf;
        xs.push((c.n as f64).log2());
        ys_w.push(mw.log2());
        ys_g.push(mg.log2());
        let logn = u64::from(64 - c.n.leading_zeros());
        rows.push(Panel4RhoCurveRow {
            index: c.index,
            family: c.family.clone(),
            bits: c.bits,
            p: c.curve.p,
            n: c.n,
            k_embed: c.k_embed,
            seeds_verified: s_ok,
            seeds_total: seeds_per_curve,
            mean_walk_ops: mw,
            mean_group_ops: mg,
            mean_s_factor: ms,
            total_restarts: restarts,
            fpk_single_mul_floor: c.k_embed,
            fpk_miller_floor: c.k_embed.saturating_mul(logn),
        });
    }
    let ols_w = ols_fit(&xs, &ys_w);
    let ols_g = ols_fit(&xs, &ys_g);
    (rows, all_s, ver, tot, ols_w, ols_g)
}

pub fn run_panel4(cfg: &StudyConfig, p3: &Panel3Output) -> Panel4Output {
    let cold28 = &p3.cold_curves[..cfg.panel4_cold_bench_curves];
    let (cold_rows, cold_s, cold_ver, cold_tot, cold_w_ols, cold_g_ols) = bench_rho_family(
        cold28,
        cfg.panel4_rho_seeds,
        cfg.panel4_cold_rho_targets,
        cfg.panel4_cold_rho_walks,
    );
    let (b11_rows, b11_s, b11_ver, b11_tot, b11_w_ols, b11_g_ols) = bench_rho_family(
        &p3.borel_11a1_curves,
        cfg.panel4_rho_seeds,
        cfg.panel4_11a1_rho_targets,
        cfg.panel4_11a1_rho_walks,
    );
    let (s37_rows, s37_s, s37_ver, s37_tot, s37_w_ols, s37_g_ols) = bench_rho_family(
        &p3.surj_37a1_curves,
        cfg.panel4_rho_seeds,
        cfg.panel4_37a1_rho_targets,
        cfg.panel4_37a1_rho_walks,
    );

    let (m_11, m_37, z_11_37) = welch_z(&b11_s, &s37_s);
    let (_, m_cold, z_11_cold) = welch_z(&b11_s, &cold_s);

    // Cold F_{p^k} representation floor across all 32 cold curves (12b..20b)
    let mut xs_all = Vec::with_capacity(p3.cold_curves.len());
    let mut ys_single = Vec::with_capacity(p3.cold_curves.len());
    let mut ys_miller = Vec::with_capacity(p3.cold_curves.len());
    let mut floor_over_sqrt = Vec::with_capacity(p3.cold_curves.len());
    let mut worse_count = 0usize;
    for c in &p3.cold_curves {
        let logn = u64::from(64 - c.n.leading_zeros());
        let single_floor = c.k_embed as f64;
        let miller_floor = (c.k_embed.saturating_mul(logn)) as f64;
        // Compare against conservative rho cost 2.0 * sqrt(N)
        let sqrt_n = (c.n as f64).sqrt();
        if single_floor > sqrt_n {
            worse_count += 1;
        }
        floor_over_sqrt.push(single_floor / sqrt_n);
        xs_all.push((c.n as f64).log2());
        ys_single.push(single_floor.log2());
        ys_miller.push(miller_floor.log2());
    }

    Panel4Output {
        cold_random_rows: cold_rows,
        borel_11a1_rows: b11_rows,
        surj_37a1_rows: s37_rows,
        cold_random_verified: cold_ver,
        cold_random_total: cold_tot,
        cold_random_mean_s: m_cold,
        cold_random_walk_ols: cold_w_ols,
        cold_random_group_ols: cold_g_ols,
        borel_11a1_verified: b11_ver,
        borel_11a1_total: b11_tot,
        borel_11a1_mean_s: m_11,
        borel_11a1_walk_ols: b11_w_ols,
        borel_11a1_group_ols: b11_g_ols,
        surj_37a1_verified: s37_ver,
        surj_37a1_total: s37_tot,
        surj_37a1_mean_s: m_37,
        surj_37a1_walk_ols: s37_w_ols,
        surj_37a1_group_ols: s37_g_ols,
        ratio_11a1_vs_37a1_s: m_11 / m_37,
        welch_z_11a1_vs_37a1: z_11_37,
        ratio_11a1_vs_cold_s: m_11 / m_cold,
        welch_z_11a1_vs_cold: z_11_cold,
        fpk_floor_curves_total: p3.cold_curves.len(),
        fpk_floor_worse_than_rho_count: worse_count,
        fpk_single_mul_ols: ols_fit(&xs_all, &ys_single),
        fpk_miller_floor_ols: ols_fit(&xs_all, &ys_miller),
        fpk_median_floor_over_sqrt_n: median_f64(&floor_over_sqrt),
    }
}
