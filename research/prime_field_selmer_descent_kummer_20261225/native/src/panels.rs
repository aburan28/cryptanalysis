//! Panels 1, 2, and 3 execution harnesses, cold E2E solvers (C_d, C_3, Pollard rho),
//! statistical tests (KS, 16-bin chi^2, mutual information, OLS with 95% CIs),
//! and zero-dependency JSON serialization.

use std::collections::HashMap;
use std::time::Instant;

use crate::bigint::{ec_q_add, ec_q_mul, ec_q_on_curve, BigRat, PointQ};
use crate::covers::{
    lll_2d_bit_height, lll_3d_bit_height, naive_bit_height, CubicCover, QuarticCover,
};
use crate::fp::{
    cubic_char, gcd_u64, is_prime_u64, legendre, mod_add, mod_inv, mod_mul, mod_sub,
    next_prime_in_bits, CurveFp, Fp3, PointFp, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub panel1_prime_curves: u64,
    pub panel1_cover_verify: u64,
    pub panel1_lift_targets: u64,
    pub panel2_prime_curves: u64,
    pub panel2_cofactor2_curves: u64,
    pub panel2_cofactor3_curves: u64,
    pub panel2_kummer_samples: u64,
    pub panel3_rho_targets: u64,
    pub panel3_cd_e2e_targets: u64,
    pub panel3_c3_e2e_targets: u64,
    pub panel3_null_fb_samples: u64,
}

impl SeedsConfig {
    /// Minimal zero-dependency parser for the frozen `SEEDS.json` integer seed keys.
    pub fn parse_from_str(text: &str) -> Self {
        let extract = |key: &str| -> u64 {
            let needle = format!("\"{key}\"");
            let idx = text
                .find(&needle)
                .unwrap_or_else(|| panic!("missing seed key {key} in SEEDS.json"));
            let rest = &text[idx + needle.len()..];
            let colon = rest.find(':').expect("colon after key");
            let num_part = rest[colon + 1..].trim_start();
            let end = num_part
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(num_part.len());
            num_part[..end]
                .parse::<u64>()
                .unwrap_or_else(|_| panic!("invalid integer for {key}"))
        };
        Self {
            panel1_prime_curves: extract("panel1_prime_curves"),
            panel1_cover_verify: extract("panel1_cover_verify"),
            panel1_lift_targets: extract("panel1_lift_targets"),
            panel2_prime_curves: extract("panel2_prime_curves"),
            panel2_cofactor2_curves: extract("panel2_cofactor2_curves"),
            panel2_cofactor3_curves: extract("panel2_cofactor3_curves"),
            panel2_kummer_samples: extract("panel2_kummer_samples"),
            panel3_rho_targets: extract("panel3_rho_targets"),
            panel3_cd_e2e_targets: extract("panel3_cd_e2e_targets"),
            panel3_c3_e2e_targets: extract("panel3_c3_e2e_targets"),
            panel3_null_fb_samples: extract("panel3_null_fb_samples"),
        }
    }
}

#[derive(Clone, Debug)]
pub struct EqPositiveControlRow {
    pub name: String,
    pub a: i64,
    pub b: i64,
    pub x_r: i64,
    pub y_r: i64,
    pub base_mult: u64,
    pub h_base: f64,
    pub h_2base: f64,
    pub h_3base: f64,
    pub ratio_2x: f64,
    pub ratio_3x: f64,
    pub max_bits_3base: usize,
    pub passed: bool,
}

#[derive(Clone, Debug)]
pub struct PrimeOrderCurve {
    pub bits: u32,
    pub curve: CurveFp,
    pub n: u64,
    pub gen: PointFp,
}

#[derive(Clone, Debug)]
pub struct Panel1CurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub cd_parity_ok: usize,
    pub c3_parity_ok: usize,
    pub ratio_naive: [f64; 4], // m in {2,3,5,7}
    pub ratio_lll2_e: [f64; 4],
    pub ratio_lll2_cd: [f64; 4],
    pub ratio_lll3_c3: [f64; 4],
    pub ks_m2: f64,
    pub chi2_16_m2: f64,
    pub entropy_16_m2: f64,
    pub ks_m3: f64,
    pub chi2_16_m3: f64,
    pub entropy_16_m3: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub category: String, // "prime_order", "cofactor2", "cofactor3"
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub group_order: u64,
    pub prime_subgroup_order: u64,
    pub full_group_recovery_rate: Option<f64>,
    pub full_group_mi_bits: Option<f64>,
    pub legendre_prod_ok_rate: Option<f64>,
    pub prime_subgroup_trivial_rate: f64,
    pub prime_subgroup_mi_bits: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub fb_size: usize,
    pub rho_solved: usize,
    pub rho_trials: usize,
    pub rho_ops30: f64,
    pub rho_mean_ms: f64,
    pub cd_solved: usize,
    pub cd_trials: usize,
    pub cd_mean_ops: f64,
    pub cd_mean_ms: f64,
    pub cd_hit_z: f64,
    pub c3_solved: usize,
    pub c3_trials: usize,
    pub c3_mean_ops: f64,
    pub c3_mean_ms: f64,
    pub c3_hit_z: f64,
    pub c3_collinear_verified: usize,
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub label: String,
    pub intercept: f64,
    pub slope: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r_squared: f64,
}

#[derive(Clone, Debug)]
pub struct FullResults {
    pub elapsed_s: f64,
    pub panel1_eq_rows: Vec<EqPositiveControlRow>,
    pub panel1_fp_rows: Vec<Panel1CurveRow>,
    pub panel2_rows: Vec<Panel2CurveRow>,
    pub panel3_rows: Vec<Panel3CurveRow>,
    pub panel3_ols_rho: OlsFit,
    pub panel3_ols_cd: OlsFit,
    pub panel3_ols_c3: OlsFit,
    pub falsifier_triggered: bool,
}

pub fn run_panel1_eq_positive_controls() -> Vec<EqPositiveControlRow> {
    let specs: [(&str, i64, i64, i64, i64); 10] = [
        ("E01_mordell_m2", 0, -2, 3, 5),
        ("E02_mordell_17", 0, 17, -2, 3),
        ("E03_37a1_sw", -1, 1, 1, 1),
        ("E04_cong5", -25, 0, -4, 6),
        ("E05_cong6", -36, 0, -3, 9),
        ("E06_m4_4", -4, 4, 2, 2),
        ("E07_m7_10", -7, 10, 1, 2),
        ("E08_p7_1", 7, 1, 0, 1),
        ("E09_p3_5", 3, 5, -1, 1),
        ("E10_p2_1", 2, 1, 0, 1),
    ];

    let mut rows = Vec::with_capacity(10);
    for &(name, a, b, x_r, y_r) in &specs {
        let disc = 4i128 * (a as i128).pow(3) + 27i128 * (b as i128).pow(2);
        assert_ne!(disc, 0, "singular E(Q) curve {name}");
        let r = PointQ::Affine {
            x: BigRat::from_i64(x_r),
            y: BigRat::from_i64(y_r),
        };
        assert!(ec_q_on_curve(&r, a, b), "R not on {name}");
        // Verify non-torsion (Mazur's bound: no rational torsion has order > 12)
        for m in 1..=12u64 {
            assert_ne!(ec_q_mul(m, &r, a), PointQ::Infinity, "torsion on {name}");
        }
        // Choose least dyadic multiple 2^s >= 4 with h(P0) >= 20.0 (bounded s <= 6)
        let mut mult = 4u64;
        let mut p0 = ec_q_mul(mult, &r, a);
        for _ in 0..4 {
            let h0 = match &p0 {
                PointQ::Affine { x, .. } => x.weil_height(),
                PointQ::Infinity => 0.0,
            };
            if h0 >= 20.0 {
                break;
            }
            mult *= 2;
            p0 = ec_q_add(&p0, &p0, a);
        }
        let p2 = ec_q_add(&p0, &p0, a);
        let p3 = ec_q_add(&p2, &p0, a);
        assert!(ec_q_on_curve(&p0, a, b));
        assert!(ec_q_on_curve(&p2, a, b));
        assert!(ec_q_on_curve(&p3, a, b));

        let h_base = match &p0 {
            PointQ::Affine { x, .. } => x.weil_height(),
            _ => unreachable!(),
        };
        let h_2base = match &p2 {
            PointQ::Affine { x, .. } => x.weil_height(),
            _ => unreachable!(),
        };
        let (h_3base, max_bits_3base) = match &p3 {
            PointQ::Affine { x, .. } => (x.weil_height(), x.max_bit_len()),
            _ => unreachable!(),
        };
        let ratio_2x = h_2base / h_base;
        let ratio_3x = h_3base / h_base;
        let passed = (3.90..=4.10).contains(&ratio_2x) && (8.75..=9.25).contains(&ratio_3x);
        rows.push(EqPositiveControlRow {
            name: name.to_string(),
            a,
            b,
            x_r,
            y_r,
            base_mult: mult,
            h_base,
            h_2base,
            h_3base,
            ratio_2x,
            ratio_3x,
            max_bits_3base,
            passed,
        });
    }
    rows
}

fn generate_prime_order_curves(
    bit_counts: &[(u32, usize)],
    seed: u64,
) -> Vec<PrimeOrderCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::new();
    for &(bits, count) in bit_counts {
        let mut found = 0usize;
        let mut prime_step = 0u64;
        let mut guard = 0usize;
        while found < count {
            assert!(guard < 50_000, "prime-order curve search cap exceeded");
            guard += 1;
            let p = next_prime_in_bits(bits, 17 + prime_step * 97, false);
            prime_step += 1;
            for b_try in 1..400u64 {
                let a = (rng.gen_range(p - 1) + 1) % p;
                let b = (b_try + rng.gen_range(p - 1)) % p;
                let curve = CurveFp { p, a, b };
                if !curve.is_nonsingular() {
                    continue;
                }
                let n = curve.count_points_exact(&mut rng);
                if n > 10 && is_prime_u64(n) && gcd_u64(210, n) == 1 && n != p {
                    let gen = curve.random_point(&mut rng);
                    assert_eq!(curve.mul(n, gen), PointFp::Infinity);
                    out.push(PrimeOrderCurve { bits, curve, n, gen });
                    found += 1;
                    break;
                }
            }
        }
    }
    out
}

/// Kolmogorov-Smirnov `D_KS` against `Uniform[0, 1]`, 16-bin Pearson `chi^2`, and 16-bin Shannon entropy.
fn uniformity_stats(vals: &[f64]) -> (f64, f64, f64) {
    let n = vals.len() as f64;
    let mut sorted = vals.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut d_ks = 0.0f64;
    for (i, &v) in sorted.iter().enumerate() {
        let ecdf_hi = ((i + 1) as f64) / n;
        let ecdf_lo = (i as f64) / n;
        d_ks = d_ks.max((ecdf_hi - v).abs()).max((v - ecdf_lo).abs());
    }
    let mut bins = [0usize; 16];
    for &v in vals {
        let idx = ((v * 16.0).floor() as usize).min(15);
        bins[idx] += 1;
    }
    let expected = n / 16.0;
    let mut chi2 = 0.0f64;
    let mut entropy = 0.0f64;
    for &c in &bins {
        let diff = (c as f64) - expected;
        chi2 += (diff * diff) / expected;
        if c > 0 {
            let prob = (c as f64) / n;
            entropy -= prob * prob.log2();
        }
    }
    (d_ks, chi2, entropy)
}

pub fn run_panel1_fp_audit(
    curves: &[PrimeOrderCurve],
    seed_verify: u64,
    seed_targets: u64,
) -> Vec<Panel1CurveRow> {
    let mut rng_ver = SplitMix64::new(seed_verify);
    let mut rng_tgt = SplitMix64::new(seed_targets);
    let mut rows = Vec::with_capacity(curves.len());
    let ms = [2u64, 3, 5, 7];

    for pc in curves {
        let c = pc.curve;
        let p = c.p;
        let n = pc.n;
        let base = c.mul(1 + rng_ver.gen_range(n - 1), pc.gen);
        let qcov = QuarticCover::from_curve_and_basepoint(c, base);
        let (i_val, j_val) = qcov.cremona_invariants();
        assert_eq!(i_val, mod_sub(0, mod_mul(3, c.a, p), p));
        assert_eq!(j_val, mod_sub(0, mod_mul(27, c.b, p), p));
        let ccov = CubicCover::from_curve(c);

        // 1,000 exact algebraic parity checks each on C_d and C_3
        let mut cd_ok = 0usize;
        let mut c3_ok = 0usize;
        let mut tries = 0usize;
        while cd_ok < 1000 && tries < 5000 {
            tries += 1;
            let k = 1 + rng_ver.gen_range(n - 1);
            let pt = c.mul(k, pc.gen);
            if let Some((u, v)) = qcov.psi_from_e(pt) {
                if v != 0
                    && qcov.on_quartic(u, v)
                    && qcov.psi_to_e(u, v) == pt
                    && qcov.phi2_covariant(u, v) == c.mul(2, pt)
                {
                    cd_ok += 1;
                }
            }
        }
        tries = 0;
        while c3_ok < 1000 && tries < 5000 {
            tries += 1;
            let k1 = 1 + rng_ver.gen_range(n - 1);
            let k2 = 1 + rng_ver.gen_range(n - 1);
            let pt1 = c.mul(k1, pc.gen);
            let pt2 = c.mul(k2, pc.gen);
            let pt3 = c.neg(c.add(pt1, pt2));
            let c1 = ccov.psi_from_e(pt1);
            let c2 = ccov.psi_from_e(pt2);
            let c3 = ccov.psi_from_e(pt3);
            if ccov.eval_f(c1.0, c1.1, c1.2) == 0
                && ccov.psi_to_e(c1.0, c1.1, c1.2) == pt1
                && ccov.phi3_to_e(c1.0, c1.1, c1.2) == c.mul(3, pt1)
                && ccov.collinear_det(c1, c2, c3) == 0
            {
                c3_ok += 1;
            }
        }

        // Lift-height audit across 250 targets and m in {2, 3, 5, 7}
        let inv_ms: [u64; 4] = [
            mod_inv(2, n).unwrap(),
            mod_inv(3, n).unwrap(),
            mod_inv(5, n).unwrap(),
            mod_inv(7, n).unwrap(),
        ];
        let mut sum_q_naive = 0.0f64;
        let mut sum_q_lll2_e = 0.0f64;
        let mut sum_q_lll2_cd = 0.0f64;
        let mut cnt_q_cd = 0usize;
        let mut sum_q_lll3_c3 = 0.0f64;
        let mut cnt_q_c3 = 0usize;

        let mut sum_rm_naive = [0.0f64; 4];
        let mut sum_rm_lll2_e = [0.0f64; 4];
        let mut sum_rm_lll2_cd = [0.0f64; 4];
        let mut cnt_rm_cd = [0usize; 4];
        let mut sum_rm_lll3_c3 = [0.0f64; 4];
        let mut cnt_rm_c3 = [0usize; 4];

        let mut unif_m2 = Vec::with_capacity(250);
        let mut unif_m3 = Vec::with_capacity(250);

        for _ in 0..250 {
            let k = 1 + rng_tgt.gen_range(n - 1);
            let q = c.mul(k, pc.gen);
            if let PointFp::Affine { x: xq, .. } = q {
                sum_q_naive += naive_bit_height(xq, p);
                sum_q_lll2_e += lll_2d_bit_height(xq, p);
            }
            if let Some((uq, _)) = qcov.psi_from_e(q) {
                sum_q_lll2_cd += lll_2d_bit_height(uq, p);
                cnt_q_cd += 1;
            }
            let (cuq, cvq, cwq) = ccov.psi_from_e(q);
            if cwq == 1 {
                sum_q_lll3_c3 += lll_3d_bit_height(cuq, cvq, p);
                cnt_q_c3 += 1;
            }

            for (mi, &inv_m) in inv_ms.iter().enumerate() {
                let km = mod_mul(k, inv_m, n);
                let rm = c.mul(km, pc.gen);
                debug_assert_eq!(c.mul(ms[mi], rm), q);
                if let PointFp::Affine { x: xrm, .. } = rm {
                    sum_rm_naive[mi] += naive_bit_height(xrm, p);
                    sum_rm_lll2_e[mi] += lll_2d_bit_height(xrm, p);
                    if mi == 0 {
                        unif_m2.push((xrm as f64) / (p as f64));
                    } else if mi == 1 {
                        unif_m3.push((xrm as f64) / (p as f64));
                    }
                }
                if let Some((urm, _)) = qcov.psi_from_e(rm) {
                    sum_rm_lll2_cd[mi] += lll_2d_bit_height(urm, p);
                    cnt_rm_cd[mi] += 1;
                }
                let (curm, cvrm, cwrm) = ccov.psi_from_e(rm);
                if cwrm == 1 {
                    sum_rm_lll3_c3[mi] += lll_3d_bit_height(curm, cvrm, p);
                    cnt_rm_c3[mi] += 1;
                }
            }
        }

        let mean_q_cd = sum_q_lll2_cd / (cnt_q_cd.max(1) as f64);
        let mean_q_c3 = sum_q_lll3_c3 / (cnt_q_c3.max(1) as f64);

        let mut ratio_naive = [0.0f64; 4];
        let mut ratio_lll2_e = [0.0f64; 4];
        let mut ratio_lll2_cd = [0.0f64; 4];
        let mut ratio_lll3_c3 = [0.0f64; 4];
        for mi in 0..4 {
            ratio_naive[mi] = sum_rm_naive[mi] / sum_q_naive;
            ratio_lll2_e[mi] = sum_rm_lll2_e[mi] / sum_q_lll2_e;
            ratio_lll2_cd[mi] = (sum_rm_lll2_cd[mi] / (cnt_rm_cd[mi].max(1) as f64)) / mean_q_cd;
            ratio_lll3_c3[mi] = (sum_rm_lll3_c3[mi] / (cnt_rm_c3[mi].max(1) as f64)) / mean_q_c3;
        }
        let (ks_m2, chi2_16_m2, entropy_16_m2) = uniformity_stats(&unif_m2);
        let (ks_m3, chi2_16_m3, entropy_16_m3) = uniformity_stats(&unif_m3);

        rows.push(Panel1CurveRow {
            bits: pc.bits,
            p,
            a: c.a,
            b: c.b,
            n,
            cd_parity_ok: cd_ok,
            c3_parity_ok: c3_ok,
            ratio_naive,
            ratio_lll2_e,
            ratio_lll2_cd,
            ratio_lll3_c3,
            ks_m2,
            chi2_16_m2,
            entropy_16_m2,
            ks_m3,
            chi2_16_m3,
            entropy_16_m3,
        });
    }
    rows
}

/// Exact empirical mutual information `I(X; Y)` in bits from paired discrete observations.
fn mutual_info_bits(pairs: &[(u64, u64)]) -> f64 {
    let n = pairs.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut c_xy: HashMap<(u64, u64), usize> = HashMap::new();
    let mut c_x: HashMap<u64, usize> = HashMap::new();
    let mut c_y: HashMap<u64, usize> = HashMap::new();
    for &(x, y) in pairs {
        *c_xy.entry((x, y)).or_insert(0) += 1;
        *c_x.entry(x).or_insert(0) += 1;
        *c_y.entry(y).or_insert(0) += 1;
    }
    let mut mi = 0.0f64;
    for (&(x, y), &cnt) in &c_xy {
        let p_xy = (cnt as f64) / n;
        let p_x = (c_x[&x] as f64) / n;
        let p_y = (c_y[&y] as f64) / n;
        mi += p_xy * (p_xy / (p_x * p_y)).log2();
    }
    if mi.abs() < 1e-12 {
        0.0
    } else {
        mi
    }
}

/// Evaluate exact 2-descent Kummer map `delta_2(P) = (chi_2(x-e1), chi_2(x-e2), chi_2(x-e3))`
/// on a curve `y^2 = (x - e1)(x - e2)(x - e3)`.
fn delta2_eval(pt: PointFp, e: [u64; 3], p: u64) -> [i8; 3] {
    match pt {
        PointFp::Infinity => [1, 1, 1],
        PointFp::Affine { x, .. } => {
            let mut out = [0i8; 3];
            for i in 0..3 {
                if x == e[i] {
                    let j = (i + 1) % 3;
                    let k = (i + 2) % 3;
                    let d1 = mod_sub(e[i], e[j], p);
                    let d2 = mod_sub(e[i], e[k], p);
                    out[i] = legendre(mod_mul(d1, d2, p), p);
                } else {
                    out[i] = legendre(mod_sub(x, e[i], p), p);
                }
            }
            out
        }
    }
}

fn encode_delta2(v: [i8; 3]) -> u64 {
    let b0 = if v[0] == 1 { 0u64 } else { 1 };
    let b1 = if v[1] == 1 { 0u64 } else { 1 };
    let b2 = if v[2] == 1 { 0u64 } else { 1 };
    (b0 << 2) | (b1 << 1) | b2
}

/// Exact 3-descent Kummer coboundary `delta_3(P) = t_T(P)^{(p-1)/3} mod p`
/// with homomorphic shift if `P == T` or `P == O`.
fn delta3_eval(curve: &CurveFp, pt: PointFp, t_pt: (u64, u64), lam_t: u64, shift: PointFp) -> u64 {
    let p = curve.p;
    let raw = |q: PointFp| -> Option<u64> {
        match q {
            PointFp::Infinity => Some(1),
            PointFp::Affine { x, y } => {
                let val = mod_sub(
                    mod_sub(y, t_pt.1, p),
                    mod_mul(lam_t, mod_sub(x, t_pt.0, p), p),
                    p,
                );
                if val == 0 {
                    None
                } else {
                    Some(cubic_char(val, p))
                }
            }
        }
    };
    if let Some(v) = raw(pt) {
        return v;
    }
    let ps = curve.add(pt, shift);
    let num = raw(ps).expect("shifted point not on tangent");
    let den = raw(shift).expect("shift not on tangent");
    mod_mul(num, mod_inv(den, p).unwrap(), p)
}

pub fn run_panel2_kummer_selmer(seeds: &SeedsConfig) -> Vec<Panel2CurveRow> {
    let mut rows = Vec::with_capacity(48);
    let mut rng_samp = SplitMix64::new(seeds.panel2_kummer_samples);

    // 1. 24 pure prime-order curves (gcd(6, N) = 1)
    let prime_curves = generate_prime_order_curves(
        &[(12, 4), (14, 5), (16, 5), (18, 5), (20, 5)],
        seeds.panel2_prime_curves,
    );
    for pc in &prime_curves {
        let c = pc.curve;
        assert!(!c.has_rational_2_torsion());
        assert!(!c.has_rational_3_torsion_order(pc.n));
        let mut triv = 0usize;
        let mut pairs = Vec::with_capacity(200);
        for _ in 0..200 {
            let k = 1 + rng_samp.gen_range(pc.n - 1);
            let pt = c.mul(k, pc.gen);
            let d = match pt {
                PointFp::Affine { x, .. } => Fp3::kummer_delta2_fp3(x, c.a, c.b, c.p),
                PointFp::Infinity => Fp3::one(),
            };
            let is_one = d == Fp3::one();
            if is_one {
                triv += 1;
            }
            pairs.push((k % 2, if is_one { 0 } else { 1 }));
        }
        rows.push(Panel2CurveRow {
            category: "prime_order".to_string(),
            bits: pc.bits,
            p: c.p,
            a: c.a,
            b: c.b,
            group_order: pc.n,
            prime_subgroup_order: pc.n,
            full_group_recovery_rate: None,
            full_group_mi_bits: None,
            legendre_prod_ok_rate: None,
            prime_subgroup_trivial_rate: (triv as f64) / 200.0,
            prime_subgroup_mi_bits: mutual_info_bits(&pairs),
        });
    }

    // 2. 12 cofactor-2 curves (#E = 4 * N, N odd prime, full rational 2-torsion E[2](F_p) = (Z/2Z)^2)
    let mut rng_c2 = SplitMix64::new(seeds.panel2_cofactor2_curves);
    let c2_counts: [(u32, usize); 5] = [(12, 2), (14, 2), (16, 3), (18, 3), (20, 2)];
    for &(bits, count) in &c2_counts {
        let mut found = 0usize;
        let mut p_step = 0u64;
        let mut guard = 0usize;
        while found < count {
            assert!(guard < 50_000, "cofactor-2 search cap exceeded");
            guard += 1;
            let p = next_prime_in_bits(bits, 53 + p_step * 101, false);
            p_step += 1;
            for _ in 0..300 {
                let e1 = 1 + rng_c2.gen_range(p - 2);
                let e2 = 1 + rng_c2.gen_range(p - 2);
                let e3 = mod_sub(0, mod_add(e1, e2, p), p);
                if e1 == e2 || e1 == e3 || e2 == e3 {
                    continue;
                }
                let a = mod_add(
                    mod_mul(e1, e2, p),
                    mod_add(mod_mul(e2, e3, p), mod_mul(e3, e1, p), p),
                    p,
                );
                let b = mod_sub(0, mod_mul(e1, mod_mul(e2, e3, p), p), p);
                let curve = CurveFp { p, a, b };
                if !curve.is_nonsingular() {
                    continue;
                }
                let ord = curve.count_points_exact(&mut rng_c2);
                if ord.is_multiple_of(4) {
                    let n_sub = ord / 4;
                    if n_sub > 10 && is_prime_u64(n_sub) && n_sub % 2 == 1 {
                        // Find generator of prime-order subgroup E[N]
                        let mut g_sub = PointFp::Infinity;
                        for _ in 0..100 {
                            let pt = curve.random_point(&mut rng_c2);
                            let cand = curve.mul(4, pt);
                            if cand != PointFp::Infinity {
                                g_sub = cand;
                                break;
                            }
                        }
                        if g_sub == PointFp::Infinity {
                            continue;
                        }
                        assert_eq!(curve.mul(n_sub, g_sub), PointFp::Infinity);
                        let t1 = PointFp::Affine { x: e1, y: 0 };
                        let g_full = curve.add(t1, g_sub);
                        let roots = [e1, e2, e3];

                        // Check full group <T1 + G_sub> (order 2*N): 300 balanced samples (150 even, 150 odd)
                        let mut full_pairs = Vec::with_capacity(300);
                        let mut prod_ok = 0usize;
                        let mut rec_ok = 0usize;
                        for idx in 0..300u64 {
                            let k = if idx % 2 == 0 {
                                2 * (1 + rng_samp.gen_range(n_sub - 1))
                            } else {
                                2 * (1 + rng_samp.gen_range(n_sub - 1)) + 1
                            };
                            let pt = curve.mul(k, g_full);
                            let d2 = delta2_eval(pt, roots, p);
                            if (d2[0] as i32) * (d2[1] as i32) * (d2[2] as i32) == 1 {
                                prod_ok += 1;
                            }
                            let is_triv = d2 == [1, 1, 1];
                            let pred_parity = if is_triv { 0u64 } else { 1u64 };
                            if pred_parity == k % 2 {
                                rec_ok += 1;
                            }
                            full_pairs.push((k % 2, encode_delta2(d2)));
                        }

                        // Check prime-order subgroup E[N]: 300 samples
                        let mut sub_pairs = Vec::with_capacity(300);
                        let mut sub_triv = 0usize;
                        for _ in 0..300 {
                            let k = 1 + rng_samp.gen_range(n_sub - 1);
                            let pt = curve.mul(k, g_sub);
                            let d2 = delta2_eval(pt, roots, p);
                            if d2 == [1, 1, 1] {
                                sub_triv += 1;
                            }
                            sub_pairs.push((k % 2, encode_delta2(d2)));
                        }

                        rows.push(Panel2CurveRow {
                            category: "cofactor2".to_string(),
                            bits,
                            p,
                            a,
                            b,
                            group_order: ord,
                            prime_subgroup_order: n_sub,
                            full_group_recovery_rate: Some((rec_ok as f64) / 300.0),
                            full_group_mi_bits: Some(mutual_info_bits(&full_pairs)),
                            legendre_prod_ok_rate: Some((prod_ok as f64) / 300.0),
                            prime_subgroup_trivial_rate: (sub_triv as f64) / 300.0,
                            prime_subgroup_mi_bits: mutual_info_bits(&sub_pairs),
                        });
                        found += 1;
                        break;
                    }
                }
            }
        }
    }

    // 3. 12 cofactor-3 curves (p == 1 mod 3, #E = 3 * N, N prime, rational 3-torsion T)
    let mut rng_c3 = SplitMix64::new(seeds.panel2_cofactor3_curves);
    let c3_counts: [(u32, usize); 5] = [(12, 2), (14, 2), (16, 3), (18, 3), (20, 2)];
    for &(bits, count) in &c3_counts {
        let mut found = 0usize;
        let mut p_step = 0u64;
        let mut guard = 0usize;
        while found < count {
            assert!(guard < 50_000, "cofactor-3 search cap exceeded");
            guard += 1;
            let p = next_prime_in_bits(bits, 71 + p_step * 109, true);
            p_step += 1;
            let inv3 = mod_inv(3, p).unwrap();
            for _ in 0..300 {
                // Parametrize curve with rational 3-torsion T=(xT, yT) and tangent slope lamT:
                // [2]T = -T <=> lamT^2 = 3*xT => xT = lamT^2 / 3.
                let lam_t = 1 + rng_c3.gen_range(p - 2);
                let y_t = 1 + rng_c3.gen_range(p - 2);
                let x_t = mod_mul(mod_mul(lam_t, lam_t, p), inv3, p);
                let a = mod_sub(
                    mod_mul(2, mod_mul(y_t, lam_t, p), p),
                    mod_mul(3, mod_mul(x_t, x_t, p), p),
                    p,
                );
                let x3 = mod_mul(mod_mul(x_t, x_t, p), x_t, p);
                let b = mod_sub(
                    mod_sub(mod_mul(y_t, y_t, p), x3, p),
                    mod_mul(a, x_t, p),
                    p,
                );
                let curve = CurveFp { p, a, b };
                if !curve.is_nonsingular() {
                    continue;
                }
                let t_pt = PointFp::Affine { x: x_t, y: y_t };
                if curve.mul(3, t_pt) != PointFp::Infinity {
                    continue;
                }
                let ord = curve.count_points_exact(&mut rng_c3);
                if ord.is_multiple_of(3) {
                    let n_sub = ord / 3;
                    if n_sub > 10 && is_prime_u64(n_sub) && !n_sub.is_multiple_of(3) {
                        let mut g_sub = PointFp::Infinity;
                        for _ in 0..100 {
                            let pt = curve.random_point(&mut rng_c3);
                            let cand = curve.mul(3, pt);
                            if cand != PointFp::Infinity {
                                g_sub = cand;
                                break;
                            }
                        }
                        if g_sub == PointFp::Infinity {
                            continue;
                        }
                        assert_eq!(curve.mul(n_sub, g_sub), PointFp::Infinity);
                        let g_full = curve.add(t_pt, g_sub);
                        // Pick shift S not in {O, T, -T}
                        let shift = g_sub;
                        let d3_g1 = delta3_eval(&curve, g_full, (x_t, y_t), lam_t, shift);
                        let d3_g2 = delta3_eval(&curve, curve.mul(2, g_full), (x_t, y_t), lam_t, shift);
                        assert_ne!(d3_g1, 1);
                        assert_ne!(d3_g2, 1);
                        assert_ne!(d3_g1, d3_g2);

                        // Full group <G_full> (order 3*N): 300 balanced samples (100 each mod 3)
                        let mut full_pairs = Vec::with_capacity(300);
                        let mut rec_ok = 0usize;
                        for idx in 0..300u64 {
                            let residue = idx % 3;
                            let k = 3 * (1 + rng_samp.gen_range(n_sub - 1)) + residue;
                            let pt = curve.mul(k, g_full);
                            let val = delta3_eval(&curve, pt, (x_t, y_t), lam_t, shift);
                            let pred = if val == 1 {
                                0u64
                            } else if val == d3_g1 {
                                1u64
                            } else {
                                2u64
                            };
                            if pred == residue {
                                rec_ok += 1;
                            }
                            full_pairs.push((residue, val));
                        }

                        // Prime-order subgroup E[N]: 300 samples
                        let mut sub_pairs = Vec::with_capacity(300);
                        let mut sub_triv = 0usize;
                        for _ in 0..300 {
                            let k = 1 + rng_samp.gen_range(n_sub - 1);
                            let pt = curve.mul(k, g_sub);
                            let val = delta3_eval(&curve, pt, (x_t, y_t), lam_t, shift);
                            if val == 1 {
                                sub_triv += 1;
                            }
                            sub_pairs.push((k % 3, val));
                        }

                        rows.push(Panel2CurveRow {
                            category: "cofactor3".to_string(),
                            bits,
                            p,
                            a,
                            b,
                            group_order: ord,
                            prime_subgroup_order: n_sub,
                            full_group_recovery_rate: Some((rec_ok as f64) / 300.0),
                            full_group_mi_bits: Some(mutual_info_bits(&full_pairs)),
                            legendre_prod_ok_rate: None,
                            prime_subgroup_trivial_rate: (sub_triv as f64) / 300.0,
                            prime_subgroup_mi_bits: mutual_info_bits(&sub_pairs),
                        });
                        found += 1;
                        break;
                    }
                }
            }
        }
    }

    rows
}

/// Matched `W = 16` cycle-free Teske adding walk Pollard rho (Brent's cycle detection).
fn pollard_rho_w16(
    pc: &PrimeOrderCurve,
    target: PointFp,
    rng: &mut SplitMix64,
) -> Option<(u64, u64)> {
    let c = pc.curve;
    let n = pc.n;
    let max_steps = (40.0 * (n as f64).sqrt()).ceil() as u64 + 500;
    let mut total_ops = 0u64;

    for _restart in 0..16 {
        let mut steps_pt = [PointFp::Infinity; 16];
        let mut steps_a = [0u64; 16];
        let mut steps_b = [0u64; 16];
        for j in 0..16 {
            let aj = 1 + rng.gen_range(n - 1);
            let bj = 1 + rng.gen_range(n - 1);
            steps_a[j] = aj;
            steps_b[j] = bj;
            steps_pt[j] = c.add(c.mul(aj, pc.gen), c.mul(bj, target));
        }

        let step_fn = |pt: PointFp, a: u64, b: u64| -> (PointFp, u64, u64) {
            let idx = match pt {
                PointFp::Infinity => 0usize,
                PointFp::Affine { x, .. } => (x & 15) as usize,
            };
            (
                c.add(pt, steps_pt[idx]),
                mod_add(a, steps_a[idx], n),
                mod_add(b, steps_b[idx], n),
            )
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let mut tort_pt = c.add(c.mul(a0, pc.gen), c.mul(b0, target));
        let mut tort_a = a0;
        let mut tort_b = b0;

        let (mut hare_pt, mut hare_a, mut hare_b) = step_fn(tort_pt, tort_a, tort_b);
        total_ops += 1;

        let mut power = 1u64;
        let mut lam = 1u64;

        while total_ops < max_steps {
            if tort_pt == hare_pt {
                let db = mod_sub(hare_b, tort_b, n);
                if db != 0 {
                    let da = mod_sub(tort_a, hare_a, n);
                    let k = mod_mul(da, mod_inv(db, n).unwrap(), n);
                    if c.mul(k, pc.gen) == target {
                        return Some((k, total_ops));
                    }
                }
                break; // degenerate collision; deterministic restart
            }
            if power == lam {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power *= 2;
                lam = 0;
            }
            let next = step_fn(hare_pt, hare_a, hare_b);
            hare_pt = next.0;
            hare_a = next.1;
            hare_b = next.2;
            total_ops += 1;
            lam += 1;
        }
    }
    None
}

/// Exact Gaussian elimination mod prime `n` on rows `[fb_0..fb_{b_len-1}, coef_p, coef_q]`
/// representing `sum_i row[i] * F_i + coef_p * P + coef_q * Q = O`.
/// Returns `k` satisfying `P * k = Q` if a non-trivial eliminated row exists.
fn solve_relations_mod_n(rows: &[Vec<u64>], b_len: usize, n: u64) -> Option<u64> {
    let cols = b_len + 2;
    let mut mat: Vec<Vec<u64>> = rows.to_vec();
    let mut pivot_row = 0usize;

    for col in 0..b_len {
        let mut found = None;
        for (r_idx, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(r_idx);
                break;
            }
        }
        let Some(p_idx) = found else {
            continue;
        };
        mat.swap(pivot_row, p_idx);
        let inv_p = mod_inv(mat[pivot_row][col], n).unwrap();
        for val in mat[pivot_row].iter_mut().take(cols).skip(col) {
            *val = mod_mul(*val, inv_p, n);
        }
        let piv_copy = mat[pivot_row].clone();
        for (r_idx, row) in mat.iter_mut().enumerate() {
            if r_idx != pivot_row && row[col] != 0 {
                let factor = row[col];
                for c in col..cols {
                    let sub = mod_mul(factor, piv_copy[c], n);
                    row[c] = mod_sub(row[c], sub, n);
                }
            }
        }
        pivot_row += 1;
        if pivot_row >= mat.len() {
            break;
        }
    }

    for row in mat.iter().skip(pivot_row) {
        let cp = row[b_len];
        let cq = row[b_len + 1];
        if cq != 0 {
            let neg_cp = mod_sub(0, cp, n);
            return Some(mod_mul(neg_cp, mod_inv(cq, n).unwrap(), n));
        }
    }
    None
}

/// Build `2`-cover quartic `C_d` small-`u` factor base of size `b_size` (cold: no logs).
fn build_cd_factor_base(pc: &PrimeOrderCurve, qcov: &QuarticCover, b_size: usize) -> Vec<PointFp> {
    let mut fb = Vec::with_capacity(b_size);
    let mut seen = HashMap::new();
    for u in 1..pc.curve.p {
        let gu = qcov.eval_g(u);
        if gu == 0 {
            continue;
        }
        if let Some(v) = crate::fp::mod_sqrt(gu, pc.curve.p) {
            let v_canon = v.min(pc.curve.p - v);
            let pt = qcov.psi_to_e(u, v_canon);
            if pt != PointFp::Infinity && !seen.contains_key(&pt) {
                seen.insert(pt, ());
                fb.push(pt);
                if fb.len() == b_size {
                    break;
                }
            }
        }
    }
    assert_eq!(fb.len(), b_size, "failed to construct C_d factor base");
    fb
}

/// Build `3`-cover plane cubic `C_3` small-`U/W` factor base of size `b_size` (cold: no logs).
fn build_c3_factor_base(
    pc: &PrimeOrderCurve,
    ccov: &CubicCover,
    b_size: usize,
) -> Vec<(PointFp, (u64, u64, u64))> {
    let p = pc.curve.p;
    // Scan affine E points in deterministic order and select smallest projective U/W ratios on C_3
    let mut cands: Vec<(u64, PointFp, (u64, u64, u64))> = Vec::with_capacity(b_size * 12);
    let scan_limit = (b_size * 24).min(p as usize);
    for x in 1..(scan_limit as u64) {
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(pc.curve.a, x, p), p),
            pc.curve.b,
            p,
        );
        if let Some(y) = crate::fp::mod_sqrt(rhs, p) {
            for &yv in &[y, mod_sub(0, y, p)] {
                let pt = PointFp::Affine { x, y: yv };
                let (cu, cv, cw) = ccov.psi_from_e(pt);
                if cw == 1 {
                    cands.push((cu, pt, (cu, cv, cw)));
                }
            }
        }
    }
    cands.sort_by_key(|&(cu, _, _)| cu);
    let mut fb = Vec::with_capacity(b_size);
    let mut seen = HashMap::new();
    for (_, pt, proj) in cands {
        if let std::collections::hash_map::Entry::Vacant(e) = seen.entry(pt) {
            e.insert(());
            fb.push((pt, proj));
            if fb.len() == b_size {
                break;
            }
        }
    }
    assert_eq!(fb.len(), b_size, "failed to construct C_3 factor base");
    fb
}

/// Cold E2E `2`-cover quartic `C_d` factor-base relation solver.
fn solve_cd_e2e(
    pc: &PrimeOrderCurve,
    target: PointFp,
    fb: &[PointFp],
    rng: &mut SplitMix64,
) -> Option<(u64, u64)> {
    let c = pc.curve;
    let n = pc.n;
    let b_len = fb.len();
    let inv2 = mod_inv(2, n).unwrap();
    let step_p = c.mul(inv2, pc.gen);
    let step_q = c.mul(inv2, target);

    // Precompute pairwise sums F_i + F_j on C_d (counted in ops)
    let mut sum_table: HashMap<PointFp, (usize, usize)> =
        HashMap::with_capacity(b_len * (b_len + 1));
    let mut ops = 0u64;
    for i in 0..b_len {
        for j in i..b_len {
            let s = c.add(fb[i], fb[j]);
            ops += 1;
            sum_table.entry(s).or_insert((i, j));
        }
    }

    let mut rels: Vec<Vec<u64>> = Vec::with_capacity(b_len + 16);
    let mut a = 1 + rng.gen_range(n - 1);
    let mut b = 1 + rng.gen_range(n - 1);
    let mut cur = c.add(c.mul(a, step_p), c.mul(b, step_q));
    let target_rels = b_len + 8;
    let max_trials = (b_len as u64 + 16) * (n / (sum_table.len().max(1) as u64) + 1) * 12 + 5000;

    for _ in 0..max_trials {
        if (rng.next_u64() & 1) == 0 {
            cur = c.add(cur, step_p);
            a = mod_add(a, 1, n);
        } else {
            cur = c.add(cur, step_q);
            b = mod_add(b, 1, n);
        }
        ops += 1;
        if let Some(&(i, j)) = sum_table.get(&cur) {
            // cur = inv2*(a*P + b*Q) = F_i + F_j => 2*F_i + 2*F_j - a*P - b*Q = O
            let mut row = vec![0u64; b_len + 2];
            row[i] = mod_add(row[i], 2, n);
            row[j] = mod_add(row[j], 2, n);
            row[b_len] = mod_sub(0, a, n);
            row[b_len + 1] = mod_sub(0, b, n);
            rels.push(row);
            if rels.len() >= target_rels {
                if let Some(k) = solve_relations_mod_n(&rels, b_len, n) {
                    if c.mul(k, pc.gen) == target {
                        return Some((k, ops));
                    }
                }
            }
        }
    }
    None
}

/// Cold E2E `3`-cover plane cubic `C_3` collinearity relation solver.
fn solve_c3_e2e(
    pc: &PrimeOrderCurve,
    ccov: &CubicCover,
    target: PointFp,
    fb: &[(PointFp, (u64, u64, u64))],
    rng: &mut SplitMix64,
) -> Option<(u64, u64, usize)> {
    let c = pc.curve;
    let n = pc.n;
    let b_len = fb.len();
    let inv3 = mod_inv(3, n).unwrap();
    let step_p = c.mul(inv3, pc.gen);
    let step_q = c.mul(inv3, target);

    // Precompute collinearity partner -(F_i + F_j) so R_3 + F_i + F_j = O
    let mut sum_table: HashMap<PointFp, (usize, usize)> =
        HashMap::with_capacity(b_len * (b_len + 1));
    let mut ops = 0u64;
    for i in 0..b_len {
        for j in i..b_len {
            let s = c.neg(c.add(fb[i].0, fb[j].0));
            ops += 1;
            sum_table.entry(s).or_insert((i, j));
        }
    }

    let mut rels: Vec<Vec<u64>> = Vec::with_capacity(b_len + 16);
    let mut collin_ok = 0usize;
    let mut a = 1 + rng.gen_range(n - 1);
    let mut b = 1 + rng.gen_range(n - 1);
    let mut cur = c.add(c.mul(a, step_p), c.mul(b, step_q));
    let target_rels = b_len + 8;
    let max_trials = (b_len as u64 + 16) * (n / (sum_table.len().max(1) as u64) + 1) * 12 + 5000;

    for _ in 0..max_trials {
        if (rng.next_u64() & 1) == 0 {
            cur = c.add(cur, step_p);
            a = mod_add(a, 1, n);
        } else {
            cur = c.add(cur, step_q);
            b = mod_add(b, 1, n);
        }
        ops += 1;
        if let Some(&(i, j)) = sum_table.get(&cur) {
            // Verify exact projective collinearity det([R_3, F_i, F_j]) == 0 mod p on C_3
            let r3_proj = ccov.psi_from_e(cur);
            assert_eq!(ccov.collinear_det(r3_proj, fb[i].1, fb[j].1), 0);
            collin_ok += 1;
            // cur + F_i + F_j = O => 3*F_i + 3*F_j + a*P + b*Q = O
            let mut row = vec![0u64; b_len + 2];
            row[i] = mod_add(row[i], 3, n);
            row[j] = mod_add(row[j], 3, n);
            row[b_len] = a;
            row[b_len + 1] = b;
            rels.push(row);
            if rels.len() >= target_rels {
                if let Some(k) = solve_relations_mod_n(&rels, b_len, n) {
                    if c.mul(k, pc.gen) == target {
                        return Some((k, ops, collin_ok));
                    }
                }
            }
        }
    }
    None
}

fn hit_rate_z_score(
    pc: &PrimeOrderCurve,
    fb_pts: &[PointFp],
    trials: usize,
    null_reps: usize,
    rng: &mut SplitMix64,
) -> f64 {
    let c = pc.curve;
    let n = pc.n;
    let count_hits = |pts: &[PointFp], local_rng: &mut SplitMix64| -> usize {
        let mut table = HashMap::with_capacity(pts.len() * pts.len());
        for i in 0..pts.len() {
            for j in i..pts.len() {
                table.insert(c.add(pts[i], pts[j]), ());
            }
        }
        let mut hits = 0usize;
        for _ in 0..trials {
            let k = 1 + local_rng.gen_range(n - 1);
            let q = c.mul(k, pc.gen);
            if table.contains_key(&q) {
                hits += 1;
            }
        }
        hits
    };

    let obs = count_hits(fb_pts, rng) as f64;
    let mut null_hits = Vec::with_capacity(null_reps);
    for _ in 0..null_reps {
        let mut rfb = Vec::with_capacity(fb_pts.len());
        let mut seen = HashMap::new();
        while rfb.len() < fb_pts.len() {
            let k = 1 + rng.gen_range(n - 1);
            let pt = c.mul(k, pc.gen);
            if let std::collections::hash_map::Entry::Vacant(e) = seen.entry(pt) {
                e.insert(());
                rfb.push(pt);
            }
        }
        null_hits.push(count_hits(&rfb, rng) as f64);
    }
    let mean = null_hits.iter().sum::<f64>() / (null_reps as f64);
    let var = null_hits
        .iter()
        .map(|&v| (v - mean) * (v - mean))
        .sum::<f64>()
        / ((null_reps - 1).max(1) as f64);
    let binom_sd = (mean * (1.0 - mean / (trials as f64))).max(1.0).sqrt();
    let sd = var.sqrt().max(binom_sd);
    (obs - mean) / sd
}

fn fit_ols_log2(label: &str, xs: &[f64], ys: &[f64]) -> OlsFit {
    let m = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / m;
    let my = ys.iter().sum::<f64>() / m;
    let mut sxx = 0.0f64;
    let mut sxy = 0.0f64;
    let mut syy = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
        syy += (y - my) * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let rss: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| {
            let e = y - (intercept + slope * x);
            e * e
        })
        .sum();
    let df = (xs.len() - 2).max(1) as f64;
    let se_slope = (rss / df / sxx).sqrt();
    // Exact two-sided t_{0.975, df=6} = 2.446912
    let t_crit = if xs.len() == 8 { 2.446912 } else { 2.570582 };
    let r_squared = if syy > 0.0 { 1.0 - rss / syy } else { 1.0 };
    OlsFit {
        label: label.to_string(),
        intercept,
        slope,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
        r_squared,
    }
}

pub fn run_panel3_descent_vs_rho(
    panel1_curves: &[PrimeOrderCurve],
    seeds: &SeedsConfig,
) -> (Vec<Panel3CurveRow>, OlsFit, OlsFit, OlsFit) {
    // Select 2 curves each at 12, 14, 16, 18 bits = 8 curves
    let mut selected = Vec::with_capacity(8);
    for &b in &[12u32, 14, 16, 18] {
        let mut taken = 0usize;
        for pc in panel1_curves {
            if pc.bits == b {
                selected.push(pc.clone());
                taken += 1;
                if taken == 2 {
                    break;
                }
            }
        }
    }
    assert_eq!(selected.len(), 8);

    let mut rng_rho = SplitMix64::new(seeds.panel3_rho_targets);
    let mut rng_cd = SplitMix64::new(seeds.panel3_cd_e2e_targets);
    let mut rng_c3 = SplitMix64::new(seeds.panel3_c3_e2e_targets);
    let mut rng_null = SplitMix64::new(seeds.panel3_null_fb_samples);

    let mut rows = Vec::with_capacity(8);
    let mut log_n = Vec::with_capacity(8);
    let mut log_rho = Vec::with_capacity(8);
    let mut log_cd = Vec::with_capacity(8);
    let mut log_c3 = Vec::with_capacity(8);

    for pc in &selected {
        let fb_size = ((2.0 * (pc.n as f64)).cbrt().ceil() as usize).max(10);
        let base = pc.curve.mul(1 + rng_null.gen_range(pc.n - 1), pc.gen);
        let qcov = QuarticCover::from_curve_and_basepoint(pc.curve, base);
        let ccov = CubicCover::from_curve(pc.curve);

        let fb_cd = build_cd_factor_base(pc, &qcov, fb_size);
        let fb_c3 = build_c3_factor_base(pc, &ccov, fb_size);
        let fb_c3_pts: Vec<PointFp> = fb_c3.iter().map(|&(pt, _)| pt).collect();

        // Hit-rate Z-scores vs 5 uniform random subgroup nulls
        let cd_hit_z = hit_rate_z_score(pc, &fb_cd, 2000, 5, &mut rng_null);
        let c3_hit_z = hit_rate_z_score(pc, &fb_c3_pts, 2000, 5, &mut rng_null);

        // Matched W=16 Pollard rho: 30 cold solves
        let mut rho_solved = 0usize;
        let mut rho_ops_sum = 0u64;
        let t_rho = Instant::now();
        for _ in 0..30 {
            let k_true = 1 + rng_rho.gen_range(pc.n - 1);
            let target = pc.curve.mul(k_true, pc.gen);
            if let Some((k_rec, ops)) = pollard_rho_w16(pc, target, &mut rng_rho) {
                assert_eq!(k_rec, k_true);
                rho_solved += 1;
                rho_ops_sum += ops;
            }
        }
        let rho_ms = t_rho.elapsed().as_secs_f64() * 1000.0 / 30.0;
        let rho_ops30 = (rho_ops_sum as f64) / 30.0;

        // C_d 2-cover cold E2E: 10 solves
        let mut cd_solved = 0usize;
        let mut cd_ops_sum = 0u64;
        let t_cd = Instant::now();
        for _ in 0..10 {
            let k_true = 1 + rng_cd.gen_range(pc.n - 1);
            let target = pc.curve.mul(k_true, pc.gen);
            if let Some((k_rec, ops)) = solve_cd_e2e(pc, target, &fb_cd, &mut rng_cd) {
                assert_eq!(k_rec, k_true);
                cd_solved += 1;
                cd_ops_sum += ops;
            }
        }
        let cd_ms = t_cd.elapsed().as_secs_f64() * 1000.0 / 10.0;
        let cd_mean_ops = (cd_ops_sum as f64) / 10.0;

        // C_3 3-cover collinearity cold E2E: 10 solves
        let mut c3_solved = 0usize;
        let mut c3_ops_sum = 0u64;
        let mut c3_collin_total = 0usize;
        let t_c3 = Instant::now();
        for _ in 0..10 {
            let k_true = 1 + rng_c3.gen_range(pc.n - 1);
            let target = pc.curve.mul(k_true, pc.gen);
            if let Some((k_rec, ops, cok)) = solve_c3_e2e(pc, &ccov, target, &fb_c3, &mut rng_c3) {
                assert_eq!(k_rec, k_true);
                c3_solved += 1;
                c3_ops_sum += ops;
                c3_collin_total += cok;
            }
        }
        let c3_ms = t_c3.elapsed().as_secs_f64() * 1000.0 / 10.0;
        let c3_mean_ops = (c3_ops_sum as f64) / 10.0;

        log_n.push((pc.n as f64).log2());
        log_rho.push(rho_ops30.log2());
        log_cd.push(cd_mean_ops.log2());
        log_c3.push(c3_mean_ops.log2());

        rows.push(Panel3CurveRow {
            bits: pc.bits,
            p: pc.curve.p,
            n: pc.n,
            fb_size,
            rho_solved,
            rho_trials: 30,
            rho_ops30,
            rho_mean_ms: rho_ms,
            cd_solved,
            cd_trials: 10,
            cd_mean_ops,
            cd_mean_ms: cd_ms,
            cd_hit_z,
            c3_solved,
            c3_trials: 10,
            c3_mean_ops,
            c3_mean_ms: c3_ms,
            c3_hit_z,
            c3_collinear_verified: c3_collin_total,
        });
    }

    let ols_rho = fit_ols_log2("pollard_rho_w16", &log_n, &log_rho);
    let ols_cd = fit_ols_log2("cd_2cover_relation_search", &log_n, &log_cd);
    let ols_c3 = fit_ols_log2("c3_3cover_collinearity_search", &log_n, &log_c3);

    (rows, ols_rho, ols_cd, ols_c3)
}

pub fn run_all_panels(seeds: &SeedsConfig) -> FullResults {
    let t0 = Instant::now();
    let panel1_eq_rows = run_panel1_eq_positive_controls();
    let p1_curves = generate_prime_order_curves(
        &[(12, 6), (14, 6), (16, 7), (18, 7), (20, 6)],
        seeds.panel1_prime_curves,
    );
    let panel1_fp_rows =
        run_panel1_fp_audit(&p1_curves, seeds.panel1_cover_verify, seeds.panel1_lift_targets);
    let panel2_rows = run_panel2_kummer_selmer(seeds);
    let (panel3_rows, panel3_ols_rho, panel3_ols_cd, panel3_ols_c3) =
        run_panel3_descent_vs_rho(&p1_curves, seeds);

    // Evaluate falsifier conditions
    let compressed_curves = panel1_fp_rows
        .iter()
        .filter(|r| {
            r.ratio_naive.iter().any(|&v| v <= 0.90)
                || r.ratio_lll2_e.iter().any(|&v| v <= 0.90)
                || r.ratio_lll2_cd.iter().any(|&v| v <= 0.90)
                || r.ratio_lll3_c3.iter().any(|&v| v <= 0.90)
        })
        .count();
    let max_prime_mi = panel2_rows
        .iter()
        .map(|r| r.prime_subgroup_mi_bits)
        .fold(0.0f64, f64::max);
    let b18_subrho = panel3_rows
        .iter()
        .filter(|r| r.bits == 18)
        .any(|r| r.cd_mean_ops < r.rho_ops30 || r.c3_mean_ops < r.rho_ops30);
    let falsifier_triggered = compressed_curves >= 8
        || max_prime_mi > 0.01
        || panel3_ols_cd.ci95_high < 0.50
        || panel3_ols_c3.ci95_high < 0.50
        || b18_subrho;

    FullResults {
        elapsed_s: t0.elapsed().as_secs_f64(),
        panel1_eq_rows,
        panel1_fp_rows,
        panel2_rows,
        panel3_rows,
        panel3_ols_rho,
        panel3_ols_cd,
        panel3_ols_c3,
        falsifier_triggered,
    }
}

pub fn results_to_json(res: &FullResults) -> String {
    let eq_passed = res.panel1_eq_rows.iter().filter(|r| r.passed).count();
    let eq_mean_2x = res.panel1_eq_rows.iter().map(|r| r.ratio_2x).sum::<f64>()
        / (res.panel1_eq_rows.len() as f64);
    let eq_mean_3x = res.panel1_eq_rows.iter().map(|r| r.ratio_3x).sum::<f64>()
        / (res.panel1_eq_rows.len() as f64);

    let p1_cd_ok: usize = res.panel1_fp_rows.iter().map(|r| r.cd_parity_ok).sum();
    let p1_c3_ok: usize = res.panel1_fp_rows.iter().map(|r| r.c3_parity_ok).sum();
    let n_p1 = res.panel1_fp_rows.len() as f64;
    let mean_arr = |f: fn(&Panel1CurveRow) -> [f64; 4]| -> [f64; 4] {
        let mut s = [0.0f64; 4];
        for r in &res.panel1_fp_rows {
            let a = f(r);
            for i in 0..4 {
                s[i] += a[i];
            }
        }
        for v in &mut s {
            *v /= n_p1;
        }
        s
    };
    let mean_naive = mean_arr(|r| r.ratio_naive);
    let mean_lll2_e = mean_arr(|r| r.ratio_lll2_e);
    let mean_lll2_cd = mean_arr(|r| r.ratio_lll2_cd);
    let mean_lll3_c3 = mean_arr(|r| r.ratio_lll3_c3);
    let mean_ks_m2 = res.panel1_fp_rows.iter().map(|r| r.ks_m2).sum::<f64>() / n_p1;
    let mean_chi2_m2 = res.panel1_fp_rows.iter().map(|r| r.chi2_16_m2).sum::<f64>() / n_p1;
    let mean_ent_m2 = res.panel1_fp_rows.iter().map(|r| r.entropy_16_m2).sum::<f64>() / n_p1;
    let mean_ks_m3 = res.panel1_fp_rows.iter().map(|r| r.ks_m3).sum::<f64>() / n_p1;
    let mean_chi2_m3 = res.panel1_fp_rows.iter().map(|r| r.chi2_16_m3).sum::<f64>() / n_p1;
    let mean_ent_m3 = res.panel1_fp_rows.iter().map(|r| r.entropy_16_m3).sum::<f64>() / n_p1;

    let p2_c2: Vec<&Panel2CurveRow> = res
        .panel2_rows
        .iter()
        .filter(|r| r.category == "cofactor2")
        .collect();
    let p2_c3: Vec<&Panel2CurveRow> = res
        .panel2_rows
        .iter()
        .filter(|r| r.category == "cofactor3")
        .collect();
    let p2_prime: Vec<&Panel2CurveRow> = res
        .panel2_rows
        .iter()
        .filter(|r| r.category == "prime_order")
        .collect();

    let p2_c2_rec = p2_c2
        .iter()
        .map(|r| r.full_group_recovery_rate.unwrap())
        .sum::<f64>()
        / (p2_c2.len() as f64);
    let p2_c2_mi = p2_c2
        .iter()
        .map(|r| r.full_group_mi_bits.unwrap())
        .sum::<f64>()
        / (p2_c2.len() as f64);
    let p2_c2_leg = p2_c2
        .iter()
        .map(|r| r.legendre_prod_ok_rate.unwrap())
        .sum::<f64>()
        / (p2_c2.len() as f64);
    let p2_c3_rec = p2_c3
        .iter()
        .map(|r| r.full_group_recovery_rate.unwrap())
        .sum::<f64>()
        / (p2_c3.len() as f64);
    let p2_c3_mi = p2_c3
        .iter()
        .map(|r| r.full_group_mi_bits.unwrap())
        .sum::<f64>()
        / (p2_c3.len() as f64);
    let p2_min_triv = res
        .panel2_rows
        .iter()
        .map(|r| r.prime_subgroup_trivial_rate)
        .fold(1.0f64, f64::min);
    let p2_max_mi = res
        .panel2_rows
        .iter()
        .map(|r| r.prime_subgroup_mi_bits)
        .fold(0.0f64, f64::max);

    let p3_rho_ok: usize = res.panel3_rows.iter().map(|r| r.rho_solved).sum();
    let p3_cd_ok: usize = res.panel3_rows.iter().map(|r| r.cd_solved).sum();
    let p3_c3_ok: usize = res.panel3_rows.iter().map(|r| r.c3_solved).sum();
    let p3_cd_z_ge3 = res
        .panel3_rows
        .iter()
        .filter(|r| r.cd_hit_z.abs() >= 3.0)
        .count();
    let p3_c3_z_ge3 = res
        .panel3_rows
        .iter()
        .filter(|r| r.c3_hit_z.abs() >= 3.0)
        .count();

    let mut out = String::with_capacity(64 * 1024);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-SELMER-DESCENT-KUMMER-LIFT-20261225\",\n");
    out.push_str(&format!("  \"elapsed_s\": {:.6},\n", res.elapsed_s));
    out.push_str(&format!("  \"falsifier_triggered\": {},\n", res.falsifier_triggered));
    out.push_str(&format!("  \"panel1_eq_total\": {},\n", res.panel1_eq_rows.len()));
    out.push_str(&format!("  \"panel1_eq_passed\": {eq_passed},\n"));
    out.push_str(&format!(
        "  \"panel1_eq_pos_ctrl_pass_rate\": {:.6},\n",
        (eq_passed as f64) / (res.panel1_eq_rows.len() as f64)
    ));
    out.push_str(&format!("  \"panel1_eq_mean_ratio_2x\": {eq_mean_2x:.6},\n"));
    out.push_str(&format!("  \"panel1_eq_mean_ratio_3x\": {eq_mean_3x:.6},\n"));
    out.push_str(&format!("  \"panel1_fp_curves_total\": {},\n", res.panel1_fp_rows.len()));
    out.push_str(&format!("  \"panel1_cd_parity_ok\": {p1_cd_ok},\n"));
    out.push_str(&format!("  \"panel1_c3_parity_ok\": {p1_c3_ok},\n"));
    out.push_str(&format!(
        "  \"panel1_cover_parity_rate\": {:.6},\n",
        ((p1_cd_ok + p1_c3_ok) as f64) / ((res.panel1_fp_rows.len() * 2000) as f64)
    ));
    out.push_str(&format!(
        "  \"panel1_fp_naive_height_ratios\": [{:.6}, {:.6}, {:.6}, {:.6}],\n",
        mean_naive[0], mean_naive[1], mean_naive[2], mean_naive[3]
    ));
    out.push_str(&format!(
        "  \"panel1_fp_lll2_e_height_ratios\": [{:.6}, {:.6}, {:.6}, {:.6}],\n",
        mean_lll2_e[0], mean_lll2_e[1], mean_lll2_e[2], mean_lll2_e[3]
    ));
    out.push_str(&format!(
        "  \"panel1_fp_lll2_cd_height_ratios\": [{:.6}, {:.6}, {:.6}, {:.6}],\n",
        mean_lll2_cd[0], mean_lll2_cd[1], mean_lll2_cd[2], mean_lll2_cd[3]
    ));
    out.push_str(&format!(
        "  \"panel1_fp_lll3_c3_height_ratios\": [{:.6}, {:.6}, {:.6}, {:.6}],\n",
        mean_lll3_c3[0], mean_lll3_c3[1], mean_lll3_c3[2], mean_lll3_c3[3]
    ));
    out.push_str(&format!(
        "  \"panel1_fp_lll2_height_ratio_m2\": {:.6},\n",
        mean_lll2_e[0]
    ));
    out.push_str(&format!("  \"panel1_fp_mean_ks_m2\": {mean_ks_m2:.6},\n"));
    out.push_str(&format!("  \"panel1_fp_mean_chi2_16_m2\": {mean_chi2_m2:.6},\n"));
    out.push_str(&format!("  \"panel1_fp_mean_entropy_16_m2\": {mean_ent_m2:.6},\n"));
    out.push_str(&format!("  \"panel1_fp_mean_ks_m3\": {mean_ks_m3:.6},\n"));
    out.push_str(&format!("  \"panel1_fp_mean_chi2_16_m3\": {mean_chi2_m3:.6},\n"));
    out.push_str(&format!("  \"panel1_fp_mean_entropy_16_m3\": {mean_ent_m3:.6},\n"));

    out.push_str(&format!("  \"panel2_curves_total\": {},\n", res.panel2_rows.len()));
    out.push_str(&format!("  \"panel2_prime_order_count\": {},\n", p2_prime.len()));
    out.push_str(&format!("  \"panel2_cofactor2_count\": {},\n", p2_c2.len()));
    out.push_str(&format!("  \"panel2_cofactor3_count\": {},\n", p2_c3.len()));
    out.push_str(&format!("  \"panel2_cofactor2_recovery_rate\": {p2_c2_rec:.6},\n"));
    out.push_str(&format!("  \"panel2_cofactor2_mi_bits\": {p2_c2_mi:.6},\n"));
    out.push_str(&format!("  \"panel2_cofactor2_legendre_prod_rate\": {p2_c2_leg:.6},\n"));
    out.push_str(&format!("  \"panel2_cofactor3_recovery_rate\": {p2_c3_rec:.6},\n"));
    out.push_str(&format!("  \"panel2_cofactor3_mi_bits\": {p2_c3_mi:.6},\n"));
    out.push_str(&format!("  \"panel2_prime_subgroup_min_trivial_rate\": {p2_min_triv:.6},\n"));
    out.push_str(&format!("  \"panel2_prime_subgroup_max_mi_bits\": {p2_max_mi:.6},\n"));

    out.push_str(&format!("  \"panel3_curves_total\": {},\n", res.panel3_rows.len()));
    out.push_str(&format!("  \"panel3_rho_solved\": {p3_rho_ok},\n"));
    out.push_str(&format!("  \"panel3_cd_solved\": {p3_cd_ok},\n"));
    out.push_str(&format!("  \"panel3_c3_solved\": {p3_c3_ok},\n"));
    out.push_str(&format!("  \"panel3_cd_z_ge3_count\": {p3_cd_z_ge3},\n"));
    out.push_str(&format!("  \"panel3_c3_z_ge3_count\": {p3_c3_z_ge3},\n"));
    out.push_str(&format!("  \"panel3_rho_ols_exponent\": {:.6},\n", res.panel3_ols_rho.slope));
    out.push_str(&format!("  \"panel3_cd_ols_exponent\": {:.6},\n", res.panel3_ols_cd.slope));
    out.push_str(&format!("  \"panel3_c3_ols_exponent\": {:.6},\n", res.panel3_ols_c3.slope));

    // Detailed arrays
    out.push_str("  \"panel1_eq_positive_controls\": [\n");
    for (i, r) in res.panel1_eq_rows.iter().enumerate() {
        let comma = if i + 1 < res.panel1_eq_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"name\": \"{}\", \"A\": {}, \"B\": {}, \"xR\": {}, \"yR\": {}, \"base_mult\": {}, \"h_base\": {:.6}, \"h_2base\": {:.6}, \"h_3base\": {:.6}, \"ratio_2x\": {:.6}, \"ratio_3x\": {:.6}, \"max_bits_3base\": {}, \"passed\": {}}}{comma}\n",
            r.name, r.a, r.b, r.x_r, r.y_r, r.base_mult, r.h_base, r.h_2base, r.h_3base, r.ratio_2x, r.ratio_3x, r.max_bits_3base, r.passed
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel1_fp_curves\": [\n");
    for (i, r) in res.panel1_fp_rows.iter().enumerate() {
        let comma = if i + 1 < res.panel1_fp_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"cd_parity_ok\": {}, \"c3_parity_ok\": {}, \"ratio_naive\": [{:.6}, {:.6}, {:.6}, {:.6}], \"ratio_lll2_e\": [{:.6}, {:.6}, {:.6}, {:.6}], \"ratio_lll2_cd\": [{:.6}, {:.6}, {:.6}, {:.6}], \"ratio_lll3_c3\": [{:.6}, {:.6}, {:.6}, {:.6}], \"ks_m2\": {:.6}, \"chi2_16_m2\": {:.6}, \"entropy_16_m2\": {:.6}, \"ks_m3\": {:.6}, \"chi2_16_m3\": {:.6}, \"entropy_16_m3\": {:.6}}}{comma}\n",
            r.bits, r.p, r.a, r.b, r.n, r.cd_parity_ok, r.c3_parity_ok,
            r.ratio_naive[0], r.ratio_naive[1], r.ratio_naive[2], r.ratio_naive[3],
            r.ratio_lll2_e[0], r.ratio_lll2_e[1], r.ratio_lll2_e[2], r.ratio_lll2_e[3],
            r.ratio_lll2_cd[0], r.ratio_lll2_cd[1], r.ratio_lll2_cd[2], r.ratio_lll2_cd[3],
            r.ratio_lll3_c3[0], r.ratio_lll3_c3[1], r.ratio_lll3_c3[2], r.ratio_lll3_c3[3],
            r.ks_m2, r.chi2_16_m2, r.entropy_16_m2, r.ks_m3, r.chi2_16_m3, r.entropy_16_m3
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel2_kummer_selmer\": [\n");
    for (i, r) in res.panel2_rows.iter().enumerate() {
        let comma = if i + 1 < res.panel2_rows.len() { "," } else { "" };
        let f_rec = r
            .full_group_recovery_rate
            .map_or("null".to_string(), |v| format!("{v:.6}"));
        let f_mi = r
            .full_group_mi_bits
            .map_or("null".to_string(), |v| format!("{v:.6}"));
        let f_leg = r
            .legendre_prod_ok_rate
            .map_or("null".to_string(), |v| format!("{v:.6}"));
        out.push_str(&format!(
            "    {{\"category\": \"{}\", \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"group_order\": {}, \"prime_subgroup_order\": {}, \"full_group_recovery_rate\": {f_rec}, \"full_group_mi_bits\": {f_mi}, \"legendre_prod_ok_rate\": {f_leg}, \"prime_subgroup_trivial_rate\": {:.6}, \"prime_subgroup_mi_bits\": {:.6}}}{comma}\n",
            r.category, r.bits, r.p, r.a, r.b, r.group_order, r.prime_subgroup_order,
            r.prime_subgroup_trivial_rate, r.prime_subgroup_mi_bits
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel3_descent_vs_rho\": [\n");
    for (i, r) in res.panel3_rows.iter().enumerate() {
        let comma = if i + 1 < res.panel3_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"fb_size\": {}, \"rho_solved\": {}, \"rho_trials\": {}, \"rho_ops30\": {:.4}, \"rho_mean_ms\": {:.4}, \"cd_solved\": {}, \"cd_trials\": {}, \"cd_mean_ops\": {:.4}, \"cd_mean_ms\": {:.4}, \"cd_hit_z\": {:.4}, \"c3_solved\": {}, \"c3_trials\": {}, \"c3_mean_ops\": {:.4}, \"c3_mean_ms\": {:.4}, \"c3_hit_z\": {:.4}, \"c3_collinear_verified\": {}}}{comma}\n",
            r.bits, r.p, r.n, r.fb_size, r.rho_solved, r.rho_trials, r.rho_ops30, r.rho_mean_ms,
            r.cd_solved, r.cd_trials, r.cd_mean_ops, r.cd_mean_ms, r.cd_hit_z,
            r.c3_solved, r.c3_trials, r.c3_mean_ops, r.c3_mean_ms, r.c3_hit_z, r.c3_collinear_verified
        ));
    }
    out.push_str("  ],\n");

    let fmt_ols = |o: &OlsFit| -> String {
        format!(
            "{{\"label\": \"{}\", \"intercept\": {:.6}, \"slope\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"r_squared\": {:.6}}}",
            o.label, o.intercept, o.slope, o.ci95_low, o.ci95_high, o.r_squared
        )
    };
    out.push_str(&format!(
        "  \"panel3_ols\": [\n    {},\n    {},\n    {}\n  ]\n",
        fmt_ols(&res.panel3_ols_rho),
        fmt_ols(&res.panel3_ols_cd),
        fmt_ols(&res.panel3_ols_c3)
    ));
    out.push_str("}\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_panel1_eq_all_ten_pass() {
        let rows = run_panel1_eq_positive_controls();
        assert_eq!(rows.len(), 10);
        for r in &rows {
            assert!(
                r.passed,
                "{} failed: 2x={:.4}, 3x={:.4}",
                r.name, r.ratio_2x, r.ratio_3x
            );
        }
    }

    #[test]
    fn test_panel3_cold_solvers_12b() {
        let curves = generate_prime_order_curves(&[(12, 1)], 777);
        let pc = &curves[0];
        let mut rng = SplitMix64::new(888);
        let k_true = 1 + rng.gen_range(pc.n - 1);
        let target = pc.curve.mul(k_true, pc.gen);

        let (k_rho, _) = pollard_rho_w16(pc, target, &mut rng).expect("rho");
        assert_eq!(k_rho, k_true);

        let base = pc.curve.mul(5, pc.gen);
        let qcov = QuarticCover::from_curve_and_basepoint(pc.curve, base);
        let ccov = CubicCover::from_curve(pc.curve);
        let fb_cd = build_cd_factor_base(pc, &qcov, 20);
        let fb_c3 = build_c3_factor_base(pc, &ccov, 20);

        let (k_cd, _) = solve_cd_e2e(pc, target, &fb_cd, &mut rng).expect("cd");
        assert_eq!(k_cd, k_true);
        let (k_c3, _, cok) = solve_c3_e2e(pc, &ccov, target, &fb_c3, &mut rng).expect("c3");
        assert_eq!(k_c3, k_true);
        assert!(cok >= 20);
    }
}
