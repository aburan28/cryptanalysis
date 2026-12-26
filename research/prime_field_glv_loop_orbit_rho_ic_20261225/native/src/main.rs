#![forbid(unsafe_code)]

mod ec;
mod fp;
mod glv;
mod solvers;
mod velu;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use ec::{gen_j0_curve, gen_j1728_curve, gen_small_cm_curve, Curve, OpCount, Point};
use fp::{
    add_mod, is_prime, isqrt_u64, mul_mod, mult_order_mod_prime, neg_mod, sub_mod, SplitMix64,
};
use glv::{
    scalar_mul_binary_da, scalar_mul_glv2_shamir, scalar_mul_wnaf4, Glv2DualComb4D, GlvBasis,
    GlvEndo,
};
use solvers::{solve_ic_m2, solve_pollard_rho_w16, EcdlpInstance, IcM2Table, IcSamplerMode};
use velu::{
    build_small_cm_endomorphism, find_am3_neighbour, walk_horizontal_5_isogeny_loop, Am3Map,
};

/// Minimal exact extractor for integer fields from SEEDS.json (zero external dependencies).
fn extract_u64_key(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("colon after key");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {key}"))
}

fn gen_generic_crater_curve(bits: u32, rng: &mut SplitMix64) -> (Curve, u64, Point, usize, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let special_j: [i64; 6] = [0, 1728, -3375, 8000, -32768, -884736];
    let max_loop_len = if bits <= 18 { 256 } else { 1536 };
    loop {
        let p = rng.range(lo, hi) | 1;
        if p <= 200 || !(p % 5 == 2 || p % 5 == 3) || !is_prime(p) {
            continue;
        }
        let a = rng.range(1, p);
        let b = rng.range(1, p);
        let e = Curve::new(p, a, b);
        if !e.is_nonsingular() {
            continue;
        }
        let j = e.j_invariant();
        let is_special = special_j.iter().any(|&sj| {
            let jm = (((sj % (p as i64)) + (p as i64)) % (p as i64)) as u64;
            j == jm
        });
        if is_special {
            continue;
        }
        let n = e.count_points_hasse_bsgs(rng);
        if n < lo || n >= hi || !is_prime(n) {
            continue;
        }
        let t = (p as i64) + 1 - (n as i64);
        let d_pi = t * t - 4 * (p as i64);
        let t5 = t.rem_euclid(5);
        // Require |D_pi| >= 100 and (p, t) ≡ (2, 2) or (3, 1) mod 5 => depth-0 horizontal 5-isogeny crater!
        let splits_5 = (p % 5 == 2 && t5 == 2) || (p % 5 == 3 && t5 == 1);
        if d_pi.abs() < 100 || !splits_5 {
            continue;
        }
        let gen = e.find_subgroup_generator(1, n, rng);
        if let Some((loop_len, lam)) = walk_horizontal_5_isogeny_loop(e, n, gen, max_loop_len, rng)
        {
            return (e, n, gen, loop_len, lam);
        }
    }
}

fn gen_generic_am3_curve(bits: u32, prefer_deg3: bool, rng: &mut SplitMix64) -> (Curve, u64, Point, Am3Map) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let p = rng.range(lo, hi) | 1;
        if p <= 200 || !is_prime(p) {
            continue;
        }
        let a = rng.range(1, p);
        if a == p - 3 {
            continue;
        }
        let b = rng.range(1, p);
        let e = Curve::new(p, a, b);
        if !e.is_nonsingular() {
            continue;
        }
        let j = e.j_invariant();
        if j == 0 || j == 1728 % p {
            continue;
        }
        let Some(map) = find_am3_neighbour(e, rng) else {
            continue;
        };
        if prefer_deg3 && map.degree() != 3 {
            continue;
        }
        let n = e.count_points_hasse_bsgs(rng);
        if n < lo || n >= hi || !is_prime(n) {
            continue;
        }
        let gen = e.find_subgroup_generator(1, n, rng);
        // Verify transport preserves order and curve equation
        let img = map.eval(gen);
        let tgt = map.target_curve();
        assert_eq!(tgt.a, p - 3);
        if img == Point::Infinity || !tgt.is_on_curve(img) {
            continue;
        }
        assert_eq!(tgt.scalar_mul_affine(n, img), Point::Infinity);
        return (e, n, gen, map);
    }
}

struct EndoRow {
    curve_id: String,
    family: String,
    disc: i64,
    bits: u32,
    p: u64,
    h: u64,
    n: u64,
    endo_name: String,
    is_unit: bool,
    norm_label: String,
    lambda: u64,
    ord_n: u64,
    index_c: u64,
    ord_over_sqrt_n: f64,
    verified_on_curve: bool,
}

struct GlvCurveSpec {
    curve_id: String,
    family: String,
    bits: u32,
    e: Curve,
    n: u64,
    gen: Point,
    endo: GlvEndo,
}

struct Panel2ARow {
    curve_id: String,
    family: String,
    bits: u32,
    n: u64,
    scalars: usize,
    parity_matches: usize,
    binary_ms_per_k: f64,
    wnaf4_ms_per_k: f64,
    glv2_ms_per_k: f64,
    binary_ns_per_k: f64,
    wnaf4_ns_per_k: f64,
    glv2_ns_per_k: f64,
    speedup_ms_vs_binary: f64,
    speedup_wall_vs_binary: f64,
    speedup_ms_vs_wnaf4: f64,
    speedup_wall_vs_wnaf4: f64,
}

struct Panel2BGlvBitRow {
    bits: u32,
    targets: usize,
    fb_size: usize,
    mean_sqrt_n: f64,
    verified_all: bool,
    ic_plain_cand_gops_per_cand: f64,
    ic_glv2_cand_gops_per_cand: f64,
    ic_inc_cand_gops_per_cand: f64,
    ic_plain_cand_ms_per_cand: f64,
    ic_glv2_cand_ms_per_cand: f64,
    ic_inc_cand_ms_per_cand: f64,
    inc_vs_glv2_gops_ratio: f64,
    inc_vs_glv2_ms_ratio: f64,
    inc_vs_glv2_wall_ratio: f64,
    ic_inc_total_s: f64,
    ic_glv2_total_s: f64,
    rho_w16_s: f64,
}

struct Panel2BAm3BitRow {
    bits: u32,
    targets: usize,
    deg1_count: usize,
    deg3_count: usize,
    verified_all: bool,
    rho_orig_s: f64,
    rho_am3_s: f64,
    rho_pure_add_ms_per_step_orig: f64,
    rho_pure_add_ms_per_step_am3: f64,
    rho_pure_add_ms_diff_pct: f64,
    rho_pure_add_wall_diff_pct: f64,
    rho_mixed_ms_per_step_orig: f64,
    rho_mixed_ms_per_step_am3: f64,
    rho_mixed_ms_saving_pct: f64,
    ic_inc_generic_s: f64,
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den > 0.0 {
        num / den
    } else {
        0.0
    }
}

fn run_experiment(seeds_path: &Path, out_path: &Path) {
    let t_start = Instant::now();
    let seeds_text = fs::read_to_string(seeds_path).expect("read SEEDS.json");

    let mut rng_j0 = SplitMix64::new(extract_u64_key(&seeds_text, "panel1_curve_gen_j0"));
    let mut rng_j1728 = SplitMix64::new(extract_u64_key(&seeds_text, "panel1_curve_gen_j1728"));
    let mut rng_scm = SplitMix64::new(extract_u64_key(&seeds_text, "panel1_curve_gen_small_cm"));
    let mut rng_gen = SplitMix64::new(extract_u64_key(&seeds_text, "panel1_curve_gen_generic"));
    let mut rng_2a = SplitMix64::new(extract_u64_key(&seeds_text, "panel2a_glv_scalars"));
    let mut rng_2b_glv = SplitMix64::new(extract_u64_key(&seeds_text, "panel2b_curve_gen_glv"));
    let mut rng_2b_am3 =
        SplitMix64::new(extract_u64_key(&seeds_text, "panel2b_curve_gen_generic_am3"));
    let mut rng_2b_tgt = SplitMix64::new(extract_u64_key(&seeds_text, "panel2b_targets"));
    let mut rng_2b_ic = SplitMix64::new(extract_u64_key(&seeds_text, "panel2b_ic_sampler"));
    let mut rng_2b_rho = SplitMix64::new(extract_u64_key(&seeds_text, "panel2b_rho_walks"));

    let scalars_per_curve = extract_u64_key(&seeds_text, "scalars_per_curve") as usize;
    let targets_per_curve = extract_u64_key(&seeds_text, "targets_per_curve") as usize;
    let mixed_dbl_branches = extract_u64_key(&seeds_text, "mixed_walk_dbl_branches") as usize;

    // =========================================================================
    // PANEL 1: 32 Prime-Order Curves (14..24b) — Unit vs Non-Unit ord_N(lambda)
    // =========================================================================
    let p1_bits = [14u32, 15, 16, 17, 18, 20, 22, 24];
    let mut endo_rows: Vec<EndoRow> = Vec::new();
    let mut glv_specs_for_2a: Vec<GlvCurveSpec> = Vec::new();

    // 1A: 8 j=0 curves (D = -3)
    for (idx, &bits) in p1_bits.iter().enumerate() {
        let (e, h, n, gen, beta) = gen_j0_curve(bits, &mut rng_j0);
        let cid = format!("j0_{bits}b_{idx}");
        let q_indep = e.scalar_mul_affine(rng_j0.range(2, n - 1), gen);
        let sqrt_n = (n as f64).sqrt();

        // Unit -1 (order 2)
        let neg_lam = n - 1;
        assert_eq!(e.scalar_mul_affine(neg_lam, gen), e.neg(gen));
        let ord_neg = mult_order_mod_prime(neg_lam, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "j0".into(),
            disc: -3,
            bits,
            p: e.p,
            h,
            n,
            endo_name: "-1".into(),
            is_unit: true,
            norm_label: "1".into(),
            lambda: neg_lam,
            ord_n: ord_neg,
            index_c: (n - 1) / ord_neg,
            ord_over_sqrt_n: (ord_neg as f64) / sqrt_n,
            verified_on_curve: true,
        });

        // Unit omega: (x, y) -> (beta * x, y)
        let mut dummy = OpCount::default();
        let omega_p = match gen {
            Point::Affine(x, y) => Point::Affine(mul_mod(beta, x, e.p), y),
            Point::Infinity => unreachable!(),
        };
        let omega_q = match q_indep {
            Point::Affine(x, y) => Point::Affine(mul_mod(beta, x, e.p), y),
            Point::Infinity => unreachable!(),
        };
        let lam_omega = e.bsgs_dlog(gen, omega_p, n).expect("omega eigenvalue");
        assert_eq!(e.scalar_mul_affine(lam_omega, q_indep), omega_q);
        assert_eq!(
            add_mod(add_mod(mul_mod(lam_omega, lam_omega, n), lam_omega, n), 1, n),
            0
        );
        let ord_om = mult_order_mod_prime(lam_omega, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "j0".into(),
            disc: -3,
            bits,
            p: e.p,
            h,
            n,
            endo_name: "omega".into(),
            is_unit: true,
            norm_label: "1".into(),
            lambda: lam_omega,
            ord_n: ord_om,
            index_c: (n - 1) / ord_om,
            ord_over_sqrt_n: (ord_om as f64) / sqrt_n,
            verified_on_curve: true,
        });

        // Unit zeta6 = 1 + omega = -omega^2 (norm 1, order 6)
        let lam_z6 = add_mod(1, lam_omega, n);
        let z6_p = e.add_affine(gen, omega_p);
        assert_eq!(e.scalar_mul_affine(lam_z6, gen), z6_p);
        let ord_z6 = mult_order_mod_prime(lam_z6, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "j0".into(),
            disc: -3,
            bits,
            p: e.p,
            h,
            n,
            endo_name: "zeta6=1+omega".into(),
            is_unit: true,
            norm_label: "1".into(),
            lambda: lam_z6,
            ord_n: ord_z6,
            index_c: (n - 1) / ord_z6,
            ord_over_sqrt_n: (ord_z6 as f64) / sqrt_n,
            verified_on_curve: true,
        });

        // Non-unit phi_3 = 1 - omega (norm 3)
        let lam_p3 = sub_mod(1, lam_omega, n);
        let p3_p = e.sub_affine(gen, omega_p);
        let p3_q = e.sub_affine(q_indep, omega_q);
        assert_eq!(e.scalar_mul_affine(lam_p3, gen), p3_p);
        assert_eq!(e.scalar_mul_affine(lam_p3, q_indep), p3_q);
        let ord_p3 = mult_order_mod_prime(lam_p3, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "j0".into(),
            disc: -3,
            bits,
            p: e.p,
            h,
            n,
            endo_name: "1-omega".into(),
            is_unit: false,
            norm_label: "3".into(),
            lambda: lam_p3,
            ord_n: ord_p3,
            index_c: (n - 1) / ord_p3,
            ord_over_sqrt_n: (ord_p3 as f64) / sqrt_n,
            verified_on_curve: true,
        });

        // Non-unit phi_7 = 2 - omega (norm 7)
        let lam_p7 = sub_mod(2, lam_omega, n);
        let p7_p = e.sub_affine(e.add_affine(gen, gen), omega_p);
        let p7_q = e.sub_affine(e.add_affine(q_indep, q_indep), omega_q);
        assert_eq!(e.scalar_mul_affine(lam_p7, gen), p7_p);
        assert_eq!(e.scalar_mul_affine(lam_p7, q_indep), p7_q);
        let ord_p7 = mult_order_mod_prime(lam_p7, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "j0".into(),
            disc: -3,
            bits,
            p: e.p,
            h,
            n,
            endo_name: "2-omega".into(),
            is_unit: false,
            norm_label: "7".into(),
            lambda: lam_p7,
            ord_n: ord_p7,
            index_c: (n - 1) / ord_p7,
            ord_over_sqrt_n: (ord_p7 as f64) / sqrt_n,
            verified_on_curve: true,
        });

        let endo = GlvEndo::J0 {
            beta,
            lambda: lam_omega,
        };
        assert_eq!(endo.eval(e, gen, &mut dummy), omega_p);
        if bits >= 16 {
            glv_specs_for_2a.push(GlvCurveSpec {
                curve_id: cid,
                family: "j0".into(),
                bits,
                e,
                n,
                gen,
                endo,
            });
        }
    }

    // 1B: 8 j=1728 curves (D = -4, h = 2)
    for (idx, &bits) in p1_bits.iter().enumerate() {
        let (e, h, n, gen, i_p) = gen_j1728_curve(bits, &mut rng_j1728);
        let cid = format!("j1728_{bits}b_{idx}");
        let q_indep = e.scalar_mul_affine(rng_j1728.range(2, n - 1), gen);
        let sqrt_n = (n as f64).sqrt();

        // Unit -1 (order 2)
        let neg_lam = n - 1;
        let ord_neg = mult_order_mod_prime(neg_lam, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "j1728".into(),
            disc: -4,
            bits,
            p: e.p,
            h,
            n,
            endo_name: "-1".into(),
            is_unit: true,
            norm_label: "1".into(),
            lambda: neg_lam,
            ord_n: ord_neg,
            index_c: (n - 1) / ord_neg,
            ord_over_sqrt_n: (ord_neg as f64) / sqrt_n,
            verified_on_curve: true,
        });

        // Unit i: (x, y) -> (-x, i_p * y)
        let ip_pt = match gen {
            Point::Affine(x, y) => Point::Affine(neg_mod(x, e.p), mul_mod(i_p, y, e.p)),
            Point::Infinity => unreachable!(),
        };
        let iq_pt = match q_indep {
            Point::Affine(x, y) => Point::Affine(neg_mod(x, e.p), mul_mod(i_p, y, e.p)),
            Point::Infinity => unreachable!(),
        };
        let lam_i = e.bsgs_dlog(gen, ip_pt, n).expect("i eigenvalue");
        assert_eq!(e.scalar_mul_affine(lam_i, q_indep), iq_pt);
        assert_eq!(add_mod(mul_mod(lam_i, lam_i, n), 1, n), 0);
        let ord_i = mult_order_mod_prime(lam_i, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "j1728".into(),
            disc: -4,
            bits,
            p: e.p,
            h,
            n,
            endo_name: "i".into(),
            is_unit: true,
            norm_label: "1".into(),
            lambda: lam_i,
            ord_n: ord_i,
            index_c: (n - 1) / ord_i,
            ord_over_sqrt_n: (ord_i as f64) / sqrt_n,
            verified_on_curve: true,
        });

        // Non-unit 1 + i (norm 2)
        let lam_1i = add_mod(1, lam_i, n);
        let p_1i = e.add_affine(gen, ip_pt);
        let q_1i = e.add_affine(q_indep, iq_pt);
        assert_eq!(e.scalar_mul_affine(lam_1i, gen), p_1i);
        assert_eq!(e.scalar_mul_affine(lam_1i, q_indep), q_1i);
        let ord_1i = mult_order_mod_prime(lam_1i, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "j1728".into(),
            disc: -4,
            bits,
            p: e.p,
            h,
            n,
            endo_name: "1+i".into(),
            is_unit: false,
            norm_label: "2".into(),
            lambda: lam_1i,
            ord_n: ord_1i,
            index_c: (n - 1) / ord_1i,
            ord_over_sqrt_n: (ord_1i as f64) / sqrt_n,
            verified_on_curve: true,
        });

        // Non-unit 2 + i (norm 5)
        let lam_2i = add_mod(2, lam_i, n);
        let p_2i = e.add_affine(e.add_affine(gen, gen), ip_pt);
        let q_2i = e.add_affine(e.add_affine(q_indep, q_indep), iq_pt);
        assert_eq!(e.scalar_mul_affine(lam_2i, gen), p_2i);
        assert_eq!(e.scalar_mul_affine(lam_2i, q_indep), q_2i);
        let ord_2i = mult_order_mod_prime(lam_2i, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "j1728".into(),
            disc: -4,
            bits,
            p: e.p,
            h,
            n,
            endo_name: "2+i".into(),
            is_unit: false,
            norm_label: "5".into(),
            lambda: lam_2i,
            ord_n: ord_2i,
            index_c: (n - 1) / ord_2i,
            ord_over_sqrt_n: (ord_2i as f64) / sqrt_n,
            verified_on_curve: true,
        });

        if bits >= 16 {
            glv_specs_for_2a.push(GlvCurveSpec {
                curve_id: cid,
                family: "j1728".into(),
                bits,
                e,
                n,
                gen,
                endo: GlvEndo::J1728 { i_p, lambda: lam_i },
            });
        }
    }

    // 1C: 8 small-CM curves (D in {-7, -8, -11, -19})
    let scm_specs: [(i64, u32); 8] = [
        (-7, 14),
        (-7, 20),
        (-8, 15),
        (-8, 22),
        (-11, 16),
        (-11, 24),
        (-19, 18),
        (-19, 22),
    ];
    for (idx, &(disc, bits)) in scm_specs.iter().enumerate() {
        let (e, h, n, gen) = gen_small_cm_curve(disc, bits, &mut rng_scm);
        let cid = format!("cm_d{}_{bits}b_{idx}", disc.abs());
        let sqrt_n = (n as f64).sqrt();

        // Unit -1 (only non-trivial unit for D <= -7)
        let neg_lam = n - 1;
        let ord_neg = mult_order_mod_prime(neg_lam, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "small_cm".into(),
            disc,
            bits,
            p: e.p,
            h,
            n,
            endo_name: "-1".into(),
            is_unit: true,
            norm_label: "1".into(),
            lambda: neg_lam,
            ord_n: ord_neg,
            index_c: (n - 1) / ord_neg,
            ord_over_sqrt_n: (ord_neg as f64) / sqrt_n,
            verified_on_curve: true,
        });

        // Explicit Velu non-unit generator omega_D
        let (norm_d, lam_d) = build_small_cm_endomorphism(e, disc, n, gen, &mut rng_scm);
        let ord_d = mult_order_mod_prime(lam_d, n);
        endo_rows.push(EndoRow {
            curve_id: cid,
            family: "small_cm".into(),
            disc,
            bits,
            p: e.p,
            h,
            n,
            endo_name: format!("omega_D{disc}"),
            is_unit: false,
            norm_label: format!("{norm_d}"),
            lambda: lam_d,
            ord_n: ord_d,
            index_c: (n - 1) / ord_d,
            ord_over_sqrt_n: (ord_d as f64) / sqrt_n,
            verified_on_curve: true,
        });
    }

    // 1D: 8 generic prime-order curves with explicit horizontal Velu 3-isogeny loops (c_loop)
    for (idx, &bits) in p1_bits.iter().enumerate() {
        let (e, n, gen, loop_len, lam_loop) = gen_generic_crater_curve(bits, &mut rng_gen);
        let cid = format!("generic_{bits}b_{idx}");
        let sqrt_n = (n as f64).sqrt();
        let t = (e.p as i64) + 1 - (n as i64);
        let d_pi = t * t - 4 * (e.p as i64);

        // Unit -1
        let neg_lam = n - 1;
        let ord_neg = mult_order_mod_prime(neg_lam, n);
        endo_rows.push(EndoRow {
            curve_id: cid.clone(),
            family: "generic_velu_loop".into(),
            disc: d_pi,
            bits,
            p: e.p,
            h: 1,
            n,
            endo_name: "-1".into(),
            is_unit: true,
            norm_label: "1".into(),
            lambda: neg_lam,
            ord_n: ord_neg,
            index_c: (n - 1) / ord_neg,
            ord_over_sqrt_n: (ord_neg as f64) / sqrt_n,
            verified_on_curve: true,
        });

        // Non-unit Velu 5-isogeny loop c_loop (degree 5^L)
        let ord_loop = mult_order_mod_prime(lam_loop, n);
        let _ = gen;
        endo_rows.push(EndoRow {
            curve_id: cid,
            family: "generic_velu_loop".into(),
            disc: d_pi,
            bits,
            p: e.p,
            h: 1,
            n,
            endo_name: format!("c_loop(5^{loop_len})"),
            is_unit: false,
            norm_label: format!("5^{loop_len}"),
            lambda: lam_loop,
            ord_n: ord_loop,
            index_c: (n - 1) / ord_loop,
            ord_over_sqrt_n: (ord_loop as f64) / sqrt_n,
            verified_on_curve: true,
        });
    }

    // =========================================================================
    // PANEL 2A: Positive Control — Live GLV-2 k*P Speedup (12 curves, 16..24b)
    // =========================================================================
    let mut p2a_rows: Vec<Panel2ARow> = Vec::new();
    for spec in &glv_specs_for_2a {
        let basis = GlvBasis::compute(spec.n, spec.endo.lambda());
        let scalars: Vec<u64> = (0..scalars_per_curve)
            .map(|_| rng_2a.range(1, spec.n))
            .collect();

        // Warmup + exact point parity check
        let mut parity_matches = 0usize;
        for &k in &scalars {
            let (p_bin, _) = scalar_mul_binary_da(spec.e, k, spec.gen);
            let (p_wnaf, _) = scalar_mul_wnaf4(spec.e, k, spec.gen);
            let (p_glv, _) = scalar_mul_glv2_shamir(spec.e, k, spec.gen, spec.endo, &basis);
            if p_bin == p_wnaf && p_bin == p_glv {
                parity_matches += 1;
            }
        }
        assert_eq!(parity_matches, scalars_per_curve, "GLV-2 point parity failed");

        // Timed clean passes for each method
        let mut bin_ops = OpCount::default();
        let t_bin = Instant::now();
        let mut sink_bin = 0u64;
        for &k in &scalars {
            let (pt, ops) = scalar_mul_binary_da(spec.e, k, spec.gen);
            bin_ops.add_assign(&ops);
            if let Point::Affine(x, _) = pt {
                sink_bin ^= x;
            }
        }
        let bin_ns = t_bin.elapsed().as_nanos() as f64;

        let mut wnaf_ops = OpCount::default();
        let t_wnaf = Instant::now();
        let mut sink_wnaf = 0u64;
        for &k in &scalars {
            let (pt, ops) = scalar_mul_wnaf4(spec.e, k, spec.gen);
            wnaf_ops.add_assign(&ops);
            if let Point::Affine(x, _) = pt {
                sink_wnaf ^= x;
            }
        }
        let wnaf_ns = t_wnaf.elapsed().as_nanos() as f64;

        let mut glv_ops = OpCount::default();
        let t_glv = Instant::now();
        let mut sink_glv = 0u64;
        for &k in &scalars {
            let (pt, ops) = scalar_mul_glv2_shamir(spec.e, k, spec.gen, spec.endo, &basis);
            glv_ops.add_assign(&ops);
            if let Point::Affine(x, _) = pt {
                sink_glv ^= x;
            }
        }
        let glv_ns = t_glv.elapsed().as_nanos() as f64;
        assert_eq!(sink_bin, sink_wnaf);
        assert_eq!(sink_bin, sink_glv);

        let sc = scalars_per_curve as f64;
        let bin_ms = (bin_ops.ms_total() as f64) / sc;
        let wnaf_ms = (wnaf_ops.ms_total() as f64) / sc;
        let glv_ms = (glv_ops.ms_total() as f64) / sc;
        p2a_rows.push(Panel2ARow {
            curve_id: spec.curve_id.clone(),
            family: spec.family.clone(),
            bits: spec.bits,
            n: spec.n,
            scalars: scalars_per_curve,
            parity_matches,
            binary_ms_per_k: bin_ms,
            wnaf4_ms_per_k: wnaf_ms,
            glv2_ms_per_k: glv_ms,
            binary_ns_per_k: bin_ns / sc,
            wnaf4_ns_per_k: wnaf_ns / sc,
            glv2_ns_per_k: glv_ns / sc,
            speedup_ms_vs_binary: bin_ms / glv_ms,
            speedup_wall_vs_binary: bin_ns / glv_ns,
            speedup_ms_vs_wnaf4: wnaf_ms / glv_ms,
            speedup_wall_vs_wnaf4: wnaf_ns / glv_ns,
        });
    }

    // =========================================================================
    // PANEL 2B: Cold ECDLP revisit_when Audit (14..20b, 100% verified solves)
    // =========================================================================
    let p2b_bits = [14u32, 16, 18, 20];
    let fb_sizes = [24usize, 36, 60, 96];
    let mut p2b_glv_rows: Vec<Panel2BGlvBitRow> = Vec::new();
    let mut p2b_am3_rows: Vec<Panel2BAm3BitRow> = Vec::new();
    let mut total_cold_solves = 0usize;
    let mut total_cold_verified = 0usize;

    for (&bits, &fb_size) in p2b_bits.iter().zip(fb_sizes.iter()) {
        // --- 2B.1: GLV curves (1 j=0 + 1 j=1728 per bit-length) ---
        let (e0, _h0, n0, g0, beta0) = gen_j0_curve(bits, &mut rng_2b_glv);
        let om0 = match g0 {
            Point::Affine(x, y) => Point::Affine(mul_mod(beta0, x, e0.p), y),
            Point::Infinity => unreachable!(),
        };
        let lam0 = e0.bsgs_dlog(g0, om0, n0).unwrap();
        let endo0 = GlvEndo::J0 {
            beta: beta0,
            lambda: lam0,
        };

        let (e1, _h1, n1, g1, ip1) = gen_j1728_curve(bits, &mut rng_2b_glv);
        let i1 = match g1 {
            Point::Affine(x, y) => Point::Affine(neg_mod(x, e1.p), mul_mod(ip1, y, e1.p)),
            Point::Infinity => unreachable!(),
        };
        let lam1 = e1.bsgs_dlog(g1, i1, n1).unwrap();
        let endo1 = GlvEndo::J1728 {
            i_p: ip1,
            lambda: lam1,
        };

        let glv_pair = [(e0, n0, g0, endo0), (e1, n1, g1, endo1)];
        let mut sum_sqrt_n = 0.0;
        let mut sum_plain_gops = 0.0;
        let mut sum_glv_gops = 0.0;
        let mut sum_inc_gops = 0.0;
        let mut sum_plain_ms = 0.0;
        let mut sum_glv_ms = 0.0;
        let mut sum_inc_ms = 0.0;
        let mut sum_glv_wall_per_c = 0.0;
        let mut sum_inc_wall_per_c = 0.0;
        let mut sum_inc_total_s = 0.0;
        let mut sum_glv_total_s = 0.0;
        let mut sum_rho_s = 0.0;
        let mut verified_all = true;
        let mut n_targets = 0usize;

        for &(e, n, gen, endo) in &glv_pair {
            let basis = GlvBasis::compute(n, endo.lambda());
            let table = IcM2Table::build(e, n, fb_size);
            let sqrt_n = (n as f64).sqrt();
            for _ in 0..targets_per_curve {
                let x_secret = rng_2b_tgt.range(2, n - 1);
                let q_pt = e.scalar_mul_affine(x_secret, gen);
                let glv_comb = Glv2DualComb4D::new(e, gen, q_pt, endo, basis);

                let inst = EcdlpInstance {
                    e,
                    n,
                    p_pt: gen,
                    q_pt,
                };
                // Use identical seed for fresh plain & fresh GLV-2 so candidate streams match identically!
                let cand_seed = rng_2b_ic.next_u64();
                let res_plain = solve_ic_m2(
                    inst,
                    &table,
                    IcSamplerMode::FreshPlain,
                    None,
                    &mut SplitMix64::new(cand_seed),
                );
                let res_glv = solve_ic_m2(
                    inst,
                    &table,
                    IcSamplerMode::FreshGlv2,
                    Some(&glv_comb),
                    &mut SplitMix64::new(cand_seed),
                );
                let res_inc = solve_ic_m2(
                    inst,
                    &table,
                    IcSamplerMode::Incremental1Add,
                    None,
                    &mut SplitMix64::new(cand_seed ^ 0x55aa_55aa),
                );
                let res_rho = solve_pollard_rho_w16(e, n, gen, q_pt, 0, &mut rng_2b_rho);

                for ok in [
                    res_plain.verified && res_plain.x_rec == x_secret,
                    res_glv.verified && res_glv.x_rec == x_secret,
                    res_inc.verified && res_inc.x_rec == x_secret,
                    res_rho.verified && res_rho.x_rec == x_secret,
                ] {
                    total_cold_solves += 1;
                    if ok {
                        total_cold_verified += 1;
                    } else {
                        verified_all = false;
                    }
                }
                assert_eq!(res_plain.candidates_tried, res_glv.candidates_tried);

                n_targets += 1;
                sum_sqrt_n += sqrt_n;
                sum_plain_gops +=
                    (res_plain.cand_group_ops as f64) / (res_plain.candidates_tried as f64);
                sum_glv_gops += (res_glv.cand_group_ops as f64) / (res_glv.candidates_tried as f64);
                sum_inc_gops += (res_inc.cand_group_ops as f64) / (res_inc.candidates_tried as f64);
                sum_plain_ms +=
                    (res_plain.cand_ms_ops as f64) / (res_plain.candidates_tried as f64);
                sum_glv_ms += (res_glv.cand_ms_ops as f64) / (res_glv.candidates_tried as f64);
                sum_inc_ms += (res_inc.cand_ms_ops as f64) / (res_inc.candidates_tried as f64);
                sum_glv_wall_per_c +=
                    (res_glv.cand_wall_ns as f64) / (res_glv.candidates_tried as f64);
                sum_inc_wall_per_c +=
                    (res_inc.cand_wall_ns as f64) / (res_inc.candidates_tried as f64);
                sum_inc_total_s +=
                    ((res_inc.pair_table_group_ops + res_inc.cand_group_ops) as f64) / sqrt_n;
                sum_glv_total_s +=
                    ((res_glv.pair_table_group_ops + res_glv.cand_group_ops) as f64) / sqrt_n;
                sum_rho_s += (res_rho.steps as f64) / sqrt_n;
            }
        }
        let nt = n_targets as f64;
        let glv_gops_avg = sum_glv_gops / nt;
        let inc_gops_avg = sum_inc_gops / nt;
        let glv_ms_avg = sum_glv_ms / nt;
        let inc_ms_avg = sum_inc_ms / nt;
        p2b_glv_rows.push(Panel2BGlvBitRow {
            bits,
            targets: n_targets,
            fb_size,
            mean_sqrt_n: sum_sqrt_n / nt,
            verified_all,
            ic_plain_cand_gops_per_cand: sum_plain_gops / nt,
            ic_glv2_cand_gops_per_cand: glv_gops_avg,
            ic_inc_cand_gops_per_cand: inc_gops_avg,
            ic_plain_cand_ms_per_cand: sum_plain_ms / nt,
            ic_glv2_cand_ms_per_cand: glv_ms_avg,
            ic_inc_cand_ms_per_cand: inc_ms_avg,
            inc_vs_glv2_gops_ratio: glv_gops_avg / inc_gops_avg,
            inc_vs_glv2_ms_ratio: glv_ms_avg / inc_ms_avg,
            inc_vs_glv2_wall_ratio: sum_glv_wall_per_c / sum_inc_wall_per_c,
            ic_inc_total_s: sum_inc_total_s / nt,
            ic_glv2_total_s: sum_glv_total_s / nt,
            rho_w16_s: sum_rho_s / nt,
        });

        // --- 2B.2: Generic a = -3 neighbour-routed curves (1 deg-1/any + 1 explicit deg-3 Velu per bit) ---
        let c0 = gen_generic_am3_curve(bits, false, &mut rng_2b_am3);
        let c1 = gen_generic_am3_curve(bits, true, &mut rng_2b_am3);
        let mut deg1_count = 0usize;
        let mut deg3_count = 0usize;
        let mut am3_verified_all = true;
        let mut am3_targets = 0usize;
        let mut sum_orig_s = 0.0;
        let mut sum_am3_s = 0.0;
        let mut sum_orig_ms_step = 0.0;
        let mut sum_am3_ms_step = 0.0;
        let mut sum_orig_wall_step = 0.0;
        let mut sum_am3_wall_step = 0.0;
        let mut sum_mix_orig_ms_step = 0.0;
        let mut sum_mix_am3_ms_step = 0.0;
        let mut sum_gen_ic_s = 0.0;

        for (e, n, gen, map) in [c0, c1] {
            if map.degree() == 1 {
                deg1_count += 1;
            } else {
                deg3_count += 1;
            }
            let e_am3 = map.target_curve();
            let gen_am3 = map.eval(gen);
            let table = IcM2Table::build(e, n, fb_size);
            let sqrt_n = (n as f64).sqrt();
            let transport_ms = 2 * map.transport_ms_per_point();

            for _ in 0..targets_per_curve {
                let x_secret = rng_2b_tgt.range(2, n - 1);
                let q_pt = e.scalar_mul_affine(x_secret, gen);
                let q_am3 = map.eval(q_pt);
                assert_eq!(e_am3.scalar_mul_affine(x_secret, gen_am3), q_am3);

                let r_orig = solve_pollard_rho_w16(e, n, gen, q_pt, 0, &mut rng_2b_rho);
                let r_am3 = solve_pollard_rho_w16(e_am3, n, gen_am3, q_am3, 0, &mut rng_2b_rho);
                let r_mix_orig =
                    solve_pollard_rho_w16(e, n, gen, q_pt, mixed_dbl_branches, &mut rng_2b_rho);
                let r_mix_am3 = solve_pollard_rho_w16(
                    e_am3,
                    n,
                    gen_am3,
                    q_am3,
                    mixed_dbl_branches,
                    &mut rng_2b_rho,
                );
                let r_ic_gen = solve_ic_m2(
                    EcdlpInstance {
                        e,
                        n,
                        p_pt: gen,
                        q_pt,
                    },
                    &table,
                    IcSamplerMode::Incremental1Add,
                    None,
                    &mut rng_2b_ic,
                );

                for ok in [
                    r_orig.verified && r_orig.x_rec == x_secret,
                    r_am3.verified && r_am3.x_rec == x_secret,
                    r_mix_orig.verified && r_mix_orig.x_rec == x_secret,
                    r_mix_am3.verified && r_mix_am3.x_rec == x_secret,
                    r_ic_gen.verified && r_ic_gen.x_rec == x_secret,
                ] {
                    total_cold_solves += 1;
                    if ok {
                        total_cold_verified += 1;
                    } else {
                        am3_verified_all = false;
                    }
                }

                am3_targets += 1;
                sum_orig_s += (r_orig.steps as f64) / sqrt_n;
                sum_am3_s += (r_am3.steps as f64) / sqrt_n;
                sum_orig_ms_step += (r_orig.jac_ms_ops as f64) / (r_orig.steps as f64);
                sum_am3_ms_step +=
                    ((r_am3.jac_ms_ops + transport_ms) as f64) / (r_am3.steps as f64);
                sum_orig_wall_step += (r_orig.wall_ns as f64) / (r_orig.steps as f64);
                sum_am3_wall_step += (r_am3.wall_ns as f64) / (r_am3.steps as f64);
                sum_mix_orig_ms_step +=
                    (r_mix_orig.jac_ms_ops as f64) / (r_mix_orig.steps as f64);
                sum_mix_am3_ms_step +=
                    (r_mix_am3.jac_ms_ops as f64) / (r_mix_am3.steps as f64);
                sum_gen_ic_s +=
                    ((r_ic_gen.pair_table_group_ops + r_ic_gen.cand_group_ops) as f64) / sqrt_n;
            }
        }
        let nt = am3_targets as f64;
        let orig_ms = sum_orig_ms_step / nt;
        let am3_ms = sum_am3_ms_step / nt;
        let orig_w = sum_orig_wall_step / nt;
        let am3_w = sum_am3_wall_step / nt;
        let mix_orig_ms = sum_mix_orig_ms_step / nt;
        let mix_am3_ms = sum_mix_am3_ms_step / nt;
        p2b_am3_rows.push(Panel2BAm3BitRow {
            bits,
            targets: am3_targets,
            deg1_count,
            deg3_count,
            verified_all: am3_verified_all,
            rho_orig_s: sum_orig_s / nt,
            rho_am3_s: sum_am3_s / nt,
            rho_pure_add_ms_per_step_orig: orig_ms,
            rho_pure_add_ms_per_step_am3: am3_ms,
            rho_pure_add_ms_diff_pct: 100.0 * (am3_ms - orig_ms) / orig_ms,
            rho_pure_add_wall_diff_pct: 100.0 * (am3_w - orig_w) / orig_w,
            rho_mixed_ms_per_step_orig: mix_orig_ms,
            rho_mixed_ms_per_step_am3: mix_am3_ms,
            rho_mixed_ms_saving_pct: 100.0 * (mix_orig_ms - mix_am3_ms) / mix_orig_ms,
            ic_inc_generic_s: sum_gen_ic_s / nt,
        });
    }

    // =========================================================================
    // Aggregate Summaries & Emit Exact JSON
    // =========================================================================
    let unit_rows: Vec<&EndoRow> = endo_rows.iter().filter(|r| r.is_unit).collect();
    let nonunit_rows: Vec<&EndoRow> = endo_rows.iter().filter(|r| !r.is_unit).collect();
    let all_units_in_2346 = unit_rows
        .iter()
        .all(|r| matches!(r.ord_n, 2 | 3 | 4 | 6) && r.verified_on_curve);
    let all_nonunits_gt_sqrt_n = nonunit_rows
        .iter()
        .all(|r| (r.ord_n as f64) > (r.n as f64).sqrt() && r.verified_on_curve);
    let nonunits_index_le_24 = nonunit_rows.iter().filter(|r| r.index_c <= 24).count();
    let min_nonunit_ord_over_sqrt_n = nonunit_rows
        .iter()
        .map(|r| r.ord_over_sqrt_n)
        .fold(f64::INFINITY, f64::min);
    let max_nonunit_ord_over_sqrt_n = nonunit_rows
        .iter()
        .map(|r| r.ord_over_sqrt_n)
        .fold(0.0f64, f64::max);
    let max_unit_ord = unit_rows.iter().map(|r| r.ord_n).max().unwrap_or(0);
    let log_n_xs: Vec<f64> = nonunit_rows.iter().map(|r| (r.n as f64).ln()).collect();
    let log_ratio_ys: Vec<f64> = nonunit_rows
        .iter()
        .map(|r| r.ord_over_sqrt_n.ln())
        .collect();
    let nonunit_ord_ratio_log_slope = ols_slope(&log_n_xs, &log_ratio_ys);

    let p2a_total_scalars: usize = p2a_rows.iter().map(|r| r.scalars).sum();
    let p2a_total_parity: usize = p2a_rows.iter().map(|r| r.parity_matches).sum();
    let p2a_min_speedup_ms = p2a_rows
        .iter()
        .map(|r| r.speedup_ms_vs_binary)
        .fold(f64::INFINITY, f64::min);
    let p2a_max_speedup_ms = p2a_rows
        .iter()
        .map(|r| r.speedup_ms_vs_binary)
        .fold(0.0f64, f64::max);
    let p2a_mean_speedup_ms =
        p2a_rows.iter().map(|r| r.speedup_ms_vs_binary).sum::<f64>() / (p2a_rows.len() as f64);
    let p2a_min_speedup_wall = p2a_rows
        .iter()
        .map(|r| r.speedup_wall_vs_binary)
        .fold(f64::INFINITY, f64::min);
    let p2a_mean_speedup_wall =
        p2a_rows.iter().map(|r| r.speedup_wall_vs_binary).sum::<f64>() / (p2a_rows.len() as f64);
    let p2a_mean_speedup_ms_wnaf4 =
        p2a_rows.iter().map(|r| r.speedup_ms_vs_wnaf4).sum::<f64>() / (p2a_rows.len() as f64);

    let p2b_min_inc_vs_glv_gops = p2b_glv_rows
        .iter()
        .map(|r| r.inc_vs_glv2_gops_ratio)
        .fold(f64::INFINITY, f64::min);
    let p2b_max_inc_vs_glv_gops = p2b_glv_rows
        .iter()
        .map(|r| r.inc_vs_glv2_gops_ratio)
        .fold(0.0f64, f64::max);
    let p2b_min_inc_vs_glv_ms = p2b_glv_rows
        .iter()
        .map(|r| r.inc_vs_glv2_ms_ratio)
        .fold(f64::INFINITY, f64::min);
    let p2b_max_inc_vs_glv_ms = p2b_glv_rows
        .iter()
        .map(|r| r.inc_vs_glv2_ms_ratio)
        .fold(0.0f64, f64::max);
    let p2b_min_inc_vs_glv_wall = p2b_glv_rows
        .iter()
        .map(|r| r.inc_vs_glv2_wall_ratio)
        .fold(f64::INFINITY, f64::min);
    let p2b_max_am3_pure_add_diff_pct = p2b_am3_rows
        .iter()
        .map(|r| r.rho_pure_add_ms_diff_pct.abs())
        .fold(0.0f64, f64::max);
    let p2b_max_am3_mixed_saving_pct = p2b_am3_rows
        .iter()
        .map(|r| r.rho_mixed_ms_saving_pct)
        .fold(0.0f64, f64::max);

    let elapsed_s = t_start.elapsed().as_secs_f64();

    // Format exact deterministic JSON
    let mut out = String::with_capacity(64 * 1024);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-GLV-LOOP-ORBIT-RHO-IC-20261225\",\n");
    out.push_str(&format!("  \"wall_s\": {:.4},\n", elapsed_s));

    // panel1_summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str("    \"total_curves\": 32,\n");
    out.push_str(&format!("    \"total_unit_checks\": {},\n", unit_rows.len()));
    out.push_str(&format!(
        "    \"total_nonunit_endos\": {},\n",
        nonunit_rows.len()
    ));
    out.push_str(&format!(
        "    \"all_units_in_2346\": {},\n",
        all_units_in_2346
    ));
    out.push_str(&format!("    \"max_unit_ord\": {},\n", max_unit_ord));
    out.push_str(&format!(
        "    \"all_nonunits_gt_sqrt_n\": {},\n",
        all_nonunits_gt_sqrt_n
    ));
    out.push_str(&format!(
        "    \"nonunits_index_le_24\": {},\n",
        nonunits_index_le_24
    ));
    out.push_str(&format!(
        "    \"min_nonunit_ord_over_sqrt_n\": {:.4},\n",
        min_nonunit_ord_over_sqrt_n
    ));
    out.push_str(&format!(
        "    \"max_nonunit_ord_over_sqrt_n\": {:.4},\n",
        max_nonunit_ord_over_sqrt_n
    ));
    out.push_str(&format!(
        "    \"nonunit_ord_ratio_log_slope\": {:.4}\n",
        nonunit_ord_ratio_log_slope
    ));
    out.push_str("  },\n");

    // panel2a_summary
    out.push_str("  \"panel2a_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p2a_rows.len()));
    out.push_str(&format!("    \"total_scalars\": {},\n", p2a_total_scalars));
    out.push_str(&format!(
        "    \"total_parity_matches\": {},\n",
        p2a_total_parity
    ));
    out.push_str(&format!(
        "    \"min_speedup_ms_vs_binary\": {:.4},\n",
        p2a_min_speedup_ms
    ));
    out.push_str(&format!(
        "    \"max_speedup_ms_vs_binary\": {:.4},\n",
        p2a_max_speedup_ms
    ));
    out.push_str(&format!(
        "    \"mean_speedup_ms_vs_binary\": {:.4},\n",
        p2a_mean_speedup_ms
    ));
    out.push_str(&format!(
        "    \"min_speedup_wall_vs_binary\": {:.4},\n",
        p2a_min_speedup_wall
    ));
    out.push_str(&format!(
        "    \"mean_speedup_wall_vs_binary\": {:.4},\n",
        p2a_mean_speedup_wall
    ));
    out.push_str(&format!(
        "    \"mean_speedup_ms_vs_wnaf4\": {:.4}\n",
        p2a_mean_speedup_ms_wnaf4
    ));
    out.push_str("  },\n");

    // panel2b_summary
    out.push_str("  \"panel2b_summary\": {\n");
    out.push_str(&format!(
        "    \"total_cold_solves\": {},\n",
        total_cold_solves
    ));
    out.push_str(&format!(
        "    \"total_cold_verified\": {},\n",
        total_cold_verified
    ));
    out.push_str(&format!(
        "    \"min_inc_vs_glv2_gops_ratio\": {:.4},\n",
        p2b_min_inc_vs_glv_gops
    ));
    out.push_str(&format!(
        "    \"max_inc_vs_glv2_gops_ratio\": {:.4},\n",
        p2b_max_inc_vs_glv_gops
    ));
    out.push_str(&format!(
        "    \"min_inc_vs_glv2_ms_ratio\": {:.4},\n",
        p2b_min_inc_vs_glv_ms
    ));
    out.push_str(&format!(
        "    \"max_inc_vs_glv2_ms_ratio\": {:.4},\n",
        p2b_max_inc_vs_glv_ms
    ));
    out.push_str(&format!(
        "    \"min_inc_vs_glv2_wall_ratio\": {:.4},\n",
        p2b_min_inc_vs_glv_wall
    ));
    out.push_str(&format!(
        "    \"max_am3_pure_add_ms_diff_pct\": {:.4},\n",
        p2b_max_am3_pure_add_diff_pct
    ));
    out.push_str(&format!(
        "    \"max_am3_mixed_saving_pct\": {:.4}\n",
        p2b_max_am3_mixed_saving_pct
    ));
    out.push_str("  },\n");

    // panel1_rows
    out.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in endo_rows.iter().enumerate() {
        let comma = if idx + 1 == endo_rows.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"curve_id\":\"{}\",\"family\":\"{}\",\"disc\":{},\"bits\":{},\"p\":{},\"h\":{},\"n\":{},\"endo_name\":\"{}\",\"is_unit\":{},\"norm\":\"{}\",\"lambda\":{},\"ord_n\":{},\"index_c\":{},\"ord_over_sqrt_n\":{:.4},\"verified\":{}}}{}\n",
            r.curve_id, r.family, r.disc, r.bits, r.p, r.h, r.n, r.endo_name, r.is_unit, r.norm_label, r.lambda, r.ord_n, r.index_c, r.ord_over_sqrt_n, r.verified_on_curve, comma
        ));
    }
    out.push_str("  ],\n");

    // panel2a_rows
    out.push_str("  \"panel2a_rows\": [\n");
    for (idx, r) in p2a_rows.iter().enumerate() {
        let comma = if idx + 1 == p2a_rows.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"curve_id\":\"{}\",\"family\":\"{}\",\"bits\":{},\"n\":{},\"scalars\":{},\"parity_matches\":{},\"binary_ms_per_k\":{:.2},\"wnaf4_ms_per_k\":{:.2},\"glv2_ms_per_k\":{:.2},\"binary_ns_per_k\":{:.1},\"wnaf4_ns_per_k\":{:.1},\"glv2_ns_per_k\":{:.1},\"speedup_ms_vs_binary\":{:.4},\"speedup_wall_vs_binary\":{:.4},\"speedup_ms_vs_wnaf4\":{:.4},\"speedup_wall_vs_wnaf4\":{:.4}}}{}\n",
            r.curve_id, r.family, r.bits, r.n, r.scalars, r.parity_matches, r.binary_ms_per_k, r.wnaf4_ms_per_k, r.glv2_ms_per_k, r.binary_ns_per_k, r.wnaf4_ns_per_k, r.glv2_ns_per_k, r.speedup_ms_vs_binary, r.speedup_wall_vs_binary, r.speedup_ms_vs_wnaf4, r.speedup_wall_vs_wnaf4, comma
        ));
    }
    out.push_str("  ],\n");

    // panel2b_glv_rows
    out.push_str("  \"panel2b_glv_rows\": [\n");
    for (idx, r) in p2b_glv_rows.iter().enumerate() {
        let comma = if idx + 1 == p2b_glv_rows.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"bits\":{},\"targets\":{},\"fb_size\":{},\"mean_sqrt_n\":{:.2},\"verified_all\":{},\"ic_plain_cand_gops\":{:.3},\"ic_glv2_cand_gops\":{:.3},\"ic_inc_cand_gops\":{:.3},\"ic_plain_cand_ms\":{:.2},\"ic_glv2_cand_ms\":{:.2},\"ic_inc_cand_ms\":{:.2},\"inc_vs_glv2_gops_ratio\":{:.3},\"inc_vs_glv2_ms_ratio\":{:.3},\"inc_vs_glv2_wall_ratio\":{:.3},\"ic_inc_total_s\":{:.3},\"ic_glv2_total_s\":{:.3},\"rho_w16_s\":{:.3}}}{}\n",
            r.bits, r.targets, r.fb_size, r.mean_sqrt_n, r.verified_all, r.ic_plain_cand_gops_per_cand, r.ic_glv2_cand_gops_per_cand, r.ic_inc_cand_gops_per_cand, r.ic_plain_cand_ms_per_cand, r.ic_glv2_cand_ms_per_cand, r.ic_inc_cand_ms_per_cand, r.inc_vs_glv2_gops_ratio, r.inc_vs_glv2_ms_ratio, r.inc_vs_glv2_wall_ratio, r.ic_inc_total_s, r.ic_glv2_total_s, r.rho_w16_s, comma
        ));
    }
    out.push_str("  ],\n");

    // panel2b_am3_rows
    out.push_str("  \"panel2b_am3_rows\": [\n");
    for (idx, r) in p2b_am3_rows.iter().enumerate() {
        let comma = if idx + 1 == p2b_am3_rows.len() { "" } else { "," };
        out.push_str(&format!(
            "    {{\"bits\":{},\"targets\":{},\"deg1_count\":{},\"deg3_count\":{},\"verified_all\":{},\"rho_orig_s\":{:.3},\"rho_am3_s\":{:.3},\"rho_pure_add_ms_step_orig\":{:.4},\"rho_pure_add_ms_step_am3\":{:.4},\"rho_pure_add_ms_diff_pct\":{:.4},\"rho_pure_add_wall_diff_pct\":{:.3},\"rho_mixed_ms_step_orig\":{:.4},\"rho_mixed_ms_step_am3\":{:.4},\"rho_mixed_ms_saving_pct\":{:.3},\"ic_inc_generic_s\":{:.3}}}{}\n",
            r.bits, r.targets, r.deg1_count, r.deg3_count, r.verified_all, r.rho_orig_s, r.rho_am3_s, r.rho_pure_add_ms_per_step_orig, r.rho_pure_add_ms_per_step_am3, r.rho_pure_add_ms_diff_pct, r.rho_pure_add_wall_diff_pct, r.rho_mixed_ms_per_step_orig, r.rho_mixed_ms_per_step_am3, r.rho_mixed_ms_saving_pct, r.ic_inc_generic_s, comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(out_path, &out).expect("write results.json");

    eprintln!(
        "Wave 56D complete in {:.2}s | Panel1: 32 curves ({} units in {{2,3,4,6}}: {}, {} non-units > sqrt(N): {}, slope={:.4}) | Panel2A: {}/{} parity, GLV-2 speedup {:.2}x M+S / {:.2}x wall | Panel2B: {}/{} cold solves, inc/glv2 {:.2}x..{:.2}x gops, a=-3 pure-add diff {:.4}%",
        elapsed_s,
        unit_rows.len(),
        all_units_in_2346,
        nonunit_rows.len(),
        all_nonunits_gt_sqrt_n,
        nonunit_ord_ratio_log_slope,
        p2a_total_parity,
        p2a_total_scalars,
        p2a_mean_speedup_ms,
        p2a_mean_speedup_wall,
        total_cold_verified,
        total_cold_solves,
        p2b_min_inc_vs_glv_gops,
        p2b_max_inc_vs_glv_gops,
        p2b_max_am3_pure_add_diff_pct,
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            _ => i += 1,
        }
    }
    let seeds = seeds_path.expect("usage: prime_glv_orbit --seeds SEEDS.json --out results.json");
    let out = out_path.expect("usage: prime_glv_orbit --seeds SEEDS.json --out results.json");
    let _ = isqrt_u64(4);
    run_experiment(Path::new(&seeds), Path::new(&out));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::JacPoint;

    #[test]
    fn test_mult_order_exact() {
        assert_eq!(mult_order_mod_prime(1, 17), 1);
        assert_eq!(mult_order_mod_prime(16, 17), 2);
        assert_eq!(mult_order_mod_prime(2, 17), 8);
        assert_eq!(mult_order_mod_prime(3, 17), 16);
    }

    #[test]
    fn test_jacobian_branches_match_affine() {
        let mut rng = SplitMix64::new(42);
        // a = 0 (j = 0)
        let (e0, _, _, g0, _) = gen_j0_curve(14, &mut rng);
        let mut ops = OpCount::default();
        let d_jac = e0.jac_to_affine(e0.jac_dbl(JacPoint::from_affine(g0), &mut ops), &mut ops);
        assert_eq!(d_jac, e0.add_affine(g0, g0));

        // a = -3 (generic neighbour)
        let (eg, _ng, gg, map) = gen_generic_am3_curve(14, false, &mut rng);
        let e3 = map.target_curve();
        let g3 = map.eval(gg);
        assert_eq!(e3.a, eg.p - 3);
        let mut ops3 = OpCount::default();
        let j1 = e3.jac_dbl(JacPoint::from_affine(g3), &mut ops3);
        assert_eq!(ops3.fmul, 3);
        assert_eq!(ops3.fsqr, 5);
        let j2 = e3.jac_dbl(j1, &mut ops3);
        let mut d_ops = OpCount::default();
        assert_eq!(
            e3.jac_to_affine(j2, &mut d_ops),
            e3.scalar_mul_affine(4, g3)
        );
        // General a != 0, -3
        let mut ops_g = OpCount::default();
        let jg = eg.jac_dbl(JacPoint::from_affine(gg), &mut ops_g);
        assert_eq!(ops_g.fmul, 4);
        assert_eq!(ops_g.fsqr, 6);
        assert_eq!(
            eg.jac_to_affine(jg, &mut d_ops),
            eg.add_affine(gg, gg)
        );
    }

    #[test]
    fn test_glv2_parity_and_decomposition() {
        let mut rng = SplitMix64::new(1337);
        let (e, _, n, gen, beta) = gen_j0_curve(16, &mut rng);
        let om_p = match gen {
            Point::Affine(x, y) => Point::Affine(mul_mod(beta, x, e.p), y),
            Point::Infinity => unreachable!(),
        };
        let lam = e.bsgs_dlog(gen, om_p, n).unwrap();
        let endo = GlvEndo::J0 { beta, lambda: lam };
        let basis = GlvBasis::compute(n, lam);
        for _ in 0..64 {
            let k = rng.range(1, n);
            let (p_bin, _) = scalar_mul_binary_da(e, k, gen);
            let (p_wnaf, _) = scalar_mul_wnaf4(e, k, gen);
            let (p_glv, _) = scalar_mul_glv2_shamir(e, k, gen, endo, &basis);
            assert_eq!(p_bin, p_wnaf);
            assert_eq!(p_bin, p_glv);
        }
    }

    #[test]
    fn test_small_cm_velu_all_four_discriminants() {
        let mut rng = SplitMix64::new(2026);
        for (disc, expected_norm) in [(-7, 2u64), (-8, 2), (-11, 3), (-19, 5)] {
            let (e, _h, n, gen) = gen_small_cm_curve(disc, 14, &mut rng);
            let (norm_d, lam_d) = build_small_cm_endomorphism(e, disc, n, gen, &mut rng);
            assert_eq!(norm_d, expected_norm);
            let ord = mult_order_mod_prime(lam_d, n);
            assert!((ord as f64) > (n as f64).sqrt());
        }
    }

    #[test]
    fn test_generic_3_isogeny_loop_and_ic_rho() {
        let mut rng = SplitMix64::new(9999);
        let (e, n, gen, loop_len, lam) = gen_generic_crater_curve(14, &mut rng);
        assert!(loop_len >= 2);
        let ord = mult_order_mod_prime(lam, n);
        assert!((ord as f64) > (n as f64).sqrt());

        let x_sec = rng.range(2, n - 1);
        let q = e.scalar_mul_affine(x_sec, gen);
        let r_rho = solve_pollard_rho_w16(e, n, gen, q, 0, &mut rng);
        assert!(r_rho.verified && r_rho.x_rec == x_sec);

        let tbl = IcM2Table::build(e, n, 24);
        let r_ic = solve_ic_m2(
            EcdlpInstance {
                e,
                n,
                p_pt: gen,
                q_pt: q,
            },
            &tbl,
            IcSamplerMode::Incremental1Add,
            None,
            &mut rng,
        );
        assert!(r_ic.verified && r_ic.x_rec == x_sec);
    }
}
