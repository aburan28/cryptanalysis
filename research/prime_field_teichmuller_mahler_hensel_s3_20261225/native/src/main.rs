#![forbid(unsafe_code)]
#![allow(clippy::too_many_arguments)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_teichmuller_mahler_s3::{
    binned_mi_bits, fwht_max_abs, gen_anomalous_curve, gen_generic_prime_curve,
    gen_j0_prime_curve, gen_j1728_h2_curve, inv_mod_u64, is_inf_proj, is_on_curve_proj,
    is_smooth_curve_fp, lift_point_hensel, mahler_eval, mahler_forward_diffs, mul_mod_u64,
    ols_loglog, pearson_r, pow_mod_u64, proj_to_affine, proj_to_formal_t, random_prime_bits,
    rcb_add, rcb_scalar_mul, semaev_s3, solve_fp_direct_m2_ic, solve_pollard_rho_w16,
    solve_teich_zp2_m2_ic, sqrt_mod_p, sub_mod_u64, teichmuller_lift, CurveFp, FpPt, OlsFit,
    ProjPt, RingMod, SplitMix64,
};

// ============================================================================
// Minimal Zero-Dep JSON Reader for SEEDS.json
// ============================================================================

struct SeedsConfig {
    s_panel1a: u64,
    s_panel1b: u64,
    s_panel2_curves: u64,
    s_panel2a: u64,
    s_panel2b: u64,
    s_panel2b_null: u64,
    s_panel2c_stats: u64,
    s_panel2c_yield: u64,
    s_panel3_curves: u64,
    s_panel3a: u64,
    s_panel3b_targets: u64,
    s_panel3b_rho: u64,
    panel1a_prime_bits: Vec<u32>,
    panel1a_k: u32,
    panel1a_max_order: usize,
    panel1a_heldout: usize,
    panel1b_bits: Vec<u32>,
    panel1b_mahler_pts: usize,
    panel1b_targets: usize,
    panel2_j0_bits: Vec<u32>,
    panel2_j1728_bits: Vec<u32>,
    panel2_generic_bits: Vec<u32>,
    panel2_k_values: Vec<u32>,
    panel2_hom_pairs: usize,
    panel2_mahler_k: u32,
    panel2_mahler_trajs: usize,
    panel2_mahler_max_order: usize,
    panel2_mahler_heldout: usize,
    panel2_x1_max_pts: usize,
    panel2_fwht_window: usize,
    panel2_mi_bins: usize,
    panel2_perm_reps: usize,
    panel2_m2_targets: usize,
    panel3_curve_bits: Vec<u32>,
    panel3_k_values: Vec<u32>,
    panel3_genuine: usize,
    panel3_random: usize,
    panel3_arb_contrast: usize,
    panel3_cold_targets: usize,
    panel3_rho_w: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let after = &text[pos + needle.len()..];
    let colon = after.find(':').expect("colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("bad u64 for {key}: {e}"))
}

fn extract_u32_vec(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key}"));
    let after = &text[pos + needle.len()..];
    let lb = after.find('[').expect("[");
    let rb = after[lb..].find(']').expect("]");
    let inner = &after[lb + 1..lb + rb];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("u32 elem"))
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    SeedsConfig {
        s_panel1a: extract_u64(&text, "panel1a_formal_group"),
        s_panel1b: extract_u64(&text, "panel1b_anomalous_smart"),
        s_panel2_curves: extract_u64(&text, "panel2_curve_gen"),
        s_panel2a: extract_u64(&text, "panel2a_homomorphism"),
        s_panel2b: extract_u64(&text, "panel2b_mahler_audit"),
        s_panel2b_null: extract_u64(&text, "panel2b_null_perm"),
        s_panel2c_stats: extract_u64(&text, "panel2c_x1_stats"),
        s_panel2c_yield: extract_u64(&text, "panel2c_m2_yield"),
        s_panel3_curves: extract_u64(&text, "panel3_curve_gen"),
        s_panel3a: extract_u64(&text, "panel3a_hensel_s3"),
        s_panel3b_targets: extract_u64(&text, "panel3b_cold_ecdlp"),
        s_panel3b_rho: extract_u64(&text, "panel3b_rho_walks"),
        panel1a_prime_bits: extract_u32_vec(&text, "panel1a_prime_bits"),
        panel1a_k: extract_u64(&text, "k_precision") as u32,
        panel1a_max_order: extract_u64(&text, "mahler_max_order") as usize,
        panel1a_heldout: extract_u64(&text, "heldout_scalars_per_prime") as usize,
        panel1b_bits: extract_u32_vec(&text, "panel1b_anomalous_bits"),
        panel1b_mahler_pts: extract_u64(&text, "mahler_test_points") as usize,
        panel1b_targets: extract_u64(&text, "targets_per_curve") as usize,
        panel2_j0_bits: extract_u32_vec(&text, "panel2_j0_bits"),
        panel2_j1728_bits: extract_u32_vec(&text, "panel2_j1728_bits"),
        panel2_generic_bits: extract_u32_vec(&text, "panel2_generic_bits"),
        panel2_k_values: extract_u32_vec(&text, "k_values"),
        panel2_hom_pairs: extract_u64(&text, "hom_pairs_per_curve_k") as usize,
        panel2_mahler_k: extract_u64(&text, "mahler_k") as u32,
        panel2_mahler_trajs: extract_u64(&text, "mahler_trajectories_per_curve") as usize,
        panel2_mahler_max_order: extract_u64(&text, "mahler_max_order") as usize,
        panel2_mahler_heldout: extract_u64(&text, "mahler_heldout_per_curve") as usize,
        panel2_x1_max_pts: extract_u64(&text, "x1_points_max_per_curve") as usize,
        panel2_fwht_window: extract_u64(&text, "fwht_window") as usize,
        panel2_mi_bins: extract_u64(&text, "mi_bins") as usize,
        panel2_perm_reps: extract_u64(&text, "perm_null_reps") as usize,
        panel2_m2_targets: extract_u64(&text, "m2_yield_targets_per_curve") as usize,
        panel3_curve_bits: extract_u32_vec(&text, "panel3_curve_bits"),
        panel3_k_values: extract_u32_vec(&text, "k_values"),
        panel3_genuine: extract_u64(&text, "genuine_triples_per_curve") as usize,
        panel3_random: extract_u64(&text, "random_triples_per_curve") as usize,
        panel3_arb_contrast: extract_u64(&text, "arbitrary_lift_contrast_per_curve") as usize,
        panel3_cold_targets: extract_u64(&text, "cold_targets_per_curve") as usize,
        panel3_rho_w: extract_u64(&text, "rho_walk_width") as usize,
    }
}

/// Extract second occurrence of a key (for panel2_params.mahler_max_order).
fn extract_u64_nth(text: &str, key: &str, nth: usize) -> u64 {
    let needle = format!("\"{key}\"");
    let mut start = 0usize;
    for _ in 0..=nth {
        let pos = text[start..]
            .find(&needle)
            .unwrap_or_else(|| panic!("missing {nth}-th key {key}"));
        start += pos + needle.len();
    }
    let after = &text[start..];
    let colon = after.find(':').expect("colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("u64 nth")
}

// ============================================================================
// Helper: Batched Z^{-1} mod p^k and 4-bit Windowed Scalar Mul on E~(Z/p^k Z)
// ============================================================================

fn batch_inv_ring(ring: &RingMod, vals: &[u128]) -> Vec<u128> {
    let n = vals.len();
    if n == 0 {
        return Vec::new();
    }
    let mut prefix = vec![0u128; n];
    prefix[0] = vals[0] % ring.m;
    for i in 1..n {
        prefix[i] = ring.mul(prefix[i - 1], vals[i] % ring.m);
    }
    let mut inv_all = ring.inv(prefix[n - 1]).expect("batch_inv_ring unit");
    let mut out = vec![0u128; n];
    for i in (1..n).rev() {
        out[i] = ring.mul(inv_all, prefix[i - 1]);
        inv_all = ring.mul(inv_all, vals[i] % ring.m);
    }
    out[0] = inv_all;
    out
}

struct WindowTable {
    windows: Vec<[ProjPt; 16]>,
}

impl WindowTable {
    fn build(ring: &RingMod, a: u128, b3: u128, base: ProjPt, max_bits: u32) -> Self {
        let n_win = max_bits.div_ceil(4) as usize;
        let mut windows = Vec::with_capacity(n_win);
        let mut cur_base = base;
        for _ in 0..n_win {
            let mut tbl = [ProjPt::INF; 16];
            tbl[1] = cur_base;
            for d in 2..16 {
                tbl[d] = rcb_add(ring, a, b3, tbl[d - 1], cur_base);
            }
            windows.push(tbl);
            // Multiply cur_base by 16 (4 doublings)
            for _ in 0..4 {
                cur_base = rcb_add(ring, a, b3, cur_base, cur_base);
            }
        }
        Self { windows }
    }

    fn mul(&self, ring: &RingMod, a: u128, b3: u128, mut s: u64) -> ProjPt {
        let mut acc = ProjPt::INF;
        let mut first = true;
        for tbl in &self.windows {
            let nib = (s & 0xF) as usize;
            s >>= 4;
            if nib != 0 {
                if first {
                    acc = tbl[nib];
                    first = false;
                } else {
                    acc = rcb_add(ring, a, b3, acc, tbl[nib]);
                }
            }
            if s == 0 {
                break;
            }
        }
        acc
    }
}

/// Hensel-lift primitive cube root of unity w0 (w0^2 + w0 + 1 == 0 mod p) to mod p^k.
fn hensel_lift_omega3(ring: &RingMod) -> u128 {
    let p = ring.p;
    // Find w0 != 1 with w0^3 == 1 mod p
    let mut g = 2u64;
    let w0 = loop {
        let cand = pow_mod_u64(g, (p - 1) / 3, p);
        if cand != 1 {
            break cand;
        }
        g += 1;
    };
    let mut w = w0 as u128;
    let mut cur_k = 1u32;
    while cur_k < ring.k {
        let next_k = (cur_k * 2).min(ring.k);
        let sub = RingMod::new(p, next_k);
        let wm = w % sub.m;
        let f = sub.add(sub.add(sub.sqr(wm), wm), 1);
        let df = sub.add(sub.add(wm, wm), 1);
        let step = sub.mul(f, sub.inv(df).unwrap());
        w = sub.sub(wm, step);
        cur_k = next_k;
    }
    debug_assert_eq!(ring.add(ring.add(ring.sqr(w), w), 1), 0);
    w
}

/// Hensel-lift primitive 4th root of unity i0 (i0^2 == -1 mod p) to mod p^k.
fn hensel_lift_i4(ring: &RingMod) -> u128 {
    let p = ring.p;
    let i0 = sqrt_mod_p(p - 1, p).expect("p == 1 mod 4");
    ring.hensel_lift_sqrt(i0, ring.m - 1).unwrap()
}

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}}}",
        f.slope, f.intercept, f.r2, f.ci_low, f.ci_high
    )
}

// ============================================================================
// Main Experiment Driver
// ============================================================================

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown arg {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty());

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read seeds");
    let mut cfg = load_seeds(Path::new(&seeds_path));
    cfg.panel2_mahler_max_order = extract_u64_nth(&seeds_text, "mahler_max_order", 1) as usize;

    // ------------------------------------------------------------------------
    // PANEL 1A: Positive Control — E_1(Z/p^4 Z) Mahler/Amice Analytic Convergence
    // ------------------------------------------------------------------------
    let mut rng1a = SplitMix64::new(cfg.s_panel1a);
    let mut p1a_rows_json = Vec::new();
    let mut p1a_amice_exact = 0usize;
    let mut p1a_total_heldout = 0usize;
    let mut p1a_mahler_exact = 0usize;
    let mut p1a_scalar_exact = 0usize;
    let mut p1a_vp_a1_exact = 0usize;
    let mut p1a_vp_a2_ge2 = 0usize;
    let mut p1a_vp_a3_ge3 = 0usize;
    let mut p1a_am_zero_ge4 = 0usize;
    let mut p1a_am_total_ge4 = 0usize;

    for (idx, &bits) in cfg.panel1a_prime_bits.iter().enumerate() {
        let p = random_prime_bits(bits, 0, 0, &mut rng1a);
        let (a_fp, b_fp) = loop {
            let a = 1 + rng1a.gen_range(p - 1);
            let b = 1 + rng1a.gen_range(p - 1);
            if is_smooth_curve_fp(p, a, b) {
                break (a, b);
            }
        };
        let ring = RingMod::new(p, cfg.panel1a_k);
        let a = a_fp as u128;
        let b = b_fp as u128;
        let b3 = ring.add(ring.add(b, b), b);
        let u0 = 1 + rng1a.gen_range(p - 1);
        let t1 = ((u0 as u128) * (p as u128)) % ring.m;
        let mut w1 = ring.mul(ring.sqr(t1), t1);
        for _ in 0..3 {
            let t1_3 = ring.mul(ring.sqr(t1), t1);
            let w1_2 = ring.sqr(w1);
            let w1_3 = ring.mul(w1_2, w1);
            w1 = ring.add(ring.add(t1_3, ring.mul(a, ring.mul(t1, w1_2))), ring.mul(b, w1_3));
        }
        let p1 = ProjPt {
            x: ring.neg(t1),
            y: 1,
            z: ring.neg(w1),
        };
        assert!(is_on_curve_proj(&ring, a, b, p1));

        let mut vals = Vec::with_capacity(cfg.panel1a_max_order + 1);
        for n in 0..=cfg.panel1a_max_order as u128 {
            let pn = rcb_scalar_mul(&ring, a, b3, p1, n);
            assert!(is_on_curve_proj(&ring, a, b, pn));
            vals.push(proj_to_formal_t(&ring, pn).expect("formal t"));
        }
        let coeffs = mahler_forward_diffs(&ring, &vals, cfg.panel1a_max_order);
        let vp1 = ring.valuation_p(coeffs[1]);
        let vp2 = ring.valuation_p(coeffs[2]);
        let vp3 = ring.valuation_p(coeffs[3]);
        let mut all_ge4_zero = true;
        for &c in &coeffs[4..] {
            p1a_am_total_ge4 += 1;
            if c == 0 {
                p1a_am_zero_ge4 += 1;
            } else {
                all_ge4_zero = false;
            }
        }
        if vp1 == 1 {
            p1a_vp_a1_exact += 1;
        }
        if vp2 >= 2 {
            p1a_vp_a2_ge2 += 1;
        }
        if vp3 >= 3 {
            p1a_vp_a3_ge3 += 1;
        }
        let amice_ok = vp1 == 1 && vp2 >= 2 && vp3 >= 3 && all_ge4_zero;
        if amice_ok {
            p1a_amice_exact += 1;
        }

        // Held-out 4-point Mahler interpolation + O(1) scalar recovery mod p^3
        let ring3 = RingMod::new(p, 3);
        let a1_div_p = coeffs[1] / (p as u128);
        let inv_a1_div_p = ring3.inv(a1_div_p % ring3.m).unwrap();
        let mut h_interp_ok = 0usize;
        let mut h_scalar_ok = 0usize;
        for _ in 0..cfg.panel1a_heldout {
            let n = 4 + rng1a.gen_range_u128(ring3.m - 4);
            let pn = rcb_scalar_mul(&ring, a, b3, p1, n);
            let t_exact = proj_to_formal_t(&ring, pn).unwrap();
            let t_interp = mahler_eval(&ring, &coeffs[..4], n);
            if t_exact == t_interp {
                h_interp_ok += 1;
            }
            let t_div_p = t_exact / (p as u128);
            let n_rec = ring3.mul(t_div_p % ring3.m, inv_a1_div_p);
            if n_rec == n % ring3.m {
                h_scalar_ok += 1;
            }
        }
        p1a_total_heldout += cfg.panel1a_heldout;
        p1a_mahler_exact += h_interp_ok;
        p1a_scalar_exact += h_scalar_ok;

        p1a_rows_json.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"vp_a1\": {}, \"vp_a2\": {}, \"vp_a3\": {}, \"all_ge4_zero\": {}, \"heldout_interp_ok\": {}, \"heldout_scalar_ok\": {}, \"heldout_total\": {}}}",
            idx, bits, p, a_fp, b_fp, vp1, vp2, vp3, all_ge4_zero, h_interp_ok, h_scalar_ok, cfg.panel1a_heldout
        ));
    }

    // ------------------------------------------------------------------------
    // PANEL 1B: Positive Control — Anomalous #E(F_p) = p Smart Lift (Z/p^2 Z)
    // ------------------------------------------------------------------------
    let mut rng1b = SplitMix64::new(cfg.s_panel1b);
    let mut p1b_rows_json = Vec::new();
    let mut p1b_delta2_total = 0usize;
    let mut p1b_delta2_zero = 0usize;
    let mut p1b_solves_total = 0usize;
    let mut p1b_solves_ok = 0usize;

    for (idx, &bits) in cfg.panel1b_bits.iter().enumerate() {
        let (curve, cm_d) = gen_anomalous_curve(bits, idx, &mut rng1b);
        assert_eq!(curve.order_e, curve.p);
        let ring2 = RingMod::new(curve.p, 2);
        let FpPt::Aff(gx, gy) = curve.gen else {
            panic!("anomalous gen");
        };
        // Find non-canonical lift E~/Z/p^2 Z where psi(G~) != 0 mod p
        let (a_lift, b_lift, psi_g) = loop {
            let ca = 1 + rng1b.gen_range(curve.p - 1);
            let cb = 1 + rng1b.gen_range(curve.p - 1);
            let al = (curve.a as u128 + (ca as u128) * (curve.p as u128)) % ring2.m;
            let bl = (curve.b as u128 + (cb as u128) * (curve.p as u128)) % ring2.m;
            let b3l = ring2.add(ring2.add(bl, bl), bl);
            let gl = lift_point_hensel(&ring2, al, bl, gx, gy, 0).unwrap();
            let pg = rcb_scalar_mul(&ring2, al, b3l, gl, curve.p as u128);
            let tg = proj_to_formal_t(&ring2, pg).unwrap();
            let psi = (tg / (curve.p as u128)) as u64;
            if psi != 0 {
                break (al, bl, psi);
            }
        };
        let b3l = ring2.add(ring2.add(b_lift, b_lift), b_lift);
        let gl = lift_point_hensel(&ring2, a_lift, b_lift, gx, gy, 0).unwrap();

        // Check Delta^2 psi([n]G~) == 0 mod p across n = 0..mahler_test_points
        let mut psis = Vec::with_capacity(cfg.panel1b_mahler_pts);
        for n in 0..cfg.panel1b_mahler_pts as u128 {
            let pn = rcb_scalar_mul(&ring2, a_lift, b3l, gl, n);
            let ppn = rcb_scalar_mul(&ring2, a_lift, b3l, pn, curve.p as u128);
            let tval = proj_to_formal_t(&ring2, ppn).unwrap();
            psis.push((tval / (curve.p as u128)) as u64);
        }
        let mut d2_ok = 0usize;
        let d2_n = psis.len() - 2;
        for j in 0..d2_n {
            let d1_a = sub_mod_u64(psis[j + 1], psis[j], curve.p);
            let d1_b = sub_mod_u64(psis[j + 2], psis[j + 1], curve.p);
            let d2 = sub_mod_u64(d1_b, d1_a, curve.p);
            if d2 == 0 {
                d2_ok += 1;
            }
        }
        p1b_delta2_total += d2_n;
        p1b_delta2_zero += d2_ok;

        // Solve 4 targets per curve in O(1)
        let inv_psi_g = inv_mod_u64(psi_g, curve.p).unwrap();
        let mut solved = 0usize;
        for _ in 0..cfg.panel1b_targets {
            let k_true = 1 + rng1b.gen_range(curve.p - 1);
            let q = curve.scalar_mul(curve.gen, k_true);
            let FpPt::Aff(qx, qy) = q else { panic!() };
            let ql = lift_point_hensel(&ring2, a_lift, b_lift, qx, qy, 0).unwrap();
            let pq = rcb_scalar_mul(&ring2, a_lift, b3l, ql, curve.p as u128);
            let psi_q = (proj_to_formal_t(&ring2, pq).unwrap() / (curve.p as u128)) as u64;
            let k_rec = mul_mod_u64(psi_q, inv_psi_g, curve.p);
            if k_rec == k_true && curve.scalar_mul(curve.gen, k_rec) == q {
                solved += 1;
            }
        }
        p1b_solves_total += cfg.panel1b_targets;
        p1b_solves_ok += solved;

        p1b_rows_json.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"p\": {}, \"cm_d\": {}, \"delta2_zero\": {}, \"delta2_total\": {}, \"solved\": {}, \"targets\": {}}}",
            idx, bits, curve.p, cm_d, d2_ok, d2_n, solved, cfg.panel1b_targets
        ));
    }

    // ------------------------------------------------------------------------
    // PANEL 2: 24 Curves (8 j=0, 8 j=1728 h=2, 8 Generic h=1)
    // ------------------------------------------------------------------------
    let mut rng2_gen = SplitMix64::new(cfg.s_panel2_curves);
    let mut panel2_curves: Vec<(&'static str, u32, CurveFp)> = Vec::with_capacity(24);
    for &b in &cfg.panel2_j0_bits {
        panel2_curves.push(("j0_canonical", b, gen_j0_prime_curve(b, &mut rng2_gen)));
    }
    for &b in &cfg.panel2_j1728_bits {
        panel2_curves.push(("j1728_canonical_h2", b, gen_j1728_h2_curve(b, &mut rng2_gen)));
    }
    for &b in &cfg.panel2_generic_bits {
        panel2_curves.push(("generic_ordinary_h1", b, gen_generic_prime_curve(b, &mut rng2_gen)));
    }

    // --- Panel 2A: Exact Canonical Homomorphism Verification (k in {2, 3, 4}) ---
    let mut rng2a = SplitMix64::new(cfg.s_panel2a);
    let mut p2a_total_pairs = 0usize;
    let mut p2a_lift_indep_ok = 0usize;
    let mut p2a_hom_ok = 0usize;
    let mut p2a_ntor_ok = 0usize;
    let mut p2a_cm_total = 0usize;
    let mut p2a_cm_ok = 0usize;
    let mut p2a_rows_json = Vec::new();

    for (c_idx, &(family, bits, curve)) in panel2_curves.iter().enumerate() {
        let mut c_pairs = 0usize;
        let mut c_indep = 0usize;
        let mut c_hom = 0usize;
        let mut c_ntor = 0usize;
        let mut c_cm_tot = 0usize;
        let mut c_cm_ok = 0usize;

        for &k in &cfg.panel2_k_values {
            let ring = RingMod::new(curve.p, k);
            // Canonical CM lifts keep exact (a, b) = (0, b) or (a, 0); generic good lift adds fixed O(p) shift
            let (a_l, b_l) = if family == "generic_ordinary_h1" {
                (
                    (curve.a as u128 + (curve.p as u128)) % ring.m,
                    (curve.b as u128 + 2 * (curve.p as u128)) % ring.m,
                )
            } else {
                (curve.a as u128, curve.b as u128)
            };
            let b3_l = ring.add(ring.add(b_l, b_l), b_l);
            let omega3 = if family == "j0_canonical" {
                Some(hensel_lift_omega3(&ring))
            } else {
                None
            };
            let i4 = if family == "j1728_canonical_h2" {
                Some(hensel_lift_i4(&ring))
            } else {
                None
            };

            for pair_i in 0..cfg.panel2_hom_pairs {
                let s1 = 1 + rng2a.gen_range(curve.n_order - 1);
                let mut s2 = 1 + rng2a.gen_range(curve.n_order - 1);
                if (s1 + s2).is_multiple_of(curve.n_order) {
                    s2 = (s2 % (curve.n_order - 1)) + 1;
                }
                let p1 = curve.scalar_mul(curve.gen, s1);
                let p2 = curve.scalar_mul(curve.gen, s2);
                let p3 = curve.add(p1, p2);
                let (FpPt::Aff(x1, y1), FpPt::Aff(x2, y2), FpPt::Aff(x3, y3)) = (p1, p2, p3)
                else {
                    continue;
                };
                let r1 = rng2a.gen_range(curve.p);
                let r2 = (r1 + 1 + rng2a.gen_range(curve.p - 1)) % curve.p;
                let r3 = rng2a.gen_range(curve.p);
                let r4 = rng2a.gen_range(curve.p);

                let t1a = teichmuller_lift(&ring, a_l, b_l, curve.n_order, x1, y1, r1).unwrap();
                let t1b = teichmuller_lift(&ring, a_l, b_l, curve.n_order, x1, y1, r2).unwrap();
                let t2 = teichmuller_lift(&ring, a_l, b_l, curve.n_order, x2, y2, r3).unwrap();
                let t3 = teichmuller_lift(&ring, a_l, b_l, curve.n_order, x3, y3, r4).unwrap();

                let aff1a = proj_to_affine(&ring, t1a).unwrap();
                let aff1b = proj_to_affine(&ring, t1b).unwrap();
                let sum12 = proj_to_affine(&ring, rcb_add(&ring, a_l, b3_l, t1a, t2)).unwrap();
                let aff3 = proj_to_affine(&ring, t3).unwrap();
                let n_t1 = rcb_scalar_mul(&ring, a_l, b3_l, t1a, curve.n_order as u128);

                c_pairs += 1;
                if aff1a == aff1b {
                    c_indep += 1;
                }
                if sum12 == aff3 {
                    c_hom += 1;
                }
                if is_inf_proj(&ring, n_t1) {
                    c_ntor += 1;
                }

                // Verify exact canonical CM endomorphism equivariance on 25 pairs per (CM curve, k)
                if pair_i < 25 {
                    if let Some(w) = omega3 {
                        let w0 = (w % (curve.p as u128)) as u64;
                        let phi_x1 = mul_mod_u64(w0, x1, curve.p);
                        let t_phi =
                            teichmuller_lift(&ring, a_l, b_l, curve.n_order, phi_x1, y1, 0)
                                .unwrap();
                        let aff_t_phi = proj_to_affine(&ring, t_phi).unwrap();
                        let phi_t = (ring.mul(w, aff1a.0), aff1a.1);
                        c_cm_tot += 1;
                        if aff_t_phi == phi_t {
                            c_cm_ok += 1;
                        }
                    } else if let Some(ii) = i4 {
                        let i0 = (ii % (curve.p as u128)) as u64;
                        let phi_x1 = sub_mod_u64(0, x1, curve.p);
                        let phi_y1 = mul_mod_u64(i0, y1, curve.p);
                        let t_phi =
                            teichmuller_lift(&ring, a_l, b_l, curve.n_order, phi_x1, phi_y1, 0)
                                .unwrap();
                        let aff_t_phi = proj_to_affine(&ring, t_phi).unwrap();
                        let phi_t = (ring.neg(aff1a.0), ring.mul(ii, aff1a.1));
                        c_cm_tot += 1;
                        if aff_t_phi == phi_t {
                            c_cm_ok += 1;
                        }
                    }
                }
            }
        }

        p2a_total_pairs += c_pairs;
        p2a_lift_indep_ok += c_indep;
        p2a_hom_ok += c_hom;
        p2a_ntor_ok += c_ntor;
        p2a_cm_total += c_cm_tot;
        p2a_cm_ok += c_cm_ok;

        p2a_rows_json.push(format!(
            "{{\"idx\": {}, \"family\": \"{}\", \"bits\": {}, \"p\": {}, \"n_order\": {}, \"cofactor\": {}, \"pairs\": {}, \"lift_indep_ok\": {}, \"hom_ok\": {}, \"ntor_ok\": {}, \"cm_equiv_ok\": {}, \"cm_equiv_total\": {}}}",
            c_idx, family, bits, curve.p, curve.n_order, curve.cofactor, c_pairs, c_indep, c_hom, c_ntor, c_cm_ok, c_cm_tot
        ));
    }

    // --- Panel 2B: Mahler / Amice Non-Analyticity Audit (k = 3, m = 1..16) ---
    let mut rng2b = SplitMix64::new(cfg.s_panel2b);
    let mut rng2b_null = SplitMix64::new(cfg.s_panel2b_null);
    let max_m = cfg.panel2_mahler_max_order;
    let mut curve_vp_ge1 = vec![0usize; max_m + 1];
    let mut curve_vp_ge2 = vec![0usize; max_m + 1];
    let mut curve_vp_ge3 = vec![0usize; max_m + 1];
    let mut null_vp_ge1 = vec![0usize; max_m + 1];
    let mut null_vp_ge2 = vec![0usize; max_m + 1];
    let mut null_vp_ge3 = vec![0usize; max_m + 1];
    let mut total_trajs = 0usize;
    let mut inv_p_sum = 0.0f64;

    let mut p2b_heldout_total = 0usize;
    let mut p2b_heldout_p3_hits = 0usize;
    let mut p2b_heldout_p1_hits = 0usize;
    let mut p2b_null_p3_hits = 0usize;
    let mut p2b_null_p1_hits = 0usize;

    for &(family, _bits, curve) in &panel2_curves {
        let ring = RingMod::new(curve.p, cfg.panel2_mahler_k);
        let (a_l, b_l) = if family == "generic_ordinary_h1" {
            (
                (curve.a as u128 + (curve.p as u128)) % ring.m,
                (curve.b as u128 + 2 * (curve.p as u128)) % ring.m,
            )
        } else {
            (curve.a as u128, curve.b as u128)
        };
        let b3_l = ring.add(ring.add(b_l, b_l), b_l);
        let FpPt::Aff(gx, gy) = curve.gen else { panic!() };
        let tau_g = teichmuller_lift(&ring, a_l, b_l, curve.n_order, gx, gy, 0).unwrap();
        let wtab = WindowTable::build(&ring, a_l, b3_l, tau_g, 18);

        for t_idx in 0..cfg.panel2_mahler_trajs {
            let n0 = 1 + rng2b.gen_range(curve.n_order - (max_m as u64) - 2);
            let mut pts = Vec::with_capacity(max_m + 1);
            let mut cur = wtab.mul(&ring, a_l, b3_l, n0);
            pts.push(cur);
            for _ in 1..=max_m {
                cur = rcb_add(&ring, a_l, b3_l, cur, tau_g);
                pts.push(cur);
            }
            let zs: Vec<u128> = pts.iter().map(|pt| pt.z).collect();
            let inv_zs = batch_inv_ring(&ring, &zs);
            let xs: Vec<u128> = pts
                .iter()
                .zip(inv_zs.iter())
                .map(|(pt, &iz)| ring.mul(pt.x, iz))
                .collect();
            let coeffs = mahler_forward_diffs(&ring, &xs, max_m);

            let null_vals: Vec<u128> = (0..=max_m)
                .map(|_| rng2b_null.gen_range_u128(ring.m))
                .collect();
            let null_coeffs = mahler_forward_diffs(&ring, &null_vals, max_m);

            for m in 1..=max_m {
                let vc = ring.valuation_p(coeffs[m]);
                if vc >= 1 {
                    curve_vp_ge1[m] += 1;
                }
                if vc >= 2 {
                    curve_vp_ge2[m] += 1;
                }
                if vc >= 3 {
                    curve_vp_ge3[m] += 1;
                }
                let vn = ring.valuation_p(null_coeffs[m]);
                if vn >= 1 {
                    null_vp_ge1[m] += 1;
                }
                if vn >= 2 {
                    null_vp_ge2[m] += 1;
                }
                if vn >= 3 {
                    null_vp_ge3[m] += 1;
                }
            }
            total_trajs += 1;
            inv_p_sum += 1.0 / (curve.p as f64);

            // On trajectory 0 of each curve, run held-out order-3 Mahler interpolation on 64 scalars
            if t_idx == 0 {
                let mut h_pts = Vec::with_capacity(cfg.panel2_mahler_heldout);
                let mut h_ns = Vec::with_capacity(cfg.panel2_mahler_heldout);
                for _ in 0..cfg.panel2_mahler_heldout {
                    let shift = 4 + rng2b.gen_range(curve.n_order - n0 - 5);
                    h_ns.push(shift);
                    h_pts.push(wtab.mul(&ring, a_l, b3_l, n0 + shift));
                }
                let hzs: Vec<u128> = h_pts.iter().map(|pt| pt.z).collect();
                let h_invz = batch_inv_ring(&ring, &hzs);
                for (j, &shift) in h_ns.iter().enumerate() {
                    let x_exact = ring.mul(h_pts[j].x, h_invz[j]);
                    let x_pred = mahler_eval(&ring, &coeffs[..4], shift as u128);
                    if x_pred == x_exact {
                        p2b_heldout_p3_hits += 1;
                    }
                    if x_pred % (curve.p as u128) == x_exact % (curve.p as u128) {
                        p2b_heldout_p1_hits += 1;
                    }
                    let n_exact = rng2b_null.gen_range_u128(ring.m);
                    let n_pred = mahler_eval(&ring, &null_coeffs[..4], shift as u128);
                    if n_pred == n_exact {
                        p2b_null_p3_hits += 1;
                    }
                    if n_pred % (curve.p as u128) == n_exact % (curve.p as u128) {
                        p2b_null_p1_hits += 1;
                    }
                }
                p2b_heldout_total += cfg.panel2_mahler_heldout;
            }
        }
    }

    // --- Panel 2C: Canonical Digit x_1^can Pseudorandomness & m=2 Yield (k = 2) ---
    let mut rng2c_s = SplitMix64::new(cfg.s_panel2c_stats);
    let mut rng2c_y = SplitMix64::new(cfg.s_panel2c_yield);
    let mut p2c_total_points = 0usize;
    let mut z_pearson_list = Vec::with_capacity(panel2_curves.len());
    let mut z_mi_list = Vec::with_capacity(panel2_curves.len());
    let mut z_fwht_list = Vec::with_capacity(panel2_curves.len());
    let mut p2c_m2_total_targets = 0usize;
    let mut p2c_m2_x1_hits = 0usize;
    let mut p2c_m2_rand_hits = 0usize;
    let mut p2c_rows_json = Vec::new();

    for (c_idx, &(family, bits, curve)) in panel2_curves.iter().enumerate() {
        let ring2 = RingMod::new(curve.p, 2);
        let (a_l, b_l) = if family == "generic_ordinary_h1" {
            (
                (curve.a as u128 + (curve.p as u128)) % ring2.m,
                (curve.b as u128 + 2 * (curve.p as u128)) % ring2.m,
            )
        } else {
            (curve.a as u128, curve.b as u128)
        };
        let b3_l = ring2.add(ring2.add(b_l, b_l), b_l);
        let FpPt::Aff(gx, gy) = curve.gen else { panic!() };
        let tau_g = teichmuller_lift(&ring2, a_l, b_l, curve.n_order, gx, gy, 0).unwrap();

        let m_pts = cfg.panel2_x1_max_pts.min((curve.n_order - 1) as usize);
        let mut pts = Vec::with_capacity(m_pts);
        let mut cur = tau_g;
        pts.push(cur);
        for _ in 1..m_pts {
            cur = rcb_add(&ring2, a_l, b3_l, cur, tau_g);
            pts.push(cur);
        }
        let zs: Vec<u128> = pts.iter().map(|pt| pt.z).collect();
        let inv_zs = batch_inv_ring(&ring2, &zs);

        let mut ns_f64 = Vec::with_capacity(m_pts);
        let mut x1_f64 = Vec::with_capacity(m_pts);
        let mut bx = Vec::with_capacity(m_pts);
        let mut by = Vec::with_capacity(m_pts);
        let mut lsb_bits = Vec::with_capacity(cfg.panel2_fwht_window);
        let mut x1_u64 = Vec::with_capacity(m_pts);

        for j in 0..m_pts {
            let x_tau = ring2.mul(pts[j].x, inv_zs[j]);
            let x0 = x_tau % (curve.p as u128);
            let x1 = ((x_tau - x0) / (curve.p as u128)) as u64;
            x1_u64.push(x1);
            ns_f64.push((j + 1) as f64);
            x1_f64.push(x1 as f64);
            bx.push((j * cfg.panel2_mi_bins) / m_pts);
            by.push((((x1 as u128) * (cfg.panel2_mi_bins as u128)) / (curve.p as u128)) as usize);
            if j < cfg.panel2_fwht_window {
                lsb_bits.push((x1 & 1) as u8);
            }
        }
        p2c_total_points += m_pts;

        // 1. Pearson r vs 200-perm null (signed Z from r)
        let obs_r = pearson_r(&ns_f64, &x1_f64);
        let obs_mi = binned_mi_bits(&bx, &by, cfg.panel2_mi_bins);
        let obs_fwht = fwht_max_abs(&lsb_bits) as f64;

        let mut perm_r = Vec::with_capacity(cfg.panel2_perm_reps);
        let mut perm_mi = Vec::with_capacity(cfg.panel2_perm_reps);
        let mut perm_fwht = Vec::with_capacity(cfg.panel2_perm_reps);
        let mut shuf_y = x1_f64.clone();
        let mut shuf_by = by.clone();
        let mut shuf_bits = lsb_bits.clone();

        for _ in 0..cfg.panel2_perm_reps {
            rng2c_s.shuffle(&mut shuf_y);
            perm_r.push(pearson_r(&ns_f64, &shuf_y));
            rng2c_s.shuffle(&mut shuf_by);
            perm_mi.push(binned_mi_bits(&bx, &shuf_by, cfg.panel2_mi_bins));
            rng2c_s.shuffle(&mut shuf_bits);
            perm_fwht.push(fwht_max_abs(&shuf_bits) as f64);
        }

        let z_from_perm = |obs: f64, vals: &[f64]| -> f64 {
            let n = vals.len() as f64;
            let mean = vals.iter().sum::<f64>() / n;
            let var = vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0);
            let sd = var.sqrt().max(1e-12);
            (obs - mean) / sd
        };
        let zp = z_from_perm(obs_r, &perm_r);
        let zmi = z_from_perm(obs_mi, &perm_mi);
        let zfw = z_from_perm(obs_fwht, &perm_fwht);
        z_pearson_list.push(zp);
        z_mi_list.push(zmi);
        z_fwht_list.push(zfw);

        // 2. m=2 Factor-Base Yield Parity: B_x1 (smallest x1^can from pool) vs B_rand (same pool)
        // Choose B ~ 0.45 * sqrt(N) so hit rate is ~ 20..40% (non-saturated, high power)
        let b_size = ((0.45 * (curve.n_order as f64).sqrt()).round() as usize)
            .clamp(12, m_pts / 3);
        let pool_n = (3 * b_size).min(m_pts);
        let mut pool_idx: Vec<usize> = (0..m_pts).collect();
        rng2c_y.shuffle(&mut pool_idx);
        pool_idx.truncate(pool_n);

        // Build F_p points for pool
        let mut pool_pts: Vec<(u64, FpPt)> = Vec::with_capacity(pool_n);
        for &j in &pool_idx {
            let s = (j + 1) as u64;
            let pt = curve.scalar_mul(curve.gen, s);
            pool_pts.push((x1_u64[j], pt));
        }

        // B_x1: smallest x1^can
        let mut bx1_pool = pool_pts.clone();
        bx1_pool.sort_by_key(|e| e.0);
        let fb_x1: Vec<FpPt> = bx1_pool.iter().take(b_size).map(|e| e.1).collect();
        let fb_x1_set: HashMap<u64, ()> = fb_x1
            .iter()
            .filter_map(|&pt| match pt {
                FpPt::Aff(x, _) => Some((x, ())),
                FpPt::Inf => None,
            })
            .collect();

        // B_rand: uniform random B from exact same pool
        let mut brand_pool = pool_pts;
        rng2c_y.shuffle(&mut brand_pool);
        let fb_rand: Vec<FpPt> = brand_pool.iter().take(b_size).map(|e| e.1).collect();
        let fb_rand_set: HashMap<u64, ()> = fb_rand
            .iter()
            .filter_map(|&pt| match pt {
                FpPt::Aff(x, _) => Some((x, ())),
                FpPt::Inf => None,
            })
            .collect();

        let mut hits_x1 = 0usize;
        let mut hits_rand = 0usize;
        for _ in 0..cfg.panel2_m2_targets {
            let s_q = 1 + rng2c_y.gen_range(curve.n_order - 1);
            let q = curve.scalar_mul(curve.gen, s_q);
            // Check m=2 hit in fb_x1: exists P in fb_x1 with Q + P or Q - P in fb_x1
            let mut hit1 = false;
            for &p1 in &fb_x1 {
                if let FpPt::Aff(x_sum, _) = curve.add(q, p1) {
                    if fb_x1_set.contains_key(&x_sum) {
                        hit1 = true;
                        break;
                    }
                }
                if let FpPt::Aff(x_diff, _) = curve.add(q, curve.neg(p1)) {
                    if fb_x1_set.contains_key(&x_diff) {
                        hit1 = true;
                        break;
                    }
                }
            }
            if hit1 {
                hits_x1 += 1;
            }
            let mut hit2 = false;
            for &p1 in &fb_rand {
                if let FpPt::Aff(x_sum, _) = curve.add(q, p1) {
                    if fb_rand_set.contains_key(&x_sum) {
                        hit2 = true;
                        break;
                    }
                }
                if let FpPt::Aff(x_diff, _) = curve.add(q, curve.neg(p1)) {
                    if fb_rand_set.contains_key(&x_diff) {
                        hit2 = true;
                        break;
                    }
                }
            }
            if hit2 {
                hits_rand += 1;
            }
        }
        p2c_m2_total_targets += cfg.panel2_m2_targets;
        p2c_m2_x1_hits += hits_x1;
        p2c_m2_rand_hits += hits_rand;

        p2c_rows_json.push(format!(
            "{{\"idx\": {}, \"family\": \"{}\", \"bits\": {}, \"p\": {}, \"n_order\": {}, \"m_pts\": {}, \"pearson_r\": {:.6}, \"z_pearson\": {:.4}, \"mi_bits\": {:.6}, \"z_mi\": {:.4}, \"fwht_max\": {}, \"z_fwht\": {:.4}, \"b_size\": {}, \"hits_x1\": {}, \"hits_rand\": {}, \"targets\": {}}}",
            c_idx, family, bits, curve.p, curve.n_order, m_pts, obs_r, zp, obs_mi, zmi, obs_fwht as usize, zfw, b_size, hits_x1, hits_rand, cfg.panel2_m2_targets
        ));
    }

    let stouffer = |zs: &[f64]| -> f64 { zs.iter().sum::<f64>() / (zs.len() as f64).sqrt() };
    let pooled_z_pearson = stouffer(&z_pearson_list);
    let pooled_z_mi = stouffer(&z_mi_list);
    let pooled_z_fwht = stouffer(&z_fwht_list);
    let max_abs_pooled_z = pooled_z_pearson
        .abs()
        .max(pooled_z_mi.abs())
        .max(pooled_z_fwht.abs());

    let p_x1 = p2c_m2_x1_hits as f64 / p2c_m2_total_targets as f64;
    let p_rand = p2c_m2_rand_hits as f64 / p2c_m2_total_targets as f64;
    let yield_ratio = p_x1 / p_rand;
    let p_pool = (p2c_m2_x1_hits + p2c_m2_rand_hits) as f64 / (2.0 * p2c_m2_total_targets as f64);
    let se_pool = (2.0 * p_pool * (1.0 - p_pool) / p2c_m2_total_targets as f64).sqrt();
    let yield_z = (p_x1 - p_rand) / se_pool.max(1e-12);

    // ------------------------------------------------------------------------
    // PANEL 3: Hensel-Lifted S_3 Conservation Audit & Cold ECDLP (16 Curves 12..18b)
    // ------------------------------------------------------------------------
    let mut rng3_gen = SplitMix64::new(cfg.s_panel3_curves);
    let mut panel3_curves: Vec<(u32, CurveFp)> = Vec::with_capacity(cfg.panel3_curve_bits.len());
    for &b in &cfg.panel3_curve_bits {
        panel3_curves.push((b, gen_generic_prime_curve(b, &mut rng3_gen)));
    }

    // --- Panel 3A: Hensel S_3 Conservation Tautology (k in {2, 3, 4}) ---
    let mut rng3a = SplitMix64::new(cfg.s_panel3a);
    let mut p3a_total_genuine = 0usize;
    let mut p3a_genuine_mod_p_zero = 0usize;
    let mut p3a_genuine_mod_pk_zero = 0usize;
    let mut p3a_total_random = 0usize;
    let mut p3a_random_mod_p_zero = 0usize;
    let mut p3a_random_mod_pk_zero = 0usize;
    let mut p3a_discrepancies = 0usize;
    let mut p3a_extra_filtering = 0usize;
    let mut p3a_new_relations = 0usize;
    let mut p3a_arb_total = 0usize;
    let mut p3a_arb_broken = 0usize;
    let mut p3a_fresh_crosschecks = 0usize;
    let mut p3a_rows_json = Vec::new();

    for (c_idx, &(bits, curve)) in panel3_curves.iter().enumerate() {
        // Generate 1,500 genuine m=2 scalar triples (s1, s2, s1+s2) and 1,500 random non-relation triples
        let mut genuine_scalars = Vec::with_capacity(cfg.panel3_genuine);
        while genuine_scalars.len() < cfg.panel3_genuine {
            let s1 = 1 + rng3a.gen_range(curve.n_order - 1);
            let s2 = 1 + rng3a.gen_range(curve.n_order - 1);
            if s1 == s2 || (s1 + s2).is_multiple_of(curve.n_order) {
                continue;
            }
            let sq = (s1 + s2) % curve.n_order;
            genuine_scalars.push((s1, s2, sq));
        }

        let mut random_scalars = Vec::with_capacity(cfg.panel3_random);
        while random_scalars.len() < cfg.panel3_random {
            let s1 = 1 + rng3a.gen_range(curve.n_order - 1);
            let s2 = 1 + rng3a.gen_range(curve.n_order - 1);
            let sq = 1 + rng3a.gen_range(curve.n_order - 1);
            // Exclude genuine signed relations so these are strictly non-relations
            let sum_pos = (s1 + s2) % curve.n_order;
            let diff_pos = (s1 + curve.n_order - s2) % curve.n_order;
            if sq == sum_pos
                || sq == (curve.n_order - sum_pos) % curve.n_order
                || sq == diff_pos
                || sq == (curve.n_order - diff_pos) % curve.n_order
            {
                continue;
            }
            random_scalars.push((s1, s2, sq));
        }

        let ring1 = RingMod::new(curve.p, 1);
        let mut c_gen_ok = 0usize;
        let mut c_rand_zero = 0usize;
        let mut c_disc = 0usize;
        let mut c_arb_broken = 0usize;

        for &k in &cfg.panel3_k_values {
            let ring = RingMod::new(curve.p, k);
            let a_l = (curve.a as u128 + (curve.p as u128)) % ring.m;
            let b_l = (curve.b as u128 + 2 * (curve.p as u128)) % ring.m;
            let b3_l = ring.add(ring.add(b_l, b_l), b_l);
            let FpPt::Aff(gx, gy) = curve.gen else { panic!() };
            let tau_g = teichmuller_lift(&ring, a_l, b_l, curve.n_order, gx, gy, 0).unwrap();
            let tau_g_check = teichmuller_lift(&ring, a_l, b_l, curve.n_order, gx, gy, 7).unwrap();
            assert_eq!(
                proj_to_affine(&ring, tau_g).unwrap(),
                proj_to_affine(&ring, tau_g_check).unwrap()
            );
            assert!(is_inf_proj(
                &ring,
                rcb_scalar_mul(&ring, a_l, b3_l, tau_g, curve.n_order as u128)
            ));

            let wtab = WindowTable::build(&ring, a_l, b3_l, tau_g, 20);

            // Evaluate all genuine + random triple points using 4-bit window table + 1 batched inversion
            let n_all = genuine_scalars.len() + random_scalars.len();
            let mut pts = Vec::with_capacity(n_all * 3);
            for &(s1, s2, sq) in genuine_scalars.iter().chain(random_scalars.iter()) {
                pts.push(wtab.mul(&ring, a_l, b3_l, s1));
                pts.push(wtab.mul(&ring, a_l, b3_l, s2));
                pts.push(wtab.mul(&ring, a_l, b3_l, sq));
            }
            let zs: Vec<u128> = pts.iter().map(|pt| pt.z).collect();
            let inv_zs = batch_inv_ring(&ring, &zs);
            let xs: Vec<u128> = pts
                .iter()
                .zip(inv_zs.iter())
                .map(|(pt, &iz)| ring.mul(pt.x, iz))
                .collect();

            // Fresh independent Teichmuller lift crosscheck on first 10 genuine triples
            for idx_t in 0..10 {
                let (s1, _, _) = genuine_scalars[idx_t];
                let FpPt::Aff(px, py) = curve.scalar_mul(curve.gen, s1) else {
                    panic!()
                };
                let fresh = teichmuller_lift(&ring, a_l, b_l, curve.n_order, px, py, 3).unwrap();
                assert_eq!(proj_to_affine(&ring, fresh).unwrap().0, xs[idx_t * 3]);
                p3a_fresh_crosschecks += 1;
            }

            // Genuine relations
            for idx_t in 0..genuine_scalars.len() {
                let x1 = xs[idx_t * 3];
                let x2 = xs[idx_t * 3 + 1];
                let xq = xs[idx_t * 3 + 2];
                let s3_p = semaev_s3(
                    &ring1,
                    curve.a as u128,
                    curve.b as u128,
                    x1 % (curve.p as u128),
                    x2 % (curve.p as u128),
                    xq % (curve.p as u128),
                );
                let s3_pk = semaev_s3(&ring, a_l, b_l, x1, x2, xq);
                p3a_total_genuine += 1;
                if s3_p == 0 {
                    p3a_genuine_mod_p_zero += 1;
                }
                if s3_pk == 0 {
                    p3a_genuine_mod_pk_zero += 1;
                    c_gen_ok += 1;
                }
                if (s3_p == 0) != (s3_pk == 0) {
                    p3a_discrepancies += 1;
                    c_disc += 1;
                    if s3_p == 0 && s3_pk != 0 {
                        p3a_extra_filtering += 1;
                    }
                }
            }

            // Random non-relations
            for idx_t in 0..random_scalars.len() {
                let base = (genuine_scalars.len() + idx_t) * 3;
                let x1 = xs[base];
                let x2 = xs[base + 1];
                let xq = xs[base + 2];
                let s3_p = semaev_s3(
                    &ring1,
                    curve.a as u128,
                    curve.b as u128,
                    x1 % (curve.p as u128),
                    x2 % (curve.p as u128),
                    xq % (curve.p as u128),
                );
                let s3_pk = semaev_s3(&ring, a_l, b_l, x1, x2, xq);
                p3a_total_random += 1;
                if s3_p == 0 {
                    p3a_random_mod_p_zero += 1;
                }
                if s3_pk == 0 {
                    p3a_random_mod_pk_zero += 1;
                    c_rand_zero += 1;
                }
                if (s3_p == 0) != (s3_pk == 0) {
                    p3a_discrepancies += 1;
                    c_disc += 1;
                    if s3_p != 0 && s3_pk == 0 {
                        p3a_new_relations += 1;
                    }
                }
            }

            // Arbitrary un-projected O(p) lift contrast at k = 2
            if k == 2 {
                for &(s1, s2, sq) in genuine_scalars.iter().take(cfg.panel3_arb_contrast) {
                    let FpPt::Aff(x1, y1) = curve.scalar_mul(curve.gen, s1) else { panic!() };
                    let FpPt::Aff(x2, y2) = curve.scalar_mul(curve.gen, s2) else { panic!() };
                    let FpPt::Aff(xq, yq) = curve.scalar_mul(curve.gen, sq) else { panic!() };
                    let r1 = rng3a.gen_range(curve.p);
                    let r2 = rng3a.gen_range(curve.p);
                    let rq = rng3a.gen_range(curve.p);
                    let l1 = lift_point_hensel(&ring, a_l, b_l, x1, y1, r1).unwrap();
                    let l2 = lift_point_hensel(&ring, a_l, b_l, x2, y2, r2).unwrap();
                    let lq = lift_point_hensel(&ring, a_l, b_l, xq, yq, rq).unwrap();
                    let s3_arb = semaev_s3(&ring, a_l, b_l, l1.x, l2.x, lq.x);
                    p3a_arb_total += 1;
                    if s3_arb != 0 {
                        p3a_arb_broken += 1;
                        c_arb_broken += 1;
                    }
                }
            }
        }

        p3a_rows_json.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n_order\": {}, \"genuine_mod_pk_zero\": {}, \"genuine_total\": {}, \"random_mod_pk_zero\": {}, \"random_total\": {}, \"discrepancies\": {}, \"arb_lift_broken\": {}, \"arb_lift_total\": {}}}",
            c_idx,
            bits,
            curve.p,
            curve.n_order,
            c_gen_ok,
            cfg.panel3_genuine * cfg.panel3_k_values.len(),
            c_rand_zero,
            cfg.panel3_random * cfg.panel3_k_values.len(),
            c_disc,
            c_arb_broken,
            cfg.panel3_arb_contrast
        ));
    }

    // --- Panel 3B: Cold ECDLP Benchmark (64 Targets across 16 Curves, 3 Arms) ---
    let mut rng3b_t = SplitMix64::new(cfg.s_panel3b_targets);
    let mut rng3b_r = SplitMix64::new(cfg.s_panel3b_rho);
    let mut p3b_teich_ver = 0usize;
    let mut p3b_teich_s3_ok = 0usize;
    let mut p3b_fp_ver = 0usize;
    let mut p3b_rho_ver = 0usize;
    let mut p3b_total_targets = 0usize;

    let mut xs_log2_n = Vec::with_capacity(panel3_curves.len());
    let mut ys_teich_ops = Vec::with_capacity(panel3_curves.len());
    let mut ys_fp_ops = Vec::with_capacity(panel3_curves.len());
    let mut ys_rho_ops = Vec::with_capacity(panel3_curves.len());
    let mut ys_teich_wall = Vec::with_capacity(panel3_curves.len());
    let mut ys_fp_wall = Vec::with_capacity(panel3_curves.len());
    let mut ys_rho_wall = Vec::with_capacity(panel3_curves.len());

    let mut b18_teich_ops = Vec::new();
    let mut b18_fp_ops = Vec::new();
    let mut b18_rho_ops = Vec::new();
    let mut b18_teich_wall = Vec::new();
    let mut b18_fp_wall = Vec::new();
    let mut b18_rho_wall = Vec::new();
    let mut p3b_rows_json = Vec::new();

    for (c_idx, &(bits, curve)) in panel3_curves.iter().enumerate() {
        let mut t_ops_sum = 0.0;
        let mut f_ops_sum = 0.0;
        let mut r_ops_sum = 0.0;
        let mut t_wall_sum = 0.0;
        let mut f_wall_sum = 0.0;
        let mut r_wall_sum = 0.0;
        let mut t_ok = 0usize;
        let mut f_ok = 0usize;
        let mut r_ok = 0usize;

        for _ in 0..cfg.panel3_cold_targets {
            let k_true = 1 + rng3b_t.gen_range(curve.n_order - 1);
            let q = curve.scalar_mul(curve.gen, k_true);
            let s1 = rng3b_t.next_u64();
            let s2 = rng3b_t.next_u64();
            let s3 = rng3b_r.next_u64();

            let o_teich = solve_teich_zp2_m2_ic(&curve, q, k_true, s1);
            let o_fp = solve_fp_direct_m2_ic(&curve, q, k_true, s2);
            let o_rho = solve_pollard_rho_w16(&curve, q, k_true, s3, cfg.panel3_rho_w);

            if o_teich.verified {
                p3b_teich_ver += 1;
                t_ok += 1;
            }
            if o_teich.s3_checked_ok {
                p3b_teich_s3_ok += 1;
            }
            if o_fp.verified {
                p3b_fp_ver += 1;
                f_ok += 1;
            }
            if o_rho.verified {
                p3b_rho_ver += 1;
                r_ok += 1;
            }
            p3b_total_targets += 1;

            t_ops_sum += o_teich.ops30 as f64;
            f_ops_sum += o_fp.ops30 as f64;
            r_ops_sum += o_rho.ops30 as f64;
            t_wall_sum += o_teich.wall_ms;
            f_wall_sum += o_fp.wall_ms;
            r_wall_sum += o_rho.wall_ms;
        }
        let nt = cfg.panel3_cold_targets as f64;
        let t_ops = t_ops_sum / nt;
        let f_ops = f_ops_sum / nt;
        let r_ops = r_ops_sum / nt;
        let t_wall = t_wall_sum / nt;
        let f_wall = f_wall_sum / nt;
        let r_wall = r_wall_sum / nt;

        xs_log2_n.push((curve.n_order as f64).log2());
        ys_teich_ops.push(t_ops.log2());
        ys_fp_ops.push(f_ops.log2());
        ys_rho_ops.push(r_ops.log2());
        ys_teich_wall.push(t_wall.max(1e-6).log2());
        ys_fp_wall.push(f_wall.max(1e-6).log2());
        ys_rho_wall.push(r_wall.max(1e-6).log2());

        if bits == 18 {
            b18_teich_ops.push(t_ops);
            b18_fp_ops.push(f_ops);
            b18_rho_ops.push(r_ops);
            b18_teich_wall.push(t_wall);
            b18_fp_wall.push(f_wall);
            b18_rho_wall.push(r_wall);
        }

        p3b_rows_json.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n_order\": {}, \"teich_ops30\": {:.2}, \"fp_ops30\": {:.2}, \"rho_ops30\": {:.2}, \"teich_wall_ms\": {:.4}, \"fp_wall_ms\": {:.4}, \"rho_wall_ms\": {:.4}, \"teich_over_fp_ops30\": {:.3}, \"teich_over_rho_ops30\": {:.3}, \"teich_ok\": {}, \"fp_ok\": {}, \"rho_ok\": {}}}",
            c_idx, bits, curve.p, curve.n_order, t_ops, f_ops, r_ops, t_wall, f_wall, r_wall, t_ops / f_ops, t_ops / r_ops, t_ok, f_ok, r_ok
        ));
    }

    let ols_teich_ops = ols_loglog(&xs_log2_n, &ys_teich_ops);
    let ols_fp_ops = ols_loglog(&xs_log2_n, &ys_fp_ops);
    let ols_rho_ops = ols_loglog(&xs_log2_n, &ys_rho_ops);
    let ols_teich_wall = ols_loglog(&xs_log2_n, &ys_teich_wall);
    let ols_fp_wall = ols_loglog(&xs_log2_n, &ys_fp_wall);
    let ols_rho_wall = ols_loglog(&xs_log2_n, &ys_rho_wall);

    let mean_f = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let b18_t_ops = mean_f(&b18_teich_ops);
    let b18_f_ops = mean_f(&b18_fp_ops);
    let b18_r_ops = mean_f(&b18_rho_ops);
    let b18_t_wall = mean_f(&b18_teich_wall);
    let b18_f_wall = mean_f(&b18_fp_wall);
    let b18_r_wall = mean_f(&b18_rho_wall);

    let wall_s = t_total.elapsed().as_secs_f64();

    // Panel 2B summary aggregates
    let total_coeffs = total_trajs * max_m;
    let tot_c_ge1: usize = curve_vp_ge1[1..=max_m].iter().sum();
    let tot_n_ge1: usize = null_vp_ge1[1..=max_m].iter().sum();
    let tot_c_ge3_m3: usize = curve_vp_ge3[3..=max_m].iter().sum();
    let tot_n_ge3_m3: usize = null_vp_ge3[3..=max_m].iter().sum();
    let total_m3_coeffs = total_trajs * (max_m - 2);
    let expected_inv_p = inv_p_sum / total_trajs as f64;

    let mut p2b_by_order_json = Vec::new();
    for m in 1..=max_m {
        p2b_by_order_json.push(format!(
            "{{\"m\": {}, \"curve_vp_ge1\": {}, \"curve_vp_ge2\": {}, \"curve_vp_ge3\": {}, \"null_vp_ge1\": {}, \"null_vp_ge2\": {}, \"null_vp_ge3\": {}, \"trajectories\": {}}}",
            m, curve_vp_ge1[m], curve_vp_ge2[m], curve_vp_ge3[m], null_vp_ge1[m], null_vp_ge2[m], null_vp_ge3[m], total_trajs
        ));
    }

    let json = format!(
        r#"{{
  "study_id": "PRIME-TEICHMULLER-MAHLER-HENSEL-S3-20261225",
  "wall_s": {wall_s:.4},
  "panel1a_summary": {{
    "total_primes": {p1a_n},
    "amice_exact_primes": {p1a_amice_exact},
    "vp_a1_exact_count": {p1a_vp_a1_exact},
    "vp_a2_ge2_count": {p1a_vp_a2_ge2},
    "vp_a3_ge3_count": {p1a_vp_a3_ge3},
    "am_zero_ge4_count": {p1a_am_zero_ge4},
    "am_total_ge4_count": {p1a_am_total_ge4},
    "total_heldout": {p1a_total_heldout},
    "heldout_mahler_exact": {p1a_mahler_exact},
    "heldout_scalar_exact": {p1a_scalar_exact}
  }},
  "panel1a_rows": [
    {p1a_rows}
  ],
  "panel1b_summary": {{
    "total_curves": {p1b_n},
    "delta2_zero_exact": {p1b_delta2_zero},
    "delta2_zero_total": {p1b_delta2_total},
    "verified_solves": {p1b_solves_ok},
    "total_solves": {p1b_solves_total}
  }},
  "panel1b_rows": [
    {p1b_rows}
  ],
  "panel2a_summary": {{
    "total_curves": {p2_n},
    "total_pairs": {p2a_total_pairs},
    "lift_indep_ok": {p2a_lift_indep_ok},
    "hom_ok": {p2a_hom_ok},
    "n_torsion_ok": {p2a_ntor_ok},
    "cm_equiv_ok": {p2a_cm_ok},
    "cm_equiv_total": {p2a_cm_total}
  }},
  "panel2a_rows": [
    {p2a_rows}
  ],
  "panel2b_summary": {{
    "total_trajectories": {total_trajs},
    "total_coeffs": {total_coeffs},
    "curve_vp_ge1_count": {tot_c_ge1},
    "null_vp_ge1_count": {tot_n_ge1},
    "curve_vp_ge1_rate": {c_ge1_rate:.8},
    "null_vp_ge1_rate": {n_ge1_rate:.8},
    "expected_inv_p_mean": {expected_inv_p:.8},
    "curve_vp_ge3_m3_count": {tot_c_ge3_m3},
    "null_vp_ge3_m3_count": {tot_n_ge3_m3},
    "total_m3_coeffs": {total_m3_coeffs},
    "curve_amice_m3_rate": {c_m3_rate:.8},
    "null_amice_m3_rate": {n_m3_rate:.8},
    "total_heldout": {p2b_heldout_total},
    "heldout_mod_p3_hits": {p2b_heldout_p3_hits},
    "heldout_mod_p_hits": {p2b_heldout_p1_hits},
    "null_heldout_mod_p3_hits": {p2b_null_p3_hits},
    "null_heldout_mod_p_hits": {p2b_null_p1_hits}
  }},
  "panel2b_by_order": [
    {p2b_by_order}
  ],
  "panel2c_summary": {{
    "total_curves": {p2_n},
    "total_points": {p2c_total_points},
    "pooled_z_pearson": {pooled_z_pearson:.4},
    "pooled_z_mi": {pooled_z_mi:.4},
    "pooled_z_fwht": {pooled_z_fwht:.4},
    "max_abs_pooled_z": {max_abs_pooled_z:.4},
    "total_m2_targets": {p2c_m2_total_targets},
    "b_x1_hits": {p2c_m2_x1_hits},
    "b_rand_hits": {p2c_m2_rand_hits},
    "b_x1_rate": {p_x1:.6},
    "b_rand_rate": {p_rand:.6},
    "yield_ratio_x1_over_rand": {yield_ratio:.6},
    "yield_two_prop_z": {yield_z:.4}
  }},
  "panel2c_rows": [
    {p2c_rows}
  ],
  "panel3a_summary": {{
    "total_curves": {p3_n},
    "total_genuine_checks": {p3a_total_genuine},
    "genuine_mod_p_zero": {p3a_genuine_mod_p_zero},
    "genuine_mod_pk_zero": {p3a_genuine_mod_pk_zero},
    "total_random_checks": {p3a_total_random},
    "random_mod_p_zero": {p3a_random_mod_p_zero},
    "random_mod_pk_zero": {p3a_random_mod_pk_zero},
    "tautology_discrepancies": {p3a_discrepancies},
    "extra_fp_filtering": {p3a_extra_filtering},
    "new_relations": {p3a_new_relations},
    "fresh_lift_crosschecks": {p3a_fresh_crosschecks},
    "arb_lift_total": {p3a_arb_total},
    "arb_lift_broken_mod_p2": {p3a_arb_broken},
    "arb_lift_break_rate": {arb_break_rate:.6}
  }},
  "panel3a_rows": [
    {p3a_rows}
  ],
  "panel3b_summary": {{
    "total_curves": {p3_n},
    "total_targets": {p3b_total_targets},
    "teich_verified": {p3b_teich_ver},
    "teich_s3_ok": {p3b_teich_s3_ok},
    "fp_verified": {p3b_fp_ver},
    "rho_verified": {p3b_rho_ver},
    "ols_ops30": {{
      "teich_zp2_m2_ic": {ols_t_ops},
      "fp_direct_m2_ic": {ols_f_ops},
      "pollard_rho_w16": {ols_r_ops}
    }},
    "ols_wall_ms": {{
      "teich_zp2_m2_ic": {ols_t_wall},
      "fp_direct_m2_ic": {ols_f_wall},
      "pollard_rho_w16": {ols_r_wall}
    }},
    "bits_18_mean_teich_ops30": {b18_t_ops:.2},
    "bits_18_mean_fp_ops30": {b18_f_ops:.2},
    "bits_18_mean_rho_ops30": {b18_r_ops:.2},
    "bits_18_teich_over_fp_ops30": {b18_t_over_f_ops:.3},
    "bits_18_teich_over_rho_ops30": {b18_t_over_r_ops:.3},
    "bits_18_mean_teich_wall_ms": {b18_t_wall:.4},
    "bits_18_mean_fp_wall_ms": {b18_f_wall:.4},
    "bits_18_mean_rho_wall_ms": {b18_r_wall:.4},
    "bits_18_teich_over_fp_wall": {b18_t_over_f_wall:.3},
    "bits_18_teich_over_rho_wall": {b18_t_over_r_wall:.3}
  }},
  "panel3b_rows": [
    {p3b_rows}
  ]
}}
"#,
        p1a_n = cfg.panel1a_prime_bits.len(),
        p1a_rows = p1a_rows_json.join(",\n    "),
        p1b_n = cfg.panel1b_bits.len(),
        p1b_rows = p1b_rows_json.join(",\n    "),
        p2_n = panel2_curves.len(),
        p2a_rows = p2a_rows_json.join(",\n    "),
        c_ge1_rate = tot_c_ge1 as f64 / total_coeffs as f64,
        n_ge1_rate = tot_n_ge1 as f64 / total_coeffs as f64,
        c_m3_rate = tot_c_ge3_m3 as f64 / total_m3_coeffs as f64,
        n_m3_rate = tot_n_ge3_m3 as f64 / total_m3_coeffs as f64,
        p2b_by_order = p2b_by_order_json.join(",\n    "),
        p2c_rows = p2c_rows_json.join(",\n    "),
        p3_n = panel3_curves.len(),
        arb_break_rate = p3a_arb_broken as f64 / p3a_arb_total as f64,
        p3a_rows = p3a_rows_json.join(",\n    "),
        ols_t_ops = fmt_ols(&ols_teich_ops),
        ols_f_ops = fmt_ols(&ols_fp_ops),
        ols_r_ops = fmt_ols(&ols_rho_ops),
        ols_t_wall = fmt_ols(&ols_teich_wall),
        ols_f_wall = fmt_ols(&ols_fp_wall),
        ols_r_wall = fmt_ols(&ols_rho_wall),
        b18_t_over_f_ops = b18_t_ops / b18_f_ops,
        b18_t_over_r_ops = b18_t_ops / b18_r_ops,
        b18_t_over_f_wall = b18_t_wall / b18_f_wall.max(1e-9),
        b18_t_over_r_wall = b18_t_wall / b18_r_wall.max(1e-9),
        p3b_rows = p3b_rows_json.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");
    eprintln!(
        "Wave 63C complete in {wall_s:.3} s -> {out_path} | P1A {p1a_amice_exact}/{p1a_n} & {p1a_mahler_exact}/{p1a_total_heldout} | P1B {p1b_solves_ok}/{p1b_solves_total} | P2A {p2a_hom_ok}/{p2a_total_pairs} | P2C max|Z|={max_abs_pooled_z:.3} yield={yield_ratio:.4} | P3A disc={p3a_discrepancies} | P3B {p3b_teich_ver}/{p3b_total_targets}",
        p1a_n = cfg.panel1a_prime_bits.len(),
    );
}
