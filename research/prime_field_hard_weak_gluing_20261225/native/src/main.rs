#![forbid(unsafe_code)]

use hard_weak_gluing::curve::{
    EllipticCurve, Point, PointFp2, find_anomalous_curve, find_ss_prime,
};
use hard_weak_gluing::field::{Fp, Fp2, SplitMix64, is_prime, largest_prime_factor};
use hard_weak_gluing::gluing::{GluedGenus2, GluedGenus2P2};
use hard_weak_gluing::pairing::{
    bsgs_fp2, distortion_map_ss, tate_pairing_elliptic, tate_pairing_genus2_phi,
    tate_pairing_genus2_pullback1, tate_pairing_genus2_pullback2,
};
use hard_weak_gluing::solvers::{
    audit_coset_conservation, glued_coset_e2e_solver, pollard_rho_w16,
};
use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

struct Config {
    bit_sizes: Vec<u32>,
    pairs_per_family_per_bit: usize,
    panel1_hom_samples: usize,
    panel2_padic_samples: usize,
    panel2_lift_samples: usize,
    panel2_linear_combos: usize,
    panel3_pairing_samples: usize,
    panel4_e2e_targets: usize,
    seed_curve_ss: u64,
    seed_curve_anom: u64,
    seed_panel1: u64,
    seed_panel2: u64,
    seed_panel3: u64,
    seed_panel4_cons: u64,
    seed_panel4_e2e: u64,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + pat.len()..];
    let colon = after.find(':').unwrap();
    let num_str = after[colon + 1..]
        .trim_start()
        .chars()
        .take_while(|c| c.is_ascii_digit())
        .collect::<String>();
    num_str.parse::<u64>().unwrap()
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + pat.len()..];
    let lbr = after.find('[').unwrap();
    let rbr = after.find(']').unwrap();
    after[lbr + 1..rbr]
        .split(',')
        .map(|s| s.trim().parse::<u32>().unwrap())
        .collect()
}

fn load_config(path: &PathBuf) -> Config {
    let s = fs::read_to_string(path).expect("failed to read SEEDS.json");
    Config {
        bit_sizes: extract_u32_array(&s, "bit_sizes"),
        pairs_per_family_per_bit: extract_u64(&s, "pairs_per_family_per_bit") as usize,
        panel1_hom_samples: extract_u64(&s, "panel1_homomorphism_samples_per_pair") as usize,
        panel2_padic_samples: extract_u64(&s, "panel2_padic_samples_per_pair") as usize,
        panel2_lift_samples: extract_u64(&s, "panel2_lift_ambiguity_samples") as usize,
        panel2_linear_combos: extract_u64(&s, "panel2_linear_combo_count") as usize,
        panel3_pairing_samples: extract_u64(&s, "panel3_pairing_samples_per_pair") as usize,
        panel4_e2e_targets: extract_u64(&s, "panel4_e2e_targets_per_pair") as usize,
        seed_curve_ss: extract_u64(&s, "curve_gen_ss"),
        seed_curve_anom: extract_u64(&s, "curve_gen_anom"),
        seed_panel1: extract_u64(&s, "panel1_hom"),
        seed_panel2: extract_u64(&s, "panel2_padic"),
        seed_panel3: extract_u64(&s, "panel3_pairing"),
        seed_panel4_cons: extract_u64(&s, "panel4_conservation"),
        seed_panel4_e2e: extract_u64(&s, "panel4_e2e"),
    }
}

struct GluedInstance {
    family: &'static str,
    bits: u32,
    pair_idx: usize,
    glued: GluedGenus2,
    n_hard: u64,
    cofactor_hard: u64,
    ord_aux: u64,
    ell_aux: u64,
    g_hard: Point,
    g_aux: Point,
}

fn build_ss_instance(bits: u32, pair_idx: usize, rng: &mut SplitMix64) -> GluedInstance {
    let p = find_ss_prime(bits, pair_idx);
    let fp = Fp::new(p);
    let e_aux = EllipticCurve::short_weierstrass(p, fp.neg(1), 0); // y^2 = x^3 - x
    let r_aux = [0, 1, fp.neg(1)];
    let ord_aux = p + 1;
    let ell_aux = largest_prime_factor(ord_aux / 4);
    loop {
        let a = 1 + rng.gen_range(p - 2);
        let b = 1 + rng.gen_range(p - 2);
        if a == b {
            continue;
        }
        let e_hard = EllipticCurve::from_roots(p, [0, a, b]);
        if !e_hard.is_smooth() {
            continue;
        }
        let ord = e_hard.order();
        if !ord.is_multiple_of(4) {
            continue;
        }
        let n_hard = ord / 4;
        let p2_m1 = u128::from(p) * u128::from(p) - 1;
        if !is_prime(n_hard) || n_hard == p || p2_m1.is_multiple_of(u128::from(n_hard)) {
            continue;
        }
        if let Some(glued) = GluedGenus2::glue_split_2torsion(e_hard, [0, a, b], e_aux, r_aux) {
            let g_hard = e_hard.generator_of_order(ord, n_hard, rng);
            let g_aux = e_aux.generator_of_order(ord_aux, ell_aux, rng);
            return GluedInstance {
                family: "ss_k2",
                bits,
                pair_idx,
                glued,
                n_hard,
                cofactor_hard: 4,
                ord_aux,
                ell_aux,
                g_hard,
                g_aux,
            };
        }
    }
}

fn build_anom_instance(bits: u32, pair_idx: usize, rng: &mut SplitMix64) -> GluedInstance {
    let (p, e_aux) = find_anomalous_curve(bits, pair_idx);
    let p2_m1 = u128::from(p) * u128::from(p) - 1;
    loop {
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        let e_hard = EllipticCurve::short_weierstrass(p, a, b);
        if !e_hard.is_smooth() {
            continue;
        }
        let ord = e_hard.order();
        if !is_prime(ord) || ord == p || p2_m1.is_multiple_of(u128::from(ord)) {
            continue;
        }
        if let Some(glued) = GluedGenus2::glue_irreducible_2torsion(e_hard, e_aux, rng) {
            let g_hard = e_hard.generator_of_order(ord, ord, rng);
            let g_aux = e_aux.generator_of_order(p, p, rng);
            return GluedInstance {
                family: "anomalous",
                bits,
                pair_idx,
                glued,
                n_hard: ord,
                cofactor_hard: 1,
                ord_aux: p,
                ell_aux: p,
                g_hard,
                g_aux,
            };
        }
    }
}

/// Ordinary least squares slope & intercept for y = a + b*x.
fn ols_slope_intercept(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    (slope, intercept)
}

/// Compute empirical conditional mutual information I(X; Y | Z) in bits for discrete samples.
/// Here we test whether residual `val - c1 * l1(k_aux)` carries any information about `k_hard`,
/// i.e. I(residual; k_hard) in bits (which is identically 0.0 when residual is constant 0!).
fn mutual_info_bits(xs: &[u64], ys: &[u64]) -> f64 {
    let n = xs.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut px: HashMap<u64, u64> = HashMap::new();
    let mut py: HashMap<u64, u64> = HashMap::new();
    let mut pxy: HashMap<(u64, u64), u64> = HashMap::new();
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        *px.entry(x).or_insert(0) += 1;
        *py.entry(y).or_insert(0) += 1;
        *pxy.entry((x, y)).or_insert(0) += 1;
    }
    let mut mi = 0.0f64;
    for (&(x, y), &cxy) in &pxy {
        let p_xy = cxy as f64 / n;
        let p_x = px[&x] as f64 / n;
        let p_y = py[&y] as f64 / n;
        mi += p_xy * (p_xy / (p_x * p_y)).log2();
    }
    mi.max(0.0)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut out_dir = PathBuf::from("results");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--out-dir" => {
                out_dir = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    fs::create_dir_all(&out_dir).expect("create out_dir");
    let cfg = load_config(&seeds_path);
    let t_total = Instant::now();

    // --- Construct all 28 instances (14 SS k=2 + 14 Prime-Order Anomalous across 12..18b) ---
    let mut rng_ss = SplitMix64::new(cfg.seed_curve_ss);
    let mut rng_anom = SplitMix64::new(cfg.seed_curve_anom);
    let mut ss_instances = Vec::new();
    let mut anom_instances = Vec::new();
    for &bits in &cfg.bit_sizes {
        for idx in 0..cfg.pairs_per_family_per_bit {
            ss_instances.push(build_ss_instance(bits, idx, &mut rng_ss));
            anom_instances.push(build_anom_instance(bits, idx, &mut rng_anom));
        }
    }

    // =========================================================================
    // PANEL 1: Explicit Hard x Weak (2,2) Gluing & Homomorphism Verification
    // =========================================================================
    let mut rng_p1 = SplitMix64::new(cfg.seed_panel1);
    let mut p1_csv = String::from(
        "family,bits,pair_idx,p,n_hard,cofactor_hard,ord_aux,ell_aux,mu_nonsquare,smooth,hom_trials,hom_pass,dual_pass\n",
    );
    let mut p1_total_trials = 0u64;
    let mut p1_hom_pass = 0u64;
    let mut p1_dual_pass = 0u64;
    let mut p1_smooth_pass = 0u64;

    for inst in ss_instances.iter().chain(anom_instances.iter()) {
        let mut h_ok = 0u64;
        let mut d_ok = 0u64;
        let smooth = inst.glued.e1.is_smooth() && inst.glued.e2.is_smooth();
        if smooth {
            p1_smooth_pass += 1;
        }
        for _ in 0..cfg.panel1_hom_samples {
            let p1 = inst.glued.e1.random_point(&mut rng_p1);
            let p2 = inst.glued.e1.random_point(&mut rng_p1);
            let r1 = inst.glued.e2.random_point(&mut rng_p1);
            let r2 = inst.glued.e2.random_point(&mut rng_p1);
            let d1 = inst.glued.phi(p1, r1);
            let d2 = inst.glued.phi(p2, r2);
            let d_sum = inst.glued.add(d1, d2);
            let d_direct = inst
                .glued
                .phi(inst.glued.e1.add(p1, p2), inst.glued.e2.add(r1, r2));
            if inst.glued.is_valid_divisor(d1)
                && inst.glued.is_valid_divisor(d_sum)
                && d_sum == d_direct
            {
                h_ok += 1;
            }
            let (proj1, proj2) = inst.glued.phi_hat(d1);
            if proj1 == inst.glued.e1.double(p1) && proj2 == inst.glued.e2.double(r1) {
                d_ok += 1;
            }
        }
        p1_total_trials += cfg.panel1_hom_samples as u64;
        p1_hom_pass += h_ok;
        p1_dual_pass += d_ok;
        p1_csv.push_str(&format!(
            "{},{},{},{},{},{},{},{},true,{},{},{},{}\n",
            inst.family,
            inst.bits,
            inst.pair_idx,
            inst.glued.fp.p,
            inst.n_hard,
            inst.cofactor_hard,
            inst.ord_aux,
            inst.ell_aux,
            smooth,
            cfg.panel1_hom_samples,
            h_ok,
            d_ok
        ));
    }

    // Also audit the rational-2-torsion obstruction between cofactor-4 E_hard and anomalous E_aux over F_p:
    let mut anom_2torsion_obstruction_checked = 0u64;
    let mut anom_2torsion_obstruction_confirmed = 0u64;
    for inst in &anom_instances {
        let p = inst.glued.fp.p;
        // Count F_p-rational 2-torsion roots of E_aux (must be 0 since #E_aux = p is odd)
        let aux_roots = inst.glued.e2.rational_two_torsion_roots().len();
        // Construct a cofactor-4 E_hard over the same p with 3 F_p-rational 2-torsion roots
        let e_cof4 = EllipticCurve::from_roots(p, [0, 1, 2]);
        let hard_roots = e_cof4.rational_two_torsion_roots().len();
        anom_2torsion_obstruction_checked += 1;
        if aux_roots == 0 && hard_roots == 3 {
            // Frobenius acts trivially on E_cof4[2] (3 fixed points) vs 3-cycle on E_aux[2] (0 fixed points):
            // no Gal(F_pbar/F_p)-equivariant bijection exists over F_p!
            anom_2torsion_obstruction_confirmed += 1;
        }
    }
    fs::write(out_dir.join("panel1_gluing.csv"), &p1_csv).unwrap();

    // =========================================================================
    // PANEL 2: Attack Channel 1 — Genus-2 p-Adic Formal-Group Lift & Mixing Audit
    // =========================================================================
    let mut rng_p2 = SplitMix64::new(cfg.seed_panel2);
    let mut p2_csv = String::from(
        "bits,pair_idx,p,n_hard,samples,aux_1query_recoveries,hard_ell2_zero_count,max_combo_mi_bits,lift_ambiguity_distinct_mean,lift_ambiguity_trials\n",
    );
    let mut p2_total_samples = 0u64;
    let mut p2_aux_recoveries = 0u64;
    let mut p2_ell2_zero = 0u64;
    let mut p2_max_mi_bits = 0.0f64;
    let mut p2_lift_distinct_sum = 0.0f64;
    let mut p2_lift_curves = 0u64;

    for inst in &anom_instances {
        let p = inst.glued.fp.p;
        let fp = Fp::new(p);
        let n_hard = inst.n_hard;
        let m = p * n_hard;

        // Pick a non-canonical lift (so base_l1 != 0 mod p).
        let mut lifted = GluedGenus2P2::lift(inst.glued.clone(), 1, 2);
        let mut shift_c0 = 1u64;
        let base_l1 = loop {
            let g1_p2 = lifted.e1_p2.lift_point(inst.g_hard, 0).unwrap();
            let g2_p2 = lifted.e2_p2.lift_point(inst.g_aux, 0).unwrap();
            if let Some(d_base) = lifted.phi_p2(g1_p2, g2_p2)
                && let Some((bl1, bl2)) = lifted.formal_group_log_of_multiple(d_base, m)
                && bl1 != 0
            {
                assert_eq!(bl2, 0);
                break bl1;
            }
            shift_c0 += 1;
            lifted = GluedGenus2P2::lift(inst.glued.clone(), shift_c0, 2);
        };

        let mut aux_ok = 0u64;
        let mut ell2_zero_cnt = 0u64;
        let mut ks_hard = Vec::with_capacity(cfg.panel2_padic_samples);
        let mut ell1_vals = Vec::with_capacity(cfg.panel2_padic_samples);
        let mut ell2_vals = Vec::with_capacity(cfg.panel2_padic_samples);
        let mut expected_ell1 = Vec::with_capacity(cfg.panel2_padic_samples);

        for _ in 0..cfg.panel2_padic_samples {
            let k_hard = 1 + rng_p2.gen_range(n_hard - 1);
            let k_aux = 1 + rng_p2.gen_range(p - 1);
            let q1 = inst.glued.e1.mul(inst.g_hard, k_hard);
            let q2 = inst.glued.e2.mul(inst.g_aux, k_aux);

            // Lift with random p-multiple perturbations (and retry only if a rare 1/p intermediate collision hits).
            let (l1, l2) = loop {
                let s1 = rng_p2.gen_range(p);
                let s2 = rng_p2.gen_range(p);
                if let (Some(q1_p2), Some(q2_p2)) = (
                    lifted.e1_p2.lift_point(q1, s1),
                    lifted.e2_p2.lift_point(q2, s2),
                ) && let Some(d_q) = lifted.phi_p2(q1_p2, q2_p2)
                    && let Some(res) = lifted.formal_group_log_of_multiple(d_q, m)
                {
                    break res;
                }
            };

            let rec_aux = fp.div(l1, base_l1).unwrap();
            if rec_aux == k_aux {
                aux_ok += 1;
            }
            if l2 == 0 {
                ell2_zero_cnt += 1;
            }
            ks_hard.push(k_hard);
            ell1_vals.push(l1);
            ell2_vals.push(l2);
            expected_ell1.push(fp.mul(k_aux, base_l1));
        }

        // Sweep 32 linear combinations c1*ell_1 + c2*ell_2; subtract the known E_aux contribution c1*(k_aux*base_l1)
        // and measure residual MI with k_hard!
        let mut max_mi = 0.0f64;
        for _ in 0..cfg.panel2_linear_combos {
            let c1 = rng_p2.gen_range(p);
            let c2 = 1 + rng_p2.gen_range(p - 1);
            let residuals: Vec<u64> = ell1_vals
                .iter()
                .zip(ell2_vals.iter())
                .zip(expected_ell1.iter())
                .map(|((&l1, &l2), &exp1)| {
                    let comb = fp.add(fp.mul(c1, l1), fp.mul(c2, l2));
                    let known = fp.mul(c1, exp1);
                    fp.sub(comb, known)
                })
                .collect();
            let mi = mutual_info_bits(&residuals, &ks_hard);
            if mi > max_mi {
                max_mi = mi;
            }
        }

        // Test lift-ambiguity uniformity on direct [N_hard]*P_tilde on E_hard mod p^2 across 32 distinct lifts!
        let p_test = inst
            .glued
            .e1
            .mul(inst.g_hard, 1 + rng_p2.gen_range(n_hard - 1));
        let mut seen_residues = HashSet::new();
        for lift_k in 0..cfg.panel2_lift_samples as u64 {
            let shift = (lift_k * 7 + 1) % p;
            if let Some(pt_p2) = lifted.e1_p2.lift_point(p_test, shift)
                && let Some(log_val) = lifted.e1_p2.formal_group_log_of_multiple(pt_p2, n_hard)
            {
                seen_residues.insert(log_val);
            }
        }
        let distinct_frac = seen_residues.len() as f64 / cfg.panel2_lift_samples as f64;
        p2_lift_distinct_sum += distinct_frac;
        p2_lift_curves += 1;

        p2_total_samples += cfg.panel2_padic_samples as u64;
        p2_aux_recoveries += aux_ok;
        p2_ell2_zero += ell2_zero_cnt;
        if max_mi > p2_max_mi_bits {
            p2_max_mi_bits = max_mi;
        }
        p2_csv.push_str(&format!(
            "{},{},{},{},{},{},{},{:.6},{:.4},{}\n",
            inst.bits,
            inst.pair_idx,
            p,
            n_hard,
            cfg.panel2_padic_samples,
            aux_ok,
            ell2_zero_cnt,
            max_mi,
            distinct_frac,
            cfg.panel2_lift_samples
        ));
    }
    fs::write(out_dir.join("panel2_padic.csv"), &p2_csv).unwrap();

    // =========================================================================
    // PANEL 3: Attack Channel 2 — Genus-2 Miller Tate Pairing Orthogonality (Hard x SS k=2)
    // =========================================================================
    let mut rng_p3 = SplitMix64::new(cfg.seed_panel3);
    let mut p3_csv = String::from(
        "bits,pair_idx,p,n_hard,ell_aux,samples,mov_control_recoveries,hard_annihilation_exact,product_decomp_exact,shared_2torsion_trivial\n",
    );
    let mut p3_total_samples = 0u64;
    let mut p3_mov_recoveries = 0u64;
    let mut p3_hard_annih = 0u64;
    let mut p3_prod_decomp = 0u64;
    let mut p3_two_torsion_triv = 0u64;
    let mut p3_two_torsion_total = 0u64;

    for inst in &ss_instances {
        let p = inst.glued.fp.p;
        let f2 = Fp2::new(p, p - 1); // p = 3 mod 4 => i^2 = -1
        let ell_aux = inst.ell_aux;
        let d_aux = inst.glued.phi(Point::Infinity, inst.g_aux);
        let psi_g_aux = distortion_map_ss(f2, inst.g_aux);
        let e_base =
            tate_pairing_genus2_pullback2(&inst.glued, f2, d_aux, psi_g_aux, ell_aux, &mut rng_p3);
        assert_ne!(e_base, f2.one(), "positive control pairing non-degenerate");
        let e_ell_base =
            tate_pairing_elliptic(inst.glued.e2, f2, inst.g_aux, psi_g_aux, ell_aux, &mut rng_p3);
        assert_eq!(e_base, f2.sq(e_ell_base));

        let mut mov_ok = 0u64;
        let mut annih_ok = 0u64;
        let mut decomp_ok = 0u64;

        for _ in 0..cfg.panel3_pairing_samples {
            let k_hard = 1 + rng_p3.gen_range(inst.n_hard - 1);
            let k_aux = 1 + rng_p3.gen_range(ell_aux - 1);
            let q_hard = inst.glued.e1.mul(inst.g_hard, k_hard);
            let q_aux = inst.glued.e2.mul(inst.g_aux, k_aux);
            let q_hard_fp2 = match q_hard {
                Point::Infinity => PointFp2::Infinity,
                Point::Affine(x, y) => PointFp2::Affine(f2.from_fp(x), f2.from_fp(y)),
            };
            let psi_q_aux = distortion_map_ss(f2, q_aux);

            // (a) Hard-only annihilation: e_{ell_aux}(Phi(O, G_aux), Phi(Q_hard, O)) == 1
            let e_hard = tate_pairing_genus2_pullback1(
                &inst.glued,
                f2,
                d_aux,
                q_hard_fp2,
                ell_aux,
                &mut rng_p3,
            );
            if e_hard == f2.one() {
                annih_ok += 1;
            }

            // (b) Combined product invariance & MOV DLP recovery of k_aux
            let e_comb = tate_pairing_genus2_phi(
                &inst.glued,
                f2,
                d_aux,
                q_hard_fp2,
                psi_q_aux,
                ell_aux,
                &mut rng_p3,
            );
            let e_expected = f2.pow(e_base, u128::from(k_aux));
            if e_comb == e_expected {
                decomp_ok += 1;
            }
            if bsgs_fp2(f2, e_base, e_comb, ell_aux) == Some(k_aux) {
                mov_ok += 1;
            }
        }

        // (c) Shared 2-torsion check: e_2(Phi(T1, O), Phi(Q_hard, O)) == 1 for Q_hard in prime subgroup G!
        let t1 = Point::Affine(0, 0); // rational 2-torsion point on E_hard
        let d_t2 = inst.glued.phi(t1, Point::Infinity);
        let mut t2_triv = 0u64;
        for _ in 0..16 {
            let k_hard = 1 + rng_p3.gen_range(inst.n_hard - 1);
            let q_hard = inst.glued.e1.mul(inst.g_hard, k_hard);
            let q_hard_fp2 = match q_hard {
                Point::Infinity => PointFp2::Infinity,
                Point::Affine(x, y) => PointFp2::Affine(f2.from_fp(x), f2.from_fp(y)),
            };
            let e2_val =
                tate_pairing_genus2_pullback1(&inst.glued, f2, d_t2, q_hard_fp2, 2, &mut rng_p3);
            if e2_val == f2.one() {
                t2_triv += 1;
            }
            p3_two_torsion_total += 1;
        }
        p3_two_torsion_triv += t2_triv;

        p3_total_samples += cfg.panel3_pairing_samples as u64;
        p3_mov_recoveries += mov_ok;
        p3_hard_annih += annih_ok;
        p3_prod_decomp += decomp_ok;

        p3_csv.push_str(&format!(
            "{},{},{},{},{},{},{},{},{},{}\n",
            inst.bits,
            inst.pair_idx,
            p,
            inst.n_hard,
            ell_aux,
            cfg.panel3_pairing_samples,
            mov_ok,
            annih_ok,
            decomp_ok,
            t2_triv
        ));
    }
    fs::write(out_dir.join("panel3_pairing.csv"), &p3_csv).unwrap();

    // =========================================================================
    // PANEL 4A: Free-R_aux Coset Smooth-Divisor Conservation Audit (>100,000 smooth divisors)
    // =========================================================================
    let mut rng_p4c = SplitMix64::new(cfg.seed_panel4_cons);
    let mut p4c_csv = String::from(
        "family,bits,pair_idx,p,n_hard,fb_size,total_smooth_divisors,direct_e_hard_hits,free_r_aux_hits,forward_ok,forward_violations,two_way_exact,hit_rate_ratio\n",
    );
    let mut total_cons_divisors = 0u64;
    let mut total_cons_forward_ok = 0u64;
    let mut total_cons_violations = 0u64;
    let mut anom_direct_hits = 0u64;
    let mut anom_free_hits = 0u64;
    let mut anom_two_way_exact = 0u64;
    let mut ss_direct_hits = 0u64;
    let mut ss_free_hits = 0u64;

    // Run conservation audit on 12..15b across both families (16 curve pairs, fb_size = 140 => ~9,800 smooth divisors each => ~156,000 total!)
    for inst in ss_instances.iter().chain(anom_instances.iter()) {
        if inst.bits > 15 {
            continue;
        }
        let fb_size = 140usize;
        let targets: Vec<Point> = (0..32)
            .map(|_| {
                inst.glued
                    .e1
                    .mul(inst.g_hard, 1 + rng_p4c.gen_range(inst.n_hard - 1))
            })
            .collect();
        let is_odd = inst.family == "anomalous";
        let aud = audit_coset_conservation(&inst.glued, inst.ord_aux, is_odd, &targets, fb_size);
        total_cons_divisors += aud.total_smooth_divisors;
        total_cons_forward_ok += aud.forward_conservation_ok;
        total_cons_violations += aud.forward_conservation_violations;
        if is_odd {
            anom_direct_hits += aud.direct_e_hard_hits;
            anom_free_hits += aud.free_r_aux_hits;
            anom_two_way_exact += aud.two_way_exact_matches;
        } else {
            ss_direct_hits += aud.direct_e_hard_hits;
            ss_free_hits += aud.free_r_aux_hits;
        }
        p4c_csv.push_str(&format!(
            "{},{},{},{},{},{},{},{},{},{},{},{},{:.6}\n",
            inst.family,
            inst.bits,
            inst.pair_idx,
            inst.glued.fp.p,
            inst.n_hard,
            fb_size,
            aud.total_smooth_divisors,
            aud.direct_e_hard_hits,
            aud.free_r_aux_hits,
            aud.forward_conservation_ok,
            aud.forward_conservation_violations,
            aud.two_way_exact_matches,
            aud.hit_rate_ratio
        ));
    }
    fs::write(out_dir.join("panel4_conservation.csv"), &p4c_csv).unwrap();

    // =========================================================================
    // PANEL 4B: Matched E2E Benchmark — Glued Free-R_aux Coset Solver vs W=16 Pollard Rho (12..18b)
    // =========================================================================
    let mut rng_p4e = SplitMix64::new(cfg.seed_panel4_e2e);
    let mut p4e_csv = String::from(
        "family,bits,pair_idx,target_idx,n_hard,k_true,rho_verified,rho_ops,rho_fmuls,rho_wall_us,coset_verified,coset_ops,coset_fmuls,coset_wall_us,coset_fb,coset_smooth_hits\n",
    );

    let mut total_e2e_solves = 0u64;
    let mut rho_verified_cnt = 0u64;
    let mut coset_verified_cnt = 0u64;
    let mut rho_ops_sum = 0u64;
    let mut coset_ops_sum = 0u64;
    let mut rho_fmuls_sum = 0u64;
    let mut coset_fmuls_sum = 0u64;
    let mut rho_wall_ns_sum = 0u64;
    let mut coset_wall_ns_sum = 0u64;

    // Group log(N) vs log(mean_ops) and log(mean_fmuls) per bit size for OLS scaling exponent & ops30.
    let mut per_bit_rho_ops: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut per_bit_coset_ops: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut per_bit_rho_fmuls: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut per_bit_coset_fmuls: HashMap<u32, Vec<f64>> = HashMap::new();
    let mut per_bit_n: HashMap<u32, Vec<f64>> = HashMap::new();

    for inst in ss_instances.iter().chain(anom_instances.iter()) {
        for t_idx in 0..cfg.panel4_e2e_targets {
            let k_true = 1 + rng_p4e.gen_range(inst.n_hard - 1);
            let q_hard = inst.glued.e1.mul(inst.g_hard, k_true);
            let seed = rng_p4e.next_u64();

            let res_rho = pollard_rho_w16(inst.glued.e1, inst.g_hard, q_hard, inst.n_hard, seed);
            let res_coset = glued_coset_e2e_solver(
                &inst.glued,
                inst.g_hard,
                q_hard,
                inst.n_hard,
                inst.ord_aux,
                inst.family == "anomalous",
                seed ^ 0x55aa_55aa,
            );

            total_e2e_solves += 1;
            if res_rho.verified && res_rho.found_k == k_true {
                rho_verified_cnt += 1;
            }
            if res_coset.verified && res_coset.found_k == k_true {
                coset_verified_cnt += 1;
            }
            rho_ops_sum += res_rho.group_ops;
            coset_ops_sum += res_coset.group_ops;
            rho_fmuls_sum += res_rho.fmuls;
            coset_fmuls_sum += res_coset.fmuls;
            rho_wall_ns_sum += res_rho.wall_ns;
            coset_wall_ns_sum += res_coset.wall_ns;

            per_bit_n
                .entry(inst.bits)
                .or_default()
                .push(inst.n_hard as f64);
            per_bit_rho_ops
                .entry(inst.bits)
                .or_default()
                .push(res_rho.group_ops as f64);
            per_bit_coset_ops
                .entry(inst.bits)
                .or_default()
                .push(res_coset.group_ops as f64);
            per_bit_rho_fmuls
                .entry(inst.bits)
                .or_default()
                .push(res_rho.fmuls as f64);
            per_bit_coset_fmuls
                .entry(inst.bits)
                .or_default()
                .push(res_coset.fmuls as f64);

            p4e_csv.push_str(&format!(
                "{},{},{},{},{},{},{},{},{},{:.2},{},{},{},{:.2},{},{}\n",
                inst.family,
                inst.bits,
                inst.pair_idx,
                t_idx,
                inst.n_hard,
                k_true,
                res_rho.verified && res_rho.found_k == k_true,
                res_rho.group_ops,
                res_rho.fmuls,
                res_rho.wall_ns as f64 / 1_000.0,
                res_coset.verified && res_coset.found_k == k_true,
                res_coset.group_ops,
                res_coset.fmuls,
                res_coset.wall_ns as f64 / 1_000.0,
                res_coset.factor_base_size,
                res_coset.smooth_hits
            ));
        }
    }
    fs::write(out_dir.join("panel4_e2e.csv"), &p4e_csv).unwrap();

    // Compute OLS exponents & ops30 (projected ops at N = 2^30)
    let mut xs_log2_n = Vec::new();
    let mut ys_rho_ops = Vec::new();
    let mut ys_coset_ops = Vec::new();
    let mut ys_rho_fmuls = Vec::new();
    let mut ys_coset_fmuls = Vec::new();
    for &b in &cfg.bit_sizes {
        let mean_n = per_bit_n[&b].iter().sum::<f64>() / per_bit_n[&b].len() as f64;
        let mean_ro = per_bit_rho_ops[&b].iter().sum::<f64>() / per_bit_rho_ops[&b].len() as f64;
        let mean_co =
            per_bit_coset_ops[&b].iter().sum::<f64>() / per_bit_coset_ops[&b].len() as f64;
        let mean_rf =
            per_bit_rho_fmuls[&b].iter().sum::<f64>() / per_bit_rho_fmuls[&b].len() as f64;
        let mean_cf =
            per_bit_coset_fmuls[&b].iter().sum::<f64>() / per_bit_coset_fmuls[&b].len() as f64;
        xs_log2_n.push(mean_n.log2());
        ys_rho_ops.push(mean_ro.log2());
        ys_coset_ops.push(mean_co.log2());
        ys_rho_fmuls.push(mean_rf.log2());
        ys_coset_fmuls.push(mean_cf.log2());
    }
    let (rho_alpha_ops, rho_int_ops) = ols_slope_intercept(&xs_log2_n, &ys_rho_ops);
    let (coset_alpha_ops, coset_int_ops) = ols_slope_intercept(&xs_log2_n, &ys_coset_ops);
    let (rho_alpha_fmuls, rho_int_fmuls) = ols_slope_intercept(&xs_log2_n, &ys_rho_fmuls);
    let (coset_alpha_fmuls, coset_int_fmuls) = ols_slope_intercept(&xs_log2_n, &ys_coset_fmuls);

    let rho_ops30 = 2.0f64.powf(rho_int_ops + rho_alpha_ops * 30.0);
    let coset_ops30 = 2.0f64.powf(coset_int_ops + coset_alpha_ops * 30.0);
    let rho_fmuls30 = 2.0f64.powf(rho_int_fmuls + rho_alpha_fmuls * 30.0);
    let coset_fmuls30 = 2.0f64.powf(coset_int_fmuls + coset_alpha_fmuls * 30.0);
    let fmuls_ratio = coset_fmuls_sum as f64 / rho_fmuls_sum as f64;
    let wall_ratio = coset_wall_ns_sum as f64 / rho_wall_ns_sum.max(1) as f64;
    let ops_ratio = coset_ops_sum as f64 / rho_ops_sum as f64;
    let ss_hit_ratio = ss_free_hits as f64 / ss_direct_hits.max(1) as f64;
    let anom_hit_ratio = anom_free_hits as f64 / anom_direct_hits.max(1) as f64;
    let total_wall_s = t_total.elapsed().as_secs_f64();

    let summary = format!(
        r#"{{
  "study_id": "PRIME-HARD-WEAK-GLUING-20261225",
  "experiment_id": "EXP-HARD-WEAK-GLUING-001",
  "total_wall_s": {total_wall_s:.4},
  "panel1": {{
    "total_pairs": {},
    "ss_pairs": {},
    "anom_pairs": {},
    "smooth_pass": {p1_smooth_pass},
    "hom_trials": {p1_total_trials},
    "hom_pass": {p1_hom_pass},
    "dual_pass": {p1_dual_pass},
    "anom_rational_2torsion_obstruction_checked": {anom_2torsion_obstruction_checked},
    "anom_rational_2torsion_obstruction_confirmed": {anom_2torsion_obstruction_confirmed}
  }},
  "panel2": {{
    "total_samples": {p2_total_samples},
    "aux_1query_recoveries": {p2_aux_recoveries},
    "hard_ell2_zero_count": {p2_ell2_zero},
    "max_linear_combo_mi_bits": {p2_max_mi_bits:.6},
    "lift_ambiguity_mean_distinct_frac": {:.4}
  }},
  "panel3": {{
    "total_samples": {p3_total_samples},
    "mov_control_recoveries": {p3_mov_recoveries},
    "hard_annihilation_exact": {p3_hard_annih},
    "product_decomp_exact": {p3_prod_decomp},
    "shared_2torsion_trivial": {p3_two_torsion_triv},
    "shared_2torsion_total": {p3_two_torsion_total}
  }},
  "panel4_conservation": {{
    "total_smooth_divisors": {total_cons_divisors},
    "forward_conservation_ok": {total_cons_forward_ok},
    "forward_conservation_violations": {total_cons_violations},
    "anom_direct_hits": {anom_direct_hits},
    "anom_free_r_aux_hits": {anom_free_hits},
    "anom_two_way_exact": {anom_two_way_exact},
    "anom_hit_rate_ratio": {anom_hit_ratio:.6},
    "ss_direct_hits": {ss_direct_hits},
    "ss_free_r_aux_hits": {ss_free_hits},
    "ss_hit_rate_ratio": {ss_hit_ratio:.6}
  }},
  "panel4_e2e": {{
    "total_solves": {total_e2e_solves},
    "rho_verified": {rho_verified_cnt},
    "coset_verified": {coset_verified_cnt},
    "rho_total_ops": {rho_ops_sum},
    "coset_total_ops": {coset_ops_sum},
    "ops_ratio_coset_over_rho": {ops_ratio:.4},
    "rho_total_fmuls": {rho_fmuls_sum},
    "coset_total_fmuls": {coset_fmuls_sum},
    "fmuls_ratio_coset_over_rho": {fmuls_ratio:.4},
    "wall_ratio_coset_over_rho": {wall_ratio:.4},
    "rho_alpha_ops": {rho_alpha_ops:.4},
    "coset_alpha_ops": {coset_alpha_ops:.4},
    "rho_alpha_fmuls": {rho_alpha_fmuls:.4},
    "coset_alpha_fmuls": {coset_alpha_fmuls:.4},
    "rho_ops30": {rho_ops30:.2},
    "coset_ops30": {coset_ops30:.2},
    "rho_fmuls30": {rho_fmuls30:.2},
    "coset_fmuls30": {coset_fmuls30:.2}
  }}
}}
"#,
        ss_instances.len() + anom_instances.len(),
        ss_instances.len(),
        anom_instances.len(),
        p2_lift_distinct_sum / p2_lift_curves as f64
    );
    fs::write(out_dir.join("summary.json"), &summary).unwrap();
    println!("{summary}");
}
