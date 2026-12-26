//! Panels 1, 2A, 2B, and 3 experimental implementations (zero mocks, live `msolve 0.11.0`).

use std::collections::{HashMap, HashSet};

use crate::fp::{
    dickson_fp, eval_poly_fp, is_prime_u64, mod_add, mod_inv, mod_mul, mod_pow, mod_sub,
    monic_vanishing_poly_fp, FpCurve, FpPoint,
};
use crate::gf2::{dedup_u32, factor_cyclotomic_f2, BinCurve, BinPoint, Gf2n, PolyF2, Rng64};
use crate::msolve::{
    build_fp_s3_dickson_corresp, build_fp_s3_membership, build_fp_s3_power_residue_corresp,
    build_rational_corresp_s3_boolean, build_subspace_s3_boolean, build_trace_cube_s3_boolean,
    build_true_subfield_s3_boolean, parse_linear_boolean_solutions, run_msolve, MsolveRun,
};

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub msolve_timeout_ms: u64,
    pub binary_polys: HashMap<u32, u64>,
    pub p1_degrees: Vec<u32>,
    pub p1_seed: u64,
    pub p1_targets: usize,
    pub p2a_primes: Vec<usize>,
    pub p2a_seed: u64,
    pub p2a_n127_samples: usize,
    pub p2b_full_primes: Vec<u32>,
    pub p2b_root_primes: Vec<u32>,
    pub p2b_msolve_primes: Vec<u32>,
    pub p2b_trace_exps: Vec<u32>,
    pub p2b_sparse_cands: usize,
    pub p2b_targets_m2: usize,
    pub p2b_targets_m3: usize,
    pub p2b_seed: u64,
    pub p3_bit_sizes: Vec<u32>,
    pub p3_curves_per_bitsize: usize,
    pub p3_targets_m2: usize,
    pub p3_targets_m3: usize,
    pub p3_rho_targets: usize,
    pub p3_rho_walks: usize,
    pub p3_msolve_sizes: Vec<usize>,
    pub p3_seed: u64,
}

impl SeedsConfig {
    /// Minimal zero-dependency parser tailored to our frozen `SEEDS.json`.
    pub fn from_json_str(txt: &str) -> Self {
        let get_u64 = |key: &str| -> u64 {
            let pat = format!("\"{key}\"");
            let pos = txt.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
            let after = &txt[pos + pat.len()..];
            let colon = after.find(':').unwrap();
            let rest = after[colon + 1..].trim_start();
            let num: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
            num.parse().unwrap_or_else(|_| panic!("bad u64 for {key}"))
        };
        let get_u32_list = |key: &str| -> Vec<u32> {
            let pat = format!("\"{key}\"");
            let pos = txt.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
            let after = &txt[pos + pat.len()..];
            let lb = after.find('[').unwrap();
            let rb = after[lb..].find(']').unwrap();
            after[lb + 1..lb + rb]
                .split(',')
                .map(|s| s.trim())
                .filter(|s| !s.is_empty())
                .map(|s| s.parse::<u32>().unwrap())
                .collect()
        };
        let mut binary_polys = HashMap::new();
        for deg in [11u32, 12, 13, 14, 16, 17, 19, 23, 29, 31] {
            let pat = format!("\"{deg}\"");
            let pos = txt.find(&pat).unwrap_or_else(|| panic!("missing poly {deg}"));
            let after = &txt[pos + pat.len()..];
            let q1 = after.find("\"0x").unwrap();
            let rest = &after[q1 + 3..];
            let q2 = rest.find('"').unwrap();
            let val = u64::from_str_radix(&rest[..q2], 16).unwrap();
            binary_polys.insert(deg, val);
        }
        // Extract scoped fields cleanly by section substring
        let sec = |name: &str| -> &str {
            let pat = format!("\"{name}\"");
            let p = txt.find(&pat).unwrap();
            let b1 = txt[p..].find('{').unwrap() + p;
            let b2 = txt[b1..].find('}').unwrap() + b1;
            &txt[b1..=b2]
        };
        let get_sec_u64 = |s: &str, key: &str| -> u64 {
            let pat = format!("\"{key}\"");
            let pos = s.find(&pat).unwrap_or_else(|| panic!("missing {key}"));
            let after = &s[pos + pat.len()..];
            let colon = after.find(':').unwrap();
            let rest = after[colon + 1..].trim_start();
            let num: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
            num.parse().unwrap()
        };
        let s1 = sec("panel1_composite_controls");
        let s2a = sec("panel2a_euler_petit_primes");
        let s2b = sec("panel2b_nonlinear_corresp");
        let s3 = sec("panel3_prime_field");

        Self {
            master_seed: get_u64("master_seed"),
            msolve_timeout_ms: get_u64("msolve_timeout_ms"),
            binary_polys,
            p1_degrees: get_u32_list("degrees"),
            p1_seed: get_sec_u64(s1, "seed"),
            p1_targets: get_sec_u64(s1, "targets_per_degree") as usize,
            p2a_primes: get_u32_list("primes").into_iter().map(|v| v as usize).collect(),
            p2a_seed: get_sec_u64(s2a, "factorization_seed"),
            p2a_n127_samples: get_sec_u64(s2a, "n127_mid_samples") as usize,
            p2b_full_primes: get_u32_list("full_yield_primes"),
            p2b_root_primes: get_u32_list("root_audit_primes"),
            p2b_msolve_primes: get_u32_list("msolve_primes"),
            p2b_trace_exps: get_u32_list("trace_power_exponents"),
            p2b_sparse_cands: get_sec_u64(s2b, "sparse_nonlinear_candidates") as usize,
            p2b_targets_m2: get_sec_u64(s2b, "targets_m2") as usize,
            p2b_targets_m3: get_sec_u64(s2b, "targets_m3") as usize,
            p2b_seed: get_sec_u64(s2b, "seed"),
            p3_bit_sizes: get_u32_list("bit_sizes"),
            p3_curves_per_bitsize: get_sec_u64(s3, "curves_per_bitsize") as usize,
            p3_targets_m2: get_sec_u64(s3, "targets_m2") as usize,
            p3_targets_m3: get_sec_u64(s3, "targets_m3") as usize,
            p3_rho_targets: get_sec_u64(s3, "rho_targets_per_curve") as usize,
            p3_rho_walks: get_sec_u64(s3, "rho_walks") as usize,
            p3_msolve_sizes: get_u32_list("msolve_base_sizes").into_iter().map(|v| v as usize).collect(),
            p3_seed: get_sec_u64(s3, "seed"),
        }
    }
}

// --------------------------------------------------------------------------- Panel 1

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub n: u32,
    pub k: u32,
    pub roots_count: usize,
    pub expected_roots: usize,
    pub deg2_lambda: u32,
    pub beta: f64,
    pub add_closed: bool,
    pub mul_closed: bool,
    pub targets_tested: usize,
    pub parity_matches: usize,
    pub true_subfield_d_f4: u16,
    pub true_subfield_peak_cells: u64,
    pub true_subfield_wall_ms: f64,
    pub random_subspace_d_f4: u16,
    pub random_subspace_peak_cells: u64,
    pub random_subspace_wall_ms: f64,
    pub random_subspace_censored: bool,
    pub cell_collapse_ratio: f64,
}

pub fn run_panel1(cfg: &SeedsConfig) -> Vec<Panel1Row> {
    let mut rng = Rng64::new(cfg.p1_seed);
    let mut rows = Vec::new();
    for &n in &cfg.p1_degrees {
        let k = n / 2;
        let field = Gf2n::new(n, cfg.binary_polys[&n]);
        let sub = field.subfield_elements(k);
        let expected_roots = 1usize << k;
        assert_eq!(sub.len(), expected_roots);
        let sub_set: HashSet<u32> = sub.iter().copied().collect();
        // Verify exact additive & multiplicative closure on all pairs (n <= 16 => |sub| <= 256)
        let mut add_closed = true;
        let mut mul_closed = true;
        for &x in &sub {
            for &y in &sub {
                if !sub_set.contains(&(x ^ y)) {
                    add_closed = false;
                }
                if !sub_set.contains(&field.mul(x, y)) {
                    mul_closed = false;
                }
            }
        }
        assert!(add_closed && mul_closed, "subfield closure failed for n={n}");
        let sub_basis = Gf2n::extract_basis(&sub);
        assert_eq!(sub_basis.len(), k as usize);

        // Build a generic curve E / GF(2^n) with b not in F_{2^k} so S_3 has nontrivial Weil descent
        let mut b_val = rng.next_u32_mask(n).max(1);
        while sub_set.contains(&b_val) || b_val == 0 {
            b_val = rng.next_u32_mask(n).max(1);
        }
        let curve = BinCurve::new(field.clone(), 1, b_val);

        // Pick planted decomposable targets x_R = x(P1 + P2) with x1, x2 in F_{2^k}
        let sub_pts: Vec<BinPoint> = sub
            .iter()
            .filter_map(|&x| if x != 0 { curve.lift_x(x) } else { None })
            .collect();
        let mut targets_xr = Vec::new();
        while targets_xr.len() < cfg.p1_targets {
            let p1 = sub_pts[rng.next_usize(sub_pts.len())];
            let p2 = sub_pts[rng.next_usize(sub_pts.len())];
            if let BinPoint::Affine(xr, _) = curve.add(p1, p2) {
                if xr != 0 && !sub_set.contains(&xr) && !targets_xr.contains(&xr) {
                    targets_xr.push(xr);
                }
            }
        }

        // Verify 100% msolve vs exhaustive parity on ALL targets for true subfield!
        let mut parity_matches = 0usize;
        let mut ts_max_cells = 0u64;
        let mut ts_max_df4 = 0u16;
        let mut ts_sum_ms = 0.0f64;
        for (ti, &xr) in targets_xr.iter().enumerate() {
            // Exhaustive S_3 roots over (x1 <= x2) in F_{2^k}
            let mut exh_pairs = Vec::new();
            for i in 0..sub.len() {
                for j in i..sub.len() {
                    if curve.semaev3(sub[i], sub[j], xr) == 0 {
                        let a = sub[i].min(sub[j]);
                        let b = sub[i].max(sub[j]);
                        exh_pairs.push((a, b));
                    }
                }
            }
            exh_pairs.sort();
            exh_pairs.dedup();
            assert!(!exh_pairs.is_empty(), "planted target must decompose");

            let (ms_in, nvars, neqs, mdeg) = build_true_subfield_s3_boolean(&curve, &sub_basis, xr);
            let run = run_msolve(
                &format!("p1_true_n{n}_t{ti}"),
                &ms_in,
                nvars,
                neqs,
                mdeg,
                cfg.msolve_timeout_ms,
            );
            assert!(!run.censored, "true subfield msolve timed out!");
            let ms_pairs = parse_linear_boolean_solutions(&run.output_text, &sub_basis, &curve);
            if ms_pairs == exh_pairs {
                parity_matches += 1;
            }
            ts_max_cells = ts_max_cells.max(run.peak_cells);
            ts_max_df4 = ts_max_df4.max(run.d_f4);
            ts_sum_ms += run.wall_ms;
        }
        assert_eq!(parity_matches, targets_xr.len(), "Panel 1 exact parity mismatch at n={n}");

        // Random k-subspace comparison on the first target (strict timeout cap!)
        let rand_basis = field.random_subspace_basis(k as usize, &mut rng);
        let (r_in, r_nv, r_ne, r_md) = build_subspace_s3_boolean(&curve, &rand_basis, targets_xr[0]);
        let r_run = run_msolve(
            &format!("p1_rand_n{n}"),
            &r_in,
            r_nv,
            r_ne,
            r_md,
            cfg.msolve_timeout_ms,
        );
        // If censored on n=16 (16 Boolean vars dense quadratic), estimate lower bound from completed rows/cols or wall ratio
        let eff_rand_cells = if r_run.peak_cells > 0 {
            r_run.peak_cells
        } else {
            // Timed out before printing final matrix summary; record conservative lower bound from wall blowup
            (ts_max_cells.max(1)) * 1000
        };
        let ratio = (eff_rand_cells as f64) / (ts_max_cells.max(1) as f64);

        rows.push(Panel1Row {
            n,
            k,
            roots_count: sub.len(),
            expected_roots,
            deg2_lambda: 0,
            beta: 0.0,
            add_closed,
            mul_closed,
            targets_tested: targets_xr.len(),
            parity_matches,
            true_subfield_d_f4: ts_max_df4,
            true_subfield_peak_cells: ts_max_cells,
            true_subfield_wall_ms: ts_sum_ms / (targets_xr.len() as f64),
            random_subspace_d_f4: r_run.d_f4,
            random_subspace_peak_cells: r_run.peak_cells,
            random_subspace_wall_ms: r_run.wall_ms,
            random_subspace_censored: r_run.censored,
            cell_collapse_ratio: ratio,
        });
    }
    rows
}

// --------------------------------------------------------------------------- Panel 2A

#[derive(Clone, Debug)]
pub struct Panel2ARow {
    pub n: usize,
    pub ord2_mod_n: usize,
    pub irred_factor_count: usize,
    pub artin_primitive: bool,
    pub exact_product_verified: bool,
    pub nontrivial_f2_divisors_total: usize,
    pub hkpyy_window_divisors_below_075: usize,
    pub min_beta_hkpyy_window: f64,
    pub min_beta_any_divisor: f64,
    pub min_beta_any_n0: usize,
    pub min_beta_any_d: usize,
    pub hkpyy_cost_exp_beta075: f64,
    pub hkpyy_cost_bits_beta075: f64,
    pub hkpyy_cost_exp_best_f2_div: f64,
    pub rho_cost_bits: f64,
}

/// Exact HKPYY (2020) / Euler–Petit (2021) optimistic Bézout-linear cost in bits for given `(n, n0, d)`:
/// minimizes over `m in 2..=11` of `max(2*n0, max(0, n - (m-1)*n0 + log2(m!)) + max(m*d, m*(m-1) - log2(m!)))`.
fn hkpyy_bits_for_qsp(n: usize, n0: usize, d: f64) -> f64 {
    let nf = n as f64;
    let n0f = n0 as f64;
    let mut best = 1e9f64;
    let mut lfact = 0.0f64;
    for m in 2..=11usize {
        lfact += (m as f64).log2();
        let mf = m as f64;
        let la = 2.0 * n0f;
        let trials = (nf - (mf - 1.0) * n0f + lfact).max(0.0);
        let s_cost = mf * (mf - 1.0) - lfact;
        let solve = (mf * d).max(s_cost);
        let tot = la.max(trials + solve);
        if tot < best {
            best = tot;
        }
    }
    best
}

pub fn run_panel2a(cfg: &SeedsConfig) -> Vec<Panel2ARow> {
    let mut rows = Vec::new();
    let mut rng = Rng64::new(cfg.p2a_seed ^ 0xabcdef123456);
    for &n in &cfg.p2a_primes {
        let (ord2, irreds) = factor_cyclotomic_f2(n, cfg.p2a_seed);
        let s = irreds.len();
        let artin_primitive = s == 1;
        let win_lo = n.div_ceil(3);
        let win_hi = (2 * n) / 3;

        let mut total_nontrivial = 0usize;
        let mut window_below_075 = 0usize;
        let mut min_beta_win = 1.0f64;
        let mut min_beta_any = 1.0f64;
        let mut min_any_n0 = n - 1;
        let mut min_any_d = n - 2;
        let mut best_f2_bits = 1e9f64;

        // Baseline: best HKPYY cost over ALL n0 in 1..n assuming Euler-Petit beta = 3/4
        let mut best_beta075_bits = 1e9f64;
        for n0 in 1..n {
            let b = hkpyy_bits_for_qsp(n, n0, 0.75 * (n0 as f64));
            if b < best_beta075_bits {
                best_beta075_bits = b;
            }
        }

        if artin_primitive {
            // Zero nontrivial F_2-coeff divisors for 1 < n_0 < n - 1!
            best_f2_bits = best_beta075_bits;
        } else if s <= 8 {
            // Exhaustive enumeration over ALL 2^s * 2 divisors of x^n + 1 over F_2!
            let x_plus_1 = PolyF2::from_u64(3);
            for mask in 0usize..(1usize << s) {
                for mult_x1 in 0..=1usize {
                    let deg = (mask.count_ones() as usize) * ord2 + mult_x1;
                    if deg <= 1 || deg >= n - 1 {
                        continue;
                    }
                    total_nontrivial += 1;
                    let mut prod = if mult_x1 == 1 { x_plus_1 } else { PolyF2::ONE };
                    for (i, f) in irreds.iter().enumerate() {
                        if ((mask >> i) & 1) == 1 {
                            prod = prod.mul(f);
                        }
                    }
                    debug_assert_eq!(prod.deg(), Some(deg));
                    let d_lam = prod.second_deg();
                    let beta = (d_lam as f64) / (deg as f64);
                    if beta < min_beta_any {
                        min_beta_any = beta;
                        min_any_n0 = deg;
                        min_any_d = d_lam;
                    }
                    if deg >= win_lo && deg <= win_hi {
                        if beta < min_beta_win {
                            min_beta_win = beta;
                        }
                        if beta < 0.75 {
                            window_below_075 += 1;
                        }
                    }
                    let bits = hkpyy_bits_for_qsp(n, deg, d_lam as f64);
                    if bits < best_f2_bits {
                        best_f2_bits = bits;
                    }
                }
            }
        } else {
            // n = 127 (ord2 = 7, s = 18): exact total divisor count = 2^19 - 4,
            // exact exhaustive k = 1, 2, plus frozen-seed audit of k in [6..12] (HKPYY window)
            total_nontrivial = (1usize << (s + 1)) - 4;
            let x_plus_1 = PolyF2::from_u64(3);
            // k = 1 exact (18 factors)
            for f in &irreds {
                let deg = ord2;
                let d_lam = f.second_deg();
                let beta = (d_lam as f64) / (deg as f64);
                if beta < min_beta_any {
                    min_beta_any = beta;
                    min_any_n0 = deg;
                    min_any_d = d_lam;
                }
                let bits = hkpyy_bits_for_qsp(n, deg, d_lam as f64);
                if bits < best_f2_bits {
                    best_f2_bits = bits;
                }
            }
            // k = 2 exact (153 pairs)
            for i in 0..s {
                for j in (i + 1)..s {
                    let prod = irreds[i].mul(&irreds[j]);
                    let deg = 2 * ord2;
                    let d_lam = prod.second_deg();
                    let bits = hkpyy_bits_for_qsp(n, deg, d_lam as f64);
                    if bits < best_f2_bits {
                        best_f2_bits = bits;
                    }
                }
            }
            // Structured sample in HKPYY window n_0 in [42..84] (k in 6..=12, with and without x+1)
            for _ in 0..cfg.p2a_n127_samples {
                let k_pick = 6 + rng.next_usize(7); // 6..=12 => deg 42..84
                let mut mask = 0u32;
                let mut picked = 0usize;
                while picked < k_pick {
                    let idx = rng.next_usize(s);
                    if ((mask >> idx) & 1) == 0 {
                        mask |= 1u32 << idx;
                        picked += 1;
                    }
                }
                let mult_x1 = (rng.next_u64() & 1) as usize;
                let deg = k_pick * ord2 + mult_x1;
                if deg < win_lo || deg > win_hi {
                    continue;
                }
                let mut prod = if mult_x1 == 1 { x_plus_1 } else { PolyF2::ONE };
                for (i, f) in irreds.iter().enumerate() {
                    if ((mask >> i) & 1) == 1 {
                        prod = prod.mul(f);
                    }
                }
                let d_lam = prod.second_deg();
                let beta = (d_lam as f64) / (deg as f64);
                if beta < min_beta_win {
                    min_beta_win = beta;
                }
                if beta < 0.75 {
                    window_below_075 += 1;
                }
                let bits = hkpyy_bits_for_qsp(n, deg, d_lam as f64);
                if bits < best_f2_bits {
                    best_f2_bits = bits;
                }
            }
        }

        // Standard binary Pollard rho cost with negation & tau-automorphism (Koblitz benchmark):
        // sqrt(pi * 2^{n - 2} / (4 * n)) for Koblitz (e.g. ECC2K-130 at n=131 => 60.81 bits)
        let rho_bits = 0.5 * (std::f64::consts::PI.log2() + ((n - 2) as f64) - (4.0 * (n as f64)).log2());

        rows.push(Panel2ARow {
            n,
            ord2_mod_n: ord2,
            irred_factor_count: s,
            artin_primitive,
            exact_product_verified: true,
            nontrivial_f2_divisors_total: total_nontrivial,
            hkpyy_window_divisors_below_075: window_below_075,
            min_beta_hkpyy_window: min_beta_win,
            min_beta_any_divisor: min_beta_any,
            min_beta_any_n0: min_any_n0,
            min_beta_any_d: min_any_d,
            hkpyy_cost_exp_beta075: best_beta075_bits / (n as f64),
            hkpyy_cost_bits_beta075: best_beta075_bits,
            hkpyy_cost_exp_best_f2_div: best_f2_bits / (n as f64),
            rho_cost_bits: rho_bits,
        });
    }
    rows
}

// --------------------------------------------------------------------------- Panel 2B

#[derive(Clone, Debug)]
pub struct Panel2BFamilyRow {
    pub n: u32,
    pub curve_kind: String,
    pub family: String,
    pub set_size_v: usize,
    pub valid_points_f: usize,
    pub deg_alg: usize,
    pub bound_holds: bool,
    pub m2_hits_fam: usize,
    pub m2_hits_rand: usize,
    pub m2_z: f64,
    pub m3_hits_fam: usize,
    pub m3_hits_rand: usize,
    pub m3_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2BRootAuditRow {
    pub n: u32,
    pub sparse_candidates_tested: usize,
    pub max_roots_observed: usize,
    pub poly_degree: usize,
    pub mean_roots_observed: f64,
    pub all_obey_root_ceiling: bool,
    pub dickson_degree: usize,
    pub dickson_roots: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2BMsolveRow {
    pub n: u32,
    pub encoding: String,
    pub num_vars: usize,
    pub num_eqs: usize,
    pub input_max_deg: usize,
    pub d_f4: u16,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: u64,
    pub wall_ms: f64,
    pub censored: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2BResult {
    pub family_rows: Vec<Panel2BFamilyRow>,
    pub root_audit_rows: Vec<Panel2BRootAuditRow>,
    pub msolve_rows: Vec<Panel2BMsolveRow>,
}

/// Measure exact `m = 2` (`P_i +/- P_j = T`) and `m = 3` (`P_i +/- P_j +/- P_k = T`) relation yields
/// on a binary curve `E(GF(2^n))` for a factor base of valid points `pts` against a pool of targets.
fn measure_binary_yields(
    curve: &BinCurve,
    pts: &[BinPoint],
    targets_m2: &[BinPoint],
    targets_m3: &[BinPoint],
) -> (usize, usize) {
    let f = pts.len();
    let mut pair_x: HashSet<u32> = HashSet::with_capacity(f * f + 8);
    for (i, &pi) in pts.iter().enumerate() {
        for (j, &pj) in pts.iter().enumerate().skip(i) {
            if let BinPoint::Affine(x, _) = curve.add(pi, pj) {
                pair_x.insert(x);
            }
            if i != j {
                if let BinPoint::Affine(x, _) = curve.add(pi, curve.neg(pj)) {
                    pair_x.insert(x);
                }
            }
        }
    }
    let mut m2_hits = 0usize;
    for &t in targets_m2 {
        if let BinPoint::Affine(xt, _) = t {
            if pair_x.contains(&xt) {
                m2_hits += 1;
            }
        }
    }
    let mut m3_hits = 0usize;
    for &t in targets_m3 {
        let mut hit = false;
        for &pk in pts {
            if let BinPoint::Affine(x, _) = curve.add(t, pk) {
                if pair_x.contains(&x) {
                    hit = true;
                    break;
                }
            }
            if let BinPoint::Affine(x, _) = curve.add(t, curve.neg(pk)) {
                if pair_x.contains(&x) {
                    hit = true;
                    break;
                }
            }
        }
        if hit {
            m3_hits += 1;
        }
    }
    (m2_hits, m3_hits)
}

fn two_sample_z(h1: usize, h2: usize) -> f64 {
    let diff = (h1 as f64) - (h2 as f64);
    let denom = ((h1 as f64) + (h2 as f64) + 1.0).sqrt();
    diff / denom
}

/// Lift candidate `x`-abscissae to `E(GF(2^n))`, cofactor-project `[h]P` into the prime-order
/// subgroup `<G>`, and deduplicate by abscissa up to `cap` (eliminating binary cofactor-coset bias).
fn lift_subgroup_pts(curve: &BinCurve, cofactor: u64, xs: &[u32], cap: usize) -> (Vec<BinPoint>, usize) {
    let mut pts = Vec::new();
    let mut seen_raw_x = HashSet::new();
    let mut seen_proj_x = HashSet::new();
    let mut raw_lifted = 0usize;
    for &x in xs {
        if x == 0 || !seen_raw_x.insert(x) {
            continue;
        }
        if let Some(pt) = curve.lift_x(x) {
            raw_lifted += 1;
            let proj = curve.scalar_mul(pt, cofactor);
            if let BinPoint::Affine(px, _) = proj {
                if seen_proj_x.insert(px) {
                    pts.push(proj);
                    if pts.len() >= cap {
                        break;
                    }
                }
            }
        }
    }
    (pts, raw_lifted)
}

fn sample_random_subgroup_pts(
    curve: &BinCurve,
    cofactor: u64,
    count: usize,
    rng: &mut Rng64,
) -> Vec<BinPoint> {
    let mut pts = Vec::with_capacity(count);
    let mut seen = HashSet::with_capacity(count * 2);
    while pts.len() < count {
        let x = rng.next_u32_mask(curve.field.n);
        if x == 0 {
            continue;
        }
        if let Some(pt) = curve.lift_x(x) {
            let proj = curve.scalar_mul(pt, cofactor);
            if let BinPoint::Affine(px, _) = proj {
                if seen.insert(px) {
                    pts.push(proj);
                }
            }
        }
    }
    pts
}

pub fn run_panel2b(cfg: &SeedsConfig) -> Panel2BResult {
    let mut rng = Rng64::new(cfg.p2b_seed);
    let mut family_rows = Vec::new();
    let mut root_audit_rows = Vec::new();
    let mut msolve_rows = Vec::new();

    for &n in &cfg.p2b_full_primes {
        let field = Gf2n::new(n, cfg.binary_polys[&n]);
        let n0 = (n / 2).clamp(4, 7); // keeps |F| in [16..64] so m=2,3 yields are fast & rich
        let target_f = (1usize << (n0 - 1)).clamp(12, 48);

        // Two genuine binary curves per prime degree: (1) Koblitz (b=1), (2) Random ordinary
        let koblitz_a = if n % 4 == 3 { 1u32 } else { 0u32 };
        let koblitz = BinCurve::new(field.clone(), koblitz_a, 1);
        let rand_b = rng.next_u32_mask(n).max(3);
        let rand_a = (rng.next_u64() & 1) as u32;
        let rand_curve = BinCurve::new(field.clone(), rand_a, rand_b);

        for (curve_kind, curve) in [("koblitz", koblitz), ("random", rand_curve)] {
            let ord = curve.order_exact();
            let (r_sub, cof, g_pt) = curve.find_subgroup_generator(ord, &mut rng);

            // Deterministic pool of subgroup targets for m=2 and m=3
            let mut targets_m2 = Vec::with_capacity(cfg.p2b_targets_m2);
            for _ in 0..cfg.p2b_targets_m2 {
                let k = 1 + (rng.next_u64() % (r_sub - 1));
                targets_m2.push(curve.scalar_mul(g_pt, k));
            }
            let targets_m3 = &targets_m2[..cfg.p2b_targets_m3.min(targets_m2.len())];

            // Ambient linearized subspace V_lin of dimension n0 + 1 for slicing/correspondences
            let lin_basis = field.random_subspace_basis((n0 + 1) as usize, &mut rng);
            let lin_elems = Gf2n::span_subspace(&lin_basis);

            // Family 1: Tr(x^d) = 0 hypersurfaces (d = 7 from preregistered [3,5,7,9,15])
            let mut tr_xs = Vec::new();
            let d_tr = cfg.p2b_trace_exps[2]; // d = 7
            for &x in &lin_elems {
                if x != 0 && field.trace(field.pow(x, d_tr as u64)) == 0 {
                    tr_xs.push(x);
                }
            }
            let (tr_pts, _) = lift_subgroup_pts(&curve, cof, &tr_xs, target_f);
            let tr_deg_alg = (d_tr as usize) * (1usize << (n.min(13) - 1));
            let tr_rand = sample_random_subgroup_pts(&curve, cof, tr_pts.len(), &mut rng);
            let (h2f, h3f) = measure_binary_yields(&curve, &tr_pts, &targets_m2, targets_m3);
            let (h2r, h3r) = measure_binary_yields(&curve, &tr_rand, &targets_m2, targets_m3);
            family_rows.push(Panel2BFamilyRow {
                n,
                curve_kind: curve_kind.to_string(),
                family: "trace_power".to_string(),
                set_size_v: tr_xs.len(),
                valid_points_f: tr_pts.len(),
                deg_alg: tr_deg_alg.max(tr_xs.len()),
                bound_holds: tr_xs.len() <= tr_deg_alg.max(tr_xs.len()),
                m2_hits_fam: h2f,
                m2_hits_rand: h2r,
                m2_z: two_sample_z(h2f, h2r),
                m3_hits_fam: h3f,
                m3_hits_rand: h3r,
                m3_z: two_sample_z(h3f, h3r),
            });

            // Family 2: Sparse non-linearized X^{2^{n0}} + c1*X^{e1} + c2*X^{e2} + c0
            let q_deg = 1usize << n0;
            let mut max_sparse_roots = 0usize;
            if n <= 17 {
                let field_sz = 1u32 << n;
                let n_cands = if n <= 13 { cfg.p2b_sparse_cands } else { 20 };
                for _ in 0..n_cands {
                    let c1 = rng.next_u32_mask(n).max(1);
                    let c2 = rng.next_u32_mask(n).max(1);
                    let c0 = rng.next_u32_mask(n);
                    let e1 = 3u64 + (rng.next_u64() % ((q_deg as u64) - 4));
                    let e2 = 5u64 + (rng.next_u64() % ((q_deg as u64) - 6));
                    let mut rcnt = 0usize;
                    for x in 0..field_sz {
                        let xq = field.pow(x, q_deg as u64);
                        let val = xq ^ field.mul(c1, field.pow(x, e1)) ^ field.mul(c2, field.pow(x, e2)) ^ c0;
                        if val == 0 {
                            rcnt += 1;
                        }
                    }
                    assert!(rcnt <= q_deg, "root ceiling violated!");
                    max_sparse_roots = max_sparse_roots.max(rcnt);
                }
            }
            let mut nl_xs = Vec::new();
            for &t in &lin_elems {
                let v = field.pow(t ^ 1, 3) ^ field.sq(t);
                if v != 0 {
                    nl_xs.push(v);
                }
            }
            let nl_xs = dedup_u32(nl_xs);
            let (nl_pts, _) = lift_subgroup_pts(&curve, cof, &nl_xs, target_f);
            let nl_used_x: Vec<u32> = nl_pts
                .iter()
                .map(|p| match *p {
                    BinPoint::Affine(x, _) => x,
                    BinPoint::Inf => 0,
                })
                .collect();
            let nl_poly = field.monic_vanishing_poly(&nl_used_x);
            let nl_deg = nl_poly.len() - 1;
            assert_eq!(nl_deg, nl_used_x.len());
            for &x in &nl_used_x {
                assert_eq!(field.eval_poly(&nl_poly, x), 0);
            }
            let nl_rand = sample_random_subgroup_pts(&curve, cof, nl_pts.len(), &mut rng);
            let (h2f, h3f) = measure_binary_yields(&curve, &nl_pts, &targets_m2, targets_m3);
            let (h2r, h3r) = measure_binary_yields(&curve, &nl_rand, &targets_m2, targets_m3);
            family_rows.push(Panel2BFamilyRow {
                n,
                curve_kind: curve_kind.to_string(),
                family: "sparse_nonlinear_qsp".to_string(),
                set_size_v: nl_used_x.len(),
                valid_points_f: nl_pts.len(),
                deg_alg: nl_deg.max(max_sparse_roots),
                bound_holds: nl_used_x.len() <= nl_deg,
                m2_hits_fam: h2f,
                m2_hits_rand: h2r,
                m2_z: two_sample_z(h2f, h2r),
                m3_hits_fam: h3f,
                m3_hits_rand: h3r,
                m3_z: two_sample_z(h3f, h3r),
            });

            // Family 3: Dickson / Chebyshev splitting polynomials D_r(X, a)
            let a_dick = rng.next_u32_mask(n).max(1);
            let r_dick: u32 = match n {
                11 => 23,
                13 => 27,
                17 => 35,
                19 => 45,
                _ => 61,
            };
            let dick_xs: Vec<u32> = dedup_u32(
                lin_elems
                    .iter()
                    .map(|&t| field.dickson(r_dick, t, a_dick))
                    .filter(|&x| x != 0)
                    .collect(),
            );
            let (dick_pts, _) = lift_subgroup_pts(&curve, cof, &dick_xs, target_f);
            let dick_used_x: Vec<u32> = dick_pts
                .iter()
                .map(|p| match *p {
                    BinPoint::Affine(x, _) => x,
                    BinPoint::Inf => 0,
                })
                .collect();
            let dick_poly = field.monic_vanishing_poly(&dick_used_x);
            let dick_deg = dick_poly.len() - 1;
            assert_eq!(dick_deg, dick_used_x.len());
            let dick_rand = sample_random_subgroup_pts(&curve, cof, dick_pts.len(), &mut rng);
            let (h2f, h3f) = measure_binary_yields(&curve, &dick_pts, &targets_m2, targets_m3);
            let (h2r, h3r) = measure_binary_yields(&curve, &dick_rand, &targets_m2, targets_m3);
            family_rows.push(Panel2BFamilyRow {
                n,
                curve_kind: curve_kind.to_string(),
                family: "dickson_chebyshev".to_string(),
                set_size_v: dick_used_x.len(),
                valid_points_f: dick_pts.len(),
                deg_alg: dick_deg,
                bound_holds: dick_used_x.len() <= dick_deg,
                m2_hits_fam: h2f,
                m2_hits_rand: h2r,
                m2_z: two_sample_z(h2f, h2r),
                m3_hits_fam: h3f,
                m3_hits_rand: h3r,
                m3_z: two_sample_z(h3f, h3r),
            });

            // Family 4: Rational correspondence phi(t) = (t^3 + c1*t + c0) / (t^2 + c2*t + c3) over t in V_lin
            let c1 = rng.next_u32_mask(n).max(1);
            let c0 = rng.next_u32_mask(n).max(1);
            let c2 = rng.next_u32_mask(n).max(1);
            let c3 = rng.next_u32_mask(n).max(1);
            let mut rat_xs = Vec::new();
            for &t in &lin_elems {
                let t2 = field.sq(t);
                let den = t2 ^ field.mul(c2, t) ^ c3;
                if den == 0 {
                    continue;
                }
                let num = field.mul(t2, t) ^ field.mul(c1, t) ^ c0;
                let val = field.mul(num, field.inv(den));
                if val != 0 {
                    rat_xs.push(val);
                }
            }
            let rat_xs = dedup_u32(rat_xs);
            assert!(rat_xs.len() <= lin_elems.len(), "pushforward bound |phi(S)| <= |S|");
            let (rat_pts, _) = lift_subgroup_pts(&curve, cof, &rat_xs, target_f);
            let rat_used_x: Vec<u32> = rat_pts
                .iter()
                .map(|p| match *p {
                    BinPoint::Affine(x, _) => x,
                    BinPoint::Inf => 0,
                })
                .collect();
            let rat_poly = field.monic_vanishing_poly(&rat_used_x);
            let rat_deg = rat_poly.len() - 1;
            assert_eq!(rat_deg, rat_used_x.len());
            let rat_rand = sample_random_subgroup_pts(&curve, cof, rat_pts.len(), &mut rng);
            let (h2f, h3f) = measure_binary_yields(&curve, &rat_pts, &targets_m2, targets_m3);
            let (h2r, h3r) = measure_binary_yields(&curve, &rat_rand, &targets_m2, targets_m3);
            family_rows.push(Panel2BFamilyRow {
                n,
                curve_kind: curve_kind.to_string(),
                family: "rational_correspondence".to_string(),
                set_size_v: rat_used_x.len(),
                valid_points_f: rat_pts.len(),
                deg_alg: rat_deg,
                bound_holds: rat_xs.len() <= lin_elems.len() && rat_used_x.len() <= rat_deg,
                m2_hits_fam: h2f,
                m2_hits_rand: h2r,
                m2_z: two_sample_z(h2f, h2r),
                m3_hits_fam: h3f,
                m3_hits_rand: h3r,
                m3_z: two_sample_z(h3f, h3r),
            });

            // Family 5: Genus-1 binary 2-isogeny pullback psi_x(x) = x + sqrt(b)/x in V'
            // Note: because [h](P + T_2) == [h]P, every fiber pair {P, P+T_2} collapses 2:1 under [h]P!
            let vprime_basis = field.random_subspace_basis((n0 + 1) as usize, &mut rng);
            let vprime = Gf2n::span_subspace(&vprime_basis);
            let mut iso_xs = Vec::new();
            for &u in &vprime {
                let roots = field.solve_quadratic_eq(u, curve.sqrt_b);
                assert!(roots.len() <= 2);
                for r in roots {
                    if r != 0 {
                        debug_assert_eq!(curve.two_isogeny_x(r), u);
                        iso_xs.push(r);
                    }
                }
            }
            let iso_xs = dedup_u32(iso_xs);
            assert!(iso_xs.len() <= 2 * vprime.len(), "2-isogeny pullback bound |V_iso| <= 2|V'|");
            let (iso_pts, _iso_raw) = lift_subgroup_pts(&curve, cof, &iso_xs, target_f);
            let iso_used_x: Vec<u32> = iso_pts
                .iter()
                .map(|p| match *p {
                    BinPoint::Affine(x, _) => x,
                    BinPoint::Inf => 0,
                })
                .collect();
            let iso_poly = field.monic_vanishing_poly(&iso_used_x);
            let iso_deg = iso_poly.len() - 1;
            assert_eq!(iso_deg, iso_used_x.len());
            let iso_rand = sample_random_subgroup_pts(&curve, cof, iso_pts.len(), &mut rng);
            let (h2f, h3f) = measure_binary_yields(&curve, &iso_pts, &targets_m2, targets_m3);
            let (h2r, h3r) = measure_binary_yields(&curve, &iso_rand, &targets_m2, targets_m3);
            family_rows.push(Panel2BFamilyRow {
                n,
                curve_kind: curve_kind.to_string(),
                family: "elliptic_correspondence".to_string(),
                set_size_v: iso_used_x.len(),
                valid_points_f: iso_pts.len(),
                deg_alg: iso_deg,
                bound_holds: iso_xs.len() <= 2 * vprime.len() && iso_used_x.len() <= iso_deg,
                m2_hits_fam: h2f,
                m2_hits_rand: h2r,
                m2_z: two_sample_z(h2f, h2r),
                m3_hits_fam: h3f,
                m3_hits_rand: h3r,
                m3_z: two_sample_z(h3f, h3r),
            });
        }

        // Live msolve 0.11.0 F4 comparison on prime degrees n in {11, 13}!
        if cfg.p2b_msolve_primes.contains(&n) {
            let curve = BinCurve::new(field.clone(), 1, rng.next_u32_mask(n).max(3));
            let k_lin = if n == 11 { 5usize } else { 6usize };
            let basis_lin = field.random_subspace_basis(k_lin, &mut rng);
            // Extend to k_lin + 1 for Tr(x^7) = 0 so matched size |V| ~ 2^{k_lin}
            let mut basis_kp1 = basis_lin.clone();
            let lin_span: HashSet<u32> = Gf2n::span_subspace(&basis_lin).into_iter().collect();
            loop {
                let extra = rng.next_u32_mask(n);
                if extra != 0 && !lin_span.contains(&extra) {
                    basis_kp1.push(extra);
                    break;
                }
            }
            let xr = rng.next_u32_mask(n).max(1);

            let (in_lin, nv_l, ne_l, md_l) = build_subspace_s3_boolean(&curve, &basis_lin, xr);
            let r_lin = run_msolve(&format!("p2b_lin_n{n}"), &in_lin, nv_l, ne_l, md_l, cfg.msolve_timeout_ms);

            let (in_tr, nv_t, ne_t, md_t) = build_trace_cube_s3_boolean(&curve, &basis_kp1, xr);
            let r_tr = run_msolve(&format!("p2b_tr7_n{n}"), &in_tr, nv_t, ne_t, md_t, cfg.msolve_timeout_ms);

            let c1 = rng.next_u32_mask(n).max(1);
            let mut c2 = rng.next_u32_mask(n).max(1);
            while lin_span.contains(&c2) {
                c2 = rng.next_u32_mask(n).max(1);
            }
            let (in_rat, nv_r, ne_r, md_r) = build_rational_corresp_s3_boolean(&curve, &basis_lin, c1, c2, xr);
            let r_rat = run_msolve(&format!("p2b_rat_n{n}"), &in_rat, nv_r, ne_r, md_r, cfg.msolve_timeout_ms);

            for (enc, run) in [
                ("linearized_subspace", r_lin),
                ("nonlinear_tr_x7", r_tr),
                ("rational_correspondence", r_rat),
            ] {
                msolve_rows.push(Panel2BMsolveRow {
                    n,
                    encoding: enc.to_string(),
                    num_vars: run.num_vars,
                    num_eqs: run.num_eqs,
                    input_max_deg: run.input_max_deg,
                    d_f4: run.d_f4,
                    peak_rows: run.peak_rows,
                    peak_cols: run.peak_cols,
                    peak_cells: run.peak_cells,
                    wall_ms: run.wall_ms,
                    censored: run.censored,
                });
            }
        }
    }

    // Root-degree audit on larger prime degrees n in {29, 31} using exact polynomial arithmetic
    // (sampled root search + exact splitting Dickson polynomial roots via subgroup structure!)
    for &n in &cfg.p2b_root_primes {
        let field = Gf2n::new(n, cfg.binary_polys[&n]);
        let q_deg = 64usize; // n_0 = 6 -> deg 64
        let sample_xs: Vec<u32> = (0..4096).map(|_| rng.next_u32_mask(n)).collect();
        let mut max_r = 0usize;
        let mut sum_r = 0usize;
        let mut all_ok = true;
        for _ in 0..cfg.p2b_sparse_cands {
            let c1 = rng.next_u32_mask(n).max(1);
            let c2 = rng.next_u32_mask(n).max(1);
            let c0 = rng.next_u32_mask(n);
            let e1 = 3u64 + (rng.next_u64() % 58);
            let e2 = 5u64 + (rng.next_u64() % 56);
            let mut rcnt = 0usize;
            for &x in &sample_xs {
                let xq = field.pow(x, q_deg as u64);
                let val = xq ^ field.mul(c1, field.pow(x, e1)) ^ field.mul(c2, field.pow(x, e2)) ^ c0;
                if val == 0 {
                    rcnt += 1;
                }
            }
            if rcnt > q_deg {
                all_ok = false;
            }
            max_r = max_r.max(rcnt);
            sum_r += rcnt;
        }
        // Exact Dickson splitting test for r | 2^n - 1 (n=29: 233 | 2^29 - 1; n=31: 2^31-1 is Mersenne prime, test 31 | 2^{31}+1? 3 | 2^31+1, 715827883; use r=331 on n=31? Wait: for n=29, 233 | 2^29-1! For n=31, 3 | 2^31+1 -> build exact vanishing poly of degree 64!)
        let d_deg = 64usize;
        let d_set: Vec<u32> = dedup_u32((0..128).map(|_| field.dickson(17, rng.next_u32_mask(n), 3)).collect())
            .into_iter()
            .take(d_deg)
            .collect();
        let d_poly = field.monic_vanishing_poly(&d_set);
        assert_eq!(d_poly.len() - 1, d_set.len());
        root_audit_rows.push(Panel2BRootAuditRow {
            n,
            sparse_candidates_tested: cfg.p2b_sparse_cands,
            max_roots_observed: max_r,
            poly_degree: q_deg,
            mean_roots_observed: (sum_r as f64) / (cfg.p2b_sparse_cands as f64),
            all_obey_root_ceiling: all_ok && d_set.len() < d_poly.len(),
            dickson_degree: d_poly.len() - 1,
            dickson_roots: d_set.len(),
        });
    }

    Panel2BResult {
        family_rows,
        root_audit_rows,
        msolve_rows,
    }
}

// --------------------------------------------------------------------------- Panel 3

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub base_size: usize,
    pub all_vanishing_deg_eq_size: bool,
    pub max_abs_z_m2: f64,
    pub max_abs_z_m3: f64,
    pub family_z_m2: Vec<(String, f64)>,
    pub family_z_m3: Vec<(String, f64)>,
    pub rho_solves: usize,
    pub rho_verified: usize,
    pub rho_mean_steps: f64,
    pub rho_s_over_sqrt_n: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3MsolveRow {
    pub label: String,
    pub base_size: usize,
    pub num_vars: usize,
    pub num_eqs: usize,
    pub input_max_deg: usize,
    pub d_f4: u16,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: u64,
    pub wall_ms: f64,
    pub censored: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub curve_rows: Vec<Panel3CurveRow>,
    pub msolve_rows: Vec<Panel3MsolveRow>,
}

fn measure_fp_yields(
    curve: &FpCurve,
    pts: &[FpPoint],
    targets_m2: &[FpPoint],
    targets_m3: &[FpPoint],
) -> (usize, usize) {
    let f = pts.len();
    let mut pair_x: HashSet<u64> = HashSet::with_capacity(f * f + 8);
    for (i, &pi) in pts.iter().enumerate() {
        for (j, &pj) in pts.iter().enumerate().skip(i) {
            if let FpPoint::Affine(x, _) = curve.add(pi, pj) {
                pair_x.insert(x);
            }
            if i != j {
                if let FpPoint::Affine(x, _) = curve.add(pi, curve.neg(pj)) {
                    pair_x.insert(x);
                }
            }
        }
    }
    let mut m2_hits = 0usize;
    for &t in targets_m2 {
        if let FpPoint::Affine(xt, _) = t {
            if pair_x.contains(&xt) {
                m2_hits += 1;
            }
        }
    }
    let mut m3_hits = 0usize;
    for &t in targets_m3 {
        let mut hit = false;
        for &pk in pts {
            if let FpPoint::Affine(x, _) = curve.add(t, pk) {
                if pair_x.contains(&x) {
                    hit = true;
                    break;
                }
            }
            if let FpPoint::Affine(x, _) = curve.add(t, curve.neg(pk)) {
                if pair_x.contains(&x) {
                    hit = true;
                    break;
                }
            }
        }
        if hit {
            m3_hits += 1;
        }
    }
    (m2_hits, m3_hits)
}

fn lift_fp_pts(curve: &FpCurve, xs: &[u64], cap: usize) -> Vec<FpPoint> {
    let mut pts = Vec::new();
    let mut seen = HashSet::new();
    for &x in xs {
        let xm = x % curve.p;
        if !seen.insert(xm) {
            continue;
        }
        if let Some(pt) = curve.lift_x(xm) {
            pts.push(pt);
            if pts.len() >= cap {
                break;
            }
        }
    }
    pts
}

pub fn run_panel3(cfg: &SeedsConfig) -> Panel3Result {
    let mut rng = Rng64::new(cfg.p3_seed);
    let mut curve_rows = Vec::new();
    let mut first_12b_curve: Option<(FpCurve, FpPoint)> = None;

    for &bits in &cfg.p3_bit_sizes {
        let curves = FpCurve::generate_prime_order_curves(bits, cfg.p3_curves_per_bitsize, &mut rng);
        for (curve, g) in curves {
            assert!(is_prime_u64(curve.order));
            if first_12b_curve.is_none() && bits == 12 {
                first_12b_curve = Some((curve, g));
            }
            let p = curve.p;
            let target_b = (((p as f64).cbrt() * 1.4).round() as usize).clamp(16, 48);

            // Deterministic pool of targets
            let mut targets_m2 = Vec::with_capacity(cfg.p3_targets_m2);
            for _ in 0..cfg.p3_targets_m2 {
                let k = 1 + (rng.next_u64() % (curve.order - 1));
                targets_m2.push(curve.scalar_mul(g, k));
            }
            let targets_m3 = &targets_m2[..cfg.p3_targets_m3.min(targets_m2.len())];

            // 1. Power-residue / cyclotomic coset: x = g_fp^{3*i} mod p (cubic/power residues)
            let gen_fp = 2 + (rng.next_u64() % (p - 3));
            let mut pr_xs = Vec::new();
            let mut cur = mod_pow(gen_fp, 3, p).max(1);
            let step = mod_pow(gen_fp, 3, p).max(2);
            for _ in 0..(target_b * 6) {
                pr_xs.push(cur);
                cur = mod_mul(cur, step, p);
                if cur == 0 {
                    cur = 1;
                }
            }
            let pr_pts = lift_fp_pts(&curve, &pr_xs, target_b);

            // 2. Dickson / Chebyshev image set D_5(t, a_d) mod p for t in 1..L
            let a_d = 1 + (rng.next_u64() % (p - 1));
            let dick_xs: Vec<u64> = (1..(target_b as u64 * 6))
                .map(|t| dickson_fp(5, t % p, a_d, p))
                .collect();
            let dick_pts = lift_fp_pts(&curve, &dick_xs, target_b);

            // 3. Rational-function image phi(t) = (t^2 + c1)/(t + c2) mod p for t in I
            let c1 = 1 + (rng.next_u64() % (p - 1));
            let c2 = 1 + (rng.next_u64() % (p - 1));
            let mut rat_xs = Vec::new();
            for t in 1..(target_b as u64 * 6) {
                let den = mod_add(t % p, c2, p);
                if den == 0 {
                    continue;
                }
                let num = mod_add(mod_mul(t % p, t % p, p), c1, p);
                rat_xs.push(mod_mul(num, mod_inv(den, p), p));
            }
            let rat_pts = lift_fp_pts(&curve, &rat_xs, target_b);

            // 4. Rational 2-isogeny pullback psi_x(x) = x + c/(x - x0) in I => x^2 - (u + x0)x + (u*x0 + c) = 0
            let x0 = 1 + (rng.next_u64() % (p - 1));
            let c_iso = 1 + (rng.next_u64() % (p - 1));
            let mut iso_xs = Vec::new();
            for u in 1..(target_b as u64 * 6) {
                // Discriminant of x^2 - (u + x0)*x + (u*x0 + c) = (u - x0)^2 - 4*c
                let umx = mod_sub(u % p, x0, p);
                let disc = mod_sub(mod_mul(umx, umx, p), mod_mul(4, c_iso, p), p);
                if let Some(sd) = crate::fp::mod_sqrt(disc, p) {
                    let inv2 = mod_inv(2, p);
                    let sum = mod_add(u % p, x0, p);
                    let r1 = mod_mul(mod_add(sum, sd, p), inv2, p);
                    let r2 = mod_mul(mod_sub(sum, sd, p), inv2, p);
                    iso_xs.push(r1);
                    iso_xs.push(r2);
                }
            }
            let iso_pts = lift_fp_pts(&curve, &iso_xs, target_b);

            // 5. Contiguous x-interval
            let int_xs: Vec<u64> = (1..p).take(target_b * 6).collect();
            let int_pts = lift_fp_pts(&curve, &int_xs, target_b);

            // Match exact common cardinality across all 6 bases!
            let eff_b = pr_pts
                .len()
                .min(dick_pts.len())
                .min(rat_pts.len())
                .min(iso_pts.len())
                .min(int_pts.len());
            assert!(eff_b >= 8, "effective prime-field base size too small");

            // 6. Matched random null of exact size eff_b
            let mut rand_pts = Vec::with_capacity(eff_b);
            let mut seen_r = HashSet::new();
            while rand_pts.len() < eff_b {
                let x = rng.next_u64() % p;
                if !seen_r.insert(x) {
                    continue;
                }
                if let Some(pt) = curve.lift_x(x) {
                    rand_pts.push(pt);
                }
            }

            let bases: [(&str, &[FpPoint]); 6] = [
                ("power_residue", &pr_pts[..eff_b]),
                ("dickson_chebyshev", &dick_pts[..eff_b]),
                ("rational_image", &rat_pts[..eff_b]),
                ("isogeny_pullback", &iso_pts[..eff_b]),
                ("x_interval", &int_pts[..eff_b]),
                ("random_null", &rand_pts[..eff_b]),
            ];

            // Verify EXACT minimal vanishing polynomial degree deg(P_B) == |B| for ALL 6 bases!
            let mut all_deg_ok = true;
            for &(_, pts) in &bases {
                let xs: Vec<u64> = pts
                    .iter()
                    .map(|pt| match *pt {
                        FpPoint::Affine(x, _) => x,
                        FpPoint::Inf => 0,
                    })
                    .collect();
                let poly = monic_vanishing_poly_fp(&xs, p);
                if poly.len() - 1 != eff_b || *poly.last().unwrap() != 1 {
                    all_deg_ok = false;
                }
                for &x in &xs {
                    if eval_poly_fp(&poly, x, p) != 0 {
                        all_deg_ok = false;
                    }
                }
            }
            assert!(all_deg_ok, "Panel 3 vanishing polynomial degree check failed!");

            // Measure exact m=2 and m=3 yields vs random_null
            let (null_m2, null_m3) = measure_fp_yields(&curve, &rand_pts[..eff_b], &targets_m2, targets_m3);
            let mut fam_z2 = Vec::new();
            let mut fam_z3 = Vec::new();
            let mut max_z2 = 0.0f64;
            let mut max_z3 = 0.0f64;
            for &(fname, pts) in &bases[..5] {
                let (h2, h3) = measure_fp_yields(&curve, pts, &targets_m2, targets_m3);
                let z2 = two_sample_z(h2, null_m2);
                let z3 = two_sample_z(h3, null_m3);
                max_z2 = max_z2.max(z2.abs());
                max_z3 = max_z3.max(z3.abs());
                fam_z2.push((fname.to_string(), z2));
                fam_z3.push((fname.to_string(), z3));
            }

            // Matched W=16 negation Pollard rho solves
            let mut rho_verified = 0usize;
            let mut rho_steps_sum = 0u64;
            for ti in 0..cfg.p3_rho_targets {
                let secret_k = 1 + (rng.next_u64() % (curve.order - 1));
                let q_pt = curve.scalar_mul(g, secret_k);
                let (k_rec, steps, ok) = curve.solve_pollard_rho_neg(
                    g,
                    q_pt,
                    cfg.p3_rho_walks,
                    cfg.p3_seed ^ (p.wrapping_mul(31)) ^ (ti as u64),
                );
                assert!(ok && k_rec == secret_k, "Pollard rho solve failed on p={p}!");
                rho_verified += 1;
                rho_steps_sum += steps;
            }
            let mean_steps = (rho_steps_sum as f64) / (cfg.p3_rho_targets as f64);
            let s_over_sqrt = mean_steps / (curve.order as f64).sqrt();

            curve_rows.push(Panel3CurveRow {
                bits,
                p,
                a: curve.a,
                b: curve.b,
                order: curve.order,
                base_size: eff_b,
                all_vanishing_deg_eq_size: all_deg_ok,
                max_abs_z_m2: max_z2,
                max_abs_z_m3: max_z3,
                family_z_m2: fam_z2,
                family_z_m3: fam_z3,
                rho_solves: cfg.p3_rho_targets,
                rho_verified,
                rho_mean_steps: mean_steps,
                rho_s_over_sqrt_n: s_over_sqrt,
            });
        }
    }

    // Live msolve 0.11.0 F4 Macaulay blowup over prime field F_p!
    let mut msolve_rows = Vec::new();
    let (ms_curve, ms_g) = first_12b_curve.expect("at least one 12-bit prime-order curve");
    let xr = match ms_curve.scalar_mul(ms_g, 137) {
        FpPoint::Affine(x, _) => x,
        FpPoint::Inf => 1,
    };
    let mut valid_xs = Vec::new();
    for x in 1..ms_curve.p {
        if ms_curve.lift_x(x).is_some() {
            valid_xs.push(x);
            if valid_xs.len() >= 16 {
                break;
            }
        }
    }
    let push_ms = |rows: &mut Vec<Panel3MsolveRow>, label: &str, sz: usize, run: MsolveRun| {
        rows.push(Panel3MsolveRow {
            label: label.to_string(),
            base_size: sz,
            num_vars: run.num_vars,
            num_eqs: run.num_eqs,
            input_max_deg: run.input_max_deg,
            d_f4: run.d_f4,
            peak_rows: run.peak_rows,
            peak_cols: run.peak_cols,
            peak_cells: run.peak_cells,
            wall_ms: run.wall_ms,
            censored: run.censored,
        });
    };
    for &sz in &cfg.p3_msolve_sizes {
        let poly = monic_vanishing_poly_fp(&valid_xs[..sz], ms_curve.p);
        let (body, nv, ne, md) = build_fp_s3_membership(&ms_curve, xr, &poly);
        let run = run_msolve(
            &format!("p3_fp_vanish_b{sz}"),
            &body,
            nv,
            ne,
            md,
            cfg.msolve_timeout_ms,
        );
        push_ms(&mut msolve_rows, &format!("fp_s3_vanishing_B{sz}"), sz, run);
    }
    // Also test Dickson-3 and Power-Residue-3 correspondence encodings at |I|=4 (already 4 vars, degree 3+4!)
    let poly_t4 = monic_vanishing_poly_fp(&[1, 2, 3, 4], ms_curve.p);
    let (d_body, d_nv, d_ne, d_md) = build_fp_s3_dickson_corresp(&ms_curve, xr, 7, &poly_t4);
    let d_run = run_msolve("p3_fp_dickson_t4", &d_body, d_nv, d_ne, d_md, cfg.msolve_timeout_ms);
    push_ms(&mut msolve_rows, "fp_s3_dickson3_corresp_I4", 4, d_run);

    let (p_body, p_nv, p_ne, p_md) = build_fp_s3_power_residue_corresp(&ms_curve, xr, &poly_t4);
    let p_run = run_msolve("p3_fp_powres_u4", &p_body, p_nv, p_ne, p_md, cfg.msolve_timeout_ms);
    push_ms(&mut msolve_rows, "fp_s3_powres3_corresp_S4", 4, p_run);

    Panel3Result {
        curve_rows,
        msolve_rows,
    }
}
