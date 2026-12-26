#![forbid(unsafe_code)]

use crate::ec::{
    add_mod, find_smart_lift_delta, generate_anomalous_and_twin, generate_curve, inv_mod,
    legendre, mul_mod, smart_padic_log, sub_mod, Curve, JacPoint, Point,
};
use crate::prng::{SeedManifest, SplitMix64};
use std::collections::HashMap;

/// Exact Newton divided-difference interpolating polynomial degree over F_p
/// for distinct pairs (x_i, y_i) mod p.
pub fn newton_interp_degree_fp(xs: &[u64], ys: &[u64], p: u64) -> usize {
    let d = xs.len();
    if d <= 1 {
        return 0;
    }
    let mut dd = ys.iter().map(|&y| y % p).collect::<Vec<u64>>();
    let mut max_deg = 0usize;
    if dd[0] != 0 {
        max_deg = 0;
    }
    for j in 1..d {
        for i in (j..d).rev() {
            let num = sub_mod(dd[i], dd[i - 1], p);
            let den = sub_mod(xs[i], xs[i - j], p);
            let inv = inv_mod(den, p).expect("distinct x in Newton interpolation");
            dd[i] = mul_mod(num, inv, p);
        }
        if dd[j] != 0 {
            max_deg = j;
        }
    }
    max_deg
}

/// Exact Berlekamp-Massey minimal linear recurrence length over F_q (q prime).
pub fn berlekamp_massey_fq(seq: &[u64], q: u64) -> usize {
    let n = seq.len();
    let mut c = vec![0u64; n + 1];
    let mut b = vec![0u64; n + 1];
    c[0] = 1;
    b[0] = 1;
    let mut l = 0usize;
    let mut m = 1usize;
    let mut bb = 1u64;

    for i in 0..n {
        let mut d = seq[i] % q;
        for j in 1..=l {
            d = add_mod(d, mul_mod(c[j], seq[i - j], q), q);
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let coef = mul_mod(d, inv_mod(bb, q).unwrap(), q);
            for j in 0..=(n - m) {
                if b[j] != 0 {
                    c[j + m] = sub_mod(c[j + m], mul_mod(coef, b[j], q), q);
                }
            }
            if 2 * l <= i {
                l = i + 1 - l;
                b = t;
                bb = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    l
}

/// Empirical nibble (4-bit symbol) Shannon entropy ratio relative to uniform 4 bits/symbol
/// across the concatenated table entries (v, k_v) packed to exact bit width.
pub fn empirical_entropy_ratio(entries: &[(u64, u64)], bits: u32) -> f64 {
    let mut counts = [0u64; 16];
    let mut total = 0u64;
    let nibbles = (bits as usize / 4).max(1);
    for &(_, k) in entries {
        for sh in 0..nibbles {
            let sym = ((k >> (4 * sh)) & 0xF) as usize;
            counts[sym] += 1;
            total += 1;
        }
    }
    if total == 0 {
        return 0.0;
    }
    let tf = total as f64;
    let mut h = 0.0;
    for &c in &counts {
        if c > 0 {
            let pr = (c as f64) / tf;
            h -= pr * pr.log2();
        }
    }
    h / 4.0
}

/// Check C3 (affine in polylog-computable coordinate function lambda in {x, x^2, y, x/y, lambda_anom}):
/// Returns Some((words_used, lambda_name)) if exact k_v = a * lambda(v) + b mod N holds for ALL v in V.
fn check_c3_affine_library(
    curve: &Curve,
    pts_k: &[(Point, u64)],
    smart_delta: Option<u64>,
) -> Option<(usize, &'static str)> {
    let n = curve.order;
    let p = curve.p;
    if pts_k.len() < 3 {
        return None;
    }

    let names: [&'static str; 5] = ["x", "x_sq", "y", "x_div_y", "smart_padic_log"];
    for (idx, &name) in names.iter().enumerate() {
        if idx == 4 && smart_delta.is_none() {
            continue;
        }
        let mut lams = Vec::with_capacity(pts_k.len());
        let mut ok_eval = true;
        for &(pt, _) in pts_k {
            let (x, y) = match pt {
                Point::Affine(x, y) => (x, y),
                Point::Inf => {
                    ok_eval = false;
                    break;
                }
            };
            let val = match idx {
                0 => x % n,
                1 => mul_mod(x, x, p) % n,
                2 => y % n,
                3 => {
                    if let Some(iy) = inv_mod(y, p) {
                        mul_mod(x, iy, p) % n
                    } else {
                        ok_eval = false;
                        break;
                    }
                }
                4 => match smart_padic_log(curve, pt, smart_delta.unwrap()) {
                    Some(v) => v % n,
                    None => {
                        ok_eval = false;
                        break;
                    }
                },
                _ => unreachable!(),
            };
            lams.push(val);
        }
        if !ok_eval {
            continue;
        }

        // First test exact homogeneous linear k_v = a * lambda(v) mod N (1 scalar word!)
        if lams[0] != 0 {
            if let Some(inv_l0) = inv_mod(lams[0], n) {
                let a = mul_mod(pts_k[0].1 % n, inv_l0, n);
                if pts_k
                    .iter()
                    .zip(lams.iter())
                    .all(|(&(_, k), &lv)| mul_mod(a, lv, n) == k % n)
                {
                    return Some((1, name));
                }
            }
        }
        // Next test affine k_v = a * lambda(v) + b mod N (2 scalar words)
        let mut pair_idx = None;
        for j in 1..lams.len() {
            if lams[j] != lams[0] {
                pair_idx = Some(j);
                break;
            }
        }
        if let Some(j) = pair_idx {
            let dl = sub_mod(lams[j], lams[0], n);
            let dk = sub_mod(pts_k[j].1 % n, pts_k[0].1 % n, n);
            if let Some(inv_dl) = inv_mod(dl, n) {
                let a = mul_mod(dk, inv_dl, n);
                let b = sub_mod(pts_k[0].1 % n, mul_mod(a, lams[0], n), n);
                if pts_k
                    .iter()
                    .zip(lams.iter())
                    .all(|(&(_, k), &lv)| add_mod(mul_mod(a, lv, n), b, n) == k % n)
                {
                    return Some((2, name));
                }
            }
        }
    }
    None
}

fn gamma_words(s_words: f64, d: usize) -> f64 {
    let df = (d.max(2)) as f64;
    1.0 - s_words.max(1.0).ln() / df.ln()
}

#[derive(Clone, Debug)]
pub struct AdviceCellRow {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub curve_type: String,
    pub design: String,
    pub theta: f64,
    pub d_size: usize,
    pub c1_poly_deg: usize,
    pub gamma_c1: f64,
    pub c2_bm_len: usize,
    pub gamma_c2: f64,
    pub c3_matched: String,
    pub gamma_c3: f64,
    pub c4_entropy_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct DpTradeoffRow {
    pub bits: u32,
    pub order: u64,
    pub stride_m: usize,
    pub s_raw: usize,
    pub s_comp: usize,
    pub targets: usize,
    pub verified: usize,
    pub mean_t_online: f64,
    pub mean_t_decomp: f64,
    pub mean_t_total: f64,
    pub st2_over_n_charged: f64,
    pub st2_over_n_thinned: f64,
}

#[derive(Clone, Debug)]
pub struct Secp256k1Row {
    pub log2_s: u32,
    pub log2_t_generic: f64,
    pub log2_st2_cold_gamma0: f64,
    pub log2_st2_stride16_charged: f64,
    pub log2_st2_hyp_gamma010: f64,
    pub log2_st2_hyp_gamma025: f64,
    pub log2_st2_hyp_gamma050: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2BOutput {
    pub advice_cells: Vec<AdviceCellRow>,
    pub dp_rows: Vec<DpTradeoffRow>,
    pub secp256k1_rows: Vec<Secp256k1Row>,
    pub min_anom_gamma_c3: f64,
    pub max_ordinary_abs_gamma: f64,
    pub max_null1_abs_gamma: f64,
    pub max_null2_abs_gamma: f64,
    pub max_null3_abs_gamma: f64,
    pub min_ordinary_entropy_ratio: f64,
    pub total_dp_trials: usize,
    pub total_dp_verified: usize,
    pub min_st2_over_n_charged: f64,
    pub min_st2_over_n_thinned: f64,
    pub min_secp256k1_log2_st2_cold: f64,
}

/// Enumerate all points (k, Point) for k = 1..order-1 on small curve (b <= 18).
fn enumerate_points(curve: &Curve) -> Vec<(Point, u64)> {
    let n = curve.order as usize;
    let mut out = Vec::with_capacity(n - 1);
    let mut cur = Point::Inf;
    for k in 1..n {
        cur = curve.add(cur, curve.g);
        out.push((cur, k as u64));
    }
    out
}

/// Build structured subset V of size D (distinct x-coordinates with canonical point (x, y) & its exact k)
fn select_subset_v(
    all_pts: &[(Point, u64)],
    design: &str,
    d: usize,
    p: u64,
    rng: &mut SplitMix64,
) -> Vec<(Point, u64)> {
    // Keep one representative per x-coordinate (smallest y or first occurrence, canonical k < N)
    let mut by_x: HashMap<u64, (Point, u64)> = HashMap::with_capacity(all_pts.len() / 2 + 1);
    for &(pt, k) in all_pts {
        if let Point::Affine(x, y) = pt {
            let entry = by_x.entry(x).or_insert((pt, k));
            if let Point::Affine(_, ey) = entry.0 {
                if y < ey {
                    *entry = (pt, k);
                }
            }
        }
    }
    let mut uniq: Vec<(u64, Point, u64)> = by_x
        .into_iter()
        .map(|(x, (pt, k))| (x, pt, k))
        .collect();
    uniq.sort_by_key(|&(x, _, _)| x);

    let chosen: Vec<(Point, u64)> = match design {
        "V1_interval" => uniq
            .into_iter()
            .take(d)
            .map(|(_, pt, k)| (pt, k))
            .collect(),
        "V2_qr_coset" => uniq
            .into_iter()
            .filter(|&(x, _, _)| legendre(x, p) == 1)
            .take(d)
            .map(|(_, pt, k)| (pt, k))
            .collect(),
        _ => {
            rng.shuffle(&mut uniq);
            uniq.into_iter()
                .take(d)
                .map(|(_, pt, k)| (pt, k))
                .collect()
        }
    };
    chosen
}

fn eval_advice_cell(
    curve: &Curve,
    curve_type: &str,
    design: &str,
    theta: f64,
    subset: &[(Point, u64)],
    smart_delta: Option<u64>,
) -> AdviceCellRow {
    let d = subset.len();
    let xs: Vec<u64> = subset
        .iter()
        .map(|&(pt, _)| match pt {
            Point::Affine(x, _) => x,
            Point::Inf => 0,
        })
        .collect();
    let ks: Vec<u64> = subset.iter().map(|&(_, k)| k).collect();

    let deg = newton_interp_degree_fp(&xs, &ks, curve.p);
    let c1_words = (deg + 1).min(d) as f64;
    let gamma_c1 = gamma_words(c1_words, d);

    let bm_len = berlekamp_massey_fq(&ks, curve.order);
    let c2_words = (2 * bm_len).min(d) as f64;
    let gamma_c2 = gamma_words(c2_words, d);

    let (c3_matched, gamma_c3) = match check_c3_affine_library(curve, subset, smart_delta) {
        Some((words, name)) => (name.to_string(), gamma_words(words as f64, d)),
        None => ("none".to_string(), 0.0),
    };

    let pairs: Vec<(u64, u64)> = xs.iter().copied().zip(ks.iter().copied()).collect();
    let c4_ent = empirical_entropy_ratio(&pairs, curve.bits);

    AdviceCellRow {
        bits: curve.bits,
        p: curve.p,
        order: curve.order,
        curve_type: curve_type.to_string(),
        design: design.to_string(),
        theta,
        d_size: d,
        c1_poly_deg: deg,
        gamma_c1,
        c2_bm_len: bm_len,
        gamma_c2,
        c3_matched,
        gamma_c3,
        c4_entropy_ratio: c4_ent,
    }
}

/// Live E2E Distinguished-Point (DP) advice table & online solve under checkpoint-stride decompression.
fn run_dp_e2e_for_curve(
    curve: &Curve,
    strides: &[usize],
    targets_per_cell: usize,
    rng: &mut SplitMix64,
) -> Vec<DpTradeoffRow> {
    let n = curve.order;
    let b = curve.bits;
    // Choose S_raw ~ 2^{(b/2) - 3} and DP probability 2^{-dp_bits} so L_chain ~ sqrt(N / S_raw)
    // and S_raw * L_chain^2 ~ N (on the exact Corrigan-Gibbs-Kogan frontier!).
    let s_raw: usize = match b {
        20 => 128,
        22 => 256,
        24 => 512,
        26 => 1024,
        _ => 2048,
    };
    let dp_bits: u32 = ((b - (s_raw.trailing_zeros())) / 2).max(4);
    let dp_mask: u64 = (1u64 << dp_bits) - 1;
    let l_chain_expected: u64 = 1u64 << dp_bits;
    let max_chain_len: u64 = l_chain_expected * 12;

    // Deterministic r-adding walk table of width 16: R -> R + [step_a[i]]G
    const W: usize = 16;
    let mut step_a = [0u64; W];
    let mut step_pt = [(0u64, 0u64); W];
    for i in 0..W {
        let a = 1 + rng.next_range(n - 1);
        step_a[i] = a;
        if let Point::Affine(x, y) = curve.scalar_mul(a, curve.g) {
            step_pt[i] = (x, y);
        }
    }

    // Walk helper: start from affine point `start` with scalar offset `a0`, walk until DP (x & dp_mask == 0)
    // Returns Some((dp_x, dp_y, acc_a, steps))
    let walk_to_dp = |start: Point, a0: u64| -> Option<(u64, u64, u64, u64)> {
        let mut cur = start;
        let mut acc = a0;
        for step in 1..=max_chain_len {
            let x = match cur {
                Point::Affine(xv, _) => xv,
                Point::Inf => return None,
            };
            let idx = (x as usize) % W;
            let (sx, sy) = step_pt[idx];
            let jnext = curve.jac_add_mixed(JacPoint::from_affine(cur), sx, sy);
            cur = curve.jac_to_affine(jnext);
            acc = add_mod(acc, step_a[idx], n);
            if let Point::Affine(nx, ny) = cur {
                if (nx & dp_mask) == 0 {
                    return Some((nx, ny, acc, step));
                }
            }
        }
        None
    };

    // Offline preprocessing: generate S_raw distinct DP chains from known scalar starts
    let mut dp_table: HashMap<u64, (u64, u64, usize)> = HashMap::with_capacity(s_raw * 2);
    let mut chain_len_sum = 0u64;
    let mut generated = 0usize;
    while generated < s_raw {
        let a0 = 1 + rng.next_range(n - 1);
        let p0 = curve.scalar_mul(a0, curve.g);
        if let Some((dpx, dpy, acc, steps)) = walk_to_dp(p0, a0) {
            if let std::collections::hash_map::Entry::Vacant(e) = dp_table.entry(dpx) {
                e.insert((dpy, acc, generated));
                chain_len_sum += steps;
                generated += 1;
            }
        }
    }
    let avg_chain_len = (chain_len_sum as f64) / (s_raw as f64);

    // Pre-draw targets (same targets evaluated across all strides for paired comparison)
    let mut targets = Vec::with_capacity(targets_per_cell);
    for _ in 0..targets_per_cell {
        let k = 1 + rng.next_range(n - 1);
        let q = curve.scalar_mul(k, curve.g);
        targets.push((k, q));
    }

    let mut rows = Vec::new();
    for &stride_m in strides {
        let s_comp = (s_raw / stride_m).max(1);
        // Regime A (Charged Decompression): keep S_comp = S_raw / m checkpoints;
        // every online DP hit (or miss) must regenerate the (m - 1) omitted entries in its stride block
        // at exact cost (m - 1) * avg_chain_len group ops per DP check!
        let mut online_sum = 0.0f64;
        let mut decomp_sum = 0.0f64;
        let mut ver_a = 0usize;

        for &(secret_k, q_pt) in &targets {
            let mut ops_online = 0u64;
            let mut dp_checks = 0u64;
            let mut solved = false;
            for _attempt in 0..4000 {
                let r = 1 + rng.next_range(n - 1);
                let start = curve.add(q_pt, curve.scalar_mul(r, curve.g));
                if let Some((dpx, dpy, acc, steps)) = walk_to_dp(start, r) {
                    ops_online += steps;
                    dp_checks += 1;
                    if let Some(&(ty, t_acc, _idx)) = dp_table.get(&dpx) {
                        // Either Q + [acc]G = [t_acc]G  (same y)  or  -(Q + [acc]G) = [t_acc]G (neg y)
                        let cand = if dpy == ty {
                            sub_mod(t_acc, acc, n)
                        } else {
                            sub_mod(n - t_acc, acc, n)
                        };
                        if curve.scalar_mul(cand, curve.g) == q_pt && cand == secret_k {
                            solved = true;
                            break;
                        }
                    }
                }
            }
            if solved {
                ver_a += 1;
            }
            // Exact decompression cost: regenerating the (m - 1) omitted DP endpoints per bucket lookup
            // (at m = 1, T_decomp = 0; at m > 1, each stride bucket requires regenerating m - 1 chains!)
            let t_decomp = if stride_m > 1 {
                (dp_checks as f64) * ((stride_m - 1) as f64) * avg_chain_len
            } else {
                0.0
            };
            online_sum += ops_online as f64;
            decomp_sum += t_decomp;
        }

        // Regime B (Direct thinned table, T_decomp = 0): only look up against the S_comp retained entries
        let mut thin_online_sum = 0.0f64;
        for &(secret_k, q_pt) in &targets {
            let mut ops_thin = 0u64;
            for _attempt in 0..16000 {
                let r = 1 + rng.next_range(n - 1);
                let start = curve.add(q_pt, curve.scalar_mul(r, curve.g));
                if let Some((dpx, dpy, acc, steps)) = walk_to_dp(start, r) {
                    ops_thin += steps;
                    if let Some(&(ty, t_acc, idx)) = dp_table.get(&dpx) {
                        if idx % stride_m == 0 {
                            let cand = if dpy == ty {
                                sub_mod(t_acc, acc, n)
                            } else {
                                sub_mod(n - t_acc, acc, n)
                            };
                            if curve.scalar_mul(cand, curve.g) == q_pt && cand == secret_k {
                                break;
                            }
                        }
                    }
                }
            }
            thin_online_sum += ops_thin as f64;
        }

        let mean_on = online_sum / (targets_per_cell as f64);
        let mean_dec = decomp_sum / (targets_per_cell as f64);
        let mean_tot = mean_on + mean_dec;
        let mean_thin = thin_online_sum / (targets_per_cell as f64);

        let st2_charged = (s_comp as f64) * mean_tot * mean_tot / (n as f64);
        let st2_thinned = (s_comp as f64) * mean_thin * mean_thin / (n as f64);

        rows.push(DpTradeoffRow {
            bits: b,
            order: n,
            stride_m,
            s_raw,
            s_comp,
            targets: targets_per_cell,
            verified: ver_a,
            mean_t_online: mean_on,
            mean_t_decomp: mean_dec,
            mean_t_total: mean_tot,
            st2_over_n_charged: st2_charged,
            st2_over_n_thinned: st2_thinned,
        });
    }
    rows
}

pub fn run_panel2b(manifest: &SeedManifest) -> Panel2BOutput {
    let mut rng_adv = manifest.stream("panel2b_advice_curves");
    let mut rng_null = manifest.stream("panel2b_advice_nulls");
    let mut rng_dp_c = manifest.stream("panel2b_dp_curves");
    let mut rng_dp_w = manifest.stream("panel2b_dp_walks");

    // Part 1: 12..18b Exhaustive gamma_C(V) audit (T1 ordinary, T2 anomalous, NULL-1 twin, NULL-2 shuffle, NULL-3 random V)
    let mut advice_cells = Vec::new();
    for &b in &manifest.p2b_advice_bits {
        let (anom, twin) = generate_anomalous_and_twin(b, &mut rng_adv);
        let ord = generate_curve(b, "generic", &mut rng_adv);
        let smart_delta = find_smart_lift_delta(&anom)
            .expect("anomalous curve must admit non-canonical Z/p^2 lift");

        let anom_pts = enumerate_points(&anom);
        let twin_pts = enumerate_points(&twin);
        let ord_pts = enumerate_points(&ord);

        for &theta in &manifest.p2b_advice_thetas {
            let d_anom = ((anom.order as f64).powf(theta).round() as usize).max(8);
            let d_twin = ((twin.order as f64).powf(theta).round() as usize).max(8);
            let d_ord = ((ord.order as f64).powf(theta).round() as usize).max(8);

            // T2: Anomalous positive control on V1_interval
            let v_anom = select_subset_v(&anom_pts, "V1_interval", d_anom, anom.p, &mut rng_null);
            advice_cells.push(eval_advice_cell(
                &anom,
                "T2_anomalous",
                "V1_interval",
                theta,
                &v_anom,
                Some(smart_delta),
            ));

            // NULL-1: Non-anomalous prime-order twin over the SAME prime p
            let v_twin = select_subset_v(&twin_pts, "V1_interval", d_twin, twin.p, &mut rng_null);
            advice_cells.push(eval_advice_cell(
                &twin,
                "NULL1_same_prime_twin",
                "V1_interval",
                theta,
                &v_twin,
                None,
            ));

            // T1: Ordinary prime-order curve on V1_interval and V2_qr_coset
            for design in ["V1_interval", "V2_qr_coset"] {
                let v_ord = select_subset_v(&ord_pts, design, d_ord, ord.p, &mut rng_null);
                advice_cells.push(eval_advice_cell(
                    &ord,
                    "T1_ordinary",
                    design,
                    theta,
                    &v_ord,
                    None,
                ));
            }

            // NULL-2: Matched-marginal shuffle of T1 V1_interval
            let v_ord_v1 = select_subset_v(&ord_pts, "V1_interval", d_ord, ord.p, &mut rng_null);
            let mut shuf_ks: Vec<u64> = v_ord_v1.iter().map(|&(_, k)| k).collect();
            rng_null.shuffle(&mut shuf_ks);
            let v_null2: Vec<(Point, u64)> = v_ord_v1
                .iter()
                .zip(shuf_ks.iter())
                .map(|(&(pt, _), &k)| (pt, k))
                .collect();
            advice_cells.push(eval_advice_cell(
                &ord,
                "NULL2_marginal_shuffle",
                "V1_interval",
                theta,
                &v_null2,
                None,
            ));

            // NULL-3: Random subset V3 on T1 ordinary curve
            let v_null3 = select_subset_v(&ord_pts, "V3_random", d_ord, ord.p, &mut rng_null);
            advice_cells.push(eval_advice_cell(
                &ord,
                "NULL3_random_subset",
                "V3_random",
                theta,
                &v_null3,
                None,
            ));
        }
    }

    // Part 2: Live 20..28b E2E DP-table solves under checkpoint-stride decompression
    let mut dp_rows = Vec::new();
    for &b in &manifest.p2b_dp_bits {
        let curve = generate_curve(b, "generic", &mut rng_dp_c);
        let mut rows = run_dp_e2e_for_curve(
            &curve,
            &manifest.p2b_dp_strides,
            manifest.p2b_dp_targets,
            &mut rng_dp_w,
        );
        dp_rows.append(&mut rows);
    }

    // Part 3: Exact secp256k1 (256-bit) frontier cost model (IDEA-20260904-d84512)
    // In Corrigan-Gibbs-Kogan / Fiat-Naor: S*T^2 = N^{2 - theta*(1 + gamma)} for compressed-V DP,
    // or S*T^2 = N for generic DP chains (log2(T_generic) = (256 - log2(S)) / 2).
    // Under stride-m checkpoint compression (S_comp = S / m, T_decomp = m * T_generic):
    // S_comp * (T_online + T_decomp)^2 = (S / m) * ((1 + m) * T_generic)^2 = ((1+m)^2 / m) * N > m * N!
    let mut secp256k1_rows = Vec::new();
    for &log2_s in &manifest.p2b_secp_log2_s {
        let ls = log2_s as f64;
        let log2_t_gen = 0.5 * (256.0 - ls);
        let log2_st2_cold = ls + 2.0 * log2_t_gen; // exact 256.0
        let m = 16.0f64;
        let stride_factor = ((1.0 + m) * (1.0 + m)) / m;
        let log2_st2_stride16 = 256.0 + stride_factor.log2();

        // For compressed-DP with S = N^{theta*(1 - gamma)} => theta = (log2_s/256) / (1 - gamma)
        // clamped at theta <= 1: log2(S*T^2) = 256 * (2 - theta * (1 + gamma))
        let calc_hyp = |gamma: f64| -> f64 {
            let theta = ((ls / 256.0) / (1.0 - gamma)).min(1.0);
            256.0 * (2.0 - theta * (1.0 + gamma))
        };
        secp256k1_rows.push(Secp256k1Row {
            log2_s,
            log2_t_generic: log2_t_gen,
            log2_st2_cold_gamma0: log2_st2_cold,
            log2_st2_stride16_charged: log2_st2_stride16,
            log2_st2_hyp_gamma010: calc_hyp(0.10),
            log2_st2_hyp_gamma025: calc_hyp(0.25),
            log2_st2_hyp_gamma050: calc_hyp(0.50),
        });
    }

    let min_anom_gamma_c3 = advice_cells
        .iter()
        .filter(|r| r.curve_type == "T2_anomalous")
        .map(|r| r.gamma_c3)
        .fold(f64::INFINITY, f64::min);

    let max_abs_gamma_for = |ct: &str| -> f64 {
        advice_cells
            .iter()
            .filter(|r| r.curve_type == ct)
            .map(|r| r.gamma_c1.abs().max(r.gamma_c2.abs()).max(r.gamma_c3.abs()))
            .fold(0.0f64, f64::max)
    };

    let min_ordinary_entropy_ratio = advice_cells
        .iter()
        .filter(|r| r.curve_type == "T1_ordinary")
        .map(|r| r.c4_entropy_ratio)
        .fold(f64::INFINITY, f64::min);

    let total_dp_trials: usize = dp_rows.iter().map(|r| r.targets).sum();
    let total_dp_verified: usize = dp_rows.iter().map(|r| r.verified).sum();
    let min_st2_over_n_charged = dp_rows
        .iter()
        .map(|r| r.st2_over_n_charged)
        .fold(f64::INFINITY, f64::min);
    let min_st2_over_n_thinned = dp_rows
        .iter()
        .map(|r| r.st2_over_n_thinned)
        .fold(f64::INFINITY, f64::min);
    let min_secp256k1_log2_st2_cold = secp256k1_rows
        .iter()
        .map(|r| r.log2_st2_cold_gamma0)
        .fold(f64::INFINITY, f64::min);

    let max_ordinary_abs_gamma = max_abs_gamma_for("T1_ordinary");
    let max_null1_abs_gamma = max_abs_gamma_for("NULL1_same_prime_twin");
    let max_null2_abs_gamma = max_abs_gamma_for("NULL2_marginal_shuffle");
    let max_null3_abs_gamma = max_abs_gamma_for("NULL3_random_subset");

    Panel2BOutput {
        advice_cells,
        dp_rows,
        secp256k1_rows,
        min_anom_gamma_c3,
        max_ordinary_abs_gamma,
        max_null1_abs_gamma,
        max_null2_abs_gamma,
        max_null3_abs_gamma,
        min_ordinary_entropy_ratio,
        total_dp_trials,
        total_dp_verified,
        min_st2_over_n_charged,
        min_st2_over_n_thinned,
        min_secp256k1_log2_st2_cold,
    }
}
