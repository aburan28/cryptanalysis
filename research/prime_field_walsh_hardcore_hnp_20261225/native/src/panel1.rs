#![forbid(unsafe_code)]

use crate::ec::{generate_curve, legendre, mul_mod, primitive_root, Curve, JacPoint, Point};
use crate::prng::SeedManifest;

/// Exact in-place Fast Walsh-Hadamard Transform over F_2^b (exact i64 arithmetic).
pub fn fwht_inplace(a: &mut [i64]) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());
    let mut len = 1usize;
    while len < n {
        let step = len << 1;
        let mut i = 0usize;
        while i < n {
            for j in 0..len {
                let u = a[i + j];
                let v = a[i + j + len];
                a[i + j] = u + v;
                a[i + j + len] = u - v;
            }
            i += step;
        }
        len = step;
    }
}

/// Direct O(2^b) Walsh-Hadamard coefficient at mask `mask` for exact cross-check.
pub fn direct_wh_coeff(vals: &[i64], mask: usize) -> i64 {
    let mut acc = 0i64;
    for (x, &v) in vals.iter().enumerate() {
        if v != 0 {
            let sign = if ((x & mask).count_ones() & 1) == 1 {
                -1i64
            } else {
                1i64
            };
            acc += v * sign;
        }
    }
    acc
}

/// Exact in-place F_2 Fast Mobius Transform (Algebraic Normal Form) over F_2^b.
pub fn mobius_f2_inplace(a: &mut [u8]) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());
    let mut len = 1usize;
    while len < n {
        let step = len << 1;
        let mut i = 0usize;
        while i < n {
            for j in 0..len {
                a[i + j + len] ^= a[i + j];
            }
            i += step;
        }
        len = step;
    }
}

/// Exact F_2-ANF algebraic degree of a Boolean truth table `bits` of length 2^b.
pub fn anf_degree(bits: &[u8]) -> u32 {
    let mut tmp = bits.to_vec();
    mobius_f2_inplace(&mut tmp);
    let mut max_deg = 0u32;
    for (u, &c) in tmp.iter().enumerate() {
        if (c & 1) == 1 {
            let d = u.count_ones();
            if d > max_deg {
                max_deg = d;
            }
        }
    }
    max_deg
}

#[derive(Clone, Debug)]
pub struct SpectrumStats {
    pub active_m: usize,
    pub max_mask: usize,
    pub eps_max: f64,
    pub norm_max: f64,
    pub beta_hat: f64,
    pub w_eq1: f64,
    pub w_le2: f64,
    pub w_le3: f64,
    pub anf_deg: u32,
    pub parseval_diff: i128,
}

pub fn analyze_boolean_signal(
    vals: &[i64],
    bits: &[u8],
    order_n: u64,
) -> SpectrumStats {
    let n_dom = vals.len();
    let mut active_m = 0usize;
    for &v in vals {
        if v != 0 {
            active_m += 1;
        }
    }
    let mut spec = vals.to_vec();
    fwht_inplace(&mut spec);

    let mut parseval_sum: i128 = 0;
    let mut max_abs: i64 = 0;
    let mut max_mask: usize = 0;
    let mut e1: i128 = 0;
    let mut e2: i128 = 0;
    let mut e3: i128 = 0;
    for (a, &c) in spec.iter().enumerate() {
        let c2 = (c as i128) * (c as i128);
        parseval_sum += c2;
        if a == 0 {
            continue;
        }
        let ca = c.abs();
        if ca > max_abs {
            max_abs = ca;
            max_mask = a;
        }
        match a.count_ones() {
            1 => e1 += c2,
            2 => e2 += c2,
            3 => e3 += c2,
            _ => {}
        }
    }
    let expected_parseval: i128 = (n_dom as i128) * (active_m as i128);
    let parseval_diff = parseval_sum - expected_parseval;
    let denom = expected_parseval.max(1) as f64;
    let m_f = active_m.max(1) as f64;
    let eps_max = (max_abs as f64) / m_f;
    let norm_max = (max_abs as f64) / m_f.sqrt();
    let beta_hat = if eps_max > 0.0 {
        -(eps_max.ln()) / (order_n as f64).ln()
    } else {
        1.0
    };
    let anf_deg = anf_degree(bits);
    SpectrumStats {
        active_m,
        max_mask,
        eps_max,
        norm_max,
        beta_hat,
        w_eq1: (e1 as f64) / denom,
        w_le2: ((e1 + e2) as f64) / denom,
        w_le3: ((e1 + e2 + e3) as f64) / denom,
        anf_deg,
        parseval_diff,
    }
}

#[derive(Clone, Debug)]
pub struct PredicateCell {
    pub curve_idx: usize,
    pub family: String,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub alpha: f64,
    pub direction: String,
    pub predicate: String,
    pub stats: SpectrumStats,
    pub null_norm_mean: f64,
    pub z_norm: f64,
    pub z_w1: f64,
    pub z_w3: f64,
    pub null_anf_min: u32,
}

#[derive(Clone, Debug)]
pub struct PositiveControlRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub mul_eps_max: f64,
    pub mul_w1: f64,
    pub mul_anf_deg: u32,
    pub mul_z_norm: f64,
    pub quad_anf_deg: u32,
    pub quad_w_le2: f64,
}

#[derive(Clone, Debug)]
pub struct PlantedLinearRow {
    pub bits: u32,
    pub eps_target: f64,
    pub eps_measured: f64,
    pub recovered_exact_mask: bool,
    pub z_norm: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub total_curves: usize,
    pub total_cells: usize,
    pub max_fwht_crosscheck_diff: i64,
    pub max_parseval_diff: i128,
    pub cells: Vec<PredicateCell>,
    pub pos_controls: Vec<PositiveControlRow>,
    pub planted_linear: Vec<PlantedLinearRow>,
    pub inv_beta_ols: f64,
    pub inv_beta_ols_se: f64,
    pub fwd_beta_ols: f64,
    pub fwd_beta_ols_se: f64,
    pub all_beta_ols: f64,
    pub inv_mean_abs_z_norm: f64,
    pub fwd_mean_abs_z_norm: f64,
    pub inv_mean_abs_z_w3: f64,
    pub fwd_mean_abs_z_w3: f64,
    pub inv_geom_ratio_norm: f64,
    pub fwd_geom_ratio_norm: f64,
    pub min_anf_gap_from_b: i32,
    pub max_anf_gap_from_b: i32,
    pub min_inv_18b_beta_hat: f64,
    pub min_fwd_18b_beta_hat: f64,
    pub min_mul_z_norm: f64,
    pub max_planted_18b_eps25_z: f64,
    pub all_quad_deg_eq_2: bool,
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
    }
    let slope = if sxx > 1e-18 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        rss += r * r;
    }
    let se = if xs.len() > 2 && sxx > 1e-18 {
        ((rss / (n - 2.0)) / sxx).sqrt()
    } else {
        0.0
    };
    (slope, se)
}

fn mean_std(vals: &[f64]) -> (f64, f64) {
    let n = vals.len().max(1) as f64;
    let m = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|&v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0).max(1.0);
    (m, var.sqrt().max(1e-9))
}

/// Enumerate x([k]G) for k = 0..order-1 using fast Jacobian mixed addition + Montgomery batch inversion.
fn enumerate_x_coords(curve: &Curve) -> Vec<u64> {
    let n = curve.order as usize;
    let mut xs = vec![0u64; n];
    let (gx, gy) = match curve.g {
        Point::Affine(x, y) => (x, y),
        Point::Inf => panic!("inf generator"),
    };
    const BATCH: usize = 64;
    let mut batch_pts = Vec::with_capacity(BATCH);
    let mut batch_idx = Vec::with_capacity(BATCH);
    let mut batch_x = Vec::with_capacity(BATCH);
    let mut cur = JacPoint::INF;
    for k in 1..n {
        cur = curve.jac_add_mixed(cur, gx, gy);
        batch_pts.push(cur);
        batch_idx.push(k);
        if batch_pts.len() == BATCH || k + 1 == n {
            curve.jac_batch_x(&batch_pts, &mut batch_x);
            for (&idx, &xv) in batch_idx.iter().zip(batch_x.iter()) {
                xs[idx] = xv;
            }
            batch_pts.clear();
            batch_idx.clear();
        }
    }
    xs
}

pub fn run_panel1(manifest: &SeedManifest) -> Panel1Output {
    let mut rng_j0 = manifest.stream("panel1_curve_gen_j0");
    let mut rng_j1728 = manifest.stream("panel1_curve_gen_j1728");
    let mut rng_gen = manifest.stream("panel1_curve_gen_generic");
    let mut rng_null = manifest.stream("panel1_boolean_null");
    let mut rng_lin = manifest.stream("panel1_planted_linear");

    let mut curves = Vec::new();
    for &b in &manifest.j0_bits {
        curves.push(generate_curve(b, "j0", &mut rng_j0));
    }
    for &b in &manifest.j1728_bits {
        curves.push(generate_curve(b, "j1728", &mut rng_j1728));
    }
    for &b in &manifest.generic_bits {
        curves.push(generate_curve(b, "generic", &mut rng_gen));
    }

    let mut cells = Vec::new();
    let mut pos_controls = Vec::new();
    let mut planted_linear = Vec::new();
    let mut max_fwht_crosscheck_diff: i64 = 0;
    let mut max_parseval_diff: i128 = 0;

    // Track one representative generic curve per bit size for planted-linear sweep
    let mut planted_done_bits = std::collections::BTreeSet::new();

    for (c_idx, curve) in curves.iter().enumerate() {
        let b = curve.bits;
        let dom = 1usize << b;
        let xs = enumerate_x_coords(curve);
        let n_ord = curve.order as usize;
        let half_n = (n_ord - 1) / 2;

        // Build canonical inverse map: for x in X_E, k_of_x[x] = k in 1..=half_n (0 if inactive)
        let mut k_of_x = vec![0u64; dom];
        let mut active_xs = Vec::with_capacity(half_n);
        for (k, &xv) in xs.iter().enumerate().take(half_n + 1).skip(1) {
            let x = xv as usize;
            if x < dom && k_of_x[x] == 0 {
                k_of_x[x] = k as u64;
                active_xs.push(x);
            }
        }
        let alpha_inv = (active_xs.len() as f64) / (dom as f64);

        // Compute inverse random_boolean_null replicates on the exact active support X_E
        let mut inv_null_norms = Vec::with_capacity(manifest.null_replicates);
        let mut inv_null_w1 = Vec::with_capacity(manifest.null_replicates);
        let mut inv_null_w3 = Vec::with_capacity(manifest.null_replicates);
        let mut inv_null_anf_min = u32::MAX;
        for _ in 0..manifest.null_replicates {
            let mut v = vec![0i64; dom];
            let mut bits_vec = vec![0u8; dom];
            for &x in &active_xs {
                let bit = (rng_null.next_u64() & 1) as u8;
                bits_vec[x] = bit;
                v[x] = if bit == 1 { -1 } else { 1 };
            }
            let st = analyze_boolean_signal(&v, &bits_vec, curve.order);
            max_parseval_diff = max_parseval_diff.max(st.parseval_diff.abs());
            inv_null_norms.push(st.norm_max);
            inv_null_w1.push(st.w_eq1);
            inv_null_w3.push(st.w_le3);
            inv_null_anf_min = inv_null_anf_min.min(st.anf_deg);
        }
        let (in_nm, in_ns) = mean_std(&inv_null_norms);
        let (in_w1m, in_w1s) = mean_std(&inv_null_w1);
        let (in_w3m, in_w3s) = mean_std(&inv_null_w3);

        // 5 inverse predicates on X_E
        type InvPredFn = fn(u64, u64, u32) -> u8;
        let inv_preds: [(&str, InvPredFn); 5] = [
            ("inv_lsb", |k, _, _| (k & 1) as u8),
            ("inv_msb", |k, hn, _| if 2 * k >= hn { 1 } else { 0 }),
            ("inv_mid", |k, _, bb| ((k >> (bb / 2 - 1)) & 1) as u8),
            ("inv_rudin_shapiro", |k, _, _| ((k & (k >> 1)).count_ones() & 1) as u8),
            ("inv_hw_mod2", |k, _, _| (k.count_ones() & 1) as u8),
        ];

        for (p_idx, &(pname, pfn)) in inv_preds.iter().enumerate() {
            let mut v = vec![0i64; dom];
            let mut bits_vec = vec![0u8; dom];
            for &x in &active_xs {
                let bit = pfn(k_of_x[x], half_n as u64, b);
                bits_vec[x] = bit;
                v[x] = if bit == 1 { -1 } else { 1 };
            }
            // Cross-check exact FWHT against direct sum on first predicate of each curve
            if p_idx == 0 {
                let mut spec_chk = v.clone();
                fwht_inplace(&mut spec_chk);
                for m_i in 0..manifest.direct_fwht_crosscheck_masks {
                    let mask = ((m_i * 7919 + 17) ^ (c_idx * 131)) & (dom - 1);
                    let direct = direct_wh_coeff(&v, mask);
                    let diff = (spec_chk[mask] - direct).abs();
                    if diff > max_fwht_crosscheck_diff {
                        max_fwht_crosscheck_diff = diff;
                    }
                }
            }
            let st = analyze_boolean_signal(&v, &bits_vec, curve.order);
            max_parseval_diff = max_parseval_diff.max(st.parseval_diff.abs());
            cells.push(PredicateCell {
                curve_idx: c_idx,
                family: curve.family.clone(),
                bits: b,
                p: curve.p,
                order: curve.order,
                alpha: alpha_inv,
                direction: "inverse".to_string(),
                predicate: pname.to_string(),
                z_norm: (st.norm_max - in_nm) / in_ns,
                z_w1: (st.w_eq1 - in_w1m) / in_w1s,
                z_w3: (st.w_le3 - in_w3m) / in_w3s,
                null_norm_mean: in_nm,
                null_anf_min: inv_null_anf_min,
                stats: st,
            });
        }

        // Compute forward random_boolean_null replicates (period-N wrapped on 0..2^b)
        let mut fwd_null_norms = Vec::with_capacity(manifest.null_replicates);
        let mut fwd_null_w1 = Vec::with_capacity(manifest.null_replicates);
        let mut fwd_null_w3 = Vec::with_capacity(manifest.null_replicates);
        let mut fwd_null_anf_min = u32::MAX;
        for _ in 0..manifest.null_replicates {
            let mut base_bits = vec![0u8; n_ord];
            for bb in &mut base_bits {
                *bb = (rng_null.next_u64() & 1) as u8;
            }
            let mut v = vec![0i64; dom];
            let mut bits_vec = vec![0u8; dom];
            for k in 0..dom {
                let bit = base_bits[k % n_ord];
                bits_vec[k] = bit;
                v[k] = if bit == 1 { -1 } else { 1 };
            }
            let st = analyze_boolean_signal(&v, &bits_vec, curve.order);
            max_parseval_diff = max_parseval_diff.max(st.parseval_diff.abs());
            fwd_null_norms.push(st.norm_max);
            fwd_null_w1.push(st.w_eq1);
            fwd_null_w3.push(st.w_le3);
            fwd_null_anf_min = fwd_null_anf_min.min(st.anf_deg);
        }
        let (fn_nm, fn_ns) = mean_std(&fwd_null_norms);
        let (fn_w1m, fn_w1s) = mean_std(&fwd_null_w1);
        let (fn_w3m, fn_w3s) = mean_std(&fwd_null_w3);

        // 5 forward predicates g_j(k) = bit_j(x([k mod N]G))
        type FwdPredFn = fn(u64, u32) -> u8;
        let fwd_preds: [(&str, FwdPredFn); 5] = [
            ("fwd_lsb", |x, _| (x & 1) as u8),
            ("fwd_msb", |x, bb| ((x >> (bb - 1)) & 1) as u8),
            ("fwd_mid", |x, bb| ((x >> (bb / 2)) & 1) as u8),
            ("fwd_rudin_shapiro", |x, _| ((x & (x >> 1)).count_ones() & 1) as u8),
            ("fwd_hw_mod2", |x, _| (x.count_ones() & 1) as u8),
        ];

        for &(pname, pfn) in &fwd_preds {
            let mut v = vec![0i64; dom];
            let mut bits_vec = vec![0u8; dom];
            for k in 0..dom {
                let x = xs[k % n_ord];
                let bit = pfn(x, b);
                bits_vec[k] = bit;
                v[k] = if bit == 1 { -1 } else { 1 };
            }
            let st = analyze_boolean_signal(&v, &bits_vec, curve.order);
            max_parseval_diff = max_parseval_diff.max(st.parseval_diff.abs());
            cells.push(PredicateCell {
                curve_idx: c_idx,
                family: curve.family.clone(),
                bits: b,
                p: curve.p,
                order: curve.order,
                alpha: 1.0,
                direction: "forward".to_string(),
                predicate: pname.to_string(),
                z_norm: (st.norm_max - fn_nm) / fn_ns,
                z_w1: (st.w_eq1 - fn_w1m) / fn_w1s,
                z_w3: (st.w_le3 - fn_w3m) / fn_w3s,
                null_norm_mean: fn_nm,
                null_anf_min: fwd_null_anf_min,
                stats: st,
            });
        }

        // Positive Control 1: F_p^* multiplicative group g_mul(k) = Legendre(g^k) = (-1)^k
        let prim_g = primitive_root(curve.p);
        let mut mul_v = vec![0i64; dom];
        let mut mul_bits = vec![0u8; dom];
        let mut cur_pow = 1u64;
        for k in 0..dom {
            let leg = legendre(cur_pow, curve.p);
            let bit = if leg == -1 { 1u8 } else { 0u8 };
            mul_bits[k] = bit;
            mul_v[k] = leg as i64;
            cur_pow = mul_mod(cur_pow, prim_g, curve.p);
        }
        let mul_st = analyze_boolean_signal(&mul_v, &mul_bits, curve.order);
        let mul_z_norm = (mul_st.norm_max - fn_nm) / fn_ns;

        // Positive Control 3: Planted degree-2 quadratic monomial q(x) = x0 & x1 (exact deg_F2 = 2, non-DC W^{<=2} = 0.75)
        let mut quad_v = vec![0i64; dom];
        let mut quad_bits = vec![0u8; dom];
        for x in 0..dom {
            let b0 = (x & 1) & ((x >> 1) & 1);
            quad_bits[x] = b0 as u8;
            quad_v[x] = if b0 == 1 { -1 } else { 1 };
        }
        let quad_st = analyze_boolean_signal(&quad_v, &quad_bits, curve.order);

        pos_controls.push(PositiveControlRow {
            curve_idx: c_idx,
            bits: b,
            p: curve.p,
            mul_eps_max: mul_st.eps_max,
            mul_w1: mul_st.w_eq1,
            mul_anf_deg: mul_st.anf_deg,
            mul_z_norm,
            quad_anf_deg: quad_st.anf_deg,
            quad_w_le2: quad_st.w_le2,
        });

        // Positive Control 2: Planted F_2-linear eps-noisy predicate on active elliptic support X_E
        if curve.family == "generic" && !planted_done_bits.contains(&b) {
            planted_done_bits.insert(b);
            let hidden_mask = (1usize << (b - 1)) | (1usize << (b / 2)) | 5usize;
            for &eps_t in &manifest.planted_eps_grid {
                let mut v = vec![0i64; dom];
                let mut bits_vec = vec![0u8; dom];
                let flip_p = 0.5 * (1.0 - eps_t);
                for &x in &active_xs {
                    let mut bit = ((x & hidden_mask).count_ones() & 1) as u8;
                    if rng_lin.next_f64() < flip_p {
                        bit ^= 1;
                    }
                    bits_vec[x] = bit;
                    v[x] = if bit == 1 { -1 } else { 1 };
                }
                let st = analyze_boolean_signal(&v, &bits_vec, curve.order);
                planted_linear.push(PlantedLinearRow {
                    bits: b,
                    eps_target: eps_t,
                    eps_measured: st.eps_max,
                    recovered_exact_mask: st.max_mask == hidden_mask,
                    z_norm: (st.norm_max - in_nm) / in_ns,
                });
            }
        }
    }

    // Aggregate OLS scaling beta_ols = -d ln(eps_max) / d ln(N)
    let mut inv_x = Vec::new();
    let mut inv_y = Vec::new();
    let mut fwd_x = Vec::new();
    let mut fwd_y = Vec::new();
    let mut all_x = Vec::new();
    let mut all_y = Vec::new();

    let mut inv_z_norm_sum = 0.0;
    let mut fwd_z_norm_sum = 0.0;
    let mut inv_z_w3_sum = 0.0;
    let mut fwd_z_w3_sum = 0.0;
    let mut inv_log_ratio_sum = 0.0;
    let mut fwd_log_ratio_sum = 0.0;
    let mut inv_cnt = 0usize;
    let mut fwd_cnt = 0usize;
    let mut min_anf_gap = i32::MAX;
    let mut max_anf_gap = i32::MIN;
    let mut min_inv_18b_beta = f64::INFINITY;
    let mut min_fwd_18b_beta = f64::INFINITY;

    for c in &cells {
        let lx = (c.order as f64).ln();
        let ly = -(c.stats.eps_max.ln());
        all_x.push(lx);
        all_y.push(ly);
        let gap = (c.bits as i32) - (c.stats.anf_deg as i32);
        min_anf_gap = min_anf_gap.min(gap);
        max_anf_gap = max_anf_gap.max(gap);
        let ratio = (c.stats.norm_max / c.null_norm_mean.max(1e-9)).ln();
        if c.direction == "inverse" {
            inv_x.push(lx);
            inv_y.push(ly);
            inv_z_norm_sum += c.z_norm.abs();
            inv_z_w3_sum += c.z_w3.abs();
            inv_log_ratio_sum += ratio;
            inv_cnt += 1;
            if c.bits == 18 {
                min_inv_18b_beta = min_inv_18b_beta.min(c.stats.beta_hat);
            }
        } else {
            fwd_x.push(lx);
            fwd_y.push(ly);
            fwd_z_norm_sum += c.z_norm.abs();
            fwd_z_w3_sum += c.z_w3.abs();
            fwd_log_ratio_sum += ratio;
            fwd_cnt += 1;
            if c.bits == 18 {
                min_fwd_18b_beta = min_fwd_18b_beta.min(c.stats.beta_hat);
            }
        }
    }

    let (inv_beta_ols, inv_beta_ols_se) = ols_slope(&inv_x, &inv_y);
    let (fwd_beta_ols, fwd_beta_ols_se) = ols_slope(&fwd_x, &fwd_y);
    let (all_beta_ols, _) = ols_slope(&all_x, &all_y);

    let min_mul_z_norm = pos_controls
        .iter()
        .map(|r| r.mul_z_norm)
        .fold(f64::INFINITY, f64::min);
    let all_quad_deg_eq_2 = pos_controls
        .iter()
        .all(|r| r.quad_anf_deg == 2 && (r.quad_w_le2 - 0.75).abs() < 1e-6);
    let max_planted_18b_eps25_z = planted_linear
        .iter()
        .filter(|r| r.bits == 18 && (r.eps_target - 0.25).abs() < 1e-9)
        .map(|r| r.z_norm)
        .fold(f64::NEG_INFINITY, f64::max);

    Panel1Output {
        total_curves: curves.len(),
        total_cells: cells.len(),
        max_fwht_crosscheck_diff,
        max_parseval_diff,
        cells,
        pos_controls,
        planted_linear,
        inv_beta_ols,
        inv_beta_ols_se,
        fwd_beta_ols,
        fwd_beta_ols_se,
        all_beta_ols,
        inv_mean_abs_z_norm: inv_z_norm_sum / inv_cnt.max(1) as f64,
        fwd_mean_abs_z_norm: fwd_z_norm_sum / fwd_cnt.max(1) as f64,
        inv_mean_abs_z_w3: inv_z_w3_sum / inv_cnt.max(1) as f64,
        fwd_mean_abs_z_w3: fwd_z_w3_sum / fwd_cnt.max(1) as f64,
        inv_geom_ratio_norm: (inv_log_ratio_sum / inv_cnt.max(1) as f64).exp(),
        fwd_geom_ratio_norm: (fwd_log_ratio_sum / fwd_cnt.max(1) as f64).exp(),
        min_anf_gap_from_b: min_anf_gap,
        max_anf_gap_from_b: max_anf_gap,
        min_inv_18b_beta_hat: min_inv_18b_beta,
        min_fwd_18b_beta_hat: min_fwd_18b_beta,
        min_mul_z_norm,
        max_planted_18b_eps25_z,
        all_quad_deg_eq_2,
    }
}
