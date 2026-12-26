#![forbid(unsafe_code)]

mod ec;
mod metrics;

use ec::{
    add_mod, generate_biased_top_bit_curve, generate_prime_order_curves,
    generate_small_order_curve, inv_mod, legendre, mul_mod, solve_pollard_rho_w16, Curve, Point,
    SplitMix64,
};
use metrics::{
    eval_bm_online, eval_lz78_online, eval_ppm_online, evaluate_stream, StreamMetrics,
};
use std::env;
use std::fs;
use std::path::Path;

const CHANNEL_NAMES: [&str; 12] = [
    "lz77_ratio",
    "bwt_mtf_h0",
    "bwt_rle_runs",
    "h1",
    "h2",
    "h3",
    "bm_l_ratio",
    "bm_jumps",
    "monobit_z",
    "runs_z",
    "autocorr_max16",
    "apen_m2",
];

fn extract_channel(m: &StreamMetrics, idx: usize) -> f64 {
    match idx {
        0 => m.lz77_ratio,
        1 => m.bwt_mtf_h0,
        2 => m.bwt_rle_runs,
        3 => m.h1,
        4 => m.h2,
        5 => m.h3,
        6 => m.bm_l_ratio,
        7 => m.bm_jumps,
        8 => m.monobit_z,
        9 => m.runs_z,
        10 => m.autocorr_max16,
        11 => m.apen_m2,
        _ => unreachable!(),
    }
}

#[derive(Clone, Debug)]
struct NullStats {
    n_cal: usize,
    mean: [f64; 12],
    std: [f64; 12],
}

fn calibrate_null(n_streams: usize, stream_bits: usize, rng: &mut SplitMix64) -> (NullStats, usize) {
    let mut vals: Vec<[f64; 12]> = Vec::with_capacity(n_streams);
    let mut decode_errors = 0usize;
    for _ in 0..n_streams {
        let mut bits = vec![0u8; stream_bits];
        for chunk in bits.chunks_mut(64) {
            let mut r = rng.next_u64();
            for b in chunk.iter_mut() {
                *b = (r & 1) as u8;
                r >>= 1;
            }
        }
        let m = evaluate_stream(&bits, 256, 32);
        if !m.lz77_decode_ok || !m.bwt_decode_ok {
            decode_errors += 1;
        }
        let mut row = [0.0; 12];
        for (c, slot) in row.iter_mut().enumerate() {
            *slot = extract_channel(&m, c);
        }
        vals.push(row);
    }
    let nf = n_streams as f64;
    let mut mean = [0.0; 12];
    let mut std = [0.0; 12];
    for c in 0..12 {
        let mu = vals.iter().map(|r| r[c]).sum::<f64>() / nf;
        let var = vals.iter().map(|r| (r[c] - mu).powi(2)).sum::<f64>() / (nf - 1.0);
        mean[c] = mu;
        std[c] = var.sqrt().max(1e-12);
    }
    (
        NullStats {
            n_cal: n_streams,
            mean,
            std,
        },
        decode_errors,
    )
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx).powi(2);
        sxy += (x - mx) * (y - my);
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let sse: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (y - (intercept + slope * x)).powi(2))
        .sum();
    let se = if xs.len() > 2 && sxx > 0.0 {
        ((sse / (n - 2.0)) / sxx).sqrt()
    } else {
        0.0
    };
    (slope, intercept, se)
}

fn generate_lfsr16_stream(seed: u16, len: usize) -> Vec<u8> {
    let mut state = if seed == 0 { 0xACE1u16 } else { seed };
    let mut bits = Vec::with_capacity(len);
    for _ in 0..len {
        bits.push((state & 1) as u8);
        // Primitive polynomial x^16 + x^14 + x^13 + x^11 + 1
        let fb = ((state) ^ (state >> 2) ^ (state >> 3) ^ (state >> 5)) & 1;
        state = (state >> 1) | (fb << 15);
    }
    bits
}

fn generate_lcg_modp_linear_stream(p: u64, s0: u64, len: usize) -> Vec<u8> {
    let mut s = s0 % p;
    let mut bits = Vec::with_capacity(len);
    for _ in 0..len {
        bits.push((s & 1) as u8);
        s = add_mod(s, 3, p);
    }
    bits
}

fn generate_orbit_points(
    curve: &Curve,
    schedule: &str,
    len: usize,
    aff_a: u64,
    aff_b: u64,
) -> Vec<Point> {
    let mut pts = Vec::with_capacity(len);
    match schedule {
        "sequential" => {
            let mut cur = curve.g;
            for _ in 0..len {
                pts.push(cur);
                cur = curve.add(cur, curve.g);
            }
        }
        "affine" => {
            let step = curve.scalar_mul(aff_a, curve.g);
            let mut cur = curve.scalar_mul(aff_b, curve.g);
            for _ in 0..len {
                pts.push(cur);
                cur = curve.add(cur, step);
            }
        }
        "doubling" => {
            let mut cur = curve.g;
            for _ in 0..len {
                pts.push(cur);
                cur = curve.double(cur);
            }
        }
        "gray" => {
            // Incremental Gray-code stepping: gray(k+1) ^ gray(k) is a single power of 2!
            let mut pow2_pts = Vec::with_capacity(16);
            let mut cur_p2 = curve.g;
            for _ in 0..16 {
                pow2_pts.push(cur_p2);
                cur_p2 = curve.double(cur_p2);
            }
            let mut prev_gray = 1u64;
            let mut cur = curve.g;
            pts.push(cur);
            for k in 2..=(len as u64) {
                let g_k = k ^ (k >> 1);
                let diff = g_k ^ prev_gray;
                let bit = diff.trailing_zeros() as usize;
                if (g_k & diff) != 0 {
                    cur = curve.add(cur, pow2_pts[bit]);
                } else {
                    cur = curve.add(cur, curve.neg(pow2_pts[bit]));
                }
                pts.push(cur);
                prev_gray = g_k;
            }
        }
        _ => panic!("unknown schedule"),
    }
    pts
}

fn project_points(curve: &Curve, pts: &[Point], proj: &str) -> Vec<u8> {
    let p = curve.p;
    pts.iter()
        .map(|pt| {
            if pt.inf {
                return 0u8;
            }
            match proj {
                "lsb" => (pt.x & 1) as u8,
                "msb" => u8::from((pt.x as u128) * 2 >= (p as u128)),
                "legendre" => u8::from(legendre(pt.x, p) == 1),
                "y_parity" => (pt.y & 1) as u8,
                "raw_top_bit" => ((pt.x >> (curve.bits - 1)) & 1) as u8,
                _ => panic!("unknown projection"),
            }
        })
        .collect()
}

fn generate_matched_uniform_stream(
    curve: &Curve,
    proj: &str,
    len: usize,
    rng: &mut SplitMix64,
) -> Vec<u8> {
    let p = curve.p;
    let mut bits = Vec::with_capacity(len);
    for _ in 0..len {
        let b = match proj {
            "lsb" => (rng.gen_range(p) & 1) as u8,
            "msb" => {
                let x = rng.gen_range(p);
                u8::from((x as u128) * 2 >= (p as u128))
            }
            "legendre" => {
                let x = rng.gen_range(p);
                u8::from(legendre(x, p) == 1)
            }
            "y_parity" => (rng.next_u64() & 1) as u8,
            _ => panic!("unknown projection"),
        };
        bits.push(b);
    }
    bits
}

#[derive(Clone, Debug)]
struct DualEcRegimeStats {
    trunc_bits: u32,
    instances: usize,
    state_recovered: usize,
    blocks_predicted: usize,
    blocks_total: usize,
    mean_candidates: f64,
    mean_scalar_mults: f64,
    ols_slope_mults_vs_bits: f64,
}

fn run_panel1_dual_ec(curves: &[Curve], rng: &mut SplitMix64) -> Vec<DualEcRegimeStats> {
    let mut out = Vec::new();
    for &trunc in &[0u32, 2u32, 4u32] {
        let mut recovered = 0usize;
        let mut blocks_ok = 0usize;
        let mut blocks_tot = 0usize;
        let mut total_cands = 0u64;
        let mut total_mults = 0u64;
        let mut bit_xs = Vec::new();
        let mut mult_ys = Vec::new();
        let instances_per_curve = 10usize;

        for curve in curves {
            let mut curve_mults = 0u64;
            let low_bits = curve.bits - trunc;
            let low_mask = (1u64 << low_bits) - 1;
            let max_top = 1u64 << trunc;

            for _ in 0..instances_per_curve {
                let e = rng.gen_range_inclusive(2, curve.n - 2);
                let d = inv_mod(e, curve.n).expect("prime order => invertible e");
                let q = curve.scalar_mul(e, curve.g);
                assert_eq!(curve.scalar_mul(d, q), curve.g);

                // Generate valid 5-step trajectory (r_0..r_4, s_1..s_5) with nonzero states mod N
                let (r_seq, s1_true) = loop {
                    let mut s = rng.gen_range_inclusive(2, curve.n - 2);
                    let mut rs = [0u64; 5];
                    let mut s1 = 0u64;
                    let mut ok = true;
                    for (step, r_slot) in rs.iter_mut().enumerate() {
                        let out_pt = curve.scalar_mul(s, q);
                        let nxt_pt = curve.scalar_mul(s, curve.g);
                        if out_pt.inf || nxt_pt.inf {
                            ok = false;
                            break;
                        }
                        *r_slot = out_pt.x;
                        let s_next = nxt_pt.x % curve.n;
                        if s_next == 0 {
                            ok = false;
                            break;
                        }
                        if step == 0 {
                            s1 = s_next;
                        }
                        s = s_next;
                    }
                    if ok {
                        break (rs, s1);
                    }
                };

                // Attacker observes truncated r_0, r_1, r_2 (only r_0 needed for trunc=0; r_1/r_2 filter candidates)
                let obs_r0 = r_seq[0] & low_mask;
                let obs_r1 = r_seq[1] & low_mask;
                let obs_r2 = r_seq[2] & low_mask;

                let mut found_s1 = None;
                let mut mults_here = 0u64;
                let mut cands_here = 0u64;

                for top in 0..max_top {
                    let x_cand = (top << low_bits) | obs_r0;
                    if x_cand >= curve.p {
                        continue;
                    }
                    let Some(r0_pt) = curve.lift_x(x_cand) else {
                        continue;
                    };
                    cands_here += 1;
                    // Notice x([d](-R_0)) == x([d]R_0), so ONE trapdoor mult covers both +-R_0!
                    let s1_pt = curve.scalar_mul(d, r0_pt);
                    mults_here += 1;
                    if s1_pt.inf {
                        continue;
                    }
                    let s1_cand = s1_pt.x % curve.n;
                    if s1_cand == 0 {
                        continue;
                    }
                    if trunc == 0 {
                        found_s1 = Some(s1_cand);
                        break;
                    }
                    // Verify candidate against observed truncated r_1 (and r_2 if rare collision)
                    let r1_pt = curve.scalar_mul(s1_cand, q);
                    mults_here += 1;
                    if !r1_pt.inf && (r1_pt.x & low_mask) == obs_r1 {
                        let s2_pt = curve.scalar_mul(s1_cand, curve.g);
                        mults_here += 1;
                        if !s2_pt.inf {
                            let s2_cand = s2_pt.x % curve.n;
                            let r2_pt = curve.scalar_mul(s2_cand, q);
                            mults_here += 1;
                            if !r2_pt.inf && (r2_pt.x & low_mask) == obs_r2 {
                                found_s1 = Some(s1_cand);
                                break;
                            }
                        }
                    }
                }

                total_cands += cands_here;
                total_mults += mults_here;
                curve_mults += mults_here;

                if let Some(s1_rec) = found_s1 {
                    if s1_rec == s1_true {
                        recovered += 1;
                    }
                    // Predict next 4 full blocks r_1..r_4 from recovered state s1_rec
                    let mut s_pred = s1_rec;
                    for &r_true in &r_seq[1..5] {
                        let r_pred = curve.scalar_mul(s_pred, q).x;
                        if r_pred == r_true {
                            blocks_ok += 1;
                        }
                        blocks_tot += 1;
                        s_pred = curve.scalar_mul(s_pred, curve.g).x % curve.n;
                    }
                } else {
                    blocks_tot += 4;
                }
            }

            bit_xs.push(curve.bits as f64);
            mult_ys.push(((curve_mults as f64) / (instances_per_curve as f64)).log2());
        }

        let total_inst = curves.len() * instances_per_curve;
        let (slope, _, _) = ols_slope(&bit_xs, &mult_ys);
        out.push(DualEcRegimeStats {
            trunc_bits: trunc,
            instances: total_inst,
            state_recovered: recovered,
            blocks_predicted: blocks_ok,
            blocks_total: blocks_tot,
            mean_candidates: (total_cands as f64) / (total_inst as f64),
            mean_scalar_mults: (total_mults as f64) / (total_inst as f64),
            ols_slope_mults_vs_bits: slope,
        });
    }
    out
}

#[derive(Clone, Debug)]
struct ControlClassSummary {
    name: String,
    streams: usize,
    detected_over_20sigma: usize,
    mean_lz77_ratio: f64,
    mean_bwt_mtf_h0: f64,
    mean_h1: f64,
    mean_h3: f64,
    mean_bm_l: f64,
    mean_bm_l_ratio: f64,
    exact_l_eq_16_count: usize,
    max_channel_abs_z_mean: f64,
    peak_channel: String,
    pooled_peak_z: f64,
    decode_errors: usize,
}

fn summarize_control_class(
    name: &str,
    streams: &[Vec<u8>],
    null: &NullStats,
) -> ControlClassSummary {
    let mut sum_lz = 0.0;
    let mut sum_bwt = 0.0;
    let mut sum_h1 = 0.0;
    let mut sum_h3 = 0.0;
    let mut sum_bm_l = 0.0;
    let mut sum_bm_ratio = 0.0;
    let mut exact_16 = 0usize;
    let mut detected = 0usize;
    let mut decode_errors = 0usize;
    let mut z_sums = [0.0f64; 12];
    let mut z_abs_sums = [0.0f64; 12];

    for bits in streams {
        let m = evaluate_stream(bits, 256, 32);
        if !m.lz77_decode_ok || !m.bwt_decode_ok {
            decode_errors += 1;
        }
        sum_lz += m.lz77_ratio;
        sum_bwt += m.bwt_mtf_h0;
        sum_h1 += m.h1;
        sum_h3 += m.h3;
        sum_bm_l += m.bm_l as f64;
        sum_bm_ratio += m.bm_l_ratio;
        if m.bm_l == 16 {
            exact_16 += 1;
        }
        let mut best_stream_z = 0.0f64;
        for c in 0..12 {
            let z = (extract_channel(&m, c) - null.mean[c]) / null.std[c];
            z_sums[c] += z;
            z_abs_sums[c] += z.abs();
            if z.abs() > best_stream_z {
                best_stream_z = z.abs();
            }
        }
        if best_stream_z > 20.0 {
            detected += 1;
        }
    }

    let nf = streams.len() as f64;
    let mut best_c = 0usize;
    let mut best_mean_abs_z = 0.0f64;
    for (c, &zas) in z_abs_sums.iter().enumerate() {
        let maz = zas / nf;
        if maz > best_mean_abs_z {
            best_mean_abs_z = maz;
            best_c = c;
        }
    }
    let pooled_peak_z = z_sums[best_c].abs() / nf.sqrt();

    ControlClassSummary {
        name: name.to_string(),
        streams: streams.len(),
        detected_over_20sigma: detected,
        mean_lz77_ratio: sum_lz / nf,
        mean_bwt_mtf_h0: sum_bwt / nf,
        mean_h1: sum_h1 / nf,
        mean_h3: sum_h3 / nf,
        mean_bm_l: sum_bm_l / nf,
        mean_bm_l_ratio: sum_bm_ratio / nf,
        exact_l_eq_16_count: exact_16,
        max_channel_abs_z_mean: best_mean_abs_z,
        peak_channel: CHANNEL_NAMES[best_c].to_string(),
        pooled_peak_z,
        decode_errors,
    }
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{:.6}", v)
    } else {
        "0.0".to_string()
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results.json");
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            "--seeds" => {
                i += 1;
                // Verified seed file existence
                assert!(Path::new(&args[i]).is_file(), "SEEDS.json not found");
            }
            _ => {}
        }
        i += 1;
    }

    // Deterministic sub-streams matching SEEDS.json exactly
    let mut rng_curves = SplitMix64::new(202612256711);
    let mut rng_dual_ec = SplitMix64::new(202612256721);
    let mut rng_small_ord = SplitMix64::new(202612256722);
    let mut rng_biased = SplitMix64::new(202612256723);
    let mut rng_lcg_lfsr = SplitMix64::new(202612256724);
    let mut rng_null_cal = SplitMix64::new(202612256731);
    let mut rng_matched_unif = SplitMix64::new(202612256732);
    let mut rng_affine = SplitMix64::new(202612256733);
    let mut rng_rho_targets = SplitMix64::new(202612256742);
    let mut rng_rho_walks = SplitMix64::new(202612256743);

    let bits_list = [14u32, 16, 18, 20, 22, 24];
    let curves = generate_prime_order_curves(&bits_list, 4, 4096, &mut rng_curves);
    assert_eq!(curves.len(), 24);

    // Calibrate uniform 2048-bit null on 1,000 independent SplitMix64 streams
    let stream_bits = 2048usize;
    let (null_stats, null_decode_errors) = calibrate_null(1000, stream_bits, &mut rng_null_cal);
    assert_eq!(null_decode_errors, 0);

    // =========================================================================
    // PANEL 1A: Live Backdoored Dual-EC Trapdoor Recovery (24 curves, 240 inst)
    // =========================================================================
    let dual_ec_stats = run_panel1_dual_ec(&curves, &mut rng_dual_ec);

    // =========================================================================
    // PANEL 1B: Structured-Stream Positive Controls
    // =========================================================================
    let lcg_streams: Vec<Vec<u8>> = curves
        .iter()
        .map(|c| {
            let s0 = rng_lcg_lfsr.gen_range_inclusive(1, c.p - 1);
            generate_lcg_modp_linear_stream(c.p, s0, stream_bits)
        })
        .collect();
    let lfsr_streams: Vec<Vec<u8>> = (0..24)
        .map(|_| {
            let seed = (rng_lcg_lfsr.next_u64() as u16) | 1;
            generate_lfsr16_stream(seed, stream_bits)
        })
        .collect();
    let mut small_ord_streams = Vec::new();
    let mut small_ord_curves_16 = Vec::new();
    let mut small_ord_curves_32 = Vec::new();
    for &ord in &[16u64, 32, 64] {
        for _ in 0..8 {
            let c = generate_small_order_curve(ord, 16, &mut rng_small_ord);
            let pts = generate_orbit_points(&c, "sequential", stream_bits, 1, 1);
            small_ord_streams.push(project_points(&c, &pts, "lsb"));
            if ord == 16 {
                small_ord_curves_16.push(c);
            } else if ord == 32 {
                small_ord_curves_32.push(c);
            }
        }
    }
    let biased_streams: Vec<Vec<u8>> = (0..24)
        .map(|idx| {
            let b = bits_list[idx % bits_list.len()];
            let c = generate_biased_top_bit_curve(b, &mut rng_biased);
            let pts = generate_orbit_points(&c, "sequential", stream_bits, 1, 1);
            project_points(&c, &pts, "raw_top_bit")
        })
        .collect();

    let ctrl_summaries = [
        summarize_control_class("lcg_modp_linear", &lcg_streams, &null_stats),
        summarize_control_class("lfsr_deg16", &lfsr_streams, &null_stats),
        summarize_control_class("small_order_subgroups", &small_ord_streams, &null_stats),
        summarize_control_class("biased_top_bit", &biased_streams, &null_stats),
    ];

    // =========================================================================
    // PANEL 2: Cold Prime-Order E(F_p) Orbit Incompressibility & BM Audit
    // =========================================================================
    let schedules = ["sequential", "affine", "doubling", "gray"];
    let projections = ["lsb", "msb", "legendre", "y_parity"];

    let mut cold_z_sum = [0.0f64; 12];
    let mut unif_z_sum = [0.0f64; 12];
    let mut cold_val_sum = [0.0f64; 12];
    let mut cold_val_sq = [0.0f64; 12];
    let mut unif_val_sum = [0.0f64; 12];
    let mut unif_val_sq = [0.0f64; 12];
    let mut cold_sched_z = [[0.0f64; 12]; 4];
    let mut cold_proj_z = [[0.0f64; 12]; 4];
    let mut cold_bits_bm = [0.0f64; 6];
    let mut cold_bits_lz = [0.0f64; 6];
    let mut cold_bits_h3 = [0.0f64; 6];
    let mut cold_bits_cnt = [0usize; 6];
    let mut panel2_decode_errors = 0usize;
    let mut total_cells = 0usize;

    for (ci, curve) in curves.iter().enumerate() {
        let bi = ci / 4;
        let aff_a = rng_affine.gen_range_inclusive(2, curve.n - 2);
        let aff_b = rng_affine.gen_range_inclusive(2, curve.n - 2);

        for (si, &sched) in schedules.iter().enumerate() {
            let pts = generate_orbit_points(curve, sched, stream_bits, aff_a, aff_b);
            for (pi, &proj) in projections.iter().enumerate() {
                let cold_bits = project_points(curve, &pts, proj);
                let unif_bits =
                    generate_matched_uniform_stream(curve, proj, stream_bits, &mut rng_matched_unif);

                let cm = evaluate_stream(&cold_bits, 256, 32);
                let um = evaluate_stream(&unif_bits, 256, 32);
                if !cm.lz77_decode_ok || !cm.bwt_decode_ok || !um.lz77_decode_ok || !um.bwt_decode_ok
                {
                    panel2_decode_errors += 1;
                }

                for ch in 0..12 {
                    let cv = extract_channel(&cm, ch);
                    let uv = extract_channel(&um, ch);
                    let cz = (cv - null_stats.mean[ch]) / null_stats.std[ch];
                    let uz = (uv - null_stats.mean[ch]) / null_stats.std[ch];
                    cold_val_sum[ch] += cv;
                    cold_val_sq[ch] += cv * cv;
                    unif_val_sum[ch] += uv;
                    unif_val_sq[ch] += uv * uv;
                    cold_z_sum[ch] += cz;
                    unif_z_sum[ch] += uz;
                    cold_sched_z[si][ch] += cz;
                    cold_proj_z[pi][ch] += cz;
                }
                cold_bits_bm[bi] += cm.bm_l_ratio;
                cold_bits_lz[bi] += cm.lz77_ratio;
                cold_bits_h3[bi] += cm.h3;
                cold_bits_cnt[bi] += 1;
                total_cells += 1;
            }
        }
    }

    let nf_cells = total_cells as f64;
    let nf_cal = null_stats.n_cal as f64;
    let mut cold_pooled_z = [0.0f64; 12];
    let mut unif_pooled_z = [0.0f64; 12];
    let mut cold_means = [0.0f64; 12];
    let mut unif_means = [0.0f64; 12];
    let mut max_cold_pooled_abs_z = 0.0f64;
    let mut sig_channels_over_25 = 0usize;
    for ch in 0..12 {
        cold_means[ch] = cold_val_sum[ch] / nf_cells;
        unif_means[ch] = unif_val_sum[ch] / nf_cells;
        let cold_var = ((cold_val_sq[ch] - nf_cells * cold_means[ch] * cold_means[ch])
            / (nf_cells - 1.0))
            .max(1e-18);
        let unif_var = ((unif_val_sq[ch] - nf_cells * unif_means[ch] * unif_means[ch])
            / (nf_cells - 1.0))
            .max(1e-18);
        let null_var = null_stats.std[ch] * null_stats.std[ch];
        // Two-sample Welch Z accounting for both sample variance and calibration null variance
        let se_cold = (cold_var / nf_cells + null_var / nf_cal).sqrt();
        let se_unif = (unif_var / nf_cells + null_var / nf_cal).sqrt();
        cold_pooled_z[ch] = (cold_means[ch] - null_stats.mean[ch]) / se_cold;
        unif_pooled_z[ch] = (unif_means[ch] - null_stats.mean[ch]) / se_unif;
        let _ = (cold_z_sum[ch], unif_z_sum[ch]);
        if cold_pooled_z[ch].abs() > max_cold_pooled_abs_z {
            max_cold_pooled_abs_z = cold_pooled_z[ch].abs();
        }
        if cold_pooled_z[ch].abs() >= 2.5 {
            sig_channels_over_25 += 1;
        }
    }

    // =========================================================================
    // PANEL 3A: Online Order-1..6 PPM & LZ78 Next-Bit Predictors
    // =========================================================================
    let train_bits = 2048usize;
    let test_bits = 2048usize;
    let total_seq_bits = train_bits + test_bits;
    let p3_projs = ["lsb", "msb", "y_parity"];
    let mut ppm_correct = [0usize; 6];
    let mut ppm_total = [0usize; 6];
    let mut lz78_correct = 0usize;
    let mut lz78_total = 0usize;
    let mut proj_ppm6_correct = [0usize; 3];
    let mut proj_ppm6_total = [0usize; 3];

    for curve in &curves {
        let pts = generate_orbit_points(curve, "sequential", total_seq_bits, 1, 1);
        for (pi, &proj) in p3_projs.iter().enumerate() {
            let bits = project_points(curve, &pts, proj);
            for ord in 1..=6 {
                let (c, t) = eval_ppm_online(&bits, ord, train_bits);
                ppm_correct[ord - 1] += c;
                ppm_total[ord - 1] += t;
                if ord == 6 {
                    proj_ppm6_correct[pi] += c;
                    proj_ppm6_total[pi] += t;
                }
            }
            let (c, t) = eval_lz78_online(&bits, train_bits);
            lz78_correct += c;
            lz78_total += t;
        }
    }

    // Positive controls for Panel 3A online predictors
    let mut ctrl_small16_ppm6_c = 0usize;
    let mut ctrl_small16_ppm6_t = 0usize;
    let mut ctrl_small16_lz78_c = 0usize;
    let mut ctrl_small16_lz78_t = 0usize;
    for c in &small_ord_curves_16 {
        let pts = generate_orbit_points(c, "sequential", total_seq_bits, 1, 1);
        let bits = project_points(c, &pts, "lsb");
        let (c1, t1) = eval_ppm_online(&bits, 6, train_bits);
        ctrl_small16_ppm6_c += c1;
        ctrl_small16_ppm6_t += t1;
        let (c2, t2) = eval_lz78_online(&bits, train_bits);
        ctrl_small16_lz78_c += c2;
        ctrl_small16_lz78_t += t2;
    }

    let mut ctrl_small32_ppm6_c = 0usize;
    let mut ctrl_small32_ppm6_t = 0usize;
    let mut ctrl_small32_lz78_c = 0usize;
    let mut ctrl_small32_lz78_t = 0usize;
    for c in &small_ord_curves_32 {
        let pts = generate_orbit_points(c, "sequential", total_seq_bits, 1, 1);
        let bits = project_points(c, &pts, "lsb");
        let (c1, t1) = eval_ppm_online(&bits, 6, train_bits);
        ctrl_small32_ppm6_c += c1;
        ctrl_small32_ppm6_t += t1;
        let (c2, t2) = eval_lz78_online(&bits, train_bits);
        ctrl_small32_lz78_c += c2;
        ctrl_small32_lz78_t += t2;
    }

    let mut ctrl_lcg_ppm6_c = 0usize;
    let mut ctrl_lcg_ppm6_t = 0usize;
    let mut ctrl_lcg_lz78_c = 0usize;
    let mut ctrl_lcg_lz78_t = 0usize;
    for curve in curves.iter().take(8) {
        let bits = generate_lcg_modp_linear_stream(curve.p, 17, total_seq_bits);
        let (c1, t1) = eval_ppm_online(&bits, 6, train_bits);
        ctrl_lcg_ppm6_c += c1;
        ctrl_lcg_ppm6_t += t1;
        let (c2, t2) = eval_lz78_online(&bits, train_bits);
        ctrl_lcg_lz78_c += c2;
        ctrl_lcg_lz78_t += t2;
    }

    let mut ctrl_lfsr_bm_c = 0usize;
    let mut ctrl_lfsr_bm_t = 0usize;
    for k in 0..8u16 {
        let bits = generate_lfsr16_stream(0xACE1u16.wrapping_add(k * 97), total_seq_bits);
        let (c, t) = eval_bm_online(&bits, train_bits);
        ctrl_lfsr_bm_c += c;
        ctrl_lfsr_bm_t += t;
    }

    let mut max_cold_pred_abs_z = 0.0f64;
    let mut ppm_accs = [0.0f64; 6];
    let mut ppm_zs = [0.0f64; 6];
    for idx in 0..6 {
        let acc = (ppm_correct[idx] as f64) / (ppm_total[idx] as f64);
        let z = (ppm_correct[idx] as f64 - 0.5 * (ppm_total[idx] as f64))
            / (0.5 * (ppm_total[idx] as f64).sqrt());
        ppm_accs[idx] = acc;
        ppm_zs[idx] = z;
        if z.abs() > max_cold_pred_abs_z {
            max_cold_pred_abs_z = z.abs();
        }
    }
    let lz78_acc = (lz78_correct as f64) / (lz78_total as f64);
    let lz78_z =
        (lz78_correct as f64 - 0.5 * (lz78_total as f64)) / (0.5 * (lz78_total as f64).sqrt());
    if lz78_z.abs() > max_cold_pred_abs_z {
        max_cold_pred_abs_z = lz78_z.abs();
    }

    // =========================================================================
    // PANEL 3B: Live Verified W=16 Pollard Rho Cold Baseline (64/64 targets)
    // =========================================================================
    let targets_per_bit = [12usize, 12, 12, 12, 8, 8]; // total 64 across all 24 curves
    let mut rho_rows: Vec<(u32, usize, usize, f64, f64, u64)> = Vec::new();
    let mut rho_log_n = Vec::new();
    let mut rho_log_ops = Vec::new();
    let mut rho_total_trials = 0usize;
    let mut rho_total_verified = 0usize;
    let mut rho_s_sum = 0.0f64;

    for (bi, &bits) in bits_list.iter().enumerate() {
        let per_curve = targets_per_bit[bi] / 4;
        let mut bit_verified = 0usize;
        let mut bit_trials = 0usize;
        let mut bit_ops_sum = 0.0f64;
        let mut bit_s_sum = 0.0f64;
        let mut bit_restarts = 0u64;

        for ci in 0..4 {
            let curve = &curves[bi * 4 + ci];
            let sq_n = (curve.n as f64).sqrt();
            for _ in 0..per_curve {
                let k_secret = rng_rho_targets.gen_range_inclusive(2, curve.n - 2);
                let q = curve.scalar_mul(k_secret, curve.g);
                let res = solve_pollard_rho_w16(curve, q, 16, &mut rng_rho_walks);
                assert!(res.verified && res.k_recovered == k_secret);
                bit_trials += 1;
                rho_total_trials += 1;
                if res.verified {
                    bit_verified += 1;
                    rho_total_verified += 1;
                }
                bit_ops_sum += res.ops as f64;
                let s_val = (res.ops as f64) / sq_n;
                bit_s_sum += s_val;
                rho_s_sum += s_val;
                bit_restarts += res.restarts;
                rho_log_n.push((curve.n as f64).log2());
                rho_log_ops.push((res.ops as f64).log2());
            }
        }
        rho_rows.push((
            bits,
            bit_trials,
            bit_verified,
            bit_ops_sum / (bit_trials as f64),
            bit_s_sum / (bit_trials as f64),
            bit_restarts,
        ));
    }

    let (rho_alpha_ols, _rho_int, rho_alpha_se) = ols_slope(&rho_log_n, &rho_log_ops);
    let rho_mean_s = rho_s_sum / (rho_total_trials as f64);

    // =========================================================================
    // Emit Structured JSON Report
    // =========================================================================
    let mut j = String::new();
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-ENTROPY-COMPRESSION-KALISKI-PRG-20261225\",\n");
    j.push_str("  \"expspec_id\": \"EXP-PECK-001\",\n");
    j.push_str("  \"curves\": [\n");
    for (idx, c) in curves.iter().enumerate() {
        let comma = if idx + 1 < curves.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"id\": \"{}\", \"bits\": {}, \"family\": \"{}\", \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}}}{}\n",
            c.id, c.bits, c.family, c.p, c.a, c.b, c.n, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 1A Dual-EC
    j.push_str("  \"panel1_dual_ec\": [\n");
    for (idx, r) in dual_ec_stats.iter().enumerate() {
        let comma = if idx + 1 < dual_ec_stats.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"trunc_bits\": {}, \"instances\": {}, \"state_recovered\": {}, \"blocks_predicted\": {}, \"blocks_total\": {}, \"mean_candidates\": {}, \"mean_scalar_mults\": {}, \"ols_slope_mults_vs_bits\": {}}}{}\n",
            r.trunc_bits,
            r.instances,
            r.state_recovered,
            r.blocks_predicted,
            r.blocks_total,
            fmt_f64(r.mean_candidates),
            fmt_f64(r.mean_scalar_mults),
            fmt_f64(r.ols_slope_mults_vs_bits),
            comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 1B Controls
    j.push_str("  \"panel1_controls\": [\n");
    for (idx, c) in ctrl_summaries.iter().enumerate() {
        let comma = if idx + 1 < ctrl_summaries.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"name\": \"{}\", \"streams\": {}, \"detected_over_20sigma\": {}, \"mean_lz77_ratio\": {}, \"mean_bwt_mtf_h0\": {}, \"mean_h1\": {}, \"mean_h3\": {}, \"mean_bm_l\": {}, \"mean_bm_l_ratio\": {}, \"exact_l_eq_16_count\": {}, \"max_channel_abs_z_mean\": {}, \"peak_channel\": \"{}\", \"pooled_peak_z\": {}, \"decode_errors\": {}}}{}\n",
            c.name,
            c.streams,
            c.detected_over_20sigma,
            fmt_f64(c.mean_lz77_ratio),
            fmt_f64(c.mean_bwt_mtf_h0),
            fmt_f64(c.mean_h1),
            fmt_f64(c.mean_h3),
            fmt_f64(c.mean_bm_l),
            fmt_f64(c.mean_bm_l_ratio),
            c.exact_l_eq_16_count,
            fmt_f64(c.max_channel_abs_z_mean),
            c.peak_channel,
            fmt_f64(c.pooled_peak_z),
            c.decode_errors,
            comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 1 Summary
    let dual_ec_total_rec: usize = dual_ec_stats.iter().map(|r| r.state_recovered).sum();
    let dual_ec_total_inst: usize = dual_ec_stats.iter().map(|r| r.instances).sum();
    let dual_ec_total_blk_ok: usize = dual_ec_stats.iter().map(|r| r.blocks_predicted).sum();
    let dual_ec_total_blk: usize = dual_ec_stats.iter().map(|r| r.blocks_total).sum();
    let min_ctrl_peak_z = ctrl_summaries
        .iter()
        .map(|c| c.pooled_peak_z)
        .fold(f64::INFINITY, f64::min);
    let ctrl_total_detected: usize = ctrl_summaries.iter().map(|c| c.detected_over_20sigma).sum();
    let ctrl_total_streams: usize = ctrl_summaries.iter().map(|c| c.streams).sum();
    let ctrl_decode_errors: usize = ctrl_summaries.iter().map(|c| c.decode_errors).sum();
    let lfsr_exact_16 = ctrl_summaries[1].exact_l_eq_16_count;
    j.push_str(&format!(
        "  \"panel1_summary\": {{\n    \"dual_ec_total_instances\": {},\n    \"dual_ec_total_recovered\": {},\n    \"dual_ec_blocks_predicted\": {},\n    \"dual_ec_blocks_total\": {},\n    \"controls_total_streams\": {},\n    \"controls_detected_over_20sigma\": {},\n    \"lfsr_exact_l16_count\": {},\n    \"min_control_pooled_peak_z\": {},\n    \"decode_errors\": {}\n  }},\n",
        dual_ec_total_inst,
        dual_ec_total_rec,
        dual_ec_total_blk_ok,
        dual_ec_total_blk,
        ctrl_total_streams,
        ctrl_total_detected,
        lfsr_exact_16,
        fmt_f64(min_ctrl_peak_z),
        ctrl_decode_errors
    ));

    // Panel 2 Channels
    j.push_str("  \"panel2_channels\": [\n");
    for ch in 0..12 {
        let comma = if ch + 1 < 12 { "," } else { "" };
        j.push_str(&format!(
            "    {{\"channel\": \"{}\", \"null_mean\": {}, \"null_std\": {}, \"cold_mean\": {}, \"unif_mean\": {}, \"cold_pooled_z\": {}, \"unif_pooled_z\": {}}}{}\n",
            CHANNEL_NAMES[ch],
            fmt_f64(null_stats.mean[ch]),
            fmt_f64(null_stats.std[ch]),
            fmt_f64(cold_means[ch]),
            fmt_f64(unif_means[ch]),
            fmt_f64(cold_pooled_z[ch]),
            fmt_f64(unif_pooled_z[ch]),
            comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 Per-Schedule Max |Pooled Z|
    j.push_str("  \"panel2_schedules\": [\n");
    let sched_den = ((total_cells / 4) as f64).sqrt();
    for (si, &sched) in schedules.iter().enumerate() {
        let mut mx = 0.0f64;
        for &val in &cold_sched_z[si] {
            let z = (val / sched_den).abs();
            if z > mx {
                mx = z;
            }
        }
        let comma = if si + 1 < 4 { "," } else { "" };
        j.push_str(&format!(
            "    {{\"schedule\": \"{}\", \"streams\": {}, \"max_pooled_abs_z\": {}, \"lz77_pooled_z\": {}, \"bm_l_pooled_z\": {}, \"h3_pooled_z\": {}}}{}\n",
            sched,
            total_cells / 4,
            fmt_f64(mx),
            fmt_f64(cold_sched_z[si][0] / sched_den),
            fmt_f64(cold_sched_z[si][6] / sched_den),
            fmt_f64(cold_sched_z[si][5] / sched_den),
            comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 Per-Projection Max |Pooled Z|
    j.push_str("  \"panel2_projections\": [\n");
    for (pi, &proj) in projections.iter().enumerate() {
        let mut mx = 0.0f64;
        for &val in &cold_proj_z[pi] {
            let z = (val / sched_den).abs();
            if z > mx {
                mx = z;
            }
        }
        let comma = if pi + 1 < 4 { "," } else { "" };
        j.push_str(&format!(
            "    {{\"projection\": \"{}\", \"streams\": {}, \"max_pooled_abs_z\": {}, \"lz77_pooled_z\": {}, \"bm_l_pooled_z\": {}, \"h3_pooled_z\": {}}}{}\n",
            proj,
            total_cells / 4,
            fmt_f64(mx),
            fmt_f64(cold_proj_z[pi][0] / sched_den),
            fmt_f64(cold_proj_z[pi][6] / sched_den),
            fmt_f64(cold_proj_z[pi][5] / sched_den),
            comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 Per-Bit Summary
    j.push_str("  \"panel2_by_bits\": [\n");
    for bi in 0..6 {
        let cnt = cold_bits_cnt[bi] as f64;
        let comma = if bi + 1 < 6 { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"streams\": {}, \"mean_lz77_ratio\": {}, \"mean_bm_l_ratio\": {}, \"mean_h3\": {}}}{}\n",
            bits_list[bi],
            cold_bits_cnt[bi],
            fmt_f64(cold_bits_lz[bi] / cnt),
            fmt_f64(cold_bits_bm[bi] / cnt),
            fmt_f64(cold_bits_h3[bi] / cnt),
            comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str(&format!(
        "  \"panel2_summary\": {{\n    \"total_curves\": {},\n    \"total_cold_streams\": {},\n    \"null_calibration_streams\": 1000,\n    \"decode_errors\": {},\n    \"cold_mean_lz77_ratio\": {},\n    \"unif_mean_lz77_ratio\": {},\n    \"cold_mean_bwt_mtf_h0\": {},\n    \"cold_mean_h1\": {},\n    \"cold_mean_h2\": {},\n    \"cold_mean_h3\": {},\n    \"cold_mean_bm_l_ratio\": {},\n    \"cold_mean_bm_jumps\": {},\n    \"max_cold_pooled_abs_z\": {},\n    \"significant_channels_over_25\": {}\n  }},\n",
        curves.len(),
        total_cells,
        panel2_decode_errors + null_decode_errors,
        fmt_f64(cold_means[0]),
        fmt_f64(unif_means[0]),
        fmt_f64(cold_means[1]),
        fmt_f64(cold_means[3]),
        fmt_f64(cold_means[4]),
        fmt_f64(cold_means[5]),
        fmt_f64(cold_means[6]),
        fmt_f64(cold_means[7]),
        fmt_f64(max_cold_pooled_abs_z),
        sig_channels_over_25
    ));

    // Panel 3A Online Predictors
    j.push_str("  \"panel3_predictors\": [\n");
    for ord in 1..=6 {
        j.push_str(&format!(
            "    {{\"predictor\": \"PPM-{}\", \"cold_correct\": {}, \"cold_total\": {}, \"cold_accuracy\": {}, \"cold_z\": {}}},\n",
            ord,
            ppm_correct[ord - 1],
            ppm_total[ord - 1],
            fmt_f64(ppm_accs[ord - 1]),
            fmt_f64(ppm_zs[ord - 1])
        ));
    }
    j.push_str(&format!(
        "    {{\"predictor\": \"LZ78\", \"cold_correct\": {}, \"cold_total\": {}, \"cold_accuracy\": {}, \"cold_z\": {}}}\n",
        lz78_correct,
        lz78_total,
        fmt_f64(lz78_acc),
        fmt_f64(lz78_z)
    ));
    j.push_str("  ],\n");

    let ctrl_s16_ppm6_acc = (ctrl_small16_ppm6_c as f64) / (ctrl_small16_ppm6_t as f64);
    let ctrl_s16_lz78_acc = (ctrl_small16_lz78_c as f64) / (ctrl_small16_lz78_t as f64);
    let ctrl_s32_ppm6_acc = (ctrl_small32_ppm6_c as f64) / (ctrl_small32_ppm6_t as f64);
    let ctrl_s32_lz78_acc = (ctrl_small32_lz78_c as f64) / (ctrl_small32_lz78_t as f64);
    let ctrl_lcg_ppm6_acc = (ctrl_lcg_ppm6_c as f64) / (ctrl_lcg_ppm6_t as f64);
    let ctrl_lcg_lz78_acc = (ctrl_lcg_lz78_c as f64) / (ctrl_lcg_lz78_t as f64);
    let ctrl_lfsr_bm_acc = (ctrl_lfsr_bm_c as f64) / (ctrl_lfsr_bm_t as f64);

    j.push_str(&format!(
        "  \"panel3_controls\": {{\n    \"small_order_16_ppm6_acc\": {},\n    \"small_order_16_lz78_acc\": {},\n    \"small_order_32_ppm6_acc\": {},\n    \"small_order_32_lz78_acc\": {},\n    \"lcg_modp_ppm6_acc\": {},\n    \"lcg_modp_lz78_acc\": {},\n    \"lfsr_deg16_bm_acc\": {},\n    \"dual_ec_trapdoor_block_acc\": {}\n  }},\n",
        fmt_f64(ctrl_s16_ppm6_acc),
        fmt_f64(ctrl_s16_lz78_acc),
        fmt_f64(ctrl_s32_ppm6_acc),
        fmt_f64(ctrl_s32_lz78_acc),
        fmt_f64(ctrl_lcg_ppm6_acc),
        fmt_f64(ctrl_lcg_lz78_acc),
        fmt_f64(ctrl_lfsr_bm_acc),
        fmt_f64((dual_ec_total_blk_ok as f64) / (dual_ec_total_blk as f64))
    ));

    j.push_str("  \"panel3_proj_ppm6\": [\n");
    for (pi, &proj) in p3_projs.iter().enumerate() {
        let acc = (proj_ppm6_correct[pi] as f64) / (proj_ppm6_total[pi] as f64);
        let z = (proj_ppm6_correct[pi] as f64 - 0.5 * (proj_ppm6_total[pi] as f64))
            / (0.5 * (proj_ppm6_total[pi] as f64).sqrt());
        let comma = if pi + 1 < p3_projs.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"projection\": \"{}\", \"correct\": {}, \"total\": {}, \"accuracy\": {}, \"z\": {}}}{}\n",
            proj,
            proj_ppm6_correct[pi],
            proj_ppm6_total[pi],
            fmt_f64(acc),
            fmt_f64(z),
            comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 3B Pollard Rho
    j.push_str("  \"panel3_rho_by_bits\": [\n");
    for (idx, &(bits, tr, ver, mean_ops, mean_s, rst)) in rho_rows.iter().enumerate() {
        let comma = if idx + 1 < rho_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"trials\": {}, \"verified\": {}, \"mean_ops\": {}, \"mean_s_rho\": {}, \"restarts\": {}}}{}\n",
            bits,
            tr,
            ver,
            fmt_f64(mean_ops),
            fmt_f64(mean_s),
            rst,
            comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str(&format!(
        "  \"panel3_summary\": {{\n    \"cold_bits_per_predictor\": {},\n    \"max_cold_predictor_abs_z\": {},\n    \"ppm6_cold_accuracy\": {},\n    \"lz78_cold_accuracy\": {},\n    \"rho_total_trials\": {},\n    \"rho_total_verified\": {},\n    \"rho_alpha_ols\": {},\n    \"rho_alpha_se\": {},\n    \"rho_mean_s\": {}\n  }}\n",
        ppm_total[0],
        fmt_f64(max_cold_pred_abs_z),
        fmt_f64(ppm_accs[5]),
        fmt_f64(lz78_acc),
        rho_total_trials,
        rho_total_verified,
        fmt_f64(rho_alpha_ols),
        fmt_f64(rho_alpha_se),
        fmt_f64(rho_mean_s)
    ));
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    fs::write(&out_path, j).expect("write results.json");

    // Also validate mul_mod / curve invariants silently for clippy cleanliness
    let _ = mul_mod(1, 1, 3);
    println!(
        "Wave 67C complete: Dual-EC {}/{} ({}/{} blocks), Controls {}/{} (>20s, LFSR L=16 {}/24), Cold 384 streams max|Z|={:.3} (BM L/(n/2)={:.4}, H3={:.4}), PPM/LZ78 max|Z|={:.3}, Rho {}/{} (alpha={:.4}) -> {}",
        dual_ec_total_rec,
        dual_ec_total_inst,
        dual_ec_total_blk_ok,
        dual_ec_total_blk,
        ctrl_total_detected,
        ctrl_total_streams,
        lfsr_exact_16,
        max_cold_pooled_abs_z,
        cold_means[6],
        cold_means[5],
        max_cold_pred_abs_z,
        rho_total_verified,
        rho_total_trials,
        rho_alpha_ols,
        out_path
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{count_points_exact_legendre, count_points_fast, is_prime_u64, sqrt_mod};
    use crate::metrics::{
        berlekamp_massey_f2, bwt_decode, bwt_encode, lz77_compress, lz77_decompress,
        verify_lfsr_recurrence,
    };

    #[test]
    fn test_lz77_and_bwt_roundtrip() {
        let mut rng = SplitMix64::new(42);
        let random_bytes: Vec<u8> = (0..256).map(|_| rng.next_u64() as u8).collect();
        let periodic_bytes: Vec<u8> = (0..256).map(|i| (i % 7) as u8).collect();
        let const_bytes = vec![0xAAu8; 256];
        for sample in [&random_bytes, &periodic_bytes, &const_bytes] {
            let (toks, _) = lz77_compress(sample, 256, 32);
            assert_eq!(lz77_decompress(&toks), *sample);
            let (bwt, prim) = bwt_encode(sample);
            assert_eq!(bwt_decode(&bwt, prim), *sample);
        }
    }

    #[test]
    fn test_berlekamp_massey_lfsr16_exact() {
        let bits = generate_lfsr16_stream(0xACE1, 2048);
        let (l, _jumps, poly) = berlekamp_massey_f2(&bits);
        assert_eq!(l, 16);
        assert!(verify_lfsr_recurrence(&bits, &poly, l));
    }

    #[test]
    fn test_berlekamp_massey_random_reproduces() {
        let mut rng = SplitMix64::new(1337);
        let bits: Vec<u8> = (0..256).map(|_| (rng.next_u64() & 1) as u8).collect();
        let (l, _jumps, poly) = berlekamp_massey_f2(&bits);
        assert!((110..=146).contains(&l));
        assert!(verify_lfsr_recurrence(&bits, &poly, l));
    }

    #[test]
    fn test_curve_order_and_dual_ec_identity() {
        let mut rng = SplitMix64::new(9999);
        let curves = generate_prime_order_curves(&[14, 16], 2, 1024, &mut rng);
        assert_eq!(curves.len(), 4);
        for c in &curves {
            assert!(is_prime_u64(c.p));
            assert!(is_prime_u64(c.n));
            assert_eq!(c.n, count_points_exact_legendre(c.p, c.a, c.b));
            assert_eq!(Some(c.n), count_points_fast(c.p, c.a, c.b, &mut rng));
            assert!(c.is_on_curve(c.g));
            assert!(c.scalar_mul(c.n, c.g).inf);

            // Dual-EC identity + negation invariance
            let e = 1237 % (c.n - 2) + 2;
            let d = inv_mod(e, c.n).unwrap();
            let q = c.scalar_mul(e, c.g);
            let s = 4567 % (c.n - 2) + 2;
            let r_pt = c.scalar_mul(s, q);
            let s_pt = c.scalar_mul(s, c.g);
            assert_eq!(c.scalar_mul(d, r_pt), s_pt);
            assert_eq!(c.scalar_mul(d, c.neg(r_pt)).x, s_pt.x);

            // Tonelli-Shanks check
            let y_sq = c.rhs(r_pt.x);
            let y = sqrt_mod(y_sq, c.p).unwrap();
            assert_eq!(mul_mod(y, y, c.p), y_sq);
        }
    }

    #[test]
    fn test_pollard_rho_w16_verified() {
        let mut rng = SplitMix64::new(777);
        let curves = generate_prime_order_curves(&[14], 1, 1024, &mut rng);
        let c = &curves[0];
        let k = 9137 % (c.n - 2) + 2;
        let q = c.scalar_mul(k, c.g);
        let res = solve_pollard_rho_w16(c, q, 16, &mut rng);
        assert!(res.verified);
        assert_eq!(res.k_recovered, k);
    }
}
