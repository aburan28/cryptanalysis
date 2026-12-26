#![forbid(unsafe_code)]

use prime_gs_approx_lw::{
    audit_shift_overlap, berlekamp_welch_decode, gs_list_decode_poly, gs_list_decode_rational,
    lagrange_interpolate, mean_and_std, ols_fit, pollard_rho_w16, sample_prime_bits,
    sample_prime_order_curve, two_sample_z, Field, Point, Poly, SplitMix64,
};
use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ============================================================================
// Minimal Zero-Dependency JSON Parser for SEEDS.json
// ============================================================================

#[derive(Clone, Debug)]
enum JVal {
    Num(i64),
    Str(String),
    Arr(Vec<JVal>),
    Obj(HashMap<String, JVal>),
}

impl JVal {
    fn as_u64(&self) -> u64 {
        match self {
            JVal::Num(n) => *n as u64,
            _ => panic!("expected number in SEEDS.json"),
        }
    }
    fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }
    fn as_str(&self) -> &str {
        match self {
            JVal::Str(s) => s,
            _ => panic!("expected string in SEEDS.json"),
        }
    }
    fn as_arr(&self) -> &[JVal] {
        match self {
            JVal::Arr(a) => a,
            _ => panic!("expected array in SEEDS.json"),
        }
    }
    fn get(&self, key: &str) -> &JVal {
        match self {
            JVal::Obj(m) => m.get(key).unwrap_or_else(|| panic!("missing key {key}")),
            _ => panic!("expected object in SEEDS.json"),
        }
    }
}

struct Parser<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> Parser<'a> {
    fn skip_ws(&mut self) {
        while self.i < self.b.len() && matches!(self.b[self.i], b' ' | b'\n' | b'\r' | b'\t') {
            self.i += 1;
        }
    }
    fn parse(&mut self) -> JVal {
        self.skip_ws();
        match self.b[self.i] {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => JVal::Str(self.parse_str()),
            _ => self.parse_num(),
        }
    }
    fn parse_str(&mut self) -> String {
        assert_eq!(self.b[self.i], b'"');
        self.i += 1;
        let start = self.i;
        while self.b[self.i] != b'"' {
            self.i += 1;
        }
        let s = std::str::from_utf8(&self.b[start..self.i])
            .unwrap()
            .to_string();
        self.i += 1;
        s
    }
    fn parse_num(&mut self) -> JVal {
        let start = self.i;
        if self.b[self.i] == b'-' {
            self.i += 1;
        }
        while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
            self.i += 1;
        }
        let s = std::str::from_utf8(&self.b[start..self.i]).unwrap();
        JVal::Num(s.parse::<i64>().unwrap())
    }
    fn parse_arr(&mut self) -> JVal {
        assert_eq!(self.b[self.i], b'[');
        self.i += 1;
        let mut arr = Vec::new();
        loop {
            self.skip_ws();
            if self.b[self.i] == b']' {
                self.i += 1;
                return JVal::Arr(arr);
            }
            arr.push(self.parse());
            self.skip_ws();
            if self.b[self.i] == b',' {
                self.i += 1;
            }
        }
    }
    fn parse_obj(&mut self) -> JVal {
        assert_eq!(self.b[self.i], b'{');
        self.i += 1;
        let mut map = HashMap::new();
        loop {
            self.skip_ws();
            if self.b[self.i] == b'}' {
                self.i += 1;
                return JVal::Obj(map);
            }
            let k = self.parse_str();
            self.skip_ws();
            assert_eq!(self.b[self.i], b':');
            self.i += 1;
            let v = self.parse();
            map.insert(k, v);
            self.skip_ws();
            if self.b[self.i] == b',' {
                self.i += 1;
            }
        }
    }
}

fn parse_json(src: &str) -> JVal {
    let mut p = Parser {
        b: src.as_bytes(),
        i: 0,
    };
    p.parse()
}

// ============================================================================
// Experiment Panels 1A, 1B, 2, and 3
// ============================================================================

struct Panel1ARow {
    label: String,
    n: usize,
    d: usize,
    s: usize,
    t: usize,
    corruption_pct: f64,
    unique_threshold: f64,
    weighted_deg: usize,
    instances: usize,
    gs_recovered: usize,
    bw_recovered: usize,
    max_hasse_residual: u64,
    mean_wall_ms: f64,
}

struct Panel1BRow {
    curve_idx: usize,
    bits: u32,
    p: u64,
    order: u64,
    k: u64,
    n: usize,
    t: usize,
    corruption_pct: f64,
    recovered_exact: bool,
    k_rec: u64,
    hasse_residual: u64,
    wall_ms: f64,
}

struct Panel2ChannelSummary {
    channel: String,
    total_gs_runs: usize,
    ec_johnson_hits: usize,
    null_johnson_hits: usize,
    ec_extracted_total: usize,
    null_extracted_total: usize,
    ec_max_tau: f64,
    null_max_tau: f64,
    ec_mean_tau_max: f64,
    null_mean_tau_max: f64,
    tau_pooled_z: f64,
    ec_mean_q_roots: f64,
    null_mean_q_roots: f64,
    q_roots_pooled_z: f64,
}

struct Panel3DegSummary {
    deg: usize,
    total_trials: usize,
    lw_ceiling_satisfied: usize,
    cs_identity_satisfied: usize,
    cs_pigeonhole_satisfied: usize,
    mean_agreement: f64,
    max_agreement: usize,
    mean_extra_agreement: f64,
    expected_extra_random: f64,
    mean_lw_ceiling: f64,
    max_ratio_to_ceiling: f64,
    mean_max_shift_overlap: f64,
}

struct Panel3RhoCurveRow {
    curve_idx: usize,
    bits: u32,
    order: u64,
    solves: usize,
    verified: usize,
    mean_ops30: f64,
    mean_steps: f64,
    peak_bytes: usize,
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut idx = 1;
    while idx < args.len() {
        match args[idx].as_str() {
            "--seeds" => {
                seeds_path = args[idx + 1].clone();
                idx += 2;
            }
            "--out" => {
                out_path = args[idx + 1].clone();
                idx += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty());

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = parse_json(&seeds_text);
    let streams = cfg.get("streams");

    let mut rng_cz = SplitMix64::new(streams.get("factor_cz_rng").as_u64());

    // ------------------------------------------------------------------------
    // PANEL 1A: Positive Control — Noisy Reed-Solomon Polynomial List-Decoding
    // ------------------------------------------------------------------------
    let t_p1a = Instant::now();
    let mut rng_p1a_gen = SplitMix64::new(streams.get("panel1a_rs_gen").as_u64());
    let mut rng_p1a_noise = SplitMix64::new(streams.get("panel1a_rs_noise").as_u64());
    let mut p1a_rows = Vec::new();
    let mut p1a_total = 0usize;
    let mut p1a_gs_ok = 0usize;
    let mut p1a_bw_ok = 0usize;
    let mut p1a_max_res = 0u64;

    for block in cfg.get("panel1a_configs").as_arr() {
        let label = block.get("label").as_str().to_string();
        let n = block.get("n").as_usize();
        let d = block.get("d").as_usize();
        let s = block.get("s").as_usize();
        let t = block.get("t").as_usize();
        let instances = block.get("instances").as_usize();
        let prime_bits: Vec<u32> = block
            .get("prime_bits")
            .as_arr()
            .iter()
            .map(|v| v.as_u64() as u32)
            .collect();

        let mut gs_rec = 0usize;
        let mut bw_rec = 0usize;
        let mut block_res = 0u64;
        let mut block_wdeg = 0usize;
        let mut wall_sum_ms = 0.0f64;

        for &bits in prime_bits.iter().take(instances) {
            let p = sample_prime_bits(bits, &mut rng_p1a_gen);
            let f = Field::new(p);
            let mut coeffs = vec![0u64; d + 1];
            for c in coeffs.iter_mut().take(d) {
                *c = rng_p1a_gen.gen_range(p);
            }
            coeffs[d] = 1 + rng_p1a_gen.gen_range(p - 1);
            let planted = Poly::from_coeffs(coeffs, f);

            // Sample n distinct x_i
            let mut xs = Vec::with_capacity(n);
            let mut used = HashSet::with_capacity(n * 2);
            while xs.len() < n {
                let x = rng_p1a_gen.gen_range(p);
                if used.insert(x) {
                    xs.push(x);
                }
            }
            // Choose t uncorrupted indices
            let mut perm: Vec<usize> = (0..n).collect();
            rng_p1a_noise.shuffle(&mut perm);
            let good_set: HashSet<usize> = perm.into_iter().take(t).collect();
            let mut pts = Vec::with_capacity(n);
            for (i, &x) in xs.iter().enumerate() {
                let true_y = planted.eval(x, f);
                let y = if good_set.contains(&i) {
                    true_y
                } else {
                    let mut noise = rng_p1a_noise.gen_range(p);
                    while noise == true_y {
                        noise = rng_p1a_noise.gen_range(p);
                    }
                    noise
                };
                pts.push((x, y));
            }

            // Baseline Berlekamp-Welch unique decoding
            if let Some(bw_poly) = berlekamp_welch_decode(&pts, d, f) {
                if bw_poly == planted {
                    bw_rec += 1;
                }
            }

            // Exact multiplicity-s Guruswami-Sudan list-decoding
            let ti = Instant::now();
            let res = gs_list_decode_poly(&pts, d, s, f, &mut rng_cz);
            wall_sum_ms += ti.elapsed().as_secs_f64() * 1e3;
            block_wdeg = res.weighted_deg;
            block_res = block_res.max(res.hasse_max_residual);
            if res
                .extracted
                .iter()
                .any(|(g, agree)| g == &planted && *agree == t)
            {
                gs_rec += 1;
            }
        }

        p1a_total += instances;
        p1a_gs_ok += gs_rec;
        p1a_bw_ok += bw_rec;
        p1a_max_res = p1a_max_res.max(block_res);
        p1a_rows.push(Panel1ARow {
            label,
            n,
            d,
            s,
            t,
            corruption_pct: 100.0 * (n - t) as f64 / (n as f64),
            unique_threshold: (n + d) as f64 / 2.0,
            weighted_deg: block_wdeg,
            instances,
            gs_recovered: gs_rec,
            bw_recovered: bw_rec,
            max_hasse_residual: block_res,
            mean_wall_ms: wall_sum_ms / instances as f64,
        });
    }
    let p1a_wall_s = t_p1a.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // PANEL 1B: Positive Control — Noisy Rational Small-k Lattes List-Decoding
    // ------------------------------------------------------------------------
    let t_p1b = Instant::now();
    let mut rng_p1b_curve = SplitMix64::new(streams.get("panel1b_curve_gen").as_u64());
    let mut rng_p1b_noise = SplitMix64::new(streams.get("panel1b_lattes_noise").as_u64());
    let p1b_bits: Vec<u32> = cfg
        .get("panel1b_curve_bits")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p1b_params = cfg.get("panel1b_params");
    let k2_n = p1b_params.get("k2_n").as_usize();
    let k2_t = p1b_params.get("k2_t").as_usize();
    let k2_s = p1b_params.get("k2_s").as_usize();
    let k2_ell = p1b_params.get("k2_ell").as_usize();
    let k2_dx = p1b_params.get("k2_dx").as_usize();
    let k3_n = p1b_params.get("k3_n").as_usize();
    let k3_t = p1b_params.get("k3_t").as_usize();
    let k3_s = p1b_params.get("k3_s").as_usize();
    let k3_ell = p1b_params.get("k3_ell").as_usize();
    let k3_dx = p1b_params.get("k3_dx").as_usize();

    let mut p1b_rows = Vec::new();
    let mut p1b_total = 0usize;
    let mut p1b_exact_ok = 0usize;
    let mut p1b_max_res = 0u64;

    for (c_idx, &bits) in p1b_bits.iter().enumerate() {
        let curve = sample_prime_order_curve(bits, false, &mut rng_p1b_curve);
        for &k in &[2u64, 3u64] {
            let (n, t, s, ell, dx, d_max) = if k == 2 {
                (k2_n, k2_t, k2_s, k2_ell, k2_dx, 4usize)
            } else {
                (k3_n, k3_t, k3_s, k3_ell, k3_dx, 9usize)
            };
            let (u_true, v_true) = curve.lattes_map(k);
            // Collect n pairs (x([i]P), x([i]Q)) with Q=[k]P, distinct x, nonzero v(x)
            let q_pt = curve.mul_scalar(curve.gen, k);
            let mut raw_pairs = Vec::with_capacity(n);
            let mut seen_x = HashSet::with_capacity(n * 2);
            let mut cur_p = curve.gen;
            let mut cur_q = q_pt;
            while raw_pairs.len() < n {
                if let (Point::Affine(xp, _), Point::Affine(xq, _)) = (cur_p, cur_q) {
                    let vx = v_true.eval(xp, curve.f);
                    if vx != 0 && seen_x.insert(xp) {
                        assert_eq!(curve.f.mul(vx, xq), u_true.eval(xp, curve.f));
                        raw_pairs.push((xp, xq));
                    }
                }
                cur_p = curve.add(cur_p, curve.gen);
                cur_q = curve.add(cur_q, q_pt);
            }
            // Corrupt 60% of pairs with adversarial random F_p values
            let mut perm: Vec<usize> = (0..n).collect();
            rng_p1b_noise.shuffle(&mut perm);
            let good_set: HashSet<usize> = perm.into_iter().take(t).collect();
            let mut noisy_pts = Vec::with_capacity(n);
            for (i, &(xp, xq)) in raw_pairs.iter().enumerate() {
                let y = if good_set.contains(&i) {
                    xq
                } else {
                    let mut noise = rng_p1b_noise.gen_range(curve.f.p);
                    while noise == xq {
                        noise = rng_p1b_noise.gen_range(curve.f.p);
                    }
                    noise
                };
                noisy_pts.push((xp, y));
            }

            let ti = Instant::now();
            let res = gs_list_decode_rational(&noisy_pts, d_max, s, ell, dx, curve.f, &mut rng_cz);
            let wall_ms = ti.elapsed().as_secs_f64() * 1e3;
            p1b_max_res = p1b_max_res.max(res.hasse_max_residual);
            let mut exact_ok = false;
            let mut k_rec = 0u64;
            for (u, v, agree) in &res.extracted {
                if u == &u_true && v == &v_true && *agree == t {
                    exact_ok = true;
                    k_rec = (u.deg() as f64).sqrt().round() as u64;
                    assert_eq!(k_rec * k_rec, u.deg() as u64);
                    break;
                }
            }
            p1b_total += 1;
            if exact_ok {
                p1b_exact_ok += 1;
            }
            p1b_rows.push(Panel1BRow {
                curve_idx: c_idx,
                bits,
                p: curve.f.p,
                order: curve.order,
                k,
                n,
                t,
                corruption_pct: 100.0 * (n - t) as f64 / (n as f64),
                recovered_exact: exact_ok,
                k_rec,
                hasse_residual: res.hasse_max_residual,
                wall_ms,
            });
        }
    }
    let p1b_wall_s = t_p1b.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // PANEL 2: Cold Prime-Order E(F_p) Guruswami-Sudan Audit (24 curves 12..18b)
    // ------------------------------------------------------------------------
    let t_p2 = Instant::now();
    let mut rng_p2_curve = SplitMix64::new(streams.get("panel2_curve_gen").as_u64());
    let mut rng_p2_target = SplitMix64::new(streams.get("panel2_target_q").as_u64());
    let mut rng_p2_null = SplitMix64::new(streams.get("panel2_null_perm").as_u64());
    let mut rng_p2_sub = SplitMix64::new(streams.get("panel2_subset_probe").as_u64());

    let p2_bits: Vec<u32> = cfg
        .get("panel2_curve_bits")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p2_params = cfg.get("panel2_params");
    let p2_n = p2_params.get("n_samples").as_usize();
    let p2_mults: Vec<usize> = p2_params
        .get("multiplicities")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let p2_degs: Vec<usize> = p2_params
        .get("degrees")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let p2_sub_trials = p2_params.get("subset_probe_trials").as_usize();
    let channel_names = [
        "lattes_transfer",
        "shift_relation",
        "scalar_to_coord",
        "coord_to_dlog",
    ];

    let mut p2_curves = Vec::with_capacity(p2_bits.len());
    for &bits in &p2_bits {
        p2_curves.push(sample_prime_order_curve(bits, false, &mut rng_p2_curve));
    }

    // Accumulators per channel
    let mut ch_runs = [0usize; 4];
    let mut ch_ec_jhits = [0usize; 4];
    let mut ch_null_jhits = [0usize; 4];
    let mut ch_ec_ext = [0usize; 4];
    let mut ch_null_ext = [0usize; 4];
    let mut ch_ec_max_tau = [0.0f64; 4];
    let mut ch_null_max_tau = [0.0f64; 4];
    let mut ch_ec_tau_vals: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut ch_null_tau_vals: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut ch_ec_qroots: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut ch_null_qroots: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut p2_max_hasse_res = 0u64;

    for curve in &p2_curves {
        let ord = curve.order;
        let lo_k = (ord / 10).max(5);
        let hi_k = (ord - lo_k).max(lo_k + 1);
        let k_cold = lo_k + rng_p2_target.gen_range(hi_k - lo_k);
        let q_cold = curve.mul_scalar(curve.gen, k_cold);

        // Build 4 cold channels of length p2_n with distinct abscissas
        let mut ch_data: [Vec<(u64, u64)>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        let mut seen_x0 = HashSet::new();
        let mut seen_x1 = HashSet::new();
        let mut seen_x3 = HashSet::new();
        let mut cur_p = curve.gen;
        let mut cur_q = q_cold;
        let mut cur_shift = curve.add(q_cold, curve.gen);
        let mut i_scalar = 1u64;

        while ch_data.iter().any(|v| v.len() < p2_n) {
            if let Point::Affine(xp, _) = cur_p {
                if ch_data[0].len() < p2_n {
                    if let Point::Affine(xq, _) = cur_q {
                        if seen_x0.insert(xp) {
                            ch_data[0].push((xp, xq));
                        }
                    }
                }
                if ch_data[1].len() < p2_n {
                    if let Point::Affine(xs, _) = cur_shift {
                        if seen_x1.insert(xp) {
                            ch_data[1].push((xp, xs));
                        }
                    }
                }
                if ch_data[2].len() < p2_n {
                    ch_data[2].push((i_scalar % curve.f.p, xp));
                }
                if ch_data[3].len() < p2_n && seen_x3.insert(xp) {
                    let sym_dlog = i_scalar.min(ord - i_scalar) % curve.f.p;
                    ch_data[3].push((xp, sym_dlog));
                }
            }
            cur_p = curve.add(cur_p, curve.gen);
            cur_q = curve.add(cur_q, q_cold);
            cur_shift = curve.add(cur_shift, curve.gen);
            i_scalar += 1;
        }

        for ch_idx in 0..4 {
            let ec_pts = &ch_data[ch_idx];
            // Matched random-permutation null: identical x-coordinates, shuffled y-coordinates
            let mut ys_null: Vec<u64> = ec_pts.iter().map(|&(_, y)| y).collect();
            rng_p2_null.shuffle(&mut ys_null);
            let null_pts: Vec<(u64, u64)> = ec_pts
                .iter()
                .zip(ys_null.iter())
                .map(|(&(x, _), &y)| (x, y))
                .collect();

            for &d in &p2_degs {
                // Evaluate subset interpolants for non-degenerate tau_max comparison
                let mut best_ec_sub = 0usize;
                let mut best_null_sub = 0usize;
                for _ in 0..p2_sub_trials {
                    let mut idxs: Vec<usize> = (0..p2_n).collect();
                    rng_p2_sub.shuffle(&mut idxs);
                    let sub_ec: Vec<(u64, u64)> = idxs.iter().take(d + 1).map(|&k| ec_pts[k]).collect();
                    let poly_ec = lagrange_interpolate(&sub_ec, curve.f);
                    let ag_ec = ec_pts
                        .iter()
                        .filter(|&&(x, y)| poly_ec.eval(x, curve.f) == y)
                        .count();
                    best_ec_sub = best_ec_sub.max(ag_ec);

                    let sub_null: Vec<(u64, u64)> =
                        idxs.iter().take(d + 1).map(|&k| null_pts[k]).collect();
                    let poly_null = lagrange_interpolate(&sub_null, curve.f);
                    let ag_null = null_pts
                        .iter()
                        .filter(|&&(x, y)| poly_null.eval(x, curve.f) == y)
                        .count();
                    best_null_sub = best_null_sub.max(ag_null);
                }

                for &s in &p2_mults {
                    ch_runs[ch_idx] += 1;
                    let res_ec = gs_list_decode_poly(ec_pts, d, s, curve.f, &mut rng_cz);
                    let res_null = gs_list_decode_poly(&null_pts, d, s, curve.f, &mut rng_cz);
                    p2_max_hasse_res = p2_max_hasse_res
                        .max(res_ec.hasse_max_residual)
                        .max(res_null.hasse_max_residual);

                    let mut ec_best_gs = best_ec_sub;
                    for &(_, ag) in &res_ec.extracted {
                        ch_ec_ext[ch_idx] += 1;
                        ec_best_gs = ec_best_gs.max(ag);
                        if ag * ag > d * p2_n {
                            ch_ec_jhits[ch_idx] += 1;
                        }
                    }
                    let mut null_best_gs = best_null_sub;
                    for &(_, ag) in &res_null.extracted {
                        ch_null_ext[ch_idx] += 1;
                        null_best_gs = null_best_gs.max(ag);
                        if ag * ag > d * p2_n {
                            ch_null_jhits[ch_idx] += 1;
                        }
                    }

                    let tau_ec = ec_best_gs as f64 / p2_n as f64;
                    let tau_null = null_best_gs as f64 / p2_n as f64;
                    ch_ec_max_tau[ch_idx] = ch_ec_max_tau[ch_idx].max(tau_ec);
                    ch_null_max_tau[ch_idx] = ch_null_max_tau[ch_idx].max(tau_null);
                    ch_ec_tau_vals[ch_idx].push(tau_ec);
                    ch_null_tau_vals[ch_idx].push(tau_null);
                    ch_ec_qroots[ch_idx].push(res_ec.q_x0_root_count as f64);
                    ch_null_qroots[ch_idx].push(res_null.q_x0_root_count as f64);
                }
            }
        }
    }

    let mut p2_channel_summaries = Vec::with_capacity(4);
    let mut p2_total_ec_jhits = 0usize;
    let mut p2_total_null_jhits = 0usize;
    let mut p2_max_abs_tau_z = 0.0f64;
    let mut p2_max_abs_qroot_z = 0.0f64;
    for ch_idx in 0..4 {
        let tau_z = two_sample_z(&ch_ec_tau_vals[ch_idx], &ch_null_tau_vals[ch_idx]);
        let qroot_z = two_sample_z(&ch_ec_qroots[ch_idx], &ch_null_qroots[ch_idx]);
        p2_total_ec_jhits += ch_ec_jhits[ch_idx];
        p2_total_null_jhits += ch_null_jhits[ch_idx];
        p2_max_abs_tau_z = p2_max_abs_tau_z.max(tau_z.abs());
        p2_max_abs_qroot_z = p2_max_abs_qroot_z.max(qroot_z.abs());
        p2_channel_summaries.push(Panel2ChannelSummary {
            channel: channel_names[ch_idx].to_string(),
            total_gs_runs: ch_runs[ch_idx],
            ec_johnson_hits: ch_ec_jhits[ch_idx],
            null_johnson_hits: ch_null_jhits[ch_idx],
            ec_extracted_total: ch_ec_ext[ch_idx],
            null_extracted_total: ch_null_ext[ch_idx],
            ec_max_tau: ch_ec_max_tau[ch_idx],
            null_max_tau: ch_null_max_tau[ch_idx],
            ec_mean_tau_max: mean_and_std(&ch_ec_tau_vals[ch_idx]).0,
            null_mean_tau_max: mean_and_std(&ch_null_tau_vals[ch_idx]).0,
            tau_pooled_z: tau_z,
            ec_mean_q_roots: mean_and_std(&ch_ec_qroots[ch_idx]).0,
            null_mean_q_roots: mean_and_std(&ch_null_qroots[ch_idx]).0,
            q_roots_pooled_z: qroot_z,
        });
    }
    let p2_wall_s = t_p2.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // PANEL 3: Approximate Lange-Winterhof tau^2 N Audit & Matched Pollard Rho
    // ------------------------------------------------------------------------
    let t_p3 = Instant::now();
    let mut rng_p3_curve = SplitMix64::new(streams.get("panel3_curve_gen").as_u64());
    let mut rng_p3_sub = SplitMix64::new(streams.get("panel3_poly_subsets").as_u64());
    let mut rng_p3_rho_t = SplitMix64::new(streams.get("panel3_rho_targets").as_u64());
    let mut rng_p3_rho_w = SplitMix64::new(streams.get("panel3_rho_walks").as_u64());

    let p3_bits: Vec<u32> = cfg
        .get("panel3_curve_bits")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p3_params = cfg.get("panel3_params");
    let p3_degs: Vec<usize> = p3_params
        .get("degrees")
        .as_arr()
        .iter()
        .map(|v| v.as_usize())
        .collect();
    let p3_sub_trials = p3_params.get("random_subsets_per_deg").as_usize();
    let rho_curve_count = p3_params.get("rho_curve_count").as_usize();
    let rho_targets_per_curve = p3_params.get("rho_targets_per_curve").as_usize();

    let mut p3_curves = Vec::with_capacity(p3_bits.len());
    for &bits in &p3_bits {
        p3_curves.push(sample_prime_order_curve(bits, true, &mut rng_p3_curve));
    }

    let mut p3_deg_summaries = Vec::new();
    let mut p3_total_trials = 0usize;
    let mut p3_lw_ok = 0usize;
    let mut p3_cs_id_ok = 0usize;
    let mut p3_cs_pig_ok = 0usize;
    let mut p3_all_extras = Vec::new();

    // Precompute exact full dlog table (x([i]G), i) for every Panel 3 curve
    let mut curve_tables: Vec<Vec<(u64, u64)>> = Vec::with_capacity(p3_curves.len());
    let mut curve_half_tables: Vec<Vec<(u64, u64)>> = Vec::with_capacity(p3_curves.len());
    for curve in &p3_curves {
        let ord = curve.order as usize;
        let mut full = Vec::with_capacity(ord - 1);
        let mut half = Vec::with_capacity((ord - 1) / 2);
        let mut cur = curve.gen;
        for i in 1..ord {
            if let Point::Affine(x, _) = cur {
                full.push((x, i as u64));
                if i <= (ord - 1) / 2 {
                    half.push((x, i as u64));
                }
            }
            cur = curve.add(cur, curve.gen);
        }
        assert_eq!(full.len(), ord - 1);
        curve_tables.push(full);
        curve_half_tables.push(half);
    }

    for &d in &p3_degs {
        let mut d_trials = 0usize;
        let mut d_lw_ok = 0usize;
        let mut d_cs_id_ok = 0usize;
        let mut d_cs_pig_ok = 0usize;
        let mut ags = Vec::new();
        let mut extras = Vec::new();
        let mut exp_extras = Vec::new();
        let mut ceils = Vec::new();
        let mut max_ag = 0usize;
        let mut max_ratio = 0.0f64;
        let mut max_overlaps = Vec::new();

        for (c_idx, curve) in p3_curves.iter().enumerate() {
            let ord = curve.order as usize;
            let full = &curve_tables[c_idx];
            let half = &curve_half_tables[c_idx];
            let lw_ceil = (2.0 * (d as f64) * (ord as f64)).sqrt() + 1.0;
            let exp_extra = ((ord - 1).saturating_sub(2 * (d + 1)) as f64) / (curve.f.p as f64);

            for _ in 0..p3_sub_trials {
                // Sample d+1 distinct-x points from half table (then randomly flip sign i vs N-i)
                let mut picked_idx = Vec::with_capacity(d + 1);
                let mut used = HashSet::with_capacity((d + 1) * 2);
                while picked_idx.len() < d + 1 {
                    let r = rng_p3_sub.gen_range(half.len() as u64) as usize;
                    if used.insert(r) {
                        picked_idx.push(r);
                    }
                }
                let sub_pts: Vec<(u64, u64)> = picked_idx
                    .iter()
                    .map(|&idx| {
                        let (x, i) = half[idx];
                        let y = if rng_p3_sub.next_u64() & 1 == 0 {
                            i
                        } else {
                            curve.order - i
                        };
                        (x, y)
                    })
                    .collect();

                let f_poly = lagrange_interpolate(&sub_pts, curve.f);
                let mut agree_set = Vec::new();
                for &(x, i) in full {
                    if f_poly.eval(x, curve.f) == i {
                        agree_set.push(i as usize);
                    }
                }
                let ag = agree_set.len();
                let extra = (ag as f64) - ((d + 1) as f64);
                let cs = audit_shift_overlap(ord, &agree_set);

                d_trials += 1;
                if (ag as f64) <= lw_ceil {
                    d_lw_ok += 1;
                }
                if cs.sum_identity_ok {
                    d_cs_id_ok += 1;
                }
                if cs.pigeonhole_ok {
                    d_cs_pig_ok += 1;
                }
                ags.push(ag as f64);
                extras.push(extra);
                p3_all_extras.push(extra);
                exp_extras.push(exp_extra);
                ceils.push(lw_ceil);
                max_ag = max_ag.max(ag);
                max_ratio = max_ratio.max((ag as f64) / lw_ceil);
                max_overlaps.push(cs.max_nonzero_overlap as f64);
            }
        }

        p3_total_trials += d_trials;
        p3_lw_ok += d_lw_ok;
        p3_cs_id_ok += d_cs_id_ok;
        p3_cs_pig_ok += d_cs_pig_ok;
        p3_deg_summaries.push(Panel3DegSummary {
            deg: d,
            total_trials: d_trials,
            lw_ceiling_satisfied: d_lw_ok,
            cs_identity_satisfied: d_cs_id_ok,
            cs_pigeonhole_satisfied: d_cs_pig_ok,
            mean_agreement: mean_and_std(&ags).0,
            max_agreement: max_ag,
            mean_extra_agreement: mean_and_std(&extras).0,
            expected_extra_random: mean_and_std(&exp_extras).0,
            mean_lw_ceiling: mean_and_std(&ceils).0,
            max_ratio_to_ceiling: max_ratio,
            mean_max_shift_overlap: mean_and_std(&max_overlaps).0,
        });
    }

    // Matched W=16 Pollard rho comparison (64 verified solves across 16 curves 12..18b)
    // Pick 16 curves evenly spanning Panel 2 (indices 0, 2, 3, 5, 6, 8, 9, 11, 12, 14, 15, 17, 18, 20, 21, 23)
    let rho_curve_indices: Vec<usize> = (0..rho_curve_count)
        .map(|j| j * (p2_curves.len() - 1) / (rho_curve_count - 1))
        .collect();
    let mut rho_rows = Vec::with_capacity(rho_curve_count);
    let mut rho_total = 0usize;
    let mut rho_verified = 0usize;
    let mut rho_max_bytes = 0usize;
    let mut rho_log_n = Vec::new();
    let mut rho_log_ops = Vec::new();

    for &c_idx in &rho_curve_indices {
        let curve = p2_curves[c_idx];
        let bits = p2_bits[c_idx];
        let mut ops_list = Vec::with_capacity(rho_targets_per_curve);
        let mut steps_list = Vec::with_capacity(rho_targets_per_curve);
        let mut ver = 0usize;
        let mut pk = 0usize;
        for _ in 0..rho_targets_per_curve {
            let k_true = 2 + rng_p3_rho_t.gen_range(curve.order - 3);
            let q = curve.mul_scalar(curve.gen, k_true);
            let wseed = rng_p3_rho_w.next_u64();
            let rr = pollard_rho_w16(&curve, q, wseed);
            rho_total += 1;
            if rr.verified && rr.recovered_k == k_true {
                ver += 1;
                rho_verified += 1;
            }
            ops_list.push(rr.ops30 as f64);
            steps_list.push(rr.steps as f64);
            pk = pk.max(rr.peak_bytes);
            rho_max_bytes = rho_max_bytes.max(rr.peak_bytes);
            rho_log_n.push((curve.order as f64).log2());
            rho_log_ops.push((rr.ops30 as f64).log2());
        }
        rho_rows.push(Panel3RhoCurveRow {
            curve_idx: c_idx,
            bits,
            order: curve.order,
            solves: rho_targets_per_curve,
            verified: ver,
            mean_ops30: mean_and_std(&ops_list).0,
            mean_steps: mean_and_std(&steps_list).0,
            peak_bytes: pk,
        });
    }
    let rho_ols = ols_fit(&rho_log_n, &rho_log_ops);
    let p3_wall_s = t_p3.elapsed().as_secs_f64();
    let total_wall_s = t_total.elapsed().as_secs_f64();
    let (p3_mean_extra, p3_std_extra) = mean_and_std(&p3_all_extras);

    // ------------------------------------------------------------------------
    // Serialize Clean JSON Results
    // ------------------------------------------------------------------------
    let mut json = String::with_capacity(32768);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-GURUSWAMI-SUDAN-APPROX-LW-20261225\",\n");
    json.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));

    // Panel 1A
    json.push_str("  \"panel1a_summary\": {\n");
    json.push_str(&format!("    \"total_instances\": {},\n", p1a_total));
    json.push_str(&format!("    \"gs_recovered\": {},\n", p1a_gs_ok));
    json.push_str(&format!("    \"bw_unique_recovered\": {},\n", p1a_bw_ok));
    json.push_str(&format!("    \"max_hasse_residual\": {},\n", p1a_max_res));
    json.push_str(&format!("    \"wall_s\": {:.6}\n", p1a_wall_s));
    json.push_str("  },\n");

    json.push_str("  \"panel1a_rows\": [\n");
    for (i, r) in p1a_rows.iter().enumerate() {
        let comma = if i + 1 < p1a_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"label\": \"{}\", \"n\": {}, \"d\": {}, \"s\": {}, \"t\": {}, \"corruption_pct\": {:.2}, \"unique_threshold\": {:.1}, \"weighted_deg\": {}, \"instances\": {}, \"gs_recovered\": {}, \"bw_recovered\": {}, \"max_hasse_residual\": {}, \"mean_wall_ms\": {:.3}}}{}\n",
            r.label, r.n, r.d, r.s, r.t, r.corruption_pct, r.unique_threshold, r.weighted_deg, r.instances, r.gs_recovered, r.bw_recovered, r.max_hasse_residual, r.mean_wall_ms, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 1B
    json.push_str("  \"panel1b_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p1b_bits.len()));
    json.push_str(&format!("    \"total_instances\": {},\n", p1b_total));
    json.push_str(&format!("    \"exact_recovered\": {},\n", p1b_exact_ok));
    json.push_str(&format!("    \"max_hasse_residual\": {},\n", p1b_max_res));
    json.push_str(&format!("    \"wall_s\": {:.6}\n", p1b_wall_s));
    json.push_str("  },\n");

    json.push_str("  \"panel1b_rows\": [\n");
    for (i, r) in p1b_rows.iter().enumerate() {
        let comma = if i + 1 < p1b_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"k\": {}, \"n\": {}, \"t\": {}, \"corruption_pct\": {:.2}, \"recovered_exact\": {}, \"k_rec\": {}, \"hasse_residual\": {}, \"wall_ms\": {:.3}}}{}\n",
            r.curve_idx, r.bits, r.p, r.order, r.k, r.n, r.t, r.corruption_pct, r.recovered_exact, r.k_rec, r.hasse_residual, r.wall_ms, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p2_curves.len()));
    json.push_str(&format!("    \"n_samples\": {},\n", p2_n));
    json.push_str(&format!("    \"total_ec_johnson_hits\": {},\n", p2_total_ec_jhits));
    json.push_str(&format!("    \"total_null_johnson_hits\": {},\n", p2_total_null_jhits));
    json.push_str(&format!("    \"max_abs_tau_pooled_z\": {:.6},\n", p2_max_abs_tau_z));
    json.push_str(&format!("    \"max_abs_qroot_pooled_z\": {:.6},\n", p2_max_abs_qroot_z));
    json.push_str(&format!("    \"max_hasse_residual\": {},\n", p2_max_hasse_res));
    json.push_str(&format!("    \"wall_s\": {:.6}\n", p2_wall_s));
    json.push_str("  },\n");

    json.push_str("  \"panel2_channels\": [\n");
    for (i, c) in p2_channel_summaries.iter().enumerate() {
        let comma = if i + 1 < p2_channel_summaries.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"channel\": \"{}\", \"total_gs_runs\": {}, \"ec_johnson_hits\": {}, \"null_johnson_hits\": {}, \"ec_extracted_total\": {}, \"null_extracted_total\": {}, \"ec_max_tau\": {:.6}, \"null_max_tau\": {:.6}, \"ec_mean_tau_max\": {:.6}, \"null_mean_tau_max\": {:.6}, \"tau_pooled_z\": {:.6}, \"ec_mean_q_roots\": {:.6}, \"null_mean_q_roots\": {:.6}, \"q_roots_pooled_z\": {:.6}}}{}\n",
            c.channel, c.total_gs_runs, c.ec_johnson_hits, c.null_johnson_hits, c.ec_extracted_total, c.null_extracted_total, c.ec_max_tau, c.null_max_tau, c.ec_mean_tau_max, c.null_mean_tau_max, c.tau_pooled_z, c.ec_mean_q_roots, c.null_mean_q_roots, c.q_roots_pooled_z, comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3
    json.push_str("  \"panel3_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p3_curves.len()));
    json.push_str(&format!("    \"total_trials\": {},\n", p3_total_trials));
    json.push_str(&format!("    \"lw_ceiling_satisfied\": {},\n", p3_lw_ok));
    json.push_str(&format!("    \"cs_identity_satisfied\": {},\n", p3_cs_id_ok));
    json.push_str(&format!("    \"cs_pigeonhole_satisfied\": {},\n", p3_cs_pig_ok));
    json.push_str(&format!("    \"mean_extra_agreement\": {:.6},\n", p3_mean_extra));
    json.push_str(&format!("    \"std_extra_agreement\": {:.6},\n", p3_std_extra));
    json.push_str(&format!("    \"rho_total_solves\": {},\n", rho_total));
    json.push_str(&format!("    \"rho_verified_solves\": {},\n", rho_verified));
    json.push_str(&format!("    \"rho_max_peak_bytes\": {},\n", rho_max_bytes));
    json.push_str(&format!(
        "    \"rho_ops30_ols\": {{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}}},\n",
        rho_ols.slope, rho_ols.intercept, rho_ols.r2, rho_ols.ci95_lo, rho_ols.ci95_hi
    ));
    json.push_str(&format!("    \"wall_s\": {:.6}\n", p3_wall_s));
    json.push_str("  },\n");

    json.push_str("  \"panel3_degrees\": [\n");
    for (i, d) in p3_deg_summaries.iter().enumerate() {
        let comma = if i + 1 < p3_deg_summaries.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"deg\": {}, \"total_trials\": {}, \"lw_ceiling_satisfied\": {}, \"cs_identity_satisfied\": {}, \"cs_pigeonhole_satisfied\": {}, \"mean_agreement\": {:.4}, \"max_agreement\": {}, \"mean_extra_agreement\": {:.4}, \"expected_extra_random\": {:.4}, \"mean_lw_ceiling\": {:.4}, \"max_ratio_to_ceiling\": {:.6}, \"mean_max_shift_overlap\": {:.4}}}{}\n",
            d.deg, d.total_trials, d.lw_ceiling_satisfied, d.cs_identity_satisfied, d.cs_pigeonhole_satisfied, d.mean_agreement, d.max_agreement, d.mean_extra_agreement, d.expected_extra_random, d.mean_lw_ceiling, d.max_ratio_to_ceiling, d.mean_max_shift_overlap, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_rho_curves\": [\n");
    for (i, r) in rho_rows.iter().enumerate() {
        let comma = if i + 1 < rho_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"order\": {}, \"solves\": {}, \"verified\": {}, \"mean_ops30\": {:.2}, \"mean_steps\": {:.2}, \"peak_bytes\": {}}}{}\n",
            r.curve_idx, r.bits, r.order, r.solves, r.verified, r.mean_ops30, r.mean_steps, r.peak_bytes, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 62D completed in {:.3}s | P1A: {}/{} GS ({}/{} BW) | P1B: {}/{} Lattes | P2: {} EC hits (max|Z_tau|={:.3}, max|Z_q|={:.3}) | P3: {}/{} LW+CS, {}/{} rho (slope={:.4})",
        total_wall_s,
        p1a_gs_ok, p1a_total, p1a_bw_ok, p1a_total,
        p1b_exact_ok, p1b_total,
        p2_total_ec_jhits, p2_max_abs_tau_z, p2_max_abs_qroot_z,
        p3_lw_ok, p3_total_trials,
        rho_verified, rho_total, rho_ols.slope
    );
}
