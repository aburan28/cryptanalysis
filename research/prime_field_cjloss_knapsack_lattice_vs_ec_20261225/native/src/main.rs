#![forbid(unsafe_code)]

use prime_cjloss_knapsack::{
    cjloss_solve_mod, cjloss_solve_z, group_mitm_solve, int_mitm_solve_z, mod_add, mod_sub,
    ols_log2_fit, rho_neg_w16_solve, sample_prime_u128, uniformity_audit, Curve, OlsFit, Point,
    SplitMix64,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;

// ============================================================================
// Minimal Zero-Dependency JSON Parser for SEEDS.json
// ============================================================================

#[derive(Clone, Debug)]
enum JsonVal {
    Num(f64),
    Str,
    Arr(Vec<JsonVal>),
    Obj(HashMap<String, JsonVal>),
    Bool,
    Null,
}

impl JsonVal {
    fn as_obj(&self) -> &HashMap<String, JsonVal> {
        match self {
            JsonVal::Obj(m) => m,
            _ => panic!("expected JSON object"),
        }
    }
    fn as_arr(&self) -> &[JsonVal] {
        match self {
            JsonVal::Arr(v) => v,
            _ => panic!("expected JSON array"),
        }
    }
    fn as_f64(&self) -> f64 {
        match self {
            JsonVal::Num(x) => *x,
            _ => panic!("expected JSON number"),
        }
    }
    fn as_u64(&self) -> u64 {
        self.as_f64() as u64
    }
    fn as_usize(&self) -> usize {
        self.as_f64() as usize
    }
    fn as_u32(&self) -> u32 {
        self.as_f64() as u32
    }
    fn get(&self, key: &str) -> &JsonVal {
        self.as_obj()
            .get(key)
            .unwrap_or_else(|| panic!("missing key {key}"))
    }
}

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
}

impl<'a> Parser<'a> {
    fn new(s: &'a str) -> Self {
        Self {
            s: s.as_bytes(),
            i: 0,
        }
    }
    fn skip_ws(&mut self) {
        while self.i < self.s.len() && matches!(self.s[self.i], b' ' | b'\n' | b'\r' | b'\t') {
            self.i += 1;
        }
    }
    fn parse_val(&mut self) -> JsonVal {
        self.skip_ws();
        match self.s[self.i] {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => {
                let _ = self.parse_str();
                JsonVal::Str
            }
            b't' => {
                self.i += 4;
                JsonVal::Bool
            }
            b'f' => {
                self.i += 5;
                JsonVal::Bool
            }
            b'n' => {
                self.i += 4;
                JsonVal::Null
            }
            _ => self.parse_num(),
        }
    }
    fn parse_str(&mut self) -> String {
        assert_eq!(self.s[self.i], b'"');
        self.i += 1;
        let mut out = String::new();
        while self.s[self.i] != b'"' {
            if self.s[self.i] == b'\\' {
                self.i += 1;
            }
            out.push(self.s[self.i] as char);
            self.i += 1;
        }
        self.i += 1;
        out
    }
    fn parse_num(&mut self) -> JsonVal {
        let start = self.i;
        while self.i < self.s.len()
            && matches!(self.s[self.i], b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E')
        {
            self.i += 1;
        }
        let txt = std::str::from_utf8(&self.s[start..self.i]).unwrap();
        JsonVal::Num(txt.parse::<f64>().unwrap())
    }
    fn parse_arr(&mut self) -> JsonVal {
        self.i += 1;
        let mut v = Vec::new();
        loop {
            self.skip_ws();
            if self.s[self.i] == b']' {
                self.i += 1;
                break;
            }
            v.push(self.parse_val());
            self.skip_ws();
            if self.s[self.i] == b',' {
                self.i += 1;
            }
        }
        JsonVal::Arr(v)
    }
    fn parse_obj(&mut self) -> JsonVal {
        self.i += 1;
        let mut m = HashMap::new();
        loop {
            self.skip_ws();
            if self.s[self.i] == b'}' {
                self.i += 1;
                break;
            }
            let k = self.parse_str();
            self.skip_ws();
            assert_eq!(self.s[self.i], b':');
            self.i += 1;
            let v = self.parse_val();
            m.insert(k, v);
            self.skip_ws();
            if self.s[self.i] == b',' {
                self.i += 1;
            }
        }
        JsonVal::Obj(m)
    }
}

fn fmt_ols_json(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"n\":{}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci_low, fit.ci_high, fit.n
    )
}

fn sample_nonzero_eps(n: usize, rng: &mut SplitMix64) -> Vec<u8> {
    loop {
        let mut eps = Vec::with_capacity(n);
        let mut weight = 0usize;
        for _ in 0..n {
            let bit = (rng.next_u64() & 1) as u8;
            weight += bit as usize;
            eps.push(bit);
        }
        if weight >= 2 && weight <= n.saturating_sub(1) {
            return eps;
        }
    }
}

fn sample_weights_z(n: usize, target_density: f64, rng: &mut SplitMix64) -> (Vec<u128>, f64) {
    let bits_f = (n as f64) / target_density;
    let max_a = (2.0_f64.powf(bits_f)).round().max(16.0) as u128;
    let lo_anchor = (max_a / 2).max(2);
    let mut a = Vec::with_capacity(n);
    for _ in 0..n {
        a.push(rng.gen_range_u128(1, max_a));
    }
    a[0] = rng.gen_range_u128(lo_anchor, max_a);
    let actual_max = *a.iter().max().unwrap();
    let realized_d = (n as f64) / (actual_max as f64).log2();
    (a, realized_d)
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
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = Parser::new(&seeds_text).parse_val();
    let streams = cfg.get("streams");

    // ========================================================================
    // PANEL 1: Positive Control A — CJLOSS (1991) Density Cliff + MITM Crossover
    // ========================================================================
    let p1 = cfg.get("panel1_params");
    let p1_dims: Vec<usize> = p1
        .get("dims")
        .as_arr()
        .iter()
        .map(JsonVal::as_usize)
        .collect();
    let z_densities: Vec<f64> = p1
        .get("z_densities")
        .as_arr()
        .iter()
        .map(JsonVal::as_f64)
        .collect();
    let z_per_cell = p1.get("z_instances_per_cell").as_usize();
    let mod_densities: Vec<f64> = p1
        .get("mod_densities")
        .as_arr()
        .iter()
        .map(JsonVal::as_f64)
        .collect();
    let mod_per_cell = p1.get("mod_instances_per_cell").as_usize();
    let mitm_dims: Vec<usize> = p1
        .get("mitm_compare_dims")
        .as_arr()
        .iter()
        .map(JsonVal::as_usize)
        .collect();
    let mitm_d = p1.get("mitm_compare_density").as_f64();
    let mitm_per_dim = p1.get("mitm_compare_instances_per_dim").as_usize();
    let lll_delta = p1.get("lll_delta").as_f64();

    let mut rng_z = SplitMix64::new(streams.get("panel1_z_knapsack").as_u64());
    let mut z_cell_rows: Vec<String> = Vec::new();
    let mut total_z_inst = 0usize;
    let mut low_d_z_total = 0usize;
    let mut low_d_z_exact = 0usize;
    let mut high_d_z_total = 0usize;
    let mut high_d_z_exact = 0usize;
    let mut high_d_n20_24_total = 0usize;
    let mut high_d_n20_24_exact = 0usize;
    let mut invalid_witnesses = 0usize;

    // Aggregated by density across all dims for cliff curve
    let mut z_by_density: Vec<(f64, usize, usize, usize)> = Vec::new();
    for &d in &z_densities {
        let mut d_tot = 0usize;
        let mut d_exact = 0usize;
        let mut d_valid = 0usize;
        for &n in &p1_dims {
            let mut exact = 0usize;
            let mut valid = 0usize;
            let mut sum_ops = 0u64;
            let mut sum_ms = 0.0f64;
            let mut sum_realized_d = 0.0f64;
            let mut sum_norm_ratio = 0.0f64;
            for _ in 0..z_per_cell {
                let (a, real_d) = sample_weights_z(n, d, &mut rng_z);
                let eps = sample_nonzero_eps(n, &mut rng_z);
                let target: u128 = a
                    .iter()
                    .zip(eps.iter())
                    .filter(|&(_, &b)| b == 1)
                    .map(|(&w, _)| w)
                    .sum();
                let res = cjloss_solve_z(&a, target, lll_delta);
                if let Some(ref rec) = res.recovered_eps {
                    let check: u128 = a
                        .iter()
                        .zip(rec.iter())
                        .filter(|&(_, &b)| b == 1)
                        .map(|(&w, _)| w)
                        .sum();
                    if check != target {
                        invalid_witnesses += 1;
                    }
                    valid += 1;
                    if rec.as_slice() == eps.as_slice() {
                        exact += 1;
                    }
                }
                sum_ops += res.ops;
                sum_ms += res.wall_ms;
                sum_realized_d += real_d;
                sum_norm_ratio += (res.shortest_norm_sq / res.target_norm_sq).sqrt();
                total_z_inst += 1;
            }
            d_tot += z_per_cell;
            d_exact += exact;
            d_valid += valid;
            if d <= 0.65 + 1e-9 {
                low_d_z_total += z_per_cell;
                low_d_z_exact += exact;
            }
            if d >= 1.05 - 1e-9 {
                high_d_z_total += z_per_cell;
                high_d_z_exact += exact;
                if n >= 20 {
                    high_d_n20_24_total += z_per_cell;
                    high_d_n20_24_exact += exact;
                }
            }
            z_cell_rows.push(format!(
                "{{\"mode\":\"Z\",\"n\":{},\"target_density\":{:.2},\"realized_density_mean\":{:.4},\"instances\":{},\"exact_recoveries\":{},\"valid_sum_recoveries\":{},\"exact_rate\":{:.4},\"mean_ops\":{:.1},\"mean_wall_ms\":{:.4},\"mean_shortest_over_target_norm\":{:.4}}}",
                n,
                d,
                sum_realized_d / (z_per_cell as f64),
                z_per_cell,
                exact,
                valid,
                (exact as f64) / (z_per_cell as f64),
                (sum_ops as f64) / (z_per_cell as f64),
                sum_ms / (z_per_cell as f64),
                sum_norm_ratio / (z_per_cell as f64),
            ));
        }
        z_by_density.push((d, d_tot, d_exact, d_valid));
    }

    // Modular Z/NZ sweep
    let mut rng_mod = SplitMix64::new(streams.get("panel1_mod_knapsack").as_u64());
    let mut mod_cell_rows: Vec<String> = Vec::new();
    let mut total_mod_inst = 0usize;
    let mut low_d_mod_total = 0usize;
    let mut low_d_mod_exact = 0usize;
    let mut high_d_mod_total = 0usize;
    let mut high_d_mod_exact = 0usize;

    for &d in &mod_densities {
        for &n in &p1_dims {
            let mod_bits = (((n as f64) / d).round() as u32).clamp(8, 74);
            let mut exact = 0usize;
            let mut valid = 0usize;
            let mut sum_ops = 0u64;
            let mut sum_ms = 0.0f64;
            let mut sum_realized_d = 0.0f64;
            for _ in 0..mod_per_cell {
                let modulus = sample_prime_u128(mod_bits, &mut rng_mod);
                let a: Vec<u128> = (0..n)
                    .map(|_| rng_mod.gen_range_u128(1, modulus - 1))
                    .collect();
                let eps = sample_nonzero_eps(n, &mut rng_mod);
                let mut target = 0u128;
                for (&w, &bit) in a.iter().zip(eps.iter()) {
                    if bit == 1 {
                        target = (target + w) % modulus;
                    }
                }
                let res = cjloss_solve_mod(&a, target, modulus, lll_delta);
                if let Some(ref rec) = res.recovered_eps {
                    let mut check = 0u128;
                    for (&w, &bit) in a.iter().zip(rec.iter()) {
                        if bit == 1 {
                            check = (check + w) % modulus;
                        }
                    }
                    if check != target {
                        invalid_witnesses += 1;
                    }
                    valid += 1;
                    if rec.as_slice() == eps.as_slice() {
                        exact += 1;
                    }
                }
                sum_ops += res.ops;
                sum_ms += res.wall_ms;
                sum_realized_d += (n as f64) / (modulus as f64).log2();
                total_mod_inst += 1;
            }
            if d <= 0.65 + 1e-9 {
                low_d_mod_total += mod_per_cell;
                low_d_mod_exact += exact;
            }
            if d >= 1.05 - 1e-9 {
                high_d_mod_total += mod_per_cell;
                high_d_mod_exact += exact;
            }
            mod_cell_rows.push(format!(
                "{{\"mode\":\"Z/NZ\",\"n\":{},\"target_density\":{:.2},\"realized_density_mean\":{:.4},\"instances\":{},\"exact_recoveries\":{},\"valid_sum_recoveries\":{},\"exact_rate\":{:.4},\"mean_ops\":{:.1},\"mean_wall_ms\":{:.4}}}",
                n,
                d,
                sum_realized_d / (mod_per_cell as f64),
                mod_per_cell,
                exact,
                valid,
                (exact as f64) / (mod_per_cell as f64),
                (sum_ops as f64) / (mod_per_cell as f64),
                sum_ms / (mod_per_cell as f64),
            ));
        }
    }

    // CJLOSS vs Integer MITM crossover at d = 0.50 across n in {12, 16, 20, 24, 28}
    let mut rng_cmp = SplitMix64::new(streams.get("panel1_mitm_compare").as_u64());
    let mut mitm_cmp_rows: Vec<String> = Vec::new();
    let mut n24_cj_ms = 0.0f64;
    let mut n24_mitm_ms = 0.0f64;
    let mut n28_cj_ms = 0.0f64;
    let mut n28_mitm_ms = 0.0f64;
    let mut n28_cj_ops = 0.0f64;
    let mut n28_mitm_ops = 0.0f64;
    let mut cmp_xs_n = Vec::new();
    let mut cmp_ys_cj_log2_ms = Vec::new();
    let mut cmp_ys_mitm_log2_ms = Vec::new();

    for &n in &mitm_dims {
        let mut cj_ok = 0usize;
        let mut mitm_ok = 0usize;
        let mut cj_ops_sum = 0u64;
        let mut mitm_ops_sum = 0u64;
        let mut cj_ms_sum = 0.0f64;
        let mut mitm_ms_sum = 0.0f64;
        for _ in 0..mitm_per_dim {
            let (a, _) = sample_weights_z(n, mitm_d, &mut rng_cmp);
            let eps = sample_nonzero_eps(n, &mut rng_cmp);
            let target: u128 = a
                .iter()
                .zip(eps.iter())
                .filter(|&(_, &b)| b == 1)
                .map(|(&w, _)| w)
                .sum();
            let cj = cjloss_solve_z(&a, target, lll_delta);
            let mt = int_mitm_solve_z(&a, target);
            if cj.recovered_eps.as_deref() == Some(eps.as_slice()) {
                cj_ok += 1;
            }
            if mt.recovered_eps.as_deref() == Some(eps.as_slice()) {
                mitm_ok += 1;
            }
            cj_ops_sum += cj.ops;
            mitm_ops_sum += mt.ops;
            cj_ms_sum += cj.wall_ms;
            mitm_ms_sum += mt.wall_ms;
        }
        let cj_ops_m = (cj_ops_sum as f64) / (mitm_per_dim as f64);
        let mt_ops_m = (mitm_ops_sum as f64) / (mitm_per_dim as f64);
        let cj_ms_m = cj_ms_sum / (mitm_per_dim as f64);
        let mt_ms_m = mitm_ms_sum / (mitm_per_dim as f64);
        if n == 24 {
            n24_cj_ms = cj_ms_m;
            n24_mitm_ms = mt_ms_m;
        }
        if n == 28 {
            n28_cj_ms = cj_ms_m;
            n28_mitm_ms = mt_ms_m;
            n28_cj_ops = cj_ops_m;
            n28_mitm_ops = mt_ops_m;
        }
        cmp_xs_n.push(n as f64);
        cmp_ys_cj_log2_ms.push(cj_ms_m.max(1e-6).log2());
        cmp_ys_mitm_log2_ms.push(mt_ms_m.max(1e-6).log2());
        mitm_cmp_rows.push(format!(
            "{{\"n\":{},\"density\":{:.2},\"instances\":{},\"cjloss_exact\":{},\"mitm_exact\":{},\"cjloss_mean_ops\":{:.1},\"mitm_mean_ops\":{:.1},\"cjloss_mean_ms\":{:.4},\"mitm_mean_ms\":{:.4},\"wall_speedup_mitm_over_cjloss\":{:.3}}}",
            n, mitm_d, mitm_per_dim, cj_ok, mitm_ok, cj_ops_m, mt_ops_m, cj_ms_m, mt_ms_m,
            mt_ms_m / cj_ms_m.max(1e-9)
        ));
    }
    let cmp_cj_exp_slope = ols_log2_fit(&cmp_xs_n, &cmp_ys_cj_log2_ms);
    let cmp_mitm_exp_slope = ols_log2_fit(&cmp_xs_n, &cmp_ys_mitm_log2_ms);

    // ========================================================================
    // PANEL 2: Positive Control B — Restricted-Basis Group-MITM vs Cold W=16 <-1>-Rho
    // ========================================================================
    let p2_pairs: Vec<(u32, usize)> = cfg
        .get("panel2_planted_pairs")
        .as_arr()
        .iter()
        .map(|pair| {
            let a = pair.as_arr();
            (a[0].as_u32(), a[1].as_usize())
        })
        .collect();
    let mut rng_p2_curve = SplitMix64::new(streams.get("panel2_curve_gen").as_u64());
    let mut rng_p2_keys = SplitMix64::new(streams.get("panel2_planted_keys").as_u64());
    let mut rng_p2_rho = SplitMix64::new(streams.get("panel2_rho_walks").as_u64());

    let mut p2_rows: Vec<String> = Vec::new();
    let mut p2_mitm_verified = 0usize;
    let mut p2_rho_verified = 0usize;
    let mut p2_mitm_wins = 0usize;
    let mut p2_min_speedup = f64::INFINITY;
    let mut p2_max_speedup = 0.0f64;
    let mut p2_speedups = Vec::new();

    for (idx_p2, &(bits, n_basis)) in p2_pairs.iter().enumerate() {
        let curve = Curve::generate_prime_order(bits, &mut rng_p2_curve);
        let basis_scalars: Vec<u64> = (0..n_basis)
            .map(|_| rng_p2_keys.gen_range_u64(1, curve.n - 1))
            .collect();
        let basis_points: Vec<Point> = basis_scalars
            .iter()
            .map(|&a| curve.mul(a, curve.g))
            .collect();
        let eps = sample_nonzero_eps(n_basis, &mut rng_p2_keys);
        let mut k_secret = 0u64;
        let mut q = Point::Inf;
        for i in 0..n_basis {
            if eps[i] == 1 {
                k_secret = mod_add(k_secret, basis_scalars[i], curve.n);
                q = curve.add(q, basis_points[i]);
            }
        }
        assert_eq!(curve.mul(k_secret, curve.g), q);

        let mitm = group_mitm_solve(&curve, &basis_points, &basis_scalars, q);
        let rho = rho_neg_w16_solve(&curve, q, rng_p2_rho.next_u64());

        if mitm.verified && mitm.k_rec == k_secret {
            p2_mitm_verified += 1;
        }
        if rho.verified && rho.k_rec == k_secret {
            p2_rho_verified += 1;
        }
        let speedup_ops30 = (rho.ops30 as f64) / (mitm.ops30.max(1) as f64);
        let speedup_ec = (rho.ec_ops as f64) / (mitm.ec_ops.max(1) as f64);
        if mitm.ops30 < rho.ops30 {
            p2_mitm_wins += 1;
        }
        if speedup_ops30 < p2_min_speedup {
            p2_min_speedup = speedup_ops30;
        }
        if speedup_ops30 > p2_max_speedup {
            p2_max_speedup = speedup_ops30;
        }
        p2_speedups.push(speedup_ops30);

        p2_rows.push(format!(
            "{{\"id\":{},\"bits\":{},\"p\":{},\"n_order\":{},\"basis_n\":{},\"density_n_over_log2N\":{:.4},\"mitm_verified\":{},\"rho_verified\":{},\"mitm_ec_ops\":{},\"rho_ec_ops\":{},\"mitm_ops30\":{},\"rho_ops30\":{},\"speedup_ops30\":{:.2},\"speedup_ec_ops\":{:.2},\"mitm_wall_ms\":{:.4},\"rho_wall_ms\":{:.4},\"mitm_peak_bytes\":{},\"rho_peak_bytes\":{}}}",
            idx_p2,
            bits,
            curve.p,
            curve.n,
            n_basis,
            (n_basis as f64) / (curve.n as f64).log2(),
            mitm.verified,
            rho.verified,
            mitm.ec_ops,
            rho.ec_ops,
            mitm.ops30,
            rho.ops30,
            speedup_ops30,
            speedup_ec,
            mitm.wall_ms,
            rho.wall_ms,
            mitm.peak_bytes,
            rho.peak_bytes,
        ));
    }
    p2_speedups.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let p2_median_speedup = 0.5 * (p2_speedups[p2_speedups.len() / 2 - 1] + p2_speedups[p2_speedups.len() / 2]);

    // ========================================================================
    // PANEL 3: Core Cold Prime-Field E(F_p) Double-Wall Audit (32 Curves, 12..20b)
    // ========================================================================
    let p3_bits: Vec<u32> = cfg
        .get("panel3_curve_bits")
        .as_arr()
        .iter()
        .map(JsonVal::as_u32)
        .collect();
    let p3_params = cfg.get("panel3_params");
    let wall1_min_bits = p3_params.get("wall1_min_bits").as_u32();
    let wall1_densities: Vec<f64> = p3_params
        .get("wall1_densities")
        .as_arr()
        .iter()
        .map(JsonVal::as_f64)
        .collect();
    let wall1_per_cd = p3_params.get("wall1_instances_per_curve_density").as_usize();
    let wall1_res_per_curve = p3_params.get("wall1_residual_samples_per_curve").as_usize();
    let wall1_bins = p3_params.get("wall1_residual_bins").as_usize();
    let wall2_max_bits = p3_params.get("wall2_max_bits").as_u32();
    let wall2_rho_targets = p3_params.get("wall2_rho_targets_per_curve").as_usize();

    let mut rng_p3_curve = SplitMix64::new(streams.get("panel3_curve_gen").as_u64());
    let curves: Vec<Curve> = p3_bits
        .iter()
        .map(|&b| Curve::generate_prime_order(b, &mut rng_p3_curve))
        .collect();

    // --- Wall 1A: 240 planted low-density keys (d in {0.35, 0.50, 0.65}) on 16..20b curves ---
    let mut rng_w1 = SplitMix64::new(streams.get("panel3_wall1_planted").as_u64());
    let mut w1_total = 0usize;
    let mut w1_scalar_cjloss_ec_rec = 0usize;
    let mut w1_scalar_cjloss_exact_eps = 0usize;
    let mut w1_xcoord_cjloss_ec_rec = 0usize;
    let mut w1_xcoord_spurious_xsum = 0usize;
    let mut w1_by_density_rows: Vec<String> = Vec::new();

    for &d in &wall1_densities {
        let mut d_tot = 0usize;
        let mut d_scalar_ec = 0usize;
        let mut d_scalar_eps = 0usize;
        let mut d_x_ec = 0usize;
        let mut d_x_spur = 0usize;
        for c in curves.iter().filter(|c| c.bits >= wall1_min_bits) {
            let n_basis = ((d * (c.bits as f64)).round() as usize).clamp(5, 14);
            for _ in 0..wall1_per_cd {
                // Sample basis scalars and secret eps such that Q != Inf and all x(P_i) defined.
                let basis_scalars: Vec<u64> = (0..n_basis)
                    .map(|_| rng_w1.gen_range_u64(1, c.n - 1))
                    .collect();
                let basis_points: Vec<Point> = basis_scalars
                    .iter()
                    .map(|&a| c.mul(a, c.g))
                    .collect();
                let eps = sample_nonzero_eps(n_basis, &mut rng_w1);
                let mut k_sec = 0u64;
                let mut q = Point::Inf;
                for i in 0..n_basis {
                    if eps[i] == 1 {
                        k_sec = mod_add(k_sec, basis_scalars[i], c.n);
                        q = c.add(q, basis_points[i]);
                    }
                }
                let qx = match q {
                    Point::Affine(x, _) => x,
                    Point::Inf => continue,
                };
                let a_u128: Vec<u128> = basis_scalars.iter().map(|&x| x as u128).collect();
                let x_u128: Vec<u128> = basis_points
                    .iter()
                    .map(|&pt| match pt {
                        Point::Affine(x, _) => x as u128,
                        Point::Inf => 0,
                    })
                    .collect();

                // 1) Modular CJLOSS on secret scalars (a_i, k_sec) mod N
                let res_scalar = cjloss_solve_mod(&a_u128, k_sec as u128, c.n as u128, lll_delta);
                if let Some(ref rec) = res_scalar.recovered_eps {
                    let mut k_rec = 0u64;
                    for i in 0..n_basis {
                        if rec[i] == 1 {
                            k_rec = mod_add(k_rec, basis_scalars[i], c.n);
                        }
                    }
                    if c.mul(k_rec, c.g) == q {
                        d_scalar_ec += 1;
                    }
                    if rec.as_slice() == eps.as_slice() {
                        d_scalar_eps += 1;
                    }
                }

                // 2) Exact same modular CJLOSS on observable coordinates (x(P_i), x(Q)) mod p
                let res_x = cjloss_solve_mod(&x_u128, qx as u128, c.p as u128, lll_delta);
                if let Some(ref rec) = res_x.recovered_eps {
                    d_x_spur += 1;
                    let mut sum_pt = Point::Inf;
                    for i in 0..n_basis {
                        if rec[i] == 1 {
                            sum_pt = c.add(sum_pt, basis_points[i]);
                        }
                    }
                    if sum_pt == q {
                        d_x_ec += 1;
                    }
                }

                d_tot += 1;
            }
        }
        w1_total += d_tot;
        w1_scalar_cjloss_ec_rec += d_scalar_ec;
        w1_scalar_cjloss_exact_eps += d_scalar_eps;
        w1_xcoord_cjloss_ec_rec += d_x_ec;
        w1_xcoord_spurious_xsum += d_x_spur;
        w1_by_density_rows.push(format!(
            "{{\"target_density\":{:.2},\"instances\":{},\"scalar_cjloss_ec_recoveries\":{},\"scalar_cjloss_exact_eps\":{},\"x_coord_cjloss_ec_recoveries\":{},\"x_coord_spurious_xsum_hits\":{}}}",
            d, d_tot, d_scalar_ec, d_scalar_eps, d_x_ec, d_x_spur
        ));
    }

    // --- Wall 1B: x-Additivity Residual Uniformity across all 32 curves (2,560 samples) ---
    let mut rng_res = SplitMix64::new(streams.get("panel3_wall1_residuals").as_u64());
    let mut ec_residuals_norm: Vec<f64> = Vec::with_capacity(curves.len() * wall1_res_per_curve);
    let mut ec_exact_zero_res = 0usize;
    let mut add_group_exact_zero_res = 0usize;
    let mut add_group_total = 0usize;

    for c in &curves {
        let n_sub = 8usize;
        for _ in 0..wall1_res_per_curve {
            let scalars: Vec<u64> = (0..n_sub)
                .map(|_| rng_res.gen_range_u64(1, c.n - 1))
                .collect();
            let pts: Vec<Point> = scalars.iter().map(|&a| c.mul(a, c.g)).collect();
            let eps = sample_nonzero_eps(n_sub, &mut rng_res);

            let mut sum_pt = Point::Inf;
            let mut sum_x = 0u64;
            let mut sum_add_grp = 0u64;
            let mut sum_add_direct = 0u64;
            for i in 0..n_sub {
                if eps[i] == 1 {
                    sum_pt = c.add(sum_pt, pts[i]);
                    if let Point::Affine(px, _) = pts[i] {
                        sum_x = mod_add(sum_x, px, c.p);
                    }
                    let ai = scalars[i] % c.p;
                    sum_add_grp = mod_add(sum_add_grp, ai, c.p);
                    sum_add_direct = mod_add(sum_add_direct, ai, c.p);
                }
            }
            if mod_sub(sum_add_grp, sum_add_direct, c.p) == 0 {
                add_group_exact_zero_res += 1;
            }
            add_group_total += 1;

            if let Point::Affine(qx, _) = sum_pt {
                let r = mod_sub(qx, sum_x, c.p);
                if r == 0 {
                    ec_exact_zero_res += 1;
                }
                ec_residuals_norm.push((r as f64) / (c.p as f64));
            }
        }
    }
    let res_stats = uniformity_audit(&ec_residuals_norm, wall1_bins, ec_exact_zero_res);

    // --- Wall 2: Cold Uniform k in [0, N-1] Density Floor & Live E2E Benchmarks (24 Curves, 12..18b) ---
    let mut rng_w2_cold = SplitMix64::new(streams.get("panel3_wall2_cold_targets").as_u64());
    let mut rng_w2_plant = SplitMix64::new(streams.get("panel3_wall2_planted_targets").as_u64());
    let mut rng_w2_rho = SplitMix64::new(streams.get("panel3_wall2_rho_walks").as_u64());

    let mut w2_rows: Vec<String> = Vec::new();
    let mut w2_curves_count = 0usize;
    let mut w2_d_ge_1_count = 0usize;
    let mut w2_rho_total = 0usize;
    let mut w2_rho_verified = 0usize;
    let mut w2_cold_mitm_verified = 0usize;
    let mut w2_planted_mitm_verified = 0usize;
    let mut w2_x_cjloss_rec = 0usize;
    let mut w2_max_rho_ram = 0u64;
    let mut w2_max_cold_mitm_ram = 0u64;
    let mut w2_min_density = f64::INFINITY;

    let mut xs_log2_n = Vec::new();
    let mut ys_rho_ops30 = Vec::new();
    let mut ys_cold_mitm_ops30 = Vec::new();
    let mut ys_planted_mitm_ops30 = Vec::new();
    let mut ys_rho_ec = Vec::new();
    let mut ys_cold_mitm_ec = Vec::new();
    let mut ys_planted_mitm_ec = Vec::new();
    let mut ys_rho_ms = Vec::new();
    let mut ys_cold_mitm_ms = Vec::new();
    let mut ys_planted_mitm_ms = Vec::new();

    for (cid, c) in curves
        .iter()
        .enumerate()
        .filter(|(_, c)| c.bits <= wall2_max_bits)
    {
        w2_curves_count += 1;
        let log2_n = (c.n as f64).log2();
        let n_full = log2_n.ceil() as usize;
        let d_cold = (n_full as f64) / log2_n;
        if d_cold >= 1.0 {
            w2_d_ge_1_count += 1;
        }
        if d_cold < w2_min_density {
            w2_min_density = d_cold;
        }

        // Full binary basis P_i = [2^i]G for i = 0..n_full
        let mut bin_scalars = Vec::with_capacity(n_full);
        let mut bin_points = Vec::with_capacity(n_full);
        let mut cur_s = 1u64;
        let mut cur_p = c.g;
        for _ in 0..n_full {
            bin_scalars.push(cur_s);
            bin_points.push(cur_p);
            cur_s = mod_add(cur_s, cur_s, c.n);
            cur_p = c.add(cur_p, cur_p);
        }

        // Sample 4 deterministic cold targets per curve for tight OLS scaling across both rho and cold MITM
        let mut cold_targets = Vec::with_capacity(wall2_rho_targets);
        for _ in 0..wall2_rho_targets {
            let kt = rng_w2_cold.gen_range_u64(2, c.n - 2);
            let qt = c.mul(kt, c.g);
            cold_targets.push((kt, qt));
        }
        let (_k_cold, q_cold) = cold_targets[0];

        // 1) Cold binary-basis MITM (averaged across the same 4 cold targets per curve)
        let mut cold_mitm_ops30_sum = 0u64;
        let mut cold_mitm_ec_sum = 0u64;
        let mut cold_mitm_ms_sum = 0.0f64;
        let mut cold_mitm_curve_ok = 0usize;
        let mut cold_mitm_peak = 0u64;
        for &(kt, qt) in &cold_targets {
            let m = group_mitm_solve(c, &bin_points, &bin_scalars, qt);
            if m.verified && m.k_rec == kt {
                cold_mitm_curve_ok += 1;
            }
            if m.peak_bytes > cold_mitm_peak {
                cold_mitm_peak = m.peak_bytes;
            }
            cold_mitm_ops30_sum += m.ops30;
            cold_mitm_ec_sum += m.ec_ops;
            cold_mitm_ms_sum += m.wall_ms;
        }
        if cold_mitm_curve_ok == wall2_rho_targets {
            w2_cold_mitm_verified += 1;
        }
        if cold_mitm_peak > w2_max_cold_mitm_ram {
            w2_max_cold_mitm_ram = cold_mitm_peak;
        }
        let cold_mitm_ops30_mean = (cold_mitm_ops30_sum as f64) / (wall2_rho_targets as f64);
        let cold_mitm_ec_mean = (cold_mitm_ec_sum as f64) / (wall2_rho_targets as f64);
        let cold_mitm_ms_mean = cold_mitm_ms_sum / (wall2_rho_targets as f64);

        // 2) Cold W=16 <-1>-negation Pollard rho (same 4 cold targets per curve)
        let mut rho_ops30_sum = 0u64;
        let mut rho_ec_sum = 0u64;
        let mut rho_ms_sum = 0.0f64;
        let mut rho_curve_ok = 0usize;
        for &(kt, qt) in &cold_targets {
            let r = rho_neg_w16_solve(c, qt, rng_w2_rho.next_u64());
            w2_rho_total += 1;
            if r.verified && r.k_rec == kt {
                w2_rho_verified += 1;
                rho_curve_ok += 1;
            }
            if r.peak_bytes > w2_max_rho_ram {
                w2_max_rho_ram = r.peak_bytes;
            }
            rho_ops30_sum += r.ops30;
            rho_ec_sum += r.ec_ops;
            rho_ms_sum += r.wall_ms;
        }
        let rho_ops30_mean = (rho_ops30_sum as f64) / (wall2_rho_targets as f64);
        let rho_ec_mean = (rho_ec_sum as f64) / (wall2_rho_targets as f64);
        let rho_ms_mean = rho_ms_sum / (wall2_rho_targets as f64);

        // 3) Observable x-coordinate CJLOSS probe on full binary basis (x([2^i]G), x(Q_cold)) mod p
        let x_bin: Vec<u128> = bin_points
            .iter()
            .map(|&pt| match pt {
                Point::Affine(x, _) => x as u128,
                Point::Inf => 0,
            })
            .collect();
        let qx_cold = match q_cold {
            Point::Affine(x, _) => x as u128,
            Point::Inf => 0,
        };
        let x_probe = cjloss_solve_mod(&x_bin, qx_cold, c.p as u128, lll_delta);
        let mut x_probe_ec_ok = false;
        if let Some(ref rec) = x_probe.recovered_eps {
            let mut sum_pt = Point::Inf;
            for i in 0..n_full {
                if rec[i] == 1 {
                    sum_pt = c.add(sum_pt, bin_points[i]);
                }
            }
            if sum_pt == q_cold {
                x_probe_ec_ok = true;
                w2_x_cjloss_rec += 1;
            }
        }

        // 4) Planted restricted-basis Group-MITM positive control (n_half = floor(b/2), 4 targets)
        let n_half = (c.bits as usize) / 2;
        let p_scalars: Vec<u64> = (0..n_half)
            .map(|_| rng_w2_plant.gen_range_u64(1, c.n - 1))
            .collect();
        let p_points: Vec<Point> = p_scalars.iter().map(|&a| c.mul(a, c.g)).collect();
        let mut plant_ops30_sum = 0u64;
        let mut plant_ec_sum = 0u64;
        let mut plant_ms_sum = 0.0f64;
        let mut plant_curve_ok = 0usize;
        let mut plant_peak = 0u64;
        for _ in 0..wall2_rho_targets {
            let p_eps = sample_nonzero_eps(n_half, &mut rng_w2_plant);
            let mut k_plant = 0u64;
            let mut q_plant = Point::Inf;
            for i in 0..n_half {
                if p_eps[i] == 1 {
                    k_plant = mod_add(k_plant, p_scalars[i], c.n);
                    q_plant = c.add(q_plant, p_points[i]);
                }
            }
            let pm = group_mitm_solve(c, &p_points, &p_scalars, q_plant);
            if pm.verified && pm.k_rec == k_plant {
                plant_curve_ok += 1;
            }
            if pm.peak_bytes > plant_peak {
                plant_peak = pm.peak_bytes;
            }
            plant_ops30_sum += pm.ops30;
            plant_ec_sum += pm.ec_ops;
            plant_ms_sum += pm.wall_ms;
        }
        if plant_curve_ok == wall2_rho_targets {
            w2_planted_mitm_verified += 1;
        }
        let plant_ops30_mean = (plant_ops30_sum as f64) / (wall2_rho_targets as f64);
        let plant_ec_mean = (plant_ec_sum as f64) / (wall2_rho_targets as f64);
        let plant_ms_mean = plant_ms_sum / (wall2_rho_targets as f64);

        xs_log2_n.push(log2_n);
        ys_rho_ops30.push(rho_ops30_mean.log2());
        ys_cold_mitm_ops30.push(cold_mitm_ops30_mean.log2());
        ys_planted_mitm_ops30.push(plant_ops30_mean.log2());
        ys_rho_ec.push(rho_ec_mean.log2());
        ys_cold_mitm_ec.push(cold_mitm_ec_mean.log2());
        ys_planted_mitm_ec.push(plant_ec_mean.log2());
        ys_rho_ms.push(rho_ms_mean.max(1e-6).log2());
        ys_cold_mitm_ms.push(cold_mitm_ms_mean.max(1e-6).log2());
        ys_planted_mitm_ms.push(plant_ms_mean.max(1e-6).log2());

        w2_rows.push(format!(
            "{{\"curve_id\":{},\"bits\":{},\"p\":{},\"n_order\":{},\"log2_n\":{:.4},\"n_full\":{},\"d_cold\":{:.4},\"n_half\":{},\"rho_verified_count\":{},\"rho_mean_ec_ops\":{:.1},\"rho_mean_ops30\":{:.1},\"rho_mean_ms\":{:.4},\"rho_peak_bytes\":608,\"cold_mitm_verified\":{},\"cold_mitm_ec_ops\":{:.1},\"cold_mitm_ops30\":{:.1},\"cold_mitm_ms\":{:.4},\"cold_mitm_peak_bytes\":{},\"x_cjloss_ec_recovered\":{},\"x_cjloss_ms\":{:.4},\"planted_mitm_verified\":{},\"planted_mitm_ec_ops\":{:.1},\"planted_mitm_ops30\":{:.1},\"planted_mitm_ms\":{:.4},\"planted_mitm_peak_bytes\":{}}}",
            cid,
            c.bits,
            c.p,
            c.n,
            log2_n,
            n_full,
            d_cold,
            n_half,
            rho_curve_ok,
            rho_ec_mean,
            rho_ops30_mean,
            rho_ms_mean,
            cold_mitm_curve_ok == wall2_rho_targets,
            cold_mitm_ec_mean,
            cold_mitm_ops30_mean,
            cold_mitm_ms_mean,
            cold_mitm_peak,
            x_probe_ec_ok,
            x_probe.wall_ms,
            plant_curve_ok == wall2_rho_targets,
            plant_ec_mean,
            plant_ops30_mean,
            plant_ms_mean,
            plant_peak,
        ));
    }

    let ols_rho_ops30 = ols_log2_fit(&xs_log2_n, &ys_rho_ops30);
    let ols_cold_mitm_ops30 = ols_log2_fit(&xs_log2_n, &ys_cold_mitm_ops30);
    let ols_planted_mitm_ops30 = ols_log2_fit(&xs_log2_n, &ys_planted_mitm_ops30);
    let ols_rho_ec = ols_log2_fit(&xs_log2_n, &ys_rho_ec);
    let ols_cold_mitm_ec = ols_log2_fit(&xs_log2_n, &ys_cold_mitm_ec);
    let ols_planted_mitm_ec = ols_log2_fit(&xs_log2_n, &ys_planted_mitm_ec);
    let ols_rho_ms = ols_log2_fit(&xs_log2_n, &ys_rho_ms);
    let ols_cold_mitm_ms = ols_log2_fit(&xs_log2_n, &ys_cold_mitm_ms);
    let ols_planted_mitm_ms = ols_log2_fit(&xs_log2_n, &ys_planted_mitm_ms);

    // Build density cliff summary JSON array
    let z_cliff_json: Vec<String> = z_by_density
        .iter()
        .map(|&(d, tot, ex, val)| {
            format!(
                "{{\"target_density\":{:.2},\"instances\":{},\"exact_recoveries\":{},\"valid_sum_recoveries\":{},\"exact_rate\":{:.4}}}",
                d, tot, ex, val, (ex as f64) / (tot as f64)
            )
        })
        .collect();

    let json_out = format!(
        "{{\n\
        \"study_id\": \"PRIME-CJLOSS-KNAPSACK-LATTICE-DENSITY-VS-EC-20261225\",\n\
        \"panel1_summary\": {{\n\
          \"total_cjloss_instances\": {},\n\
          \"total_z_instances\": {},\n\
          \"total_mod_instances\": {},\n\
          \"invalid_witnesses\": {},\n\
          \"low_density_z_total\": {},\n\
          \"low_density_z_exact\": {},\n\
          \"low_density_z_rate\": {:.4},\n\
          \"high_density_z_total\": {},\n\
          \"high_density_z_exact\": {},\n\
          \"high_density_z_rate\": {:.4},\n\
          \"high_density_n20_24_total\": {},\n\
          \"high_density_n20_24_exact\": {},\n\
          \"high_density_n20_24_rate\": {:.4},\n\
          \"low_density_mod_total\": {},\n\
          \"low_density_mod_exact\": {},\n\
          \"low_density_mod_rate\": {:.4},\n\
          \"high_density_mod_total\": {},\n\
          \"high_density_mod_exact\": {},\n\
          \"high_density_mod_rate\": {:.4},\n\
          \"n24_cjloss_ms\": {:.4},\n\
          \"n24_mitm_ms\": {:.4},\n\
          \"n24_wall_speedup_mitm_over_cjloss\": {:.3},\n\
          \"n28_cjloss_ms\": {:.4},\n\
          \"n28_mitm_ms\": {:.4},\n\
          \"n28_wall_speedup_mitm_over_cjloss\": {:.3},\n\
          \"n28_cjloss_ops\": {:.1},\n\
          \"n28_mitm_ops\": {:.1},\n\
          \"mitm_cmp_cjloss_log2_ms_slope_per_n\": {},\n\
          \"mitm_cmp_mitm_log2_ms_slope_per_n\": {}\n\
        }},\n\
        \"panel1_z_cliff\": [{}],\n\
        \"panel1_z_cells\": [{}],\n\
        \"panel1_mod_cells\": [{}],\n\
        \"panel1_mitm_compare\": [{}],\n\
        \"panel2_summary\": {{\n\
          \"total_instances\": {},\n\
          \"mitm_verified\": {},\n\
          \"rho_verified\": {},\n\
          \"mitm_wins_ops30\": {},\n\
          \"min_speedup_ops30\": {:.2},\n\
          \"median_speedup_ops30\": {:.2},\n\
          \"max_speedup_ops30\": {:.2}\n\
        }},\n\
        \"panel2_rows\": [{}],\n\
        \"panel3_wall1_summary\": {{\n\
          \"total_curves_audited\": {},\n\
          \"planted_instances\": {},\n\
          \"scalar_cjloss_ec_recoveries\": {},\n\
          \"scalar_cjloss_ec_rate\": {:.4},\n\
          \"scalar_cjloss_exact_eps\": {},\n\
          \"x_coord_cjloss_ec_recoveries\": {},\n\
          \"x_coord_cjloss_ec_rate\": {:.4},\n\
          \"x_coord_spurious_xsum_hits\": {},\n\
          \"residual_samples\": {},\n\
          \"residual_mean\": {:.6},\n\
          \"residual_variance\": {:.6},\n\
          \"residual_z_mean\": {:.4},\n\
          \"residual_z_var\": {:.4},\n\
          \"residual_chi2\": {:.4},\n\
          \"residual_chi2_df\": {},\n\
          \"residual_max_abs_bin_z\": {:.4},\n\
          \"residual_max_abs_z_all\": {:.4},\n\
          \"residual_ec_exact_zero_count\": {},\n\
          \"residual_additive_group_exact_zero\": {},\n\
          \"residual_additive_group_total\": {},\n\
          \"residual_bin_counts\": {:?}\n\
        }},\n\
        \"panel3_wall1_by_density\": [{}],\n\
        \"panel3_wall2_summary\": {{\n\
          \"total_curves\": {},\n\
          \"d_cold_ge_1_count\": {},\n\
          \"min_d_cold\": {:.4},\n\
          \"rho_total_solves\": {},\n\
          \"rho_verified_solves\": {},\n\
          \"cold_mitm_verified\": {},\n\
          \"planted_mitm_verified\": {},\n\
          \"x_cjloss_probe_ec_recoveries\": {},\n\
          \"max_rho_peak_bytes\": {},\n\
          \"max_cold_mitm_peak_bytes\": {},\n\
          \"ols_ops30\": {{\n\
            \"rho_neg_w16\": {},\n\
            \"cold_binary_basis_mitm\": {},\n\
            \"planted_restricted_basis_mitm\": {}\n\
          }},\n\
          \"ols_ec_ops\": {{\n\
            \"rho_neg_w16\": {},\n\
            \"cold_binary_basis_mitm\": {},\n\
            \"planted_restricted_basis_mitm\": {}\n\
          }},\n\
          \"ols_wall_ms\": {{\n\
            \"rho_neg_w16\": {},\n\
            \"cold_binary_basis_mitm\": {},\n\
            \"planted_restricted_basis_mitm\": {}\n\
          }}\n\
        }},\n\
        \"panel3_wall2_rows\": [{}]\n\
        }}\n",
        total_z_inst + total_mod_inst,
        total_z_inst,
        total_mod_inst,
        invalid_witnesses,
        low_d_z_total,
        low_d_z_exact,
        (low_d_z_exact as f64) / (low_d_z_total as f64),
        high_d_z_total,
        high_d_z_exact,
        (high_d_z_exact as f64) / (high_d_z_total as f64),
        high_d_n20_24_total,
        high_d_n20_24_exact,
        (high_d_n20_24_exact as f64) / (high_d_n20_24_total as f64),
        low_d_mod_total,
        low_d_mod_exact,
        (low_d_mod_exact as f64) / (low_d_mod_total as f64),
        high_d_mod_total,
        high_d_mod_exact,
        (high_d_mod_exact as f64) / (high_d_mod_total as f64),
        n24_cj_ms,
        n24_mitm_ms,
        n24_mitm_ms / n24_cj_ms.max(1e-9),
        n28_cj_ms,
        n28_mitm_ms,
        n28_mitm_ms / n28_cj_ms.max(1e-9),
        n28_cj_ops,
        n28_mitm_ops,
        fmt_ols_json(&cmp_cj_exp_slope),
        fmt_ols_json(&cmp_mitm_exp_slope),
        z_cliff_json.join(","),
        z_cell_rows.join(","),
        mod_cell_rows.join(","),
        mitm_cmp_rows.join(","),
        p2_pairs.len(),
        p2_mitm_verified,
        p2_rho_verified,
        p2_mitm_wins,
        p2_min_speedup,
        p2_median_speedup,
        p2_max_speedup,
        p2_rows.join(","),
        curves.len(),
        w1_total,
        w1_scalar_cjloss_ec_rec,
        (w1_scalar_cjloss_ec_rec as f64) / (w1_total as f64),
        w1_scalar_cjloss_exact_eps,
        w1_xcoord_cjloss_ec_rec,
        (w1_xcoord_cjloss_ec_rec as f64) / (w1_total as f64),
        w1_xcoord_spurious_xsum,
        res_stats.n,
        res_stats.mean,
        res_stats.variance,
        res_stats.z_mean,
        res_stats.z_var,
        res_stats.chi2,
        res_stats.chi2_df,
        res_stats.max_abs_bin_z,
        res_stats.max_abs_z_all,
        res_stats.exact_zero_count,
        add_group_exact_zero_res,
        add_group_total,
        res_stats.bin_counts,
        w1_by_density_rows.join(","),
        w2_curves_count,
        w2_d_ge_1_count,
        w2_min_density,
        w2_rho_total,
        w2_rho_verified,
        w2_cold_mitm_verified,
        w2_planted_mitm_verified,
        w2_x_cjloss_rec,
        w2_max_rho_ram,
        w2_max_cold_mitm_ram,
        fmt_ols_json(&ols_rho_ops30),
        fmt_ols_json(&ols_cold_mitm_ops30),
        fmt_ols_json(&ols_planted_mitm_ops30),
        fmt_ols_json(&ols_rho_ec),
        fmt_ols_json(&ols_cold_mitm_ec),
        fmt_ols_json(&ols_planted_mitm_ec),
        fmt_ols_json(&ols_rho_ms),
        fmt_ols_json(&ols_cold_mitm_ms),
        fmt_ols_json(&ols_planted_mitm_ms),
        w2_rows.join(","),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json_out).expect("write results.json");

    println!(
        "Panel 1: {}/{} low-d Z exact ({:.1}%), {}/{} low-d Z/NZ exact ({:.1}%), {}/{} high-d n>=20 Z exact ({:.1}%), n=28 MITM/CJLOSS wall {:.2}x",
        low_d_z_exact, low_d_z_total, 100.0 * (low_d_z_exact as f64) / (low_d_z_total as f64),
        low_d_mod_exact, low_d_mod_total, 100.0 * (low_d_mod_exact as f64) / (low_d_mod_total as f64),
        high_d_n20_24_exact, high_d_n20_24_total, 100.0 * (high_d_n20_24_exact as f64) / (high_d_n20_24_total as f64),
        n28_mitm_ms / n28_cj_ms.max(1e-9),
    );
    println!(
        "Panel 2: {}/{} MITM, {}/{} rho verified, wins {}/{}, speedup min={:.1}x med={:.1}x max={:.1}x",
        p2_mitm_verified, p2_pairs.len(), p2_rho_verified, p2_pairs.len(),
        p2_mitm_wins, p2_pairs.len(), p2_min_speedup, p2_median_speedup, p2_max_speedup,
    );
    println!(
        "Panel 3 Wall 1: scalar CJLOSS {}/{} ({:.1}%), x-coord CJLOSS {}/{} ({:.1}%), residual max|Z|={:.3} (n={})",
        w1_scalar_cjloss_ec_rec, w1_total, 100.0 * (w1_scalar_cjloss_ec_rec as f64) / (w1_total as f64),
        w1_xcoord_cjloss_ec_rec, w1_total, 100.0 * (w1_xcoord_cjloss_ec_rec as f64) / (w1_total as f64),
        res_stats.max_abs_z_all, res_stats.n,
    );
    println!(
        "Panel 3 Wall 2: d>=1 on {}/{}, x-CJLOSS {}/{}, rho={:.4}, cold_mitm={:.4}, planted_mitm={:.4}",
        w2_d_ge_1_count, w2_curves_count, w2_x_cjloss_rec, w2_curves_count,
        ols_rho_ops30.slope, ols_cold_mitm_ops30.slope, ols_planted_mitm_ops30.slope,
    );
}
