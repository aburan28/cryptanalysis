#![forbid(unsafe_code)]

use prime_kangaroo_gpr_cheon::*;
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ============================================================================
// Minimal zero-dependency JSON parser for SEEDS.json
// ============================================================================

#[derive(Debug, Clone)]
enum JsonVal {
    Num(f64),
    Int(u64),
    Bool,
    Str,
    Arr(Vec<JsonVal>),
    Obj(HashMap<String, JsonVal>),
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
    fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Int(n) => *n,
            JsonVal::Num(f) => *f as u64,
            _ => panic!("expected JSON integer"),
        }
    }
    fn as_f64(&self) -> f64 {
        match self {
            JsonVal::Num(f) => *f,
            JsonVal::Int(n) => *n as f64,
            _ => panic!("expected JSON number"),
        }
    }
    fn get(&self, key: &str) -> &JsonVal {
        self.as_obj()
            .get(key)
            .unwrap_or_else(|| panic!("missing JSON key: {key}"))
    }
}

struct JsonParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> JsonParser<'a> {
    fn new(s: &'a str) -> Self {
        Self {
            bytes: s.as_bytes(),
            pos: 0,
        }
    }
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }
    fn peek(&mut self) -> u8 {
        self.skip_ws();
        self.bytes[self.pos]
    }
    fn parse_val(&mut self) -> JsonVal {
        match self.peek() {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => {
                let _ = self.parse_str();
                JsonVal::Str
            }
            b't' => {
                self.pos += 4;
                JsonVal::Bool
            }
            b'f' => {
                self.pos += 5;
                JsonVal::Bool
            }
            _ => self.parse_num(),
        }
    }
    fn parse_str(&mut self) -> String {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], b'"');
        self.pos += 1;
        let mut s = String::new();
        while self.bytes[self.pos] != b'"' {
            if self.bytes[self.pos] == b'\\' {
                self.pos += 1;
            }
            s.push(self.bytes[self.pos] as char);
            self.pos += 1;
        }
        self.pos += 1;
        s
    }
    fn parse_num(&mut self) -> JsonVal {
        self.skip_ws();
        let start = self.pos;
        let mut is_float = false;
        while self.pos < self.bytes.len() {
            let c = self.bytes[self.pos];
            if c.is_ascii_digit() || c == b'-' {
                self.pos += 1;
            } else if c == b'.' || c == b'e' || c == b'E' || c == b'+' {
                is_float = true;
                self.pos += 1;
            } else {
                break;
            }
        }
        let slice = std::str::from_utf8(&self.bytes[start..self.pos]).unwrap();
        if is_float {
            JsonVal::Num(slice.parse::<f64>().unwrap())
        } else {
            JsonVal::Int(slice.parse::<u64>().unwrap())
        }
    }
    fn parse_arr(&mut self) -> JsonVal {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], b'[');
        self.pos += 1;
        let mut out = Vec::new();
        loop {
            if self.peek() == b']' {
                self.pos += 1;
                break;
            }
            out.push(self.parse_val());
            if self.peek() == b',' {
                self.pos += 1;
            }
        }
        JsonVal::Arr(out)
    }
    fn parse_obj(&mut self) -> JsonVal {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], b'{');
        self.pos += 1;
        let mut map = HashMap::new();
        loop {
            if self.peek() == b'}' {
                self.pos += 1;
                break;
            }
            let k = self.parse_str();
            assert_eq!(self.peek(), b':');
            self.pos += 1;
            let v = self.parse_val();
            map.insert(k, v);
            if self.peek() == b',' {
                self.pos += 1;
            }
        }
        JsonVal::Obj(map)
    }
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

// ============================================================================
// Panel 3 Stats Helper
// ============================================================================

struct StatBucket {
    u_vals: Vec<f64>,
    lsb_ones: u64,
    msb_ones: u64,
    leg_pos: u64,
    hist16: [u64; 16],
    m2_hits: u64,
}

impl StatBucket {
    fn new(cap: usize) -> Self {
        Self {
            u_vals: Vec::with_capacity(cap),
            lsb_ones: 0,
            msb_ones: 0,
            leg_pos: 0,
            hist16: [0u64; 16],
            m2_hits: 0,
        }
    }

    fn push(&mut self, x: u64, p: u64, is_m2_smooth: bool) {
        let u = (x as f64) / (p as f64);
        self.u_vals.push(u);
        if (x & 1) == 1 {
            self.lsb_ones += 1;
        }
        if 2 * x >= p {
            self.msb_ones += 1;
        }
        if legendre_symbol(x, p) == 1 {
            self.leg_pos += 1;
        }
        let bin = ((u * 16.0).floor() as usize).min(15);
        self.hist16[bin] += 1;
        if is_m2_smooth {
            self.m2_hits += 1;
        }
    }
}

struct Panel3StatsReport {
    n_short: usize,
    n_full: usize,
    mean_short: f64,
    mean_full: f64,
    z_mean: f64,
    var_short: f64,
    var_full: f64,
    z_var: f64,
    lsb_short: f64,
    lsb_full: f64,
    z_lsb: f64,
    msb_short: f64,
    msb_full: f64,
    z_msb: f64,
    leg_short: f64,
    leg_full: f64,
    z_leg: f64,
    chi2_hist16: f64,
    z_hist16: f64,
    ks_dist: f64,
    ks_p: f64,
    z_ks: f64,
    m2_short: f64,
    m2_full: f64,
    z_m2: f64,
    max_abs_z: f64,
}

fn two_prop_z(k1: u64, n1: usize, k2: u64, n2: usize) -> (f64, f64, f64) {
    let p1 = k1 as f64 / n1 as f64;
    let p2 = k2 as f64 / n2 as f64;
    let pool = (k1 + k2) as f64 / (n1 + n2) as f64;
    let se = (pool * (1.0 - pool) * (1.0 / n1 as f64 + 1.0 / n2 as f64)).sqrt();
    let z = if se > 0.0 { (p1 - p2) / se } else { 0.0 };
    (p1, p2, z)
}

fn compare_buckets(short_b: &StatBucket, full_b: &StatBucket) -> Panel3StatsReport {
    let n1 = short_b.u_vals.len();
    let n2 = full_b.u_vals.len();
    let m1 = short_b.u_vals.iter().sum::<f64>() / n1 as f64;
    let m2 = full_b.u_vals.iter().sum::<f64>() / n2 as f64;
    let v1 = short_b.u_vals.iter().map(|&u| (u - m1).powi(2)).sum::<f64>() / (n1 - 1) as f64;
    let v2 = full_b.u_vals.iter().map(|&u| (u - m2).powi(2)).sum::<f64>() / (n2 - 1) as f64;
    let se_mean = (v1 / n1 as f64 + v2 / n2 as f64).sqrt();
    let z_mean = if se_mean > 0.0 { (m1 - m2) / se_mean } else { 0.0 };

    // Two-sample variance Z via 4th central moments (asymptotically exact for non-Gaussian Uniform[0,1]!)
    let mu4_1 = short_b.u_vals.iter().map(|&u| (u - m1).powi(4)).sum::<f64>() / n1 as f64;
    let mu4_2 = full_b.u_vals.iter().map(|&u| (u - m2).powi(4)).sum::<f64>() / n2 as f64;
    let var_v1 = (mu4_1 - v1 * v1).max(1e-18) / n1 as f64;
    let var_v2 = (mu4_2 - v2 * v2).max(1e-18) / n2 as f64;
    let z_var = (v1 - v2) / (var_v1 + var_v2).sqrt();

    let (lsb_s, lsb_f, z_lsb) = two_prop_z(short_b.lsb_ones, n1, full_b.lsb_ones, n2);
    let (msb_s, msb_f, z_msb) = two_prop_z(short_b.msb_ones, n1, full_b.msb_ones, n2);
    let (leg_s, leg_f, z_leg) = two_prop_z(short_b.leg_pos, n1, full_b.leg_pos, n2);
    let (m2_s, m2_f, z_m2) = two_prop_z(short_b.m2_hits, n1, full_b.m2_hits, n2);

    // 16-bin two-sample Pearson chi-squared (df = 15) + Wilson-Hilferty normal Z
    let mut chi2 = 0.0;
    let tot = (n1 + n2) as f64;
    for i in 0..16 {
        let o1 = short_b.hist16[i] as f64;
        let o2 = full_b.hist16[i] as f64;
        let row = o1 + o2;
        if row > 0.0 {
            let e1 = row * (n1 as f64 / tot);
            let e2 = row * (n2 as f64 / tot);
            chi2 += (o1 - e1).powi(2) / e1 + (o2 - e2).powi(2) / e2;
        }
    }
    let df = 15.0;
    let z_hist16 = ((chi2 / df).cbrt() - (1.0 - 2.0 / (9.0 * df))) / (2.0 / (9.0 * df)).sqrt();

    let ks_dist = two_sample_ks(&short_b.u_vals, &full_b.u_vals);
    let ks_p = ks_p_value(ks_dist, n1, n2);
    let z_ks = normal_z_from_two_sided_p(ks_p);

    let all_z = [
        z_mean.abs(),
        z_var.abs(),
        z_lsb.abs(),
        z_msb.abs(),
        z_leg.abs(),
        z_hist16.abs(),
        z_ks.abs(),
        z_m2.abs(),
    ];
    let max_abs_z = all_z.iter().copied().fold(0.0f64, f64::max);

    Panel3StatsReport {
        n_short: n1,
        n_full: n2,
        mean_short: m1,
        mean_full: m2,
        z_mean,
        var_short: v1,
        var_full: v2,
        z_var,
        lsb_short: lsb_s,
        lsb_full: lsb_f,
        z_lsb,
        msb_short: msb_s,
        msb_full: msb_f,
        z_msb,
        leg_short: leg_s,
        leg_full: leg_f,
        z_leg,
        chi2_hist16: chi2,
        z_hist16,
        ks_dist,
        ks_p,
        z_ks,
        m2_short: m2_s,
        m2_full: m2_f,
        z_m2,
        max_abs_z,
    }
}

fn stats_to_json(r: &Panel3StatsReport) -> String {
    format!(
        concat!(
            "{{",
            "\"n_short\":{},\"n_full\":{},",
            "\"mean_short\":{},\"mean_full\":{},\"z_mean\":{},",
            "\"var_short\":{},\"var_full\":{},\"z_var\":{},",
            "\"lsb_short\":{},\"lsb_full\":{},\"z_lsb\":{},",
            "\"msb_short\":{},\"msb_full\":{},\"z_msb\":{},",
            "\"leg_short\":{},\"leg_full\":{},\"z_leg\":{},",
            "\"chi2_hist16\":{},\"z_hist16\":{},",
            "\"ks_dist\":{},\"ks_p\":{},\"z_ks\":{},",
            "\"m2_short\":{},\"m2_full\":{},\"z_m2\":{},",
            "\"max_abs_z\":{}",
            "}}"
        ),
        r.n_short,
        r.n_full,
        fmt_f64(r.mean_short),
        fmt_f64(r.mean_full),
        fmt_f64(r.z_mean),
        fmt_f64(r.var_short),
        fmt_f64(r.var_full),
        fmt_f64(r.z_var),
        fmt_f64(r.lsb_short),
        fmt_f64(r.lsb_full),
        fmt_f64(r.z_lsb),
        fmt_f64(r.msb_short),
        fmt_f64(r.msb_full),
        fmt_f64(r.z_msb),
        fmt_f64(r.leg_short),
        fmt_f64(r.leg_full),
        fmt_f64(r.z_leg),
        fmt_f64(r.chi2_hist16),
        fmt_f64(r.z_hist16),
        fmt_f64(r.ks_dist),
        fmt_f64(r.ks_p),
        fmt_f64(r.z_ks),
        fmt_f64(r.m2_short),
        fmt_f64(r.m2_full),
        fmt_f64(r.z_m2),
        fmt_f64(r.max_abs_z),
    )
}

fn ols_to_json(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{},\"intercept\":{},\"r2\":{},\"ci95_lo\":{},\"ci95_hi\":{}}}",
        fmt_f64(o.slope),
        fmt_f64(o.intercept),
        fmt_f64(o.r2),
        fmt_f64(o.ci95_lo),
        fmt_f64(o.ci95_hi),
    )
}

fn main() {
    let t0 = Instant::now();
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
            other => panic!("unexpected argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let raw_seeds = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = JsonParser::new(&raw_seeds).parse_val();
    let streams = cfg.get("streams");

    // ========================================================================
    // PANEL 1: Live Cheon d | (N - 1) Positive Control vs Cold W=16 Pollard Rho
    // ========================================================================
    let p1_t0 = Instant::now();
    let p1_cfg = cfg.get("panel1");
    let p1_bits: Vec<u32> = p1_cfg
        .get("bit_schedule")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p1_targets_per_curve = p1_cfg.get("targets_per_curve").as_u64() as usize;

    let mut rng_p1_curve = SplitMix64::new(streams.get("panel1_curve_gen").as_u64());
    let mut rng_p1_tgt = SplitMix64::new(streams.get("panel1_targets").as_u64());
    let mut rng_p1_rho = SplitMix64::new(streams.get("panel1_rho_walks").as_u64());

    let mut p1_rows_json = Vec::new();
    let mut p1_log2_n = Vec::new();
    let mut p1_log2_csteps = Vec::new();
    let mut p1_log2_cops = Vec::new();
    let mut p1_log2_rops = Vec::new();
    let mut p1_total_solves = 0usize;
    let mut p1_cheon_verified = 0usize;
    let mut p1_rho_verified = 0usize;
    type BitStats = (Vec<f64>, Vec<f64>, Vec<f64>);
    let mut p1_by_bits: HashMap<u32, BitStats> = HashMap::new();

    for (cidx, &bits) in p1_bits.iter().enumerate() {
        let (curve, d) = generate_cheon_curve(bits, &mut rng_p1_curve);
        let zeta = primitive_root_mod_prime(curve.order);
        let m = (curve.order - 1) / d;

        let mut c_steps_sum = 0u64;
        let mut c_ops_sum = 0u64;
        let mut r_ops_sum = 0u64;
        let mut c_ver = 0usize;
        let mut r_ver = 0usize;
        let mut c_ms_sum = 0.0f64;
        let mut r_ms_sum = 0.0f64;

        for _ in 0..p1_targets_per_curve {
            let k = rng_p1_tgt.gen_range_u64(1, curve.order - 1);
            let q_pt = curve.mul(curve.gen, k);
            let k_d = mod_pow(k, d, curve.order);
            let q_d = curve.mul(curve.gen, k_d);

            let tc = Instant::now();
            let cres = solve_cheon_rm1(&curve, q_pt, q_d, d, zeta);
            c_ms_sum += tc.elapsed().as_secs_f64() * 1000.0;
            assert!(cres.verified && cres.k_rec == k, "Panel 1 Cheon verify failed");
            c_ver += 1;
            p1_cheon_verified += 1;
            c_steps_sum += cres.cheon_steps;
            c_ops_sum += cres.cheon_ec_ops;

            let rseed = rng_p1_rho.next_u64();
            let tr = Instant::now();
            let rres = solve_pollard_rho_w16(&curve, q_pt, rseed);
            r_ms_sum += tr.elapsed().as_secs_f64() * 1000.0;
            assert!(rres.verified && rres.k_rec == k, "Panel 1 Rho verify failed");
            r_ver += 1;
            p1_rho_verified += 1;
            r_ops_sum += rres.ec_ops;
            p1_total_solves += 1;
        }

        let tf = p1_targets_per_curve as f64;
        let mean_csteps = c_steps_sum as f64 / tf;
        let mean_cops = c_ops_sum as f64 / tf;
        let mean_rops = r_ops_sum as f64 / tf;
        let l2n = (curve.order as f64).log2();
        p1_log2_n.push(l2n);
        p1_log2_csteps.push(mean_csteps.log2());
        p1_log2_cops.push(mean_cops.log2());
        p1_log2_rops.push(mean_rops.log2());

        let entry = p1_by_bits.entry(bits).or_default();
        entry.0.push(mean_csteps);
        entry.1.push(mean_cops);
        entry.2.push(mean_rops);

        p1_rows_json.push(format!(
            concat!(
                "{{",
                "\"curve_idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"d\":{},\"m\":{},\"zeta\":{},",
                "\"targets\":{},\"cheon_verified\":{},\"rho_verified\":{},",
                "\"mean_cheon_steps\":{},\"mean_cheon_ec_ops\":{},\"mean_rho_ec_ops\":{},",
                "\"step_speedup_vs_rho\":{},\"ec_op_speedup_vs_rho\":{},",
                "\"mean_cheon_ms\":{},\"mean_rho_ms\":{}",
                "}}"
            ),
            cidx,
            bits,
            curve.p,
            curve.a,
            curve.b,
            curve.order,
            d,
            m,
            zeta,
            p1_targets_per_curve,
            c_ver,
            r_ver,
            fmt_f64(mean_csteps),
            fmt_f64(mean_cops),
            fmt_f64(mean_rops),
            fmt_f64(mean_rops / mean_csteps),
            fmt_f64(mean_rops / mean_cops),
            fmt_f64(c_ms_sum / tf),
            fmt_f64(r_ms_sum / tf),
        ));
    }

    let p1_ols_csteps = ols_fit(&p1_log2_n, &p1_log2_csteps);
    let p1_ols_cops = ols_fit(&p1_log2_n, &p1_log2_cops);
    let p1_ols_rops = ols_fit(&p1_log2_n, &p1_log2_rops);

    let mut p1_bit_keys: Vec<u32> = p1_by_bits.keys().copied().collect();
    p1_bit_keys.sort_unstable();
    let mut p1_bit_summary_json = Vec::new();
    let mut bits28_step_speedup = 0.0f64;
    let mut bits28_ecop_speedup = 0.0f64;
    for b in p1_bit_keys {
        let (cs, co, ro) = &p1_by_bits[&b];
        let mcs = cs.iter().sum::<f64>() / cs.len() as f64;
        let mco = co.iter().sum::<f64>() / co.len() as f64;
        let mro = ro.iter().sum::<f64>() / ro.len() as f64;
        let s_sp = mro / mcs;
        let o_sp = mro / mco;
        if b == 28 {
            bits28_step_speedup = s_sp;
            bits28_ecop_speedup = o_sp;
        }
        p1_bit_summary_json.push(format!(
            "{{\"bits\":{},\"curves\":{},\"mean_cheon_steps\":{},\"mean_cheon_ec_ops\":{},\"mean_rho_ec_ops\":{},\"step_speedup\":{},\"ec_op_speedup\":{}}}",
            b,
            cs.len(),
            fmt_f64(mcs),
            fmt_f64(mco),
            fmt_f64(mro),
            fmt_f64(s_sp),
            fmt_f64(o_sp),
        ));
    }
    let p1_wall_s = p1_t0.elapsed().as_secs_f64();

    // ========================================================================
    // PANEL 2: Bounded-Interval Kangaroo Shootout (24..32b, W in {2^12..2^24})
    // ========================================================================
    let p2_t0 = Instant::now();
    let p2_cfg = cfg.get("panel2");
    let p2_bits: Vec<u32> = p2_cfg
        .get("bit_schedule")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p2_wexps: Vec<u32> = p2_cfg
        .get("width_exponents")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p2_targets_cw = p2_cfg.get("targets_per_curve_width").as_u64() as usize;
    let dp_2k_4k: Vec<u32> = p2_cfg
        .get("dp_bits_2k_4k")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let dp_gpr: Vec<u32> = p2_cfg
        .get("dp_bits_gpr")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let r_2k_4k = p2_cfg.get("jump_table_size_2k_4k").as_u64() as usize;
    let r_gpr = p2_cfg.get("jump_table_size_gpr").as_u64() as usize;

    let mut rng_p2_curve = SplitMix64::new(streams.get("panel2_curve_gen").as_u64());
    let mut rng_p2_tgt = SplitMix64::new(streams.get("panel2_targets").as_u64());
    let mut rng_p2_jump = SplitMix64::new(streams.get("panel2_jumps").as_u64());
    let mut rng_p2_gpr = SplitMix64::new(streams.get("panel2_gpr_starts").as_u64());

    let p2_curves: Vec<Curve> = p2_bits
        .iter()
        .map(|&b| generate_prime_order_curve(b, (1u64 << 24) + 1024, &mut rng_p2_curve))
        .collect();

    let solver_names = [
        "bsgs_centered_negation",
        "gpr_equivalence_kangaroo",
        "four_kangaroo",
        "pollard_2kangaroo",
    ];
    // Accumulators: [solver_idx][width_idx] -> Vec<(steps, norm_const, peak_ram, table_entries)>
    type TrialRec = (u64, f64, usize, usize);
    let mut p2_acc: Vec<Vec<Vec<TrialRec>>> =
        vec![vec![Vec::new(); p2_wexps.len()]; 4];
    let mut p2_total_solves = 0usize;
    let mut p2_total_verified = 0usize;

    for curve in &p2_curves {
        for (wi, &w_exp) in p2_wexps.iter().enumerate() {
            let w = 1u64 << w_exp;
            let sq = (w as f64).sqrt();
            let jt2 = build_jump_table(curve, 0.50 * sq, r_2k_4k, false, &mut rng_p2_jump);
            let jt4 = build_jump_table(curve, 0.54 * sq, r_2k_4k, true, &mut rng_p2_jump);
            let jtg = build_gpr_jump_table(curve, w, dp_gpr[wi], r_gpr, &mut rng_p2_jump);

            for _ in 0..p2_targets_cw {
                let k = rng_p2_tgt.gen_range_u64(0, w);
                let q_pt = curve.mul(curve.gen, k);

                let r_bsgs = solve_bsgs_centered_negation(curve, q_pt, w);
                let r_gpr = solve_gpr_equivalence_kangaroo(
                    curve,
                    q_pt,
                    w,
                    dp_gpr[wi],
                    &jtg,
                    rng_p2_gpr.next_u64(),
                );
                let r_4k = solve_four_kangaroo(curve, q_pt, w, dp_2k_4k[wi], &jt4);
                let r_2k = solve_pollard_2kangaroo(curve, q_pt, w, dp_2k_4k[wi], &jt2);

                let res_arr = [r_bsgs, r_gpr, r_4k, r_2k];
                for (si, r) in res_arr.into_iter().enumerate() {
                    assert!(
                        r.verified && r.k_rec == k,
                        "Panel 2 solver {} failed verification",
                        solver_names[si]
                    );
                    p2_total_solves += 1;
                    p2_total_verified += 1;
                    p2_acc[si][wi].push((r.steps, r.steps as f64 / sq, r.peak_ram_bytes, r.table_entries));
                }
            }
        }
    }

    let mut p2_width_rows_json = Vec::new();
    let mut p2_solver_summary_json = Vec::new();
    let mut p2_pooled_consts = [0.0f64; 4];
    let mut p2_w24_consts = [0.0f64; 4];
    let mut p2_ols_slopes = [0.0f64; 4];
    let mut p2_max_kang_ram = 0usize;

    for (si, sname) in solver_names.iter().enumerate() {
        let mut xs_w = Vec::new();
        let mut ys_steps = Vec::new();
        let mut all_consts = Vec::new();
        let mut max_ram = 0usize;
        let mut mean_dps_w24 = 0.0f64;

        for (wi, &w_exp) in p2_wexps.iter().enumerate() {
            let v = &p2_acc[si][wi];
            let nf = v.len() as f64;
            let mean_steps = v.iter().map(|t| t.0 as f64).sum::<f64>() / nf;
            let mean_c = v.iter().map(|t| t.1).sum::<f64>() / nf;
            let var_c = v.iter().map(|t| (t.1 - mean_c).powi(2)).sum::<f64>() / (nf - 1.0);
            let se_c = (var_c / nf).sqrt();
            let mean_ram = v.iter().map(|t| t.2 as f64).sum::<f64>() / nf;
            let peak_ram = v.iter().map(|t| t.2).max().unwrap_or(0);
            let mean_ent = v.iter().map(|t| t.3 as f64).sum::<f64>() / nf;

            max_ram = max_ram.max(peak_ram);
            xs_w.push(w_exp as f64);
            ys_steps.push(mean_steps.log2());
            for t in v {
                all_consts.push(t.1);
            }
            if w_exp == 24 {
                p2_w24_consts[si] = mean_c;
                mean_dps_w24 = mean_ent;
            }
            p2_width_rows_json.push(format!(
                "{{\"solver\":\"{}\",\"w_exp\":{},\"w\":{},\"n_trials\":{},\"mean_steps\":{},\"mean_const\":{},\"se_const\":{},\"mean_ram_bytes\":{},\"peak_ram_bytes\":{},\"mean_table_entries\":{}}}",
                sname,
                w_exp,
                1u64 << w_exp,
                v.len(),
                fmt_f64(mean_steps),
                fmt_f64(mean_c),
                fmt_f64(se_c),
                fmt_f64(mean_ram),
                peak_ram,
                fmt_f64(mean_ent),
            ));
        }

        let pooled_c = all_consts.iter().sum::<f64>() / all_consts.len() as f64;
        let pooled_var = all_consts
            .iter()
            .map(|&c| (c - pooled_c).powi(2))
            .sum::<f64>()
            / (all_consts.len() - 1) as f64;
        let pooled_se = (pooled_var / all_consts.len() as f64).sqrt();
        let fit = ols_fit(&xs_w, &ys_steps);
        p2_pooled_consts[si] = pooled_c;
        p2_ols_slopes[si] = fit.slope;
        if si >= 1 {
            p2_max_kang_ram = p2_max_kang_ram.max(max_ram);
        }

        p2_solver_summary_json.push(format!(
            "{{\"solver\":\"{}\",\"n_trials\":{},\"pooled_const\":{},\"pooled_se\":{},\"w24_const\":{},\"peak_ram_bytes\":{},\"w24_mean_entries\":{},\"ols_w\":{}}}",
            sname,
            all_consts.len(),
            fmt_f64(pooled_c),
            fmt_f64(pooled_se),
            fmt_f64(p2_w24_consts[si]),
            max_ram,
            fmt_f64(mean_dps_w24),
            ols_to_json(&fit),
        ));
    }
    let p2_wall_s = p2_t0.elapsed().as_secs_f64();

    // ========================================================================
    // PANEL 3: Short-Exponent Indistinguishability Audit (24 Curves 16..24b)
    // ========================================================================
    let p3_t0 = Instant::now();
    let p3_cfg = cfg.get("panel3");
    let p3_bits: Vec<u32> = p3_cfg
        .get("bit_schedule")
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let w_half_map = p3_cfg.get("w_half_samples_by_bits").as_obj();
    let m2_smooth_c = p3_cfg.get("m2_smooth_c").as_f64();

    let mut rng_p3_curve = SplitMix64::new(streams.get("panel3_curve_gen").as_u64());
    let mut rng_p3_short = SplitMix64::new(streams.get("panel3_short_samples").as_u64());
    let mut rng_p3_full = SplitMix64::new(streams.get("panel3_full_samples").as_u64());

    let mut b_half_short = StatBucket::new(16384);
    let mut b_half_full = StatBucket::new(16384);
    let mut b_qtr_short = StatBucket::new(1024);
    let mut b_qtr_full = StatBucket::new(1024);
    let mut b_ctrl_short = StatBucket::new(16384);
    let mut b_ctrl_full = StatBucket::new(16384);
    let mut p3_curves_json = Vec::new();

    for (cidx, &bits) in p3_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, 1u64 << bits, &mut rng_p3_curve);
        let (smooth_bits, fb_pairs) = build_m2_smooth_bitset(&curve, m2_smooth_c);

        // Regime 1: W = floor(N^0.50), strictly distinct samples without replacement
        let w_half = (curve.order as f64).sqrt().floor() as u64;
        let quota_half = w_half_map
            .get(&bits.to_string())
            .expect("missing quota for bit length")
            .as_u64() as usize;
        assert!(quota_half as u64 <= w_half);
        let ks_half = sample_distinct_u64(1, w_half, quota_half, &mut rng_p3_short);
        let kf_half = sample_distinct_u64(1, curve.order - 1, quota_half, &mut rng_p3_full);

        for &k in &ks_half {
            let pt = curve.mul(curve.gen, k);
            b_half_short.push(pt.x, curve.p, bitset_contains(&smooth_bits, pt.x));
            // Positive control: additive linear coordinate x_lin = k mod p
            let x_lin = k % curve.p;
            b_ctrl_short.push(x_lin, curve.p, bitset_contains(&smooth_bits, x_lin));
        }
        for &k in &kf_half {
            let pt = curve.mul(curve.gen, k);
            b_half_full.push(pt.x, curve.p, bitset_contains(&smooth_bits, pt.x));
            let x_lin = k % curve.p;
            b_ctrl_full.push(x_lin, curve.p, bitset_contains(&smooth_bits, x_lin));
        }

        // Regime 2: W = floor(N^0.25), exhaustive all distinct k in [1, W]
        let w_qtr = (curve.order as f64).powf(0.25).floor() as u64;
        let kf_qtr = sample_distinct_u64(1, curve.order - 1, w_qtr as usize, &mut rng_p3_full);
        for k in 1..=w_qtr {
            let pt = curve.mul(curve.gen, k);
            b_qtr_short.push(pt.x, curve.p, bitset_contains(&smooth_bits, pt.x));
        }
        for &k in &kf_qtr {
            let pt = curve.mul(curve.gen, k);
            b_qtr_full.push(pt.x, curve.p, bitset_contains(&smooth_bits, pt.x));
        }

        p3_curves_json.push(format!(
            "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"w_quarter\":{},\"w_half\":{},\"n_half\":{},\"fb_pairs\":{}}}",
            cidx, bits, curve.p, curve.order, w_qtr, w_half, quota_half, fb_pairs
        ));
    }

    let rep_half = compare_buckets(&b_half_short, &b_half_full);
    let rep_qtr = compare_buckets(&b_qtr_short, &b_qtr_full);
    let rep_ctrl = compare_buckets(&b_ctrl_short, &b_ctrl_full);
    let p3_wall_s = p3_t0.elapsed().as_secs_f64();
    let total_wall_s = t0.elapsed().as_secs_f64();

    // ========================================================================
    // Assemble JSON Output
    // ========================================================================
    let out_json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-KANGAROO-GPR-CHEON-INTERVAL-20261225\",\n",
            "  \"total_wall_s\": {},\n",
            "  \"panel1_wall_s\": {},\n",
            "  \"panel2_wall_s\": {},\n",
            "  \"panel3_wall_s\": {},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_solves\": {},\n",
            "    \"cheon_verified\": {},\n",
            "    \"rho_verified\": {},\n",
            "    \"ols_cheon_steps\": {},\n",
            "    \"ols_cheon_ec_ops\": {},\n",
            "    \"ols_rho_ec_ops\": {},\n",
            "    \"bits28_step_speedup\": {},\n",
            "    \"bits28_ec_op_speedup\": {},\n",
            "    \"by_bits\": [{}]\n",
            "  }},\n",
            "  \"panel1_rows\": [{}],\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_solves\": {},\n",
            "    \"total_verified\": {},\n",
            "    \"pooled_const_bsgs\": {},\n",
            "    \"pooled_const_gpr\": {},\n",
            "    \"pooled_const_4kang\": {},\n",
            "    \"pooled_const_2kang\": {},\n",
            "    \"w24_const_bsgs\": {},\n",
            "    \"w24_const_gpr\": {},\n",
            "    \"w24_const_4kang\": {},\n",
            "    \"w24_const_2kang\": {},\n",
            "    \"hierarchy_pooled_strict\": {},\n",
            "    \"hierarchy_w24_strict\": {},\n",
            "    \"max_kangaroo_peak_ram_bytes\": {},\n",
            "    \"ols_slope_bsgs\": {},\n",
            "    \"ols_slope_gpr\": {},\n",
            "    \"ols_slope_4kang\": {},\n",
            "    \"ols_slope_2kang\": {},\n",
            "    \"solvers\": [{}]\n",
            "  }},\n",
            "  \"panel2_width_rows\": [{}],\n",
            "  \"panel3_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"w_half\": {},\n",
            "    \"w_quarter\": {},\n",
            "    \"linear_positive_control\": {},\n",
            "    \"max_abs_z_ec\": {}\n",
            "  }},\n",
            "  \"panel3_curves\": [{}]\n",
            "}}\n"
        ),
        fmt_f64(total_wall_s),
        fmt_f64(p1_wall_s),
        fmt_f64(p2_wall_s),
        fmt_f64(p3_wall_s),
        p1_bits.len(),
        p1_total_solves,
        p1_cheon_verified,
        p1_rho_verified,
        ols_to_json(&p1_ols_csteps),
        ols_to_json(&p1_ols_cops),
        ols_to_json(&p1_ols_rops),
        fmt_f64(bits28_step_speedup),
        fmt_f64(bits28_ecop_speedup),
        p1_bit_summary_json.join(", "),
        p1_rows_json.join(", "),
        p2_curves.len(),
        p2_total_solves,
        p2_total_verified,
        fmt_f64(p2_pooled_consts[0]),
        fmt_f64(p2_pooled_consts[1]),
        fmt_f64(p2_pooled_consts[2]),
        fmt_f64(p2_pooled_consts[3]),
        fmt_f64(p2_w24_consts[0]),
        fmt_f64(p2_w24_consts[1]),
        fmt_f64(p2_w24_consts[2]),
        fmt_f64(p2_w24_consts[3]),
        p2_pooled_consts[0] < p2_pooled_consts[1]
            && p2_pooled_consts[1] < p2_pooled_consts[2]
            && p2_pooled_consts[2] < p2_pooled_consts[3],
        p2_w24_consts[0] < p2_w24_consts[1]
            && p2_w24_consts[1] < p2_w24_consts[2]
            && p2_w24_consts[2] < p2_w24_consts[3],
        p2_max_kang_ram,
        fmt_f64(p2_ols_slopes[0]),
        fmt_f64(p2_ols_slopes[1]),
        fmt_f64(p2_ols_slopes[2]),
        fmt_f64(p2_ols_slopes[3]),
        p2_solver_summary_json.join(", "),
        p2_width_rows_json.join(", "),
        p3_bits.len(),
        stats_to_json(&rep_half),
        stats_to_json(&rep_qtr),
        stats_to_json(&rep_ctrl),
        fmt_f64(rep_half.max_abs_z.max(rep_qtr.max_abs_z)),
        p3_curves_json.join(", "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, out_json).expect("write results.json");

    eprintln!(
        "Wave 64C complete in {:.3}s (P1={:.3}s, P2={:.3}s, P3={:.3}s)",
        total_wall_s, p1_wall_s, p2_wall_s, p3_wall_s
    );
    eprintln!(
        "  P1: {}/{} Cheon, {}/{} Rho verified | slopes steps={:.4} ec_ops={:.4} rho={:.4} | 28b speedup steps={:.2}x ec_ops={:.2}x",
        p1_cheon_verified,
        p1_total_solves,
        p1_rho_verified,
        p1_total_solves,
        p1_ols_csteps.slope,
        p1_ols_cops.slope,
        p1_ols_rops.slope,
        bits28_step_speedup,
        bits28_ecop_speedup
    );
    eprintln!(
        "  P2: {}/{} verified | pooled S/sqrt(W): bsgs={:.4} < gpr={:.4} < 4k={:.4} < 2k={:.4} | slopes: {:.4}, {:.4}, {:.4}, {:.4} | max_kang_ram={}B",
        p2_total_verified,
        p2_total_solves,
        p2_pooled_consts[0],
        p2_pooled_consts[1],
        p2_pooled_consts[2],
        p2_pooled_consts[3],
        p2_ols_slopes[0],
        p2_ols_slopes[1],
        p2_ols_slopes[2],
        p2_ols_slopes[3],
        p2_max_kang_ram
    );
    eprintln!(
        "  P3: W=N^0.50 (n={}) max|Z|={:.3} | W=N^0.25 (n={}) max|Z|={:.3} | linear_ctrl max|Z|={:.1}",
        rep_half.n_short, rep_half.max_abs_z, rep_qtr.n_short, rep_qtr.max_abs_z, rep_ctrl.max_abs_z
    );
}
