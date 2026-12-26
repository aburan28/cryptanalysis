#![forbid(unsafe_code)]

mod agm;
mod ec;
mod padic;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use agm::{
    brute_force_count_f2n, mestre_2adic_agm_point_count, verify_univariate_2adic_agm_quadratic,
};
use ec::{
    curve_from_j_zp4, exact_class_number_and_height, pollard_rho_w16_neg, smart_padic_log_mod_p,
    CurveZp4, FpCurve, FpPoint, SplitMix64,
};
use padic::{mod_inv_u64, Zp4, Zp4Ctx};

// ---------- Minimal zero-dependency JSON parser for SEEDS.json ----------

#[derive(Debug, Clone)]
enum JVal {
    Num(i128),
    Str(String),
    Arr(Vec<JVal>),
    Obj(Vec<(String, JVal)>),
    Bool,
    Null,
}

impl JVal {
    fn get(&self, key: &str) -> &JVal {
        if let JVal::Obj(entries) = self {
            for (k, v) in entries {
                if k == key {
                    return v;
                }
            }
        }
        panic!("missing JSON key: {}", key);
    }
    fn as_i128(&self) -> i128 {
        match self {
            JVal::Num(v) => *v,
            _ => panic!("expected number"),
        }
    }
    fn as_u64(&self) -> u64 {
        self.as_i128() as u64
    }
    fn as_i64(&self) -> i64 {
        self.as_i128() as i64
    }
    fn as_str(&self) -> &str {
        match self {
            JVal::Str(s) => s,
            _ => panic!("expected string"),
        }
    }
    fn as_arr(&self) -> &[JVal] {
        match self {
            JVal::Arr(a) => a,
            _ => panic!("expected array"),
        }
    }
}

struct JsonParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> JsonParser<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }
    fn parse(&mut self) -> JVal {
        self.skip_ws();
        match self.bytes[self.pos] {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => JVal::Str(self.parse_str()),
            b't' => {
                self.pos += 4;
                JVal::Bool
            }
            b'f' => {
                self.pos += 5;
                JVal::Bool
            }
            b'n' => {
                self.pos += 4;
                JVal::Null
            }
            _ => JVal::Num(self.parse_int()),
        }
    }
    fn parse_str(&mut self) -> String {
        self.pos += 1; // skip '"'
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
    fn parse_int(&mut self) -> i128 {
        let start = self.pos;
        if self.bytes[self.pos] == b'-' {
            self.pos += 1;
        }
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos]).unwrap();
        s.parse::<i128>().unwrap()
    }
    fn parse_arr(&mut self) -> JVal {
        self.pos += 1; // '['
        let mut out = Vec::new();
        loop {
            self.skip_ws();
            if self.bytes[self.pos] == b']' {
                self.pos += 1;
                break;
            }
            out.push(self.parse());
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
        JVal::Arr(out)
    }
    fn parse_obj(&mut self) -> JVal {
        self.pos += 1; // '{'
        let mut out = Vec::new();
        loop {
            self.skip_ws();
            if self.bytes[self.pos] == b'}' {
                self.pos += 1;
                break;
            }
            let k = self.parse_str();
            self.skip_ws();
            assert_eq!(self.bytes[self.pos], b':');
            self.pos += 1;
            let v = self.parse();
            out.push((k, v));
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
        JVal::Obj(out)
    }
}

fn ols_slope_and_r2(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
        syy += (y - my) * (y - my);
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        0.0
    };
    (slope, r2)
}

/// Exact Mann-Whitney ROC-AUC predicting binary label y in {0, 1} from continuous score in [0, 1).
fn compute_roc_auc(scores: &[(f64, bool)]) -> f64 {
    let mut sorted = scores.to_vec();
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    for &(_, y) in &sorted {
        if y {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < sorted.len() {
        let mut j = i + 1;
        while j < sorted.len() && (sorted[j].0 - sorted[i].0).abs() == 0.0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for item in &sorted[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) / 2.0;
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Miller-Madow bias-corrected mutual information in bits on a 16x16 contingency table.
fn compute_mi_bc_bits(counts: &[[u64; 16]; 16], total: u64) -> (f64, f64) {
    let n = total as f64;
    let mut row_s = [0u64; 16];
    let mut col_s = [0u64; 16];
    let mut nz_joint = 0usize;
    for (i, row) in counts.iter().enumerate() {
        for (j, &c) in row.iter().enumerate() {
            row_s[i] += c;
            col_s[j] += c;
            if c > 0 {
                nz_joint += 1;
            }
        }
    }
    let nz_x = row_s.iter().filter(|&&c| c > 0).count();
    let nz_y = col_s.iter().filter(|&&c| c > 0).count();
    let mut mi_raw = 0.0f64;
    for (i, row) in counts.iter().enumerate() {
        for (j, &c) in row.iter().enumerate() {
            if c > 0 {
                let pxy = (c as f64) / n;
                let px = (row_s[i] as f64) / n;
                let py = (col_s[j] as f64) / n;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let df = (nz_joint as f64) - (nz_x as f64) - (nz_y as f64) + 1.0;
    let correction = df / (2.0 * n * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - correction).max(0.0);
    (mi_raw, mi_bc)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::from("SEEDS.json");
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--seeds" && i + 1 < args.len() {
            seeds_path = args[i + 1].clone();
            i += 2;
        } else if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let t_total = Instant::now();
    let raw = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let seeds = JsonParser {
        bytes: raw.as_bytes(),
        pos: 0,
    }
    .parse();

    // =========================================================================
    // PANEL 1: Live Mestre 2-Adic AGM Canonical-Lift Point-Counting Control A
    // =========================================================================
    let t_p1 = Instant::now();
    let p1_curves = seeds.get("panel1_mestre_2adic_agm").get("curves").as_arr();
    let mut p1_exact_matches = 0u64;
    let mut p1_rows = Vec::new();
    let mut p1_log_n = Vec::new();
    let mut p1_log_muls = Vec::new();
    for c in p1_curves {
        let label = c.get("label").as_str().to_string();
        let n = c.get("n").as_u64();
        let poly: Vec<u64> = c.get("poly").as_arr().iter().map(|v| v.as_u64()).collect();
        let c_bits = c.get("c_bits").as_u64();
        let seed_order = c.get("exact_order").as_u64();
        let seed_trace = c.get("exact_trace").as_i64();

        let bf_order = brute_force_count_f2n(&poly, c_bits);
        let bf_trace = ((1u64 << n) + 1) as i64 - (bf_order as i64);
        assert_eq!(bf_order, seed_order);
        assert_eq!(bf_trace, seed_trace);

        let agm_res = mestre_2adic_agm_point_count(&poly, c_bits);
        let matched = agm_res.trace_agm == bf_trace && agm_res.order_agm == bf_order;
        if matched {
            p1_exact_matches += 1;
        }
        p1_log_n.push((n as f64).log2());
        p1_log_muls.push((agm_res.ring_muls as f64).log2());
        p1_rows.push(format!(
            "{{\"label\":\"{}\",\"n\":{},\"c_bits\":{},\"bf_order\":{},\"bf_trace\":{},\"agm_order\":{},\"agm_trace\":{},\"agm_steps\":{},\"ring_muls\":{},\"matched\":{}}}",
            label, n, c_bits, bf_order, bf_trace, agm_res.order_agm, agm_res.trace_agm, agm_res.agm_steps, agm_res.ring_muls, matched
        ));
    }
    let (p1_poly_exp, _) = ols_slope_and_r2(&p1_log_n, &p1_log_muls);
    let p1_quad_vals = verify_univariate_2adic_agm_quadratic();
    let p1_wall_s = t_p1.elapsed().as_secs_f64();

    // =========================================================================
    // PANEL 2A: Anomalous #E(F_p) = p Smart Control & Canonical-Lift Vanishing
    // =========================================================================
    let t_p2a = Instant::now();
    let p2a_node = seeds.get("panel2a_anomalous_smart_control");
    let mut rng_2a = SplitMix64(p2a_node.get("seed").as_u64());
    let p2a_curves = p2a_node.get("curves").as_arr();
    let mut p2a_noncan_solves = 0u64;
    let mut p2a_can_vanish = 0u64;
    let mut p2a_log_p = Vec::new();
    let mut p2a_log_ops = Vec::new();
    let mut p2a_rows = Vec::new();
    for c in p2a_curves {
        let label = c.get("label").as_str().to_string();
        let bits = c.get("bits").as_u64();
        let p = c.get("p").as_u64();
        let a = c.get("a").as_u64();
        let b = c.get("b").as_u64();
        let n_order = c.get("n_order").as_u64();
        assert_eq!(n_order, p);

        let fp = FpCurve { p, a, b };
        let g = fp.find_subgroup_generator(p, 1);
        let k_secret = (rng_2a.next_u64() % (p - 2)) + 2;
        let q = fp.scalar_mul(k_secret, g);
        let (FpPoint::Affine(gx, gy), FpPoint::Affine(qx, qy)) = (g, q) else {
            panic!("affine expected")
        };

        let ctx = Zp4Ctx::new(p);
        // Evaluate psi at delta_b = 0 and delta_b = 1 to get exact non-canonical AND canonical lifts!
        let c0 = CurveZp4::new(ctx, Zp4([a, 0, 0, 0]), Zp4([b, 0, 0, 0]));
        let g0 = c0.hensel_lift_point(gx, gy, 0, 0, 0);
        let (psi_0, _) = smart_padic_log_mod_p(&c0, g0);

        let c1 = CurveZp4::new(ctx, Zp4([a, 0, 0, 0]), Zp4([b, 1, 0, 0]));
        let g1 = c1.hensel_lift_point(gx, gy, 0, 0, 0);
        let (psi_1, _) = smart_padic_log_mod_p(&c1, g1);

        // Pick non-canonical lift (psi != 0 mod p)
        let (nc_curve, delta_nc) = if psi_1 != 0 { (c1, 1u64) } else { (c0, 0u64) };
        let g_nc = nc_curve.hensel_lift_point(gx, gy, 0, 0, 0);
        let q_nc = nc_curve.hensel_lift_point(qx, qy, 0, 0, 0);
        let (psi_g, ops_g) = smart_padic_log_mod_p(&nc_curve, g_nc);
        let (psi_q, ops_q) = smart_padic_log_mod_p(&nc_curve, q_nc);
        let total_smart_ops = ops_g + ops_q;
        let inv_psi_g = mod_inv_u64(psi_g, p).expect("noncanonical psi_g != 0");
        let k_rec = ((psi_q as u128 * inv_psi_g as u128) % (p as u128)) as u64;
        let nc_ok = k_rec == k_secret && fp.scalar_mul(k_rec, g) == q;
        if nc_ok {
            p2a_noncan_solves += 1;
        }

        // Exact canonical lift mod p^2: solve psi_0 + delta_b * (psi_1 - psi_0) == 0 (mod p)
        let slope_psi = (p + psi_1 - psi_0) % p;
        let delta_can = if slope_psi == 0 {
            0
        } else {
            let inv_sl = mod_inv_u64(slope_psi, p).unwrap();
            (((p - psi_0) % p) * inv_sl) % p
        };
        let c_can = CurveZp4::new(ctx, Zp4([a, 0, 0, 0]), Zp4([b, delta_can, 0, 0]));
        let g_can = c_can.hensel_lift_point(gx, gy, 0, 0, 0);
        let (p_g_can, _) = c_can.scalar_mul_u128(p as u128, g_can);
        let (psi_can, _) = smart_padic_log_mod_p(&c_can, g_can);
        let is_p2_zero = p_g_can.x.0[0] == 0 && p_g_can.x.0[1] == 0 && psi_can == 0;
        if is_p2_zero {
            p2a_can_vanish += 1;
        }

        p2a_log_p.push((p as f64).log2());
        p2a_log_ops.push((total_smart_ops as f64).log2());
        p2a_rows.push(format!(
            "{{\"label\":\"{}\",\"bits\":{},\"p\":{},\"delta_nc\":{},\"smart_ops\":{},\"nc_solved\":{},\"delta_can\":{},\"psi_can\":{},\"can_vanished\":{}}}",
            label, bits, p, delta_nc, total_smart_ops, nc_ok, delta_can, psi_can, is_p2_zero
        ));
    }
    let (p2a_ols_slope, _) = ols_slope_and_r2(&p2a_log_p, &p2a_log_ops);
    let p2a_wall_s = t_p2a.elapsed().as_secs_f64();

    // =========================================================================
    // PANEL 2B: Exact Small-|D| Deuring Canonical Lift E^up / (Z / p^4 Z)
    // =========================================================================
    let t_p2b = Instant::now();
    let p2b_node = seeds.get("panel2b_small_d_canonical_lift");
    let mut rng_2b = SplitMix64(p2b_node.get("seed").as_u64());
    let p2b_tpc = p2b_node.get("targets_per_curve").as_u64();
    let p2b_curves = p2b_node.get("curves").as_arr();
    let mut p2b_hd_exact = 0u64;
    let mut p2b_teich_ntorsion = 0u64;
    let mut p2b_teich_zero_log = 0u64;
    let mut p2b_total_targets = 0u64;
    let mut p2b_rows = Vec::new();
    for c in p2b_curves {
        let label = c.get("label").as_str().to_string();
        let bits = c.get("bits").as_u64();
        let cm_d = c.get("cm_D").as_i64();
        let j_exact_int = c.get("j_exact_int").as_i128();
        let p = c.get("p").as_u64();
        let a = c.get("a").as_u64();
        let b = c.get("b").as_u64();
        let twist_s = c.get("twist_s").as_u64();
        let n_prime = c.get("n_prime").as_u64();
        let cofactor = c.get("cofactor").as_u64();

        let ctx = Zp4Ctx::new(p);
        let j0_mod_p = (((j_exact_int % (p as i128)) + (p as i128)) % (p as i128)) as u64;
        // Exact Newton-Hensel lift of Hilbert class polynomial H_D(J) = J - j_D == 0 (mod p^4)
        let h_coeffs = [-j_exact_int, 1i128];
        let j_up = ctx
            .hensel_lift_poly(&h_coeffs, j0_mod_p)
            .expect("exact H_D Hensel root");
        let e_up = curve_from_j_zp4(ctx, j_up, twist_s);
        assert_eq!(e_up.a.0[0], a);
        assert_eq!(e_up.b.0[0], b);
        let j_check = e_up.j_invariant();
        let h_eval = ctx.sub(j_check, ctx.encode_i128(j_exact_int));
        let hd_ok = j_check == j_up && h_eval == ctx.zero();
        if hd_ok {
            p2b_hd_exact += 1;
        }

        let fp = FpCurve { p, a, b };
        let g = fp.find_subgroup_generator(n_prime, cofactor);
        let p3 = (p as u128).pow(3);
        let inv_p3 = mod_inv_u64((p3 % (n_prime as u128)) as u64, n_prime).unwrap() as u128;
        let u_teich = p3 * inv_p3;

        let mut c_ntors = 0u64;
        let mut c_zlog = 0u64;
        for _ in 0..p2b_tpc {
            let k = (rng_2b.next_u64() % (n_prime - 1)) + 1;
            let q = fp.scalar_mul(k, g);
            let FpPoint::Affine(qx, qy) = q else {
                panic!("affine")
            };
            let r1 = rng_2b.next_u64() % p;
            let r2 = rng_2b.next_u64() % p;
            let r3 = rng_2b.next_u64() % p;
            let q0 = e_up.hensel_lift_point(qx, qy, r1, r2, r3);
            debug_assert!(e_up.on_curve(q0));
            let (q_up, _) = e_up.scalar_mul_u128(u_teich, q0);
            let (nq_up, _) = e_up.scalar_mul_u128(n_prime as u128, q_up);
            if let Some(log_v) = e_up.formal_log_e1(nq_up) {
                if nq_up.x == ctx.zero() && nq_up.z == ctx.zero() {
                    c_ntors += 1;
                }
                if log_v == ctx.zero() {
                    c_zlog += 1;
                }
            }
            p2b_total_targets += 1;
        }
        p2b_teich_ntorsion += c_ntors;
        p2b_teich_zero_log += c_zlog;
        p2b_rows.push(format!(
            "{{\"label\":\"{}\",\"bits\":{},\"cm_D\":{},\"p\":{},\"n_prime\":{},\"hd_exact_p4\":{},\"targets\":{},\"ntorsion_ok\":{},\"zero_log_ok\":{}}}",
            label, bits, cm_d, p, n_prime, hd_ok, p2b_tpc, c_ntors, c_zlog
        ));
    }
    let p2b_wall_s = t_p2b.elapsed().as_secs_f64();

    // =========================================================================
    // PANEL 3 & 4: 28 Cold Prime-Order Curves — Double Obstruction + W=16 Rho
    // =========================================================================
    let t_p3 = Instant::now();
    let p3_node = seeds.get("panel3_cold_prime_field_double_obstruction");
    let mut rng_3 = SplitMix64(p3_node.get("seed").as_u64());
    let p3_tpc = p3_node.get("targets_per_curve").as_u64();
    let rho_tpc = p3_node.get("rho_trials_per_curve").as_u64();
    let p3_curves = p3_node.get("curves").as_arr();

    let mut p3a_total_targets = 0u64;
    let mut p3a_teich_ntorsion = 0u64;
    let mut p3a_nonzero_teich_logs = 0u64;
    let mut p3a_otp_exact_matches = 0u64;
    let mut p3a_curves_recovered = 0u64;
    let mut p3a_chance_ratio_hits = 0u64;
    let mut auc_samples: Vec<(f64, bool)> = Vec::with_capacity((p3_curves.len() as usize) * (p3_tpc as usize));
    let mut mi_bins = [[0u64; 16]; 16];

    let mut p3b_log_p = Vec::new();
    let mut p3b_log_h = Vec::new();
    let mut p3b_rows = Vec::new();

    let mut rho_verified = 0u64;
    let mut rho_total = 0u64;
    let mut rho_log_n = Vec::new();
    let mut rho_log_ops = Vec::new();
    let mut rho_s_sum = 0.0f64;

    for c in p3_curves {
        let label = c.get("label").as_str().to_string();
        let bits = c.get("bits").as_u64();
        let p = c.get("p").as_u64();
        let a = c.get("a").as_u64();
        let b = c.get("b").as_u64();
        let n_prime = c.get("n_prime").as_u64();
        let trace = c.get("trace").as_i64();
        let disc_d_pi = c.get("disc_D_pi").as_i64();
        let seed_h = c.get("class_number_h").as_u64();

        // Exact Panel 3B check: D_pi = t^2 - 4p and reduced quadratic form class number h(D_pi)
        assert_eq!(disc_d_pi, trace * trace - 4 * (p as i64));
        let (h_exact, inv_a_sum) = exact_class_number_and_height(disc_d_pi);
        assert_eq!(h_exact, seed_h);
        // Coefficient height bound: max_coeff_bits ~ (pi * sqrt(|D_pi|) / ln 2) * inv_a_sum; total poly bits ~ h * coeff_bits
        let max_coeff_bits =
            (std::f64::consts::PI * ((-disc_d_pi) as f64).sqrt() / std::f64::consts::LN_2)
                * inv_a_sum;
        let poly_total_bits_est = (h_exact as f64) * max_coeff_bits;
        p3b_log_p.push((p as f64).log2());
        p3b_log_h.push((h_exact as f64).log2());

        // Panel 3A: Lift to E^up / (Z / p^4 Z) (any lift with exact N-torsion splitting; even an oracle
        // canonical lift has identical orthogonal splitting E^up(Z/p^4Z) = E(F_p) x E_1(Z/p^4Z))
        let ctx = Zp4Ctx::new(p);
        let a_r1 = rng_3.next_u64() % p;
        let b_r1 = rng_3.next_u64() % p;
        let e_up = CurveZp4::new(ctx, Zp4([a, a_r1, 0, 0]), Zp4([b, b_r1, 0, 0]));
        let fp = FpCurve { p, a, b };
        let g = fp.find_subgroup_generator(n_prime, 1);
        let FpPoint::Affine(gx, gy) = g else {
            panic!("affine")
        };

        let p3 = (p as u128).pow(3);
        let inv_p3 = mod_inv_u64((p3 % (n_prime as u128)) as u64, n_prime).unwrap() as u128;
        let u_teich = p3 * inv_p3;
        let inv_n_zp4 = ctx.inv(ctx.encode_u64(n_prime)).expect("gcd(N, p) = 1");

        // Arbitrary Hensel lift of generator G for Smart-ratio probe
        let g0 = e_up.hensel_lift_point(gx, gy, (rng_3.next_u64() % (p - 1)) + 1, rng_3.next_u64() % p, rng_3.next_u64() % p);
        let (ng0, _) = e_up.scalar_mul_u128(n_prime as u128, g0);
        let log_g0 = ctx.mul(e_up.formal_log_e1(ng0).unwrap(), inv_n_zp4);
        let g0_digit1 = if log_g0.0[1] == 0 { 1 } else { log_g0.0[1] };
        let inv_g0_d1 = mod_inv_u64(g0_digit1, p).unwrap();

        let mut curve_ratio_hits = 0u64;
        for _ in 0..p3_tpc {
            let k = (rng_3.next_u64() % (n_prime - 1)) + 1;
            let q = fp.scalar_mul(k, g);
            let FpPoint::Affine(qx, qy) = q else {
                panic!("affine")
            };
            let r1 = rng_3.next_u64() % p;
            let r2 = rng_3.next_u64() % p;
            let r3 = rng_3.next_u64() % p;
            let q0 = e_up.hensel_lift_point(qx, qy, r1, r2, r3);
            debug_assert!(e_up.on_curve(q0));
            let (q_up, _) = e_up.scalar_mul_u128(u_teich, q0);
            let (nq_up, _) = e_up.scalar_mul_u128(n_prime as u128, q_up);
            let log_q_up = e_up.formal_log_e1(nq_up).expect("[N]Q^up in E_1");
            if nq_up.x == ctx.zero() && nq_up.z == ctx.zero() {
                p3a_teich_ntorsion += 1;
            }
            if log_q_up != ctx.zero() {
                p3a_nonzero_teich_logs += 1;
            }

            // Arbitrary lift OTP decomposition: Q_0 = Q^up + K
            let k_pt = e_up.add(q0, e_up.neg(q_up));
            let log_k = e_up.formal_log_e1(k_pt).expect("K in E_1");
            let (nq0, _) = e_up.scalar_mul_u128(n_prime as u128, q0);
            let log_q0 = ctx.mul(e_up.formal_log_e1(nq0).expect("[N]Q_0 in E_1"), inv_n_zp4);
            if log_q0 == log_k {
                p3a_otp_exact_matches += 1;
            }

            // Statistical leakage probes (AUC & 16x16 MI_bc)
            let score = (log_q0.0[1] as f64) / (p as f64);
            let k_msb = k >= (n_prime / 2);
            auc_samples.push((score, k_msb));

            let bx = (((k as f64) / (n_prime as f64)) * 16.0).floor().min(15.0) as usize;
            let log_div_p = ctx.decode_u128(ctx.div_p(log_q0)) as f64;
            let by = ((log_div_p / (p3 as f64)) * 16.0).floor().min(15.0) as usize;
            mi_bins[bx][by] += 1;

            // Smart-ratio probe: k_hat = log_q0_d1 * log_g0_d1^{-1} mod p
            let k_hat = ((log_q0.0[1] as u128 * inv_g0_d1 as u128) % (p as u128)) as u64;
            if k_hat == k {
                curve_ratio_hits += 1;
                p3a_chance_ratio_hits += 1;
            }
            p3a_total_targets += 1;
        }
        // Systematic recovery criterion: >= 10/1000 hits (> 1% vs chance ~1/p < 0.025%)
        if curve_ratio_hits >= 10 {
            p3a_curves_recovered += 1;
        }

        // Panel 4: Live W=16 negation Pollard rho (4 trials per curve = 112 solves)
        let mut ops_sum = 0u64;
        for tr in 0..rho_tpc {
            let k_sec = (rng_3.next_u64() % (n_prime - 2)) + 2;
            let q = fp.scalar_mul(k_sec, g);
            let (k_rec, ops) = pollard_rho_w16_neg(&fp, n_prime, g, q, rng_3.next_u64() ^ tr);
            if k_rec == k_sec && fp.scalar_mul(k_rec, g) == q {
                rho_verified += 1;
            }
            rho_total += 1;
            ops_sum += ops;
        }
        let mean_rho_ops = (ops_sum as f64) / (rho_tpc as f64);
        let s_rho = mean_rho_ops / (n_prime as f64).sqrt();
        rho_s_sum += s_rho;
        rho_log_n.push((n_prime as f64).log2());
        rho_log_ops.push(mean_rho_ops.log2());

        p3b_rows.push(format!(
            "{{\"label\":\"{}\",\"bits\":{},\"p\":{},\"n_prime\":{},\"trace\":{},\"abs_D_pi\":{},\"h_D_pi\":{},\"max_coeff_bits_est\":{:.2},\"poly_total_bits_est\":{:.2},\"ratio_hits\":{},\"rho_mean_ops\":{:.2},\"rho_S\":{:.4}}}",
            label, bits, p, n_prime, trace, -disc_d_pi, h_exact, max_coeff_bits, poly_total_bits_est, curve_ratio_hits, mean_rho_ops, s_rho
        ));
    }
    let p3_wall_s = t_p3.elapsed().as_secs_f64();

    let roc_auc = compute_roc_auc(&auc_samples);
    let (mi_raw_bits, mi_bc_bits) = compute_mi_bc_bits(&mi_bins, p3a_total_targets);
    let (p3b_ols_slope, p3b_ols_r2) = ols_slope_and_r2(&p3b_log_p, &p3b_log_h);
    let (rho_ols_slope, rho_ols_r2) = ols_slope_and_r2(&rho_log_n, &rho_log_ops);
    let mean_rho_s = rho_s_sum / (p3_curves.len() as f64);
    let total_wall_s = t_total.elapsed().as_secs_f64();

    let falsifier_triggered = p3a_nonzero_teich_logs > 0
        || (roc_auc - 0.5).abs() >= 0.03
        || mi_bc_bits >= 0.02
        || p3a_curves_recovered > 0
        || p3b_ols_slope < 0.30;

    let json_out = format!(
        r#"{{
  "study_id": "PRIME-CANONICAL-LIFT-SATOH-AGM-TEICHMULLER-EC-WALL-20261225",
  "exp_id": "EXP-PAGM-001",
  "wave": "96C",
  "total_wall_s": {:.6},
  "falsifier_triggered": {},
  "verdict": "{}",
  "panel1": {{
    "curves_count": {},
    "exact_matches": {},
    "poly_ring_mul_exponent_vs_n": {:.6},
    "univariate_agm_v2_sequence": {:?},
    "wall_s": {:.6},
    "curves": [
      {}
    ]
  }},
  "panel2a": {{
    "curves_count": {},
    "noncanonical_solves": {},
    "canonical_lift_vanishings": {},
    "ols_slope_log2_ops_vs_log2_p": {:.6},
    "wall_s": {:.6},
    "curves": [
      {}
    ]
  }},
  "panel2b": {{
    "curves_count": {},
    "hd_exact_mod_p4": {},
    "total_targets": {},
    "teichmuller_ntorsion_count": {},
    "teichmuller_zero_log_count": {},
    "wall_s": {:.6},
    "curves": [
      {}
    ]
  }},
  "panel3a": {{
    "curves_count": {},
    "total_targets": {},
    "teichmuller_ntorsion_count": {},
    "nonzero_teichmuller_logs": {},
    "otp_exact_matches": {},
    "arbitrary_lift_roc_auc": {:.6},
    "arbitrary_lift_mi_raw_bits": {:.6},
    "arbitrary_lift_mi_bc_bits": {:.6},
    "chance_ratio_hits": {},
    "cold_curves_solved": {}
  }},
  "panel3b": {{
    "curves_count": {},
    "ols_slope_log2_h_vs_log2_p": {:.6},
    "ols_r2": {:.6},
    "curves": [
      {}
    ]
  }},
  "panel4": {{
    "mestre_agm_verified": {},
    "smart_anomalous_verified": {},
    "rho_total_trials": {},
    "rho_verified_solves": {},
    "rho_ols_slope_vs_n": {:.6},
    "rho_ols_r2": {:.6},
    "rho_mean_S": {:.6},
    "canonical_teichmuller_cold_solves": {},
    "hilbert_degree_ols_slope": {:.6},
    "panel3_4_wall_s": {:.6}
  }}
}}
"#,
        total_wall_s,
        falsifier_triggered,
        if falsifier_triggered {
            "FALSIFIER_TRIGGERED"
        } else {
            "CLOSED_OBSTRUCTED_DOUBLE_WALL"
        },
        p1_curves.len(),
        p1_exact_matches,
        p1_poly_exp,
        p1_quad_vals,
        p1_wall_s,
        p1_rows.join(",\n      "),
        p2a_curves.len(),
        p2a_noncan_solves,
        p2a_can_vanish,
        p2a_ols_slope,
        p2a_wall_s,
        p2a_rows.join(",\n      "),
        p2b_curves.len(),
        p2b_hd_exact,
        p2b_total_targets,
        p2b_teich_ntorsion,
        p2b_teich_zero_log,
        p2b_wall_s,
        p2b_rows.join(",\n      "),
        p3_curves.len(),
        p3a_total_targets,
        p3a_teich_ntorsion,
        p3a_nonzero_teich_logs,
        p3a_otp_exact_matches,
        roc_auc,
        mi_raw_bits,
        mi_bc_bits,
        p3a_chance_ratio_hits,
        p3a_curves_recovered,
        p3_curves.len(),
        p3b_ols_slope,
        p3b_ols_r2,
        p3b_rows.join(",\n      "),
        p1_exact_matches,
        p2a_noncan_solves,
        rho_total,
        rho_verified,
        rho_ols_slope,
        rho_ols_r2,
        mean_rho_s,
        p3a_curves_recovered,
        p3b_ols_slope,
        p3_wall_s
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, &json_out).expect("write measurements.json");
    println!(
        "Wave 96C complete in {:.3}s | P1 AGM {}/{} | P2A Smart {}/{} (can_vanish {}/{}, OLS={:.4}) | P2B CM H_D {}/{} & Teich {}/{} | P3A Cold Teich nonzero={}/{} OTP={}/{} AUC={:.4} MI_bc={:.5}b | P3B h(D_pi) OLS={:.4} | P4 Rho {}/{} (OLS={:.4}, S={:.3})",
        total_wall_s,
        p1_exact_matches,
        p1_curves.len(),
        p2a_noncan_solves,
        p2a_curves.len(),
        p2a_can_vanish,
        p2a_curves.len(),
        p2a_ols_slope,
        p2b_hd_exact,
        p2b_curves.len(),
        p2b_teich_zero_log,
        p2b_total_targets,
        p3a_nonzero_teich_logs,
        p3a_total_targets,
        p3a_otp_exact_matches,
        p3a_total_targets,
        roc_auc,
        mi_bc_bits,
        p3b_ols_slope,
        rho_verified,
        rho_total,
        rho_ols_slope,
        mean_rho_s
    );
}
