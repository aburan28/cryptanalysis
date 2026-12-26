#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_eds_net::{
    berlekamp_massey_fp, build_eds_1d_somos4, build_eds_1d_ward, eds_ladder_1d, fp_matrix_rank,
    gcd_u64, generate_prime_order_curve, mod_add, mod_inv, mod_mul, mod_pow, mod_sub, ols_fit,
    pollard_rho_w16, stange_net_zero_search, BigInt, CurveFp, EcPoint, SplitMix64, StangeNet2D,
};

// Minimal exact JSON value extraction for SEEDS.json (zero external crates)
fn parse_u64_field(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[idx + pat.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn parse_u32_array(text: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[idx + pat.len()..];
    let lbr = rest.find('[').unwrap();
    let rbr = rest[lbr..].find(']').unwrap() + lbr;
    rest[lbr + 1..rbr]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().unwrap())
        .collect()
}

fn parse_usize_array(text: &str, key: &str) -> Vec<usize> {
    parse_u32_array(text, key)
        .into_iter()
        .map(|v| v as usize)
        .collect()
}

fn exact_strict_period(p: u64, n: u64, alpha: u64, beta: u64) -> u64 {
    // Minimal m >= 1 dividing p - 1 such that beta^m == 1 mod p AND
    // alpha^m * beta^{m*(m-1)/2 * N} == 1 mod p
    let pm1 = p - 1;
    let mut divs = Vec::new();
    let mut d = 1u64;
    while d * d <= pm1 {
        if pm1.is_multiple_of(d) {
            divs.push(d);
            if d * d != pm1 {
                divs.push(pm1 / d);
            }
        }
        d += 1;
    }
    divs.sort_unstable();
    for m in divs {
        if mod_pow(beta, m, p) != 1 {
            continue;
        }
        let tri = ((m as u128 * (m - 1) as u128 / 2) % pm1 as u128) as u64;
        let exp_b = ((tri as u128 * (n % pm1) as u128) % pm1 as u128) as u64;
        let coeff = mod_mul(mod_pow(alpha, m, p), mod_pow(beta, exp_b, p), p);
        if coeff == 1 {
            return m * n;
        }
    }
    pm1 * n
}

fn pick_nondegenerate_k(curve: &CurveFp, rng: &mut SplitMix64) -> u64 {
    let p = curve.p;
    let n = curve.order;
    loop {
        let k = rng.gen_range(3, n - 3);
        let q = curve.mul(k, curve.g);
        let (x1, _) = match curve.g {
            EcPoint::Aff(x, y) => (x, y),
            EcPoint::Inf => continue,
        };
        let (x2, _) = match q {
            EcPoint::Aff(x, y) => (x, y),
            EcPoint::Inf => continue,
        };
        if x1 == x2 {
            continue;
        }
        let pq = curve.add(curve.g, q);
        let pmq = curve.add(curve.g, curve.neg(q));
        let (EcPoint::Aff(xpq, _), EcPoint::Aff(xpmq, _)) = (pq, pmq) else {
            continue;
        };
        let psi_q = curve.psi1234(q);
        if psi_q[2] == 0 || psi_q[3] == 0 || psi_q[4] == 0 {
            continue;
        }
        let w_m1_1 = mod_sub(x1, x2, p);
        let w_2_1 = mod_sub(x1, xpq, p);
        let w_1_2 = mod_sub(x2, xpq, p);
        let w_2_m1 = mod_mul(mod_sub(xpmq, x1, p), mod_mul(w_m1_1, w_m1_1, p), p);
        if w_m1_1 != 0 && w_2_1 != 0 && w_1_2 != 0 && w_2_m1 != 0 {
            return k;
        }
    }
}

fn fmt_f64(v: f64) -> String {
    if v.is_nan() || v.is_infinite() {
        "0.0".to_string()
    } else {
        format!("{v:.6}")
    }
}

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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t_total = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let seed_p1_lin = parse_u64_field(&seeds_txt, "panel1_linear_net");
    let seed_p2_curves = parse_u64_field(&seeds_txt, "panel2_curve_gen");
    let seed_p2_ladder = parse_u64_field(&seeds_txt, "panel2_ladder_sample");
    let seed_p2_div = parse_u64_field(&seeds_txt, "panel2_div_null");
    let seed_p3_curves = parse_u64_field(&seeds_txt, "panel3_curve_gen");
    let seed_p3_plant = parse_u64_field(&seeds_txt, "panel3_planted_k");
    let seed_p3_rank = parse_u64_field(&seeds_txt, "panel3_rank_targets");
    let seed_p3_search = parse_u64_field(&seeds_txt, "panel3_search_targets");
    let seed_p3_rho = parse_u64_field(&seeds_txt, "panel3_rho_walks");

    let n_max_div = parse_u64_field(&seeds_txt, "n_max_div") as usize;
    let n_max_asymp = parse_u64_field(&seeds_txt, "n_max_asymp") as usize;
    let k_rec_min = parse_u64_field(&seeds_txt, "k_recover_min") as usize;
    let k_rec_max = parse_u64_field(&seeds_txt, "k_recover_max") as usize;
    let win_radius = parse_u64_field(&seeds_txt, "height_window_radius") as isize;
    let lucas_len = parse_u64_field(&seeds_txt, "lucas_seq_len") as usize;
    let lin_ranks = parse_usize_array(&seeds_txt, "linear_net_ranks");

    let p2_bits = parse_u32_array(&seeds_txt, "panel2_curve_bits");
    let bm_half_lens = parse_usize_array(&seeds_txt, "bm_half_lengths");
    let full_per_max_b = parse_u64_field(&seeds_txt, "full_period_max_bits") as u32;
    let ladder_checks = parse_u64_field(&seeds_txt, "ladder_checks_per_curve") as usize;
    let div_max_n = parse_u64_field(&seeds_txt, "divisibility_max_n") as usize;

    let p3_bits = parse_u32_array(&seeds_txt, "panel3_curve_bits");
    let planted_grid_sz = parse_u64_field(&seeds_txt, "planted_grid_size") as usize;
    let full_rand_max_b = parse_u64_field(&seeds_txt, "full_random_grid_max_bits") as u32;
    let p3_ranks = parse_usize_array(&seeds_txt, "matrix_ranks");
    let search_idxs = parse_usize_array(&seeds_txt, "search_curve_indices");
    let search_targets = parse_u64_field(&seeds_txt, "search_targets_per_curve") as usize;
    let rho_w = parse_u64_field(&seeds_txt, "rho_walk_width") as usize;
    let near_max_d = parse_u64_field(&seeds_txt, "near_zero_max_dist") as usize;

    // ========================================================================
    // Generate Panel 2 & Panel 3 prime-order curves
    // ========================================================================
    let mut rng_p2 = SplitMix64::new(seed_p2_curves);
    let mut used_p2 = Vec::new();
    let mut p2_curves = Vec::with_capacity(p2_bits.len());
    for &b in &p2_bits {
        let c = generate_prime_order_curve(b, &mut rng_p2, &used_p2);
        used_p2.push(c.p);
        p2_curves.push((b, c));
    }

    let mut rng_p3 = SplitMix64::new(seed_p3_curves);
    let mut used_p3 = Vec::new();
    let mut p3_curves = Vec::with_capacity(p3_bits.len());
    for &b in &p3_bits {
        let c = generate_prime_order_curve(b, &mut rng_p3, &used_p3);
        used_p3.push(c.p);
        p3_curves.push((b, c));
    }

    // ========================================================================
    // PANEL 1: Positive Controls (1A Char-0 EDS, 1B Lucas/Fib BM, 1C Linear Net)
    // ========================================================================
    let char0_specs: [(&str, &str, [i64; 4]); 3] = [
        ("37a1", "y^2 + y = x^3 - x, P=(0,0)", [1, 1, -1, 1]),
        ("43a1", "y^2 + y = x^3 + x^2, P=(0,0)", [1, 1, 1, -1]),
        ("53a1", "y^2 + xy + y = x^3 - x^2, P=(0,0)", [1, 1, -1, -2]),
    ];
    let mut p1a_rows_json = Vec::new();
    let mut p1a_div24_ok = 0usize;
    let mut p1a_div24_tot = 0usize;
    let mut p1a_div48_ok = 0usize;
    let mut p1a_div48_tot = 0usize;
    let mut p1a_rec_ok = 0usize;
    let mut p1a_rec_tot = 0usize;
    let mut p1a_min_r2_24 = 1.0f64;
    let mut p1a_min_r2_48 = 1.0f64;

    for (name, eq, init) in &char0_specs {
        let mut w = Vec::with_capacity(n_max_asymp + 1);
        w.push(BigInt::zero());
        for &v in init {
            w.push(BigInt::from_i64(v));
        }
        let w2 = w[2].clone();
        for n in 5..=n_max_asymp {
            let m = n / 2;
            let val = if n % 2 == 1 {
                let wm3 = w[m].mul(&w[m]).mul(&w[m]);
                let wmp1_3 = w[m + 1].mul(&w[m + 1]).mul(&w[m + 1]);
                w[m + 2].mul(&wm3).sub(&w[m - 1].mul(&wmp1_3))
            } else {
                let wmm1_2 = w[m - 1].mul(&w[m - 1]);
                let wmp1_2 = w[m + 1].mul(&w[m + 1]);
                let num = w[m].mul(&w[m + 2].mul(&wmm1_2).sub(&w[m - 2].mul(&wmp1_2)));
                num.exact_div(&w2)
            };
            w.push(val);
        }
        let mut d24_ok = 0usize;
        let mut d24_tot = 0usize;
        for m in 1..=n_max_div {
            let mut n = m;
            while n <= n_max_div {
                d24_tot += 1;
                if w[n].is_divisible_by(&w[m]) {
                    d24_ok += 1;
                }
                n += m;
            }
        }
        let mut d48_ok = 0usize;
        let mut d48_tot = 0usize;
        for m in 1..=n_max_asymp {
            let mut n = m;
            while n <= n_max_asymp {
                d48_tot += 1;
                if w[n].is_divisible_by(&w[m]) {
                    d48_ok += 1;
                }
                n += m;
            }
        }
        p1a_div24_ok += d24_ok;
        p1a_div24_tot += d24_tot;
        p1a_div48_ok += d48_ok;
        p1a_div48_tot += d48_tot;

        let xs24: Vec<f64> = (k_rec_min..=n_max_div).map(|n| (n * n) as f64).collect();
        let ys24: Vec<f64> = (k_rec_min..=n_max_div).map(|n| w[n].ln_abs()).collect();
        let fit24 = ols_fit(&xs24, &ys24);

        let xs48: Vec<f64> = (k_rec_min..=n_max_asymp).map(|n| (n * n) as f64).collect();
        let ys48: Vec<f64> = (k_rec_min..=n_max_asymp).map(|n| w[n].ln_abs()).collect();
        let fit48 = ols_fit(&xs48, &ys48);
        p1a_min_r2_24 = p1a_min_r2_24.min(fit24.r2);
        p1a_min_r2_48 = p1a_min_r2_48.min(fit48.r2);

        // O(1) height-window scalar recovery for k in k_rec_min..=k_rec_max
        let mut rec_ok = 0usize;
        let mut max_raw_err = 0usize;
        let mut max_probes = 0usize;
        for k in k_rec_min..=k_rec_max {
            let target_abs = w[k].abs();
            let est = ((target_abs.ln_abs() - fit48.intercept) / fit48.slope)
                .max(0.0)
                .sqrt()
                .round() as isize;
            let raw_err = (est - k as isize).unsigned_abs();
            max_raw_err = max_raw_err.max(raw_err);
            let mut probes = 0usize;
            let mut found = None;
            for delta in 0..=win_radius {
                let cands: [isize; 2] = if delta == 0 {
                    [est, -1]
                } else {
                    [est - delta, est + delta]
                };
                for &cand in &cands {
                    if cand < k_rec_min as isize || cand > k_rec_max as isize {
                        continue;
                    }
                    probes += 1;
                    if w[cand as usize].abs() == target_abs {
                        found = Some(cand as usize);
                        break;
                    }
                }
                if found.is_some() {
                    break;
                }
            }
            max_probes = max_probes.max(probes);
            if found == Some(k) {
                rec_ok += 1;
            }
        }
        let rec_tot = k_rec_max - k_rec_min + 1;
        p1a_rec_ok += rec_ok;
        p1a_rec_tot += rec_tot;

        p1a_rows_json.push(format!(
            concat!(
                "{{\"curve\":\"{}\",\"equation\":\"{}\",",
                "\"div24_ok\":{},\"div24_total\":{},",
                "\"div48_ok\":{},\"div48_total\":{},",
                "\"c_slope_24\":{},\"r2_24\":{},",
                "\"c_slope_48\":{},\"r2_48\":{},",
                "\"k_recover_ok\":{},\"k_recover_total\":{},",
                "\"max_raw_height_err\":{},\"max_o1_probes\":{},",
                "\"w24_digits\":{},\"w48_digits\":{}}}"
            ),
            name,
            eq,
            d24_ok,
            d24_tot,
            d48_ok,
            d48_tot,
            fmt_f64(fit24.slope),
            fmt_f64(fit24.r2),
            fmt_f64(fit48.slope),
            fmt_f64(fit48.r2),
            rec_ok,
            rec_tot,
            max_raw_err,
            max_probes,
            w[n_max_div].decimal_digits(),
            w[n_max_asymp].decimal_digits(),
        ));
    }

    // Control 1B: Fibonacci & Lucas BM linear complexity over all 24 Panel-2 primes
    let mut fib_exact_2 = 0usize;
    let mut lucas_exact_2 = 0usize;
    let mut max_bm_1b = 0usize;
    for &(_, curve) in &p2_curves {
        let p = curve.p;
        let mut fib = vec![1u64 % p, 1u64 % p];
        let mut luc = vec![1u64 % p, 3u64 % p];
        for i in 2..lucas_len {
            fib.push(mod_add(fib[i - 1], fib[i - 2], p));
            luc.push(mod_add(luc[i - 1], luc[i - 2], p));
        }
        let lf = berlekamp_massey_fp(&fib, p);
        let ll = berlekamp_massey_fp(&luc, p);
        if lf == 2 {
            fib_exact_2 += 1;
        }
        if ll == 2 {
            lucas_exact_2 += 1;
        }
        max_bm_1b = max_bm_1b.max(lf).max(ll);
    }

    // Control 1C: Degenerate / Cuspidal / Anomalous Linear Net W_lin(a,b) = c(a + k*b) mod p
    let mut rng_p1c = SplitMix64::new(seed_p1_lin);
    let mut p1c_rank2_ok = 0usize;
    let mut p1c_rank2_tot = 0usize;
    let mut p1c_k_rec_ok = 0usize;
    let mut p1c_max_rank = 0usize;
    for &(_, curve) in &p3_curves {
        let p = curve.p;
        let c = rng_p1c.gen_range(1, p);
        let k = rng_p1c.gen_range(1, p);
        for &r in &lin_ranks {
            let mut mat = vec![vec![0u64; r]; r];
            for (a, row) in mat.iter_mut().enumerate() {
                for (b, cell) in row.iter_mut().enumerate() {
                    *cell = mod_mul(c, mod_add(a as u64, mod_mul(k, b as u64, p), p), p);
                }
            }
            let rk = fp_matrix_rank(mat, p);
            p1c_rank2_tot += 1;
            p1c_max_rank = p1c_max_rank.max(rk);
            if rk == 2 {
                p1c_rank2_ok += 1;
            }
        }
        // O(1) recovery from 3x3 submatrix kernel (a, b in {0, 1, 2})
        let w = |a: u64, b: u64| mod_mul(c, mod_add(a, mod_mul(k, b, p), p), p);
        let m3 = vec![
            vec![w(0, 0), w(0, 1), w(0, 2)],
            vec![w(1, 0), w(1, 1), w(1, 2)],
            vec![w(2, 0), w(2, 1), w(2, 2)],
        ];
        assert_eq!(fp_matrix_rank(m3.clone(), p), 2);
        let dc = mod_sub(m3[1][0], m3[0][0], p);
        let dck = mod_sub(m3[0][1], m3[0][0], p);
        let k_rec = mod_mul(dck, mod_inv(dc, p).expect("c != 0"), p);
        if k_rec == k {
            p1c_k_rec_ok += 1;
        }
    }

    // ========================================================================
    // PANEL 2: 1D Prime-Field EDS W_n mod p (24 Prime-Order Curves 8..14b)
    // ========================================================================
    let mut rng_p2_lad = SplitMix64::new(seed_p2_ladder);
    let mut rng_p2_div = SplitMix64::new(seed_p2_div);
    let mut p2_rows_json = Vec::new();
    let mut p2_ladder_ok_tot = 0usize;
    let mut p2_ladder_tot = 0usize;
    let mut p2_roa_ok_tot = 0usize;
    let mut p2_roa_tot = 0usize;
    let mut p2_x_ok_tot = 0usize;
    let mut p2_x_tot = 0usize;
    let mut p2_qp_ok_tot = 0usize;
    let mut p2_qp_tot = 0usize;
    let mut p2_period_ok_tot = 0usize;

    let mut bm_ratios_by_m: Vec<Vec<f64>> = vec![Vec::new(); bm_half_lens.len()];
    let mut bm_full_ratios: Vec<f64> = Vec::new();

    // Pooled lifted-divisibility counters
    let mut div_pairs_tot = 0u64;
    let mut eds_exact_div = 0u64;
    let mut null_exact_div = 0u64;
    let mut eds_gcd_gt1 = 0u64;
    let mut null_gcd_gt1 = 0u64;
    let mut eds_log_gcd_sum = 0.0f64;
    let mut eds_log_gcd_sq = 0.0f64;
    let mut null_log_gcd_sum = 0.0f64;
    let mut null_log_gcd_sq = 0.0f64;

    for (idx, &(bits, curve)) in p2_curves.iter().enumerate() {
        let p = curve.p;
        let n = curve.order as usize;
        let psi = curve.psi1234(curve.g);
        let max_len = (2 * n + 2).max(2 * (*bm_half_lens.last().unwrap()) + 2);
        let w_ward = build_eds_1d_ward(p, &psi, max_len);
        let w_somos = build_eds_1d_somos4(p, &psi, max_len);
        assert_eq!(w_ward, w_somos, "Ward vs Somos-4 mismatch on P2 curve {idx}");

        // Shipsey-Stange O(log n) ladder parity checks
        let mut lad_ok = 0usize;
        for j in 0..ladder_checks {
            let k = if j == 0 {
                n as u64
            } else if j == 1 {
                (n + 1) as u64
            } else if j == 2 {
                (2 * n) as u64
            } else {
                rng_p2_lad.gen_range(1, (2 * n) as u64 + 1)
            };
            if eds_ladder_1d(p, &psi, k) == w_ward[k as usize] {
                lad_ok += 1;
            }
        }
        p2_ladder_ok_tot += lad_ok;
        p2_ladder_tot += ladder_checks;

        // Rank of apparition: W_k == 0 <-> N | k for k = 1..=2*N
        let mut roa_ok = 0usize;
        for (k, &wk) in w_ward.iter().enumerate().take(2 * n + 1).skip(1) {
            if (wk == 0) == (k % n == 0) {
                roa_ok += 1;
            }
        }
        p2_roa_ok_tot += roa_ok;
        p2_roa_tot += 2 * n;

        // Exact x([k]P) recovery for all 1..N
        let x1 = match curve.g {
            EcPoint::Aff(x, _) => x,
            EcPoint::Inf => unreachable!(),
        };
        let mut x_ok = 0usize;
        let mut cur = curve.g;
        for k in 1..n {
            if let EcPoint::Aff(xk, _) = cur {
                let num = mod_mul(w_ward[k - 1], w_ward[k + 1], p);
                let den = mod_mul(w_ward[k], w_ward[k], p);
                let x_rec = mod_sub(x1, mod_mul(num, mod_inv(den, p).expect("W_k != 0"), p), p);
                if x_rec == xk {
                    x_ok += 1;
                }
            }
            cur = curve.add(cur, curve.g);
        }
        assert_eq!(cur, EcPoint::Inf);
        p2_x_ok_tot += x_ok;
        p2_x_tot += n - 1;

        // Ward-Shipsey quasi-periodicity: W_{k+N} == alpha * beta^k * W_k mod p for k = 1..=N
        let beta = mod_mul(
            w_ward[n + 2],
            mod_inv(mod_mul(w_ward[n + 1], w_ward[2], p), p).expect("nonzero"),
            p,
        );
        let alpha = mod_mul(w_ward[n + 1], mod_inv(beta, p).expect("nonzero"), p);
        let mut qp_ok = 0usize;
        let mut beta_pow = 1u64;
        for k in 1..=n {
            beta_pow = mod_mul(beta_pow, beta, p);
            let rhs = mod_mul(mod_mul(alpha, beta_pow, p), w_ward[k], p);
            if w_ward[k + n] == rhs {
                qp_ok += 1;
            }
        }
        p2_qp_ok_tot += qp_ok;
        p2_qp_tot += n;

        let strict_period = exact_strict_period(p, n as u64, alpha, beta);
        let per_ok = eds_ladder_1d(p, &psi, 1 + strict_period) == w_ward[1]
            && eds_ladder_1d(p, &psi, 2 + strict_period) == w_ward[2];
        if per_ok {
            p2_period_ok_tot += 1;
        }

        // Berlekamp-Massey linear complexity at M in {64, 128, 256, 512}
        let mut bm_vals = Vec::with_capacity(bm_half_lens.len());
        for (mi, &m_half) in bm_half_lens.iter().enumerate() {
            let l_bm = berlekamp_massey_fp(&w_ward[1..=2 * m_half], p);
            bm_vals.push(l_bm);
            bm_ratios_by_m[mi].push(l_bm as f64 / m_half as f64);
        }
        let bm_full_n = if bits <= full_per_max_b {
            let lf = berlekamp_massey_fp(&w_ward[1..=2 * n], p);
            bm_full_ratios.push(lf as f64 / n as f64);
            Some(lf)
        } else {
            None
        };

        // Mod-p lifted-divisibility destruction on (m, d*m) with m >= 2, d >= 2, d*m <= min(N-1, div_max_n)
        let lim = (n - 1).min(div_max_n);
        let mut c_pairs = 0u64;
        let mut c_eds_gt1 = 0u64;
        let mut c_null_gt1 = 0u64;
        for m in 2..=lim / 2 {
            let wm = w_ward[m];
            let mut dm = 2 * m;
            while dm <= lim {
                let wdm = w_ward[dm];
                let g_eds = gcd_u64(wm, wdm);
                let u = rng_p2_div.gen_range(1, p);
                let v = rng_p2_div.gen_range(1, p);
                let g_null = gcd_u64(u, v);
                c_pairs += 1;
                div_pairs_tot += 1;
                if wm != 0 && wdm.is_multiple_of(wm) {
                    eds_exact_div += 1;
                }
                if v % u == 0 {
                    null_exact_div += 1;
                }
                if g_eds > 1 {
                    c_eds_gt1 += 1;
                    eds_gcd_gt1 += 1;
                }
                if g_null > 1 {
                    c_null_gt1 += 1;
                    null_gcd_gt1 += 1;
                }
                let le = (g_eds as f64).ln();
                let ln_null = (g_null as f64).ln();
                eds_log_gcd_sum += le;
                eds_log_gcd_sq += le * le;
                null_log_gcd_sum += ln_null;
                null_log_gcd_sq += ln_null * ln_null;
                dm += m;
            }
        }

        let bm_full_str = match bm_full_n {
            Some(v) => v.to_string(),
            None => "null".to_string(),
        };
        p2_rows_json.push(format!(
            concat!(
                "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},",
                "\"ladder_ok\":{},\"ladder_total\":{},",
                "\"roa_ok\":{},\"roa_total\":{},",
                "\"x_ok\":{},\"x_total\":{},",
                "\"qp_ok\":{},\"qp_total\":{},",
                "\"alpha\":{},\"beta\":{},\"strict_period\":{},\"period_verified\":{},",
                "\"bm_64\":{},\"bm_128\":{},\"bm_256\":{},\"bm_512\":{},\"bm_full_n\":{},",
                "\"div_pairs\":{},\"eds_gcd_gt1_rate\":{},\"null_gcd_gt1_rate\":{}}}"
            ),
            idx,
            bits,
            p,
            n,
            lad_ok,
            ladder_checks,
            roa_ok,
            2 * n,
            x_ok,
            n - 1,
            qp_ok,
            n,
            alpha,
            beta,
            strict_period,
            per_ok,
            bm_vals[0],
            bm_vals[1],
            bm_vals[2],
            bm_vals[3],
            bm_full_str,
            c_pairs,
            fmt_f64(c_eds_gt1 as f64 / c_pairs as f64),
            fmt_f64(c_null_gt1 as f64 / c_pairs as f64),
        ));
    }

    let nf_div = div_pairs_tot as f64;
    let p_eds_gt1 = eds_gcd_gt1 as f64 / nf_div;
    let p_null_gt1 = null_gcd_gt1 as f64 / nf_div;
    let se_gt1 = ((p_eds_gt1 * (1.0 - p_eds_gt1) + p_null_gt1 * (1.0 - p_null_gt1)) / nf_div).sqrt();
    let z_gcd_gt1 = (p_eds_gt1 - p_null_gt1) / se_gt1;

    let p_eds_ex = eds_exact_div as f64 / nf_div;
    let p_null_ex = null_exact_div as f64 / nf_div;
    let se_ex = ((p_eds_ex * (1.0 - p_eds_ex) + p_null_ex * (1.0 - p_null_ex)) / nf_div).sqrt();
    let z_exact_div = if se_ex > 0.0 {
        (p_eds_ex - p_null_ex) / se_ex
    } else {
        0.0
    };

    let m_eds_lg = eds_log_gcd_sum / nf_div;
    let m_null_lg = null_log_gcd_sum / nf_div;
    let v_eds_lg = (eds_log_gcd_sq / nf_div - m_eds_lg * m_eds_lg).max(0.0);
    let v_null_lg = (null_log_gcd_sq / nf_div - m_null_lg * m_null_lg).max(0.0);
    let z_log_gcd = (m_eds_lg - m_null_lg) / ((v_eds_lg + v_null_lg) / nf_div).sqrt();

    // ========================================================================
    // PANEL 3: 2D Stange Elliptic Net W(a, b) mod p (24 Prime-Order Curves 10..18b)
    // ========================================================================
    let mut rng_p3_plant = SplitMix64::new(seed_p3_plant);
    let mut rng_p3_rank = SplitMix64::new(seed_p3_rank);
    let mut rng_p3_search = SplitMix64::new(seed_p3_search);
    let mut rng_p3_rho = SplitMix64::new(seed_p3_rho);

    let mut p3_plant_zero_ok = 0usize;
    let mut p3_plant_zero_tot = 0usize;
    let mut p3_plant_x_ok = 0usize;
    let mut p3_plant_x_tot = 0usize;
    let mut p3_plant_nontriv_zeros = 0usize;

    let mut p3_rand_zero_ok = 0usize;
    let mut p3_rand_zero_tot = 0usize;
    let mut p3_rand_x_ok = 0usize;
    let mut p3_rand_x_tot = 0usize;
    let mut p3_rand_grids_checked = 0usize;

    let mut p3_raw_full_rank = 0usize;
    let mut p3_raw_full_rank_0idx = 0usize;
    let mut p3_norm_full_rank = 0usize;
    let mut p3_rank_tot = 0usize;
    let mut p3_rank_by_r: Vec<(usize, usize, usize)> = p3_ranks.iter().map(|&r| (r, 0, 0)).collect();

    let mut p3_curve_rows_json = Vec::new();
    let max_r = *p3_ranks.last().unwrap();

    for (idx, &(bits, curve)) in p3_curves.iter().enumerate() {
        let p = curve.p;
        let x1 = match curve.g {
            EcPoint::Aff(x, _) => x,
            EcPoint::Inf => unreachable!(),
        };

        // 3A. Planted small-k zero-locus & x-recovery audit on 24 x 24 grid
        let s = rng_p3_plant.gen_range(3, 10); // k = N - s => zeros at (s,1), (2s,2), ...
        let k_plant = curve.order - s;
        let q_plant = curve.mul(k_plant, curve.g);
        let net_plant =
            StangeNet2D::build(&curve, curve.g, q_plant, planted_grid_sz + 1, planted_grid_sz + 1)
                .expect("planted 2D net");
        let mut pz_ok = 0usize;
        let mut pz_tot = 0usize;
        let mut px_ok = 0usize;
        let mut px_tot = 0usize;
        let mut ntz = 0usize;
        for b in 0..planted_grid_sz {
            let bq = curve.mul(b as u64, q_plant);
            let mut cur = bq;
            for a in 0..planted_grid_sz {
                let w_ab = net_plant.get(a as isize, b as isize);
                let is_inf = cur == EcPoint::Inf;
                pz_tot += 1;
                if (w_ab == 0) == is_inf {
                    pz_ok += 1;
                }
                if is_inf && (a != 0 || b != 0) {
                    ntz += 1;
                }
                if let EcPoint::Aff(xr, _) = cur {
                    if a >= 1 {
                        px_tot += 1;
                        let num = mod_mul(
                            net_plant.get(a as isize + 1, b as isize),
                            net_plant.get(a as isize - 1, b as isize),
                            p,
                        );
                        let den = mod_mul(w_ab, w_ab, p);
                        let x_rec = mod_sub(x1, mod_mul(num, mod_inv(den, p).unwrap(), p), p);
                        if x_rec == xr {
                            px_ok += 1;
                        }
                    }
                }
                cur = curve.add(cur, curve.g);
            }
        }
        p3_plant_zero_ok += pz_ok;
        p3_plant_zero_tot += pz_tot;
        p3_plant_x_ok += px_ok;
        p3_plant_x_tot += px_tot;
        p3_plant_nontriv_zeros += ntz;

        // 3B. Random full-size target Q = [k]P: exact F_p-rank (raw & normalized) for r in {8,16,32,64}
        let k_rank = pick_nondegenerate_k(&curve, &mut rng_p3_rank);
        let q_rank = curve.mul(k_rank, curve.g);
        let grid_lim = if bits <= full_rand_max_b {
            let m_full = (curve.order as f64).sqrt().floor() as usize + 1;
            max_r.max(m_full)
        } else {
            max_r
        };
        let net_rand = StangeNet2D::build(&curve, curve.g, q_rank, grid_lim + 1, grid_lim + 1)
            .expect("random 2D net");

        // Full M x M zero-locus & x-recovery audit on all 10..12b curves
        let mut rz_ok = 0usize;
        let mut rz_tot = 0usize;
        if bits <= full_rand_max_b {
            p3_rand_grids_checked += 1;
            let m_full = (curve.order as f64).sqrt().floor() as usize + 1;
            for b in 0..m_full {
                let mut cur = curve.mul(b as u64, q_rank);
                for a in 0..m_full {
                    let w_ab = net_rand.get(a as isize, b as isize);
                    let is_inf = cur == EcPoint::Inf;
                    rz_tot += 1;
                    p3_rand_zero_tot += 1;
                    if (w_ab == 0) == is_inf {
                        rz_ok += 1;
                        p3_rand_zero_ok += 1;
                    }
                    if let EcPoint::Aff(xr, _) = cur {
                        if a >= 1 {
                            p3_rand_x_tot += 1;
                            let num = mod_mul(
                                net_rand.get(a as isize + 1, b as isize),
                                net_rand.get(a as isize - 1, b as isize),
                                p,
                            );
                            let den = mod_mul(w_ab, w_ab, p);
                            let x_rec = mod_sub(x1, mod_mul(num, mod_inv(den, p).unwrap(), p), p);
                            if x_rec == xr {
                                p3_rand_x_ok += 1;
                            }
                        }
                    }
                    cur = curve.add(cur, curve.g);
                }
            }
        }

        // Compute raw (1..=r and 0..r) and normalized W(a,b)/(W(a,0)W(0,b)) F_p-ranks
        let mut raw_ranks_curve = Vec::with_capacity(p3_ranks.len());
        let mut norm_ranks_curve = Vec::with_capacity(p3_ranks.len());
        for (ri, &r) in p3_ranks.iter().enumerate() {
            let mut m_raw = vec![vec![0u64; r]; r];
            let mut m_raw0 = vec![vec![0u64; r]; r];
            let mut m_norm = vec![vec![0u64; r]; r];
            for a in 0..r {
                for b in 0..r {
                    m_raw0[a][b] = net_rand.get(a as isize, b as isize);
                    let w_ab = net_rand.get((a + 1) as isize, (b + 1) as isize);
                    m_raw[a][b] = w_ab;
                    let den = mod_mul(net_rand.wp[a + 1], net_rand.wq[b + 1], p);
                    m_norm[a][b] = mod_mul(w_ab, mod_inv(den, p).expect("axis != 0"), p);
                }
            }
            let rk_raw = fp_matrix_rank(m_raw, p);
            let rk_raw0 = fp_matrix_rank(m_raw0, p);
            let rk_norm = fp_matrix_rank(m_norm, p);
            raw_ranks_curve.push(rk_raw);
            norm_ranks_curve.push(rk_norm);
            p3_rank_tot += 1;
            p3_rank_by_r[ri].2 += 1;
            if rk_raw == r {
                p3_raw_full_rank += 1;
                p3_rank_by_r[ri].1 += 1;
            }
            if rk_raw0 == r {
                p3_raw_full_rank_0idx += 1;
            }
            if rk_norm == r {
                p3_norm_full_rank += 1;
            }
        }

        p3_curve_rows_json.push(format!(
            concat!(
                "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"planted_s\":{},",
                "\"planted_zero_ok\":{},\"planted_zero_total\":{},\"planted_nontriv_zeros\":{},",
                "\"planted_x_ok\":{},\"planted_x_total\":{},",
                "\"rand_grid_ok\":{},\"rand_grid_total\":{},",
                "\"raw_ranks\":[{},{},{},{}],\"norm_ranks\":[{},{},{},{}]}}"
            ),
            idx,
            bits,
            p,
            curve.order,
            s,
            pz_ok,
            pz_tot,
            ntz,
            px_ok,
            px_tot,
            rz_ok,
            rz_tot,
            raw_ranks_curve[0],
            raw_ranks_curve[1],
            raw_ranks_curve[2],
            raw_ranks_curve[3],
            norm_ranks_curve[0],
            norm_ranks_curve[1],
            norm_ranks_curve[2],
            norm_ranks_curve[3],
        ));
    }

    // 3C. 2D Stange-Net Zero-Search vs Matched W = 16 Pollard Rho (16 curves x 4 targets = 64/64)
    //     + Near-Zero Uniformity Audit (d = 1..5)
    let mut search_rows_json = Vec::new();
    let mut log_n_vec = Vec::new();
    let mut log_net_evals_vec = Vec::new();
    let mut log_net_ops30_vec = Vec::new();
    let mut log_rho_steps_vec = Vec::new();
    let mut log_rho_ops30_vec = Vec::new();
    let mut net_verified_cnt = 0usize;
    let mut rho_verified_cnt = 0usize;
    let mut rho_total_restarts = 0u64;
    let mut rho_peak_bytes_max = 0usize;
    let mut ratio_18b_evals = Vec::new();
    let mut ratio_18b_ops30 = Vec::new();

    let mut near_n = vec![0u64; near_max_d + 1];
    let mut near_u_sum = vec![0.0f64; near_max_d + 1];
    let mut near_low10_cnt = vec![0u64; near_max_d + 1];

    for &ci in &search_idxs {
        let (bits, curve) = p3_curves[ci];
        let p = curve.p;
        let mut c_net_evals = 0u64;
        let mut c_net_ops30 = 0u64;
        let mut c_net_us = 0u64;
        let mut c_rho_steps = 0u64;
        let mut c_rho_ops30 = 0u64;
        let mut c_rho_us = 0u64;

        for _t in 0..search_targets {
            let k_target = pick_nondegenerate_k(&curve, &mut rng_p3_search);
            let q_target = curve.mul(k_target, curve.g);
            let zs = stange_net_zero_search(&curve, curve.g, q_target, near_max_d);
            assert!(zs.verified && zs.k_recovered == k_target);
            net_verified_cnt += 1;

            let rho = pollard_rho_w16(&curve, curve.g, q_target, rho_w, &mut rng_p3_rho);
            assert!(rho.verified && rho.k_recovered == k_target);
            rho_verified_cnt += 1;
            rho_total_restarts += rho.restarts;
            rho_peak_bytes_max = rho_peak_bytes_max.max(rho.peak_bytes);

            c_net_evals += zs.net_evals;
            c_net_ops30 += zs.ops30;
            c_net_us += zs.wall_us;
            c_rho_steps += rho.ec_steps;
            c_rho_ops30 += rho.ops30;
            c_rho_us += rho.wall_us;

            for &(d, val) in &zs.near_zero_samples {
                let u = val as f64 / p as f64;
                near_n[d] += 1;
                near_u_sum[d] += u;
                if u < 0.1 {
                    near_low10_cnt[d] += 1;
                }
            }
        }

        let tf = search_targets as f64;
        let mean_net_evals = c_net_evals as f64 / tf;
        let mean_net_ops30 = c_net_ops30 as f64 / tf;
        let mean_rho_steps = c_rho_steps as f64 / tf;
        let mean_rho_ops30 = c_rho_ops30 as f64 / tf;
        let ln_n = (curve.order as f64).ln();
        log_n_vec.push(ln_n);
        log_net_evals_vec.push(mean_net_evals.ln());
        log_net_ops30_vec.push(mean_net_ops30.ln());
        log_rho_steps_vec.push(mean_rho_steps.ln());
        log_rho_ops30_vec.push(mean_rho_ops30.ln());

        let eval_ratio = mean_net_evals / mean_rho_steps;
        let ops30_ratio = mean_net_ops30 / mean_rho_ops30;
        if bits == 18 {
            ratio_18b_evals.push(eval_ratio);
            ratio_18b_ops30.push(ops30_ratio);
        }

        search_rows_json.push(format!(
            concat!(
                "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"targets\":{},",
                "\"mean_net_evals\":{},\"mean_net_ops30\":{},\"mean_net_us\":{},",
                "\"mean_rho_steps\":{},\"mean_rho_ops30\":{},\"mean_rho_us\":{},",
                "\"eval_over_rho_steps\":{},\"net_over_rho_ops30\":{}}}"
            ),
            ci,
            bits,
            p,
            curve.order,
            search_targets,
            fmt_f64(mean_net_evals),
            fmt_f64(mean_net_ops30),
            fmt_f64(c_net_us as f64 / tf),
            fmt_f64(mean_rho_steps),
            fmt_f64(mean_rho_ops30),
            fmt_f64(c_rho_us as f64 / tf),
            fmt_f64(eval_ratio),
            fmt_f64(ops30_ratio),
        ));
    }

    let ols_net_evals = ols_fit(&log_n_vec, &log_net_evals_vec);
    let ols_net_ops30 = ols_fit(&log_n_vec, &log_net_ops30_vec);
    let ols_rho_steps = ols_fit(&log_n_vec, &log_rho_steps_vec);
    let ols_rho_ops30 = ols_fit(&log_n_vec, &log_rho_ops30_vec);

    let mut near_json = Vec::new();
    let mut near_max_abs_z_mean = 0.0f64;
    let mut near_max_abs_z_low10 = 0.0f64;
    let mut near_total_samples = 0u64;
    for d in 1..=near_max_d {
        let nd = near_n[d] as f64;
        near_total_samples += near_n[d];
        let mu = near_u_sum[d] / nd;
        let z_mean = (mu - 0.5) / ((1.0 / 12.0) / nd).sqrt();
        let fl = near_low10_cnt[d] as f64 / nd;
        let z_low = (fl - 0.1) / (0.09 / nd).sqrt();
        near_max_abs_z_mean = near_max_abs_z_mean.max(z_mean.abs());
        near_max_abs_z_low10 = near_max_abs_z_low10.max(z_low.abs());
        near_json.push(format!(
            "{{\"dist\":{},\"n\":{},\"mean_u\":{},\"z_mean\":{},\"frac_low10\":{},\"z_low10\":{}}}",
            d,
            near_n[d],
            fmt_f64(mu),
            fmt_f64(z_mean),
            fmt_f64(fl),
            fmt_f64(z_low),
        ));
    }

    let mean_18b_eval_ratio =
        ratio_18b_evals.iter().sum::<f64>() / ratio_18b_evals.len() as f64;
    let mean_18b_ops30_ratio =
        ratio_18b_ops30.iter().sum::<f64>() / ratio_18b_ops30.len() as f64;

    let bm_mean_ratios: Vec<f64> = bm_ratios_by_m
        .iter()
        .map(|v| v.iter().sum::<f64>() / v.len() as f64)
        .collect();
    let bm_full_mean_ratio =
        bm_full_ratios.iter().sum::<f64>() / bm_full_ratios.len() as f64;

    let wall_s = t_total.elapsed().as_secs_f64();

    // Emit clean JSON
    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-ELLIPTIC-NET-EDS-SOMOS4-20261225\",\n",
            "  \"wall_s\": {},\n",
            "  \"panel1_summary\": {{\n",
            "    \"char0_curves\": 3,\n",
            "    \"div24_ok\": {},\n",
            "    \"div24_total\": {},\n",
            "    \"div48_ok\": {},\n",
            "    \"div48_total\": {},\n",
            "    \"min_r2_24\": {},\n",
            "    \"min_r2_48\": {},\n",
            "    \"k_recover_ok\": {},\n",
            "    \"k_recover_total\": {},\n",
            "    \"fib_bm_exact_2\": {},\n",
            "    \"lucas_bm_exact_2\": {},\n",
            "    \"bm_control_total\": {},\n",
            "    \"bm_control_max_l\": {},\n",
            "    \"linear_net_rank2_ok\": {},\n",
            "    \"linear_net_rank2_total\": {},\n",
            "    \"linear_net_max_rank\": {},\n",
            "    \"linear_net_k_rec_ok\": {},\n",
            "    \"linear_net_k_rec_total\": {}\n",
            "  }},\n",
            "  \"panel1_char0_rows\": [\n    {}\n  ],\n",
            "  \"panel2_summary\": {{\n",
            "    \"curves\": {},\n",
            "    \"ladder_ok\": {},\n",
            "    \"ladder_total\": {},\n",
            "    \"roa_ok\": {},\n",
            "    \"roa_total\": {},\n",
            "    \"x_ok\": {},\n",
            "    \"x_total\": {},\n",
            "    \"qp_ok\": {},\n",
            "    \"qp_total\": {},\n",
            "    \"strict_period_verified\": {},\n",
            "    \"bm_mean_ratio_m64\": {},\n",
            "    \"bm_mean_ratio_m128\": {},\n",
            "    \"bm_mean_ratio_m256\": {},\n",
            "    \"bm_mean_ratio_m512\": {},\n",
            "    \"bm_full_n_curves\": {},\n",
            "    \"bm_full_n_mean_ratio\": {},\n",
            "    \"div_pairs_total\": {},\n",
            "    \"eds_exact_div_rate\": {},\n",
            "    \"null_exact_div_rate\": {},\n",
            "    \"z_exact_div\": {},\n",
            "    \"eds_gcd_gt1_rate\": {},\n",
            "    \"null_gcd_gt1_rate\": {},\n",
            "    \"z_gcd_gt1\": {},\n",
            "    \"eds_mean_log_gcd\": {},\n",
            "    \"null_mean_log_gcd\": {},\n",
            "    \"z_log_gcd\": {}\n",
            "  }},\n",
            "  \"panel2_rows\": [\n    {}\n  ],\n",
            "  \"panel3_summary\": {{\n",
            "    \"curves\": {},\n",
            "    \"planted_zero_ok\": {},\n",
            "    \"planted_zero_total\": {},\n",
            "    \"planted_nontriv_zeros\": {},\n",
            "    \"planted_x_ok\": {},\n",
            "    \"planted_x_total\": {},\n",
            "    \"rand_grids_checked\": {},\n",
            "    \"rand_zero_ok\": {},\n",
            "    \"rand_zero_total\": {},\n",
            "    \"rand_x_ok\": {},\n",
            "    \"rand_x_total\": {},\n",
            "    \"raw_full_rank_ok\": {},\n",
            "    \"raw_0idx_full_rank_ok\": {},\n",
            "    \"norm_full_rank_ok\": {},\n",
            "    \"rank_total\": {},\n",
            "    \"rank_by_r\": [{}],\n",
            "    \"search_verified\": {},\n",
            "    \"rho_verified\": {},\n",
            "    \"rho_total_restarts\": {},\n",
            "    \"rho_peak_bytes\": {},\n",
            "    \"ols_net_evals\": {{\"slope\":{},\"ci95_lo\":{},\"ci95_hi\":{},\"r2\":{}}},\n",
            "    \"ols_net_ops30\": {{\"slope\":{},\"ci95_lo\":{},\"ci95_hi\":{},\"r2\":{}}},\n",
            "    \"ols_rho_steps\": {{\"slope\":{},\"ci95_lo\":{},\"ci95_hi\":{},\"r2\":{}}},\n",
            "    \"ols_rho_ops30\": {{\"slope\":{},\"ci95_lo\":{},\"ci95_hi\":{},\"r2\":{}}},\n",
            "    \"bits_18_mean_eval_ratio\": {},\n",
            "    \"bits_18_mean_ops30_ratio\": {},\n",
            "    \"near_zero_total_samples\": {},\n",
            "    \"near_zero_max_abs_z_mean\": {},\n",
            "    \"near_zero_max_abs_z_low10\": {}\n",
            "  }},\n",
            "  \"panel3_curve_rows\": [\n    {}\n  ],\n",
            "  \"panel3_search_rows\": [\n    {}\n  ],\n",
            "  \"panel3_near_zero\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        fmt_f64(wall_s),
        p1a_div24_ok,
        p1a_div24_tot,
        p1a_div48_ok,
        p1a_div48_tot,
        fmt_f64(p1a_min_r2_24),
        fmt_f64(p1a_min_r2_48),
        p1a_rec_ok,
        p1a_rec_tot,
        fib_exact_2,
        lucas_exact_2,
        p2_curves.len() * 2,
        max_bm_1b,
        p1c_rank2_ok,
        p1c_rank2_tot,
        p1c_max_rank,
        p1c_k_rec_ok,
        p3_curves.len(),
        p1a_rows_json.join(",\n    "),
        p2_curves.len(),
        p2_ladder_ok_tot,
        p2_ladder_tot,
        p2_roa_ok_tot,
        p2_roa_tot,
        p2_x_ok_tot,
        p2_x_tot,
        p2_qp_ok_tot,
        p2_qp_tot,
        p2_period_ok_tot,
        fmt_f64(bm_mean_ratios[0]),
        fmt_f64(bm_mean_ratios[1]),
        fmt_f64(bm_mean_ratios[2]),
        fmt_f64(bm_mean_ratios[3]),
        bm_full_ratios.len(),
        fmt_f64(bm_full_mean_ratio),
        div_pairs_tot,
        fmt_f64(p_eds_ex),
        fmt_f64(p_null_ex),
        fmt_f64(z_exact_div),
        fmt_f64(p_eds_gt1),
        fmt_f64(p_null_gt1),
        fmt_f64(z_gcd_gt1),
        fmt_f64(m_eds_lg),
        fmt_f64(m_null_lg),
        fmt_f64(z_log_gcd),
        p2_rows_json.join(",\n    "),
        p3_curves.len(),
        p3_plant_zero_ok,
        p3_plant_zero_tot,
        p3_plant_nontriv_zeros,
        p3_plant_x_ok,
        p3_plant_x_tot,
        p3_rand_grids_checked,
        p3_rand_zero_ok,
        p3_rand_zero_tot,
        p3_rand_x_ok,
        p3_rand_x_tot,
        p3_raw_full_rank,
        p3_raw_full_rank_0idx,
        p3_norm_full_rank,
        p3_rank_tot,
        p3_rank_by_r
            .iter()
            .map(|(r, ok, tot)| format!("{{\"r\":{r},\"full_rank_ok\":{ok},\"total\":{tot}}}"))
            .collect::<Vec<_>>()
            .join(", "),
        net_verified_cnt,
        rho_verified_cnt,
        rho_total_restarts,
        rho_peak_bytes_max,
        fmt_f64(ols_net_evals.slope),
        fmt_f64(ols_net_evals.ci95_lo),
        fmt_f64(ols_net_evals.ci95_hi),
        fmt_f64(ols_net_evals.r2),
        fmt_f64(ols_net_ops30.slope),
        fmt_f64(ols_net_ops30.ci95_lo),
        fmt_f64(ols_net_ops30.ci95_hi),
        fmt_f64(ols_net_ops30.r2),
        fmt_f64(ols_rho_steps.slope),
        fmt_f64(ols_rho_steps.ci95_lo),
        fmt_f64(ols_rho_steps.ci95_hi),
        fmt_f64(ols_rho_steps.r2),
        fmt_f64(ols_rho_ops30.slope),
        fmt_f64(ols_rho_ops30.ci95_lo),
        fmt_f64(ols_rho_ops30.ci95_hi),
        fmt_f64(ols_rho_ops30.r2),
        fmt_f64(mean_18b_eval_ratio),
        fmt_f64(mean_18b_ops30_ratio),
        near_total_samples,
        fmt_f64(near_max_abs_z_mean),
        fmt_f64(near_max_abs_z_low10),
        p3_curve_rows_json.join(",\n    "),
        search_rows_json.join(",\n    "),
        near_json.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");
    eprintln!(
        "Wave 61C completed in {wall_s:.3}s -> {out_path} | P1 div={p1a_div24_ok}/{p1a_div24_tot}, rec={p1a_rec_ok}/{p1a_rec_tot}, BM2={fib_exact_2}+{lucas_exact_2}, linR2={p1c_rank2_ok}/{p1c_rank2_tot} | P2 BM512={:.4}, Z_gcd={z_gcd_gt1:.3} | P3 rawRank={p3_raw_full_rank}/{p3_rank_tot}, search={net_verified_cnt}/64 (slope={:.3}) vs rho={rho_verified_cnt}/64 (slope={:.3}), max|Z|_near={:.3}",
        bm_mean_ratios[3],
        ols_net_evals.slope,
        ols_rho_steps.slope,
        near_max_abs_z_mean.max(near_max_abs_z_low10),
    );
}
