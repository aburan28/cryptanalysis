#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_ai_ggm_rainbow::{
    cold_neg_rho_w16, generate_prime_order_curves, kuhn_struik_neg_rho, ols_fit,
    BsgsPrecompTable, Curve, HellmanDpTable, OlsFit, Point, RainbowDpTable, SmallXIndexTable,
    SplitMix64,
};

struct SeedsConfig {
    curve_gen_seed: u64,
    panel1_targets: u64,
    panel1_tables: u64,
    panel1_rho: u64,
    panel2_targets: u64,
    panel2_tables: u64,
    panel3_keys: u64,
    panel3_ks: u64,
    panel3_rainbow: u64,
    curve_bits: Vec<u32>,
    p1_targets_per_curve: usize,
    p1_hellman_tables: usize,
    p1_dp_scale: f64,
    p1_rho_width: usize,
    p2_targets_per_cell: usize,
    p3_batch_sizes: Vec<usize>,
    p3_ks_width: usize,
}

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + pat.len()..];
    let colon = after.find(':').expect("colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("valid u64")
}

fn parse_f64_field(json: &str, key: &str) -> f64 {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + pat.len()..];
    let colon = after.find(':').expect("colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().expect("valid f64")
}

fn parse_usize_array(json: &str, key: &str) -> Vec<usize> {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + pat.len()..];
    let lb = after.find('[').expect("[");
    let rb = after[lb..].find(']').expect("]");
    after[lb + 1..lb + rb]
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<usize>().expect("valid usize"))
            }
        })
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let raw = fs::read_to_string(path).expect("read SEEDS.json");
    let curve_bits: Vec<u32> = parse_usize_array(&raw, "curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    SeedsConfig {
        curve_gen_seed: parse_u64_field(&raw, "curve_gen_prime_order"),
        panel1_targets: parse_u64_field(&raw, "panel1_targets"),
        panel1_tables: parse_u64_field(&raw, "panel1_tables"),
        panel1_rho: parse_u64_field(&raw, "panel1_rho_walks"),
        panel2_targets: parse_u64_field(&raw, "panel2_sweep_targets"),
        panel2_tables: parse_u64_field(&raw, "panel2_sweep_tables"),
        panel3_keys: parse_u64_field(&raw, "panel3_multitarget_keys"),
        panel3_ks: parse_u64_field(&raw, "panel3_kuhn_struik_walks"),
        panel3_rainbow: parse_u64_field(&raw, "panel3_rainbow_tables"),
        curve_bits,
        p1_targets_per_curve: parse_u64_field(&raw, "targets_per_curve") as usize,
        p1_hellman_tables: parse_u64_field(&raw, "hellman_tables") as usize,
        p1_dp_scale: parse_f64_field(&raw, "dp_scale_factor"),
        p1_rho_width: parse_u64_field(&raw, "rho_walk_width") as usize,
        p2_targets_per_cell: parse_u64_field(&raw, "targets_per_cell") as usize,
        p3_batch_sizes: parse_usize_array(&raw, "batch_sizes_L"),
        p3_ks_width: parse_u64_field(&raw, "ks_walk_width") as usize,
    }
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.ci95_low, o.ci95_high
    )
}

struct Panel1Row {
    curve_id: usize,
    bits: u32,
    p: u64,
    n: u64,
    s_rainbow: usize,
    s_hellman: usize,
    p_rainbow_ops: u64,
    p_hellman_ops: u64,
    rainbow_direct_hits: usize,
    hellman_direct_hits: usize,
    targets: usize,
    rainbow_online_ops: f64,
    hellman_online_ops: f64,
    rho_online_ops: f64,
    rainbow_total_ops: f64,
    hellman_total_ops: f64,
    rainbow_online_ops30: f64,
    hellman_online_ops30: f64,
    rho_online_ops30: f64,
    rainbow_st2_over_n: f64,
    hellman_st2_over_n: f64,
    rainbow_online_speedup_vs_rho: f64,
    hellman_online_speedup_vs_rho: f64,
    rainbow_total_over_rho: f64,
    hellman_total_over_rho: f64,
}

struct Panel2Cell {
    curve_id: usize,
    bits: u32,
    n: u64,
    s_label: &'static str,
    s_exp: f64,
    s_target: usize,
    // Strategy metrics: (storage, P_ops, T_online_ops, eps_1pass, S*T^2/N, S*T/N, (P+T)/(2*sqrt(N)))
    hellman: (usize, u64, f64, f64, f64, f64, f64),
    rainbow: (usize, u64, f64, f64, f64, f64, f64),
    bsgs: (usize, u64, f64, f64, f64, f64, f64),
    small_x: (usize, u64, f64, f64, f64, f64, f64),
}

struct Panel3Row {
    curve_id: usize,
    bits: u32,
    n: u64,
    l_targets: usize,
    l_star_n_third: f64,
    s_rainbow: usize,
    p_rainbow_ops: u64,
    rainbow_online_per_target: f64,
    rainbow_amortized_per_target: f64,
    ks_rho_per_target: f64,
    ks_rho_total_ops: u64,
    ks_peak_dp: usize,
    rainbow_amort_over_ks: f64,
    rainbow_online_over_ks: f64,
    verified_ks: usize,
    verified_rainbow: usize,
}

fn run_panel1(curves: &[Curve], cfg: &SeedsConfig) -> (Vec<Panel1Row>, usize) {
    let mut rng_tgt = SplitMix64::new(cfg.panel1_targets);
    let mut rng_tbl = SplitMix64::new(cfg.panel1_tables);
    let mut rng_rho = SplitMix64::new(cfg.panel1_rho);
    let mut rows = Vec::with_capacity(curves.len());
    let mut verified_total = 0usize;

    for c in curves {
        let s_target = ((c.n as f64).cbrt().ceil() as usize).max(4);
        let hellman = HellmanDpTable::build(
            c,
            s_target,
            cfg.p1_hellman_tables,
            cfg.p1_dp_scale,
            rng_tbl.next_u64(),
        );
        let rainbow = RainbowDpTable::build(c, s_target, cfg.p1_dp_scale, rng_tbl.next_u64());

        let t_cnt = cfg.p1_targets_per_curve;
        let mut r_ops = 0u64;
        let mut h_ops = 0u64;
        let mut rho_ops = 0u64;
        let mut r_ops30 = 0u64;
        let mut h_ops30 = 0u64;
        let mut rho_ops30 = 0u64;
        let mut r_hits = 0usize;
        let mut h_hits = 0usize;

        for _ in 0..t_cnt {
            let k = rng_tgt.range_u64(1, c.n);
            let q = c.scalar_mul_nocount(k, c.g);

            let sr = rainbow.solve(c, q, rng_tbl.next_u64());
            assert!(sr.verified && sr.k_rec == k);
            verified_total += 1;
            r_ops += sr.ops.group_ops;
            r_ops30 += sr.ops.ops30();
            if sr.direct_hit {
                r_hits += 1;
            }

            let sh = hellman.solve(c, q, rng_tbl.next_u64());
            assert!(sh.verified && sh.k_rec == k);
            verified_total += 1;
            h_ops += sh.ops.group_ops;
            h_ops30 += sh.ops.ops30();
            if sh.direct_hit {
                h_hits += 1;
            }

            let srho = cold_neg_rho_w16(c, q, cfg.p1_rho_width, rng_rho.next_u64());
            assert!(srho.verified && srho.k_rec == k);
            verified_total += 1;
            rho_ops += srho.ops.group_ops;
            rho_ops30 += srho.ops.ops30();
        }

        let tf = t_cnt as f64;
        let r_on = (r_ops as f64) / tf;
        let h_on = (h_ops as f64) / tf;
        let rho_on = (rho_ops as f64) / tf;
        let r_tot = (rainbow.offline_ops.group_ops as f64) + r_on;
        let h_tot = (hellman.offline_ops.group_ops as f64) + h_on;
        let nf = c.n as f64;

        rows.push(Panel1Row {
            curve_id: c.id,
            bits: c.bits,
            p: c.p,
            n: c.n,
            s_rainbow: rainbow.storage_s,
            s_hellman: hellman.storage_s,
            p_rainbow_ops: rainbow.offline_ops.group_ops,
            p_hellman_ops: hellman.offline_ops.group_ops,
            rainbow_direct_hits: r_hits,
            hellman_direct_hits: h_hits,
            targets: t_cnt,
            rainbow_online_ops: r_on,
            hellman_online_ops: h_on,
            rho_online_ops: rho_on,
            rainbow_total_ops: r_tot,
            hellman_total_ops: h_tot,
            rainbow_online_ops30: (r_ops30 as f64) / tf,
            hellman_online_ops30: (h_ops30 as f64) / tf,
            rho_online_ops30: (rho_ops30 as f64) / tf,
            rainbow_st2_over_n: (rainbow.storage_s as f64) * r_on * r_on / nf,
            hellman_st2_over_n: (hellman.storage_s as f64) * h_on * h_on / nf,
            rainbow_online_speedup_vs_rho: rho_on / r_on.max(1.0),
            hellman_online_speedup_vs_rho: rho_on / h_on.max(1.0),
            rainbow_total_over_rho: r_tot / rho_on.max(1.0),
            hellman_total_over_rho: h_tot / rho_on.max(1.0),
        });
    }
    (rows, verified_total)
}

fn run_panel2(curves: &[Curve], cfg: &SeedsConfig) -> (Vec<Panel2Cell>, usize) {
    let mut rng_tgt = SplitMix64::new(cfg.panel2_targets);
    let mut rng_tbl = SplitMix64::new(cfg.panel2_tables);
    let regimes: [(&'static str, f64); 4] = [
        ("N^(1/6)", 1.0 / 6.0),
        ("N^(1/4)", 0.25),
        ("N^(1/3)", 1.0 / 3.0),
        ("N^(1/2)", 0.5),
    ];
    let mut cells = Vec::with_capacity(curves.len() * 4);
    let mut verified_total = 0usize;

    for c in curves {
        let nf = c.n as f64;
        let two_sqrt_n = 2.0 * nf.sqrt();
        // Scan all N-1 points once per curve for the globally smallest-x index table across all 4 S values.
        let (scan_pts, scan_ops) = SmallXIndexTable::build_all_curves_points(c);

        for &(label, exp) in &regimes {
            let s_target = (nf.powf(exp).ceil() as usize).max(4);
            let hellman = HellmanDpTable::build(
                c,
                s_target,
                cfg.p1_hellman_tables,
                cfg.p1_dp_scale,
                rng_tbl.next_u64(),
            );
            let rainbow = RainbowDpTable::build(c, s_target, cfg.p1_dp_scale, rng_tbl.next_u64());
            let bsgs = BsgsPrecompTable::build(c, s_target);
            let small_x = SmallXIndexTable::from_precomputed_scan(&scan_pts, scan_ops, s_target);

            let t_cnt = cfg.p2_targets_per_cell;
            let mut h_ops = 0u64;
            let mut h_hits = 0usize;
            let mut r_ops = 0u64;
            let mut r_hits = 0usize;
            let mut b_ops = 0u64;
            let mut x_ops = 0u64;

            for _ in 0..t_cnt {
                let k = rng_tgt.range_u64(1, c.n);
                let q = c.scalar_mul_nocount(k, c.g);

                let sh = hellman.solve(c, q, rng_tbl.next_u64());
                assert!(sh.verified && sh.k_rec == k);
                verified_total += 1;
                h_ops += sh.ops.group_ops;
                if sh.direct_hit {
                    h_hits += 1;
                }

                let sr = rainbow.solve(c, q, rng_tbl.next_u64());
                assert!(sr.verified && sr.k_rec == k);
                verified_total += 1;
                r_ops += sr.ops.group_ops;
                if sr.direct_hit {
                    r_hits += 1;
                }

                let sb = bsgs.solve(c, q);
                assert!(sb.verified && sb.k_rec == k);
                verified_total += 1;
                b_ops += sb.ops.group_ops;

                let sx = small_x.solve(c, q, rng_tbl.next_u64());
                assert!(sx.verified && sx.k_rec == k);
                verified_total += 1;
                x_ops += sx.ops.group_ops;
            }

            let tf = t_cnt as f64;
            let pack = |s: usize, p_ops: u64, on_ops: u64, hits: usize| {
                let t_on = (on_ops as f64) / tf;
                let eps = (hits as f64) / tf;
                let st2_n = (s as f64) * t_on * t_on / nf;
                let st_n = (s as f64) * t_on / nf;
                let pt_ratio = ((p_ops as f64) + t_on) / two_sqrt_n;
                (s, p_ops, t_on, eps, st2_n, st_n, pt_ratio)
            };

            cells.push(Panel2Cell {
                curve_id: c.id,
                bits: c.bits,
                n: c.n,
                s_label: label,
                s_exp: exp,
                s_target,
                hellman: pack(hellman.storage_s, hellman.offline_ops.group_ops, h_ops, h_hits),
                rainbow: pack(rainbow.storage_s, rainbow.offline_ops.group_ops, r_ops, r_hits),
                bsgs: pack(bsgs.storage_s, bsgs.offline_ops.group_ops, b_ops, t_cnt),
                small_x: pack(small_x.storage_s, small_x.offline_ops.group_ops, x_ops, t_cnt),
            });
        }
    }
    (cells, verified_total)
}

fn run_panel3(curves: &[Curve], cfg: &SeedsConfig) -> (Vec<Panel3Row>, usize) {
    let mut rng_key = SplitMix64::new(cfg.panel3_keys);
    let mut rng_ks = SplitMix64::new(cfg.panel3_ks);
    let mut rng_rb = SplitMix64::new(cfg.panel3_rainbow);

    // Select 2 curves per bit-length in 14..=18 (10 curves total).
    let mut selected: Vec<&Curve> = Vec::new();
    for b in 14..=18u32 {
        let mut taken = 0usize;
        for c in curves {
            if c.bits == b && taken < 2 {
                selected.push(c);
                taken += 1;
            }
        }
    }
    assert_eq!(selected.len(), 10);

    let mut rows = Vec::with_capacity(selected.len() * cfg.p3_batch_sizes.len());
    let mut verified_total = 0usize;

    for c in selected {
        let s_target = ((c.n as f64).cbrt().ceil() as usize).max(4);
        let rainbow = RainbowDpTable::build(c, s_target, cfg.p1_dp_scale, rng_rb.next_u64());
        let l_star = (c.n as f64).cbrt();

        for &l in &cfg.p3_batch_sizes {
            let mut ks_targets: Vec<Point> = Vec::with_capacity(l);
            let mut keys: Vec<u64> = Vec::with_capacity(l);
            for _ in 0..l {
                let k = rng_key.range_u64(1, c.n);
                keys.push(k);
                ks_targets.push(c.scalar_mul_nocount(k, c.g));
            }

            let ks_st = kuhn_struik_neg_rho(c, &ks_targets, cfg.p3_ks_width, rng_ks.next_u64());
            assert_eq!(ks_st.verified_count, l);
            verified_total += ks_st.verified_count;

            let mut rb_on_ops = 0u64;
            let mut rb_ver = 0usize;
            for (&q, &k) in ks_targets.iter().zip(keys.iter()) {
                let sr = rainbow.solve(c, q, rng_rb.next_u64());
                assert!(sr.verified && sr.k_rec == k);
                rb_on_ops += sr.ops.group_ops;
                rb_ver += 1;
            }
            verified_total += rb_ver;

            let lf = l as f64;
            let rb_on_pt = (rb_on_ops as f64) / lf;
            let rb_amort_pt = ((rainbow.offline_ops.group_ops + rb_on_ops) as f64) / lf;
            let ks_pt = (ks_st.total_ops.group_ops as f64) / lf;

            rows.push(Panel3Row {
                curve_id: c.id,
                bits: c.bits,
                n: c.n,
                l_targets: l,
                l_star_n_third: l_star,
                s_rainbow: rainbow.storage_s,
                p_rainbow_ops: rainbow.offline_ops.group_ops,
                rainbow_online_per_target: rb_on_pt,
                rainbow_amortized_per_target: rb_amort_pt,
                ks_rho_per_target: ks_pt,
                ks_rho_total_ops: ks_st.total_ops.group_ops,
                ks_peak_dp: ks_st.peak_dp_entries,
                rainbow_amort_over_ks: rb_amort_pt / ks_pt.max(1.0),
                rainbow_online_over_ks: rb_on_pt / ks_pt.max(1.0),
                verified_ks: ks_st.verified_count,
                verified_rainbow: rb_ver,
            });
        }
    }
    (rows, verified_total)
}

fn main() {
    let t_start = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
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

    let cfg = load_seeds(Path::new(&seeds_path));
    let curves = generate_prime_order_curves(&cfg.curve_bits, cfg.curve_gen_seed);
    assert_eq!(curves.len(), 32);

    let (p1_rows, p1_verified) = run_panel1(&curves, &cfg);
    let (p2_cells, p2_verified) = run_panel2(&curves, &cfg);
    let (p3_rows, p3_verified) = run_panel3(&curves, &cfg);

    // Panel 1 summaries & OLS fits
    let xs_n: Vec<f64> = p1_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let ols_rb_on = ols_fit(
        &xs_n,
        &p1_rows.iter().map(|r| r.rainbow_online_ops.log2()).collect::<Vec<_>>(),
    );
    let ols_hl_on = ols_fit(
        &xs_n,
        &p1_rows.iter().map(|r| r.hellman_online_ops.log2()).collect::<Vec<_>>(),
    );
    let ols_rho = ols_fit(
        &xs_n,
        &p1_rows.iter().map(|r| r.rho_online_ops.log2()).collect::<Vec<_>>(),
    );
    let ols_rb_tot = ols_fit(
        &xs_n,
        &p1_rows.iter().map(|r| r.rainbow_total_ops.log2()).collect::<Vec<_>>(),
    );
    let ols_hl_tot = ols_fit(
        &xs_n,
        &p1_rows.iter().map(|r| r.hellman_total_ops.log2()).collect::<Vec<_>>(),
    );
    let ols_rb_st2 = ols_fit(
        &xs_n,
        &p1_rows
            .iter()
            .map(|r| ((r.s_rainbow as f64) * r.rainbow_online_ops * r.rainbow_online_ops).log2())
            .collect::<Vec<_>>(),
    );
    let ols_hl_st2 = ols_fit(
        &xs_n,
        &p1_rows
            .iter()
            .map(|r| ((r.s_hellman as f64) * r.hellman_online_ops * r.hellman_online_ops).log2())
            .collect::<Vec<_>>(),
    );

    let mean = |vals: &[f64]| vals.iter().sum::<f64>() / (vals.len() as f64);
    let b18_rows: Vec<&Panel1Row> = p1_rows.iter().filter(|r| r.bits == 18).collect();
    let b18_rb_speedup = mean(&b18_rows.iter().map(|r| r.rainbow_online_speedup_vs_rho).collect::<Vec<_>>());
    let b18_hl_speedup = mean(&b18_rows.iter().map(|r| r.hellman_online_speedup_vs_rho).collect::<Vec<_>>());
    let b18_rb_tot_over_rho = mean(&b18_rows.iter().map(|r| r.rainbow_total_over_rho).collect::<Vec<_>>());
    let b18_hl_tot_over_rho = mean(&b18_rows.iter().map(|r| r.hellman_total_over_rho).collect::<Vec<_>>());
    let rb_tot_loses_rho_curves = p1_rows.iter().filter(|r| r.rainbow_total_ops > r.rho_online_ops).count();
    let hl_tot_loses_rho_curves = p1_rows.iter().filter(|r| r.hellman_total_ops > r.rho_online_ops).count();
    let p1_rb_cov = (p1_rows.iter().map(|r| r.rainbow_direct_hits).sum::<usize>() as f64)
        / (p1_rows.iter().map(|r| r.targets).sum::<usize>() as f64);
    let p1_hl_cov = (p1_rows.iter().map(|r| r.hellman_direct_hits).sum::<usize>() as f64)
        / (p1_rows.iter().map(|r| r.targets).sum::<usize>() as f64);

    // Panel 2 summaries across 128 curve-storage cells
    let p2_xs_n: Vec<f64> = p2_cells.iter().map(|c| (c.n as f64).log2()).collect();
    let ols_p2_rb_st2 = ols_fit(
        &p2_xs_n,
        &p2_cells
            .iter()
            .map(|c| ((c.rainbow.0 as f64) * c.rainbow.2 * c.rainbow.2).log2())
            .collect::<Vec<_>>(),
    );
    let ols_p2_hl_st2 = ols_fit(
        &p2_xs_n,
        &p2_cells
            .iter()
            .map(|c| ((c.hellman.0 as f64) * c.hellman.2 * c.hellman.2).log2())
            .collect::<Vec<_>>(),
    );
    let ols_p2_bsgs_st = ols_fit(
        &p2_xs_n,
        &p2_cells
            .iter()
            .map(|c| ((c.bsgs.0 as f64) * c.bsgs.2).log2())
            .collect::<Vec<_>>(),
    );
    let ols_p2_smallx_st = ols_fit(
        &p2_xs_n,
        &p2_cells
            .iter()
            .map(|c| ((c.small_x.0 as f64) * c.small_x.2).log2())
            .collect::<Vec<_>>(),
    );
    let min_st2_all = p2_cells
        .iter()
        .flat_map(|c| [c.hellman.4, c.rainbow.4, c.bsgs.4, c.small_x.4])
        .fold(f64::INFINITY, f64::min);
    let st2_violations = p2_cells
        .iter()
        .flat_map(|c| [c.hellman.4, c.rainbow.4, c.bsgs.4, c.small_x.4])
        .filter(|&v| v < 0.25)
        .count();
    let min_pt_over_2sqrtn_rb_hl = p2_cells
        .iter()
        .flat_map(|c| [c.hellman.6, c.rainbow.6])
        .fold(f64::INFINITY, f64::min);
    let pt_violations_rb_hl = p2_cells
        .iter()
        .flat_map(|c| [c.hellman.6, c.rainbow.6])
        .filter(|&v| v < 1.0)
        .count();
    let mean_rb_st2_n = mean(&p2_cells.iter().map(|c| c.rainbow.4).collect::<Vec<_>>());
    let mean_hl_st2_n = mean(&p2_cells.iter().map(|c| c.hellman.4).collect::<Vec<_>>());
    let mean_bsgs_st_n = mean(&p2_cells.iter().map(|c| c.bsgs.5).collect::<Vec<_>>());
    let mean_smallx_st_n = mean(&p2_cells.iter().map(|c| c.small_x.5).collect::<Vec<_>>());

    // Panel 3 summaries (Kuhn-Struik scaling vs L and amortized Rainbow comparison)
    let ks_xs_l: Vec<f64> = p3_rows.iter().map(|r| (r.l_targets as f64).log2()).collect();
    let ks_ys_norm: Vec<f64> = p3_rows
        .iter()
        .map(|r| (r.ks_rho_per_target / (r.n as f64).sqrt()).log2())
        .collect();
    let ols_ks_vs_l = ols_fit(&ks_xs_l, &ks_ys_norm);
    let ks_beats_rb_amort_count = p3_rows
        .iter()
        .filter(|r| r.ks_rho_per_target < r.rainbow_amortized_per_target)
        .count();
    let ks_l1_mean_norm = mean(
        &p3_rows
            .iter()
            .filter(|r| r.l_targets == 1)
            .map(|r| r.ks_rho_per_target / (r.n as f64).sqrt())
            .collect::<Vec<_>>(),
    );
    let ks_l256_mean_norm = mean(
        &p3_rows
            .iter()
            .filter(|r| r.l_targets == 256)
            .map(|r| r.ks_rho_per_target / (r.n as f64).sqrt())
            .collect::<Vec<_>>(),
    );
    let ks_speedup_l1_to_l256 = ks_l1_mean_norm / ks_l256_mean_norm;

    // Build exact JSON output
    let mut out = String::with_capacity(128 * 1024);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-AI-GGM-PRECOMPUTATION-RAINBOW-ST2-20261225\",\n");
    out.push_str("  \"expspec_id\": \"EXP-AIGGM-001\",\n");
    out.push_str(&format!(
        "  \"wall_ms\": {},\n",
        t_start.elapsed().as_millis()
    ));

    // Panel 1 Summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"curves\": {},\n", p1_rows.len()));
    out.push_str(&format!("    \"verified_solves\": {},\n", p1_verified));
    out.push_str(&format!("    \"rainbow_1pass_coverage\": {:.6},\n", p1_rb_cov));
    out.push_str(&format!("    \"hellman_1pass_coverage\": {:.6},\n", p1_hl_cov));
    out.push_str(&format!("    \"ols_rainbow_online\": {},\n", fmt_ols(&ols_rb_on)));
    out.push_str(&format!("    \"ols_hellman_online\": {},\n", fmt_ols(&ols_hl_on)));
    out.push_str(&format!("    \"ols_cold_rho\": {},\n", fmt_ols(&ols_rho)));
    out.push_str(&format!("    \"ols_rainbow_total\": {},\n", fmt_ols(&ols_rb_tot)));
    out.push_str(&format!("    \"ols_hellman_total\": {},\n", fmt_ols(&ols_hl_tot)));
    out.push_str(&format!("    \"ols_rainbow_st2\": {},\n", fmt_ols(&ols_rb_st2)));
    out.push_str(&format!("    \"ols_hellman_st2\": {},\n", fmt_ols(&ols_hl_st2)));
    out.push_str(&format!("    \"b18_rainbow_online_speedup_vs_rho\": {:.4},\n", b18_rb_speedup));
    out.push_str(&format!("    \"b18_hellman_online_speedup_vs_rho\": {:.4},\n", b18_hl_speedup));
    out.push_str(&format!("    \"b18_rainbow_total_over_rho\": {:.4},\n", b18_rb_tot_over_rho));
    out.push_str(&format!("    \"b18_hellman_total_over_rho\": {:.4},\n", b18_hl_tot_over_rho));
    out.push_str(&format!("    \"rainbow_total_loses_to_rho_curves\": {},\n", rb_tot_loses_rho_curves));
    out.push_str(&format!("    \"hellman_total_loses_to_rho_curves\": {}\n", hl_tot_loses_rho_curves));
    out.push_str("  },\n");

    // Panel 1 Rows
    out.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_id\":{},\"bits\":{},\"p\":{},\"n\":{},\"s_rainbow\":{},\"s_hellman\":{},\"p_rainbow_ops\":{},\"p_hellman_ops\":{},\"rainbow_direct_hits\":{},\"hellman_direct_hits\":{},\"targets\":{},\"rainbow_online_ops\":{:.3},\"hellman_online_ops\":{:.3},\"rho_online_ops\":{:.3},\"rainbow_total_ops\":{:.3},\"hellman_total_ops\":{:.3},\"rainbow_online_ops30\":{:.2},\"hellman_online_ops30\":{:.2},\"rho_online_ops30\":{:.2},\"rainbow_st2_over_n\":{:.4},\"hellman_st2_over_n\":{:.4},\"rainbow_online_speedup_vs_rho\":{:.4},\"hellman_online_speedup_vs_rho\":{:.4},\"rainbow_total_over_rho\":{:.4},\"hellman_total_over_rho\":{:.4}}}{comma}\n",
            r.curve_id, r.bits, r.p, r.n, r.s_rainbow, r.s_hellman, r.p_rainbow_ops, r.p_hellman_ops,
            r.rainbow_direct_hits, r.hellman_direct_hits, r.targets, r.rainbow_online_ops, r.hellman_online_ops,
            r.rho_online_ops, r.rainbow_total_ops, r.hellman_total_ops, r.rainbow_online_ops30,
            r.hellman_online_ops30, r.rho_online_ops30, r.rainbow_st2_over_n, r.hellman_st2_over_n,
            r.rainbow_online_speedup_vs_rho, r.hellman_online_speedup_vs_rho, r.rainbow_total_over_rho,
            r.hellman_total_over_rho
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 Summary
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"cells\": {},\n", p2_cells.len()));
    out.push_str(&format!("    \"verified_solves\": {},\n", p2_verified));
    out.push_str(&format!("    \"st2_violations\": {},\n", st2_violations));
    out.push_str(&format!("    \"min_st2_over_n_all_strategies\": {:.4},\n", min_st2_all));
    out.push_str(&format!("    \"min_pt_over_2sqrtn_rb_hl\": {:.4},\n", min_pt_over_2sqrtn_rb_hl));
    out.push_str(&format!("    \"pt_violations_rb_hl\": {},\n", pt_violations_rb_hl));
    out.push_str(&format!("    \"mean_rainbow_st2_over_n\": {:.4},\n", mean_rb_st2_n));
    out.push_str(&format!("    \"mean_hellman_st2_over_n\": {:.4},\n", mean_hl_st2_n));
    out.push_str(&format!("    \"mean_bsgs_st_over_n\": {:.4},\n", mean_bsgs_st_n));
    out.push_str(&format!("    \"mean_small_x_st_over_n\": {:.4},\n", mean_smallx_st_n));
    out.push_str(&format!("    \"ols_rainbow_st2\": {},\n", fmt_ols(&ols_p2_rb_st2)));
    out.push_str(&format!("    \"ols_hellman_st2\": {},\n", fmt_ols(&ols_p2_hl_st2)));
    out.push_str(&format!("    \"ols_bsgs_st\": {},\n", fmt_ols(&ols_p2_bsgs_st)));
    out.push_str(&format!("    \"ols_small_x_st\": {},\n", fmt_ols(&ols_p2_smallx_st)));

    // Per-regime aggregates
    out.push_str("    \"by_regime\": [\n");
    let regime_labels = ["N^(1/6)", "N^(1/4)", "N^(1/3)", "N^(1/2)"];
    for (r_idx, &lbl) in regime_labels.iter().enumerate() {
        let sub: Vec<&Panel2Cell> = p2_cells.iter().filter(|c| c.s_label == lbl).collect();
        let sub_xs: Vec<f64> = sub.iter().map(|c| (c.n as f64).log2()).collect();
        let rb_on_ols = ols_fit(&sub_xs, &sub.iter().map(|c| c.rainbow.2.log2()).collect::<Vec<_>>());
        let rb_tot_ols = ols_fit(
            &sub_xs,
            &sub.iter().map(|c| ((c.rainbow.1 as f64) + c.rainbow.2).log2()).collect::<Vec<_>>(),
        );
        let comma = if r_idx + 1 < regime_labels.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"label\":\"{}\",\"n_curves\":{},\"mean_rainbow_st2_n\":{:.4},\"mean_hellman_st2_n\":{:.4},\"mean_bsgs_st2_n\":{:.4},\"mean_smallx_st2_n\":{:.4},\"mean_bsgs_st_n\":{:.4},\"mean_smallx_st_n\":{:.4},\"mean_rainbow_pt_over_2sqrtn\":{:.4},\"mean_hellman_pt_over_2sqrtn\":{:.4},\"rainbow_online_slope\":{:.4},\"rainbow_total_slope\":{:.4}}}{comma}\n",
            lbl,
            sub.len(),
            mean(&sub.iter().map(|c| c.rainbow.4).collect::<Vec<_>>()),
            mean(&sub.iter().map(|c| c.hellman.4).collect::<Vec<_>>()),
            mean(&sub.iter().map(|c| c.bsgs.4).collect::<Vec<_>>()),
            mean(&sub.iter().map(|c| c.small_x.4).collect::<Vec<_>>()),
            mean(&sub.iter().map(|c| c.bsgs.5).collect::<Vec<_>>()),
            mean(&sub.iter().map(|c| c.small_x.5).collect::<Vec<_>>()),
            mean(&sub.iter().map(|c| c.rainbow.6).collect::<Vec<_>>()),
            mean(&sub.iter().map(|c| c.hellman.6).collect::<Vec<_>>()),
            rb_on_ols.slope,
            rb_tot_ols.slope
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    // Panel 2 Cells
    out.push_str("  \"panel2_cells\": [\n");
    for (idx, c) in p2_cells.iter().enumerate() {
        let comma = if idx + 1 < p2_cells.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_id\":{},\"bits\":{},\"n\":{},\"s_label\":\"{}\",\"s_exp\":{:.4},\"s_target\":{},\"hellman_s\":{},\"hellman_p\":{},\"hellman_t\":{:.3},\"hellman_st2_n\":{:.4},\"hellman_pt_2sqrtn\":{:.4},\"rainbow_s\":{},\"rainbow_p\":{},\"rainbow_t\":{:.3},\"rainbow_st2_n\":{:.4},\"rainbow_pt_2sqrtn\":{:.4},\"bsgs_s\":{},\"bsgs_p\":{},\"bsgs_t\":{:.3},\"bsgs_st_n\":{:.4},\"bsgs_st2_n\":{:.4},\"smallx_s\":{},\"smallx_p\":{},\"smallx_t\":{:.3},\"smallx_st_n\":{:.4},\"smallx_st2_n\":{:.4}}}{comma}\n",
            c.curve_id, c.bits, c.n, c.s_label, c.s_exp, c.s_target,
            c.hellman.0, c.hellman.1, c.hellman.2, c.hellman.4, c.hellman.6,
            c.rainbow.0, c.rainbow.1, c.rainbow.2, c.rainbow.4, c.rainbow.6,
            c.bsgs.0, c.bsgs.1, c.bsgs.2, c.bsgs.5, c.bsgs.4,
            c.small_x.0, c.small_x.1, c.small_x.2, c.small_x.5, c.small_x.4
        ));
    }
    out.push_str("  ],\n");

    // Panel 3 Summary & Rows + 256-bit Wall
    out.push_str("  \"panel3_summary\": {\n");
    out.push_str(&format!("    \"batches\": {},\n", p3_rows.len()));
    out.push_str(&format!("    \"verified_solves\": {},\n", p3_verified));
    out.push_str(&format!("    \"ks_beats_rainbow_amortized_batches\": {},\n", ks_beats_rb_amort_count));
    out.push_str(&format!("    \"ols_ks_norm_vs_log2_l\": {},\n", fmt_ols(&ols_ks_vs_l)));
    out.push_str(&format!("    \"ks_speedup_l1_to_l256\": {:.4},\n", ks_speedup_l1_to_l256));
    out.push_str("    \"by_batch_L\": [\n");
    for (b_idx, &l) in cfg.p3_batch_sizes.iter().enumerate() {
        let sub: Vec<&Panel3Row> = p3_rows.iter().filter(|r| r.l_targets == l).collect();
        let comma = if b_idx + 1 < cfg.p3_batch_sizes.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"L\":{},\"curves\":{},\"mean_ks_per_target\":{:.2},\"mean_rainbow_amort_per_target\":{:.2},\"mean_rainbow_online_per_target\":{:.2},\"mean_rb_amort_over_ks\":{:.4},\"mean_rb_online_over_ks\":{:.4},\"mean_ks_norm_sqrtn\":{:.4}}}{comma}\n",
            l,
            sub.len(),
            mean(&sub.iter().map(|r| r.ks_rho_per_target).collect::<Vec<_>>()),
            mean(&sub.iter().map(|r| r.rainbow_amortized_per_target).collect::<Vec<_>>()),
            mean(&sub.iter().map(|r| r.rainbow_online_per_target).collect::<Vec<_>>()),
            mean(&sub.iter().map(|r| r.rainbow_amort_over_ks).collect::<Vec<_>>()),
            mean(&sub.iter().map(|r| r.rainbow_online_over_ks).collect::<Vec<_>>()),
            mean(&sub.iter().map(|r| r.ks_rho_per_target / (r.n as f64).sqrt()).collect::<Vec<_>>())
        ));
    }
    out.push_str("    ],\n");
    out.push_str("    \"secp256k1_p256_wall\": [\n");
    let wall_s_bits: [f64; 7] = [32.0, 48.0, 64.0, 80.0, 85.333_333, 96.0, 128.0];
    for (w_idx, &sb) in wall_s_bits.iter().enumerate() {
        let tb = (256.0 - sb) / 2.0;
        let pb = sb + tb;
        let bytes_log2 = sb + 4.0; // 16 bytes/entry conservative compressed endpoint
        let exabytes = 2.0f64.powf(bytes_log2) / 1e18;
        let comma = if w_idx + 1 < wall_s_bits.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"log2_S\":{:.3},\"log2_T_online_lb\":{:.3},\"log2_P_offline_lb\":{:.3},\"log2_L_full_amort\":{:.3},\"storage_16B_exabytes\":{:.4e}}}{comma}\n",
            sb, tb, pb, sb, exabytes
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  },\n");

    out.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_id\":{},\"bits\":{},\"n\":{},\"L\":{},\"l_star_n_third\":{:.2},\"s_rainbow\":{},\"p_rainbow_ops\":{},\"rainbow_online_per_target\":{:.2},\"rainbow_amortized_per_target\":{:.2},\"ks_rho_per_target\":{:.2},\"ks_rho_total_ops\":{},\"ks_peak_dp\":{},\"rainbow_amort_over_ks\":{:.4},\"rainbow_online_over_ks\":{:.4},\"verified_ks\":{},\"verified_rainbow\":{}}}{comma}\n",
            r.curve_id, r.bits, r.n, r.l_targets, r.l_star_n_third, r.s_rainbow, r.p_rainbow_ops,
            r.rainbow_online_per_target, r.rainbow_amortized_per_target, r.ks_rho_per_target,
            r.ks_rho_total_ops, r.ks_peak_dp, r.rainbow_amort_over_ks, r.rainbow_online_over_ks,
            r.verified_ks, r.verified_rainbow
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, out).expect("write results.json");
    eprintln!(
        "Done in {} ms: P1 {} verified (rb_on_slope={:.4}, hl_on_slope={:.4}, rho_slope={:.4}, 18b rb speedup={:.2}x), P2 {} verified (st2_viol={}, pt_viol={}), P3 {} verified (ks_vs_L_slope={:.4}, ks_beats_rb={}/{})",
        t_start.elapsed().as_millis(),
        p1_verified,
        ols_rb_on.slope,
        ols_hl_on.slope,
        ols_rho.slope,
        b18_rb_speedup,
        p2_verified,
        st2_violations,
        pt_violations_rb_hl,
        p3_verified,
        ols_ks_vs_l.slope,
        ks_beats_rb_amort_count,
        p3_rows.len()
    );
}
