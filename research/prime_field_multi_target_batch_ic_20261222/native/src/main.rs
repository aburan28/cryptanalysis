#![forbid(unsafe_code)]

mod ec;
mod ic;
mod rho;

use std::env;
use std::fs;
use std::time::Instant;

use ec::{frozen_curves, peak_rss_kb, Curve, OpCounters, Point, SplitMix64};
use ic::solve_m5_pure_batch_ic;
use rho::{solve_cyclefree_dp_rho, solve_multitarget_shared_rho};

const INV_W: u64 = 30;
const RHO_W: usize = 16;
const K_VALUES: [usize; 5] = [1, 4, 16, 64, 256];

const STREAM_A_TARGETS: u64 = 0x1111_2222_3333_4444;
const STREAM_AP_TARGETS: u64 = 0x5555_6666_7777_8888;
const IC_STREAM_A: u64 = 0x9999_AAAA_BBBB_CCCC;
const IC_STREAM_AP: u64 = 0xDDDD_EEEE_FFFF_0001;
const RHO_IND_STREAM_A: u64 = 0xABAB_CDCD_1234_5678;
const RHO_IND_STREAM_AP: u64 = 0xA1A1_B2B2_C3C3_D4D4;
const RHO_MT_STREAM_A: u64 = 0xC0FE_CAFE_BEEF_1234;
const RHO_MT_STREAM_AP: u64 = 0xDEAD_BEEF_8765_4321;

fn mix_seed(domain: u64, curve_idx: usize, k: usize, sub: usize) -> u64 {
    let mut s = SplitMix64::new(
        domain
            ^ ((curve_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
            ^ ((k as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9))
            ^ ((sub as u64).wrapping_mul(0x94D0_49BB_1331_11EB)),
    );
    s.next_u64()
}

fn gen_blind_targets(curve: &Curve, count: usize, seed: u64) -> Vec<(u64, Point)> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let x = rng.next_range(curve.r - 1) + 1;
        let q = curve.scalar_mul_raw(x, curve.g);
        out.push((x, q));
    }
    out
}

struct RowData<'a> {
    arm: &'a str,
    stream: &'a str,
    curve: &'a Curve,
    k: usize,
    setup_ns: u64,
    query_ns: u64,
    total_ns: u64,
    setup_ops30: u64,
    query_ops30: u64,
    total_ops30: u64,
    table_bytes_est: usize,
    verified: usize,
    extra: &'a str,
}

fn fmt_row(d: &RowData<'_>) -> String {
    format!(
        "    {{\"arm\":\"{}\",\"stream\":\"{}\",\"curve\":\"{}\",\"p\":{},\"bits\":{},\"k\":{},\"setup_ns\":{},\"query_ns\":{},\"total_ns\":{},\"setup_ops30\":{},\"query_ops30\":{},\"total_ops30\":{},\"table_bytes_est\":{},\"verified\":{},\"total_targets\":{}{}}}",
        d.arm,
        d.stream,
        d.curve.id,
        d.curve.p,
        d.curve.bits(),
        d.k,
        d.setup_ns,
        d.query_ns,
        d.total_ns,
        d.setup_ops30,
        d.query_ops30,
        d.total_ops30,
        d.table_bytes_est,
        d.verified,
        d.k,
        d.extra
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(args[i + 1].clone());
            i += 2;
        } else {
            eprintln!("Usage: {} [--out path/to/measurements.json]", args[0]);
            std::process::exit(2);
        }
    }

    let t_all = Instant::now();
    let curves = frozen_curves();
    for c in &curves {
        c.validate();
    }

    let mut rows: Vec<String> = Vec::new();
    let mut total_verified = 0usize;
    let mut total_targets = 0usize;

    let streams = [
        ("A", STREAM_A_TARGETS, IC_STREAM_A, RHO_IND_STREAM_A, RHO_MT_STREAM_A),
        ("Ap", STREAM_AP_TARGETS, IC_STREAM_AP, RHO_IND_STREAM_AP, RHO_MT_STREAM_AP),
    ];

    for (stream_name, tgt_dom, ic_dom, rho_ind_dom, rho_mt_dom) in streams {
        for (ci, curve) in curves.iter().enumerate() {
            let max_k = *K_VALUES.last().unwrap();
            let pairs = gen_blind_targets(curve, max_k, mix_seed(tgt_dom, ci, max_k, 0));
            let points: Vec<Point> = pairs.iter().map(|&(_, q)| q).collect();

            // Pre-run K = 256 independent rho solves once per (stream, curve) and take prefix K.
            let mut rho_ind_ns = Vec::with_capacity(max_k);
            let mut rho_ind_ops = Vec::with_capacity(max_k);
            let mut rho_ind_steps = Vec::with_capacity(max_k);
            let mut rho_ind_ok = Vec::with_capacity(max_k);
            for (tj, &(_secret_x, q)) in pairs.iter().enumerate() {
                let s = mix_seed(rho_ind_dom, ci, max_k, tj);
                let t0 = Instant::now();
                let res = solve_cyclefree_dp_rho(curve, q, RHO_W, s);
                let ns = t0.elapsed().as_nanos() as u64;
                let ok = res
                    .recovered_x
                    .map(|x| curve.scalar_mul_raw(x, curve.g) == q)
                    .unwrap_or(false);
                assert!(ok, "rho_ind failed on {} stream {} target {}", curve.id, stream_name, tj);
                rho_ind_ns.push(ns);
                rho_ind_ops.push(res.counters.total_ops(INV_W));
                rho_ind_steps.push(res.steps);
                rho_ind_ok.push(ok);
            }

            for &k in &K_VALUES {
                let slice_pts = &points[..k];

                // 1. m5_pure_batch_ic (fresh cold setup + K online queries, ZERO miss-collision cache).
                let ic_seed = mix_seed(ic_dom, ci, k, 0);
                let ic_res = solve_m5_pure_batch_ic(curve, slice_pts, ic_seed);
                assert!(
                    ic_res.fb_dlogs_verified,
                    "FB dlogs failed verification on {} stream {} k {}",
                    curve.id, stream_name, k
                );
                let mut ic_ok = 0usize;
                for (tj, &q) in slice_pts.iter().enumerate() {
                    if let Some(x) = ic_res.recovered[tj] {
                        if curve.scalar_mul_raw(x, curve.g) == q {
                            ic_ok += 1;
                        }
                    }
                }
                assert_eq!(
                    ic_ok, k,
                    "m5_pure_batch_ic failed on {} stream {} k {} ({}/{})",
                    curve.id, stream_name, k, ic_ok, k
                );
                total_verified += ic_ok;
                total_targets += k;

                let setup_ns = ic_res.tb_wall_ns + ic_res.fb_solve_wall_ns + ic_res.la_wall_ns;
                let query_ns = ic_res.query_wall_ns;
                let total_ns = setup_ns + query_ns;
                let mut setup_c = OpCounters::default();
                setup_c.add_assign(&ic_res.tb_counters);
                setup_c.add_assign(&ic_res.fb_solve_counters);
                setup_c.add_assign(&ic_res.la_counters);
                let setup_ops30 = setup_c.total_ops(INV_W);
                let query_ops30 = ic_res.query_counters.total_ops(INV_W);
                let total_ops30 = setup_ops30 + query_ops30;
                let ic_extra = format!(
                    ",\"fb_size\":{},\"tb_ns\":{},\"fb_solve_ns\":{},\"la_ns\":{},\"tb_ops30\":{},\"fb_solve_ops30\":{},\"la_ops30\":{},\"fb_trials\":{},\"fb_relations\":{},\"query_trials\":{},\"table_left\":{},\"table_right\":{}",
                    ic_res.fb_size,
                    ic_res.tb_wall_ns,
                    ic_res.fb_solve_wall_ns,
                    ic_res.la_wall_ns,
                    ic_res.tb_counters.total_ops(INV_W),
                    ic_res.fb_solve_counters.total_ops(INV_W),
                    ic_res.la_counters.total_ops(INV_W),
                    ic_res.fb_trials,
                    ic_res.fb_relations,
                    ic_res.query_trials,
                    ic_res.table_left_entries,
                    ic_res.table_right_entries,
                );
                rows.push(fmt_row(&RowData {
                    arm: "m5_pure_batch_ic",
                    stream: stream_name,
                    curve,
                    k,
                    setup_ns,
                    query_ns,
                    total_ns,
                    setup_ops30,
                    query_ops30,
                    total_ops30,
                    table_bytes_est: ic_res.table_bytes_est,
                    verified: ic_ok,
                    extra: &ic_extra,
                }));

                // 2. rho_independent_k (sum of first K independent cold solves).
                let ind_ns: u64 = rho_ind_ns[..k].iter().sum();
                let ind_ops: u64 = rho_ind_ops[..k].iter().sum();
                let ind_steps: u64 = rho_ind_steps[..k].iter().sum();
                let ind_ok = rho_ind_ok[..k].iter().filter(|&&b| b).count();
                total_verified += ind_ok;
                total_targets += k;
                let ind_extra = format!(",\"steps\":{}", ind_steps);
                rows.push(fmt_row(&RowData {
                    arm: "rho_independent_k",
                    stream: stream_name,
                    curve,
                    k,
                    setup_ns: 0,
                    query_ns: ind_ns,
                    total_ns: ind_ns,
                    setup_ops30: 0,
                    query_ops30: ind_ops,
                    total_ops30: ind_ops,
                    table_bytes_est: 0,
                    verified: ind_ok,
                    extra: &ind_extra,
                }));

                // 3. rho_multitarget_shared (fresh cold Kuhn-Struik shared-DP run for this K).
                let mt_seed = mix_seed(rho_mt_dom, ci, k, 0);
                let mt_res = solve_multitarget_shared_rho(curve, slice_pts, RHO_W, mt_seed);
                let mut mt_ok = 0usize;
                for (tj, &q) in slice_pts.iter().enumerate() {
                    if let Some(x) = mt_res.recovered[tj] {
                        if curve.scalar_mul_raw(x, curve.g) == q {
                            mt_ok += 1;
                        }
                    }
                }
                assert_eq!(
                    mt_ok, k,
                    "rho_multitarget_shared failed on {} stream {} k {} ({}/{})",
                    curve.id, stream_name, k, mt_ok, k
                );
                total_verified += mt_ok;
                total_targets += k;
                let mt_setup_ops30 = mt_res.setup_counters.total_ops(INV_W);
                let mt_query_ops30 = mt_res.query_counters.total_ops(INV_W);
                let mt_extra = format!(
                    ",\"setup_steps\":{},\"query_steps\":{},\"dp_entries\":{},\"dp_bits\":{}",
                    mt_res.setup_steps, mt_res.query_steps, mt_res.dp_entries, mt_res.dp_bits_used
                );
                rows.push(fmt_row(&RowData {
                    arm: "rho_multitarget_shared",
                    stream: stream_name,
                    curve,
                    k,
                    setup_ns: mt_res.setup_wall_ns,
                    query_ns: mt_res.query_wall_ns,
                    total_ns: mt_res.setup_wall_ns + mt_res.query_wall_ns,
                    setup_ops30: mt_setup_ops30,
                    query_ops30: mt_query_ops30,
                    total_ops30: mt_setup_ops30 + mt_query_ops30,
                    table_bytes_est: mt_res.table_bytes_est,
                    verified: mt_ok,
                    extra: &mt_extra,
                }));
            }
        }
    }

    let elapsed_ms = t_all.elapsed().as_millis();
    let rss_kb = peak_rss_kb();
    let json = format!(
        "{{\n  \"experiment_id\": \"MULTI-TARGET-BATCH-IC-20261222\",\n  \"inv_weight\": {},\n  \"elapsed_ms\": {},\n  \"peak_rss_kb\": {},\n  \"total_verified\": {},\n  \"total_targets\": {},\n  \"rows\": [\n{}\n  ]\n}}\n",
        INV_W,
        elapsed_ms,
        rss_kb,
        total_verified,
        total_targets,
        rows.join(",\n")
    );

    if let Some(p) = out_path {
        if let Some(parent) = std::path::Path::new(&p).parent() {
            fs::create_dir_all(parent).expect("create output dir");
        }
        fs::write(&p, &json).expect("write measurements.json");
        eprintln!(
            "Wrote {} ({} rows, {}/{} verified, {} ms, RSS {} KiB)",
            p,
            rows.len(),
            total_verified,
            total_targets,
            elapsed_ms,
            rss_kb
        );
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curves_are_valid_ordinary_prime_order() {
        for c in frozen_curves() {
            c.validate();
        }
    }

    #[test]
    fn pure_m5_batch_ic_solves_and_verifies_fb_dlogs() {
        let curve = frozen_curves()[0];
        let pairs = gen_blind_targets(&curve, 4, 0x1234_5678);
        let pts: Vec<Point> = pairs.iter().map(|&(_, q)| q).collect();
        let res = solve_m5_pure_batch_ic(&curve, &pts, 0xDEAD_BEEF);
        assert!(res.fb_dlogs_verified);
        for (i, &(_, q)) in pairs.iter().enumerate() {
            let x = res.recovered[i].expect("recovered scalar");
            assert_eq!(curve.scalar_mul_raw(x, curve.g), q);
        }
    }

    #[test]
    fn multitarget_shared_rho_solves_all_targets() {
        let curve = frozen_curves()[0];
        let pairs = gen_blind_targets(&curve, 8, 0xCAFE_BABE);
        let pts: Vec<Point> = pairs.iter().map(|&(_, q)| q).collect();
        let res = solve_multitarget_shared_rho(&curve, &pts, RHO_W, 0x0102_0304);
        for (i, &(_, q)) in pairs.iter().enumerate() {
            let x = res.recovered[i].expect("recovered scalar");
            assert_eq!(curve.scalar_mul_raw(x, curve.g), q);
        }
    }

    #[test]
    fn independent_rho_solves_target() {
        let curve = frozen_curves()[0];
        let pairs = gen_blind_targets(&curve, 1, 0xABCD_EF01);
        let q = pairs[0].1;
        let res = solve_cyclefree_dp_rho(&curve, q, RHO_W, 0x1122_3344);
        let x = res.recovered_x.expect("recovered scalar");
        assert_eq!(curve.scalar_mul_raw(x, curve.g), q);
    }
}
