#![forbid(unsafe_code)]
//! Zero-dependency measurement & verification binary for:
//! `INVERTIBLE-HINT-MAX-AGREEMENT-20261222` (`LEAD-EXO-invertible-hint-subset`).

mod census;
mod curve;
mod fp;
mod gs_list_decode;
mod window_planted;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use census::{
    exact_bivariate_a1_batch, exact_implicit_a_alg_11_batch, exact_univariate_ax1_hough,
    exact_univariate_ax2_batch, exact_univariate_ax3_batch, exact_univariate_ax4_small,
    projective_pencil_a_alg, sampled_newton_pencil_ax_d, ImplicitBidegree,
};
use curve::OrdinaryCurve;
use fp::{FpTables, SplitMix64};
use gs_list_decode::guruswami_sudan_list_decode;
use window_planted::{
    evaluate_small_x_window_batch, run_planted_alpha065_control, PlantedControlOutcome,
    PlantedDlpSolveStats,
};

const PRIMES: [u16; 5] = [101, 257, 509, 1009, 2053];
const NULL_PERMS: usize = 16;
const PLANTED_ALPHA: f64 = 0.65;
const PLANTED_DEGREES: [usize; 3] = [1, 2, 3];
const PLANTED_DLP_TRIALS: usize = 32;
const WINDOW_ALPHAS: [f64; 2] = [0.60, 0.75];
const TUPLE_SAMPLES_HIGH_DEG: usize = 16_384;
const IMPLICIT_PENCIL_SAMPLES: usize = 4_096;

struct StreamSeeds {
    name: &'static str,
    root: u64,
    curve_tag: u64,
    null_tag: u64,
    plant_tag: u64,
    pencil_tag: u64,
}

const STREAMS: [StreamSeeds; 2] = [
    StreamSeeds {
        name: "A",
        root: 0x2026_1222_494E_5641,
        curve_tag: 0x4355_5256_455F_5341,
        null_tag: 0x4E55_4C4C_5F50_524D,
        plant_tag: 0x504C_414E_545F_3635,
        pencil_tag: 0x5045_4E43_494C_5F41,
    },
    StreamSeeds {
        name: "A_prime",
        root: 0x2026_1222_494E_5642,
        curve_tag: 0x4355_5256_455F_4150,
        null_tag: 0x4E55_4C4C_5F41_5052,
        plant_tag: 0x504C_414E_545F_4150,
        pencil_tag: 0x5045_4E43_494C_5F42,
    },
];

#[derive(Clone, Copy, Debug)]
struct NullComparison {
    ec_val: f64,
    null_mean: f64,
    null_std: f64,
    null_max: f64,
    z_score: f64,
}

fn summarize_vs_null(ec_val: f64, null_vals: &[f64]) -> NullComparison {
    let k = null_vals.len() as f64;
    let mean = null_vals.iter().sum::<f64>() / k;
    let var = if null_vals.len() > 1 {
        null_vals
            .iter()
            .map(|&v| {
                let d = v - mean;
                d * d
            })
            .sum::<f64>()
            / (k - 1.0)
    } else {
        0.0
    };
    let std = var.sqrt();
    let null_max = null_vals
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let denom = std.max(0.25);
    let z_score = (ec_val - mean) / denom;
    NullComparison {
        ec_val,
        null_mean: mean,
        null_std: std,
        null_max,
        z_score,
    }
}

fn ols_log_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|&v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|&v| v.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for i in 0..xs.len() {
        let dx = lx[i] - mx;
        num += dx * (ly[i] - my);
        den += dx * dx;
    }
    if den == 0.0 { 0.0 } else { num / den }
}

#[derive(Clone, Debug)]
struct WindowCellRecord {
    alpha: f64,
    subset_size_full: usize,
    subset_size_half: usize,
    x_cutoff: u16,
    a_win_lin: NullComparison,
    a_win_quad_x: NullComparison,
    a_win_mod_n_lin: NullComparison,
    bit_walsh_max_z: NullComparison,
    fourier_weyl_max: NullComparison,
}

#[derive(Clone, Debug)]
struct PrimaryCellRecord {
    prime_p: u16,
    stream: &'static str,
    curve_a: u16,
    curve_b: u16,
    j_inv: u16,
    order_n: u32,
    trace_t: i32,
    gen_x: u16,
    gen_y: u16,
    a1_bivar: NullComparison,
    a1_witness: [u16; 3],
    ax1: NullComparison,
    ax2: NullComparison,
    ax3: NullComparison,
    ax3_exact: bool,
    ax4: NullComparison,
    ax4_exact: bool,
    gs_thresholds: [usize; 4],
    gs_ec_list_sizes: [usize; 4],
    gs_null_total_hits: [usize; 4],
    a_alg_11: NullComparison,
    a_alg_21: NullComparison,
    a_alg_12: NullComparison,
    a_alg_22: NullComparison,
    log_a1_over_log_n: f64,
    log_ax3_over_log_n: f64,
    log_aalg22_over_log_n: f64,
    windows: Vec<WindowCellRecord>,
    cell_wall_ms: f64,
}

fn format_comp_json(c: &NullComparison) -> String {
    format!(
        "{{\"ec\": {:.6}, \"null_mean\": {:.6}, \"null_std\": {:.6}, \"null_max\": {:.6}, \"z\": {:.6}}}",
        c.ec_val, c.null_mean, c.null_std, c.null_max, c.z_score
    )
}

fn main() {
    let mut out_path = PathBuf::from("results/measurements.json");
    let args: Vec<String> = env::args().collect();
    let mut idx = 1usize;
    while idx < args.len() {
        if args[idx] == "--out" && idx + 1 < args.len() {
            out_path = PathBuf::from(&args[idx + 1]);
            idx += 2;
        } else {
            idx += 1;
        }
    }

    let t0 = Instant::now();
    let mut primary_cells: Vec<PrimaryCellRecord> = Vec::with_capacity(PRIMES.len() * 2);
    let mut planted_outcomes: Vec<PlantedControlOutcome> = Vec::new();
    let mut planted_dlp_stats: Vec<PlantedDlpSolveStats> = Vec::new();

    for &p in &PRIMES {
        let fp = FpTables::new(p);
        let mut stream_a_j: Option<u16> = None;

        for st in &STREAMS {
            let cell_t0 = Instant::now();
            let curve_seed = st.root ^ st.curve_tag ^ ((p as u64).wrapping_mul(0x9E37_79B9));
            let curve = OrdinaryCurve::select_deterministic(&fp, curve_seed, stream_a_j);
            if st.name == "A" {
                stream_a_j = Some(curve.j_inv);
            } else {
                assert_ne!(
                    Some(curve.j_inv),
                    stream_a_j,
                    "Stream A' must select non-isomorphic curve j_A' != j_A"
                );
            }

            // Generate R = 16 matched pairing-preserving generic-group nulls
            let mut null_rng = SplitMix64::new(
                st.root ^ st.null_tag ^ ((p as u64).wrapping_mul(0xBF58_476D)),
            );
            let null_logs: Vec<Vec<u32>> = (0..NULL_PERMS)
                .map(|_| curve.generate_pairing_preserving_null(&mut null_rng))
                .collect();

            let pencil_seed = st.root ^ st.pencil_tag ^ ((p as u64).wrapping_mul(0x94D0_49BB));

            // 1. Exact A(1) on Gamma_E and all 16 Gamma_perm nulls via 64-worker batch
            let mut all_graphs: Vec<&[u32]> = Vec::with_capacity(1 + NULL_PERMS);
            all_graphs.push(&curve.logs_k);
            for nl in &null_logs {
                all_graphs.push(nl);
            }
            let (a1_batch, a1_witness) =
                exact_bivariate_a1_batch(&fp, &curve.pts_x, &curve.pts_y, &all_graphs);
            let ec_a1 = a1_batch[0];
            let null_a1: Vec<f64> = a1_batch[1..].iter().map(|&v| v as f64).collect();
            let a1_bivar = summarize_vs_null(ec_a1 as f64, &null_a1);

            // 2. Exact A_x(1) (O(n^2) collinear Hough) & Exact A_x(2) (O(C(n_x, 3)) fiber Hough)
            let ec_ax1 = exact_univariate_ax1_hough(&fp, &curve.pts_x, &curve.logs_k);
            let null_ax1: Vec<f64> = null_logs
                .iter()
                .map(|nl| exact_univariate_ax1_hough(&fp, &curve.pts_x, nl) as f64)
                .collect();
            let ax1 = summarize_vs_null(ec_ax1 as f64, &null_ax1);

            let ax2_batch = exact_univariate_ax2_batch(&fp, &curve.pts_x, &all_graphs);
            let ec_ax2 = ax2_batch[0];
            let null_ax2: Vec<f64> = ax2_batch[1..].iter().map(|&v| v as f64).collect();
            let ax2 = summarize_vs_null(ec_ax2 as f64, &null_ax2);

            // 3. A_x(3) (EXACT for p <= 1009 via 64-worker flattened batch; 16,384-triple Newton-pencil Hough + GS at p == 2053)
            let ax3_exact = p <= 1009;
            let (ec_ax3, null_ax3): (u16, Vec<f64>) = if ax3_exact {
                let mut all_bases: Vec<u16> = Vec::with_capacity(1 + NULL_PERMS);
                all_bases.push(ec_ax2);
                for &nv in &null_ax2 {
                    all_bases.push(nv as u16);
                }
                let batch_res =
                    exact_univariate_ax3_batch(&fp, &curve.pts_x, &all_graphs, &all_bases);
                let ec = batch_res[0];
                let nulls = batch_res[1..].iter().map(|&v| v as f64).collect();
                (ec, nulls)
            } else {
                let s3 = pencil_seed ^ 0x3333_3333;
                let ec = sampled_newton_pencil_ax_d(
                    &fp,
                    &curve.pts_x,
                    &curve.logs_k,
                    3,
                    TUPLE_SAMPLES_HIGH_DEG,
                    s3,
                    ec_ax2,
                );
                let nulls = std::thread::scope(|s| {
                    let handles: Vec<_> = null_logs
                        .iter()
                        .enumerate()
                        .map(|(i, nl)| {
                            let fp_ref = &fp;
                            let xs_ref = &curve.pts_x;
                            let lb = null_ax2[i] as u16;
                            s.spawn(move || {
                                sampled_newton_pencil_ax_d(
                                    fp_ref,
                                    xs_ref,
                                    nl,
                                    3,
                                    TUPLE_SAMPLES_HIGH_DEG,
                                    s3,
                                    lb,
                                ) as f64
                            })
                        })
                        .collect();
                    handles.into_iter().map(|h| h.join().expect("ax3 samp")).collect()
                });
                (ec, nulls)
            };
            let ax3 = summarize_vs_null(ec_ax3 as f64, &null_ax3);

            // 4. A_x(4) (EXACT at p == 101; 16,384-quadruple Newton-pencil Hough + GS at p >= 257)
            let ax4_exact = p == 101;
            let (ec_ax4, null_ax4): (u16, Vec<f64>) = if ax4_exact {
                let ec = exact_univariate_ax4_small(&fp, &curve.pts_x, &curve.logs_k);
                let nulls = std::thread::scope(|s| {
                    let handles: Vec<_> = null_logs
                        .iter()
                        .map(|nl| {
                            let fp_ref = &fp;
                            let xs_ref = &curve.pts_x;
                            s.spawn(move || exact_univariate_ax4_small(fp_ref, xs_ref, nl) as f64)
                        })
                        .collect();
                    handles.into_iter().map(|h| h.join().expect("ax4 null")).collect()
                });
                (ec, nulls)
            } else {
                let s4 = pencil_seed ^ 0x4444_4444;
                let ec = sampled_newton_pencil_ax_d(
                    &fp,
                    &curve.pts_x,
                    &curve.logs_k,
                    4,
                    TUPLE_SAMPLES_HIGH_DEG,
                    s4,
                    ec_ax3,
                );
                let nulls = std::thread::scope(|s| {
                    let handles: Vec<_> = null_logs
                        .iter()
                        .enumerate()
                        .map(|(i, nl)| {
                            let fp_ref = &fp;
                            let xs_ref = &curve.pts_x;
                            let lb = null_ax3[i] as u16;
                            s.spawn(move || {
                                sampled_newton_pencil_ax_d(
                                    fp_ref,
                                    xs_ref,
                                    nl,
                                    4,
                                    TUPLE_SAMPLES_HIGH_DEG,
                                    s4,
                                    lb,
                                ) as f64
                            })
                        })
                        .collect();
                    handles.into_iter().map(|h| h.join().expect("ax4 samp")).collect()
                });
                (ec, nulls)
            };
            let ax4 = summarize_vs_null(ec_ax4 as f64, &null_ax4);

            // 5. Sudan / Guruswami-Sudan List-Decoding across d in {1, 2, 3, 4} on Gamma_E + nulls
            let mut gs_thresholds = [0usize; 4];
            let mut gs_ec_list_sizes = [0usize; 4];
            let mut gs_null_total_hits = [0usize; 4];
            {
                let total_gs_tasks = 4 * (1 + NULL_PERMS);
                let gs_workers = 48usize.min(total_gs_tasks);
                let next_gs = AtomicUsize::new(0);
                let mut gs_results = vec![(0usize, 0usize); total_gs_tasks];
                let gs_out: Vec<(usize, usize)> = std::thread::scope(|s| {
                    let next_ref = &next_gs;
                    let fp_ref = &fp;
                    let xs_ref = &curve.pts_x;
                    let ec_logs_ref = &curve.logs_k;
                    let null_logs_ref = &null_logs;
                    let handles: Vec<_> = (0..gs_workers)
                        .map(|_| {
                            s.spawn(move || {
                                let mut local = Vec::new();
                                loop {
                                    let tid = next_ref.fetch_add(1, Ordering::Relaxed);
                                    if tid >= total_gs_tasks {
                                        break;
                                    }
                                    let d = (tid / (1 + NULL_PERMS)) + 1;
                                    let g_idx = tid % (1 + NULL_PERMS);
                                    let logs_slice: &[u32] = if g_idx == 0 {
                                        ec_logs_ref
                                    } else {
                                        &null_logs_ref[g_idx - 1]
                                    };
                                    let res =
                                        guruswami_sudan_list_decode(fp_ref, xs_ref, logs_slice, d);
                                    assert_eq!(res.degree_d, d);
                                    assert!(
                                        res.multiplicity_s >= 1
                                            && res.weighted_deg_cap >= d
                                            && res.y_deg_ell >= 1
                                    );
                                    local.push((
                                        tid,
                                        res.certified_threshold,
                                        res.decoded_polys.len(),
                                    ));
                                }
                                local
                            })
                        })
                        .collect();
                    for h in handles {
                        for (tid, thr, cnt) in h.join().expect("gs pool join") {
                            gs_results[tid] = (thr, cnt);
                        }
                    }
                    gs_results
                });

                for d in 1..=4 {
                    let base = (d - 1) * (1 + NULL_PERMS);
                    gs_thresholds[d - 1] = gs_out[base].0;
                    gs_ec_list_sizes[d - 1] = gs_out[base].1;
                    gs_null_total_hits[d - 1] =
                        gs_out[(base + 1)..(base + 1 + NULL_PERMS)]
                            .iter()
                            .map(|x| x.1)
                            .sum();
                }
            }

            // 6. Implicit bivariate algebraic curves A_alg(d_x, d_k) for deg_x <= 2, deg_k <= 2
            let mut ax1_bounds: Vec<u16> = Vec::with_capacity(1 + NULL_PERMS);
            ax1_bounds.push(ec_ax1);
            for &nv in &null_ax1 {
                ax1_bounds.push(nv as u16);
            }
            let alg11_batch =
                exact_implicit_a_alg_11_batch(&fp, &curve.pts_x, &all_graphs, &ax1_bounds);
            let ec_alg11 = alg11_batch[0];
            let null_alg11: Vec<f64> = alg11_batch[1..].iter().map(|&v| v as f64).collect();
            let a_alg_11 = summarize_vs_null(ec_alg11 as f64, &null_alg11);

            let eval_implicit_family =
                |bideg: ImplicitBidegree, tag: u64, ec_lb: u16, null_lbs: Vec<u16>| {
                    let fam_seed = pencil_seed ^ tag;
                    let mut all_lbs = Vec::with_capacity(1 + NULL_PERMS);
                    all_lbs.push(ec_lb);
                    all_lbs.extend(null_lbs);
                    let vals: Vec<u16> = std::thread::scope(|s| {
                        let handles: Vec<_> = all_graphs
                            .iter()
                            .zip(all_lbs)
                            .map(|(&gl, lb)| {
                                let fp_ref = &fp;
                                let xs_ref = &curve.pts_x;
                                s.spawn(move || {
                                    projective_pencil_a_alg(
                                        fp_ref,
                                        bideg,
                                        xs_ref,
                                        gl,
                                        IMPLICIT_PENCIL_SAMPLES,
                                        fam_seed,
                                        lb,
                                    )
                                })
                            })
                            .collect();
                        handles
                            .into_iter()
                            .map(|h| h.join().expect("implicit join"))
                            .collect()
                    });
                    let ec_v = vals[0];
                    let null_v: Vec<f64> = vals[1..].iter().map(|&v| v as f64).collect();
                    let summary = summarize_vs_null(ec_v as f64, &null_v);
                    (ec_v, null_v, summary)
                };

            let lb_21_null: Vec<u16> = (0..NULL_PERMS)
                .map(|i| (null_alg11[i] as u16).max(null_ax2[i] as u16))
                .collect();
            let (ec_alg21, null_alg21, a_alg_21) = eval_implicit_family(
                ImplicitBidegree::Bideg21,
                0x2121_2121,
                ec_alg11.max(ec_ax2),
                lb_21_null,
            );

            let lb_12_null: Vec<u16> = null_alg11.iter().map(|&v| v as u16).collect();
            let (ec_alg12, null_alg12, a_alg_12) = eval_implicit_family(
                ImplicitBidegree::Bideg12,
                0x1212_1212,
                ec_alg11,
                lb_12_null,
            );

            let lb_22_null: Vec<u16> = (0..NULL_PERMS)
                .map(|i| (null_alg21[i] as u16).max(null_alg12[i] as u16))
                .collect();
            let (ec_alg22, _null_alg22, a_alg_22) = eval_implicit_family(
                ImplicitBidegree::Bideg22,
                0x2222_2222,
                ec_alg21.max(ec_alg12),
                lb_22_null,
            );

            // 7. Planted alpha = 0.65 positive controls across d in {1, 2, 3} + synthetic DLP at d = 2
            let planted_batch: Vec<_> = std::thread::scope(|s| {
                let fp_ref = &fp;
                let curve_ref = &curve;
                let handles: Vec<_> = PLANTED_DEGREES
                    .iter()
                    .map(|&d_plant| {
                        let p_seed = st.root
                            ^ st.plant_tag
                            ^ ((p as u64).wrapping_mul(0x1000_0003))
                            ^ ((d_plant as u64).wrapping_mul(0x7F4A_7C15));
                        s.spawn(move || {
                            run_planted_alpha065_control(
                                fp_ref,
                                curve_ref,
                                st.name,
                                d_plant,
                                PLANTED_ALPHA,
                                PLANTED_DLP_TRIALS,
                                p_seed,
                            )
                        })
                    })
                    .collect();
                handles
                    .into_iter()
                    .map(|h| h.join().expect("planted join"))
                    .collect()
            });
            for (p_out, p_dlp) in planted_batch {
                assert!(
                    p_out.blind_recovered_exact_poly,
                    "Planted alpha=0.65 positive control MUST recover 100% blind (p={p}, stream={}, d={})",
                    st.name, p_out.degree_d
                );
                planted_outcomes.push(p_out);
                if let Some(dlp_st) = p_dlp {
                    assert_eq!(
                        dlp_st.verified_solves, dlp_st.n_trials,
                        "100% synthetic DLP verification required"
                    );
                    planted_dlp_stats.push(dlp_st);
                }
            }

            // 8. Panel 2 — Windowed small-x hint test (alpha in {0.60, 0.75})
            let mut windows = Vec::with_capacity(WINDOW_ALPHAS.len());
            for &w_alpha in &WINDOW_ALPHAS {
                let w_batch = evaluate_small_x_window_batch(
                    &fp,
                    curve.order_n,
                    &curve.pts_x,
                    &curve.pts_y,
                    &all_graphs,
                    w_alpha,
                );
                let ec_w = &w_batch[0];
                let null_ws = &w_batch[1..];

                let c_lin = summarize_vs_null(
                    ec_w.a_win_lin as f64,
                    &null_ws.iter().map(|w| w.a_win_lin as f64).collect::<Vec<_>>(),
                );
                let c_quad = summarize_vs_null(
                    ec_w.a_win_quad_x as f64,
                    &null_ws
                        .iter()
                        .map(|w| w.a_win_quad_x as f64)
                        .collect::<Vec<_>>(),
                );
                let c_modn = summarize_vs_null(
                    ec_w.a_win_mod_n_lin as f64,
                    &null_ws
                        .iter()
                        .map(|w| w.a_win_mod_n_lin as f64)
                        .collect::<Vec<_>>(),
                );
                let c_bit = summarize_vs_null(
                    ec_w.bit_walsh_max_z,
                    &null_ws.iter().map(|w| w.bit_walsh_max_z).collect::<Vec<_>>(),
                );
                let c_four = summarize_vs_null(
                    ec_w.fourier_weyl_max,
                    &null_ws.iter().map(|w| w.fourier_weyl_max).collect::<Vec<_>>(),
                );

                windows.push(WindowCellRecord {
                    alpha: w_alpha,
                    subset_size_full: ec_w.subset_size_full,
                    subset_size_half: ec_w.subset_size_half,
                    x_cutoff: ec_w.x_cutoff,
                    a_win_lin: c_lin,
                    a_win_quad_x: c_quad,
                    a_win_mod_n_lin: c_modn,
                    bit_walsh_max_z: c_bit,
                    fourier_weyl_max: c_four,
                });
            }

            let ln_n = (curve.order_n as f64).ln();
            let cell_wall_ms = cell_t0.elapsed().as_secs_f64() * 1000.0;

            primary_cells.push(PrimaryCellRecord {
                prime_p: p,
                stream: st.name,
                curve_a: curve.a,
                curve_b: curve.b,
                j_inv: curve.j_inv,
                order_n: curve.order_n,
                trace_t: curve.trace_t,
                gen_x: curve.gen_x,
                gen_y: curve.gen_y,
                a1_bivar,
                a1_witness,
                ax1,
                ax2,
                ax3,
                ax3_exact,
                ax4,
                ax4_exact,
                gs_thresholds,
                gs_ec_list_sizes,
                gs_null_total_hits,
                a_alg_11,
                a_alg_21,
                a_alg_12,
                a_alg_22,
                log_a1_over_log_n: (ec_a1 as f64).ln() / ln_n,
                log_ax3_over_log_n: (ec_ax3 as f64).ln() / ln_n,
                log_aalg22_over_log_n: (ec_alg22 as f64).ln() / ln_n,
                windows,
                cell_wall_ms,
            });
        }
    }

    let total_wall_s = t0.elapsed().as_secs_f64();

    // Evaluate scaling slopes across p in {257, 509, 1009, 2053} and frozen falsifiers
    let mut ols_a1_by_stream = [0.0f64; 2];
    let mut ols_ax3_by_stream = [0.0f64; 2];
    let mut ols_aalg22_by_stream = [0.0f64; 2];
    let mut ols_planted_dlp_by_stream = [0.0f64; 2];

    for (s_idx, st) in STREAMS.iter().enumerate() {
        let ladder_cells: Vec<&PrimaryCellRecord> = primary_cells
            .iter()
            .filter(|c| c.stream == st.name && c.prime_p >= 257)
            .collect();
        let ns: Vec<f64> = ladder_cells.iter().map(|c| c.order_n as f64).collect();
        let a1s: Vec<f64> = ladder_cells.iter().map(|c| c.a1_bivar.ec_val).collect();
        let ax3s: Vec<f64> = ladder_cells.iter().map(|c| c.ax3.ec_val).collect();
        let alg22s: Vec<f64> = ladder_cells.iter().map(|c| c.a_alg_22.ec_val).collect();
        ols_a1_by_stream[s_idx] = ols_log_log_slope(&ns, &a1s);
        ols_ax3_by_stream[s_idx] = ols_log_log_slope(&ns, &ax3s);
        ols_aalg22_by_stream[s_idx] = ols_log_log_slope(&ns, &alg22s);

        let dlp_st: Vec<&PlantedDlpSolveStats> = planted_dlp_stats
            .iter()
            .filter(|d| d.stream == st.name)
            .collect();
        let dns: Vec<f64> = dlp_st.iter().map(|d| d.order_n as f64).collect();
        let dops: Vec<f64> = dlp_st.iter().map(|d| d.mean_group_ops).collect();
        ols_planted_dlp_by_stream[s_idx] = ols_log_log_slope(&dns, &dops);
    }

    // Check Primary Falsifier (FALSIFIER-INVERTIBLE-HINT-EXCESS) across p = 257..2053
    // Replicated > 3.5 sigma on Stream A and Stream A' AND empirical exponent > 0.50
    let mut max_algebraic_z = f64::NEG_INFINITY;
    let mut max_window_nonpoly_z = f64::NEG_INFINITY;
    let mut primary_falsifier_triggered = false;

    for &p in &PRIMES {
        let ca = primary_cells
            .iter()
            .find(|c| c.prime_p == p && c.stream == "A")
            .unwrap();
        let cb = primary_cells
            .iter()
            .find(|c| c.prime_p == p && c.stream == "A_prime")
            .unwrap();

        let alg_pairs = [
            (&ca.a1_bivar, &cb.a1_bivar),
            (&ca.ax1, &cb.ax1),
            (&ca.ax2, &cb.ax2),
            (&ca.ax3, &cb.ax3),
            (&ca.ax4, &cb.ax4),
            (&ca.a_alg_11, &cb.a_alg_11),
            (&ca.a_alg_21, &cb.a_alg_21),
            (&ca.a_alg_12, &cb.a_alg_12),
            (&ca.a_alg_22, &cb.a_alg_22),
            (&ca.windows[0].a_win_lin, &cb.windows[0].a_win_lin),
            (&ca.windows[1].a_win_lin, &cb.windows[1].a_win_lin),
            (&ca.windows[0].a_win_quad_x, &cb.windows[0].a_win_quad_x),
            (&ca.windows[1].a_win_quad_x, &cb.windows[1].a_win_quad_x),
        ];

        for (ma, mb) in alg_pairs {
            max_algebraic_z = max_algebraic_z.max(ma.z_score).max(mb.z_score);
            if p >= 257 {
                let exp_a = ma.ec_val.ln() / (ca.order_n as f64).ln();
                let exp_b = mb.ec_val.ln() / (cb.order_n as f64).ln();
                if ma.z_score > 3.5 && mb.z_score > 3.5 && exp_a > 0.50 && exp_b > 0.50 {
                    primary_falsifier_triggered = true;
                }
            }
        }
    }

    // Check Secondary Windowed Bias Falsifier (FALSIFIER-SMALLX-WINDOW-BIAS):
    // replicated z > 3.5 at >= 2 primes in {257, 509, 1009, 2053}
    let mut secondary_window_falsifier_triggered = false;
    for w_idx in 0..WINDOW_ALPHAS.len() {
        let mut replicated_bit_exceed = 0usize;
        let mut replicated_four_exceed = 0usize;
        let mut replicated_modn_exceed = 0usize;
        for &p in &PRIMES {
            let wa = &primary_cells
                .iter()
                .find(|c| c.prime_p == p && c.stream == "A")
                .unwrap()
                .windows[w_idx];
            let wb = &primary_cells
                .iter()
                .find(|c| c.prime_p == p && c.stream == "A_prime")
                .unwrap()
                .windows[w_idx];

            max_window_nonpoly_z = max_window_nonpoly_z
                .max(wa.bit_walsh_max_z.z_score)
                .max(wb.bit_walsh_max_z.z_score)
                .max(wa.fourier_weyl_max.z_score)
                .max(wb.fourier_weyl_max.z_score)
                .max(wa.a_win_mod_n_lin.z_score)
                .max(wb.a_win_mod_n_lin.z_score);

            if p >= 257 {
                if wa.bit_walsh_max_z.z_score > 3.5 && wb.bit_walsh_max_z.z_score > 3.5 {
                    replicated_bit_exceed += 1;
                }
                if wa.fourier_weyl_max.z_score > 3.5 && wb.fourier_weyl_max.z_score > 3.5 {
                    replicated_four_exceed += 1;
                }
                if wa.a_win_mod_n_lin.z_score > 3.5 && wb.a_win_mod_n_lin.z_score > 3.5 {
                    replicated_modn_exceed += 1;
                }
            }
        }
        if replicated_bit_exceed >= 2 || replicated_four_exceed >= 2 || replicated_modn_exceed >= 2
        {
            secondary_window_falsifier_triggered = true;
        }
    }

    let falsifier_triggered = primary_falsifier_triggered || secondary_window_falsifier_triggered;
    let planted_recovered_count = planted_outcomes
        .iter()
        .filter(|o| o.blind_recovered_exact_poly)
        .count();
    let total_dlp_trials: usize = planted_dlp_stats.iter().map(|s| s.n_trials).sum();
    let total_dlp_verified: usize = planted_dlp_stats.iter().map(|s| s.verified_solves).sum();

    // Serialize deterministic JSON output
    let mut json = String::with_capacity(65_536);
    json.push_str("{\n");
    json.push_str("  \"experiment\": \"INVERTIBLE-HINT-MAX-AGREEMENT-20261222\",\n");
    json.push_str("  \"lead_id\": \"LEAD-EXO-invertible-hint-subset\",\n");
    json.push_str(&format!(
        "  \"falsifier_triggered\": {},\n",
        if falsifier_triggered { "true" } else { "false" }
    ));
    json.push_str(&format!(
        "  \"primary_falsifier_triggered\": {},\n",
        if primary_falsifier_triggered { "true" } else { "false" }
    ));
    json.push_str(&format!(
        "  \"secondary_window_falsifier_triggered\": {},\n",
        if secondary_window_falsifier_triggered { "true" } else { "false" }
    ));
    json.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));
    json.push_str(&format!("  \"null_permutations_per_cell\": {},\n", NULL_PERMS));
    json.push_str(&format!("  \"max_algebraic_z\": {:.6},\n", max_algebraic_z));
    json.push_str(&format!(
        "  \"max_window_nonpoly_z\": {:.6},\n",
        max_window_nonpoly_z
    ));
    json.push_str(&format!(
        "  \"planted_cells_total\": {},\n",
        planted_outcomes.len()
    ));
    json.push_str(&format!(
        "  \"planted_cells_recovered\": {},\n",
        planted_recovered_count
    ));
    json.push_str(&format!(
        "  \"planted_recovery_rate\": {:.6},\n",
        (planted_recovered_count as f64) / (planted_outcomes.len() as f64)
    ));
    json.push_str(&format!("  \"planted_dlp_solves_total\": {},\n", total_dlp_trials));
    json.push_str(&format!(
        "  \"planted_dlp_solves_verified\": {},\n",
        total_dlp_verified
    ));
    json.push_str(&format!(
        "  \"scaling_exponents_p257_2053\": {{\n    \"ols_a1_stream_A\": {:.6},\n    \"ols_a1_stream_A_prime\": {:.6},\n    \"ols_ax3_stream_A\": {:.6},\n    \"ols_ax3_stream_A_prime\": {:.6},\n    \"ols_aalg22_stream_A\": {:.6},\n    \"ols_aalg22_stream_A_prime\": {:.6},\n    \"ols_planted_dlp_ops_stream_A\": {:.6},\n    \"ols_planted_dlp_ops_stream_A_prime\": {:.6}\n  }},\n",
        ols_a1_by_stream[0],
        ols_a1_by_stream[1],
        ols_ax3_by_stream[0],
        ols_ax3_by_stream[1],
        ols_aalg22_by_stream[0],
        ols_aalg22_by_stream[1],
        ols_planted_dlp_by_stream[0],
        ols_planted_dlp_by_stream[1]
    ));

    // Primary cells array
    json.push_str("  \"primary_cells\": [\n");
    for (ci, c) in primary_cells.iter().enumerate() {
        json.push_str("    {\n");
        json.push_str(&format!(
            "      \"prime_p\": {}, \"stream\": \"{}\", \"curve_a\": {}, \"curve_b\": {}, \"j_inv\": {}, \"order_n\": {}, \"trace_t\": {}, \"gen\": [{}, {}],\n",
            c.prime_p, c.stream, c.curve_a, c.curve_b, c.j_inv, c.order_n, c.trace_t, c.gen_x, c.gen_y
        ));
        json.push_str(&format!(
            "      \"a1_bivar\": {}, \"a1_witness_c0_c1_c2\": [{}, {}, {}],\n",
            format_comp_json(&c.a1_bivar),
            c.a1_witness[0],
            c.a1_witness[1],
            c.a1_witness[2]
        ));
        json.push_str(&format!(
            "      \"ax1\": {},\n      \"ax2\": {},\n      \"ax3\": {}, \"ax3_exact\": {},\n      \"ax4\": {}, \"ax4_exact\": {},\n",
            format_comp_json(&c.ax1),
            format_comp_json(&c.ax2),
            format_comp_json(&c.ax3),
            c.ax3_exact,
            format_comp_json(&c.ax4),
            c.ax4_exact
        ));
        json.push_str(&format!(
            "      \"gs_certified_thresholds_d1_d4\": [{}, {}, {}, {}],\n      \"gs_ec_list_sizes_d1_d4\": [{}, {}, {}, {}],\n      \"gs_null_total_hits_d1_d4\": [{}, {}, {}, {}],\n",
            c.gs_thresholds[0], c.gs_thresholds[1], c.gs_thresholds[2], c.gs_thresholds[3],
            c.gs_ec_list_sizes[0], c.gs_ec_list_sizes[1], c.gs_ec_list_sizes[2], c.gs_ec_list_sizes[3],
            c.gs_null_total_hits[0], c.gs_null_total_hits[1], c.gs_null_total_hits[2], c.gs_null_total_hits[3]
        ));
        json.push_str(&format!(
            "      \"a_alg_11\": {},\n      \"a_alg_21\": {},\n      \"a_alg_12\": {},\n      \"a_alg_22\": {},\n",
            format_comp_json(&c.a_alg_11),
            format_comp_json(&c.a_alg_21),
            format_comp_json(&c.a_alg_12),
            format_comp_json(&c.a_alg_22)
        ));
        json.push_str(&format!(
            "      \"log_a1_over_log_n\": {:.6}, \"log_ax3_over_log_n\": {:.6}, \"log_aalg22_over_log_n\": {:.6},\n",
            c.log_a1_over_log_n, c.log_ax3_over_log_n, c.log_aalg22_over_log_n
        ));
        json.push_str("      \"windows\": [\n");
        for (wi, w) in c.windows.iter().enumerate() {
            json.push_str(&format!(
                "        {{\"alpha\": {:.2}, \"x_cutoff\": {}, \"subset_size_full\": {}, \"subset_size_half\": {}, \"a_win_lin\": {}, \"a_win_quad_x\": {}, \"a_win_mod_n_lin\": {}, \"bit_walsh_max_z\": {}, \"fourier_weyl_max\": {}}}",
                w.alpha,
                w.x_cutoff,
                w.subset_size_full,
                w.subset_size_half,
                format_comp_json(&w.a_win_lin),
                format_comp_json(&w.a_win_quad_x),
                format_comp_json(&w.a_win_mod_n_lin),
                format_comp_json(&w.bit_walsh_max_z),
                format_comp_json(&w.fourier_weyl_max)
            ));
            json.push_str(if wi + 1 < c.windows.len() { ",\n" } else { "\n" });
        }
        json.push_str("      ],\n");
        json.push_str(&format!("      \"cell_wall_ms\": {:.3}\n", c.cell_wall_ms));
        json.push_str(if ci + 1 < primary_cells.len() {
            "    },\n"
        } else {
            "    }\n"
        });
    }
    json.push_str("  ],\n");

    // Planted detector cells
    json.push_str("  \"planted_detector_cells\": [\n");
    for (pi, po) in planted_outcomes.iter().enumerate() {
        json.push_str(&format!(
            "    {{\"prime_p\": {}, \"order_n\": {}, \"stream\": \"{}\", \"degree_d\": {}, \"target_planted_size\": {}, \"actual_planted_size\": {}, \"window_x_max\": {}, \"gs_certified_threshold\": {}, \"blind_recovered_exact_poly\": {}, \"recovered_agreement\": {}}}",
            po.prime_p,
            po.order_n,
            po.stream,
            po.degree_d,
            po.target_planted_size,
            po.actual_planted_size,
            po.window_x_max,
            po.gs_certified_threshold,
            po.blind_recovered_exact_poly,
            po.recovered_agreement
        ));
        json.push_str(if pi + 1 < planted_outcomes.len() { ",\n" } else { "\n" });
    }
    json.push_str("  ],\n");

    // Planted DLP self-reduction cells
    json.push_str("  \"planted_dlp_self_reduction_cells\": [\n");
    for (di, ds) in planted_dlp_stats.iter().enumerate() {
        json.push_str(&format!(
            "    {{\"prime_p\": {}, \"order_n\": {}, \"stream\": \"{}\", \"planted_size\": {}, \"n_trials\": {}, \"verified_solves\": {}, \"mean_group_ops\": {:.6}, \"median_group_ops\": {:.6}, \"sqrt_n\": {:.6}, \"ratio_vs_sqrt_n\": {:.6}}}",
            ds.prime_p,
            ds.order_n,
            ds.stream,
            ds.planted_size,
            ds.n_trials,
            ds.verified_solves,
            ds.mean_group_ops,
            ds.median_group_ops,
            ds.sqrt_n,
            ds.ratio_vs_sqrt_n
        ));
        json.push_str(if di + 1 < planted_dlp_stats.len() { ",\n" } else { "\n" });
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    fs::write(&out_path, json).expect("write measurements.json");
    println!(
        "INVERTIBLE-HINT-MAX-AGREEMENT-20261222 complete in {:.3}s -> {} (falsifier_triggered={}, planted_recovery={}/{}, dlp_verified={}/{})",
        total_wall_s,
        out_path.display(),
        falsifier_triggered,
        planted_recovered_count,
        planted_outcomes.len(),
        total_dlp_verified,
        total_dlp_trials
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::census::{
        exact_bivariate_a1, exact_implicit_a_alg_11, exact_univariate_ax2,
        exact_univariate_ax2_tuple_voting, exact_univariate_ax3, ImplicitBidegree,
    };
    use crate::window_planted::evaluate_small_x_window;

    #[test]
    fn curve_selection_ordinary_prime_order_and_pairing_null() {
        for &p in &[101u16, 257, 509] {
            let fp = FpTables::new(p);
            let ca = OrdinaryCurve::select_deterministic(&fp, 0x1234_5678 ^ (p as u64), None);
            let cb = OrdinaryCurve::select_deterministic(
                &fp,
                0x8765_4321 ^ (p as u64),
                Some(ca.j_inv),
            );
            assert!(fp::is_prime_u32(ca.order_n));
            assert!(fp::is_prime_u32(cb.order_n));
            assert_ne!(ca.order_n, p as u32);
            assert_ne!(ca.trace_t.rem_euclid(p as i32), 0);
            assert_ne!(ca.j_inv, 0);
            assert_ne!(ca.j_inv, (1728u32 % (p as u32)) as u16);
            assert_ne!(ca.j_inv, cb.j_inv);

            let mut rng = SplitMix64::new(0xCAFE_BABE);
            let perm = ca.generate_pairing_preserving_null(&mut rng);
            let m = (ca.order_n - 1) as usize;
            assert_eq!(perm.len(), m);
            for i in 0..(m / 2) {
                assert_eq!(perm[i] + perm[m - 1 - i], ca.order_n);
            }
            let mut sorted = perm.clone();
            sorted.sort_unstable();
            assert_eq!(sorted, (1..ca.order_n).collect::<Vec<u32>>());
        }
    }

    #[test]
    fn exact_census_cross_checks_hough_and_tuple_voting() {
        let fp = FpTables::new(101);
        let curve = OrdinaryCurve::select_deterministic(&fp, 0x2026_1222_0101, None);
        let zeros = vec![0u16; curve.pts_x.len()];

        // Cross-check A(1) with y=0 against O(n^2) collinear Hough A_x(1)
        let (a1_y0, _) = exact_bivariate_a1(&fp, &curve.pts_x, &zeros, &curve.logs_k, false);
        let ax1_hough = exact_univariate_ax1_hough(&fp, &curve.pts_x, &curve.logs_k);
        assert_eq!(a1_y0, ax1_hough);

        // Cross-check exact sweep A_x(2) against exact 3-tuple Lagrange interpolation voting
        let ax2_sweep = exact_univariate_ax2(&fp, &curve.pts_x, &curve.logs_k, false);
        let ax2_tuples = exact_univariate_ax2_tuple_voting(&fp, &curve.pts_x, &curve.logs_k);
        assert_eq!(ax2_sweep, ax2_tuples);

        // Verify degree monotonicity: A_x(1) <= A_x(2) <= A_x(3) <= A_x(4) and A_x(1) <= A(1)
        let (a1_full, _) =
            exact_bivariate_a1(&fp, &curve.pts_x, &curve.pts_y, &curve.logs_k, false);
        let ax3 = exact_univariate_ax3(&fp, &curve.pts_x, &curve.logs_k, false);
        let ax4 = exact_univariate_ax4_small(&fp, &curve.pts_x, &curve.logs_k);
        assert!(ax1_hough <= a1_full);
        assert!(ax1_hough <= ax2_sweep);
        assert!(ax2_sweep <= ax3);
        assert!(ax3 <= ax4);

        // Implicit bilinear A_alg(1, 1) >= A_x(1)
        let alg11 = exact_implicit_a_alg_11(&fp, &curve.pts_x, &curve.logs_k);
        assert!(alg11 >= ax1_hough);
        let alg22 = projective_pencil_a_alg(
            &fp,
            ImplicitBidegree::Bideg22,
            &curve.pts_x,
            &curve.logs_k,
            512,
            0x9999,
            alg11.max(ax2_sweep),
        );
        assert!(alg22 >= alg11);
    }

    #[test]
    fn guruswami_sudan_recovers_planted_hint_and_sub_sqrt_dlp() {
        for &p in &[101u16, 257, 509] {
            let fp = FpTables::new(p);
            let curve = OrdinaryCurve::select_deterministic(&fp, 0x7777_0000 ^ (p as u64), None);
            for d in 1..=3 {
                let (out, dlp) = run_planted_alpha065_control(
                    &fp,
                    &curve,
                    "test",
                    d,
                    0.65,
                    32,
                    0xABCD_1234 ^ ((p as u64) << 8) ^ (d as u64),
                );
                assert!(
                    out.blind_recovered_exact_poly,
                    "failed blind GS recovery at p={p}, d={d}"
                );
                assert!(out.recovered_agreement >= out.target_planted_size);
                if let Some(st) = dlp {
                    assert_eq!(st.verified_solves, 32);
                    assert!(
                        st.mean_group_ops < st.sqrt_n,
                        "expected sub-sqrt(n) steps at p={p}: mean={} vs sqrt_n={}",
                        st.mean_group_ops,
                        st.sqrt_n
                    );
                }
            }
        }
    }

    #[test]
    fn barrett_40_exact_up_to_2p2() {
        for &p in &PRIMES {
            let fp = FpTables::new(p);
            let cap = 2 * (p as u32) * (p as u32);
            for x in 0..cap {
                assert_eq!(fp.reduce_prod(x), (x % fp.p_u32) as u16);
            }
        }
    }

    #[test]
    fn small_x_window_metrics_invariants() {
        let fp = FpTables::new(257);
        let curve = OrdinaryCurve::select_deterministic(&fp, 0x5555_AAAA, None);
        let w60 = evaluate_small_x_window(
            &fp,
            curve.order_n,
            &curve.pts_x,
            &curve.pts_y,
            &curve.logs_k,
            0.60,
        );
        let w75 = evaluate_small_x_window(
            &fp,
            curve.order_n,
            &curve.pts_x,
            &curve.pts_y,
            &curve.logs_k,
            0.75,
        );
        assert!(w60.subset_size_full > 0 && w60.subset_size_full < w75.subset_size_full);
        assert!(w60.bit_walsh_max_z > 0.0 && w75.fourier_weyl_max > 0.0);
    }
}
