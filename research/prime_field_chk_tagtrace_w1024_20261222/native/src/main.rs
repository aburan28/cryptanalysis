#![forbid(unsafe_code)]

//! Main deterministic measurement harness for `CHK-TAGTRACE-W1024-SWEEP-20261222`
//! (`EXP-CHK-TAGTRACE-W1024-001`, closing `LEAD-RHO-cheaper-step-primitives`).
//!
//! Executes all three frozen panels from `PROTOCOL.md` & `SEEDS.json`:
//! - Panel 1: 256-bit `secp256k1` `F_p` per-step timing sweep across `W in {8, 32, 128, 512, 1024}`
//!   and `Stream A` + `Stream A'` (`7` interleaved rounds x `65,536` steps/round).
//! - Panel 2: Planted `F_p^*` multiplicative CHK positive control (256-bit `b in {10,12,14,16}`
//!   + `192` blind `20..24`-bit safe-prime `F_p^*` DLP solves) paired against omniscient
//!     exact curve-point CHK skip-rate census on `20, 22, 24`-bit `E(F_p)`.
//! - Panel 3: `7,680` cold blind ECDLP solves with Distinguished-Point (DP) replay across
//!   `20, 22, 24`-bit ordinary prime-order curves, `Stream A` + `Stream A'`, `W in {8..1024}`,
//!   and all `4` EC arms (`plain_batched_affine`, `chk_msb_tag_trace`, `macro_r2_table_walk`,
//!   `macro_r3_table_walk`).

use chk_tagtrace_w1024::ec64::{
    generate_prime_order_curve, generate_safe_prime_group, run_ec_omniscient_oracle,
    run_safe_prime_fp_star_dlp_cell, solve_blind_ecdlp, Curve64, EcdlpArm, FpStarDlpSummary,
    OmniscientOracleRow,
};
use chk_tagtrace_w1024::{
    build_ec_tables_256, build_fp_star_chk_256, make_walkers_256, run_ec_batch_256,
    run_fp_star_chk_256, run_fp_star_plain_256, BatchScratch256, Counters256, EcArm256, Fe256,
    SplitMix64,
};
use std::env;
use std::fs;
use std::hint::black_box;
use std::path::PathBuf;
use std::time::Instant;

const BATCH_WIDTHS: [usize; 5] = [8, 32, 128, 512, 1024];
const PANEL1_ROUNDS: usize = 7;
const PANEL1_STEPS_PER_ROUND: usize = 65_536;

const FP_STAR_256_BITS: [usize; 4] = [10, 12, 14, 16];
const FP_STAR_256_STEPS: usize = 262_144;

const ECDLP_BITS: [usize; 3] = [20, 22, 24];
const ECDLP_DP_BITS: [usize; 3] = [5, 6, 7];
const ECDLP_TARGETS_PER_CELL: usize = 64;

const FP_STAR_DLP_TARGETS_PER_CELL: usize = 32;
const FP_STAR_DLP_SIEVE_BOUND: u64 = 128;
const FP_STAR_DLP_PREFIX_BITS: usize = 14;
const ORACLE_SWEEP_BITS: [usize; 4] = [8, 10, 12, 14];

struct StreamSeeds {
    name: &'static str,
    root: u64,
    p1_tag: u64,
    fp_tag: u64,
    ec_curve_tag: u64,
    ec_target_tag: u64,
    walker_tag: u64,
}

const STREAMS: [StreamSeeds; 2] = [
    StreamSeeds {
        name: "A",
        root: 0x2026_1222_4348_4B41,
        p1_tag: 0x5031_5F32_3536_5F41,
        fp_tag: 0x4650_5354_4152_5F41,
        ec_curve_tag: 0x4543_4352_565F_5341,
        ec_target_tag: 0x4543_5447_545F_5341,
        walker_tag: 0x5741_4C4B_525F_5341,
    },
    StreamSeeds {
        name: "A_prime",
        root: 0x2026_1222_4348_4B42,
        p1_tag: 0x5031_5F32_3536_5F42,
        fp_tag: 0x4650_5354_4152_5F42,
        ec_curve_tag: 0x4543_4352_565F_4150,
        ec_target_tag: 0x4543_5447_545F_4150,
        walker_tag: 0x5741_4C4B_525F_4150,
    },
];

fn mean(xs: &[f64]) -> f64 {
    xs.iter().sum::<f64>() / (xs.len() as f64)
}

fn median(xs: &[f64]) -> f64 {
    let mut v = xs.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mid = v.len() / 2;
    if v.len() % 2 == 1 {
        v[mid]
    } else {
        0.5 * (v[mid - 1] + v[mid])
    }
}

fn bench_fe256_primitives() -> (f64, f64, f64) {
    let mut rng = SplitMix64::new(0x2026_1222_F1E1_D256);
    let mut a = Fe256([
        rng.next_u64() | 1,
        rng.next_u64(),
        rng.next_u64(),
        rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF,
    ]);
    let b = Fe256([
        rng.next_u64() | 3,
        rng.next_u64(),
        rng.next_u64(),
        rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF,
    ]);

    let n_mul = 200_000usize;
    let t0 = Instant::now();
    for _ in 0..n_mul {
        a = a.mul(b);
    }
    let t_mul = t0.elapsed().as_nanos() as f64 / (n_mul as f64);
    black_box(a);

    let n_sqr = 200_000usize;
    let t1 = Instant::now();
    for _ in 0..n_sqr {
        a = a.sqr();
    }
    let t_sqr = t1.elapsed().as_nanos() as f64 / (n_sqr as f64);
    black_box(a);

    let n_inv = 2_500usize;
    let t2 = Instant::now();
    for _ in 0..n_inv {
        a = a.inv();
    }
    let t_inv = t2.elapsed().as_nanos() as f64 / (n_inv as f64);
    black_box(a);

    (t_mul, t_sqr, t_inv)
}

#[derive(Clone, Debug)]
struct Panel1Cell {
    stream: &'static str,
    w: usize,
    arm: EcArm256,
    mean_ns_per_visited: f64,
    median_ns_per_visited: f64,
    mean_ns_per_nominal: f64,
    ec_adds: u64,
    useful_steps: u64,
    nominal_steps: u64,
    tag_hits: u64,
    skip_rate: f64,
    muls_per_visited: f64,
    sqrs_per_visited: f64,
    invs_per_visited: f64,
}

#[derive(Clone, Debug)]
struct FpStar256Row {
    stream: &'static str,
    prefix_b: usize,
    buckets_total: usize,
    unambiguous_buckets: usize,
    table_skip_rate: f64,
    empirical_skip_rate: f64,
    steps_verified: usize,
    trajectory_exact: bool,
    dp_sequence_exact: bool,
    muls_plain: u64,
    muls_chk: u64,
    muls_per_useful_step: f64,
    plain_ns_per_step: f64,
    chk_ns_per_useful_step: f64,
    ns_ratio_chk_over_plain: f64,
}

#[derive(Clone, Debug)]
struct Panel3Cell {
    bits: usize,
    stream: &'static str,
    w: usize,
    arm: EcdlpArm,
    n_targets: usize,
    verified_solves: usize,
    dp_replay_verified_solves: usize,
    mean_walk_ec_adds: f64,
    mean_cold_total_ec_adds: f64,
    mean_nominal_steps: f64,
    collisions_per_nominal_step_ratio: f64,
    skip_rate: f64,
    mean_cold_wall_ns: f64,
    median_cold_wall_ns: f64,
    mean_warm_wall_ns: f64,
    mean_table_build_ns: f64,
}

fn main() {
    let t_total_start = Instant::now();

    let mut out_path = PathBuf::from("results/measurements.json");
    let args: Vec<String> = env::args().collect();
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            out_path = PathBuf::from(&args[i]);
            i += 1;
        }
    }
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output parent directory");
        }
    }

    // ------------------------------------------------------------------------
    // 0. 256-bit `F_p` primitive calibration
    // ------------------------------------------------------------------------
    let (t_mul_ns, t_sqr_ns, t_inv_ns) = bench_fe256_primitives();
    let sqr_mul_eq = t_sqr_ns / t_mul_ns;
    let inv_mul_eq = t_inv_ns / t_mul_ns;

    // ------------------------------------------------------------------------
    // 1. Panel 1: 256-Bit `secp256k1` `W in {8, 32, 128, 512, 1024}` Sweep
    // ------------------------------------------------------------------------
    let arms256 = EcArm256::all();
    let mut p1_cells: Vec<Panel1Cell> = Vec::new();
    let mut ec256_witness_ok = true;

    for s in &STREAMS {
        let tables = build_ec_tables_256(s.root ^ s.p1_tag);
        if tables.unambiguous_buckets_12bit_x != 0
            || tables.unambiguous_buckets_12bit_xy != 0
            || tables.witness_disagreements_12bit_xy != 4096
        {
            ec256_witness_ok = false;
        }

        for &w in &BATCH_WIDTHS {
            let init_walkers = make_walkers_256(s.root ^ s.walker_tag ^ ((w as u64) << 16), w);
            let batches_per_round = PANEL1_STEPS_PER_ROUND / w;
            let mut scratch = BatchScratch256::new(w);

            // Warmup all 5 arms
            for &arm in &arms256 {
                let mut warm = init_walkers.clone();
                let mut wc = Counters256::default();
                for _ in 0..4 {
                    run_ec_batch_256(arm, &mut warm, &tables, &mut scratch, &mut wc);
                }
            }

            let mut round_ns: Vec<Vec<f64>> = vec![Vec::with_capacity(PANEL1_ROUNDS); arms256.len()];
            let mut totals: Vec<Counters256> = vec![Counters256::default(); arms256.len()];

            // Interleaved round-robin A/B order across `PANEL1_ROUNDS`
            for r in 0..PANEL1_ROUNDS {
                for offset in 0..arms256.len() {
                    let ai = (r + offset) % arms256.len();
                    let arm = arms256[ai];
                    let mut walkers = init_walkers.clone();
                    walkers.rotate_left(r % w);
                    let mut c = Counters256::default();
                    let t0 = Instant::now();
                    for _ in 0..batches_per_round {
                        run_ec_batch_256(arm, &mut walkers, &tables, &mut scratch, &mut c);
                    }
                    let elapsed_ns = t0.elapsed().as_nanos() as f64;
                    round_ns[ai].push(elapsed_ns / (c.useful_steps as f64));
                    totals[ai].ec_adds += c.ec_adds;
                    totals[ai].useful_steps += c.useful_steps;
                    totals[ai].nominal_steps += c.nominal_steps;
                    totals[ai].tag_hits += c.tag_hits;
                    totals[ai].tag_misses += c.tag_misses;
                    totals[ai].dp_hits += c.dp_hits;
                    totals[ai].muls += c.muls;
                    totals[ai].sqrs += c.sqrs;
                    totals[ai].invs += c.invs;
                }
            }

            for (ai, &arm) in arms256.iter().enumerate() {
                let tc = totals[ai];
                let mean_vis = mean(&round_ns[ai]);
                let med_vis = median(&round_ns[ai]);
                let vis_f = tc.useful_steps as f64;
                let nom_ratio = (tc.nominal_steps as f64) / vis_f;
                let decisions = tc.tag_hits + tc.tag_misses;
                let skip = if decisions > 0 {
                    (tc.tag_hits as f64) / (decisions as f64)
                } else {
                    0.0
                };
                p1_cells.push(Panel1Cell {
                    stream: s.name,
                    w,
                    arm,
                    mean_ns_per_visited: mean_vis,
                    median_ns_per_visited: med_vis,
                    mean_ns_per_nominal: mean_vis / nom_ratio,
                    ec_adds: tc.ec_adds,
                    useful_steps: tc.useful_steps,
                    nominal_steps: tc.nominal_steps,
                    tag_hits: tc.tag_hits,
                    skip_rate: skip,
                    muls_per_visited: (tc.muls as f64) / vis_f,
                    sqrs_per_visited: (tc.sqrs as f64) / vis_f,
                    invs_per_visited: (tc.invs as f64) / vis_f,
                });
            }
        }
    }
    assert!(ec256_witness_ok, "256-bit secp256k1 12-bit witness check failed");

    // ------------------------------------------------------------------------
    // 2. Panel 2a & 2b: Planted `F_p^*` Multiplicative CHK Positive Controls
    // ------------------------------------------------------------------------
    let mut fp256_rows: Vec<FpStar256Row> = Vec::new();
    for s in &STREAMS {
        let mut rng = SplitMix64::new(s.root ^ s.fp_tag);
        let start_x = Fe256([
            rng.next_u64() | 7,
            rng.next_u64(),
            rng.next_u64(),
            rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF,
        ]);

        for &b in &FP_STAR_256_BITS {
            let tbl = build_fp_star_chk_256(b);
            // Warmup
            let _ = run_fp_star_plain_256(start_x, &tbl, 4096);
            let _ = run_fp_star_chk_256(start_x, &tbl, 4096);

            let mut plain_trials = Vec::with_capacity(5);
            let mut chk_trials = Vec::with_capacity(5);
            let mut last_plain = (Fe256::default(), 0u64, 0u64, 0u64);
            let mut last_chk = (Fe256::default(), 0u64, 0u64, 0u64, 0u64, 0u64);

            for r in 0..5 {
                if r % 2 == 0 {
                    let t0 = Instant::now();
                    last_plain = run_fp_star_plain_256(start_x, &tbl, FP_STAR_256_STEPS);
                    plain_trials.push(t0.elapsed().as_nanos() as f64 / (FP_STAR_256_STEPS as f64));
                    let t1 = Instant::now();
                    last_chk = run_fp_star_chk_256(start_x, &tbl, FP_STAR_256_STEPS);
                    chk_trials.push(t1.elapsed().as_nanos() as f64 / (FP_STAR_256_STEPS as f64));
                } else {
                    let t1 = Instant::now();
                    last_chk = run_fp_star_chk_256(start_x, &tbl, FP_STAR_256_STEPS);
                    chk_trials.push(t1.elapsed().as_nanos() as f64 / (FP_STAR_256_STEPS as f64));
                    let t0 = Instant::now();
                    last_plain = run_fp_star_plain_256(start_x, &tbl, FP_STAR_256_STEPS);
                    plain_trials.push(t0.elapsed().as_nanos() as f64 / (FP_STAR_256_STEPS as f64));
                }
            }

            let traj_ok = last_plain.0 == last_chk.0;
            let dp_ok = (last_plain.2 == last_chk.4) && (last_plain.3 == last_chk.5);
            assert!(traj_ok && dp_ok, "256-bit F_p^* CHK parity failure at b={}", b);
            let emp_skip = (last_chk.2 as f64) / ((last_chk.2 + last_chk.3) as f64);
            let p_ns = median(&plain_trials);
            let c_ns = median(&chk_trials);

            fp256_rows.push(FpStar256Row {
                stream: s.name,
                prefix_b: b,
                buckets_total: 1usize << b,
                unambiguous_buckets: tbl.hit_buckets,
                table_skip_rate: tbl.skip_rate_table,
                empirical_skip_rate: emp_skip,
                steps_verified: FP_STAR_256_STEPS,
                trajectory_exact: traj_ok,
                dp_sequence_exact: dp_ok,
                muls_plain: last_plain.1,
                muls_chk: last_chk.1,
                muls_per_useful_step: (last_chk.1 as f64) / (FP_STAR_256_STEPS as f64),
                plain_ns_per_step: p_ns,
                chk_ns_per_useful_step: c_ns,
                ns_ratio_chk_over_plain: c_ns / p_ns,
            });
        }
    }

    let mut fp_dlp_rows: Vec<FpStarDlpSummary> = Vec::new();
    for &bits in &ECDLP_BITS {
        for s in &STREAMS {
            let grp = generate_safe_prime_group(s.root ^ s.fp_tag, bits, s.name);
            let row = run_safe_prime_fp_star_dlp_cell(
                &grp,
                s.root ^ s.fp_tag ^ ((bits as u64) << 40),
                FP_STAR_DLP_TARGETS_PER_CELL,
                FP_STAR_DLP_SIEVE_BOUND,
                FP_STAR_DLP_PREFIX_BITS,
            );
            assert_eq!(row.verified_plain, FP_STAR_DLP_TARGETS_PER_CELL);
            assert_eq!(row.verified_chk, FP_STAR_DLP_TARGETS_PER_CELL);
            assert!(row.empirical_skip_rate > 0.70);
            fp_dlp_rows.push(row);
        }
    }

    // ------------------------------------------------------------------------
    // 3. Curve Ladder (`20, 22, 24`-Bit Ordinary Prime-Order) & Panel 2c Oracle
    // ------------------------------------------------------------------------
    let mut curves: Vec<Curve64> = Vec::with_capacity(6);
    for &bits in &ECDLP_BITS {
        let c_a = generate_prime_order_curve(
            STREAMS[0].root ^ STREAMS[0].ec_curve_tag,
            bits,
            STREAMS[0].name,
            None,
        );
        let c_ap = generate_prime_order_curve(
            STREAMS[1].root ^ STREAMS[1].ec_curve_tag,
            bits,
            STREAMS[1].name,
            Some(c_a.j_inv),
        );
        curves.push(c_a);
        curves.push(c_ap);
    }

    let mut oracle_rows: Vec<OmniscientOracleRow> = Vec::new();
    for c in &curves {
        let seed_stream = if c.stream == "A" {
            STREAMS[0].root ^ STREAMS[0].ec_curve_tag
        } else {
            STREAMS[1].root ^ STREAMS[1].ec_curve_tag
        };
        let mut r = run_ec_omniscient_oracle(c, seed_stream, &ORACLE_SWEEP_BITS);
        oracle_rows.append(&mut r);
    }

    // ------------------------------------------------------------------------
    // 4. Panel 3: `7,680` Cold Blind ECDLP Solves with DP Replay (`W=8..1024`)
    // ------------------------------------------------------------------------
    let ec_arms = EcdlpArm::all();
    let mut p3_cells: Vec<Panel3Cell> = Vec::new();
    let mut total_ecdlp_solves = 0usize;
    let mut total_ecdlp_verified = 0usize;
    let mut total_dp_replay_verified = 0usize;

    for (bi, &bits) in ECDLP_BITS.iter().enumerate() {
        let dp_bits = ECDLP_DP_BITS[bi];
        for s in &STREAMS {
            let curve = curves
                .iter()
                .find(|c| c.bits == bits && c.stream == s.name)
                .unwrap();

            // Pre-draw the `64` blind targets `Q_t = [x_t]G` for this `(bits, stream)` curve;
            // every `(W, arm)` cell faces the EXACT SAME 64 public challenge points `Q_t`!
            let mut tgt_rng = SplitMix64::new(s.root ^ s.ec_target_tag ^ ((bits as u64) << 24));
            let mut blind_targets = Vec::with_capacity(ECDLP_TARGETS_PER_CELL);
            for _ in 0..ECDLP_TARGETS_PER_CELL {
                let secret_x = 1 + tgt_rng.next_range(curve.order_n - 1);
                let q_pt = curve.scalar_mul(curve.g, secret_x);
                blind_targets.push((secret_x, q_pt));
            }

            for &w in &BATCH_WIDTHS {
                // Warmup 1 solve per arm so instruction caches are hot
                for &arm in &ec_arms {
                    let _ = solve_blind_ecdlp(
                        curve,
                        blind_targets[0].1,
                        arm,
                        w,
                        dp_bits,
                        s.root ^ 0xAAAA_BBBB,
                        s.root ^ 0xCCCC_DDDD,
                    );
                }

                let mut outs: Vec<Vec<_>> = (0..ec_arms.len())
                    .map(|_| Vec::with_capacity(ECDLP_TARGETS_PER_CELL))
                    .collect();

                // Interleave arms per target `t_idx` (`(t_idx + offset) % 4`)!
                for (t_idx, &(secret_x, q_pt)) in blind_targets.iter().enumerate() {
                    let tbl_seed = s.root
                        ^ s.ec_target_tag
                        ^ ((bits as u64) << 40)
                        ^ ((w as u64) << 20)
                        ^ (t_idx as u64);
                    let wlk_seed = s.root
                        ^ s.walker_tag
                        ^ ((bits as u64) << 40)
                        ^ ((w as u64) << 20)
                        ^ (t_idx as u64);

                    for offset in 0..ec_arms.len() {
                        let ai = (t_idx + offset) % ec_arms.len();
                        let arm = ec_arms[ai];
                        let res = solve_blind_ecdlp(
                            curve, q_pt, arm, w, dp_bits, tbl_seed, wlk_seed,
                        );
                        assert!(
                            res.verified && res.dp_replay_verified && res.recovered_x == secret_x,
                            "Blind ECDLP verification failed at bits={} stream={} W={} arm={:?}",
                            bits,
                            s.name,
                            w,
                            arm
                        );
                        outs[ai].push(res);
                    }
                }

                for (ai, &arm) in ec_arms.iter().enumerate() {
                    let v = &outs[ai];
                    let nf = v.len() as f64;
                    let ver = v.iter().filter(|o| o.verified).count();
                    let dpr = v.iter().filter(|o| o.dp_replay_verified).count();
                    total_ecdlp_solves += v.len();
                    total_ecdlp_verified += ver;
                    total_dp_replay_verified += dpr;

                    let sum_walk_adds: u64 = v.iter().map(|o| o.walk_ec_adds).sum();
                    let sum_cold_adds: u64 = v.iter().map(|o| o.cold_total_ec_adds).sum();
                    let sum_nom: u64 = v.iter().map(|o| o.nominal_steps).sum();
                    let sum_hits: u64 = v.iter().map(|o| o.tag_hits).sum();
                    let cold_ns_vec: Vec<f64> = v.iter().map(|o| o.cold_wall_ns as f64).collect();
                    let warm_ns_vec: Vec<f64> = v.iter().map(|o| o.warm_wall_ns as f64).collect();
                    let tbl_ns_vec: Vec<f64> = v.iter().map(|o| o.table_build_ns as f64).collect();

                    p3_cells.push(Panel3Cell {
                        bits,
                        stream: s.name,
                        w,
                        arm,
                        n_targets: v.len(),
                        verified_solves: ver,
                        dp_replay_verified_solves: dpr,
                        mean_walk_ec_adds: (sum_walk_adds as f64) / nf,
                        mean_cold_total_ec_adds: (sum_cold_adds as f64) / nf,
                        mean_nominal_steps: (sum_nom as f64) / nf,
                        collisions_per_nominal_step_ratio: (sum_walk_adds as f64) / (sum_nom as f64),
                        skip_rate: (sum_hits as f64) / (sum_walk_adds as f64),
                        mean_cold_wall_ns: mean(&cold_ns_vec),
                        median_cold_wall_ns: median(&cold_ns_vec),
                        mean_warm_wall_ns: mean(&warm_ns_vec),
                        mean_table_build_ns: mean(&tbl_ns_vec),
                    });
                }
            }
        }
    }

    // ------------------------------------------------------------------------
    // 5. Evaluate Pooled Comparisons, A/A Gate & Frozen Falsifier
    // ------------------------------------------------------------------------
    let candidate_arms = [
        (EcArm256::ChkMsbTagTrace, EcdlpArm::ChkMsbTagTrace),
        (EcArm256::MacroR2TableWalk, EcdlpArm::MacroR2TableWalk),
        (EcArm256::MacroR3TableWalk, EcdlpArm::MacroR3TableWalk),
    ];

    let mut max_aa_drift = 0.0f64;
    for &w in &BATCH_WIDTHS {
        let b_a = p1_cells
            .iter()
            .find(|c| c.stream == "A" && c.w == w && c.arm == EcArm256::PlainBatchedAffine)
            .unwrap();
        let b_p = p1_cells
            .iter()
            .find(|c| c.stream == "A_prime" && c.w == w && c.arm == EcArm256::PlainBatchedAffine)
            .unwrap();
        let aa_a = p1_cells
            .iter()
            .find(|c| c.stream == "A" && c.w == w && c.arm == EcArm256::PlainBatchedAffineAa)
            .unwrap();
        let aa_p = p1_cells
            .iter()
            .find(|c| c.stream == "A_prime" && c.w == w && c.arm == EcArm256::PlainBatchedAffineAa)
            .unwrap();
        let ratio = (aa_a.mean_ns_per_visited + aa_p.mean_ns_per_visited)
            / (b_a.mean_ns_per_visited + b_p.mean_ns_per_visited);
        let drift = (ratio - 1.0).abs();
        if drift > max_aa_drift {
            max_aa_drift = drift;
        }
    }

    let mut pooled_summary_json = Vec::new();
    let mut falsifier_triggered = false;
    let mut min_raw_256_ratio = f64::INFINITY;
    let mut min_net_256_ratio = f64::INFINITY;
    let mut min_cold_22_24_wall_ratio = f64::INFINITY;

    for &w in &BATCH_WIDTHS {
        let base256_a = p1_cells
            .iter()
            .find(|c| c.stream == "A" && c.w == w && c.arm == EcArm256::PlainBatchedAffine)
            .unwrap();
        let base256_ap = p1_cells
            .iter()
            .find(|c| c.stream == "A_prime" && c.w == w && c.arm == EcArm256::PlainBatchedAffine)
            .unwrap();
        let base256_pooled = 0.5 * (base256_a.mean_ns_per_visited + base256_ap.mean_ns_per_visited);

        let aa256_a = p1_cells
            .iter()
            .find(|c| c.stream == "A" && c.w == w && c.arm == EcArm256::PlainBatchedAffineAa)
            .unwrap();
        let aa256_ap = p1_cells
            .iter()
            .find(|c| c.stream == "A_prime" && c.w == w && c.arm == EcArm256::PlainBatchedAffineAa)
            .unwrap();
        let aa_ratio =
            0.5 * (aa256_a.mean_ns_per_visited + aa256_ap.mean_ns_per_visited) / base256_pooled;

        let base_ecdlp_22_24: Vec<&Panel3Cell> = p3_cells
            .iter()
            .filter(|c| (c.bits == 22 || c.bits == 24) && c.w == w && c.arm == EcdlpArm::PlainBatchedAffine)
            .collect();
        let base_walk_adds_a: f64 = base_ecdlp_22_24
            .iter()
            .filter(|c| c.stream == "A")
            .map(|c| c.mean_walk_ec_adds)
            .sum::<f64>()
            / 2.0;
        let base_walk_adds_ap: f64 = base_ecdlp_22_24
            .iter()
            .filter(|c| c.stream == "A_prime")
            .map(|c| c.mean_walk_ec_adds)
            .sum::<f64>()
            / 2.0;
        let base_walk_adds_pooled = 0.5 * (base_walk_adds_a + base_walk_adds_ap);
        let base_cold_wall_22_24 = base_ecdlp_22_24
            .iter()
            .map(|c| c.mean_cold_wall_ns)
            .sum::<f64>()
            / (base_ecdlp_22_24.len() as f64);

        pooled_summary_json.push(format!(
            "    {{\"w\": {}, \"arm\": \"plain_batched_affine\", \"aa_ratio\": {:.6}, \"ns_256_per_visited\": {:.4}, \"raw_256_ns_ratio\": 1.000000, \"walk_ec_adds_ratio_22_24b\": 1.000000, \"nominal_steps_ratio_22_24b\": 1.000000, \"net_256_ns_per_useful_ratio\": 1.000000, \"net_256_ratio_stream_a\": 1.000000, \"net_256_ratio_stream_ap\": 1.000000, \"cold_wall_ns_ratio_22_24b\": 1.000000}}",
            w, aa_ratio, base256_pooled
        ));

        for &(arm256, arm64) in &candidate_arms {
            let c256_a = p1_cells
                .iter()
                .find(|c| c.stream == "A" && c.w == w && c.arm == arm256)
                .unwrap();
            let c256_ap = p1_cells
                .iter()
                .find(|c| c.stream == "A_prime" && c.w == w && c.arm == arm256)
                .unwrap();
            let c256_pooled = 0.5 * (c256_a.mean_ns_per_visited + c256_ap.mean_ns_per_visited);
            let raw_256_ratio = c256_pooled / base256_pooled;

            let arm_ecdlp_22_24: Vec<&Panel3Cell> = p3_cells
                .iter()
                .filter(|c| (c.bits == 22 || c.bits == 24) && c.w == w && c.arm == arm64)
                .collect();
            let arm_walk_adds_a: f64 = arm_ecdlp_22_24
                .iter()
                .filter(|c| c.stream == "A")
                .map(|c| c.mean_walk_ec_adds)
                .sum::<f64>()
                / 2.0;
            let arm_walk_adds_ap: f64 = arm_ecdlp_22_24
                .iter()
                .filter(|c| c.stream == "A_prime")
                .map(|c| c.mean_walk_ec_adds)
                .sum::<f64>()
                / 2.0;
            let arm_walk_adds_pooled = 0.5 * (arm_walk_adds_a + arm_walk_adds_ap);
            let walk_adds_ratio = arm_walk_adds_pooled / base_walk_adds_pooled;

            let arm_nom_pooled = arm_ecdlp_22_24
                .iter()
                .map(|c| c.mean_nominal_steps)
                .sum::<f64>()
                / (arm_ecdlp_22_24.len() as f64);
            let base_nom_pooled = base_ecdlp_22_24
                .iter()
                .map(|c| c.mean_nominal_steps)
                .sum::<f64>()
                / (base_ecdlp_22_24.len() as f64);
            let nominal_ratio = arm_nom_pooled / base_nom_pooled;

            let net_ratio_a = (c256_a.mean_ns_per_visited / base256_a.mean_ns_per_visited)
                * (arm_walk_adds_a / base_walk_adds_a);
            let net_ratio_ap = (c256_ap.mean_ns_per_visited / base256_ap.mean_ns_per_visited)
                * (arm_walk_adds_ap / base_walk_adds_ap);
            let net_ratio_pooled = raw_256_ratio * walk_adds_ratio;

            let arm_cold_wall_22_24 = arm_ecdlp_22_24
                .iter()
                .map(|c| c.mean_cold_wall_ns)
                .sum::<f64>()
                / (arm_ecdlp_22_24.len() as f64);
            let cold_wall_ratio = arm_cold_wall_22_24 / base_cold_wall_22_24;

            if raw_256_ratio < min_raw_256_ratio {
                min_raw_256_ratio = raw_256_ratio;
            }
            if net_ratio_pooled < min_net_256_ratio {
                min_net_256_ratio = net_ratio_pooled;
            }
            if cold_wall_ratio < min_cold_22_24_wall_ratio {
                min_cold_22_24_wall_ratio = cold_wall_ratio;
            }

            if net_ratio_pooled < 0.95
                && net_ratio_a < 0.95
                && net_ratio_ap < 0.95
                && cold_wall_ratio < 0.95
            {
                falsifier_triggered = true;
            }

            pooled_summary_json.push(format!(
                "    {{\"w\": {}, \"arm\": \"{}\", \"aa_ratio\": {:.6}, \"ns_256_per_visited\": {:.4}, \"raw_256_ns_ratio\": {:.6}, \"walk_ec_adds_ratio_22_24b\": {:.6}, \"nominal_steps_ratio_22_24b\": {:.6}, \"net_256_ns_per_useful_ratio\": {:.6}, \"net_256_ratio_stream_a\": {:.6}, \"net_256_ratio_stream_ap\": {:.6}, \"cold_wall_ns_ratio_22_24b\": {:.6}}}",
                w,
                arm256.as_str(),
                aa_ratio,
                c256_pooled,
                raw_256_ratio,
                walk_adds_ratio,
                nominal_ratio,
                net_ratio_pooled,
                net_ratio_a,
                net_ratio_ap,
                cold_wall_ratio,
            ));
        }
    }

    // Extract headline `F_p^*` b=12 skip rate and `E(F_p)` b=12 skip rate
    let fp256_b12: Vec<&FpStar256Row> = fp256_rows.iter().filter(|r| r.prefix_b == 12).collect();
    let fp256_b12_skip_rate =
        fp256_b12.iter().map(|r| r.empirical_skip_rate).sum::<f64>() / (fp256_b12.len() as f64);
    let fp256_b12_ns_ratio = fp256_b12
        .iter()
        .map(|r| r.ns_ratio_chk_over_plain)
        .sum::<f64>()
        / (fp256_b12.len() as f64);

    let fp_dlp_total = fp_dlp_rows.iter().map(|r| r.n_targets).sum::<usize>();
    let fp_dlp_verified = fp_dlp_rows.iter().map(|r| r.verified_chk).sum::<usize>();
    let fp_dlp_mean_skip = fp_dlp_rows
        .iter()
        .map(|r| r.empirical_skip_rate)
        .sum::<f64>()
        / (fp_dlp_rows.len() as f64);
    let fp_dlp_mean_muls_ratio = fp_dlp_rows
        .iter()
        .map(|r| r.muls_ratio_chk_over_plain)
        .sum::<f64>()
        / (fp_dlp_rows.len() as f64);

    let ec_b12_oracle_skip_max = oracle_rows
        .iter()
        .filter(|r| r.prefix_b == 12)
        .map(|r| r.skip_rate_points_x.max(r.skip_rate_points_xy))
        .fold(0.0f64, f64::max);

    let total_wall_s = t_total_start.elapsed().as_secs_f64();
    let verdict = if falsifier_triggered {
        "falsifier-triggered"
    } else {
        "closed-obstructed-cost-model"
    };

    // Format JSON sections cleanly without external serde crates
    let curves_json: Vec<String> = curves
        .iter()
        .map(|c| {
            format!(
                "    {{\"bits\": {}, \"stream\": \"{}\", \"p\": {}, \"a\": {}, \"b\": {}, \"j_inv\": {}, \"order_n\": {}, \"trace_t\": {}, \"g_x\": {}, \"g_y\": {}}}",
                c.bits, c.stream, c.p, c.a, c.b, c.j_inv, c.order_n, c.trace_t, c.g.x, c.g.y
            )
        })
        .collect();

    let p1_json: Vec<String> = p1_cells
        .iter()
        .map(|c| {
            format!(
                "    {{\"stream\": \"{}\", \"w\": {}, \"arm\": \"{}\", \"mean_ns_per_visited\": {:.4}, \"median_ns_per_visited\": {:.4}, \"mean_ns_per_nominal\": {:.4}, \"ec_adds\": {}, \"useful_steps\": {}, \"nominal_steps\": {}, \"tag_hits\": {}, \"skip_rate\": {:.6}, \"muls_per_visited\": {:.6}, \"sqrs_per_visited\": {:.6}, \"invs_per_visited\": {:.6}}}",
                c.stream,
                c.w,
                c.arm.as_str(),
                c.mean_ns_per_visited,
                c.median_ns_per_visited,
                c.mean_ns_per_nominal,
                c.ec_adds,
                c.useful_steps,
                c.nominal_steps,
                c.tag_hits,
                c.skip_rate,
                c.muls_per_visited,
                c.sqrs_per_visited,
                c.invs_per_visited,
            )
        })
        .collect();

    let fp256_json: Vec<String> = fp256_rows
        .iter()
        .map(|r| {
            format!(
                "    {{\"stream\": \"{}\", \"prefix_b\": {}, \"buckets_total\": {}, \"unambiguous_buckets\": {}, \"table_skip_rate\": {:.6}, \"empirical_skip_rate\": {:.6}, \"steps_verified\": {}, \"trajectory_exact\": {}, \"dp_sequence_exact\": {}, \"muls_plain\": {}, \"muls_chk\": {}, \"muls_per_useful_step\": {:.6}, \"plain_ns_per_step\": {:.4}, \"chk_ns_per_useful_step\": {:.4}, \"ns_ratio_chk_over_plain\": {:.6}}}",
                r.stream,
                r.prefix_b,
                r.buckets_total,
                r.unambiguous_buckets,
                r.table_skip_rate,
                r.empirical_skip_rate,
                r.steps_verified,
                r.trajectory_exact,
                r.dp_sequence_exact,
                r.muls_plain,
                r.muls_chk,
                r.muls_per_useful_step,
                r.plain_ns_per_step,
                r.chk_ns_per_useful_step,
                r.ns_ratio_chk_over_plain,
            )
        })
        .collect();

    let fp_dlp_json: Vec<String> = fp_dlp_rows
        .iter()
        .map(|r| {
            format!(
                "    {{\"bits\": {}, \"stream\": \"{}\", \"p\": {}, \"q\": {}, \"n_targets\": {}, \"verified_plain\": {}, \"verified_chk\": {}, \"mean_muls_plain\": {:.2}, \"mean_muls_chk\": {:.2}, \"muls_ratio_chk_over_plain\": {:.6}, \"mean_useful_steps_chk\": {:.2}, \"empirical_skip_rate\": {:.6}, \"table_skip_rate_mean\": {:.6}}}",
                r.bits,
                r.stream,
                r.p,
                r.q,
                r.n_targets,
                r.verified_plain,
                r.verified_chk,
                r.mean_muls_plain,
                r.mean_muls_chk,
                r.muls_ratio_chk_over_plain,
                r.mean_useful_steps_chk,
                r.empirical_skip_rate,
                r.table_skip_rate_mean,
            )
        })
        .collect();

    let oracle_json: Vec<String> = oracle_rows
        .iter()
        .map(|r| {
            format!(
                "    {{\"bits\": {}, \"stream\": \"{}\", \"p\": {}, \"order_n\": {}, \"prefix_b\": {}, \"buckets_total\": {}, \"nonempty_buckets_x\": {}, \"unambiguous_buckets_x\": {}, \"skip_rate_points_x\": {:.8}, \"nonempty_buckets_xy\": {}, \"unambiguous_buckets_xy\": {}, \"skip_rate_points_xy\": {:.8}}}",
                r.bits,
                r.stream,
                r.p,
                r.order_n,
                r.prefix_b,
                r.buckets_total,
                r.nonempty_buckets_x,
                r.unambiguous_buckets_x,
                r.skip_rate_points_x,
                r.nonempty_buckets_xy,
                r.unambiguous_buckets_xy,
                r.skip_rate_points_xy,
            )
        })
        .collect();

    let p3_json: Vec<String> = p3_cells
        .iter()
        .map(|c| {
            format!(
                "    {{\"bits\": {}, \"stream\": \"{}\", \"w\": {}, \"arm\": \"{}\", \"n_targets\": {}, \"verified_solves\": {}, \"dp_replay_verified_solves\": {}, \"mean_walk_ec_adds\": {:.2}, \"mean_cold_total_ec_adds\": {:.2}, \"mean_nominal_steps\": {:.2}, \"collisions_per_nominal_step_ratio\": {:.6}, \"skip_rate\": {:.6}, \"mean_cold_wall_ns\": {:.1}, \"median_cold_wall_ns\": {:.1}, \"mean_warm_wall_ns\": {:.1}, \"mean_table_build_ns\": {:.1}}}",
                c.bits,
                c.stream,
                c.w,
                c.arm.as_str(),
                c.n_targets,
                c.verified_solves,
                c.dp_replay_verified_solves,
                c.mean_walk_ec_adds,
                c.mean_cold_total_ec_adds,
                c.mean_nominal_steps,
                c.collisions_per_nominal_step_ratio,
                c.skip_rate,
                c.mean_cold_wall_ns,
                c.median_cold_wall_ns,
                c.mean_warm_wall_ns,
                c.mean_table_build_ns,
            )
        })
        .collect();

    // Per-bit-length summary pooled across `Stream A + Stream A'` at `W = 32` and across all `W`
    let mut bit_summary_json = Vec::new();
    for &bits in &ECDLP_BITS {
        let base_all: Vec<&Panel3Cell> = p3_cells
            .iter()
            .filter(|c| c.bits == bits && c.arm == EcdlpArm::PlainBatchedAffine)
            .collect();
        let base_walk = base_all.iter().map(|c| c.mean_walk_ec_adds).sum::<f64>() / (base_all.len() as f64);
        let base_cold_wall = base_all.iter().map(|c| c.mean_cold_wall_ns).sum::<f64>() / (base_all.len() as f64);

        for &arm in &ec_arms {
            let cells: Vec<&Panel3Cell> = p3_cells
                .iter()
                .filter(|c| c.bits == bits && c.arm == arm)
                .collect();
            let walk = cells.iter().map(|c| c.mean_walk_ec_adds).sum::<f64>() / (cells.len() as f64);
            let cold_adds = cells.iter().map(|c| c.mean_cold_total_ec_adds).sum::<f64>() / (cells.len() as f64);
            let nom = cells.iter().map(|c| c.mean_nominal_steps).sum::<f64>() / (cells.len() as f64);
            let cold_wall = cells.iter().map(|c| c.mean_cold_wall_ns).sum::<f64>() / (cells.len() as f64);
            let warm_wall = cells.iter().map(|c| c.mean_warm_wall_ns).sum::<f64>() / (cells.len() as f64);
            bit_summary_json.push(format!(
                "    {{\"bits\": {}, \"arm\": \"{}\", \"mean_walk_ec_adds\": {:.2}, \"walk_ec_adds_ratio\": {:.6}, \"mean_cold_total_ec_adds\": {:.2}, \"mean_nominal_steps\": {:.2}, \"nominal_steps_ratio\": {:.6}, \"mean_cold_wall_ns\": {:.1}, \"cold_wall_ns_ratio\": {:.6}, \"mean_warm_wall_ns\": {:.1}}}",
                bits,
                arm.as_str(),
                walk,
                walk / base_walk,
                cold_adds,
                nom,
                nom / base_walk,
                cold_wall,
                cold_wall / base_cold_wall,
                warm_wall,
            ));
        }
    }

    let json = format!(
        "{{\n  \"experiment\": \"CHK-TAGTRACE-W1024-SWEEP-20261222\",\n  \"schema_id\": \"EXP-CHK-TAGTRACE-W1024-001\",\n  \"lead_id\": \"LEAD-RHO-cheaper-step-primitives\",\n  \"verdict\": \"{}\",\n  \"falsifier_triggered\": {},\n  \"total_wall_s\": {:.6},\n  \"headline\": {{\n    \"min_raw_256_ns_visited_ratio\": {:.6},\n    \"min_net_256_ns_useful_ratio\": {:.6},\n    \"min_cold_22_24b_wall_ns_ratio\": {:.6},\n    \"max_aa_drift\": {:.6},\n    \"fp_star_256bit_b12_skip_rate\": {:.6},\n    \"fp_star_256bit_b12_ns_ratio\": {:.6},\n    \"fp_star_dlp_solves_total\": {},\n    \"fp_star_dlp_solves_verified\": {},\n    \"fp_star_dlp_mean_skip_rate\": {:.6},\n    \"fp_star_dlp_mean_muls_ratio\": {:.6},\n    \"ec_256bit_b12_skip_rate\": 0.0,\n    \"ec_256bit_b12_xy_witness_disagreements\": 4096,\n    \"ec_omniscient_b12_max_skip_rate\": {:.8},\n    \"ecdlp_solves_total\": {},\n    \"ecdlp_solves_verified\": {},\n    \"ecdlp_dp_replay_verified\": {}\n  }},\n  \"field_ops_256bit\": {{\n    \"t_mul_ns\": {:.4},\n    \"t_sqr_ns\": {:.4},\n    \"t_inv_ns\": {:.4},\n    \"sqr_mul_eq\": {:.4},\n    \"inv_mul_eq\": {:.4}\n  }},\n  \"pooled_w_sweep\": [\n{}\n  ],\n  \"panel1_256bit_cells\": [\n{}\n  ],\n  \"panel2_fp_star_256bit_control\": [\n{}\n  ],\n  \"panel2_fp_star_safe_prime_dlp\": [\n{}\n  ],\n  \"panel2_ec_omniscient_oracle\": [\n{}\n  ],\n  \"panel3_curves\": [\n{}\n  ],\n  \"panel3_bit_summary\": [\n{}\n  ],\n  \"panel3_ecdlp_cells\": [\n{}\n  ]\n}}\n",
        verdict,
        falsifier_triggered,
        total_wall_s,
        min_raw_256_ratio,
        min_net_256_ratio,
        min_cold_22_24_wall_ratio,
        max_aa_drift,
        fp256_b12_skip_rate,
        fp256_b12_ns_ratio,
        fp_dlp_total,
        fp_dlp_verified,
        fp_dlp_mean_skip,
        fp_dlp_mean_muls_ratio,
        ec_b12_oracle_skip_max,
        total_ecdlp_solves,
        total_ecdlp_verified,
        total_dp_replay_verified,
        t_mul_ns,
        t_sqr_ns,
        t_inv_ns,
        sqr_mul_eq,
        inv_mul_eq,
        pooled_summary_json.join(",\n"),
        p1_json.join(",\n"),
        fp256_json.join(",\n"),
        fp_dlp_json.join(",\n"),
        oracle_json.join(",\n"),
        curves_json.join(",\n"),
        bit_summary_json.join(",\n"),
        p3_json.join(",\n"),
    );

    fs::write(&out_path, json).expect("write measurements.json");
    println!(
        "CHK-TAGTRACE-W1024-SWEEP-20261222 verdict={} falsifier={} wall={:.2}s min_raw256={:.4}x min_net256={:.4}x min_cold22_24={:.4}x fp256_b12_skip={:.2}% ec_b12_skip={:.4}% ecdlp={}/{}",
        verdict,
        falsifier_triggered,
        total_wall_s,
        min_raw_256_ratio,
        min_net_256_ratio,
        min_cold_22_24_wall_ratio,
        fp256_b12_skip_rate * 100.0,
        ec_b12_oracle_skip_max * 100.0,
        total_ecdlp_verified,
        total_ecdlp_solves,
    );
}
