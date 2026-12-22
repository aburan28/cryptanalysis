#![forbid(unsafe_code)]

use kangaroo_crossover::{cyclefree_pollard_rho, interval_width, kangaroo_tw, Curve, Rng};
use std::env;
use std::fs::File;
use std::io::Write;

const BIT_SIZES: [u32; 3] = [20, 22, 24];
const ALPHAS: [f64; 5] = [0.50, 0.70, 0.85, 0.95, 1.00];
const SOLVES_PER_CELL: usize = 200;

struct StreamSpec {
    name: &'static str,
    curve_seed: u64,
    instance_seed: u64,
    solver_seed: u64,
}

const STREAMS: [StreamSpec; 2] = [
    StreamSpec {
        name: "A",
        curve_seed: 2026122210,
        instance_seed: 2026122211,
        solver_seed: 2026122212,
    },
    StreamSpec {
        name: "A_prime",
        curve_seed: 2026122220,
        instance_seed: 2026122221,
        solver_seed: 2026122222,
    },
];

#[derive(Default)]
struct Agg {
    count: u64,
    verified: u64,
    sum_steps: f64,
    sum_ops30_total: f64,
    sum_ops30_setup: f64,
    sum_muls: f64,
    sum_sqrs: f64,
    sum_invs: f64,
    sum_restarts: f64,
    sum_dp_entries: f64,
    sum_wall_ns: f64,
}

impl Agg {
    fn push(&mut self, st: &kangaroo_crossover::SolveStats) {
        self.count += 1;
        if st.verified {
            self.verified += 1;
        }
        self.sum_steps += st.steps as f64;
        self.sum_ops30_total += st.ops30_total as f64;
        self.sum_ops30_setup += st.ops30_setup as f64;
        self.sum_muls += st.muls as f64;
        self.sum_sqrs += st.sqrs as f64;
        self.sum_invs += st.invs as f64;
        self.sum_restarts += st.restarts as f64;
        self.sum_dp_entries += st.dp_entries as f64;
        self.sum_wall_ns += st.wall_ns as f64;
    }

    fn mean_steps(&self) -> f64 {
        self.sum_steps / self.count as f64
    }
    fn mean_ops30(&self) -> f64 {
        self.sum_ops30_total / self.count as f64
    }
    fn mean_ops30_setup(&self) -> f64 {
        self.sum_ops30_setup / self.count as f64
    }
    fn mean_wall_ns(&self) -> f64 {
        self.sum_wall_ns / self.count as f64
    }
    fn mean_restarts(&self) -> f64 {
        self.sum_restarts / self.count as f64
    }
    fn mean_dp(&self) -> f64 {
        self.sum_dp_entries / self.count as f64
    }
}

struct CellMeta<'a> {
    stream: &'a str,
    bits: u32,
    algo: &'a str,
    alpha: f64,
    w_int: u64,
}

fn fmt_json_cell(meta: &CellMeta<'_>, curve: &Curve, agg: &Agg, rho_ref: &Agg) -> String {
    let stream = meta.stream;
    let bits = meta.bits;
    let algo = meta.algo;
    let alpha = meta.alpha;
    let w_int = meta.w_int;
    let sqrt_n = (curve.n as f64).sqrt();
    let sqrt_w = (w_int as f64).sqrt();
    let steps_over_sqrt_n = agg.mean_steps() / sqrt_n;
    let steps_over_sqrt_w = agg.mean_steps() / sqrt_w;
    let ratio_steps = agg.mean_steps() / rho_ref.mean_steps();
    let ratio_ops30 = agg.mean_ops30() / rho_ref.mean_ops30();
    let ratio_wall = agg.mean_wall_ns() / rho_ref.mean_wall_ns();
    format!(
        "    {{\n\
         \x20     \"stream\": \"{stream}\",\n\
         \x20     \"bits\": {bits},\n\
         \x20     \"p\": {p},\n\
         \x20     \"a\": {a},\n\
         \x20     \"b\": {b},\n\
         \x20     \"n\": {n},\n\
         \x20     \"algo\": \"{algo}\",\n\
         \x20     \"alpha\": {alpha:.2},\n\
         \x20     \"w_int\": {w_int},\n\
         \x20     \"solves\": {solves},\n\
         \x20     \"verified\": {verified},\n\
         \x20     \"mean_steps\": {ms:.4},\n\
         \x20     \"steps_over_sqrt_n\": {sn:.6},\n\
         \x20     \"steps_over_sqrt_w\": {sw:.6},\n\
         \x20     \"mean_ops30\": {mo:.4},\n\
         \x20     \"mean_ops30_setup\": {mos:.4},\n\
         \x20     \"mean_muls\": {mm:.4},\n\
         \x20     \"mean_sqrs\": {mq:.4},\n\
         \x20     \"mean_invs\": {mi:.4},\n\
         \x20     \"mean_restarts\": {mr:.6},\n\
         \x20     \"mean_dp_entries\": {md:.4},\n\
         \x20     \"mean_wall_ns\": {mw:.2},\n\
         \x20     \"ratio_steps_vs_rho\": {rs:.6},\n\
         \x20     \"ratio_ops30_vs_rho\": {ro:.6},\n\
         \x20     \"ratio_wall_vs_rho\": {rw:.6}\n\
         \x20   }}",
        p = curve.p,
        a = curve.a,
        b = curve.b,
        n = curve.n,
        solves = agg.count,
        verified = agg.verified,
        ms = agg.mean_steps(),
        sn = steps_over_sqrt_n,
        sw = steps_over_sqrt_w,
        mo = agg.mean_ops30(),
        mos = agg.mean_ops30_setup(),
        mm = agg.sum_muls / agg.count as f64,
        mq = agg.sum_sqrs / agg.count as f64,
        mi = agg.sum_invs / agg.count as f64,
        mr = agg.mean_restarts(),
        md = agg.mean_dp(),
        mw = agg.mean_wall_ns(),
        rs = ratio_steps,
        ro = ratio_ops30,
        rw = ratio_wall,
    )
}

fn lerp_crossover(xs: &[(f64, f64)]) -> Option<f64> {
    for w in xs.windows(2) {
        let (a0, r0) = w[0];
        let (a1, r1) = w[1];
        if r0 < 1.0 && r1 >= 1.0 {
            let l0 = r0.ln();
            let l1 = r1.ln();
            if (l1 - l0).abs() > 1e-12 {
                return Some(a0 + (0.0 - l0) * (a1 - a0) / (l1 - l0));
            }
        }
    }
    None
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_path = args
        .windows(2)
        .find(|w| w[0] == "--out")
        .map(|w| w[1].clone())
        .unwrap_or_else(|| "../results/measurements.json".to_string());

    let mut cells_json: Vec<String> = Vec::new();
    let mut pooled_22_24_steps: Vec<(f64, f64, f64)> = vec![(0.0, 0.0, 0.0); ALPHAS.len()];
    let mut pooled_22_24_ops: Vec<(f64, f64, f64)> = vec![(0.0, 0.0, 0.0); ALPHAS.len()];
    let mut pooled_22_24_wall: Vec<(f64, f64, f64)> = vec![(0.0, 0.0, 0.0); ALPHAS.len()];
    let mut pooled_rho_steps = 0.0;
    let mut pooled_rho_ops = 0.0;
    let mut pooled_rho_wall = 0.0;
    let mut pooled_rho_count = 0.0;

    let mut total_solves = 0u64;
    let mut total_verified = 0u64;

    let mut per_stream_22_24_kang_ops = [[0.0f64; 5]; 2];
    let mut per_stream_22_24_rho_ops = [0.0f64; 2];
    let mut per_stream_22_24_cnt = [0.0f64; 2];

    for (s_idx, spec) in STREAMS.iter().enumerate() {
        for &bits in &BIT_SIZES {
            let curve = Curve::find_ordinary_prime_order(bits, spec.curve_seed + bits as u64);
            let mut inst_rng = Rng::new(spec.instance_seed + (bits as u64) * 100);
            let mut solv_rng = Rng::new(spec.solver_seed + (bits as u64) * 100);

            eprintln!(
                "[stream={} bits={}] p={} a={} b={} n={} (ordinary j!=0,1728)",
                spec.name, bits, curve.p, curve.a, curve.b, curve.n
            );

            // 1. Full-group cyclefree_pollard_rho baseline (alpha = 1.00).
            let mut rho_agg = Agg::default();
            for _ in 0..SOLVES_PER_CELL {
                let x = inst_rng.gen_range(curve.n);
                let q = curve.scalar_mul(x, curve.g);
                let st = cyclefree_pollard_rho(&curve, q, solv_rng.next_u64());
                assert!(st.verified && curve.scalar_mul(st.x_hat, curve.g) == q);
                rho_agg.push(&st);
            }
            total_solves += rho_agg.count;
            total_verified += rho_agg.verified;
            cells_json.push(fmt_json_cell(
                &CellMeta {
                    stream: spec.name,
                    bits,
                    algo: "cyclefree_pollard_rho",
                    alpha: 1.00,
                    w_int: curve.n - 1,
                },
                &curve,
                &rho_agg,
                &rho_agg,
            ));
            eprintln!(
                "  rho        alpha=1.00 steps/sqrt(n)={:.4} ops30={:.1} wall_ns={:.1}",
                rho_agg.mean_steps() / (curve.n as f64).sqrt(),
                rho_agg.mean_ops30(),
                rho_agg.mean_wall_ns()
            );

            if bits == 22 || bits == 24 {
                pooled_rho_steps += rho_agg.sum_steps;
                pooled_rho_ops += rho_agg.sum_ops30_total;
                pooled_rho_wall += rho_agg.sum_wall_ns;
                pooled_rho_count += rho_agg.count as f64;
                per_stream_22_24_rho_ops[s_idx] += rho_agg.sum_ops30_total;
                per_stream_22_24_cnt[s_idx] += rho_agg.count as f64;
            }

            // 2. Bounded-interval kangaroo_tw across all alphas.
            for (a_idx, &alpha) in ALPHAS.iter().enumerate() {
                let w_int = interval_width(curve.n, alpha);
                let mut kang_agg = Agg::default();
                for _ in 0..SOLVES_PER_CELL {
                    let x = inst_rng.gen_range(w_int + 1);
                    let q = curve.scalar_mul(x, curve.g);
                    let st = kangaroo_tw(&curve, q, w_int, solv_rng.next_u64());
                    assert!(st.verified && curve.scalar_mul(st.x_hat, curve.g) == q);
                    kang_agg.push(&st);
                }
                total_solves += kang_agg.count;
                total_verified += kang_agg.verified;
                cells_json.push(fmt_json_cell(
                    &CellMeta {
                        stream: spec.name,
                        bits,
                        algo: "kangaroo_tw",
                        alpha,
                        w_int,
                    },
                    &curve,
                    &kang_agg,
                    &rho_agg,
                ));
                eprintln!(
                    "  kangaroo   alpha={alpha:.2} W={w_int} steps/sqrt(n)={:.4} ops30={:.1} ({:.3}x) wall_ns={:.1} ({:.3}x)",
                    kang_agg.mean_steps() / (curve.n as f64).sqrt(),
                    kang_agg.mean_ops30(),
                    kang_agg.mean_ops30() / rho_agg.mean_ops30(),
                    kang_agg.mean_wall_ns(),
                    kang_agg.mean_wall_ns() / rho_agg.mean_wall_ns(),
                );
                if bits == 22 || bits == 24 {
                    pooled_22_24_steps[a_idx].0 += kang_agg.sum_steps;
                    pooled_22_24_steps[a_idx].1 += kang_agg.count as f64;
                    pooled_22_24_ops[a_idx].0 += kang_agg.sum_ops30_total;
                    pooled_22_24_ops[a_idx].1 += kang_agg.count as f64;
                    pooled_22_24_wall[a_idx].0 += kang_agg.sum_wall_ns;
                    pooled_22_24_wall[a_idx].1 += kang_agg.count as f64;
                    per_stream_22_24_kang_ops[s_idx][a_idx] += kang_agg.sum_ops30_total;
                }
            }
        }
    }

    let rho_mean_steps = pooled_rho_steps / pooled_rho_count;
    let rho_mean_ops = pooled_rho_ops / pooled_rho_count;
    let rho_mean_wall = pooled_rho_wall / pooled_rho_count;

    let mut pooled_json = Vec::new();
    let mut curve_steps = Vec::new();
    let mut curve_ops = Vec::new();
    let mut curve_wall = Vec::new();

    for (a_idx, &alpha) in ALPHAS.iter().enumerate() {
        let ms = pooled_22_24_steps[a_idx].0 / pooled_22_24_steps[a_idx].1;
        let mo = pooled_22_24_ops[a_idx].0 / pooled_22_24_ops[a_idx].1;
        let mw = pooled_22_24_wall[a_idx].0 / pooled_22_24_wall[a_idx].1;
        let rs = ms / rho_mean_steps;
        let ro = mo / rho_mean_ops;
        let rw = mw / rho_mean_wall;
        let ro_a = (per_stream_22_24_kang_ops[0][a_idx] / per_stream_22_24_cnt[0])
            / (per_stream_22_24_rho_ops[0] / per_stream_22_24_cnt[0]);
        let ro_b = (per_stream_22_24_kang_ops[1][a_idx] / per_stream_22_24_cnt[1])
            / (per_stream_22_24_rho_ops[1] / per_stream_22_24_cnt[1]);
        curve_steps.push((alpha, rs));
        curve_ops.push((alpha, ro));
        curve_wall.push((alpha, rw));
        pooled_json.push(format!(
            "    {{\n\
             \x20     \"alpha\": {alpha:.2},\n\
             \x20     \"mean_steps\": {ms:.4},\n\
             \x20     \"mean_ops30\": {mo:.4},\n\
             \x20     \"mean_wall_ns\": {mw:.2},\n\
             \x20     \"ratio_steps_vs_rho\": {rs:.6},\n\
             \x20     \"ratio_ops30_vs_rho\": {ro:.6},\n\
             \x20     \"ratio_wall_vs_rho\": {rw:.6},\n\
             \x20     \"stream_A_ratio_ops30\": {ro_a:.6},\n\
             \x20     \"stream_A_prime_ratio_ops30\": {ro_b:.6}\n\
             \x20   }}"
        ));
    }

    // Evaluate frozen falsifier on pooled 22-24 bit ratios.
    let ops_070 = curve_ops[1].1;
    let wall_070 = curve_wall[1].1;
    let ops_100 = curve_ops[4].1;
    let wall_100 = curve_wall[4].1;
    let kang_beats_rho_at_100 = ops_100 < 1.0 && wall_100 < 1.0;
    let kang_fails_at_070 = !(ops_070 < 1.0 && wall_070 < 1.0);
    let falsifier_triggered = kang_beats_rho_at_100 || kang_fails_at_070;

    let alpha_star_steps = lerp_crossover(&curve_steps);
    let alpha_star_ops = lerp_crossover(&curve_ops);
    let alpha_star_wall = lerp_crossover(&curve_wall);

    let fmt_opt = |o: Option<f64>| match o {
        Some(v) => format!("{v:.4}"),
        None => "null".to_string(),
    };

    let json = format!(
        "{{\n\
         \x20 \"schema\": \"kangaroo-crossover-results/v1\",\n\
         \x20 \"study_id\": \"KANGAROO-INTERVAL-CROSSOVER-20261222\",\n\
         \x20 \"solves_per_cell\": {SOLVES_PER_CELL},\n\
         \x20 \"total_solves\": {total_solves},\n\
         \x20 \"total_verified\": {total_verified},\n\
         \x20 \"verify_rate\": {vr:.6},\n\
         \x20 \"theoretical_crossover_fraction\": {th_frac:.6},\n\
         \x20 \"pooled_22_24_rho_baseline\": {{\n\
         \x20   \"mean_steps\": {rho_mean_steps:.4},\n\
         \x20   \"mean_ops30\": {rho_mean_ops:.4},\n\
         \x20   \"mean_wall_ns\": {rho_mean_wall:.2}\n\
         \x20 }},\n\
         \x20 \"empirical_crossover_alpha_star_22_24\": {{\n\
         \x20   \"steps\": {cs},\n\
         \x20   \"ops30\": {co},\n\
         \x20   \"wall_ns\": {cw}\n\
         \x20 }},\n\
         \x20 \"falsifier\": {{\n\
         \x20   \"kangaroo_beats_rho_at_alpha_1_00\": {kang_beats_rho_at_100},\n\
         \x20   \"kangaroo_fails_to_beat_rho_at_alpha_0_70\": {kang_fails_at_070},\n\
         \x20   \"triggered\": {falsifier_triggered},\n\
         \x20   \"verdict\": \"{verdict}\"\n\
         \x20 }},\n\
         \x20 \"pooled_22_24\": [\n{pooled}\n\x20 ],\n\
         \x20 \"cells\": [\n{cells}\n\x20 ]\n\
         }}\n",
        vr = total_verified as f64 / total_solves as f64,
        th_frac = std::f64::consts::PI / 8.0,
        cs = fmt_opt(alpha_star_steps),
        co = fmt_opt(alpha_star_ops),
        cw = fmt_opt(alpha_star_wall),
        verdict = if falsifier_triggered {
            "FALSIFIED"
        } else {
            "CONSISTENT"
        },
        pooled = pooled_json.join(",\n"),
        cells = cells_json.join(",\n"),
    );

    if let Some(parent) = std::path::Path::new(&out_path).parent() {
        std::fs::create_dir_all(parent).expect("create results dir");
    }
    let mut f = File::create(&out_path).expect("create output file");
    f.write_all(json.as_bytes()).expect("write output json");
    eprintln!(
        "DONE: {total_verified}/{total_solves} verified | alpha* steps={} ops30={} wall={} | falsifier={}",
        fmt_opt(alpha_star_steps),
        fmt_opt(alpha_star_ops),
        fmt_opt(alpha_star_wall),
        if falsifier_triggered { "TRIGGERED" } else { "PASS" }
    );
}
