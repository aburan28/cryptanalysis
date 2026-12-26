//! ZS-5 runner: measured dimension prefactor of one lattice Gaussian sum
//! (Appendix A recursion) and the Lemma 9.2 box-reduction counts, as JSON lines.
//!
//!   cargo run --release --example zhang_gaussian_sum -- seeds
//!   cargo run --release --example zhang_gaussian_sum -- a --s 1,2,3 --eps-exp 2,4 --reps 3 --out results.jsonl
//!   cargo run --release --example zhang_gaussian_sum -- b --m 1,2,3,4,5,6 --log2 8,16,24,32 --out results.jsonl
//!   cargo run --release --example zhang_gaussian_sum -- fit --input results.jsonl

use std::fs::OpenOptions;
use std::io::Write;
use std::time::Instant;

use clap::{Parser, Subcommand};
use cryptanalysis_suite::cryptanalysis::zhang_gaussian_sum::{
    a_cell_id, box_schedule, direct_sum, eval_f64, evaluate, fit_line, gen_instance, master_seed, stream_seed, STUDY,
};

#[derive(Parser, Debug)]
struct Args {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand, Debug)]
enum Cmd {
    /// Print the seed manifest (master seed and every derived stream seed).
    Seeds {
        #[arg(long, default_value = "1,2,3,4")]
        s: String,
        #[arg(long, default_value = "2,4")]
        eps_exp: String,
        #[arg(long, default_value_t = 3)]
        reps: u32,
    },
    /// Appendix A cells.
    A {
        #[arg(long)]
        s: String,
        #[arg(long)]
        eps_exp: String,
        #[arg(long, default_value_t = 3)]
        reps: u32,
        /// Replicates to run (indices), default 0..reps.
        #[arg(long)]
        only_rep: Option<u32>,
        #[arg(long, default_value_t = 48)]
        p: usize,
        #[arg(long, default_value_t = 0)]
        guard_extra: usize,
        #[arg(long)]
        out: String,
        #[arg(long, default_value = "")]
        commit: String,
    },
    /// Lemma 9.2 box-schedule cells.
    B {
        #[arg(long)]
        m: String,
        #[arg(long)]
        log2: String,
        #[arg(long)]
        out: String,
        #[arg(long, default_value = "")]
        commit: String,
    },
    /// Fit log2(ring ops per level) against s.
    Fit {
        #[arg(long)]
        input: String,
    },
}

fn list<T: std::str::FromStr>(s: &str) -> Vec<T>
where
    T::Err: std::fmt::Debug,
{
    s.split(',').filter(|x| !x.is_empty()).map(|x| x.trim().parse().unwrap()).collect()
}

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

fn main() {
    let args = Args::parse();
    let master = master_seed();
    match args.cmd {
        Cmd::Seeds { s, eps_exp, reps } => {
            let roles = ["form_A", "phase_C", "phase_beta", "phase_gamma", "center_a"];
            let mut cells = Vec::new();
            for s in list::<usize>(&s) {
                for e in list::<u32>(&eps_exp) {
                    for rep in 0..reps {
                        let id = a_cell_id(s, e);
                        let streams: serde_json::Map<String, serde_json::Value> = roles
                            .iter()
                            .map(|r| ((*r).to_string(), serde_json::json!(format!("{:016x}", stream_seed(&master, r, &id, rep)))))
                            .collect();
                        cells.push(serde_json::json!({"cell": id, "replicate": rep, "streams": streams}));
                    }
                }
            }
            let m = serde_json::json!({
                "policy": "isogeny-labs/experiment-seeds/v1",
                "study": STUDY,
                "master_seed_hex128": hex(&master),
                "master_derivation": format!("first 16 bytes of BLAKE3(\"isogeny-labs/experiment-seeds/v1|{STUDY}|master|2026-12-21\")"),
                "stream_derivation": "first 8 bytes, little endian, of BLAKE3(master16 || \"|\" || role || \"|\" || cell_id || \"|\" || decimal replicate); the u64 seeds a splitmix64 stream (state += 0x9E3779B97F4A7C15 per word; standard finalizer)",
                "prng": "splitmix64, suite/src/cryptanalysis/zhang_gaussian_sum.rs::Stream; draws are Stream::range(lo, hi) = lo + next_u64 % (hi-lo+1)",
                "stream_sharing": "independent per (role, cell, replicate); no arm label (a single arm); scheduling order and thread count do not enter a derivation",
                "cells": cells,
            });
            println!("{}", serde_json::to_string_pretty(&m).unwrap());
        }
        Cmd::A { s, eps_exp, reps, only_rep, p, guard_extra, out, commit } => {
            let mut f = OpenOptions::new().create(true).append(true).open(&out).expect("open");
            for sv in list::<usize>(&s) {
                for e in list::<u32>(&eps_exp) {
                    for rep in 0..reps {
                        if only_rep.is_some_and(|r| r != rep) {
                            continue;
                        }
                        let inst = gen_instance(&master, sv, e, rep);
                        let t0 = Instant::now();
                        let ev = evaluate(&inst, p, guard_extra);
                        let wall = t0.elapsed().as_secs_f64() * 1e3;
                        let (re, im) = eval_f64(&ev);
                        let (dre, dim, cnt) = direct_sum(&inst);
                        let abs = ((re - dre).powi(2) + (im - dim).powi(2)).sqrt();
                        let mag = dre.hypot(dim);
                        let st = ev.stats;
                        let rec = serde_json::json!({
                            "study": STUDY, "kind": "A", "commit": commit,
                            "cell": a_cell_id(sv, e), "s": sv, "eps_exp": e, "rep": rep, "p_target": p, "guard_extra": guard_extra,
                            "depth": ev.depth, "levels": st.levels, "tcalls": st.tcalls, "cvp_nodes": st.cvp_nodes,
                            "dbl_terms": st.dbl_terms, "fx_mul": st.fx_mul, "fx_add": st.fx_add, "rat_ops": st.rat_ops,
                            "ring_ops": st.ring_ops(),
                            "ring_ops_per_level": st.ring_ops() as f64 / (st.levels.max(1)) as f64,
                            "direct_count": cnt, "value_re": re, "value_im": im, "direct_re": dre, "direct_im": dim,
                            "abs_err": abs, "rel_err": if mag > 0.0 { serde_json::json!(abs / mag) } else { serde_json::Value::Null },
                            "wall_ms": wall,
                        });
                        writeln!(f, "{rec}").unwrap();
                        f.flush().unwrap();
                        eprintln!(
                            "A s={sv} eps=2^-{e} rep={rep} depth={} tcalls={} ring_ops={:.3e} rel_err={:.2e} wall={:.1}s",
                            ev.depth,
                            st.tcalls,
                            st.ring_ops() as f64,
                            abs / mag,
                            wall / 1e3
                        );
                    }
                }
            }
        }
        Cmd::B { m, log2, out, commit } => {
            let mut f = OpenOptions::new().create(true).append(true).open(&out).expect("open");
            for mv in list::<u32>(&m) {
                for lg in list::<u32>(&log2) {
                    let t0 = Instant::now();
                    let b = box_schedule(mv, lg);
                    let wall = t0.elapsed().as_secs_f64() * 1e3;
                    let ratio = b.log2_paths - b.log2_np_bound;
                    let rec = serde_json::json!({
                        "study": STUDY, "kind": "B", "commit": commit,
                        "m": mv, "log2_2b0": lg, "l": b.l, "w_l": b.w_l.to_string(),
                        "w_seq": b.steps.iter().map(|s| s.w.to_string()).collect::<Vec<_>>(),
                        "t_seq": b.steps.iter().map(|s| s.t.to_string()).collect::<Vec<_>>(),
                        "ht_seq": b.steps.iter().map(|s| s.ht.to_string()).collect::<Vec<_>>(),
                        "h": b.h, "vars_r": b.vars,
                        "log2_paths_bound": b.log2_np_bound, "log2_paths": b.log2_paths,
                        "log2_paths_over_bound": ratio, "paths_u_exact": b.u_exact, "log2_u": b.log2_u,
                        "log2_freq_per_path": b.log2_freq,
                        "log2_paths_times_freq": b.log2_paths + b.log2_freq,
                        "direct_count_log2": f64::from(mv) * f64::from(lg),
                        "rel_err": serde_json::Value::Null, "box_evaluated": false,
                        "wall_ms": wall,
                    });
                    writeln!(f, "{rec}").unwrap();
                    f.flush().unwrap();
                    eprintln!(
                        "B m={mv} log2(2B0)={lg} l={} W_l={} log2 paths={:.1} (bound {:.1}) log2 freq/path={:.1} vars={}",
                        b.l, b.w_l, b.log2_paths, b.log2_np_bound, b.log2_freq, b.vars
                    );
                }
            }
        }
        Cmd::Fit { input } => {
            let text = std::fs::read_to_string(&input).expect("read");
            let (mut xs, mut ys, mut ypc, mut xr) = (vec![], vec![], vec![], vec![]);
            for line in text.lines().filter(|l| !l.is_empty()) {
                let v: serde_json::Value = serde_json::from_str(line).unwrap();
                if v["kind"] != "A" {
                    continue;
                }
                let s = v["s"].as_f64().unwrap();
                xs.push(s);
                ys.push(v["ring_ops_per_level"].as_f64().unwrap().log2());
                xr.push(2.0 * s);
                ypc.push((v["ring_ops"].as_f64().unwrap() / v["tcalls"].as_f64().unwrap()).log2());
            }
            let (a, c, hw, n) = fit_line(&xs, &ys);
            println!("log2(ring_ops per level) = {a:.3} + {c:.3} s  (95% half-width on slope {hw:.3}, n = {n})");
            let (a2, c2, hw2, _) = fit_line(&xr, &ypc);
            println!("log2(ring_ops per T-call) = {a2:.3} + {c2:.3} r  (r = 2s; 95% half-width on slope {hw2:.3}, n = {n})");
            for s in 1..=4u32 {
                println!(
                    "s={s}: (s+1)^(s+1) = 2^{:.2}; fit per level 2^{:.2}",
                    f64::from(s + 1) * f64::from(s + 1).log2(),
                    a + c * f64::from(s)
                );
            }
        }
    }
}
