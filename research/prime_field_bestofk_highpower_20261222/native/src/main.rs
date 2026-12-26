#![forbid(unsafe_code)]

use bestofk_highpower::{solve_instance, Arm, Curve};
use std::env;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Instant;

fn derive_instance_seed(master_seed: u64, p: u64, batch_w: usize, idx: usize) -> u64 {
    let mut z = master_seed
        ^ p.wrapping_mul(0x9e37_79b9_7f4a_7c15)
        ^ (batch_w as u64).wrapping_mul(0xbf58_476d_1ce4_e5b9)
        ^ (idx as u64).wrapping_mul(0x94d0_49bb_1331_11eb);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn run_otto_single(arm_str: &str, p: u64, dp_bits: u32, batch_w: usize, inv_weight: u64) {
    let seed: u64 = env::var("OTTO_SEED")
        .unwrap_or_else(|_| "1".to_string())
        .trim()
        .parse()
        .expect("invalid OTTO_SEED");
    let arm = match arm_str {
        "plain_dp_rho" => Arm::PlainDpRho,
        "best_of_2_shared_pm" => Arm::BestOf2SharedPm,
        _ => panic!("unknown arm: {arm_str}"),
    };
    let curve = Curve::find_prime_order(p, dp_bits);
    let table_seed = 202612220002u64;
    let table_size = 32usize;
    let res = solve_instance(
        &curve,
        arm,
        batch_w,
        table_size,
        table_seed,
        derive_instance_seed(202612220001u64, p, batch_w, seed as usize),
    );
    assert!(res.recovered && res.secret_match, "solve failed for seed={seed}");
    let cost = res.counts.ops(inv_weight);
    println!(
        "{{\"seed\":{seed},\"arm\":\"{}\",\"p\":{p},\"w\":{batch_w},\"inv_weight\":{inv_weight},\"cost_w{inv_weight}\":{cost},\"steps\":{},\"muls\":{},\"invs\":{}}}",
        arm.as_str(),
        res.counts.steps,
        res.counts.muls,
        res.counts.invs
    );
}

fn run_full(out_path: &str) {
    let primes: &[(u64, u32)] = &[(65537, 3), (262147, 4), (1048583, 5)];
    let batch_sizes: &[usize] = &[1, 4, 8, 16, 32, 64, 256];
    let solves_per_cell = 500usize;
    let aa_batch_w = 32usize;
    let aa_solves = 500usize;
    let table_size = 32usize;
    let master_seed = 202612220001u64;
    let table_seed = 202612220002u64;
    let aa_seed = 202612220003u64;

    let file = File::create(out_path).expect("failed to create output file");
    let mut writer = BufWriter::new(file);

    let t0 = Instant::now();
    let mut total_solves = 0u64;
    let mut total_ok = 0u64;
    let mut total_fruitless = 0u64;

    for &(p, dp_bits) in primes {
        let curve = Curve::find_prime_order(p, dp_bits);
        eprintln!(
            "Curve p={} order={} G=({}, {}) dp_bits={}",
            curve.p, curve.order, curve.gx, curve.gy, curve.dp_bits
        );
        writeln!(
            writer,
            "{{\"kind\":\"curve\",\"p\":{},\"a\":{},\"b\":{},\"gx\":{},\"gy\":{},\"order\":{},\"dp_bits\":{}}}",
            curve.p, curve.a, curve.b, curve.gx, curve.gy, curve.order, curve.dp_bits
        )
        .unwrap();

        // Main grid: matched seeds across PlainDpRho and BestOf2SharedPm.
        for &w in batch_sizes {
            for i in 0..solves_per_cell {
                let inst_seed = derive_instance_seed(master_seed, p, w, i);
                for arm in [Arm::PlainDpRho, Arm::BestOf2SharedPm] {
                    let res = solve_instance(&curve, arm, w, table_size, table_seed, inst_seed);
                    total_solves += 1;
                    if res.recovered && res.secret_match {
                        total_ok += 1;
                    }
                    if res.fruitless_cycle {
                        total_fruitless += 1;
                    }
                    writeln!(
                        writer,
                        "{{\"kind\":\"grid\",\"p\":{p},\"w\":{w},\"i\":{i},\"arm\":\"{}\",\"ok\":{},\"fruitless\":{},\"muls\":{},\"invs\":{},\"steps\":{},\"rounds\":{},\"dp_hits\":{},\"doublings\":{},\"db_zero\":{}}}",
                        arm.as_str(),
                        res.recovered && res.secret_match,
                        res.fruitless_cycle,
                        res.counts.muls,
                        res.counts.invs,
                        res.counts.steps,
                        res.counts.rounds,
                        res.counts.dp_hits,
                        res.counts.doublings,
                        res.counts.db_zero_events,
                    )
                    .unwrap();
                }
            }
        }

        // 2-way matched-seed A/A replicate control at W = 32.
        for i in 0..aa_solves {
            let inst_seed = derive_instance_seed(aa_seed, p, aa_batch_w, i);
            for label in ["control_a", "control_b"] {
                let res =
                    solve_instance(&curve, Arm::PlainDpRho, aa_batch_w, table_size, table_seed, inst_seed);
                total_solves += 1;
                if res.recovered && res.secret_match {
                    total_ok += 1;
                }
                if res.fruitless_cycle {
                    total_fruitless += 1;
                }
                writeln!(
                    writer,
                    "{{\"kind\":\"aa\",\"p\":{p},\"w\":{aa_batch_w},\"i\":{i},\"arm\":\"{label}\",\"ok\":{},\"fruitless\":{},\"muls\":{},\"invs\":{},\"steps\":{},\"rounds\":{},\"dp_hits\":{},\"doublings\":{},\"db_zero\":{}}}",
                    res.recovered && res.secret_match,
                    res.fruitless_cycle,
                    res.counts.muls,
                    res.counts.invs,
                    res.counts.steps,
                    res.counts.rounds,
                    res.counts.dp_hits,
                    res.counts.doublings,
                    res.counts.db_zero_events,
                )
                .unwrap();
            }
        }
    }

    writer.flush().unwrap();
    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "DONE: {total_ok}/{total_solves} recovered, {total_fruitless} fruitless cycles, elapsed={elapsed:.2}s"
    );
    assert_eq!(total_ok, total_solves, "not all solves recovered");
    assert_eq!(total_fruitless, 0, "fruitless cycles detected");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() >= 2 && args[1] == "otto" {
        // otto <arm> <p> <dp_bits> <w> <inv_weight>
        let arm = &args[2];
        let p: u64 = args[3].parse().expect("bad p");
        let dp_bits: u32 = args[4].parse().expect("bad dp_bits");
        let w: usize = args[5].parse().expect("bad w");
        let inv_weight: u64 = args[6].parse().expect("bad inv_weight");
        run_otto_single(arm, p, dp_bits, w, inv_weight);
    } else if args.len() >= 3 && args[1] == "run" {
        run_full(&args[2]);
    } else {
        eprintln!("Usage:\n  bestofk_highpower run <out.jsonl>\n  bestofk_highpower otto <arm> <p> <dp_bits> <w> <inv_weight>");
        std::process::exit(2);
    }
}
