//! Literal probes of a retained SHA-256 phase-3 branch.
//! Protocol: research/sha2_sfs_local27_20261226/GC14_PHASE3_LITERALS_PROTOCOL.md.

use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    propagate, search, sfs_start, Chaining, Characteristic, DecisionOrder, SearchOptions,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::{Gc, Sha2Params};
use serde_json::json;
use std::time::Instant;

fn main() {
    let p = Sha2Params::sha256();
    let control = sfs_start(&p, 9, &[0, 1, 2, 3, 8], &Chaining::Free);
    let opts = SearchOptions {
        seed: 1,
        max_decisions: 1_000_000,
        wall_seconds: 30.0,
        order: DecisionOrder::StepOrder,
        ..SearchOptions::default()
    };
    let result = search(&control, &opts);
    let control_ok = result.pair.as_ref().is_some_and(|x| x.direct_collision && x.verified_ir_at_n == Some(true));
    println!("{}", json!({"label":"positive_9", "outcome":format!("{:?}",result.outcome), "control_ok":control_ok}));
    if !control_ok { return; }

    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(), 2, "usage: sha2_sfs_gc14_phase3_literals START_FILE");
    let input = std::fs::read_to_string(&args[1]).unwrap();
    let mut root = Characteristic::parse(&p, &input).unwrap();
    assert_eq!(root.steps(), 14);
    assert_eq!(root.bit_census(), (0, 0, 1413, 187));
    if propagate(&mut root).is_err() {
        println!("{}", json!({"label":"phase3", "outcome":"contradiction"}));
        return;
    }
        let clock = Instant::now();
        let mut tested = 0;
        let mut refuted = Vec::new();
        let mut incomplete = false;
        'bits: for word in (0..14).flat_map(|t| [format!("A{t}"), format!("E{t}"), format!("W{t}")]) {
            let id = root.word_id(&word).unwrap();
            for bit in 0..32 {
                for x in [false, true] {
                    for y in [false, true] {
                        if !root.bit(id, bit).contains(x, y) { continue; }
                        if clock.elapsed().as_secs_f64() >= 120.0 { incomplete = true; break 'bits; }
                        let mut trial = root.clone();
                        trial.set_bit(id, bit, Gc::pair(x, y));
                        tested += 1;
                        if propagate(&mut trial).is_err() {
                            refuted.push(format!("{word}:{bit}:{x}:{y}"));
                        }
                    }
                }
            }
        }
        println!("{}", json!({"label":"phase3_literal_probe", "root_census":root.bit_census(), "tested":tested, "refuted":refuted, "incomplete":incomplete, "seconds":clock.elapsed().as_secs_f64()}));
}
