//! Root literal probes for the SHA-256 {4,12,13} semi-free-start path.
//! Protocol: research/sha2_sfs_local27_20261226/GC14_PROBE_FULL_PROTOCOL.md.

use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    propagate, search, sfs_start, Chaining, DecisionOrder, SearchOptions,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::{Gc, GcWord, Sha2Params};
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

    for delta in [1_u32, 2] {
        let mut root = sfs_start(&p, 14, &[4, 12, 13], &Chaining::Free);
        root.set_word(root.id_w(4), &GcWord::from_pair(0, delta as u64, 32));
        for t in 0..14 {
            if ![4, 5].contains(&t) { root.set_word(root.id_a(t), &GcWord::equal(32)); }
            if !(4..=9).contains(&t) { root.set_word(root.id_e(t), &GcWord::equal(32)); }
        }
        for t in [4, 5] { root.add_modular_difference(root.id_a(t), delta as u64); }
        for t in [4, 9] { root.add_modular_difference(root.id_e(t), delta as u64); }
        root.add_modular_difference(root.id_w(12), p.sigma0_small(delta as u64).wrapping_neg() & 0xffff_ffff);
        root.add_modular_difference(root.id_w(13), delta.wrapping_neg() as u64);
        let base = propagate(&mut root);
        if base.is_err() {
            println!("{}", json!({"label":"root", "delta":delta, "outcome":"contradiction"}));
            continue;
        }
        let clock = Instant::now();
        let mut tested = 0;
        let mut refuted = Vec::new();
        let mut incomplete = false;
        'bits: for word in ["W4", "W12", "W13", "A4", "A5", "E4", "E9"] {
            let id = root.word_id(word).unwrap();
            for bit in 0..32 {
                for x in [false, true] {
                    for y in [false, true] {
                        if !root.bit(id, bit).contains(x, y) { continue; }
                        if clock.elapsed().as_secs_f64() >= 60.0 { incomplete = true; break 'bits; }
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
        println!("{}", json!({"label":"root_literal_probe", "delta":delta, "root_census":root.bit_census(), "tested":tested, "refuted":refuted, "incomplete":incomplete, "seconds":clock.elapsed().as_secs_f64()}));
    }
}
