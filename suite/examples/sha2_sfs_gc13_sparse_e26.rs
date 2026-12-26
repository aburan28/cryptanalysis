//! Carry-aware modular-difference probe for the shifted {3,11,12} SHA-256 path.
//! Protocol: research/sha2_sfs_local27_20261226/GC13_SPARSE_E26_PROTOCOL.md.

use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    propagate, search, sfs_start, Chaining, DecisionOrder, SearchOptions,
};
const DELTA: u32 = 1;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::{
    GcWord, Sha2Params,
};
use serde_json::json;

fn run(
    label: &str,
    start: &cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::Characteristic,
) {
    let opts = SearchOptions {
        seed: 1,
        max_decisions: 1_000_000,
        wall_seconds: 120.0,
        order: DecisionOrder::StepOrder,
        ..SearchOptions::default()
    };
    let r = search(start, &opts);
    let pair = r.pair.as_ref();
    let hex_words = |xs: &[u64]| xs.iter().map(|x| format!("{x:08x}")).collect::<String>();
    println!(
        "{}",
        json!({
            "schema": "sha2-sfs-gc14-probe/v1",
            "label": label,
            "seed": 1,
            "max_decisions": opts.max_decisions,
            "wall_seconds": opts.wall_seconds,
            "order": "StepOrder",
            "outcome": format!("{:?}", r.outcome),
            "exhausted": r.exhausted,
            "stats": {
                "decisions": r.stats.decisions,
                "contradictions": r.stats.contradictions,
                "restarts": r.stats.restarts,
                "phase_reached": r.stats.phase_reached,
                "phase_decisions": r.stats.phase_decisions,
                "propagations": r.stats.propagations,
                "seconds": r.stats.seconds,
            },
            "census": r.final_char.bit_census(),
            "final_characteristic": r.final_char.render(),
            "pair": pair.map(|p| json!({
                "chaining1": hex_words(&p.chaining1),
                "chaining2": hex_words(&p.chaining2),
                "m1": hex_words(&p.m1),
                "m2": hex_words(&p.m2),
                "d11": p.m2[11].wrapping_sub(p.m1[11]),
                "d12": p.m2[12].wrapping_sub(p.m1[12]),
                "satisfies_start": p.satisfies_start,
                "satisfies_final": p.satisfies_final,
                "direct_collision": p.direct_collision,
                "verified_ir_at_n": p.verified_ir_at_n,
            })),
        })
    );
}

fn main() {
    let p = Sha2Params::sha256();
    let control = sfs_start(&p, 9, &[0, 1, 2, 3, 8], &Chaining::Free);
    run("positive_9", &control);
    let mut target = sfs_start(&p, 13, &[3, 11, 12], &Chaining::Free);
    target.set_word(target.id_w(3), &GcWord::from_pair(0, DELTA as u64, 32));
    for t in 0..13 {
        if ![3, 4].contains(&t) {
            target.set_word(target.id_a(t), &GcWord::equal(32));
        }
        if !(3..=8).contains(&t) {
            target.set_word(target.id_e(t), &GcWord::equal(32));
        }
    }
    for t in [3, 4] {
        target.add_modular_difference(target.id_a(t), DELTA as u64);
    }
    for t in [3, 8] {
        target.add_modular_difference(target.id_e(t), DELTA as u64);
    }
    target.add_modular_difference(
        target.id_w(11),
        p.sigma0_small(DELTA as u64).wrapping_neg() & 0xffff_ffff,
    );
    target.add_modular_difference(target.id_w(12), DELTA.wrapping_neg() as u64);
    for t in [4, 5, 6] {
        target.set_word(target.id_e(t), &GcWord::equal(32));
    }
    target.add_modular_difference(target.id_e(7), 2);
    let mut root = target.clone();
    let root_result = propagate(&mut root);
    let consistent = root_result.is_ok();
    println!("{}", json!({
        "schema": "sha2-sfs-gc13-sparse-e26-root/v1",
        "label": "target_root",
        "consistent": consistent,
        "census": root.bit_census(),
        "contradiction": root_result.err().map(|c| format!("{c:?}")),
    }));
    if consistent {
        run("target_13_sparse_e26", &target);
    }
}
