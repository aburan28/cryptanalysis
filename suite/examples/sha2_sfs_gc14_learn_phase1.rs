//! Carry-aware modular-difference probe for the {4,12,13} SHA-256 path.
//! Protocol: research/sha2_sfs_local27_20261226/GC14_LEARN_PHASE1_PROTOCOL.md.

use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    search, sfs_start, Chaining, DecisionOrder, SearchOptions,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::dense_lc::DELTA;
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
        eager_signs: false,
        phase1_nogood_cap: 512,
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
            "eager_signs": false,
            "phase1_nogood_cap": 512,
            "outcome": format!("{:?}", r.outcome),
            "exhausted": r.exhausted,
            "stats": {
                "decisions": r.stats.decisions,
                "contradictions": r.stats.contradictions,
                "restarts": r.stats.restarts,
                "phase_cross_restarts": r.stats.phase_cross_restarts,
                "probe_rounds": r.stats.probe_rounds,
                "probe_refutations": r.stats.probe_refutations,
                "phase1_nogoods": r.stats.phase1_nogoods,
                "phase1_nogood_hits": r.stats.phase1_nogood_hits,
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
                "d12": p.m2[12].wrapping_sub(p.m1[12]),
                "d13": p.m2[13].wrapping_sub(p.m1[13]),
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
    let mut target = sfs_start(&p, 14, &[4, 12, 13], &Chaining::Free);
    target.set_word(target.id_w(4), &GcWord::from_pair(0, DELTA as u64, 32));
    for t in 0..14 {
        if ![4, 5].contains(&t) {
            target.set_word(target.id_a(t), &GcWord::equal(32));
        }
        if !(4..=9).contains(&t) {
            target.set_word(target.id_e(t), &GcWord::equal(32));
        }
    }
    for t in [5, 9] {
        let id = if t == 5 {
            target.id_a(t)
        } else {
            target.id_e(t)
        };
        target.add_modular_difference(id, DELTA as u64);
    }
    for t in [12, 13] {
        target.add_modular_difference(target.id_w(t), DELTA.wrapping_neg() as u64);
    }
    run("target_14_learn_phase1", &target);
}
