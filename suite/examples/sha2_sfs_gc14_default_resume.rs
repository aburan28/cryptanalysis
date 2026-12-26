//! Resume a frozen carry-aware SHA-256 characteristic branch.
//! Protocol: research/sha2_sfs_local27_20261226/GC14_DEFAULT_RESUME_PROTOCOL.md.

use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    search, sfs_start, Chaining, Characteristic, DecisionOrder, SearchOptions,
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
        order: DecisionOrder::Default,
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
            "order": "Default",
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
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(), 2, "usage: sha2_sfs_gc14_resume START_FILE");
    let p = Sha2Params::sha256();
    let control = sfs_start(&p, 9, &[0, 1, 2, 3, 8], &Chaining::Free);
    run("positive_9", &control);
    let input = std::fs::read_to_string(&args[1]).unwrap();
    let target = Characteristic::parse(&p, &input).unwrap();
    assert_eq!(target.steps(), 14);
    assert_eq!(target.bit_census(), (16, 1, 1367, 216));
    assert_eq!(
        target.word(target.id_w(4)),
        GcWord::from_pair(0, DELTA as u64, 32)
    );
    for name in ["A5", "E9", "W12", "W13"] {
        assert!(target.render().contains(&format!("moddiff {name} ")));
    }
    run("target_14_default_resume", &target);
}
