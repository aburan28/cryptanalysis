//! Frozen local feasibility screen in research/sha2_sfs_local27_20261226/PROTOCOL.md.
//! Usage: sha2_sfs_local27 ARM SEED_U64 CONFLICT_BUDGET

use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    bytes_to_words, direct_collides,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::dense_lc::DELTA;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::Sha2Params;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::semi_free_start::{
    sfs_by_sat_path, verify, PathSatOptions,
};
use serde_json::json;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(
        args.len(),
        4,
        "usage: sha2_sfs_local27 ARM SEED_U64 CONFLICT_BUDGET"
    );
    let arm = args[1].as_str();
    let seed: u64 = args[2].parse().expect("seed_u64");
    let budget: u64 = args[3].parse().expect("conflict budget");
    assert!(budget > 0);
    let e_free: &[usize] = match arm {
        "A" => &[5, 9, 10],
        "B" => &[5, 6, 7, 9, 10],
        "C" => &[5, 6, 7, 8, 9, 10],
        _ => panic!("arm must be A, B, or C"),
    };
    let opts = PathSatOptions {
        support: vec![4, 12, 13],
        pinned_diffs: vec![(4, DELTA), (13, DELTA.wrapping_neg())],
        a_equal: (1..=14).filter(|t| ![5, 6].contains(t)).collect(),
        e_equal: (1..=14).filter(|t| !e_free.contains(t)).collect(),
        reg_values: vec![],
        conflict_budget: budget,
        seed,
    };
    let p = Sha2Params::sha256();
    let r = sfs_by_sat_path(14, &opts);
    let (ir, direct) = if let Some(c) = &r.collision {
        let h: [u64; 8] = bytes_to_words(&c.chaining, 32).try_into().unwrap();
        let m1: [u64; 16] = bytes_to_words(&c.m1, 32).try_into().unwrap();
        let m2: [u64; 16] = bytes_to_words(&c.m2, 32).try_into().unwrap();
        (
            Some(verify(&p, c)),
            Some(direct_collides(&p, 14, &h, &m1, &m2)),
        )
    } else {
        (None, None)
    };
    println!(
        "{}",
        json!({
            "study": "sha2-sfs-local27-20261226",
            "arm": arm,
            "seed": seed,
            "conflict_budget": budget,
            "status": format!("{:?}", r.status),
            "conflicts": r.conflicts,
            "seconds": r.seconds,
            "vars": r.vars,
            "clauses": r.clauses,
            "ir_at_14": ir,
            "direct_at_14": direct,
            "chaining": r.collision.as_ref().map(|c| hex::encode(&c.chaining)),
            "m1": r.collision.as_ref().map(|c| hex::encode(&c.m1)),
            "m2": r.collision.as_ref().map(|c| hex::encode(&c.m2)),
        })
    );
}
