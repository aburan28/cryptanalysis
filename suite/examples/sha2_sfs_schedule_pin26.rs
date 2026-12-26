//! Export the shifted 13-step SHA-256 SFS path as DIMACS plus input map.
//! The experiment protocol is in research/sha2_sfs_local27_20261226/SHIFT26_PROTOCOL.md.
//! Usage: sha2_sfs_schedule_pin26 OUTPUT_PREFIX

use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::cnf::{
    encode_sha256_trace, CnfBuilder,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::dense_lc::DELTA;
use serde_json::json;
use std::io::Write;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(
        args.len(),
        2,
        "usage: sha2_sfs_schedule_pin26 OUTPUT_PREFIX"
    );
    let prefix = &args[1];
    let mut b = CnfBuilder::new();
    let h: Vec<Vec<i32>> = (0..8).map(|_| b.fresh_vec(32)).collect();
    let m1: Vec<Vec<i32>> = (0..16)
        .map(|t| {
            if t == 3 {
                b.constant(0, 32)
            } else {
                b.fresh_vec(32)
            }
        })
        .collect();
    let mut m2 = m1.clone();
    let plus = b.constant(DELTA as u64, 32);
    let minus = b.constant(DELTA.wrapping_neg() as u64, 32);
    m2[3] = plus;
    m2[11] = b.add_word(&m1[11], &minus);
    m2[12] = b.add_word(&m1[12], &minus);
    let t1 = encode_sha256_trace(&mut b, 13, &h, &m1);
    let t2 = encode_sha256_trace(&mut b, 13, &h, &m2);
    for t in 1..=13 {
        if ![4, 5].contains(&t) {
            for i in 0..32 {
                b.assert_eq(t1.a_at(t)[i], t2.a_at(t)[i]);
            }
        }
        if ![4, 5, 6, 7, 8, 9].contains(&t) {
            for i in 0..32 {
                b.assert_eq(t1.e_at(t)[i], t2.e_at(t)[i]);
            }
        }
    }
    for t in 10..=13 {
        for i in 0..32 {
            b.assert_eq(t1.a_at(t)[i], t2.a_at(t)[i]);
            b.assert_eq(t1.e_at(t)[i], t2.e_at(t)[i]);
        }
    }
    let cnf_path = format!("{prefix}.cnf");
    let map_path = format!("{prefix}.map.json");
    let mut out = std::io::BufWriter::new(std::fs::File::create(&cnf_path).unwrap());
    writeln!(out, "p cnf {} {}", b.n_vars(), b.clauses.len()).unwrap();
    for clause in &b.clauses {
        for lit in clause {
            write!(out, "{lit} ").unwrap();
        }
        writeln!(out, "0").unwrap();
    }
    out.flush().unwrap();
    let map = json!({
        "schema": "sha2-sfs-schedule-pin26-map/v1",
        "steps_encoded": 13,
        "support": [3, 11, 12],
        "m1_word3": 0,
        "d3": DELTA,
        "d11": DELTA.wrapping_neg(),
        "d12": DELTA.wrapping_neg(),
        "free_a_steps": [4, 5],
        "free_e_steps": [4, 5, 6, 7, 8, 9],
        "n_vars": b.n_vars(),
        "n_clauses": b.clauses.len(),
        "h_lits": h,
        "m1_lits": m1,
        "m2_lits": m2,
    });
    std::fs::write(&map_path, serde_json::to_vec_pretty(&map).unwrap()).unwrap();
    println!(
        "{cnf_path} {map_path} vars={} clauses={}",
        b.n_vars(),
        b.clauses.len()
    );
}
