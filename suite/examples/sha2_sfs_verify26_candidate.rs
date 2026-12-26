//! Direct and symbolic-IR verification of a 26-step SHA-256 SFS candidate.
//! Protocol: research/sha2_sfs_local27_20261226/VERIFY26_PROTOCOL.md.
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    bytes_to_words, direct_collides,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::Sha2Params;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::semi_free_start::{verify, SfsCollision};
use serde_json::{json, Value};

fn hex_bytes(s: &str) -> Vec<u8> {
    assert_eq!(s.len() % 2, 0);
    (0..s.len()).step_by(2).map(|i| u8::from_str_radix(&s[i..i+2], 16).unwrap()).collect()
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 2);
    let data = std::fs::read_to_string(&args[1]).unwrap();
    let row: Value = serde_json::from_str(data.lines().last().unwrap()).unwrap();
    assert_eq!(row["label"], "target_13_e45_equal");
    assert_eq!(row["outcome"], "Pair");
    let pair = &row["pair"];
    let chaining = hex_bytes(pair["chaining1"].as_str().unwrap());
    let chaining2 = hex_bytes(pair["chaining2"].as_str().unwrap());
    let m1 = hex_bytes(pair["m1"].as_str().unwrap());
    let m2 = hex_bytes(pair["m2"].as_str().unwrap());
    let h: [u64; 8] = bytes_to_words(&chaining, 32).try_into().unwrap();
    let u: [u64; 16] = bytes_to_words(&m1, 32).try_into().unwrap();
    let v: [u64; 16] = bytes_to_words(&m2, 32).try_into().unwrap();
    let p = Sha2Params::sha256();
    let support: Vec<_> = (0..16).filter(|&t| u[t] != v[t]).collect();
    let mut checks = Vec::new();
    for n in [13, 26, 27] {
        let c = SfsCollision { steps: n, chaining: chaining.clone(), m1: m1.clone(), m2: m2.clone(), method: "candidate verification" };
        checks.push((n, direct_collides(&p, n, &h, &u, &v), verify(&p, &c)));
    }
    let w1 = p.expand(&u, 27);
    let w2 = p.expand(&v, 27);
    let all_pass = chaining == chaining2 && support == [3, 11, 12]
        && u[3] == 0 && v[3] == 1
        && (v[11].wrapping_sub(u[11]) & 0xffff_ffff) == 0xfdff_c000
        && (v[12].wrapping_sub(u[12]) & 0xffff_ffff) == 0xffff_ffff
        && (13..26).all(|t| w1[t] == w2[t]) && w1[26] != w2[26]
        && checks == [(13, true, true), (26, true, true), (27, false, false)];
    println!("{}", json!({"schema":"sha256-sfs-26-crate-verification/v1", "all_pass":all_pass,
        "shared_chaining":chaining == chaining2, "support":support, "checks":checks,
        "schedule_equal_13_25":(13..26).all(|t| w1[t] == w2[t]), "schedule_diff_26":w1[26] != w2[26]}));
    assert!(all_pass);
}
