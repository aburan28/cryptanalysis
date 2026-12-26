//! Export the 8-round register core of the schedule-pinned SHA-256 SFS path.
//! Protocol: research/sha2_sfs_local27_20261226/REGISTER27_PROTOCOL.md.
//! Usage: sha2_sfs_register27 OUTPUT_PREFIX

use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::cnf::{CnfBuilder, FALSE, TRUE};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::dense_lc::DELTA;
use serde_json::json;
use std::io::Write;

type Word = Vec<i32>;
type State = Vec<Word>;

// FIPS 180-4 SHA-256 round constants for steps 4 through 11.
const K: [u32; 8] = [
    0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3,
];

fn rotr(x: &[i32], n: usize) -> Word {
    (0..32).map(|i| x[(i + n) % 32]).collect()
}

fn sigma(b: &mut CnfBuilder, x: &[i32], n: [usize; 3]) -> Word {
    let a = rotr(x, n[0]);
    let c = rotr(x, n[1]);
    let d = rotr(x, n[2]);
    let ac = b.xor_word(&a, &c);
    b.xor_word(&ac, &d)
}

fn ch_word(b: &mut CnfBuilder, e: &[i32], f: &[i32], g: &[i32]) -> Word {
    (0..32).map(|i| b.mux(e[i], f[i], g[i])).collect()
}

fn round(b: &mut CnfBuilder, s: &State, w: &[i32], k: u32) -> State {
    let s1 = sigma(b, &s[4], [6, 11, 25]);
    let ch = ch_word(b, &s[4], &s[5], &s[6]);
    let kc = b.constant(k as u64, 32);
    let t1 = b.add_word(&s[7], &s1);
    let t1 = b.add_word(&t1, &ch);
    let t1 = b.add_word(&t1, &kc);
    let t1 = b.add_word(&t1, w);
    let s0 = sigma(b, &s[0], [2, 13, 22]);
    let maj: Word = (0..32).map(|i| b.maj(s[0][i], s[1][i], s[2][i])).collect();
    let t2 = b.add_word(&s0, &maj);
    let a = b.add_word(&t1, &t2);
    let e = b.add_word(&s[3], &t1);
    vec![
        a,
        s[0].clone(),
        s[1].clone(),
        s[2].clone(),
        e,
        s[4].clone(),
        s[5].clone(),
        s[6].clone(),
    ]
}

fn trace(b: &mut CnfBuilder, start: &State, m: &[Word]) -> Vec<State> {
    let mut states = vec![start.clone()];
    for (j, &k) in K.iter().enumerate() {
        let next = round(b, states.last().unwrap(), &m[j + 4], k);
        states.push(next);
    }
    states
}

fn selftest_rounds() {
    // Independently computed with the standalone FIPS SHA-256 checker from
    // the standard IV and an all-zero message block, after steps 4 and 12.
    let before: [u64; 8] = [
        0x0a24b1aa, 0xf3dd6c3f, 0x7ad96290, 0xfc08884d, 0x909cf5c9, 0xc57b68fb, 0x9df1b216,
        0x98c7e2a2,
    ];
    let after: [u64; 8] = [
        0xc0dee80e, 0xb8b7c158, 0x87dd269e, 0x258e85ba, 0x7d9b9b1d, 0x65aff72f, 0x3e9d0be7,
        0x839d20bc,
    ];
    let mut b = CnfBuilder::new();
    let mut state: State = before.iter().map(|&x| b.constant(x, 32)).collect();
    let zero = b.constant(0, 32);
    for &k in &K {
        state = round(&mut b, &state, &zero, k);
    }
    for (word, &expected) in state.iter().zip(&after) {
        for (i, &lit) in word.iter().enumerate() {
            assert_eq!(
                lit,
                if (expected >> i) & 1 == 1 {
                    TRUE
                } else {
                    FALSE
                }
            );
        }
    }
}

fn main() {
    selftest_rounds();
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(), 2, "usage: sha2_sfs_register27 OUTPUT_PREFIX");
    let prefix = &args[1];
    let mut b = CnfBuilder::new();
    let start: State = (0..8).map(|_| b.fresh_vec(32)).collect();
    let m1: Vec<Word> = (0..16)
        .map(|t| {
            if t <= 4 || t >= 12 {
                b.constant(0, 32)
            } else {
                b.fresh_vec(32)
            }
        })
        .collect();
    let mut m2 = m1.clone();
    let minus = b.constant(DELTA.wrapping_neg() as u64, 32);
    m2[4] = b.constant(DELTA as u64, 32);
    m2[12] = minus.clone();
    m2[13] = minus;
    let t1 = trace(&mut b, &start, &m1);
    let t2 = trace(&mut b, &start, &m2);
    for j in 1..=8 {
        if ![1, 2].contains(&j) {
            for i in 0..32 {
                b.assert_eq(t1[j][0][i], t2[j][0][i]);
            }
        }
        if j >= 7 {
            for i in 0..32 {
                b.assert_eq(t1[j][4][i], t2[j][4][i]);
            }
        }
    }
    // T1 at step 12 is equal iff E8' + Ch(E11', E10', E9')
    // equals E8 + Ch(E11, E10, E9) + delta (mod 2^32).
    let ch1 = ch_word(&mut b, &t1[8][4], &t1[7][4], &t1[6][4]);
    let ch2 = ch_word(&mut b, &t2[8][4], &t2[7][4], &t2[6][4]);
    let lhs = b.add_word(&t2[5][4], &ch2);
    let rhs = b.add_word(&t1[5][4], &ch1);
    let plus = b.constant(DELTA as u64, 32);
    let rhs = b.add_word(&rhs, &plus);
    for i in 0..32 {
        b.assert_eq(lhs[i], rhs[i]);
    }
    for r in 0..8 {
        for i in 0..32 {
            if ![6, 7].contains(&r) {
                b.assert_eq(t1[8][r][i], t2[8][r][i]);
            }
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
        "schema": "sha2-sfs-register27-map/v1",
        "steps_encoded": [4, 12],
        "k": K,
        "support": [4, 12, 13],
        "m1_word4": 0,
        "d4": DELTA,
        "d12": DELTA.wrapping_neg(),
        "d13": DELTA.wrapping_neg(),
        "n_vars": b.n_vars(),
        "n_clauses": b.clauses.len(),
        "start_state_lits": start,
        "m1_lits": m1,
        "m2_lits": m2,
        "constant_false_lit": FALSE,
    });
    std::fs::write(&map_path, serde_json::to_vec_pretty(&map).unwrap()).unwrap();
    println!(
        "{cnf_path} {map_path} vars={} clauses={}",
        b.n_vars(),
        b.clauses.len()
    );
}
