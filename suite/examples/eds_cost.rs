//! Timing harness for the structural EDS instrument (arm B of
//! `ecdlp-ideas/elliptic-net-performance-20261216/PROTOCOL.md`).
//!
//! It calls the public functions of `cryptanalysis::eds_residue` on a frozen
//! prime ladder and prints one JSON object per measurement to stdout. It
//! computes no research quantity of its own: every number it prints is either
//! a count the module returned, a wall-clock duration, or the ladder
//! parameter it was given.
//!
//! ```bash
//! cargo run --release --example eds_cost -- --primes 1009,2003,4001 --repeats 3
//! ```

use std::time::Instant;

use cryptanalysis_suite::cryptanalysis::eds_residue::{analyze, eds_sequence, find_toy_point};
use num_bigint::BigUint;

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 1;
    }
    true
}

fn arg(name: &str, default: &str) -> String {
    let args: Vec<String> = std::env::args().collect();
    for i in 0..args.len() {
        if args[i] == name && i + 1 < args.len() {
            return args[i + 1].clone();
        }
    }
    default.to_string()
}

fn main() {
    let primes: Vec<u64> = arg("--primes", "1009,2003,4001,8009,16001,32003")
        .split(',')
        .map(|s| s.trim().parse::<u64>().expect("prime list"))
        .collect();
    let repeats: usize = arg("--repeats", "3").parse().expect("repeats");
    let a_coeff: u64 = arg("--a", "1").parse().expect("a");
    let b_coeff: u64 = arg("--b", "1").parse().expect("b");
    let commit = arg("--commit", "");

    for &p_u in &primes {
        if !is_prime(p_u) {
            println!(
                "{{\"study\":\"elliptic-net-performance-20261216\",\"arm\":\"B\",\"p\":{p_u},\"error\":\"not prime\"}}"
            );
            continue;
        }
        let p = BigUint::from(p_u);
        let a = BigUint::from(a_coeff);
        let b = BigUint::from(b_coeff);

        // The point search is timed separately: it is setup, not analysis.
        let t0 = Instant::now();
        let found = find_toy_point(&p, &a, &b, 1, p_u / 2);
        let search_s = t0.elapsed().as_secs_f64();
        let (px, py, order) = match found {
            Some(t) => t,
            None => {
                println!(
                    "{{\"study\":\"elliptic-net-performance-20261216\",\"arm\":\"B\",\"p\":{p_u},\"error\":\"no point of order >= p/2 with y != 0\",\"point_search_s\":{search_s}}}"
                );
                continue;
            }
        };

        for rep in 0..repeats {
            let t1 = Instant::now();
            let r = analyze(&p, &a, &b, &px, &py);
            let analyze_s = t1.elapsed().as_secs_f64();

            let count = order as usize + 8;
            let t2 = Instant::now();
            let seq = eds_sequence(&p, &a, &b, &px, &py, count);
            let seq_s = t2.elapsed().as_secs_f64();

            println!(
                "{{\"study\":\"elliptic-net-performance-20261216\",\"arm\":\"B\",\"commit\":\"{commit}\",\
                 \"p\":{p_u},\"a\":{a_coeff},\"b\":{b_coeff},\"px\":\"{px}\",\"py\":\"{py}\",\
                 \"rep\":{rep},\"order\":{order},\"rank_of_apparition\":{rank},\
                 \"apparition_consistent\":{cons},\"mult_law_holds\":{law},\
                 \"period_w\":{pw},\"period_chi\":{pc},\
                 \"analyze_s\":{analyze_s},\"eds_terms\":{terms},\"eds_sequence_s\":{seq_s},\
                 \"point_search_s\":{search_s}}}",
                rank = r.rank_of_apparition,
                cons = r.apparition_consistent,
                law = r.mult_law_holds,
                pw = r.period_w,
                pc = r.period_chi,
                terms = seq.len(),
            );
        }
    }
}
