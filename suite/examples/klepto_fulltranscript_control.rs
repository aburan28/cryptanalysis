//! Synthetic augmented-session ECDSA control; accepts only a committed seed.

use cryptanalysis_suite::cryptanalysis::klepto_asa::run_augmented_control;
use sha2::{Digest, Sha256};
use std::{env, fs, process};

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 5 || args[1] != "--seed-file" || args[3] != "--out" {
        eprintln!("usage: klepto_fulltranscript_control --seed-file PATH --out PATH");
        process::exit(2);
    }
    let seed = fs::read(&args[2]).expect("read precommitted synthetic seed");
    let result = run_augmented_control(&seed).expect("augmented control failed");
    let mut bytes = serde_json::to_vec(&result).expect("serialize control output");
    bytes.push(b'\n');
    fs::write(&args[4], &bytes).expect("write raw synthetic output outside Git");
    println!("{}", hex::encode(Sha256::digest(&bytes)));
}
