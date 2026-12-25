//! Emit one fixed StdRng stream block from a public synthetic seed digest.

use rand::{rngs::StdRng, RngCore, SeedableRng};
use std::env;

fn nibble(byte: u8) -> u8 {
    match byte {
        b'0'..=b'9' => byte - b'0',
        b'a'..=b'f' => byte - b'a' + 10,
        _ => panic!("lowercase hex required"),
    }
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert!(args.len() == 3 && args[1] == "--stream-seed-hex");
    let encoded = args[2].as_bytes();
    assert_eq!(encoded.len(), 64);
    let mut seed = [0u8; 32];
    for index in 0..32 {
        seed[index] = (nibble(encoded[2 * index]) << 4) | nibble(encoded[2 * index + 1]);
    }
    let mut rng = StdRng::from_seed(seed);
    let mut output = [0u8; 32];
    rng.fill_bytes(&mut output);
    for byte in output {
        print!("{byte:02x}");
    }
    println!();
}
