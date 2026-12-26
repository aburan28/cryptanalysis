//! Public-coordinate regularized quotient control.
//!
//! `cargo run --release --example zhang_binary_net -- --curve ecc2k130`
//! evaluates the full-width zero `(r,0)`.  Use `--a` and `--b` for other
//! signed indices.  No discrete logarithm is read or recovered.

use clap::Parser;
use cryptanalysis_suite::cryptanalysis::ecc2k130_index_calculus;
use cryptanalysis_suite::cryptanalysis::zhang_binary_net::BinaryNet2;
use cryptanalysis_suite::ecc::certicom;
use num_bigint::{BigInt, BigUint, Sign};

#[derive(Parser, Debug)]
#[command(name = "zhang-binary-net")]
struct Cli {
    /// `ecc2k130` or `ecc2-131`.
    #[arg(long, default_value = "ecc2k130")]
    curve: String,
    /// First signed index coordinate; defaults to the subgroup order r.
    #[arg(long)]
    a: Option<String>,
    /// Second signed index coordinate.
    #[arg(long, default_value = "0")]
    b: String,
}

fn main() {
    let cli = Cli::parse();
    let (curve, q) = match cli.curve.to_ascii_lowercase().as_str() {
        "ecc2k130" => {
            let kc = ecc2k130_index_calculus::curve().expect("ECC2K-130 profile");
            let q = ecc2k130_index_calculus::target(&kc).expect("ECC2K-130 target");
            (kc.curve, q)
        }
        "ecc2-131" | "ecc2-130" => {
            certicom::binary_challenge("ECC2-131").expect("ECC2-131 profile")
        }
        _ => panic!("curve must be ecc2k130 or ecc2-131"),
    };
    let r = curve.order.clone();
    let parse = |value: &str| {
        let negative = value.starts_with('-');
        let digits = value.strip_prefix('-').unwrap_or(value);
        let magnitude = BigUint::parse_bytes(digits.as_bytes(), 10).expect("decimal index");
        BigInt::from_biguint(if negative { Sign::Minus } else { Sign::Plus }, magnitude)
    };
    let a = cli
        .a
        .as_deref()
        .map(parse)
        .unwrap_or_else(|| BigInt::from_biguint(Sign::Plus, r.clone()));
    let b = parse(&cli.b);
    let mut net = BinaryNet2::new(&curve, curve.generator.clone(), q, r).expect("valid net");
    let regular = net.regularized(&a, &b);
    let relation = net.relation_x(&a, &b);
    let omega = net.omega(&a, &b);
    println!("curve={} a={} b={}", cli.curve, a, b);
    println!("W_v=0x{:x}", regular.w.to_biguint());
    println!("W_(v+e)=0x{:x}", regular.w_plus.to_biguint());
    println!("W_(v-e)=0x{:x}", regular.w_minus.to_biguint());
    println!("X_v=0x{:x}", regular.x.to_biguint());
    println!("Omega=0x{:x}", omega.to_biguint());
    println!("relation={}", relation.is_none());
    if relation.is_none() {
        assert!(regular.w.is_zero());
        assert!(!regular.x.is_zero());
        assert!(!omega.is_zero());
    } else {
        assert!(!regular.w.is_zero());
        assert!(omega.is_zero());
    }
}
