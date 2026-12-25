//! Cross-backend replay of a public synthetic secp1024k1-B practice target.

use cryptanalysis_suite::ecc::curve::CurveParams;
use cryptanalysis_suite::ecc::field::FieldElement;
use cryptanalysis_suite::ecc::point::Point;
use num_bigint::BigUint;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use sha3::digest::{ExtendableOutput, Update, XofReader};
use sha3::Shake256;
use std::{env, fs};

const SOURCE: &str = include_str!("../src/cryptanalysis/klepto_asa/secp1024_tuple.rs");
const SOURCE_SHA256: &str = "a6c6ed92da7b5e70e2a990c7cd3a817965724d72c8c7bc6fae234db0aca5cc14";
const CHALLENGE_SHA256: &str = "df723a4dd6244154911b68b652b39f3199430f809e11cefae3341bbfbf5803a9";
const SEED_HEX: &str = "7c1959448d50d974e9fb8753e7e258a6518c778cc19e927a123b22357a88ff82";
const TARGET_X_HEX: &str = "90029a5d1cb91b0a833ec22972c12cdf67990bda20879500d32bb82dc536103d8a56970c39992583db669ffa6cc388aa124bf063f86f0db34f5cb9c44b9255b727def7c5a9726cf26eb93ca843778394029dada45e9b646e550ff4fdef2b50f3c1fb5e8b36c373783feeb91d27a31fd55a66f9e267bc0dee81e8777d1c625469";
const DOMAIN: &[u8] = b"paper-secp1024-b7-coordinate-target-v1|";

fn source_hex(name: &str) -> BigUint {
    let prefix = format!("const {name}: &str = \"");
    let line = SOURCE
        .lines()
        .find(|line| line.starts_with(&prefix))
        .expect("tuple constant");
    let value = line
        .strip_prefix(&prefix)
        .unwrap()
        .split('"')
        .next()
        .unwrap();
    BigUint::parse_bytes(value.as_bytes(), 16).expect("tuple hex")
}

fn point(curve: &CurveParams, x: BigUint, y: BigUint) -> Point {
    Point::Affine {
        x: FieldElement::new(x, curve.p.clone()),
        y: FieldElement::new(y, curve.p.clone()),
    }
}

fn replay(seed: &[u8], p: &BigUint) -> (BigUint, BigUint, u64) {
    let source_digest = hex::decode(SOURCE_SHA256).expect("source digest");
    for counter in 0u64..10_000 {
        let mut input = Vec::with_capacity(DOMAIN.len() + source_digest.len() + seed.len() + 8);
        input.extend_from_slice(DOMAIN);
        input.extend_from_slice(&source_digest);
        input.extend_from_slice(seed);
        input.extend_from_slice(&counter.to_be_bytes());
        let mut hasher = Shake256::default();
        hasher.update(&input);
        let mut digest = [0u8; 128];
        hasher.finalize_xof().read(&mut digest);
        let x = BigUint::from_bytes_be(&digest);
        if &x >= p {
            continue;
        }
        let rhs = (x.modpow(&BigUint::from(3u8), p) + BigUint::from(7u8)) % p;
        let y = rhs.modpow(&((p + BigUint::from(1u8)) >> 2usize), p);
        if (&y * &y) % p != rhs {
            continue;
        }
        let negative_y = p - &y;
        return (x, if y <= negative_y { y } else { negative_y }, counter);
    }
    panic!("target draw cap reached")
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert!(
        args.len() == 3 && args[1] == "--challenge",
        "usage: verifier --challenge PATH"
    );
    assert_eq!(
        hex::encode(Sha256::digest(SOURCE.as_bytes())),
        SOURCE_SHA256
    );
    let raw = fs::read(&args[2]).expect("read frozen challenge");
    assert_eq!(hex::encode(Sha256::digest(&raw)), CHALLENGE_SHA256);
    let record: Value = serde_json::from_slice(&raw).expect("challenge JSON");
    assert_eq!(record["schema"], "paper-secp1024-b7-coordinate-target-v1");
    assert_eq!(record["tuple_source_sha256"], SOURCE_SHA256);
    assert_eq!(record["public_seed_hex"], SEED_HEX);
    assert_eq!(record["target_x_hex"], TARGET_X_HEX);

    let p = source_hex("P_HEX");
    let n = source_hex("N_HEX");
    let curve = CurveParams {
        name: "paper-secp1024k1-B7-practice",
        p: p.clone(),
        a: BigUint::from(0u8),
        b: BigUint::from(7u8),
        gx: source_hex("GX_HEX"),
        gy: source_hex("GY_HEX"),
        n: n.clone(),
        h: 1,
    };
    let seed = hex::decode(SEED_HEX).expect("seed hex");
    assert_eq!(seed.len(), 32);
    let (x, y, counter) = replay(&seed, &p);
    assert_eq!(counter, 1);
    assert_eq!(record["counter"], counter);
    assert_eq!(format!("{x:0256x}"), TARGET_X_HEX);
    let q = point(&curve, x.clone(), y.clone());
    let minus_q = point(&curve, x, (&p - &y) % &p);
    assert!(curve.is_on_curve(&q) && curve.is_on_curve(&minus_q));
    assert_eq!(q.scalar_mul(&n, &curve.a_fe()), Point::Infinity);
    assert_eq!(minus_q.scalar_mul(&n, &curve.a_fe()), Point::Infinity);
    assert_eq!(
        curve.generator().scalar_mul(&n, &curve.a_fe()),
        Point::Infinity
    );
    println!(
        "{}",
        json!({
            "challenge_sha256": CHALLENGE_SHA256,
            "tuple_source_sha256": SOURCE_SHA256,
            "counter": counter,
            "target_x_match": true,
            "both_signs_on_curve": true,
            "both_signs_order_check": true,
            "generator_order_check": true,
        })
    );
}
