// eccbias key generator for RustCrypto (p256, k256) and dalek (ed25519, x25519): one JSON record per key,
// eccbias program format. ECDSA uses the crates' default signer: RFC 6979 deterministic nonces
// (k256 additionally normalises s to the low half).
//   eccbias-gen <curve> <count> [message hex ...]      eccbias-gen version
use rand_core::OsRng;
use p256::elliptic_curve::sec1::ToEncodedPoint;

fn hex(b: &[u8]) -> String { b.iter().map(|x| format!("{:02x}", x)).collect() }
fn unhex(h: &str) -> Vec<u8> { (0..h.len() / 2).map(|i| u8::from_str_radix(&h[2 * i..2 * i + 2], 16).unwrap()).collect() }

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args[1] == "version" {
        println!("p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1");
        return;
    }
    let curve = args[1].as_str();
    let count: usize = args[2].parse().unwrap();
    let msgs: Vec<Vec<u8>> = args[3..].iter().map(|h| unhex(h)).collect();
    for _ in 0..count {
        let line = match curve {
            "P-256" => {
                use p256::ecdsa::{signature::Signer, Signature, SigningKey};
                use p256::pkcs8::EncodePrivateKey;
                let sk = p256::SecretKey::random(&mut OsRng);
                let pt = sk.public_key().to_encoded_point(false);
                let signer = SigningKey::from(&sk);
                let sigs: Vec<String> = msgs.iter().map(|m| { let s: Signature = signer.sign(m); format!("\"{}\"", hex(s.to_der().as_bytes())) }).collect();
                format!("{{\"d\":\"{}\",\"x\":\"{}\",\"y\":\"{}\",\"pkcs8\":\"{}\",\"sigs\":[{}]}}",
                        hex(&sk.to_bytes()), hex(pt.x().unwrap()), hex(pt.y().unwrap()),
                        hex(sk.to_pkcs8_der().unwrap().as_bytes()), sigs.join(","))
            }
            "secp256k1" => {
                use k256::ecdsa::{signature::Signer, Signature, SigningKey};
                use k256::pkcs8::EncodePrivateKey;
                let sk = k256::SecretKey::random(&mut OsRng);
                let pt = sk.public_key().to_encoded_point(false);
                let signer = SigningKey::from(&sk);
                let sigs: Vec<String> = msgs.iter().map(|m| { let s: Signature = signer.sign(m); format!("\"{}\"", hex(s.to_der().as_bytes())) }).collect();
                format!("{{\"d\":\"{}\",\"x\":\"{}\",\"y\":\"{}\",\"pkcs8\":\"{}\",\"sigs\":[{}]}}",
                        hex(&sk.to_bytes()), hex(pt.x().unwrap()), hex(pt.y().unwrap()),
                        hex(sk.to_pkcs8_der().unwrap().as_bytes()), sigs.join(","))
            }
            "X25519" => {
                let sk = x25519_dalek::StaticSecret::random_from_rng(OsRng);
                let pk = x25519_dalek::PublicKey::from(&sk);
                format!("{{\"d\":\"{}\",\"pub\":\"{}\"}}", hex(&sk.to_bytes()), hex(pk.as_bytes()))
            }
            "Ed25519" => {
                let sk = ed25519_dalek::SigningKey::generate(&mut OsRng);
                format!("{{\"d\":\"{}\",\"pub\":\"{}\"}}", hex(&sk.to_bytes()), hex(sk.verifying_key().as_bytes()))
            }
            _ => panic!("unsupported curve {}", curve),
        };
        println!("{}", line);
    }
}
