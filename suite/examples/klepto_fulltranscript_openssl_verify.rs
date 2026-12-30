//! Independently check frozen synthetic ECDSA signatures with OpenSSL.

use serde_json::Value;
use sha2::{Digest, Sha256};
use std::{env, fs, path::Path, process::Command};

const OUTPUT_ROOT: &str = "3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a";

fn der_integer(bytes: &[u8]) -> Vec<u8> {
    let first = bytes
        .iter()
        .position(|byte| *byte != 0)
        .unwrap_or(bytes.len() - 1);
    let mut value = bytes[first..].to_vec();
    if value[0] & 0x80 != 0 {
        value.insert(0, 0);
    }
    let mut encoded = vec![0x02, value.len() as u8];
    encoded.extend_from_slice(&value);
    encoded
}

fn der_signature(r: &[u8], s: &[u8]) -> Vec<u8> {
    let first = der_integer(r);
    let second = der_integer(s);
    let mut encoded = vec![0x30, (first.len() + second.len()) as u8];
    encoded.extend_from_slice(&first);
    encoded.extend_from_slice(&second);
    encoded
}

fn verify(pub_der: &Path, message: &Path, signature: &Path) -> bool {
    Command::new("openssl")
        .arg("dgst")
        .arg("-sha256")
        .arg("-keyform")
        .arg("DER")
        .arg("-verify")
        .arg(pub_der)
        .arg("-signature")
        .arg(signature)
        .arg(message)
        .output()
        .expect("launch OpenSSL")
        .status
        .success()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    assert!(
        args.len() == 3 && args[1] == "--raw",
        "usage: verifier --raw PATH"
    );
    let raw = fs::read(&args[2]).expect("read frozen raw output");
    assert_eq!(hex::encode(Sha256::digest(&raw)), OUTPUT_ROOT);
    let data: Value = serde_json::from_slice(&raw).expect("parse frozen output");
    assert_eq!(data["schema"], "synthetic-fulltranscript-output-v1");
    let message =
        hex::decode(data["message_hex"].as_str().expect("message hex")).expect("decode message");
    let public = hex::decode(
        data["signing_public_sec1"]
            .as_str()
            .expect("uncompressed SEC1 public key"),
    )
    .expect("decode public key");
    assert_eq!(public.len(), 65);
    assert_eq!(public[0], 4);
    // SubjectPublicKeyInfo: id-ecPublicKey + secp256k1 OID, then SEC1 point.
    let mut public_der = hex::decode("3056301006072a8648ce3d020106052b8104000a034200")
        .expect("constant SPKI prefix");
    public_der.extend_from_slice(&public);
    let directory = env::temp_dir().join(format!("klepto-openssl-{}", std::process::id()));
    fs::create_dir(&directory).expect("create unique temporary verifier directory");
    let pub_path = directory.join("public.der");
    let message_path = directory.join("message.bin");
    let sig_path = directory.join("signature.der");
    fs::write(&pub_path, public_der).expect("write SPKI");
    fs::write(&message_path, message).expect("write message");
    let mut checked = 0usize;
    for arm in ["honest", "candidate"] {
        let signatures = data[arm]["signatures"].as_array().expect("signature array");
        assert_eq!(signatures.len(), 150);
        for (index, signature) in signatures.iter().enumerate() {
            let r = hex::decode(signature["r"].as_str().expect("r hex")).expect("decode r");
            let s = hex::decode(signature["s"].as_str().expect("s hex")).expect("decode s");
            assert_eq!(r.len(), 32);
            assert_eq!(s.len(), 32);
            let encoded = der_signature(&r, &s);
            fs::write(&sig_path, &encoded).expect("write DER signature");
            assert!(
                verify(&pub_path, &message_path, &sig_path),
                "{arm} signature {index}"
            );
            if checked == 0 {
                let mut corrupted = encoded;
                *corrupted.last_mut().expect("nonempty DER") ^= 1;
                fs::write(&sig_path, corrupted).expect("write negative control");
                assert!(!verify(&pub_path, &message_path, &sig_path));
            }
            checked += 1;
        }
    }
    fs::remove_dir_all(directory).expect("remove temporary verifier files");
    let version = Command::new("openssl")
        .arg("version")
        .output()
        .expect("query OpenSSL version");
    println!("{}", String::from_utf8_lossy(&version.stdout).trim());
    println!("verified={checked} negative_control=rejected root={OUTPUT_ROOT}");
}
