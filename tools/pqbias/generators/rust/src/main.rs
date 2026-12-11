// Generator for the RustCrypto `ml-kem` and `ml-dsa` crates.
// Emits one JSON object per line: {source, alg, pk, priv, msg, sig} (hex).
// "priv" is the crate's default PKCS#8 export; the signature comes from the
// default `Signer::sign` path.
use ml_dsa::pkcs8::EncodePrivateKey as _;
use ml_dsa::signature::{Keypair, SignatureEncoding, Signer};
use ml_dsa::{MlDsa44, MlDsa65, MlDsa87, SigningKey};
use ml_kem::kem::Kem;
use ml_kem::{KeyExport, MlKem1024, MlKem512, MlKem768};

const SOURCE: &str = "rustcrypto-ml-kem0.3-ml-dsa0.1";

fn emit(alg: &str, pk: &[u8], sk: &[u8], msg: Option<&[u8]>, sig: Option<&[u8]>) {
    let mut s = format!(
        "{{\"source\":\"{}\",\"alg\":\"{}\",\"pk\":\"{}\",\"priv\":\"{}\"",
        SOURCE,
        alg,
        hex::encode(pk),
        hex::encode(sk)
    );
    if let (Some(m), Some(g)) = (msg, sig) {
        s.push_str(&format!(",\"msg\":\"{}\",\"sig\":\"{}\"", hex::encode(m), hex::encode(g)));
    }
    s.push('}');
    println!("{s}");
}

macro_rules! kem {
    ($p:ty, $alg:expr, $n:expr) => {
        for _ in 0..$n {
            let (dk, ek) = <$p>::generate_keypair();
            let der = dk.to_pkcs8_der().expect("pkcs8");
            emit($alg, ek.to_bytes().as_slice(), der.as_bytes(), None, None);
        }
    };
}

macro_rules! dsa {
    ($p:ty, $alg:expr, $n:expr) => {
        for _ in 0..$n {
            use ml_dsa::Generate;
            let sk = SigningKey::<$p>::generate();
            let mut msg = [0u8; 32];
            getrandom::fill(&mut msg).unwrap();
            let sig = sk.sign(&msg);
            let der = sk.to_pkcs8_der().expect("pkcs8");
            let vk = sk.verifying_key();
            emit($alg, vk.encode().as_slice(), der.as_bytes(), Some(&msg), Some(sig.to_bytes().as_ref()));
        }
    };
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let alg = args.get(1).map(String::as_str).unwrap_or("ML-KEM-768");
    let n: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(100);
    match alg {
        "ML-KEM-512" => kem!(MlKem512, alg, n),
        "ML-KEM-768" => kem!(MlKem768, alg, n),
        "ML-KEM-1024" => kem!(MlKem1024, alg, n),
        "ML-DSA-44" => dsa!(MlDsa44, alg, n),
        "ML-DSA-65" => dsa!(MlDsa65, alg, n),
        "ML-DSA-87" => dsa!(MlDsa87, alg, n),
        _ => {
            eprintln!("unsupported alg {alg}");
            std::process::exit(1)
        }
    }
}
