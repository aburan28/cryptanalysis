#![forbid(unsafe_code)]

pub mod arith;
pub mod ec;
pub mod pairing;
pub mod panels;
pub mod rho;
pub mod sha256;
pub mod stats;
pub mod vrf;

#[cfg(test)]
mod tests {
    use crate::arith::{Fp2, SplitMix64};
    use crate::ec::{generate_prime_order_curve, generate_supersingular_k2_curve, Point};
    use crate::pairing::{modified_tate_pairing_k2, pairing_ddh_verify};
    use crate::rho::pollard_rho_neg_w16;
    use crate::sha256::sha256;
    use crate::stats::eval_channel;
    use crate::vrf::{
        ecvrf_hvzk_simulate, ecvrf_prove, ecvrf_verify, ecvrf_verify_with_ro,
        extract_sk_nonce_reuse, hash_to_curve, ProgrammedRo,
    };

    fn hex(bytes: &[u8; 32]) -> String {
        let mut s = String::with_capacity(64);
        for b in bytes {
            use std::fmt::Write;
            write!(s, "{b:02x}").unwrap();
        }
        s
    }

    #[test]
    fn test_sha256_nist_vectors() {
        assert_eq!(
            hex(&sha256(b"")),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            hex(&sha256(b"abc")),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        assert_eq!(
            hex(&sha256(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq")),
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
        );
    }

    #[test]
    fn test_ecvrf_prove_verify_tamper_uniqueness() {
        let mut rng = SplitMix64::new(107301);
        let curve = generate_prime_order_curve(14, 12, &mut rng);
        assert!(curve.has_no_small_embedding_degree(12));
        let sk = rng.gen_scalar(curve.n);
        let pk = curve.mul(sk, curve.g);
        let p1 = ecvrf_prove(&curve, sk, pk, b"hello-vrf", None);
        assert!(ecvrf_verify(&curve, pk, b"hello-vrf", &p1));
        assert!(!ecvrf_verify(&curve, pk, b"other-msg", &p1));
        let p2 = ecvrf_prove(&curve, sk, pk, b"hello-vrf", Some(rng.gen_scalar(curve.n)));
        assert!(ecvrf_verify(&curve, pk, b"hello-vrf", &p2));
        assert_eq!(p1.gamma, p2.gamma);
        assert_eq!(p1.beta, p2.beta);

        let mut bad = p1.clone();
        bad.gamma = curve.add(p1.gamma, curve.g);
        assert!(!ecvrf_verify(&curve, pk, b"hello-vrf", &bad));
    }

    #[test]
    fn test_k2_modified_tate_pairing_bilinearity_and_ddh() {
        let mut rng = SplitMix64::new(107302);
        let curve = generate_supersingular_k2_curve(14, &mut rng, &[]);
        assert_eq!(curve.embedding_degree(), 2);
        let (e_gg, _) = modified_tate_pairing_k2(&curve, curve.g, curve.g);
        assert_ne!(e_gg, Fp2::ONE);
        let mut fm = 0;
        assert_eq!(e_gg.pow(curve.n, curve.p, &mut fm), Fp2::ONE);

        let a = rng.gen_scalar(curve.n);
        let b = rng.gen_scalar(curve.n);
        let pa = curve.mul(a, curve.g);
        let pb = curve.mul(b, curve.g);
        let (e_ab, _) = modified_tate_pairing_k2(&curve, pa, pb);
        let ab = ((a as u128 * b as u128) % (curve.n as u128)) as u64;
        assert_eq!(e_ab, e_gg.pow(ab, curve.p, &mut fm));

        let sk = rng.gen_scalar(curve.n);
        let pk = curve.mul(sk, curve.g);
        let h = hash_to_curve(&curve, pk, b"k2-ddh-test");
        let gamma = curve.mul(sk, h);
        assert!(pairing_ddh_verify(&curve, pk, h, gamma).0);
        let fake = curve.add(gamma, curve.g);
        assert_ne!(fake, Point::Inf);
        assert!(!pairing_ddh_verify(&curve, pk, h, fake).0);
    }

    #[test]
    fn test_nonce_reuse_extraction() {
        let mut rng = SplitMix64::new(107303);
        let curve = generate_prime_order_curve(15, 0, &mut rng);
        let sk = rng.gen_scalar(curve.n);
        let pk = curve.mul(sk, curve.g);
        let r = rng.gen_scalar(curve.n);
        let p1 = ecvrf_prove(&curve, sk, pk, b"msg-one", Some(r));
        let p2 = ecvrf_prove(&curve, sk, pk, b"msg-two", Some(r));
        assert_ne!(p1.c, p2.c);
        let sk_rec = extract_sk_nonce_reuse(curve.n, p1.c, p1.s, p2.c, p2.s).unwrap();
        assert_eq!(sk_rec, sk);
        assert_eq!(curve.mul(sk_rec, curve.g), pk);
    }

    #[test]
    fn test_hvzk_simulator_and_pollard_rho() {
        let mut rng = SplitMix64::new(107304);
        let curve = generate_prime_order_curve(14, 12, &mut rng);
        let sk = rng.gen_scalar(curve.n);
        let pk = curve.mul(sk, curve.g);
        let h = hash_to_curve(&curve, pk, b"hvzk-test");
        let gamma = curve.mul(sk, h);
        let mut ro = ProgrammedRo::default();
        let sim = ecvrf_hvzk_simulate(&curve, pk, h, gamma, &mut rng, &mut ro);
        assert!(ecvrf_verify_with_ro(&curve, pk, h, &sim, &ro));

        let rho = pollard_rho_neg_w16(&curve, pk, &mut rng);
        assert!(rho.verified);
        assert_eq!(rho.sk_rec, sk);
        assert!(rho.ram_bytes < 1024);

        let perfect = eval_channel(&[1.0, 1.0, 0.0, 0.0], &[true, true, false, false], 2);
        assert!((perfect.roc_auc - 1.0).abs() < 1e-12);
        assert!((perfect.mi_bc_bits - 1.0).abs() < 1e-12);
    }
}
