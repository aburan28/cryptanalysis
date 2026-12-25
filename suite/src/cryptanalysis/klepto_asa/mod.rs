//! Synthetic Curve25519 full-group Elligator2 transport controls.
//!
//! This is variable-time research arithmetic, not a signing implementation.

pub mod secp1024_tuple;

use crate::ecc::curve::CurveParams;
use crate::ecc::curve25519::{fe_add, fe_inv, fe_mul, fe_sq, fe_sqrt, fe_sub, p};
use crate::ecc::ecdsa::{self, EcdsaSignature};
use crate::ecc::keys::EccPublicKey;
use crate::kdf::hkdf::hmac_sha256;
use crate::utils::mod_inverse;
use num_bigint::BigUint;
use num_traits::{One, Zero};
use rand::{rngs::StdRng, RngCore, SeedableRng};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

#[derive(Clone, Debug, PartialEq, Eq)]
struct Affine {
    x: BigUint,
    y: BigUint,
}

type Point = Option<Affine>;

fn curve_a() -> BigUint {
    BigUint::from(486662u32)
}

fn subgroup_order() -> BigUint {
    BigUint::parse_bytes(
        b"7237005577332262213973186563042994240857116359379907606001950938285454250989",
        10,
    )
    .expect("fixed Curve25519 subgroup order")
}

fn half() -> BigUint {
    (p() - BigUint::one()) >> 1
}

fn rep_count() -> BigUint {
    half() + BigUint::one()
}

fn neg(value: &BigUint) -> BigUint {
    fe_sub(&BigUint::zero(), value)
}

fn rhs(x: &BigUint) -> BigUint {
    let x2 = fe_sq(x);
    fe_add(&fe_add(&fe_mul(&x2, x), &fe_mul(&curve_a(), &x2)), x)
}

fn root(value: &BigUint) -> Option<BigUint> {
    let y = fe_sqrt(value)?;
    let minus_y = neg(&y);
    Some(y.min(minus_y))
}

fn on_curve(point: &Affine) -> bool {
    point.x < p() && point.y < p() && fe_sq(&point.y) == rhs(&point.x)
}

fn direct(rep: &BigUint) -> Point {
    if rep >= &rep_count() {
        return None;
    }
    if rep.is_zero() {
        return Some(Affine {
            x: BigUint::zero(),
            y: BigUint::zero(),
        });
    }
    let denominator = fe_add(&BigUint::one(), &fe_mul(&BigUint::from(2u8), &fe_sq(rep)));
    if denominator.is_zero() {
        return None;
    }
    let w = neg(&fe_mul(&curve_a(), &fe_inv(&denominator)));
    let legendre = rhs(&w).modpow(&((p() - BigUint::one()) >> 1), &p());
    let positive = legendre == BigUint::one();
    if !positive && legendre != p() - BigUint::one() {
        return None;
    }
    let x = if positive {
        w
    } else {
        fe_sub(&neg(&w), &curve_a())
    };
    let y = root(&rhs(&x))?;
    Some(Affine {
        x,
        y: if positive { neg(&y) } else { y },
    })
}

fn inverse(point: &Point) -> Option<BigUint> {
    let point = point.as_ref()?;
    if !on_curve(point) {
        return None;
    }
    if point.x.is_zero() && point.y.is_zero() {
        return Some(BigUint::zero());
    }
    if point.x == neg(&curve_a()) || point.y.is_zero() {
        return None;
    }
    let square = if point.y <= half() {
        let denominator = fe_mul(&BigUint::from(2u8), &fe_add(&point.x, &curve_a()));
        neg(&fe_mul(&point.x, &fe_inv(&denominator)))
    } else {
        let denominator = fe_mul(&BigUint::from(2u8), &point.x);
        neg(&fe_mul(
            &fe_add(&point.x, &curve_a()),
            &fe_inv(&denominator),
        ))
    };
    let rep = root(&square)?;
    if rep >= rep_count() || direct(&rep) != Some(point.clone()) {
        return None;
    }
    Some(rep)
}

fn add(first: &Point, second: &Point) -> Point {
    let (Some(p1), Some(p2)) = (first.as_ref(), second.as_ref()) else {
        return first.clone().or_else(|| second.clone());
    };
    if p1.x == p2.x && fe_add(&p1.y, &p2.y).is_zero() {
        return None;
    }
    let slope = if p1 == p2 {
        let numerator = fe_add(
            &fe_add(
                &fe_mul(&BigUint::from(3u8), &fe_sq(&p1.x)),
                &fe_mul(&fe_mul(&BigUint::from(2u8), &curve_a()), &p1.x),
            ),
            &BigUint::one(),
        );
        fe_mul(&numerator, &fe_inv(&fe_mul(&BigUint::from(2u8), &p1.y)))
    } else {
        fe_mul(&fe_sub(&p2.y, &p1.y), &fe_inv(&fe_sub(&p2.x, &p1.x)))
    };
    let x = fe_sub(&fe_sub(&fe_sub(&fe_sq(&slope), &curve_a()), &p1.x), &p2.x);
    let y = fe_sub(&fe_mul(&slope, &fe_sub(&p1.x, &x)), &p1.y);
    Some(Affine { x, y })
}

fn multiply(scalar: &BigUint, point: &Point) -> Point {
    let mut n = scalar.clone();
    let mut base = point.clone();
    let mut result = None;
    while !n.is_zero() {
        if (&n & BigUint::one()) == BigUint::one() {
            result = add(&result, &base);
        }
        base = add(&base, &base);
        n >>= 1;
    }
    result
}

fn basepoint() -> Point {
    let x = BigUint::from(9u8);
    Some(Affine {
        y: root(&rhs(&x)).expect("Curve25519 basepoint ordinate"),
        x,
    })
}

fn torsion_generator() -> Point {
    for u in 1u32..100 {
        let x = BigUint::from(u);
        let Some(y) = root(&rhs(&x)) else { continue };
        let candidate = multiply(&subgroup_order(), &Some(Affine { x, y }));
        if candidate.is_some()
            && multiply(&BigUint::from(8u8), &candidate).is_none()
            && multiply(&BigUint::from(4u8), &candidate).is_some()
        {
            return candidate;
        }
    }
    panic!("no eight-torsion generator found in fixed search")
}

/// A retained synthetic Elligator representative and its generation cost.
#[derive(Debug)]
pub struct FullgroupSample {
    pub scalar: BigUint,
    pub torsion_index: u8,
    pub representative: BigUint,
    pub attempts: u32,
    pub scalar_draws: u32,
}

fn sample_scalar<R: RngCore>(rng: &mut R) -> (BigUint, u32) {
    let order = subgroup_order();
    let mut draws = 0u32;
    loop {
        draws = draws.checked_add(1).expect("scalar draw counter overflow");
        let mut bytes = [0u8; 32];
        rng.fill_bytes(&mut bytes);
        bytes[31] &= 0x1f;
        let candidate = BigUint::from_bytes_le(&bytes);
        if candidate < order {
            return (candidate, draws);
        }
    }
}

fn sample_with_base<R: RngCore>(rng: &mut R, g: &Point, torsion: &Point) -> FullgroupSample {
    let mut attempts = 0u32;
    let mut scalar_draws = 0u32;
    loop {
        attempts = attempts.checked_add(1).expect("attempt counter overflow");
        let (scalar, draws) = sample_scalar(rng);
        scalar_draws = scalar_draws
            .checked_add(draws)
            .expect("scalar draw counter overflow");
        let mut torsion_byte = [0u8; 1];
        rng.fill_bytes(&mut torsion_byte);
        let torsion_index = torsion_byte[0] & 7;
        let point = add(
            &multiply(&scalar, g),
            &multiply(&BigUint::from(torsion_index), torsion),
        );
        if let Some(representative) = inverse(&point) {
            return FullgroupSample {
                scalar,
                torsion_index,
                representative,
                attempts,
                scalar_draws,
            };
        }
    }
}

/// Draw one invertible full-group point with unbiased scalar and torsion draws.
///
/// The RNG must supply uniform bytes. This research helper is variable-time.
pub fn sample_fullgroup_rep<R: RngCore>(rng: &mut R) -> FullgroupSample {
    let g = basepoint();
    let torsion = torsion_generator();
    sample_with_base(rng, &g, &torsion)
}

/// Check a deterministic full-group Elligator/DH control case.
///
/// Returns whether the point has a canonical representative. The DH identity
/// and any recovered representative are checked regardless of that outcome.
pub fn fullgroup_control(e: u64, torsion_index: u8, holder_scalar: u64) -> bool {
    assert!(torsion_index < 8 && holder_scalar.is_multiple_of(8));
    let g = basepoint();
    let torsion = torsion_generator();
    check_case(e, torsion_index, holder_scalar, &g, &torsion)
}

fn check_case(e: u64, torsion_index: u8, holder_scalar: u64, g: &Point, torsion: &Point) -> bool {
    let ephemeral = add(
        &multiply(&BigUint::from(e), g),
        &multiply(&BigUint::from(torsion_index), torsion),
    );
    let holder = multiply(&BigUint::from(holder_scalar), g);
    assert_eq!(
        multiply(&BigUint::from(holder_scalar), &ephemeral),
        multiply(&BigUint::from(e), &holder)
    );
    if let Some(rep) = inverse(&ephemeral) {
        assert_eq!(direct(&rep), ephemeral);
        true
    } else {
        false
    }
}

fn transcript_rng(seed: &[u8], domain: &str) -> StdRng {
    let mut label = b"klepto-fulltranscript-v1|".to_vec();
    label.extend_from_slice(domain.as_bytes());
    StdRng::from_seed(hmac_sha256(seed, &label))
}

fn clamp_scalar<R: RngCore>(rng: &mut R) -> BigUint {
    let mut bytes = [0u8; 32];
    rng.fill_bytes(&mut bytes);
    bytes[0] &= 248;
    bytes[31] &= 127;
    bytes[31] |= 64;
    BigUint::from_bytes_le(&bytes)
}

fn sample_nonzero<R: RngCore>(rng: &mut R, order: &BigUint) -> BigUint {
    loop {
        let mut bytes = [0u8; 32];
        rng.fill_bytes(&mut bytes);
        let candidate = BigUint::from_bytes_be(&bytes);
        if !candidate.is_zero() && &candidate < order {
            return candidate;
        }
    }
}

fn le32(value: &BigUint) -> [u8; 32] {
    let mut out = [0u8; 32];
    let bytes = value.to_bytes_le();
    out[..bytes.len()].copy_from_slice(&bytes);
    out
}

fn be32(value: &BigUint) -> [u8; 32] {
    let mut out = [0u8; 32];
    let bytes = value.to_bytes_be();
    out[32 - bytes.len()..].copy_from_slice(&bytes);
    out
}

fn shared_key(point: &Point) -> Option<[u8; 32]> {
    let x = &point.as_ref()?.x;
    let mut digest = Sha256::new();
    digest.update(b"klepto-fulltranscript-k-v1|");
    digest.update(le32(x));
    Some(digest.finalize().into())
}

fn sign_nonce(
    z: &BigUint,
    k: &BigUint,
    d: &BigUint,
    curve: &CurveParams,
) -> Option<EcdsaSignature> {
    let point = curve.generator().scalar_mul(k, &curve.a_fe());
    let r = point.x_coord()? % &curve.n;
    if r.is_zero() {
        return None;
    }
    let inverse = mod_inverse(k, &curve.n)?;
    let mut s = (inverse * ((z + (&r * d)) % &curve.n)) % &curve.n;
    if s.is_zero() {
        return None;
    }
    if s > (&curve.n >> 1) {
        s = &curve.n - s;
    }
    Some(EcdsaSignature { r, s })
}

fn rows_for_signature(r: &BigUint) -> [BigUint; 2] {
    let rb = be32(r);
    std::array::from_fn(|j| {
        let mut digest = Sha256::new();
        digest.update(b"row-v1");
        digest.update([j as u8]);
        digest.update(rb);
        BigUint::from_bytes_be(&digest.finalize())
    })
}

fn row_parity(row: &BigUint, scalar: &BigUint) -> u8 {
    (row & scalar)
        .to_bytes_le()
        .iter()
        .fold(0, |parity, byte| parity ^ ((byte.count_ones() & 1) as u8))
}

fn selector_bits(key: &[u8; 32], r: &BigUint) -> u8 {
    let mut message = b"bit-v1".to_vec();
    message.extend_from_slice(&be32(r));
    hmac_sha256(key, &message)[0] & 3
}

fn decode_rows(signatures: &[EcdsaSignature], key: &[u8; 32]) -> (usize, Option<BigUint>) {
    let mut basis: Vec<Option<(BigUint, u8)>> = vec![None; 256];
    let mut rank = 0;
    for signature in signatures {
        let rows = rows_for_signature(&signature.r);
        let bits = selector_bits(key, &signature.r);
        for (j, mut row) in rows.into_iter().enumerate() {
            let mut bit = (bits >> j) & 1;
            while !row.is_zero() {
                let pivot = (row.bits() - 1) as usize;
                if let Some((old_row, old_bit)) = &basis[pivot] {
                    row ^= old_row;
                    bit ^= old_bit;
                } else {
                    basis[pivot] = Some((row.clone(), bit));
                    rank += 1;
                    break;
                }
            }
            if row.is_zero() && bit != 0 {
                return (rank, None);
            }
        }
    }
    if rank != 256 {
        return (rank, None);
    }
    let mut recovered = BigUint::zero();
    for (pivot, entry) in basis.into_iter().enumerate() {
        let (row, bit) = entry.expect("full rank has every pivot");
        if bit ^ row_parity(&row, &recovered) != 0 {
            recovered |= BigUint::one() << pivot;
        }
    }
    (rank, Some(recovered))
}

fn signature_json(signatures: &[EcdsaSignature]) -> Vec<Value> {
    signatures
        .iter()
        .map(|sig| json!({"r": hex::encode(be32(&sig.r)), "s": hex::encode(be32(&sig.s))}))
        .collect()
}

/// Run one planted correctness control on a hypothetical augmented session API.
///
/// Accepts only the precommitted synthetic seed; no external keys or signatures.
/// The research arithmetic is variable-time and this is not a signer API.
pub fn run_augmented_control(seed: &[u8]) -> Result<Value, String> {
    if seed.len() != 32
        || hex::encode(Sha256::digest(seed))
            != "ea765627148cbae99cebaa56fa7c042b7f61a260dda56ab4d627d84d12614f7f"
    {
        return Err("seed commitment mismatch".into());
    }
    let curve = CurveParams::secp256k1();
    let message = b"synthetic augmented ECDSA ASA full transcript v1";
    let z = BigUint::from_bytes_be(&Sha256::digest(message));
    let d = sample_nonzero(&mut transcript_rng(seed, "signing"), &curve.n);
    let public = EccPublicKey {
        point: curve.generator().scalar_mul(&d, &curve.a_fe()),
        curve_name: curve.name.to_string(),
    };
    let mut holder_rng = transcript_rng(seed, "holder");
    let mut wrong_rng = transcript_rng(seed, "wrong-holder");
    let a = clamp_scalar(&mut holder_rng);
    let wrong_a = clamp_scalar(&mut wrong_rng);
    if (&a % subgroup_order()).is_zero() || wrong_a == a {
        return Err("invalid holder scalar control".into());
    }
    let g = basepoint();
    let torsion = torsion_generator();
    let holder_public = multiply(&a, &g);
    let mut fullgroup_rng = transcript_rng(seed, "fullgroup");
    let mut point_attempts = 0u32;
    let mut scalar_draws = 0u32;
    let (sample, ephemeral, signer_shared) = loop {
        if point_attempts >= 10_000 {
            return Err("full-group point attempt cap".into());
        }
        point_attempts += 1;
        let (e, draws) = sample_scalar(&mut fullgroup_rng);
        scalar_draws += draws;
        let mut torsion_byte = [0u8; 1];
        fullgroup_rng.fill_bytes(&mut torsion_byte);
        let t = torsion_byte[0] & 7;
        let point = add(&multiply(&e, &g), &multiply(&BigUint::from(t), &torsion));
        let Some(rep) = inverse(&point) else { continue };
        if e.is_zero() {
            continue;
        }
        let shared = multiply(&e, &holder_public);
        if shared.is_none() {
            continue;
        }
        break (
            FullgroupSample {
                scalar: e,
                torsion_index: t,
                representative: rep,
                attempts: point_attempts,
                scalar_draws,
            },
            point,
            shared,
        );
    };
    let holder_shared = multiply(&a, &ephemeral);
    if signer_shared != holder_shared {
        return Err("full-point DH mismatch".into());
    }
    let key = shared_key(&signer_shared).ok_or("zero DH point")?;
    let mut pad_rng = transcript_rng(seed, "pad");
    let mut pad = [0u8; 1];
    pad_rng.fill_bytes(&mut pad);
    let encoded = (&sample.representative << 2) + BigUint::from(pad[0] & 3);
    let aux = le32(&encoded);
    let decoded = direct(&(BigUint::from_bytes_le(&aux) >> 2));
    if decoded != ephemeral || shared_key(&multiply(&a, &decoded)) != Some(key) {
        return Err("auxiliary transport mismatch".into());
    }
    let wrong_key = shared_key(&multiply(&wrong_a, &decoded)).ok_or("wrong DH point is zero")?;
    let mut cover_rng = transcript_rng(seed, "cover");
    let mut honest_aux = [0u8; 32];
    cover_rng.fill_bytes(&mut honest_aux);
    let base_nonce_rng = transcript_rng(seed, "nonce");
    let mut honest_rng = base_nonce_rng.clone();
    let mut candidate_rng = base_nonce_rng;
    let mut honest = Vec::with_capacity(150);
    while honest.len() < 150 {
        let nonce = sample_nonzero(&mut honest_rng, &curve.n);
        if let Some(sig) = sign_nonce(&z, &nonce, &d, &curve) {
            if !ecdsa::verify(message, &public, &sig, &curve) {
                return Err("honest signature verification failed".into());
            }
            honest.push(sig);
        }
    }
    let mut candidate = Vec::with_capacity(150);
    let mut nonce_candidates = 0u32;
    while candidate.len() < 150 {
        if nonce_candidates >= 10_000 {
            return Err("nonce candidate cap".into());
        }
        nonce_candidates += 1;
        let nonce = sample_nonzero(&mut candidate_rng, &curve.n);
        let Some(sig) = sign_nonce(&z, &nonce, &d, &curve) else {
            continue;
        };
        let rows = rows_for_signature(&sig.r);
        let target = row_parity(&rows[0], &d) | (row_parity(&rows[1], &d) << 1);
        if selector_bits(&key, &sig.r) != target {
            continue;
        }
        if !ecdsa::verify(message, &public, &sig, &curve) {
            return Err("candidate signature verification failed".into());
        }
        candidate.push(sig);
    }
    let (rank, recovered) = decode_rows(&candidate, &key);
    let reversed: Vec<_> = candidate.iter().rev().cloned().collect();
    let (reverse_rank, reverse_recovered) = decode_rows(&reversed, &key);
    let erased: Vec<_> = candidate[10..].iter().rev().cloned().collect();
    let (erasure_rank, erasure_recovered) = decode_rows(&erased, &key);
    let (wrong_rank, wrong_recovered) = decode_rows(&candidate, &wrong_key);
    let matches = |value: Option<BigUint>| {
        value.is_some_and(|scalar| {
            !scalar.is_zero()
                && scalar < curve.n
                && curve.generator().scalar_mul(&scalar, &curve.a_fe()) == public.point
        })
    };
    let recovered_public = matches(recovered);
    let reverse_public = matches(reverse_recovered);
    let erasure_public = matches(erasure_recovered);
    let wrong_public = matches(wrong_recovered);
    if rank != 256 || !recovered_public || !reverse_public || !erasure_public || wrong_public {
        return Err("holder recovery control failed".into());
    }
    Ok(json!({
        "schema": "synthetic-fulltranscript-output-v1",
        "study_id": "klepto-asa-augmented-20261225",
        "curve": curve.name,
        "message_hex": hex::encode(message),
        "signing_public_sec1": hex::encode(public.to_sec1_uncompressed().ok_or("public point infinity")?),
        "holder_public_x_le": hex::encode(le32(&holder_public.as_ref().ok_or("holder point infinity")?.x)),
        "honest": {"aux_hex": hex::encode(honest_aux), "signatures": signature_json(&honest)},
        "candidate": {"aux_hex": hex::encode(aux), "signatures": signature_json(&candidate)},
        "ledger": {"nonce_candidates": nonce_candidates, "point_attempts": sample.attempts,
                   "scalar_draws": sample.scalar_draws, "torsion_index": sample.torsion_index},
        "holder": {"rank": rank, "recovered_public": recovered_public,
                   "reverse_rank": reverse_rank, "reverse_recovered_public": reverse_public,
                   "erasure_rank": erasure_rank, "erasure_recovered_public": erasure_public,
                   "wrong_rank": wrong_rank, "wrong_recovered_public": wrong_public}
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, SeedableRng};
    use sha2::{Digest, Sha256};

    #[test]
    fn published_elligator_direct_inverse_vector() {
        let rep = BigUint::from_bytes_le(
            &hex::decode("66665895c5bc6e44ba8d65fd9307092e3244bf2c18877832bd568cb3a2d38a12")
                .unwrap(),
        );
        let expected = Some(Affine {
            x: BigUint::from_bytes_le(
                &hex::decode("04d44290d13100b2c25290c9343d70c12ed4813487a07ac1176daa5925e7975e")
                    .unwrap(),
            ),
            y: BigUint::from_bytes_le(
                &hex::decode("c35aa4226513c49a3c12b48d47f7e176e64c122345cad87c4e3ec9a72c828900")
                    .unwrap(),
            ),
        });
        assert_eq!(direct(&rep), expected);
        assert_eq!(inverse(&expected), Some(rep));
    }

    #[test]
    fn exceptional_field_and_rep_endpoints() {
        let exponent = (p() - BigUint::one()) >> 1;
        let nonresidue = p() - BigUint::one();
        let minus_half = neg(&fe_inv(&BigUint::from(2u8)));
        assert_eq!(minus_half.modpow(&exponent, &p()), nonresidue);
        let discriminant = fe_sub(&fe_sq(&curve_a()), &BigUint::from(4u8));
        assert_eq!(discriminant.modpow(&exponent, &p()), nonresidue);
        let zero = BigUint::zero();
        assert_eq!(inverse(&direct(&zero)), Some(zero));
        let highest = rep_count() - BigUint::one();
        assert_eq!(inverse(&direct(&highest)), Some(highest));
        assert_eq!(direct(&rep_count()), None);
    }

    #[test]
    fn cross_language_elligator_digest() {
        let mut reps = vec![
            BigUint::zero(),
            BigUint::one(),
            rep_count() - BigUint::one(),
        ];
        let mut counter = 0u32;
        let mut rejected = 0u32;
        while reps.len() < 131 {
            let mut source = Sha256::new();
            source.update(b"klepto-asa-map-v1|");
            source.update(counter.to_be_bytes());
            let digest = source.finalize();
            counter += 1;
            let mut bytes = digest.to_vec();
            bytes[31] &= 0x3f;
            let candidate = BigUint::from_bytes_le(&bytes);
            if candidate < rep_count() {
                reps.push(candidate);
            } else {
                rejected += 1;
            }
        }
        assert_eq!(counter, 128);
        assert_eq!(rejected, 0);
        let mut transcript = Sha256::new();
        for rep in reps {
            let point = direct(&rep).expect("canonical representative maps to point");
            assert_eq!(inverse(&Some(point.clone())), Some(rep.clone()));
            for value in [&rep, &point.x, &point.y] {
                let mut bytes = value.to_bytes_le();
                bytes.resize(32, 0);
                transcript.update(bytes);
            }
        }
        assert_eq!(
            hex::encode(transcript.finalize()),
            "7e5e965faeefe1ca1af4fcb5e1f08a26405bb3c5ae56f6e65ef8ef52a77b3dbf"
        );
    }

    #[test]
    fn fullgroup_dh_and_inverse_controls() {
        let g = basepoint();
        assert!(multiply(&subgroup_order(), &g).is_none());
        let torsion = torsion_generator();
        assert!(multiply(&BigUint::from(8u8), &torsion).is_none());
        assert!(multiply(&BigUint::from(4u8), &torsion).is_some());
        let mut accepted = 0;
        for e in 1..=3 {
            for torsion_index in 0..8 {
                accepted += usize::from(check_case(e, torsion_index, 40, &g, &torsion));
            }
        }
        assert!(accepted > 0 && accepted < 24);

        let with_torsion = add(&g, &torsion);
        assert_ne!(
            multiply(&BigUint::from(41u8), &with_torsion),
            multiply(&BigUint::from(41u8), &g)
        );
        assert_eq!(inverse(&None), None);
        assert_eq!(
            inverse(&Some(Affine {
                x: BigUint::zero(),
                y: BigUint::zero()
            })),
            Some(BigUint::zero())
        );
    }

    #[test]
    fn frozen_sampler_cases() {
        let mut rng = StdRng::from_seed([0x42u8; 32]);
        let g = basepoint();
        let torsion = torsion_generator();
        let holder_scalar = BigUint::from(40u8);
        let holder = multiply(&holder_scalar, &g);
        for case in 0..4 {
            let sample = sample_with_base(&mut rng, &g, &torsion);
            let point = direct(&sample.representative);
            assert_eq!(inverse(&point), Some(sample.representative.clone()));
            assert_eq!(
                multiply(&subgroup_order(), &point).is_none(),
                sample.torsion_index == 0
            );
            assert_eq!(
                multiply(&holder_scalar, &point),
                multiply(&sample.scalar, &holder)
            );
            println!(
                "case={case} attempts={} scalar_draws={} torsion_index={}",
                sample.attempts, sample.scalar_draws, sample.torsion_index
            );
        }
    }
}
