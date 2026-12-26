//! Exact RFC-9381-style ECVRF (Prove, Verify, Chaum-Pedersen DLEQ, HVZK Simulator, Nonce-Reuse Extraction).

use std::collections::HashMap;

use crate::arith::{add_mod, inv_mod, mul_mod, sqrt_mod_p, sub_mod, SplitMix64};
use crate::ec::{Curve, Point};
use crate::sha256::{digest_mod, Sha256};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VrfProof {
    pub gamma: Point,
    pub c: u64,
    pub s: u64,
    pub u: Point,
    pub v: Point,
    pub h: Point,
    pub beta: [u8; 32],
}

fn feed_point(hasher: &mut Sha256, pt: Point) {
    match pt {
        Point::Inf => {
            hasher.update(&[0u8]);
        }
        Point::Affine(x, y) => {
            hasher.update(&[1u8]);
            hasher.update_u64(x);
            hasher.update_u64(y);
        }
    }
}

/// RFC-9381-style try-and-increment hash_to_curve(pk, msg) returning a point in the order-N subgroup.
pub fn hash_to_curve(curve: &Curve, pk: Point, msg: &[u8]) -> Point {
    let mut ctr = 0u64;
    loop {
        let mut h = Sha256::new();
        h.update(b"ECVRF_hash_to_curve_try_and_increment_v1");
        h.update_u64(curve.p);
        h.update_u64(curve.a);
        h.update_u64(curve.b);
        h.update_u64(curve.n);
        feed_point(&mut h, pk);
        h.update(msg);
        h.update_u64(ctr);
        let dig = h.finalize();
        let x = digest_mod(&dig, curve.p);
        let x2 = mul_mod(x, x, curve.p);
        let x3 = mul_mod(x2, x, curve.p);
        let rhs = add_mod(add_mod(x3, mul_mod(curve.a, x, curve.p), curve.p), curve.b, curve.p);
        if let Some(mut y) = sqrt_mod_p(rhs, curve.p) {
            // Canonical even y
            if (y & 1) == 1 && y != 0 {
                y = curve.p - y;
            }
            let pt = Point::Affine(x, y);
            let cleared = if curve.cofactor == 1 {
                pt
            } else {
                curve.mul(curve.cofactor, pt)
            };
            if cleared != Point::Inf {
                debug_assert!(curve.is_on_curve(cleared));
                debug_assert_eq!(curve.mul(curve.n, cleared), Point::Inf);
                return cleared;
            }
        }
        ctr += 1;
    }
}

/// Domain-separated Chaum-Pedersen challenge hash c = H_points(G, pk, H, Gamma, U, V) mod N.
pub fn hash_points(
    curve: &Curve,
    pk: Point,
    h_pt: Point,
    gamma: Point,
    u: Point,
    v: Point,
) -> u64 {
    let mut h = Sha256::new();
    h.update(b"ECVRF_challenge_generation_v1");
    h.update_u64(curve.p);
    h.update_u64(curve.n);
    feed_point(&mut h, curve.g);
    feed_point(&mut h, pk);
    feed_point(&mut h, h_pt);
    feed_point(&mut h, gamma);
    feed_point(&mut h, u);
    feed_point(&mut h, v);
    let dig = h.finalize();
    digest_mod(&dig, curve.n)
}

/// Deterministic RFC-9381-style nonce derivation from (sk, H, salt) in [1, N - 1].
pub fn derive_nonce(curve: &Curve, sk: u64, h_pt: Point, salt: u64) -> u64 {
    let mut h = Sha256::new();
    h.update(b"ECVRF_nonce_generation_v1");
    h.update_u64(curve.p);
    h.update_u64(curve.n);
    h.update_u64(sk);
    feed_point(&mut h, h_pt);
    h.update_u64(salt);
    let dig = h.finalize();
    1 + digest_mod(&dig, curve.n - 1)
}

/// RFC-9381 ECVRF_proof_to_hash(Gamma).
pub fn proof_to_hash(curve: &Curve, gamma: Point) -> [u8; 32] {
    let mut h = Sha256::new();
    h.update(b"ECVRF_proof_to_hash_v1");
    h.update_u64(curve.p);
    h.update_u64(curve.n);
    feed_point(&mut h, gamma);
    h.finalize()
}

/// ECVRF_Prove(sk, pk, msg) with optional explicit nonce r (or deterministic nonce if None).
pub fn ecvrf_prove(
    curve: &Curve,
    sk: u64,
    pk: Point,
    msg: &[u8],
    nonce_override: Option<u64>,
) -> VrfProof {
    let h_pt = hash_to_curve(curve, pk, msg);
    ecvrf_prove_point(curve, sk, pk, h_pt, nonce_override)
}

/// ECVRF_Prove given precomputed H = hash_to_curve(pk, msg).
pub fn ecvrf_prove_point(
    curve: &Curve,
    sk: u64,
    pk: Point,
    h_pt: Point,
    nonce_override: Option<u64>,
) -> VrfProof {
    let gamma = curve.mul(sk, h_pt);
    let r = nonce_override.unwrap_or_else(|| derive_nonce(curve, sk, h_pt, 0));
    let u = curve.mul(r, curve.g);
    let v = curve.mul(r, h_pt);
    let c = hash_points(curve, pk, h_pt, gamma, u, v);
    let s = add_mod(r % curve.n, mul_mod(c, sk % curve.n, curve.n), curve.n);
    let beta = proof_to_hash(curve, gamma);
    VrfProof {
        gamma,
        c,
        s,
        u,
        v,
        h: h_pt,
        beta,
    }
}

/// Standard unprogrammed RFC-9381 ECVRF_Verify(pk, msg, proof).
pub fn ecvrf_verify(curve: &Curve, pk: Point, msg: &[u8], proof: &VrfProof) -> bool {
    if proof.gamma == Point::Inf || !curve.is_on_curve(proof.gamma) {
        return false;
    }
    if proof.c >= curve.n || proof.s >= curve.n {
        return false;
    }
    if curve.mul(curve.n, proof.gamma) != Point::Inf {
        return false;
    }
    let h_pt = hash_to_curve(curve, pk, msg);
    let u_prime = curve.sub(curve.mul(proof.s, curve.g), curve.mul(proof.c, pk));
    let v_prime = curve.sub(curve.mul(proof.s, h_pt), curve.mul(proof.c, proof.gamma));
    let c_prime = hash_points(curve, pk, h_pt, proof.gamma, u_prime, v_prime);
    c_prime == proof.c
}

/// Exact algebraic Chaum-Pedersen DLEQ verification equations.
pub fn verify_dleq_algebraic(curve: &Curve, pk: Point, h_pt: Point, proof: &VrfProof) -> bool {
    if proof.gamma == Point::Inf || !curve.is_on_curve(proof.gamma) {
        return false;
    }
    if proof.c >= curve.n || proof.s >= curve.n {
        return false;
    }
    let u_prime = curve.sub(curve.mul(proof.s, curve.g), curve.mul(proof.c, pk));
    let v_prime = curve.sub(curve.mul(proof.s, h_pt), curve.mul(proof.c, proof.gamma));
    u_prime == proof.u && v_prime == proof.v
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct RoQueryKey {
    pub pk: Point,
    pub h: Point,
    pub gamma: Point,
    pub u: Point,
    pub v: Point,
}

/// Programmable Random Oracle table for ROM HVZK verification.
#[derive(Default)]
pub struct ProgrammedRo {
    table: HashMap<RoQueryKey, u64>,
}

impl ProgrammedRo {
    pub fn program(&mut self, key: RoQueryKey, c: u64) {
        self.table.insert(key, c);
    }

    pub fn query(&self, curve: &Curve, key: &RoQueryKey) -> u64 {
        if let Some(&c) = self.table.get(key) {
            c
        } else {
            hash_points(curve, key.pk, key.h, key.gamma, key.u, key.v)
        }
    }
}

/// HVZK Simulator: creates a valid Chaum-Pedersen transcript (U, V, c, s) WITHOUT knowing `sk`.
/// Picks uniform (c, s) in (Z/NZ)^2, sets U = [s]G - [c]pk, V = [s]H - [c]Gamma, and programs RO.
pub fn ecvrf_hvzk_simulate(
    curve: &Curve,
    pk: Point,
    h_pt: Point,
    gamma: Point,
    rng: &mut SplitMix64,
    ro: &mut ProgrammedRo,
) -> VrfProof {
    let c = rng.gen_range(curve.n);
    let s = rng.gen_range(curve.n);
    let u = curve.sub(curve.mul(s, curve.g), curve.mul(c, pk));
    let v = curve.sub(curve.mul(s, h_pt), curve.mul(c, gamma));
    ro.program(
        RoQueryKey {
            pk,
            h: h_pt,
            gamma,
            u,
            v,
        },
        c,
    );
    let beta = proof_to_hash(curve, gamma);
    VrfProof {
        gamma,
        c,
        s,
        u,
        v,
        h: h_pt,
        beta,
    }
}

/// Exact ECVRF verifier under the programmable RO (used to verify both honest & HVZK-simulated proofs).
pub fn ecvrf_verify_with_ro(
    curve: &Curve,
    pk: Point,
    h_pt: Point,
    proof: &VrfProof,
    ro: &ProgrammedRo,
) -> bool {
    if proof.gamma == Point::Inf || !curve.is_on_curve(proof.gamma) {
        return false;
    }
    if proof.c >= curve.n || proof.s >= curve.n {
        return false;
    }
    let u_prime = curve.sub(curve.mul(proof.s, curve.g), curve.mul(proof.c, pk));
    let v_prime = curve.sub(curve.mul(proof.s, h_pt), curve.mul(proof.c, proof.gamma));
    let c_prime = ro.query(
        curve,
        &RoQueryKey {
            pk,
            h: h_pt,
            gamma: proof.gamma,
            u: u_prime,
            v: v_prime,
        },
    );
    u_prime == proof.u && v_prime == proof.v && c_prime == proof.c
}

/// O(1) secret-key extraction from two Chaum-Pedersen DLEQ proofs with reused nonce r (c1 != c2).
/// sk_rec = (s1 - s2) * (c1 - c2)^{-1} mod N.
pub fn extract_sk_nonce_reuse(n: u64, c1: u64, s1: u64, c2: u64, s2: u64) -> Option<u64> {
    let dc = sub_mod(c1 % n, c2 % n, n);
    let ds = sub_mod(s1 % n, s2 % n, n);
    let inv_dc = inv_mod(dc, n)?;
    Some(mul_mod(ds, inv_dc, n))
}
