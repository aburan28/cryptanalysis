//! Toy, exact screens for pairing reductions and generalized Weil descent.
//!
//! This module does not implement a pairing, GHS, NFS, or an ECDLP attack.
//! It pins problem semantics and rejects incomplete cover proposals before a
//! research experiment can be described as an end-to-end transfer.

use std::collections::BTreeMap;

/// Prime-field arithmetic for small public toy moduli only.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ToyField {
    pub p: u64,
}

impl ToyField {
    pub fn new(p: u64) -> Self {
        assert!(p >= 2);
        Self { p }
    }

    pub fn pow(self, mut a: u64, mut e: u64) -> u64 {
        a %= self.p;
        let mut out = 1;
        while e != 0 {
            if e & 1 == 1 {
                out = ((out as u128 * a as u128) % self.p as u128) as u64;
            }
            a = ((a as u128 * a as u128) % self.p as u128) as u64;
            e >>= 1;
        }
        out
    }

    pub fn order(self, a: u64) -> Option<u64> {
        if a % self.p == 0 {
            return None;
        }
        let mut x = 1;
        for n in 1..=self.p {
            x = ((x as u128 * (a % self.p) as u128) % self.p as u128) as u64;
            if x == 1 {
                return Some(n);
            }
        }
        None
    }
}

/// Multiplicative order of `p` modulo the prime-order subgroup `r`.
pub fn embedding_degree(p: u64, r: u64) -> Option<u64> {
    if p % r == 0 {
        return None;
    }
    let mut x = p % r;
    for k in 1..=r {
        if x == 1 {
            return Some(k);
        }
        x = ((x as u128 * (p % r) as u128) % r as u128) as u64;
    }
    None
}

/// Trial division is deliberately restricted to toy ledgers.
pub fn toy_factor(mut n: u64) -> BTreeMap<u64, u32> {
    let mut out = BTreeMap::new();
    let mut d = 2;
    while (d as u128 * d as u128) <= n as u128 {
        while n % d == 0 {
            *out.entry(d).or_insert(0) += 1;
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.insert(n, 1);
    }
    out
}

/// The target-field DLP size is not the source ECDLP size.  This ledger keeps
/// the three separate quantities visible and never calls the reduction a solve.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MovLedger {
    pub source_subgroup_bits: u32,
    pub base_field_bits: u32,
    pub embedding_degree: u32,
    pub target_field_bits: u64,
    pub target_subgroup_bits: u32,
}

impl MovLedger {
    pub fn new(source_subgroup_bits: u32, base_field_bits: u32, k: u32) -> Self {
        assert!(k > 0);
        Self {
            source_subgroup_bits,
            base_field_bits,
            embedding_degree: k,
            target_field_bits: u64::from(base_field_bits) * u64::from(k),
            target_subgroup_bits: source_subgroup_bits,
        }
    }
}

/// In a nondegenerate symmetric image, `z = e(G,G)^a` has the explicit
/// unconstrained preimage `( [a]G, G )`.  This is a bilinearity witness, not a
/// discrete logarithm recovery and not a fixed-point inversion algorithm.
pub fn unconstrained_pairing_preimage_exponent(z: u64, base_pairing: u64, p: u64) -> Option<u64> {
    if z % p == 0 || base_pairing % p == 0 {
        return None;
    }
    let mut z_power = 1;
    for a in 0..p {
        if z_power == z % p {
            return Some(a);
        }
        z_power = ((z_power as u128 * (base_pairing % p) as u128) % p as u128) as u64;
    }
    None
}

/// Required admission data for a GHS-style cover experiment.  A `true` result
/// means only that the proposal is well posed enough to implement, never that
/// its DLP is faster.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CoverCertificate {
    pub extension_degree: u32,
    pub source_genus: u32,
    pub cover_genus: u32,
    pub cover_degree: u32,
    pub geometrically_irreducible: bool,
    pub nonconstant_map: bool,
    pub jacobian_transport_constructed: bool,
    pub target_descent_constructed: bool,
    pub arbitrary_out_of_base_targets: bool,
    pub common_certified_rank: bool,
    pub complete_cost_ledger: bool,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum CoverBlocker {
    ExtensionDegree,
    Genus,
    Degree,
    Reducible,
    ConstantMap,
    MissingTransport,
    MissingTargetDescent,
    PlantedTargetsOnly,
    IncompatibleRank,
    IncompleteCost,
}

impl CoverCertificate {
    pub fn blockers(&self) -> Vec<CoverBlocker> {
        let mut out = Vec::new();
        if self.extension_degree < 2 {
            out.push(CoverBlocker::ExtensionDegree);
        }
        if self.source_genus == 0 || self.cover_genus == 0 {
            out.push(CoverBlocker::Genus);
        }
        if self.cover_degree < 2 {
            out.push(CoverBlocker::Degree);
        }
        if !self.geometrically_irreducible {
            out.push(CoverBlocker::Reducible);
        }
        if !self.nonconstant_map {
            out.push(CoverBlocker::ConstantMap);
        }
        if !self.jacobian_transport_constructed {
            out.push(CoverBlocker::MissingTransport);
        }
        if !self.target_descent_constructed {
            out.push(CoverBlocker::MissingTargetDescent);
        }
        if !self.arbitrary_out_of_base_targets {
            out.push(CoverBlocker::PlantedTargetsOnly);
        }
        if !self.common_certified_rank {
            out.push(CoverBlocker::IncompatibleRank);
        }
        if !self.complete_cost_ledger {
            out.push(CoverBlocker::IncompleteCost);
        }
        out
    }
}

/// Norm and trace of a polynomial-basis extension element with respect to a
/// supplied Frobenius action.  The caller must prove that `frobenius` really
/// is the q-Frobenius on its representation; this helper only checks the
/// elementary product/sum identities on the supplied finite orbit.
pub fn norm_trace_from_frobenius_orbit<T, F>(a: &T, degree: usize, mut frobenius: F) -> (T, T)
where
    T: Clone + std::ops::Mul<Output = T> + std::ops::Add<Output = T>,
    F: FnMut(&T) -> T,
{
    assert!(degree > 0);
    let mut x = a.clone();
    let mut norm = a.clone();
    let mut trace = a.clone();
    for _ in 1..degree {
        x = frobenius(&x);
        norm = norm * x.clone();
        trace = trace + x.clone();
    }
    (norm, trace)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn embedding_degree_distinguishes_small_and_large_reductions() {
        assert_eq!(embedding_degree(11, 5), Some(1));
        assert_eq!(embedding_degree(7, 5), Some(4));
        assert_eq!(embedding_degree(5, 5), None);
    }

    #[test]
    fn mov_keeps_field_and_subgroup_sizes_separate() {
        let x = MovLedger::new(160, 512, 6);
        assert_eq!(x.target_field_bits, 3072);
        assert_eq!(x.target_subgroup_bits, 160);
    }

    #[test]
    fn unconstrained_preimage_is_not_fixed_point_inversion() {
        // Group of order five, generator 2, z = 2^3.
        assert_eq!(unconstrained_pairing_preimage_exponent(3, 2, 5), Some(3));
        assert_eq!(unconstrained_pairing_preimage_exponent(0, 2, 5), None);
    }

    fn incomplete_cover() -> CoverCertificate {
        CoverCertificate {
            extension_degree: 3,
            source_genus: 1,
            cover_genus: 7,
            cover_degree: 2,
            geometrically_irreducible: true,
            nonconstant_map: true,
            jacobian_transport_constructed: false,
            target_descent_constructed: false,
            arbitrary_out_of_base_targets: false,
            common_certified_rank: false,
            complete_cost_ledger: false,
        }
    }

    #[test]
    fn cover_existence_does_not_admit_an_attack() {
        let blockers = incomplete_cover().blockers();
        assert!(blockers.contains(&CoverBlocker::MissingTransport));
        assert!(blockers.contains(&CoverBlocker::MissingTargetDescent));
        assert!(blockers.contains(&CoverBlocker::IncompleteCost));
    }

    #[test]
    fn reducible_and_constant_covers_are_rejected() {
        let mut c = incomplete_cover();
        c.geometrically_irreducible = false;
        c.nonconstant_map = false;
        let b = c.blockers();
        assert!(b.contains(&CoverBlocker::Reducible));
        assert!(b.contains(&CoverBlocker::ConstantMap));
    }

    #[test]
    fn norm_trace_over_prime_field_degree_one_is_identity() {
        let (n, t) = norm_trace_from_frobenius_orbit(&7u64, 1, |x| *x);
        assert_eq!((n, t), (7, 7));
    }

    #[test]
    fn norm_trace_over_quadratic_rational_integers() {
        // Frobenius x -> -x is an involutive algebra action for this arithmetic
        // identity test, not a claim that Z is a finite field.
        let (n, t) = norm_trace_from_frobenius_orbit(&7i64, 2, |x| -*x);
        assert_eq!((n, t), (-49, 0));
    }

    #[test]
    fn toy_factorization_preserves_all_prime_powers() {
        let f = toy_factor(2 * 2 * 3 * 5 * 5 * 5);
        assert_eq!(f.get(&2), Some(&2));
        assert_eq!(f.get(&3), Some(&1));
        assert_eq!(f.get(&5), Some(&3));
    }
}
