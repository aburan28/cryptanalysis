//! Toy screens for pairing reductions and generalized Weil descent.
//!
//! This module does not implement a pairing, GHS, NFS, or an ECDLP attack.
//! Its exhaustive exponent recovery is a costly control, not an inversion
//! algorithm. Cover flags are attestations to be replaced by real certificates.

use std::collections::BTreeMap;

/// Prime-field arithmetic for small public toy moduli only.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ToyField {
    pub p: u64,
}

impl ToyField {
    pub fn new(p: u64) -> Self {
        assert!(p >= 2);
        let factors = toy_factor(p);
        assert!(factors.len() == 1 && factors.get(&p) == Some(&1));
        Self { p }
    }

    pub fn pow(self, mut a: u64, mut e: u64) -> u64 {
        a %= self.p;
        let mut out = 1 % self.p;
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
        let mut x = 1 % self.p;
        for n in 1..self.p {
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
    if r < 2 || p % r == 0 {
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

/// Trial division is deliberately restricted to nonzero toy ledgers.
pub fn toy_factor(mut n: u64) -> BTreeMap<u64, u32> {
    assert!(n > 0);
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

/// The target-field DLP size is not the source ECDLP size.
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

/// Exhaustively recover `a` with `z = base_pairing^a` in a toy prime field.
/// Finding `a` is precisely the target-group DLP needed by the semantic
/// preimage `([a]G,G)`; this linear search is not a pairing-inversion gain.
pub fn exhaustive_pairing_exponent_control(z: u64, base_pairing: u64, p: u64) -> Option<u64> {
    if p < 2 || z % p == 0 || base_pairing % p == 0 {
        return None;
    }
    let field = ToyField::new(p);
    let mut z_power = 1 % p;
    for a in 0..field.order(base_pairing)? {
        if z_power == z % p {
            return Some(a);
        }
        z_power = ((z_power as u128 * (base_pairing % p) as u128) % p as u128) as u64;
    }
    None
}

/// Test the standard proper-subfield norm obstruction on toy integers. If the
/// norm exponent `(q^k-1)/(q^d-1)` is zero modulo `r`, every element of `mu_r`
/// has trivial norm and the projected equation carries no target information.
pub fn proper_subfield_norm_annihilates(q: u64, r: u64, k: u32, d: u32) -> Option<bool> {
    if r < 2 || d == 0 || d >= k || k % d != 0 {
        return None;
    }
    let qk = (q as u128).checked_pow(k)?.checked_sub(1)?;
    let qd = (q as u128).checked_pow(d)?.checked_sub(1)?;
    if qd == 0 || qk % qd != 0 {
        return None;
    }
    Some((qk / qd) % r as u128 == 0)
}

/// Admission attestations for a GHS-style experiment. None is a proof by
/// itself. Common rank is required only when linear algebra is shared.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CoverCertificate {
    pub extension_degree: u32,
    pub source_genus: u32,
    pub cover_genus: u32,
    pub cover_degree: u32,
    pub explicit_equations: bool,
    pub geometrically_irreducible: bool,
    pub resolution_constructed: bool,
    pub nonconstant_map: bool,
    pub correspondence_semantics_pinned: bool,
    pub exceptional_branches_covered: bool,
    pub jacobian_transport_constructed: bool,
    pub target_descent_constructed: bool,
    pub arbitrary_out_of_base_targets: bool,
    pub shared_linear_algebra: bool,
    pub common_certified_rank: bool,
    pub complete_cost_ledger: bool,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum CoverBlocker {
    ExtensionDegree,
    Genus,
    Degree,
    MissingEquations,
    Reducible,
    MissingResolution,
    ConstantMap,
    UnpinnedCorrespondence,
    MissingExceptionalBranches,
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
        if !self.explicit_equations {
            out.push(CoverBlocker::MissingEquations);
        }
        if !self.geometrically_irreducible {
            out.push(CoverBlocker::Reducible);
        }
        if !self.resolution_constructed {
            out.push(CoverBlocker::MissingResolution);
        }
        if !self.nonconstant_map {
            out.push(CoverBlocker::ConstantMap);
        }
        if !self.correspondence_semantics_pinned {
            out.push(CoverBlocker::UnpinnedCorrespondence);
        }
        if !self.exceptional_branches_covered {
            out.push(CoverBlocker::MissingExceptionalBranches);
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
        if self.shared_linear_algebra && !self.common_certified_rank {
            out.push(CoverBlocker::IncompatibleRank);
        }
        if !self.complete_cost_ledger {
            out.push(CoverBlocker::IncompleteCost);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn embedding_degree_distinguishes_reductions_and_bad_moduli() {
        assert_eq!(embedding_degree(11, 5), Some(1));
        assert_eq!(embedding_degree(7, 5), Some(4));
        assert_eq!(embedding_degree(5, 5), None);
        assert_eq!(embedding_degree(7, 0), None);
    }

    #[test]
    fn mov_keeps_field_and_subgroup_sizes_separate() {
        let x = MovLedger::new(160, 512, 6);
        assert_eq!(x.target_field_bits, 3072);
        assert_eq!(x.target_subgroup_bits, 160);
    }

    #[test]
    fn exponent_control_is_a_target_dlp_not_an_easy_preimage() {
        // F_5^× has order four; 2 is a generator and 3 = 2^3.
        assert_eq!(exhaustive_pairing_exponent_control(3, 2, 5), Some(3));
        assert_eq!(exhaustive_pairing_exponent_control(0, 2, 5), None);
        assert_eq!(exhaustive_pairing_exponent_control(1, 1, 5), Some(0));
    }

    #[test]
    fn proper_subfield_norm_can_destroy_the_whole_target_subgroup() {
        assert_eq!(proper_subfield_norm_annihilates(7, 5, 4, 2), Some(true));
        assert_eq!(proper_subfield_norm_annihilates(7, 13, 3, 1), Some(false));
        assert_eq!(proper_subfield_norm_annihilates(7, 5, 4, 3), None);
    }

    fn incomplete_cover() -> CoverCertificate {
        CoverCertificate {
            extension_degree: 3,
            source_genus: 1,
            cover_genus: 7,
            cover_degree: 2,
            explicit_equations: false,
            geometrically_irreducible: true,
            resolution_constructed: false,
            nonconstant_map: true,
            correspondence_semantics_pinned: false,
            exceptional_branches_covered: false,
            jacobian_transport_constructed: false,
            target_descent_constructed: false,
            arbitrary_out_of_base_targets: false,
            shared_linear_algebra: false,
            common_certified_rank: false,
            complete_cost_ledger: false,
        }
    }

    #[test]
    fn cover_existence_does_not_admit_an_attack() {
        let b = incomplete_cover().blockers();
        assert!(b.contains(&CoverBlocker::MissingEquations));
        assert!(b.contains(&CoverBlocker::MissingResolution));
        assert!(b.contains(&CoverBlocker::MissingTransport));
        assert!(b.contains(&CoverBlocker::MissingTargetDescent));
        assert!(b.contains(&CoverBlocker::IncompleteCost));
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
    fn native_rank_is_allowed_but_shared_rank_requires_compatibility() {
        let mut c = incomplete_cover();
        assert!(!c.blockers().contains(&CoverBlocker::IncompatibleRank));
        c.shared_linear_algebra = true;
        assert!(c.blockers().contains(&CoverBlocker::IncompatibleRank));
    }

    #[test]
    fn prime_field_arithmetic_handles_two_and_rejects_composites() {
        assert_eq!(ToyField::new(2).pow(1, 0), 1);
        assert_eq!(ToyField::new(5).order(2), Some(4));
        assert!(std::panic::catch_unwind(|| ToyField::new(15)).is_err());
    }

    #[test]
    fn toy_factorization_preserves_prime_powers_and_rejects_zero() {
        let f = toy_factor(2 * 2 * 3 * 5 * 5 * 5);
        assert_eq!(f.get(&2), Some(&2));
        assert_eq!(f.get(&3), Some(&1));
        assert_eq!(f.get(&5), Some(&3));
        assert!(std::panic::catch_unwind(|| toy_factor(0)).is_err());
    }
}
