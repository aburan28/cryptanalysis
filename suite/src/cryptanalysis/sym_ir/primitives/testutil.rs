//! Shared helpers for the in-file fidelity tests of the WP6 primitives.

use rand::rngs::SmallRng;
use rand::{Rng, SeedableRng};

/// Number of seeded random (key, block) pairs per fidelity gate.
pub(crate) const RANDOM_PAIRS: usize = 1000;

/// Deterministic generator for test family `tag`.
pub(crate) fn rng(tag: u64) -> SmallRng {
    SmallRng::seed_from_u64(0x6B96_0000_0000_0000 ^ tag)
}

/// `n` random bytes.
pub(crate) fn rand_vec(r: &mut SmallRng, n: usize) -> Vec<u8> {
    let mut v = vec![0u8; n];
    r.fill(&mut v[..]);
    v
}

/// Decode a hex string written in the papers' big-endian integer notation
/// and reverse the whole byte string, giving the little-endian byte layout
/// of the Simon/Speck descriptions (words little-endian, `y` first).
pub(crate) fn rev(s: &str) -> Vec<u8> {
    let mut v = hex::decode(s).unwrap();
    v.reverse();
    v
}

/// Decode a hex string.
pub(crate) fn h(s: &str) -> Vec<u8> {
    hex::decode(s).unwrap()
}
