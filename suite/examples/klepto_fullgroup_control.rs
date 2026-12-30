//! Command-line replay of the fixed synthetic full-group Elligator sampler.

use cryptanalysis_suite::cryptanalysis::klepto_asa::sample_fullgroup_rep;
use rand::{rngs::StdRng, SeedableRng};

fn main() {
    let mut rng = StdRng::from_seed([0x42u8; 32]);
    for case in 0..4 {
        let sample = sample_fullgroup_rep(&mut rng);
        println!(
            "case={case} attempts={} scalar_draws={} torsion_index={}",
            sample.attempts, sample.scalar_draws, sample.torsion_index
        );
    }
}
