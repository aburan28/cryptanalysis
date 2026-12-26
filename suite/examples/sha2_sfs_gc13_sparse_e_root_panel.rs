//! Leave-one-condition-out root panel for the shifted SHA-256 path.
//! Protocol: research/sha2_sfs_local27_20261226/GC13_SPARSE_E_ROOT_PROTOCOL.md.
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    propagate, sfs_start, Chaining,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::{GcWord, Sha2Params};
use serde_json::json;

fn main() {
    let p = Sha2Params::sha256();
    for mask in 0u8..16 {
        let delta = 1u32;
        let mut target = sfs_start(&p, 13, &[3, 11, 12], &Chaining::Free);
        target.set_word(target.id_w(3), &GcWord::from_pair(0, delta as u64, 32));
        for t in 0..13 {
            if ![3, 4].contains(&t) { target.set_word(target.id_a(t), &GcWord::equal(32)); }
            if !(3..=8).contains(&t) { target.set_word(target.id_e(t), &GcWord::equal(32)); }
        }
        for t in [3, 4] { target.add_modular_difference(target.id_a(t), delta as u64); }
        for t in [3, 8] { target.add_modular_difference(target.id_e(t), delta as u64); }
        target.add_modular_difference(target.id_w(11), p.sigma0_small(1).wrapping_neg() & 0xffff_ffff);
        target.add_modular_difference(target.id_w(12), delta.wrapping_neg() as u64);
        for (bit, t) in [4, 5, 6].into_iter().enumerate() {
            if mask & (1 << bit) != 0 { target.set_word(target.id_e(t), &GcWord::equal(32)); }
        }
        if mask & 8 != 0 { target.add_modular_difference(target.id_e(7), 2); }
        let result = propagate(&mut target);
        let conditions: Vec<_> = ["E4_equal", "E5_equal", "E6_equal", "dE7_2"]
            .into_iter()
            .enumerate()
            .filter_map(|(i, x)| (mask & (1 << i) != 0).then_some(x))
            .collect();
        println!("{}", json!({
            "schema": "sha2-sfs-gc13-sparse-e-root-panel/v1",
            "mask": mask,
            "conditions": conditions,
            "consistent": result.is_ok(),
            "census": target.bit_census(),
            "contradiction": result.err().map(|c| format!("{c:?}")),
        }));
    }
}
