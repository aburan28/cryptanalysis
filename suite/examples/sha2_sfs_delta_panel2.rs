//! Root screen for ten {4,12,13} message-difference choices.
//! Protocol: research/sha2_sfs_local27_20261226/DELTA_PANEL2_PROTOCOL.md.

use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    propagate, sfs_start, Chaining,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::dense_lc::DELTA;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::{
    GcWord, Sha2Params,
};
use serde_json::json;

fn main() {
    let p = Sha2Params::sha256();
    let mut rows = Vec::new();
    for delta in [
        DELTA,
        1u32,
        2,
        3,
        5,
        7,
        15,
        0x0001_0001,
        0x0101_0101,
        0x5555_5555,
    ] {
        let ds0 = p.sigma0_small(delta as u64) as u32;
        let m1 = [0u64; 16];
        let mut m2 = m1;
        m2[4] = delta as u64;
        m2[12] = ds0.wrapping_neg() as u64;
        m2[13] = delta.wrapping_neg() as u64;
        let w1 = p.expand(&m1, 28);
        let w2 = p.expand(&m2, 28);
        assert!((14..27).all(|t| w1[t] == w2[t]));
        assert_ne!(w1[27], w2[27]);
        let mut ch = sfs_start(&p, 14, &[4, 12, 13], &Chaining::Free);
        ch.set_word(ch.id_w(4), &GcWord::from_pair(0, delta as u64, 32));
        for t in 0..14 {
            if ![4, 5].contains(&t) {
                ch.set_word(ch.id_a(t), &GcWord::equal(32));
            }
            if !(4..=9).contains(&t) {
                ch.set_word(ch.id_e(t), &GcWord::equal(32));
            }
        }
        for t in [4, 5] {
            ch.add_modular_difference(ch.id_a(t), delta as u64);
        }
        for t in [4, 9] {
            ch.add_modular_difference(ch.id_e(t), delta as u64);
        }
        ch.add_modular_difference(ch.id_w(12), ds0.wrapping_neg() as u64);
        ch.add_modular_difference(ch.id_w(13), delta.wrapping_neg() as u64);
        let result = propagate(&mut ch);
        rows.push(match result {
            Ok(st) => json!({
                "delta": delta,
                "sigma0_delta": ds0,
                "d12": ds0.wrapping_neg(),
                "d13": delta.wrapping_neg(),
                "schedule_equal_14_through_26": true,
                "schedule_differs_27": true,
                "result": "propagated",
                "census": ch.bit_census(),
                "revisions": st.revisions,
            }),
            Err(c) => json!({
                "delta": delta,
                "sigma0_delta": ds0,
                "result": "contradiction",
                "detail": format!("{c:?}"),
            }),
        });
    }
    assert_eq!(rows[0]["sigma0_delta"], json!(DELTA));
    assert_eq!(rows[0]["census"], json!([314, 6, 1248, 32]));
    assert_eq!(rows[1]["census"], json!([300, 6, 1262, 32]));
    println!(
        "{}",
        json!({"schema":"sha2-sfs-delta-panel2/v1", "rows":rows})
    );
}
