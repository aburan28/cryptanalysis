//! Root propagation comparison for necessary first-round modular differences.
//! Protocol: research/sha2_sfs_local27_20261226/GC14_ROOT_COMPARE_PROTOCOL.md.

use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    propagate, sfs_start, Chaining,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::dense_lc::DELTA;
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::{
    GcWord, Sha2Params,
};
use serde_json::json;

fn template(
    p: &Sha2Params,
    early: bool,
) -> cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::Characteristic
{
    let mut ch = sfs_start(p, 14, &[4, 12, 13], &Chaining::Free);
    ch.set_word(ch.id_w(4), &GcWord::from_pair(0, DELTA as u64, 32));
    for t in 0..14 {
        if ![4, 5].contains(&t) {
            ch.set_word(ch.id_a(t), &GcWord::equal(32));
        }
        if !(4..=9).contains(&t) {
            ch.set_word(ch.id_e(t), &GcWord::equal(32));
        }
    }
    ch.add_modular_difference(ch.id_a(5), DELTA as u64);
    ch.add_modular_difference(ch.id_e(9), DELTA as u64);
    if early {
        ch.add_modular_difference(ch.id_a(4), DELTA as u64);
        ch.add_modular_difference(ch.id_e(4), DELTA as u64);
    }
    for t in [12, 13] {
        ch.add_modular_difference(ch.id_w(t), DELTA.wrapping_neg() as u64);
    }
    ch
}

fn main() {
    let p = Sha2Params::sha256();
    let mut base = template(&p, false);
    let mut early = template(&p, true);
    let a = propagate(&mut base);
    let b = propagate(&mut early);
    let (Ok(a), Ok(b)) = (a, b) else {
        println!(
            "{}",
            json!({"schema":"sha2-sfs-gc14-root-compare/v1","result":"contradiction"})
        );
        return;
    };
    let mut changed = 0usize;
    let mut changed_a4 = 0usize;
    let mut changed_e4 = 0usize;
    for t in -4..14 {
        let aid = base.id_a(t);
        let eid = base.id_e(t);
        let ax = base.word(aid);
        let ay = early.word(aid);
        let ex = base.word(eid);
        let ey = early.word(eid);
        for i in 0..32 {
            if ax.bits[i] != ay.bits[i] {
                changed += 1;
                if t == 4 {
                    changed_a4 += 1;
                }
            }
            if ex.bits[i] != ey.bits[i] {
                changed += 1;
                if t == 4 {
                    changed_e4 += 1;
                }
            }
        }
    }
    for t in 0..14 {
        let x = base.word(base.id_w(t));
        let y = early.word(early.id_w(t));
        changed += (0..32).filter(|&i| x.bits[i] != y.bits[i]).count();
    }
    println!(
        "{}",
        json!({
            "schema":"sha2-sfs-gc14-root-compare/v1",
            "result":"propagated",
            "base_census":base.bit_census(),
            "early_census":early.bit_census(),
            "changed_primary_bit_masks":changed,
            "changed_a4_bit_masks":changed_a4,
            "changed_e4_bit_masks":changed_e4,
            "base_revisions":a.revisions,
            "early_revisions":b.revisions
        })
    );
}
