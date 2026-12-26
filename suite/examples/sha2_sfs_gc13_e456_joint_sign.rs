//! Joint forced signs at the retained E4–E6-equal root.
//! Protocol: research/sha2_sfs_local27_20261226/GC13_E456_JOINT_PROTOCOL.md.
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::characteristic_search::{
    propagate, Characteristic,
};
use cryptanalysis_suite::cryptanalysis::sym_techniques::hash::local_collision::{Gc, Sha2Params};
use serde_json::{json, Value};

fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 2);
    let data = std::fs::read_to_string(&args[1]).unwrap();
    let row: Value = serde_json::from_str(data.lines().last().unwrap()).unwrap();
    assert_eq!(row["label"], "target_13_e456_equal");
    let p = Sha2Params::sha256();
    let mut root = Characteristic::parse(&p, row["final_characteristic"].as_str().unwrap()).unwrap();
    assert_eq!(root.bit_census(), (203, 6, 1259, 36));
    propagate(&mut root).unwrap();
    let e3 = root.id_e(3);
    let e8 = root.id_e(8);
    assert_eq!(root.bit(e3, 0), Gc::DIFF);
    assert_eq!(root.bit(e8, 0), Gc::DIFF);
    for subset in [0u8, 1, 2, 3] {
        let mut trial = root.clone();
        if subset & 1 != 0 { trial.set_bit(e3, 0, Gc::DOWN); }
        if subset & 2 != 0 { trial.set_bit(e8, 0, Gc::DOWN); }
        let result = propagate(&mut trial);
        println!("{}", json!({"schema":"sha2-sfs-e456-joint-sign/v1", "subset":subset,
            "consistent":result.is_ok(), "census":trial.bit_census(),
            "contradiction":result.err().map(|c| format!("{c:?}"))}));
    }
}
