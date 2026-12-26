//! Both-sign propagation at the retained E4–E6-equal root.
//! Protocol: research/sha2_sfs_local27_20261226/GC13_E456_SIGN_PROTOCOL.md.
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
    assert_eq!(row["outcome"], "Contradiction");
    assert_eq!(row["exhausted"], true);
    let p = Sha2Params::sha256();
    let mut root = Characteristic::parse(&p, row["final_characteristic"].as_str().unwrap()).unwrap();
    assert_eq!(root.steps(), 13);
    assert_eq!(root.bit_census(), (203, 6, 1259, 36));
    propagate(&mut root).unwrap();
    let mut probes = 0;
    for t in 0..13 {
        for name in [format!("A{t}"), format!("E{t}"), format!("W{t}")] {
            let id = root.word_id(&name).unwrap();
            for bit in 0..32 {
                if root.bit(id, bit) != Gc::DIFF { continue; }
                let mut ok = Vec::new();
                for (label, sign) in [("u", Gc::UP), ("n", Gc::DOWN)] {
                    let mut trial = root.clone();
                    trial.set_bit(id, bit, sign);
                    ok.push((label, propagate(&mut trial).is_ok()));
                    probes += 1;
                }
                println!("{}", json!({"schema":"sha2-sfs-e456-sign-probe/v1", "word":name, "bit":bit, "signs":ok}));
            }
        }
    }
    eprintln!("probes={probes}");
}
