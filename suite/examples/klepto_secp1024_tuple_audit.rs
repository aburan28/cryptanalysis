//! Deterministic replay of the user-paper secp1024k1-B tuple checks.

use cryptanalysis_suite::cryptanalysis::klepto_asa::secp1024_tuple::audit_paper_tuple;

fn main() {
    let result = audit_paper_tuple().expect("paper tuple audit failed");
    println!("{result}");
}
