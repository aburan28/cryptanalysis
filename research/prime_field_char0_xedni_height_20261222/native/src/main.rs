#![forbid(unsafe_code)]

use char0_xedni_height::{result_to_json, run_experiment, SeedsConfig};

fn main() {
    let cfg = SeedsConfig::default();
    let res = run_experiment(&cfg);
    print!("{}", result_to_json(&res));
}
