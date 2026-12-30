//! Exhaustive fixed eight-torsion Elligator inverse control.

use cryptanalysis_suite::cryptanalysis::klepto_asa::fullgroup_control;
use serde_json::json;

fn main() {
    let in_image: Vec<bool> = (0u8..8)
        .map(|index| fullgroup_control(0, index, 40))
        .collect();
    let count = in_image.iter().filter(|accepted| **accepted).count();
    println!(
        "{}",
        json!({"schema": "klepto-elligator-torsion-image-v1", "in_image": in_image, "count": count})
    );
}
