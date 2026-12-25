use std::error::Error;
use std::fs;

use cryptanalysis_suite::cryptanalysis::ic_boundary::PrimePoint;
use cryptanalysis_suite::cryptanalysis::mw_lattice_lift::{target_panel, LatticeCell};
use serde_json::{json, Value};

const P11_D6: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../research/mw_lattice_lift_20261222/inputs/s_11_6.txt"
));
const P47_D12: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../research/mw_lattice_lift_20261222/inputs/s_47_12.txt"
));
const P17_D18: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../research/mw_lattice_lift_20261222/inputs/s_17_18.txt"
));

fn point(point: PrimePoint) -> Value {
    json!([point.x, point.y])
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut arguments = std::env::args().skip(1);
    let output = arguments
        .next()
        .ok_or("usage: mw_lattice_lift_controls OUTPUT.json CHECKPOINT_RECEIPT")?;
    let checkpoint_receipt = arguments
        .next()
        .ok_or("the exact successful Git checkpoint receipt is required")?;
    let mut rows = Vec::new();
    for (p, d, input) in [(11, 6, P11_D6), (47, 12, P47_D12), (17, 18, P17_D18)] {
        let cell = LatticeCell::from_archived(p, d, input)?;
        for replicate in ["r0", "r1", "r2", "r3", "r4", "r5", "r6", "r7"] {
            let panel = target_panel(&cell, 2, replicate)?;
            let rejected = cell.validate_target(2, panel.invalid).is_err();
            if !rejected {
                return Err("honest-derived invalid target was accepted".into());
            }
            if panel.invalid_affine_index < panel.honest_affine_index {
                return Err("invalid target precedes its honest source".into());
            }
            rows.push(json!({
                "p": p,
                "d": d,
                "t0": 2,
                "U": cell.unknown_count(),
                "replicate": replicate,
                "kind": "invalid_target",
                "source_honest_target": point(panel.honest),
                "source_honest_affine_index": panel.honest_affine_index,
                "derived_invalid_target": point(panel.invalid),
                "derived_invalid_affine_index": panel.invalid_affine_index,
                "derivation": "start at selected honest index, try y+1 mod p, then scan subsequent affine points",
                "rejected": rejected,
            }));
        }

        let panel = target_panel(&cell, 2, "r0")?;
        let mut report = cell.enumerate(2, Some(panel.planted))?;
        cell.certify_matches(2, panel.planted, &mut report)?;
        let expected_certificates = report.matching_sections.len() as u64;
        if report.output_certificates != expected_certificates
            || report.output_certificate_operations != 14 * expected_certificates
            || cell.setup_costs.polynomial_multiplications != 8 * cell.sections.len() as u64
        {
            return Err("corrected counter witness is inconsistent".into());
        }
        rows.push(json!({
            "p": p,
            "d": d,
            "t0": 2,
            "U": cell.unknown_count(),
            "kind": "certificate_counter_witness",
            "target": point(panel.planted),
            "matching_sections": report.matching_sections,
            "setup_parsed_sections": cell.setup_costs.parsed_sections,
            "setup_polynomial_multiplications": cell.setup_costs.polynomial_multiplications,
            "surface_ratfn_mul_calls": 4,
            "poly_mul_calls_per_ratfn_mul": 2,
            "surface_poly_mul_calls": 8,
            "degree_bound_checks": 2,
            "fibre_coordinate_evaluations": 2,
            "fibre_membership_checks": 1,
            "surface_identity_checks": 1,
            "output_certificates": report.output_certificates,
            "output_certificate_operations_per_match": 14,
            "output_certificate_operations": report.output_certificate_operations,
            "fibre_group_operations": report.fibre_group_operations,
        }));
    }
    let document = json!({
        "schema": "mw-lattice-lift-controls/v3",
        "study_id": "mw-lattice-lift-20261222-controls-v3",
        "amendment": "research/mw_lattice_lift_20261222/AMENDMENT-20261223-controls.md",
        "parent_evidence": {
            "path": "benchmarks/20261223-mw-lattice-lift-complete/results.json",
            "sha256": "ae8f1517e9f2b3f374156c3b29b060c84a95aa3344b77ee5e9d7aaec7bf04420",
            "preserved": true,
            "complete_cold_ols": 1.5928754980877462,
            "bootstrap_95_interval": [1.5924945156122436, 1.593410135343845],
            "cold_gate": "COLD_SLOPE_AT_OR_ABOVE_1_2",
            "wall_time_remeasured": false
        },
        "counter_semantics": {
            "polynomial_multiplications": "exact Poly::mul call count",
            "per_surface_check": "4 RatFn::mul calls x 2 Poly::mul calls = 8 Poly::mul calls",
            "per_output_certificate": "8 Poly::mul + 2 degree checks + 2 fibre evaluations + 1 fibre membership + 1 surface identity = 14",
            "diagnostic_erratum": "v2 hardcoded values 5 and 11 are incorrect; counters only, no wall-result change"
        },
        "checkpoint": {
            "push_command": "CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push",
            "gate_command": "CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate",
            "receipt": checkpoint_receipt,
            "transport": "git"
        },
        "rows": rows,
        "empirical_status": "[pcc:unverified]"
    });
    fs::write(&output, serde_json::to_string_pretty(&document)? + "\n")?;
    println!("wrote {output}");
    Ok(())
}
