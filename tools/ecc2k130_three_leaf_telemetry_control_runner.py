"""Frozen opt-in native SAT telemetry controls."""

import os
from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/three-leaf-telemetry-controls"
controls.FILTERS = {
    "telemetry_sat": "cryptanalysis::sat::tests::telemetry_preserves_sat_and_unsat_answers",
    "telemetry_fixed": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_lazy_three_leaf_bridge_fixed_witness_replays",
}


if __name__ == "__main__":
    os.environ["ECC2K130_SAT_TELEMETRY"] = "1"
    controls.main()
