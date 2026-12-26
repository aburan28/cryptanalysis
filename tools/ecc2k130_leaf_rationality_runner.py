"""Prospectively capped exact leaf-rationality controls."""

import os
import sys
from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/leaf-rationality-controls"
controls.FILTERS = {
    "guard": "cryptanalysis::projected_five_union_sat::tests::leaf_rationality_guard_blocks_only_impossible_assigned_support",
    "lifts": "cryptanalysis::projected_five_union_sat::tests::leaf_rationality_exactly_distinguishes_weight_five_lifts",
    "constructed_positive": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_target_root_leaf_filtered_fixed_witness_replays",
    "altered_negative": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_target_root_leaf_filtered_fixed_witness_replays",
}


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in controls.FILTERS:
        raise SystemExit("usage: ecc2k130_leaf_rationality_runner.py NAME TEST_BINARY")
    if sys.argv[1] == "constructed_positive":
        os.environ["ECC2K130_XOR_CONTROL"] = "positive"
    elif sys.argv[1] == "altered_negative":
        os.environ["ECC2K130_XOR_CONTROL"] = "negative"
    controls.main()
