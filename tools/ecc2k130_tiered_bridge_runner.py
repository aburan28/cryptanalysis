"""Capped controls for the prospective tiered target-root search."""

import os
import sys
from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/tiered-bridge-controls"
controls.FILTERS = {
    "tier_order": "cryptanalysis::sat::tests::branch_priority_tiers_order_free_variables_and_preserve_xor_answers",
    "constructed_positive": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_target_root_tiered_fixed_witness_replays",
    "altered_negative": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_target_root_tiered_fixed_witness_replays",
}


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in controls.FILTERS:
        raise SystemExit("usage: ecc2k130_tiered_bridge_runner.py NAME TEST_BINARY")
    if sys.argv[1] == "constructed_positive":
        os.environ["ECC2K130_XOR_CONTROL"] = "positive"
    elif sys.argv[1] == "altered_negative":
        os.environ["ECC2K130_XOR_CONTROL"] = "negative"
    controls.main()
