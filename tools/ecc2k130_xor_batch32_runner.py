"""Frozen small and exact-curve controls for deferred parity propagation."""

import os
import sys
from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/xor-batch32-controls"
controls.FILTERS = {
    "small_equivalence": "cryptanalysis::sat::tests::batched_xor_checks_parity_before_sat_and_matches_eager_answers",
    "constructed_positive": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_lazy_three_leaf_bridge_fixed_witness_replays",
    "altered_negative": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_lazy_three_leaf_bridge_fixed_witness_replays",
}


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in controls.FILTERS:
        raise SystemExit("usage: ecc2k130_xor_batch32_runner.py NAME TEST_BINARY")
    os.environ["ECC2K130_XOR_BATCH32"] = "1"
    if sys.argv[1] == "constructed_positive":
        os.environ["ECC2K130_XOR_CONTROL"] = "positive"
    elif sys.argv[1] == "altered_negative":
        os.environ["ECC2K130_XOR_CONTROL"] = "negative"
    controls.main()
