"""Frozen product and full-circuit controls for threshold-32 Karatsuba."""

from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/karatsuba32"
controls.FILTERS = {
    "product": "cryptanalysis::projected_weight_sat::tests::exact_karatsuba32_product_matches_reference_and_rejects_mutation",
    "two_arm_fixed": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_two_arm_karatsuba32_fixed_witness_replays",
}


if __name__ == "__main__":
    controls.main()
