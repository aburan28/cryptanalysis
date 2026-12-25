"""Frozen exact controls for the one-split Karatsuba product backend."""

from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/karatsuba128"
controls.FILTERS = {
    "product": "cryptanalysis::projected_weight_sat::tests::exact_karatsuba128_product_matches_reference_and_rejects_mutation",
    "two_arm_fixed": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_two_arm_karatsuba128_fixed_witness_replays",
}


if __name__ == "__main__":
    controls.main()
