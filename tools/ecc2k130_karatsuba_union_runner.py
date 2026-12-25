"""Capped whole-circuit exact control for the optional Karatsuba backend."""

from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/karatsuba-union"
controls.FILTERS = {
    "two_arm_fixed": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_two_arm_karatsuba_fixed_witness_replays"
}


if __name__ == "__main__":
    controls.main()
