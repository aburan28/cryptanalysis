"""Capped schoolbook control on the new opt-in Karatsuba test binary."""

from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/karatsuba-union"
controls.FILTERS = {
    "schoolbook_control": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_two_arm_fixed_witness_replays"
}


if __name__ == "__main__":
    controls.main()
