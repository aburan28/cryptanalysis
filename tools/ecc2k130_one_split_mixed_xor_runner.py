"""Frozen short-XOR lowering control for the one-split ECC2K-130 circuit."""

from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/one-split-mixed-xor"
controls.FILTERS = {
    "two_arm_fixed": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_two_arm_karatsuba128_mixed_xor_fixed_witness_replays",
}


if __name__ == "__main__":
    controls.main()
