"""Frozen exact three-leaf group-root bridge controls for ECC2K-130."""

from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/three-leaf-bridge"
controls.FILTERS = {
    "finite_roots": "cryptanalysis::projected_five_union_sat::tests::lazy_three_leaf_finite_roots_reject_mixtures",
    "two_arm_fixed": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_lazy_three_leaf_bridge_fixed_witness_replays",
    "finite_roots_repeat": "cryptanalysis::projected_five_union_sat::tests::lazy_three_leaf_finite_roots_reject_mixtures",
    "two_arm_fixed_repeat": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_lazy_three_leaf_bridge_fixed_witness_replays",
}


if __name__ == "__main__":
    controls.main()
