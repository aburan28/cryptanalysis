"""Frozen exact group-root bridge controls for ECC2K-130."""

from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/lazy-first-bridge"
controls.FILTERS = {
    "root_clauses": "cryptanalysis::projected_five_union_sat::tests::lazy_first_bridge_guarded_roots_reject_bitwise_mixtures",
    "two_arm_fixed": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_lazy_first_bridge_fixed_witness_replays",
    "two_arm_fixed_amended": "cryptanalysis::projected_five_union_sat::tests::exact_union_five_s3_lazy_first_bridge_fixed_witness_replays",
}


if __name__ == "__main__":
    controls.main()
