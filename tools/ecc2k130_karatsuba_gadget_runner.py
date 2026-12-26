"""Run the frozen exact GF(2^131) product control under process limits."""

from pathlib import Path

import ecc2k130_fixed_target_s3_runner as controls


controls.OUT = Path(__file__).resolve().parents[1] / ".resume/karatsuba-gadget"
controls.FILTERS = {
    "product": "cryptanalysis::projected_weight_sat::tests::exact_karatsuba_product_matches_reference_and_rejects_mutation"
}


if __name__ == "__main__":
    controls.main()
