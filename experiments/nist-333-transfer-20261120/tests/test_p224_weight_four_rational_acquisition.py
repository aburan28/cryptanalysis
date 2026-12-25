import importlib.util
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_weight_four_rational_acquisition_tested",
    ROOT / "src" / "p224_weight_four_rational_acquisition.py",
)
acquisition = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = acquisition
SPEC.loader.exec_module(acquisition)


class P224WeightFourRationalAcquisitionTests(unittest.TestCase):
    def paths(self, roots_dir=None):
        return (
            ROOT
            / "artifacts"
            / "p224_weight_four_rational_source_fixtures.json",
            ROOT / "artifacts" / "p224_weight_four_rational_tian_systems.json",
            ROOT / "WEIGHT_FOUR_RATIONAL_PROTOCOL.md",
            roots_dir or ROOT / "artifacts",
        )

    def test_committed_certificate_is_current(self):
        expected = json.loads(
            (
                ROOT
                / "artifacts"
                / "p224_weight_four_rational_root_acquisition.json"
            ).read_text()
        )
        actual = acquisition.build_certificate(*self.paths())
        self.assertEqual(actual, expected)
        self.assertEqual(actual["verified_root_count"], 72)
        self.assertEqual(actual["divisor_sign_candidate_count"], 12)

    def test_failed_root_check_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            roots_dir = Path(directory)
            for name in acquisition.roots.FIXTURE_ORDER:
                source = (
                    ROOT
                    / "artifacts"
                    / f"p224_weight_four_rational_root_{name.lower()}.json"
                )
                shutil.copy2(source, roots_dir / source.name)
            path = roots_dir / "p224_weight_four_rational_root_three_q.json"
            value = json.loads(path.read_text())
            value["checks"]["all_original_equations_zero"] = False
            path.write_text(json.dumps(value))
            with self.assertRaisesRegex(ValueError, "unqualified"):
                acquisition.build_certificate(*self.paths(roots_dir))


if __name__ == "__main__":
    unittest.main()
