import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_weight_four_rational_roots_tested",
    ROOT / "src" / "p224_weight_four_rational_roots.py",
)
roots = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = roots
SPEC.loader.exec_module(roots)


class P224WeightFourRationalRootTests(unittest.TestCase):
    def paths(self, protocol=None):
        return (
            ROOT / "artifacts" / "p224_weight_four_rational_tian_systems.json",
            ROOT / "artifacts" / "p224_destination_weil_bridge.json",
            ROOT / "artifacts" / "p224_additive_source_fixtures.json",
            ROOT / "artifacts" / "p224_weight_four_rational_source_fixtures.json",
            protocol or ROOT / "WEIGHT_FOUR_RATIONAL_PROTOCOL.md",
        )

    def test_committed_metadata_validates_in_frozen_order(self):
        metadata, rows = roots.validate_metadata(*self.paths())
        self.assertEqual(list(rows), list(roots.FIXTURE_ORDER))
        self.assertEqual(len(metadata["systems"]), 6)
        self.assertFalse(metadata["all_systems_solved"])

    def test_changed_protocol_binding_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            protocol = Path(directory) / "WEIGHT_FOUR_RATIONAL_PROTOCOL.md"
            protocol.write_text(
                (ROOT / "WEIGHT_FOUR_RATIONAL_PROTOCOL.md").read_text()
                + "\nchanged\n"
            )
            with self.assertRaisesRegex(ValueError, "unqualified"):
                roots.validate_metadata(*self.paths(protocol))


if __name__ == "__main__":
    unittest.main()
