import importlib.util
import json
import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_rational_translated_atlas",
    ROOT / "src" / "p224_rational_translated_atlas.py",
)
atlas = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = atlas
SPEC.loader.exec_module(atlas)


class RationalTranslatedAtlasTests(unittest.TestCase):
    def test_frozen_v3_boundary_hash_is_exact(self):
        self.assertEqual(
            atlas.v2.sha256(atlas.V3_ARTIFACT),
            atlas.V3_ARTIFACT_SHA256,
        )

    def test_frozen_boundary_has_only_the_two_P_rows(self):
        result = json.loads(atlas.V3_ARTIFACT.read_text())
        failed = {
            (row["fixture"], row["orientation"], row["error_message"])
            for row in result["strict_replay"]["rows"]
            if not row["chart_defined"]
        }
        self.assertEqual(
            failed,
            {
                (
                    "P",
                    "selected",
                    "fixed minor determinant vanished at column 29",
                ),
                (
                    "P",
                    "alternate",
                    "fixed minor determinant vanished at column 27",
                ),
            },
        )


if __name__ == "__main__":
    unittest.main()
