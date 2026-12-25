import hashlib
import json
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class P224WeightFourRationalOrientationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = (
            ROOT
            / "artifacts"
            / "p224_weight_four_rational_destination_orientation.json"
        )
        cls.result = json.loads(cls.path.read_text())

    def test_complete_unique_orientation(self):
        result = self.result
        self.assertEqual(
            result["format"],
            "nist-p224-weight-four-rational-destination-orientation-v1",
        )
        self.assertTrue(result["all_destination_signs_oriented"])
        self.assertTrue(all(result["checks"].values()))
        self.assertEqual(len(result["relations"]), 6)
        self.assertTrue(all(row["unique"] for row in result["relations"]))
        self.assertTrue(
            all(len(row["compatible_result_signs"]) == 1 for row in result["relations"])
        )
        self.assertEqual(
            len(result["orientation"]["selected_divisor_sha256"]), 23
        )
        self.assertEqual(
            len(result["orientation"]["new_alternate_divisor_sha256"]), 6
        )
        self.assertEqual(
            sum(row["operation"] == "add" for row in result["operations"]), 6
        )
        self.assertEqual(
            sum(row["operation"] == "equal" for row in result["operations"]),
            12,
        )

    def test_every_input_hash_is_current(self):
        for name, expected in self.result["input_sha256"].items():
            path = ROOT / name if name.endswith(".md") else ROOT / "artifacts" / name
            self.assertTrue(path.exists(), name)
            self.assertEqual(sha256(path), expected, name)


if __name__ == "__main__":
    unittest.main()
