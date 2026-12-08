import importlib.util
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_interpolation_acquisition_tested",
    ROOT / "src" / "p224_interpolation_acquisition.py",
)
acquisition = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = acquisition
SPEC.loader.exec_module(acquisition)


class P224InterpolationAcquisitionTests(unittest.TestCase):
    def paths(self, roots_dir=None):
        return (
            ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
            ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
            ROOT / "INTERPOLATION_FIXTURE_PROTOCOL.md",
            roots_dir or ROOT / "artifacts",
        )

    def test_committed_certificate_is_current(self):
        expected = json.loads(
            (
                ROOT
                / "artifacts"
                / "p224_interpolation_root_acquisition.json"
            ).read_text()
        )
        self.assertEqual(acquisition.build_certificate(*self.paths()), expected)

    def test_failed_root_check_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            roots_dir = Path(directory)
            for name in acquisition.roots.FIXTURE_ORDER:
                source = (
                    ROOT
                    / "artifacts"
                    / f"p224_interpolation_root_{name.lower()}.json"
                )
                shutil.copy2(source, roots_dir / source.name)
            path = roots_dir / "p224_interpolation_root_r.json"
            value = json.loads(path.read_text())
            value["checks"]["all_original_equations_zero"] = False
            path.write_text(json.dumps(value))
            with self.assertRaisesRegex(ValueError, "unqualified"):
                acquisition.build_certificate(*self.paths(roots_dir))


if __name__ == "__main__":
    unittest.main()
