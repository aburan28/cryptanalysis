import importlib.util
import hashlib
import json
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock


ROOT = Path(__file__).parents[1]


def load_module(name):
    specification = importlib.util.spec_from_file_location(
        name, ROOT / "src" / f"{name}.py"
    )
    module = importlib.util.module_from_spec(specification)
    assert specification.loader is not None
    sys.modules[name] = module
    specification.loader.exec_module(module)
    return module


recovery = load_module("bitangent_recovery")
p224 = load_module("p224_bitangent_recovery")
p256 = load_module("p256_full_bitangents")


class BitangentRecoveryTests(unittest.TestCase):
    def test_resultant_on_prime_field(self):
        field = recovery.ft.nist.FFContext(7, [0, 1])
        # f(a,b)=b-a and g(a,b)=b-1 have common b exactly at a=1.
        first = {(0, 1): field.one, (1, 0): -field.one}
        second = {(0, 1): field.one, (0, 0): -field.one}
        resultant = recovery.resultant(first, second, field)
        self.assertFalse(resultant[0] + resultant[1])
        self.assertTrue(resultant[0])

    @unittest.skipUnless(
        importlib.util.find_spec("flint"), "python-flint is an exact-replay dependency"
    )
    def test_root_backend_on_prime_field(self):
        field = recovery.ft.nist.FFContext(7, [0, 1])
        roots = recovery.FlintRootFinder().roots(
            [-field.one, field.zero, field.one], field
        )
        self.assertEqual({value.coeffs[0] for value in roots}, {1, 6})

    def test_p256_certificate_uses_reusable_recovery(self):
        sentinel = {(1, 2, 3)}
        metadata = {"resultant_degree": 9, "distinct_resultant_roots": 4}
        with mock.patch.object(
            p256.br, "recover_affine_lines", return_value=(sentinel, metadata)
        ) as affine:
            lines, translated = p256.affine_lines("quartic", "field")
        self.assertEqual(lines, sentinel)
        self.assertEqual(
            translated,
            {"resultant_degree": 9, "distinct_resultant_roots_in_f_p3": 4},
        )
        affine.assert_called_once_with("quartic", "field")

        with mock.patch.object(
            p256.br, "recover_infinite_lines", return_value=sentinel
        ) as infinite:
            self.assertEqual(p256.infinite_lines("quartic", "field"), sentinel)
        infinite.assert_called_once_with("quartic", "field")

    def test_p224_preflight_does_not_factor_target(self):
        with mock.patch.object(
            p224.recovery,
            "recover_all_bitangents",
            side_effect=AssertionError("target factorization must not run"),
        ) as exact_recovery:
            result = p224.build_preflight()
        exact_recovery.assert_not_called()
        self.assertEqual(result["quartic_term_count"], 15)
        self.assertEqual(result["field_degree"], 3)
        self.assertTrue(result["three_distinct_frobenius_conjugates"])
        self.assertTrue(result["cubic_frobenius_closes"])
        self.assertTrue(result["quartic_coefficients_fixed_by_frobenius"])
        self.assertTrue(result["retained_rational_bitangent_x_equals_zero"])
        self.assertFalse(result["target_factorization_executed"])

    def test_p224_checkpoint_failure_stops_before_recovery(self):
        failure = SimpleNamespace(
            returncode=2,
            stdout="",
            stderr="no checkpoint upload transport",
        )
        with mock.patch.object(p224.subprocess, "run", return_value=failure) as run:
            with self.assertRaisesRegex(RuntimeError, "P-224 recovery not started"):
                p224.require_checkpoint()
        run.assert_called_once()

    def test_p224_exact_entrypoint_checks_checkpoint_before_factorization(self):
        with mock.patch.object(
            p224, "require_checkpoint", side_effect=RuntimeError("checkpoint blocked")
        ) as checkpoint, mock.patch.object(
            p224.recovery, "recover_all_bitangents"
        ) as exact_recovery:
            with self.assertRaisesRegex(RuntimeError, "checkpoint blocked"):
                p224.recover_p224_bitangents()
        checkpoint.assert_called_once_with()
        exact_recovery.assert_not_called()

    def test_p224_recovered_artifact_directly_verifies(self):
        artifact_path = ROOT / "artifacts" / "p224_unlabelled_bitangents.json"
        artifact = json.loads(artifact_path.read_text())
        _, curve, field, quartic = p224.load_accepted_quartic()
        lines = {
            recovery.normalize_line(
                tuple(
                    field.e([int(value, 16) for value in coefficient])
                    for coefficient in row["coefficients"]
                ),
                field,
            )
            for row in artifact["lines"]
        }
        self.assertEqual(artifact["format"], "p224-unlabelled-bitangent-recovery-v1")
        self.assertEqual(len(lines), 28)
        self.assertEqual(artifact["affine_line_count"], 27)
        self.assertEqual(artifact["infinite_line_count"], 1)
        self.assertEqual(
            artifact["quartic_sha256"],
            hashlib.sha256(p224.QUARTIC_PATH.read_bytes()).hexdigest(),
        )
        self.assertTrue(
            all(p224.ft.line_is_bitangent(quartic, line, field) for line in lines)
        )
        frobenius_lines = {
            recovery.normalize_line(
                tuple(coefficient ** curve["p"] for coefficient in line), field
            )
            for line in lines
        }
        self.assertEqual(frobenius_lines, lines)
        self.assertEqual(
            sum(
                recovery.normalize_line(
                    tuple(coefficient ** curve["p"] for coefficient in line), field
                )
                == line
                for line in lines
            ),
            1,
        )


if __name__ == "__main__":
    unittest.main()
