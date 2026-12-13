import importlib.util
import json
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_source_only_symmetric_recovery_tested",
    ROOT / "src" / "p224_source_only_symmetric_recovery.py",
)
recovery = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_source_only_symmetric_recovery_tested"] = recovery
SPEC.loader.exec_module(recovery)


def valid_transcript():
    lines = [
        "__JULIA_VERSION__",
        "1.11.7",
        "__NEMO_VERSION__",
        "0.57.2",
        "__GROEBNER_VERSION__",
        "0.10.12",
        "__CONTROL_OK__",
        "__GB_SECONDS__",
        "12.5",
        "__GB_LENGTH__",
        "7",
        "__QUOTIENT_DIMENSION__",
        "2",
        "__CHARPOLY_DEGREE__",
        "2",
        "__SEPARATING_SEED__",
        "1",
    ]
    for root in (1, 2):
        values = ";".join(
            ",".join(
                str(100 * root + 10 * coordinate + limb) for limb in range(6)
            )
            for coordinate in range(7)
        )
        lines.append(f"ROOT[{root}]={values}")
    lines.extend(["__ROOT_COUNT__", "2", "__SOLVER_OK__"])
    return "\n".join(lines) + "\n"


def test_matching_grade_cannot_restore_blinding(tmp_path):
    grade = {
        "format": "nist-p224-interpolation-destination-orientation-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "checks": {"synthetic": True},
        "orientation": {"selected_divisor_sha256": {recovery.TARGET: "synthetic"}},
    }
    (tmp_path / "p224_interpolation_destination_orientation.json").write_text(
        json.dumps(grade)
    )
    result = recovery.post_selection_grade(tmp_path, "synthetic")
    assert result["selected_digest_agrees"]
    assert result["operator_saw_expected_digest_before_selection"]
    assert result["blind_holdout"] is False
    assert "opened_after_selection" not in result


def test_frozen_source_only_inputs_are_hash_bound():
    paths = recovery.input_paths(ROOT / "artifacts")
    assert set(paths) == set(recovery.EXPECTED_INPUT_SHA256)
    assert {
        name: recovery.sha256(path) for name, path in paths.items()
    } == recovery.EXPECTED_INPUT_SHA256


def test_two_root_coefficient_field_transcript_parses(tmp_path):
    path = tmp_path / "fresh.stdout.log"
    path.write_text(valid_transcript())
    parsed = recovery.parse_solver_output(path)
    assert parsed["quotient_dimension"] == 2
    assert parsed["charpoly_degree"] == 2
    assert len(parsed["primitive_roots"]) == 2
    assert all(len(root) == 7 for root in parsed["primitive_roots"])
    assert all(
        len(coordinate) == 6
        for root in parsed["primitive_roots"]
        for coordinate in root
    )


def test_wrong_quotient_dimension_rejects(tmp_path):
    path = tmp_path / "wrong-dimension.stdout.log"
    path.write_text(
        valid_transcript().replace(
            "__QUOTIENT_DIMENSION__\n2", "__QUOTIENT_DIMENSION__\n12"
        )
    )
    with pytest.raises(ValueError, match="not two distinct roots"):
        recovery.parse_solver_output(path)


@pytest.mark.parametrize(
    "name",
    [
        "p224_interpolation_root_two_p_plus_r.json",
        "p224_interpolation_destination_orientation.json",
        "p224_rational_translated_atlas.json",
        "retained.basis.txt",
        "retained.roots.log",
    ],
)
def test_retained_target_inputs_reject(name):
    with pytest.raises(ValueError, match="forbidden retained target input"):
        recovery.reject_forbidden_input(Path(name))


def test_fresh_operational_paths_are_not_target_inputs():
    for name in (
        "two_p_plus_r.symmetric.jl",
        "two_p_plus_r.symmetric.stdout.log",
        "two_p_plus_r.symmetric.stderr.log",
        "metadata.json",
        "execution.json",
    ):
        recovery.reject_forbidden_input(Path(name))
