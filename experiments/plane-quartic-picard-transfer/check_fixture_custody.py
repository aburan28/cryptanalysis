#!/usr/bin/env python3
"""Validate exact F5 plane-quartic transfer fixture custody.

This checker verifies byte custody and selected semantic bindings.  It does not
reimplement plane-quartic Picard arithmetic or provide an independent
divisor-map oracle.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import sys
from pathlib import Path
from typing import Any, Callable


PRODUCER_COMMIT = "7050a0c72d49c900ca04cabe79bb08d0f4042931"
PICARD_SOURCE_SHA256 = (
    "8dedccaa260bcc6304a469c0d89b93d2650a443b5463c2912d896c3ed628c0b9"
)
ADAPTER_SOURCE_SHA256 = (
    "875b88dc6b29b6e21a0cfae04d016d4f1ab3fa0ee56d671db160825a5a0339a7"
)
CANONICAL_RESULT_SHA256 = (
    "59402cba0714679ee82ba9b5759bfab1524b36cedbbb67f0a716cf641e52afc6"
)
TARGET_MODEL_SHA256 = (
    "0388b21e05d1f549724ddbaa09467e992d75c51e9ce10f1afca24b685d2b2b97"
)
TARGET_EC1 = "EC1P3Cfphe20cb33f3186"
TARGET_ICV1 = "ICV1:fp-5:0:6:0:unk:unk:r:0388b21e05d1"
FAMILY = "prime_plane_quartic_picard_v1"
CANDIDATE_ID = (
    "urn:curve-transfer-sweep-map:1:sha256:"
    "7d83334a0dd571852c1887a446d20c1f9dcc068d4cc7466c37656c1bdb2092c2"
)

EXPECTED_RAW_SHA256 = {
    "f5-sweep-request.json": (
        "cb44477e474a07d4ad682829a2da85cff89b9af004dc4f77419d3c7c2c83d44c"
    ),
    "f5-sweep-result.json": (
        "93650a2ea8329cb9ea099d0358165bcffb7253248f740eb39114b6fe833800ed"
    ),
    "f5-sweep-verification.json": (
        "152c3282d2972217e5b19383a27cd91cb2a0fece4e212232b1007afa32da8401"
    ),
    "identity-certificate.json": (
        "227d6352a9ad1f938e9a3976d78bb7e1b4a2b51a2054fc479d73403ce0f3ffc3"
    ),
}

EXPECTED_LOCAL_SHA256 = {
    "suite/src/cryptanalysis/plane_quartic_pic.rs": PICARD_SOURCE_SHA256,
    "suite/src/cryptanalysis/plane_quartic_transfer.rs": ADAPTER_SOURCE_SHA256,
    "suite/research/ghs_cubic_genus3_build_20261012/results/"
    "run-20261013T0320Z.jsonl": (
        "d66aa9a65b87969fb289272724792dac47c8f500d3d96c79474c3fa6a06998a9"
    ),
    "suite/research/quartic_pic_canonical_20261018/results/v4_dump_q5.jsonl": (
        "be21ac07f7c5372b0ccb184df8a7fbced64d61791330e74db7eae9325c059344"
    ),
    "suite/research/quartic_pic_canonical_20261018/results/v4_dump_q7.jsonl": (
        "3f3367ccc9eb63bc0cda0758ab640bbad2755bb32b5109dee67a843a8aba31f5"
    ),
    "suite/research/quartic_pic_canonical_20261018/results/v4_dump_q11.jsonl": (
        "ea6f7e8df29940a1e30d32968f70adaadd2fdbb8d7dc65bf29bcdf509e617b9a"
    ),
    "suite/src/cryptanalysis/bielliptic_quartic.rs": (
        "5deecdb536ea3dc359f92e952c1661d1bc020ff6da473db3b82f30052dccaf23"
    ),
    "suite/src/bin/quartic_ic.rs": (
        "0f71936014b3ff54dacc9dc6b642c88bea60b70a658f6e42c467aab73f11a069"
    ),
}

MODULE_WIRING_PATH = "suite/src/cryptanalysis/mod.rs"
EXPECTED_MODULE_DECLARATIONS = (
    "pub mod plane_quartic_pic;",
    "pub mod plane_quartic_transfer;",
)
EXPECTED_MODULE_WIRING_BLOCK = (
    "pub mod petit_quisquater;",
    *EXPECTED_MODULE_DECLARATIONS,
    "pub mod pkm_criterion;",
)

EXPECTED_MODEL = {
    "v": "1",
    "form": "y^2=x^3+a*x+b",
    "p": "5",
    "field": "fp-5",
    "a": "0",
    "b": "1",
}

EXPECTED_BOUNDS = {
    "prime_shift_start": 0,
    "prime_shift_end": 0,
    "max_attempts": 1,
    "max_field_bits": 3,
    "max_genus": 3,
    "max_degree": 2,
}

EXPECTED_STATUSES = {
    "arbitrary_class_pushforward": (
        "unsupported_divisor_support_decoder_not_implemented"
    ),
    "composition_identities": (
        "implemented_on_exact_provenance_domains_not_independently_replayed"
    ),
    "deck_and_norm_operators": "implemented_on_canonical_classes",
    "defining_equation_identity": "verified_exact_substitution_identity",
    "dlp_advantage": "unsupported_not_evaluated",
    "exact_provenance_pullback_pushforward": (
        "implemented_pi_star_pi_star_equals_2"
    ),
    "explicit_construction": "verified",
    "independent_divisor_map_oracle": (
        "open_obligation_independent_plane_quartic_divisor_map_oracle"
    ),
    "infinity_behavior": (
        "exact_family_chartwise_derivation_with_ramification_index_2_"
        "not_independent_oracle"
    ),
    "jacobian_arithmetic": (
        "genuine_canonical_plane_quartic_picard_backend_constructed"
    ),
    "map_degree": "verified_degree_2_function_field_extension",
    "map_separability": "verified_in_supported_odd_characteristic",
    "point_class_pullback": (
        "implemented_including_split_nonsplit_ramified_and_infinity_fibres"
    ),
    "proved_existence": "explicit_elementary_family_for_supported_input",
    "rational_source_point_class_pushforward": "implemented",
    "smoothness_and_genus": (
        "verified_by_runtime_plane_quartic_smoothness_certificate_and_family_theorem"
    ),
    "solver_evidence": "unsupported_not_implemented",
    "subgroup_transfer": "tested_for_at_least_one_exact_registry_odd_order_generator",
}


class FixtureError(RuntimeError):
    """Raised when fixture custody or a semantic binding is invalid."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise FixtureError(message)


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise FixtureError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def decode_json(name: str, raw: bytes) -> Any:
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise FixtureError(f"{name}: not UTF-8") from exc
    try:
        return json.loads(text, object_pairs_hook=unique_object)
    except json.JSONDecodeError as exc:
        raise FixtureError(f"{name}: malformed JSON: {exc}") from exc


def canonical_sha256(value: Any) -> str:
    canonical = json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=False
    ).encode("utf-8")
    return sha256(canonical)


def load_raw(fixtures: Path) -> dict[str, bytes]:
    present = {path.name for path in fixtures.glob("*.json")}
    expected = set(EXPECTED_RAW_SHA256)
    require(present == expected, f"fixture file set mismatch: {sorted(present)}")
    return {name: (fixtures / name).read_bytes() for name in sorted(expected)}


def validate_module_wiring(raw: bytes) -> None:
    try:
        lines = raw.decode("utf-8").splitlines()
    except UnicodeDecodeError as exc:
        raise FixtureError(f"{MODULE_WIRING_PATH}: not UTF-8") from exc
    for declaration in EXPECTED_MODULE_DECLARATIONS:
        count = lines.count(declaration)
        require(count == 1, f"{MODULE_WIRING_PATH}: expected one {declaration!r}, got {count}")
    block = list(EXPECTED_MODULE_WIRING_BLOCK)
    block_count = sum(
        lines[offset : offset + len(block)] == block
        for offset in range(len(lines) - len(block) + 1)
    )
    require(
        block_count == 1,
        (
            f"{MODULE_WIRING_PATH}: expected one contiguous unannotated "
            f"plane-quartic module block, got {block_count}"
        ),
    )


def validate_local_sources(repo_root: Path) -> None:
    for relative, expected in EXPECTED_LOCAL_SHA256.items():
        path = repo_root / relative
        try:
            raw = path.read_bytes()
        except OSError as exc:
            raise FixtureError(f"missing local source dependency: {relative}") from exc
        actual = sha256(raw)
        require(actual == expected, f"{relative}: local SHA-256 mismatch: {actual}")
    try:
        module_wiring = (repo_root / MODULE_WIRING_PATH).read_bytes()
    except OSError as exc:
        raise FixtureError(f"missing local module wiring: {MODULE_WIRING_PATH}") from exc
    validate_module_wiring(module_wiring)


def parse_records(raw_records: dict[str, bytes], check_raw: bool) -> dict[str, Any]:
    require(
        set(raw_records) == set(EXPECTED_RAW_SHA256),
        "raw fixture record set mismatch",
    )
    if check_raw:
        for name, expected in EXPECTED_RAW_SHA256.items():
            actual = sha256(raw_records[name])
            require(actual == expected, f"{name}: raw SHA-256 mismatch: {actual}")
    return {name: decode_json(name, raw) for name, raw in raw_records.items()}


def validate_values(records: dict[str, Any]) -> dict[str, Any]:
    request = records["f5-sweep-request.json"]
    result = records["f5-sweep-result.json"]
    verification = records["f5-sweep-verification.json"]
    identity = records["identity-certificate.json"]

    require(request["schema"] == "curve-transfer-sweep-request/v1", "request schema")
    require(request["families"] == [FAMILY], "request family")
    require(request["selector"] == {"kind": "model", "value": EXPECTED_MODEL}, "selector")
    require(request["bounds"] == EXPECTED_BOUNDS, "request bounds")

    require(result["schema_version"] == "curve-transfer-sweep/v1", "result schema")
    require(result["request"] == request, "embedded request differs from request fixture")
    require(result["record_state"] == "bounded_search_result", "result state")
    require(
        result["search_space"]["failure_semantics"]
        == (
            "zero candidates means no verified candidate was found in this search space; "
            "it is not a proof of nonexistence"
        ),
        "failed-search semantics",
    )
    require(len(result["attempts"]) == 1, "attempt count")
    require(len(result["candidates"]) == 1, "candidate count")
    require(result["attempts"][0] == {
        "candidate_id": CANDIDATE_ID,
        "disposition": "verified_candidate",
        "family": FAMILY,
        "parameters": {},
    }, "attempt binding")

    candidate = result["candidates"][0]
    require(candidate["candidate_id"] == CANDIDATE_ID, "candidate ID")
    require(candidate["family"] == FAMILY, "candidate family")
    require(candidate["parameters"] == {}, "candidate parameters")
    require(candidate["statuses"] == EXPECTED_STATUSES, "candidate status boundary")
    require(
        candidate["catalog_record_status"]
        == "not_promoted_to_hc1_cv1_or_a_jacobian_catalog_schema",
        "catalog promotion boundary",
    )

    implementation = candidate["implementation"]
    require(
        implementation["picard_source_sha256"] == PICARD_SOURCE_SHA256,
        "Picard source digest",
    )
    require(
        implementation["adapter_source_sha256"] == ADAPTER_SOURCE_SHA256,
        "adapter source digest",
    )
    require(
        implementation["picard_module"] == "src/cryptanalysis/plane_quartic_pic.rs",
        "producer Picard module path",
    )
    require(
        implementation["adapter_module"]
        == "src/cryptanalysis/plane_quartic_transfer.rs",
        "producer adapter module path",
    )

    map_record = candidate["map"]["record"]
    require(candidate["map"]["map_uid"] == CANDIDATE_ID, "map UID")
    require(map_record["affine_formula"] == "(x,v)->(x,v^2)", "affine map formula")
    require(map_record["degree"] == 2, "map degree")
    require(
        map_record["projective_rational_formula_off_infinity"]
        == ["X*Z", "V^2", "Z^2"],
        "projective map formula",
    )
    infinity = map_record["infinity_behavior"]
    require(infinity["extended_image"] == "target_infinity", "infinity image")
    require(infinity["ramification_index"] == 2, "infinity ramification index")
    require(infinity["raw_tuple_is_everywhere_defined"] is False, "raw tuple boundary")
    require(
        infinity["raw_projective_tuple_at_source_infinity"] == ["0x0", "0x0", "0x0"],
        "raw tuple at infinity",
    )
    require(infinity["source_relation"] == "z=w^4+O(w^12)", "infinity source relation")
    require(infinity["target_uniformizer"] == "-x/y=-z/w^2", "target uniformizer")

    source = candidate["source"]["record"]
    require(source["curve_type"] == "smooth_plane_quartic_non_hyperelliptic", "source type")
    require(source["genus"] == 3, "source genus")
    require(source["form"] == "V^4-X^3*Z-a*X*Z^3-b*Z^4=0", "source form")
    require(
        source["infinity"] == {
            "configuration": "one_rational_point",
            "point_X_V_Z": ["0x1", "0x0", "0x0"],
            "smoothness_witness": "F_Z(P0)=-1",
        },
        "source infinity configuration",
    )

    target = candidate["target"]
    require(target["icv1"] == TARGET_ICV1, "candidate target ICV1")
    require(target["model_sha256"] == TARGET_MODEL_SHA256, "candidate target model digest")
    require(target["model"] == EXPECTED_MODEL, "candidate target model")
    require(len(target["representations"]) == 1, "target representation count")
    representation = target["representations"][0]
    require(representation["ec1"] == TARGET_EC1, "target EC1")
    require(
        representation["curve"]["generator"] == ["0x0", "0x1"]
        and representation["curve"]["subgroup_order"] == "3",
        "target subgroup generator/order",
    )

    require(result["resolved_target"]["icv1"] == TARGET_ICV1, "resolved ICV1")
    require(
        result["resolved_target"]["representations"][0]["ec1"] == TARGET_EC1,
        "resolved EC1",
    )
    require(
        result["resolved_target"]["model_sha256"] == TARGET_MODEL_SHA256,
        "resolved target model digest",
    )

    require(len(candidate["subgroup_obligations"]) == 1, "subgroup obligation count")
    subgroup = candidate["subgroup_obligations"][0]
    require(subgroup["ec1"] == TARGET_EC1, "subgroup EC1")
    require(subgroup["declared_order"] == "3", "subgroup order")
    require(subgroup["status"] == "tested_injective_exact_odd_order", "subgroup status")
    require(
        subgroup["certificate"]["push_pull_evidence_scope"]
        == "retained_provenance_replay_not_independent_divisor_map_oracle",
        "push-pull evidence boundary",
    )

    canonical_result = canonical_sha256(result)
    require(canonical_result == CANONICAL_RESULT_SHA256, "canonical result digest")
    require(
        verification == {
            "candidate_count": 1,
            "claim_boundary": result["claim_boundary"],
            "result_sha256": CANONICAL_RESULT_SHA256,
            "result_sha256_preimage": (
                "compact sorted-key UTF-8 JSON of the complete result value; "
                "no trailing newline"
            ),
            "schema_version": "curve-transfer-sweep-verification/v1",
            "status": "verified",
        },
        "verification record",
    )

    require(identity["schema"] == "identity.certificate/v1", "identity schema")
    require(identity["id"] == "IDC1h3ecc1247f9280be3", "identity ID")
    require(
        identity["statement"]["name"] == "direct plane-quartic cover cleared equation",
        "identity statement",
    )
    require(
        identity["statement"]["variables"] == ["X", "V", "Z", "a", "b"],
        "identity variables",
    )
    require(identity["statement"]["degree_bound"] == 7, "identity degree bound")
    require(identity["modulus"] == 2305843009213693951, "identity modulus")
    require(identity["points"] == 32, "identity sample count")
    require(identity["seed"] == 2316558879602769921, "identity seed")
    require(
        identity["value_digest"]
        == "0d9373d0c3a4325ec6b556734fd60194682cf11ca58e12c0a9edb011436c2405",
        "identity value digest",
    )
    require(identity["proof"] is None, "identity proof must remain null")
    require(
        "no independent divisor-map implementation is claimed"
        in identity["independence"],
        "identity independence boundary",
    )

    return {
        "status": "exact_fixture_custody_verified",
        "producer_commit": PRODUCER_COMMIT,
        "file_count": len(EXPECTED_RAW_SHA256),
        "canonical_result_sha256": canonical_result,
        "target_ec1": TARGET_EC1,
        "target_icv1": TARGET_ICV1,
        "candidate_id": CANDIDATE_ID,
        "evidence_scope": (
            "same-implementation fixture custody; not an independent divisor-map oracle"
        ),
    }


def validate_raw_records(raw_records: dict[str, bytes], check_raw: bool = True) -> dict[str, Any]:
    return validate_values(parse_records(raw_records, check_raw=check_raw))


def expect_rejected(name: str, action: Callable[[], object]) -> None:
    try:
        action()
    except FixtureError:
        return
    raise FixtureError(f"mutation was accepted: {name}")


def mutation_controls(raw_records: dict[str, bytes], records: dict[str, Any]) -> int:
    controls: list[tuple[str, Callable[[], object]]] = []

    whitespace = dict(raw_records)
    whitespace["f5-sweep-request.json"] += b" "
    controls.append(
        ("raw-byte-drift", lambda: validate_raw_records(whitespace, check_raw=True))
    )

    controls.append(
        (
            "duplicate-json-key",
            lambda: decode_json("duplicate.json", b'{"schema":1,"schema":2}'),
        )
    )
    controls.append(
        (
            "missing-module-wiring",
            lambda: validate_module_wiring(b"pub mod plane_quartic_pic;\n"),
        )
    )
    controls.append(
        (
            "cfg-disabled-module-wiring",
            lambda: validate_module_wiring(
                b"pub mod petit_quisquater;\n"
                b"#[cfg(any())]\n"
                b"pub mod plane_quartic_pic;\n"
                b"pub mod plane_quartic_transfer;\n"
                b"pub mod pkm_criterion;\n"
            ),
        )
    )
    controls.append(
        (
            "path-redirected-module-wiring",
            lambda: validate_module_wiring(
                b"pub mod petit_quisquater;\n"
                b"pub mod plane_quartic_pic;\n"
                b"#[path = \"fake.rs\"]\n"
                b"pub mod plane_quartic_transfer;\n"
                b"pub mod pkm_criterion;\n"
            ),
        )
    )

    def semantic_mutation(
        name: str, mutate: Callable[[dict[str, Any]], None]
    ) -> None:
        changed = copy.deepcopy(records)
        mutate(changed)
        controls.append((name, lambda changed=changed: validate_values(changed)))

    semantic_mutation(
        "map-formula",
        lambda value: value["f5-sweep-result.json"]["candidates"][0]["map"]["record"].__setitem__(
            "affine_formula", "(x,v)->(x,v^3)"
        ),
    )
    semantic_mutation(
        "target-ec1",
        lambda value: value["f5-sweep-result.json"]["candidates"][0]["target"]["representations"][0].__setitem__(
            "ec1", "EC1-mutated"
        ),
    )
    semantic_mutation(
        "infinity-image",
        lambda value: value["f5-sweep-result.json"]["candidates"][0]["map"]["record"]["infinity_behavior"].__setitem__(
            "extended_image", "affine"
        ),
    )
    semantic_mutation(
        "unsupported-boundary",
        lambda value: value["f5-sweep-result.json"]["candidates"][0]["statuses"].__setitem__(
            "arbitrary_class_pushforward", "verified"
        ),
    )
    semantic_mutation(
        "adapter-source-digest",
        lambda value: value["f5-sweep-result.json"]["candidates"][0]["implementation"].__setitem__(
            "adapter_source_sha256", "00" * 32
        ),
    )
    semantic_mutation(
        "verification-result-digest",
        lambda value: value["f5-sweep-verification.json"].__setitem__(
            "result_sha256", "00" * 32
        ),
    )
    semantic_mutation(
        "identity-proof-overclaim",
        lambda value: value["identity-certificate.json"].__setitem__(
            "proof", {"kind": "invented"}
        ),
    )

    for name, action in controls:
        expect_rejected(name, action)
    return len(controls)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fixtures",
        type=Path,
        default=Path(__file__).resolve().parent / "fixtures",
        help="directory containing the four exact producer JSON records",
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parents[2],
        help="cryptanalysis checkout whose mirrored sources are digest-checked",
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="also require semantic and byte-level mutation controls to fail closed",
    )
    parser.add_argument("--json", action="store_true", help="emit the custody report as JSON")
    args = parser.parse_args()

    try:
        raw_records = load_raw(args.fixtures)
        validate_local_sources(args.repo_root)
        records = parse_records(raw_records, check_raw=True)
        report = validate_values(records)
        report["local_source_files_checked"] = len(EXPECTED_LOCAL_SHA256)
        report["module_declarations_checked"] = len(EXPECTED_MODULE_DECLARATIONS)
        if args.self_test:
            report["mutation_controls_rejected"] = mutation_controls(raw_records, records)
    except (FixtureError, KeyError, TypeError, OSError) as exc:
        print(f"fixture custody check failed: {exc}", file=sys.stderr)
        return 1

    if args.json:
        print(json.dumps(report, sort_keys=True, separators=(",", ":")))
    else:
        suffix = ""
        if args.self_test:
            suffix = f"; {report['mutation_controls_rejected']} mutations rejected"
        print(
            "OK: exact F5 plane-quartic transfer fixture custody verified "
            f"({report['file_count']} files{suffix}); {report['evidence_scope']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
