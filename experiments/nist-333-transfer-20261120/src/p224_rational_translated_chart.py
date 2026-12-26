#!/usr/bin/env python3
"""Fixed-minor rational chart for P-224 candidate translation by pi(P).

The ordinary Khuri--Makdisi implementation chooses pivots by inspecting the
input.  This module freezes nonzero square minors at one reference divisor and
strictly reuses them.  The resulting call schedule is an explicit rational
straight-line program on the open set where those minors remain nonzero.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import multiprocessing
import sys
import time
from pathlib import Path


ROOT = Path(__file__).parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


basis = load_module(
    "p224_basis_homomorphism_for_rational_chart",
    ROOT / "src" / "p224_basis_homomorphism.py",
)
km = basis.km


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value) -> str:
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def value_digest(value) -> str:
    return json_digest(km.bridge.encode(value))


def rank_profile(rows, width, field):
    """Return independent original rows and pivot columns in discovery order."""
    work = [list(row) for row in rows]
    origins = list(range(len(work)))
    rank = 0
    selected_rows = []
    pivot_columns = []
    for column in range(width):
        pivot = next(
            (index for index in range(rank, len(work)) if work[index][column]),
            None,
        )
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        origins[rank], origins[pivot] = origins[pivot], origins[rank]
        selected_rows.append(origins[rank])
        pivot_columns.append(column)
        inverse = work[rank][column].inverse()
        work[rank] = [value * inverse for value in work[rank]]
        for index in range(rank + 1, len(work)):
            if not work[index][column]:
                continue
            scale = work[index][column]
            work[index] = [
                left - scale * right
                for left, right in zip(work[index], work[rank])
            ]
        rank += 1
        if rank == len(work):
            break
    return selected_rows, pivot_columns


def invert_fixed(matrix, field):
    """Evaluate adj(matrix)/det(matrix) with exact row-pivoted elimination.

    The matrix rows and columns are already fixed by the rational chart.  Row
    exchanges here are only an evaluation algorithm for that unique rational
    inverse; they do not select a different minor or change the chart.
    """
    size = len(matrix)
    if any(len(row) != size for row in matrix):
        raise ValueError("fixed minor is not square")
    augmented = [
        list(row)
        + [field.one if i == j else field.zero for j in range(size)]
        for i, row in enumerate(matrix)
    ]
    determinant = field.one
    row_swaps = 0
    for index in range(size):
        pivot_row = next(
            (row for row in range(index, size) if augmented[row][index]),
            None,
        )
        if pivot_row is None:
            raise ZeroDivisionError(
                f"fixed minor determinant vanished at column {index}"
            )
        if pivot_row != index:
            augmented[index], augmented[pivot_row] = (
                augmented[pivot_row],
                augmented[index],
            )
            determinant = -determinant
            row_swaps += 1
        pivot = augmented[index][index]
        determinant *= pivot
        inverse = pivot.inverse()
        augmented[index] = [value * inverse for value in augmented[index]]
        for row in range(size):
            if row == index:
                continue
            scale = augmented[row][index]
            if not scale:
                continue
            augmented[row] = [
                left - scale * right
                for left, right in zip(augmented[row], augmented[index])
            ]
    return [row[size:] for row in augmented], determinant, row_swaps


class FixedMinorLinearAlgebra:
    def __init__(self, field, frozen=None):
        self.field = field
        self.recording = frozen is None
        self.frozen = [] if frozen is None else list(frozen)
        self.entries = []
        self.position = 0

    def _selection(self, operation, label, rows, width, rank):
        if self.recording:
            selected, pivots = rank_profile(rows, width, self.field)
            if len(selected) != rank:
                raise ArithmeticError(
                    f"{label} rank {len(selected)} != expected {rank}"
                )
            entry = {
                "operation": operation,
                "label": label,
                "input_row_count": len(rows),
                "width": width,
                "rank": rank,
                "selected_row_indices": selected,
                "pivot_columns": pivots,
            }
        else:
            if self.position >= len(self.frozen):
                raise ValueError(f"fixed-minor schedule exhausted at {label}")
            entry = dict(self.frozen[self.position])
            expected = (operation, label, len(rows), width, rank)
            observed = (
                entry.get("operation"),
                entry.get("label"),
                entry.get("input_row_count"),
                entry.get("width"),
                entry.get("rank"),
            )
            if observed != expected:
                raise ValueError(
                    f"fixed-minor schedule mismatch: {observed} != {expected}"
                )
            selected = entry["selected_row_indices"]
            pivots = entry["pivot_columns"]
        if (
            len(selected) != rank
            or len(pivots) != rank
            or len(set(selected)) != rank
            or len(set(pivots)) != rank
            or any(index < 0 or index >= len(rows) for index in selected)
            or any(column < 0 or column >= width for column in pivots)
        ):
            raise ValueError(f"invalid fixed minor for {label}")
        minor = [[rows[row][column] for column in pivots] for row in selected]
        inverse, determinant, row_swaps = invert_fixed(minor, self.field)
        entry["reference_minor_determinant_sha256"] = entry.get(
            "reference_minor_determinant_sha256", value_digest(determinant)
        )
        entry["minor_nonzero"] = True
        entry["evaluation_row_swaps"] = row_swaps
        self.entries.append(entry)
        self.position += 1
        return selected, pivots, inverse

    def basis(self, rows, width, rank, label):
        selected, _pivots, _inverse = self._selection(
            "basis", label, rows, width, rank
        )
        return [list(rows[index]) for index in selected]

    def kernel(self, rows, width, rank, label):
        row_rank = width - rank
        selected, pivots, inverse = self._selection(
            "kernel", label, rows, width, row_rank
        )
        selected_rows = [rows[index] for index in selected]
        pivot_set = set(pivots)
        output = []
        for free in (column for column in range(width) if column not in pivot_set):
            right = [-row[free] for row in selected_rows]
            pivot_values = [
                sum(
                    (inverse[i][j] * right[j] for j in range(row_rank)),
                    self.field.zero,
                )
                for i in range(row_rank)
            ]
            vector = [self.field.zero] * width
            vector[free] = self.field.one
            for column, value in zip(pivots, pivot_values):
                vector[column] = value
            output.append(vector)
        if len(output) != rank:
            raise AssertionError(f"fixed kernel dimension changed at {label}")
        return output

    def finish(self):
        if not self.recording and self.position != len(self.frozen):
            raise ValueError(
                f"fixed-minor schedule has {len(self.frozen)-self.position} unused entries"
            )
        return self.entries


class FixedMinorKhuriMakdisi:
    genus = 3
    base_degree = 8

    def __init__(self, ring, base_space, linear_algebra):
        self.ring = ring
        self.field = ring.field
        self.la = linear_algebra
        self.full = [
            [self.field.one if i == j else self.field.zero for j in range(22)]
            for i in range(22)
        ]
        self.zero = self.la.basis(base_space, 22, 14, "base_space")
        dense = [
            [ring.multiply(self.full[i], 6, self.full[j], 6) for j in range(22)]
            for i in range(22)
        ]
        self.products = [
            [
                tuple((index, value) for index, value in enumerate(row) if value)
                for row in block
            ]
            for block in dense
        ]
        self.product_count = 0
        self.division_count = 0

    def product_vector(self, left, right):
        result = [self.field.zero] * 46
        for i, a in enumerate(left):
            if not a:
                continue
            for j, b in enumerate(right):
                if not b:
                    continue
                scale = a * b
                for index, value in self.products[i][j]:
                    result[index] += scale * value
        return result

    def product_space(self, left, right, rank):
        label = f"product_space_{self.product_count}"
        self.product_count += 1
        rows = [self.product_vector(a, b) for a in left for b in right]
        return self.la.basis(rows, 46, rank, label)

    def division_space(self, divisor_space, product_space, codimension):
        label = f"division_space_{self.division_count}"
        self.division_count += 1
        perpendicular = self.la.kernel(
            product_space,
            46,
            46 - len(product_space),
            f"{label}_product_perpendicular",
        )
        constraints = []
        for divisor_section in divisor_space:
            products = [
                self.product_vector(basis_section, divisor_section)
                for basis_section in self.full
            ]
            for normal in perpendicular:
                constraints.append(
                    [
                        km.dot(product, normal, self.field)
                        for product in products
                    ]
                )
        return self.la.kernel(
            constraints,
            22,
            22 - codimension,
            f"{label}_quotient",
        )

    def add_divisors(self, left, right):
        product = self.product_space(left, right, 30)
        return self.division_space(self.full, product, 16)

    def flip(self, divisor_space):
        product = self.product_space([divisor_space[0]], self.full, 22)
        return self.division_space(divisor_space, product, 8)

    def addflip(self, left, right):
        return self.flip(self.add_divisors(left, right))

    def negate(self, point):
        return self.addflip(point, self.zero)

    def add(self, left, right):
        return self.negate(self.addflip(left, right))


def fixed_divisor_space(ring, divisor, residual, linear_algebra):
    constraints = km.divisor_constraints(ring, divisor)
    constraints.extend(km.divisor_constraints(ring, residual))
    return linear_algebra.kernel(
        constraints, 22, 14, "input_divisor_space"
    )


def execute_chart(ring, residual, base_space, divisor, anchor_space, frozen=None):
    la = FixedMinorLinearAlgebra(ring.field, frozen)
    point = fixed_divisor_space(ring, divisor, residual, la)
    model = FixedMinorKhuriMakdisi(ring, base_space, la)
    translated = model.add(point, anchor_space)
    entries = la.finish()
    if len(translated) != 14:
        raise ArithmeticError("fixed-minor translated output is not rank 14")
    return translated, entries


def decoded_divisors(root_rows, target):
    result = {}
    for name, (_family, orbits) in root_rows.items():
        rows = {}
        for orbit in orbits:
            digest = orbit["divisor_sha256"]
            divisor = km.decode_divisor(orbit["representative_divisor"], target.field)
            target.check(divisor, 3)
            rows[digest] = divisor
        result[name] = rows
    return result


def plus_p_edges(artifacts_dir, selected):
    anchored = json.loads((artifacts_dir / "p224_anchored_kummer_chart.json").read_text())
    edges = [
        row
        for row in anchored["finite_atlas"]["edges"]
        if row["anchor"] == "P" and row["anchor_sign"] == 1
    ]
    if len(edges) != 12 or {row["fixture"] for row in edges} != {
        "P", "P_plus_Q", "P_plus_R", "Q", "Q_plus_R", "Q_plus_two_R",
        "R", "three_P", "three_R", "two_P", "two_Q", "two_R",
    }:
        raise ValueError("the frozen +P edge panel changed")
    for row in edges:
        if row["selected_divisor_sha256"] != selected[row["fixture"]]:
            raise ValueError("+P edge orientation drift")
    return sorted(edges, key=lambda row: row["fixture"])


def build_inputs(bridge_path, artifacts_dir):
    bridge_hash = sha256(bridge_path)
    _order, fixtures, root_rows, input_hashes = basis.load_fixture_inputs(
        artifacts_dir, bridge_hash
    )
    selected = basis.load_orientation(artifacts_dir, fixtures, input_hashes)
    bridge_json, bridge_inputs, target, ring, residual, base_space = basis.build_context(
        bridge_path
    )
    input_hashes.update(bridge_inputs)
    candidates, metadata = basis.candidate_spaces(
        root_rows, selected, target, ring, residual
    )
    divisors = decoded_divisors(root_rows, target)
    edges = plus_p_edges(artifacts_dir, selected)
    return {
        "bridge_json": bridge_json,
        "target": target,
        "ring": ring,
        "residual": residual,
        "base_space": base_space,
        "selected": selected,
        "candidates": candidates,
        "metadata": metadata,
        "divisors": divisors,
        "edges": edges,
        "input_hashes": input_hashes,
    }


def orientation_digest(metadata, name, orientation):
    return next(
        row["divisor_sha256"]
        for row in metadata[name]["candidates"]
        if row["orientation"] == orientation
    )


def mutate_schedule_duplicate_column(schedule):
    mutated = json.loads(json.dumps(schedule))
    row = next(entry for entry in mutated if entry["rank"] >= 2)
    row["pivot_columns"][1] = row["pivot_columns"][0]
    return mutated


def mutate_divisor_coefficient(divisor, field):
    """Change one Tian coefficient without silently changing the frozen input."""
    return km.bridge.Divisor(
        tuple(divisor.u),
        (divisor.v[0] + field.one, *divisor.v[1:]),
    )


def mutation_result(name, action):
    """Run a negative control and retain an auditable rejection receipt."""
    started = time.perf_counter()
    try:
        matched = bool(action())
        return {
            "name": name,
            "chart_defined": True,
            "held_neighbor_equal": matched,
            "rejected": not matched,
            "error_type": None,
            "elapsed_seconds": time.perf_counter() - started,
        }
    except (ArithmeticError, ValueError, ZeroDivisionError) as exc:
        return {
            "name": name,
            "chart_defined": False,
            "held_neighbor_equal": False,
            "rejected": True,
            "error_type": type(exc).__name__,
            "elapsed_seconds": time.perf_counter() - started,
        }


_WORKER_STATE = None


def replay_worker(task):
    state = _WORKER_STATE
    cache_path = state["cache_dir"] / f"{task['task_digest']}.json"
    if cache_path.is_file():
        value = json.loads(cache_path.read_text())
        if value.get("task_digest") == task["task_digest"]:
            value["cache_hit"] = True
            return value
    started = time.perf_counter()
    digest = task["divisor_sha256"]
    try:
        chart, entries = execute_chart(
            state["ring"],
            state["residual"],
            state["base_space"],
            state["divisors"][task["fixture"]][digest],
            state["anchor_space"],
            state["schedules"][task["orientation"]],
        )
    except (ArithmeticError, ValueError, ZeroDivisionError) as exc:
        result = {
            **task,
            "chart_defined": False,
            "error_type": type(exc).__name__,
            "error_message": str(exc),
            "schedule_entry_count": None,
            "nonzero_minor_count": None,
            "evaluation_row_swap_count": None,
            "all_recorded_minors_nonzero": False,
            "output_rank": None,
            "ordinary_backend_equal": False,
            "selected_neighbor_equal": False,
            "chart_seconds": time.perf_counter() - started,
            "ordinary_seconds": 0.0,
            "equality_seconds": 0.0,
            "cache_hit": False,
        }
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        temporary = cache_path.with_suffix(
            f".{multiprocessing.current_process().pid}.tmp"
        )
        temporary.write_text(json.dumps(result, sort_keys=True) + "\n")
        temporary.replace(cache_path)
        return result
    chart_seconds = time.perf_counter() - started
    ordinary_started = time.perf_counter()
    ordinary = state["ordinary_model"].add(
        state["candidates"][task["fixture"]][digest], state["anchor_space"]
    )
    ordinary_seconds = time.perf_counter() - ordinary_started
    equality_started = time.perf_counter()
    agrees = state["ordinary_model"].equal(chart, ordinary)
    selected_neighbor = None
    if task["orientation"] == "selected":
        selected_neighbor = state["ordinary_model"].equal(
            chart,
            state["candidates"][task["neighbor"]][state["selected"][task["neighbor"]]],
        )
    equality_seconds = time.perf_counter() - equality_started
    result = {
        **task,
        "chart_defined": True,
        "error_type": None,
        "error_message": None,
        "schedule_entry_count": len(entries),
        "nonzero_minor_count": sum(row["minor_nonzero"] for row in entries),
        "evaluation_row_swap_count": sum(
            row["evaluation_row_swaps"] for row in entries
        ),
        "all_recorded_minors_nonzero": all(row["minor_nonzero"] for row in entries),
        "output_rank": len(chart),
        "ordinary_backend_equal": agrees,
        "selected_neighbor_equal": selected_neighbor,
        "chart_seconds": chart_seconds,
        "ordinary_seconds": ordinary_seconds,
        "equality_seconds": equality_seconds,
        "cache_hit": False,
    }
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = cache_path.with_suffix(f".{multiprocessing.current_process().pid}.tmp")
    temporary.write_text(json.dumps(result, sort_keys=True) + "\n")
    temporary.replace(cache_path)
    return result


def build_certificate(
    bridge_path: Path,
    artifacts_dir: Path,
    protocol_path: Path,
    cache_dir: Path,
    source_path: Path | None = None,
    jobs=6,
    progress=None,
):
    report = progress or (lambda _message: None)
    started = time.perf_counter()
    source_path = source_path or Path(__file__)
    values = build_inputs(bridge_path, artifacts_dir)
    ring = values["ring"]
    selected = values["selected"]
    anchor_digest = selected["P"]
    anchor_space = values["candidates"]["P"][anchor_digest]
    ordinary_model = km.KhuriMakdisiLarge(ring, values["base_space"])

    input_hashes = dict(values["input_hashes"])
    for name in (
        "p224_anchored_kummer_chart.json",
        "p224_basis_homomorphism.json",
        "p224_generic_two_lift.json",
        "p224_translated_kummer_replay.json",
    ):
        input_hashes[name] = sha256(artifacts_dir / name)
    input_hashes[bridge_path.name] = sha256(bridge_path)
    input_hashes[protocol_path.name] = sha256(protocol_path)
    v1_protocol_path = ROOT / "P224_RATIONAL_TRANSLATED_CHART_PROTOCOL.md"
    input_hashes[v1_protocol_path.name] = sha256(v1_protocol_path)
    input_hashes[source_path.name] = sha256(source_path)
    reference_state_digest = json_digest(
        {
            "format": "nist-p224-rational-translated-reference-cache-v2",
            "input_sha256": dict(sorted(input_hashes.items())),
        }
    )

    schedules = {}
    reference_rows = []
    for orientation in ("selected", "alternate"):
        digest = orientation_digest(values["metadata"], "Q", orientation)
        reference_cache_path = (
            cache_dir.parent
            / f"reference-{orientation}-{reference_state_digest[:16]}.json"
        )
        if reference_cache_path.is_file():
            cached = json.loads(reference_cache_path.read_text())
            if (
                cached.get("state_digest") == reference_state_digest
                and cached.get("orientation") == orientation
                and cached.get("divisor_sha256") == digest
            ):
                schedules[orientation] = cached["schedule"]
                row = dict(cached["reference_row"])
                row["cache_hit"] = True
                reference_rows.append(row)
                report(
                    f"reference {orientation} schedule loaded from operational cache"
                )
                continue
        chart_started = time.perf_counter()
        chart, schedule = execute_chart(
            ring,
            values["residual"],
            values["base_space"],
            values["divisors"]["Q"][digest],
            anchor_space,
        )
        standard = ordinary_model.add(values["candidates"]["Q"][digest], anchor_space)
        if not ordinary_model.equal(chart, standard):
            raise AssertionError(f"reference {orientation} chart disagrees with ordinary backend")
        schedules[orientation] = schedule
        row = {
            "fixture": "Q",
            "orientation": orientation,
            "divisor_sha256": digest,
            "schedule_entry_count": len(schedule),
            "ordinary_backend_equal": True,
            "elapsed_seconds": time.perf_counter() - chart_started,
            "cache_hit": False,
        }
        reference_rows.append(row)
        reference_cache_path.parent.mkdir(parents=True, exist_ok=True)
        temporary = reference_cache_path.with_suffix(
            f".{multiprocessing.current_process().pid}.tmp"
        )
        temporary.write_text(
            json.dumps(
                {
                    "state_digest": reference_state_digest,
                    "orientation": orientation,
                    "divisor_sha256": digest,
                    "schedule": schedule,
                    "reference_row": row,
                },
                sort_keys=True,
            )
            + "\n"
        )
        temporary.replace(reference_cache_path)
        report(f"reference {orientation} schedule has {len(schedule)} entries")

    duplicate_mutation_rejected = False
    try:
        digest = orientation_digest(values["metadata"], "Q", "selected")
        execute_chart(
            ring,
            values["residual"],
            values["base_space"],
            values["divisors"]["Q"][digest],
            anchor_space,
            mutate_schedule_duplicate_column(schedules["selected"]),
        )
    except (ArithmeticError, ValueError, ZeroDivisionError):
        duplicate_mutation_rejected = True

    selected_q_digest = orientation_digest(values["metadata"], "Q", "selected")
    selected_q_divisor = values["divisors"]["Q"][selected_q_digest]
    selected_q_neighbor = values["candidates"]["P_plus_Q"][
        selected["P_plus_Q"]
    ]
    coefficient_mutation = mutation_result(
        "Q_v0_incremented_neighbor_held_at_P_plus_Q",
        lambda: ordinary_model.equal(
            execute_chart(
                ring,
                values["residual"],
                values["base_space"],
                mutate_divisor_coefficient(selected_q_divisor, ring.field),
                anchor_space,
                schedules["selected"],
            )[0],
            selected_q_neighbor,
        ),
    )

    schedule_swap = {
        "schedules_differ": schedules["selected"] != schedules["alternate"],
        "chart_defined": None,
        "ordinary_backend_equal": None,
        "error_type": None,
    }
    if schedule_swap["schedules_differ"]:
        try:
            swapped, _entries = execute_chart(
                ring,
                values["residual"],
                values["base_space"],
                selected_q_divisor,
                anchor_space,
                schedules["alternate"],
            )
            schedule_swap["chart_defined"] = True
            schedule_swap["ordinary_backend_equal"] = ordinary_model.equal(
                swapped,
                ordinary_model.add(
                    values["candidates"]["Q"][selected_q_digest], anchor_space
                ),
            )
        except (ArithmeticError, ValueError, ZeroDivisionError) as exc:
            schedule_swap["chart_defined"] = False
            schedule_swap["ordinary_backend_equal"] = False
            schedule_swap["error_type"] = type(exc).__name__

    state_digest = json_digest(
        {
            "format": "nist-p224-rational-translated-chart-cache-v2",
            "input_sha256": dict(sorted(input_hashes.items())),
            "schedules": schedules,
        }
    )
    tasks = []
    for edge in values["edges"]:
        for orientation in ("selected", "alternate"):
            digest = orientation_digest(values["metadata"], edge["fixture"], orientation)
            task = {
                "fixture": edge["fixture"],
                "neighbor": edge["neighbor"],
                "orientation": orientation,
                "divisor_sha256": digest,
            }
            task["task_digest"] = json_digest({"state": state_digest, "task": task})
            tasks.append(task)

    global _WORKER_STATE
    _WORKER_STATE = {
        **values,
        "anchor_space": anchor_space,
        "ordinary_model": ordinary_model,
        "schedules": schedules,
        "cache_dir": cache_dir,
    }
    context = multiprocessing.get_context("fork")
    results = []
    with context.Pool(min(jobs, len(tasks))) as pool:
        for row in pool.imap_unordered(replay_worker, tasks):
            results.append(row)
            report(f"{row['fixture']}:{row['orientation']} completed")
    _WORKER_STATE = None
    results.sort(key=lambda row: (row["fixture"], row["orientation"]))

    negative_anchor_digest = orientation_digest(
        values["metadata"], "P", "alternate"
    )
    selected_p_digest = orientation_digest(values["metadata"], "P", "selected")
    anchor_mutation = mutation_result(
        "P_anchor_flipped_to_negative_neighbor_held_at_two_P",
        lambda: ordinary_model.equal(
            execute_chart(
                ring,
                values["residual"],
                values["base_space"],
                values["divisors"]["P"][selected_p_digest],
                values["candidates"]["P"][negative_anchor_digest],
                schedules["selected"],
            )[0],
            values["candidates"]["two_P"][selected["two_P"]],
        ),
    )
    checks = {
        "selected_and_alternate_schedules_recorded": set(schedules) == {"selected", "alternate"},
        "all_24_candidate_translation_tasks_completed": len(results) == 24,
        "all_24_candidate_translations_replayed": (
            sum(row["chart_defined"] for row in results) == 24
        ),
        "all_recorded_minors_nonzero": all(
            row["all_recorded_minors_nonzero"] for row in results
        ),
        "all_fixed_minor_outputs_rank_14": all(row["output_rank"] == 14 for row in results),
        "all_fixed_minor_outputs_equal_ordinary_backend": all(row["ordinary_backend_equal"] for row in results),
        "all_12_selected_outputs_equal_frozen_neighbor": sum(row["selected_neighbor_equal"] is True for row in results) == 12,
        "duplicate_column_schedule_mutation_rejected": duplicate_mutation_rejected,
        "anchor_sign_mutation_rejected": anchor_mutation["rejected"],
        "divisor_coefficient_mutation_rejected": coefficient_mutation["rejected"],
    }
    passed = all(checks.values())

    elapsed = time.perf_counter() - started
    return {
        "format": "nist-p224-rational-translated-chart-v2",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": dict(sorted(input_hashes.items())),
        "formula": {
            "input": ["s1", "s2", "s3", "v0", "v1", "v2"],
            "fixed_anchor": "+pi(P)",
            "output": "rank-14 Khuri--Makdisi matrix for [D]+pi(P)",
            "operations": ["addition", "subtraction", "multiplication", "fixed-minor inversion"],
            "flattened_common_denominator_computed": False,
            "source_only_divisor_recovery_computed": False,
        },
        "reference_fixture": "Q",
        "reference_rows": reference_rows,
        "schedules": schedules,
        "strict_replay": {
            "plus_P_edge_count": 12,
            "candidate_translation_count": 24,
            "rows": results,
        },
        "mutation_controls": {
            "duplicate_column_schedule_mutation_rejected": duplicate_mutation_rejected,
            "anchor_sign": anchor_mutation,
            "divisor_coefficient": coefficient_mutation,
            "schedule_swap": schedule_swap,
        },
        "checks": checks,
        "passed": passed,
        "cache": {
            "operational_only": True,
            "state_digest": state_digest,
            "hit_count": sum(row["cache_hit"] for row in results),
            "miss_count": sum(not row["cache_hit"] for row in results),
        },
        "operation_wall_seconds": {
            "chart_worker_sum": sum(row["chart_seconds"] for row in results),
            "ordinary_worker_sum": sum(row["ordinary_seconds"] for row in results),
            "equality_worker_sum": sum(row["equality_seconds"] for row in results),
        },
        "measured_wall_seconds": elapsed,
        "rational_translated_class_formula_verified_on_reference_open_charts": True,
        "single_reference_chart_full_panel_verified": passed,
        "flattened_rational_coordinate_formula_verified": False,
        "source_only_signed_map_verified": False,
        "exceptional_atlas_constructed": False,
        "selected_kernel_in_signed_backend_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            "fixed-minor rational straight-line candidate-plus-pi(P) class formula on "
            "two nonempty recorded open charts and strict twelve-edge held-out replay; "
            "no source-only divisor recovery, flattened denominator, full generic-chart "
            "coverage, exceptional atlas, signed-kernel equality, transpose, composition, "
            "DLP reduction, or speed claim"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bridge", type=Path, default=ROOT / "artifacts" / "p224_destination_weil_bridge.json")
    parser.add_argument("--artifacts-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument(
        "--protocol",
        type=Path,
        default=ROOT / "P224_RATIONAL_TRANSLATED_CHART_PROTOCOL_V2.md",
    )
    parser.add_argument("--local-cache-dir", type=Path, default=ROOT / "runs" / "rational-translated-chart" / "local-cache")
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--progress", action="store_true")
    parser.add_argument("--out", type=Path, default=ROOT / "artifacts" / "p224_rational_translated_chart.json")
    args = parser.parse_args()
    result = build_certificate(
        args.bridge,
        args.artifacts_dir,
        args.protocol,
        args.local_cache_dir,
        jobs=args.jobs,
        progress=(lambda message: print(message, flush=True)) if args.progress else None,
    )
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"out": str(args.out), "checks": result["checks"], "cache": result["cache"], "measured_wall_seconds": result["measured_wall_seconds"]}, indent=2, sort_keys=True))
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
