#!/usr/bin/env python3
"""Paired target-origin versus generic-origin relation recovery over the frozen Xedni lift path."""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
from pathlib import Path
import random


ROOT = Path(__file__).resolve().parents[2]
BASE_PATH = ROOT / "research/xedni_plane_group_20261117/sweep.py"
SPEC = importlib.util.spec_from_file_location("xedni_plane_group_20261117", BASE_PATH)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"cannot import {BASE_PATH}")
BASE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BASE)

ORIGINAL_RUN_TRIAL = BASE.run_trial
ORIGINAL_FIND_RELATION = BASE.find_relation
LAST_DIAGNOSTICS: dict | None = None


def _enumerate(points, coefficients, origin, discriminant, bound):
    """Every auxiliary-field zero in the frozen coefficient box, origin-parameterized."""
    q = next(prime for prime in BASE.Q_PRIMES if discriminant % prime)
    cq = tuple(coefficient % q for coefficient in coefficients)
    oq = BASE.primitive(origin, q)
    pq = [BASE.primitive(point, q) for point in points]
    tables = [
        {
            scalar: BASE.group_mul(cq, oq, scalar, point, q)
            for scalar in range(-bound, bound + 1)
        }
        for point in pq
    ]
    half = (len(points) + 1) // 2

    def enumerate_sums(indices):
        rows = [((), oq)]
        for index in indices:
            rows = [
                (
                    relation + (scalar,),
                    BASE.group_add(cq, oq, total, tables[index][scalar], q),
                )
                for relation, total in rows
                for scalar in range(-bound, bound + 1)
            ]
        return rows

    left = {}
    for relation, total in enumerate_sums(range(half)):
        left.setdefault(total, []).append(relation)
    candidates = []
    for relation, total in enumerate_sums(range(half, len(points))):
        opposite = BASE.group_neg(cq, oq, total, q)
        for prefix in left.get(opposite, ()):
            candidate = prefix + relation
            if any(candidate):
                candidates.append(candidate)
    return candidates


def _select_exact(candidates, points, coefficients, origin):
    """First exact relation under the frozen minimum-weight ordering."""
    checks = 0
    for candidate in sorted(candidates, key=lambda relation: (sum(map(abs, relation)), relation)):
        checks += 1
        if BASE.relation_sum(coefficients, origin, candidate, points) == origin:
            return candidate, checks
    return None, checks


def find_relation(points, coefficients, origin, discriminant, bound):
    """Frozen baseline selection, plus the paired target-origin arm."""
    global LAST_DIAGNOSTICS
    baseline = ORIGINAL_FIND_RELATION(points, coefficients, origin, discriminant, bound)
    diagnostics = {
        "generic_candidates": 0,
        "baseline_checks": 0,
        "baseline_recomputed": None,
        "origin_degenerate": 0,
        "origin_construction_error": 0,
        "target_candidates": 0,
        "origin_checks": 0,
        "origin_relation": None,
    }
    candidates = _enumerate(points, coefficients, origin, discriminant, bound)
    recomputed, baseline_checks = _select_exact(candidates, points, coefficients, origin)
    diagnostics["generic_candidates"] = len(candidates)
    diagnostics["baseline_checks"] = baseline_checks
    diagnostics["baseline_recomputed"] = list(recomputed) if recomputed is not None else None
    if recomputed != baseline:
        raise ArithmeticError("baseline recomputation diverges from the frozen selector")

    try:
        target_origin = BASE.third_intersection(coefficients, points[-1], points[0])
    except (ArithmeticError, ValueError):
        diagnostics["origin_construction_error"] = 1
        LAST_DIAGNOSTICS = diagnostics
        return baseline
    if target_origin in set(points):
        diagnostics["origin_degenerate"] = 1
        LAST_DIAGNOSTICS = diagnostics
        return baseline
    origin_candidates = _enumerate(points, coefficients, target_origin, discriminant, bound)
    origin_relation, origin_checks = _select_exact(
        origin_candidates, points, coefficients, target_origin
    )
    diagnostics["target_candidates"] = len(origin_candidates)
    diagnostics["origin_checks"] = origin_checks
    diagnostics["origin_relation"] = list(origin_relation) if origin_relation is not None else None
    LAST_DIAGNOSTICS = diagnostics
    return baseline


def _source_instance(p, family, lift, r, index, master, pools):
    """Replay only the frozen source RNG prefix needed for source certificates."""
    rng = random.Random(f"{master}|{p}|{family}|{lift}|{r}|{index}")
    curves, square_table = pools[(p, family)]
    a, _b, cardinality = curves[index % len(curves)]
    for _ in range(200):
        x = rng.randrange(p)
        ordinates = square_table.get((x**3 + a * x + _b) % p)
        if ordinates:
            break
    else:
        return None
    base = (x, rng.choice(ordinates))
    order = BASE.old.divisors_order(cardinality, base, a, p)
    if order < 2 * r + 1:
        return None
    classes, multipliers = set(), []
    while len(multipliers) < r - 1:
        multiplier = rng.randrange(1, order)
        if multiplier in classes or order - multiplier in classes:
            continue
        classes.add(multiplier)
        multipliers.append(multiplier)
    while True:
        target = rng.randrange(1, order)
        if target not in classes and order - target not in classes:
            break
    multipliers.append(target)
    return order, multipliers, target


def run_trial(binary, tempdir, p, family, lift, r, index, master, pools):
    global LAST_DIAGNOSTICS
    source = _source_instance(p, family, lift, r, index, master, pools)
    LAST_DIAGNOSTICS = None
    row = ORIGINAL_RUN_TRIAL(binary, tempdir, p, family, lift, r, index, master, pools)
    if row["status"] != "ok":
        return row
    if source is None or LAST_DIAGNOSTICS is None:
        row["status"] = "origin_internal_error"
        return row
    order, multipliers, target = source
    diagnostics = LAST_DIAGNOSTICS
    row["baseline_candidates"] = diagnostics["generic_candidates"]
    row["baseline_checks"] = diagnostics["baseline_checks"]
    row["origin_degenerate"] = diagnostics["origin_degenerate"]
    row["origin_construction_error"] = diagnostics["origin_construction_error"]
    row["origin_candidates"] = diagnostics["target_candidates"]
    row["origin_checks"] = diagnostics["origin_checks"]
    baseline_relation = diagnostics["baseline_recomputed"]
    origin_relation = diagnostics["origin_relation"]
    if row["success"] != int(baseline_relation is not None):
        row["status"] = "origin_internal_error"
        return row
    row["baseline_channel"] = 0
    if baseline_relation is not None:
        row["baseline_channel"] = int(math.gcd(baseline_relation[-1] % order, order) == 1)

    row["origin_success"] = int(origin_relation is not None)
    row["origin_channel"] = 0
    row["origin_dl_recovered"] = 0
    if origin_relation is None:
        return row
    coefficient_sum = sum(origin_relation)
    effective = (origin_relation[-1] + coefficient_sum) % order
    row["origin_channel"] = int(math.gcd(effective, order) == 1)
    partner_multiplier = multipliers[0]
    residue = (
        sum(
            scalar * multiplier
            for scalar, multiplier in zip(origin_relation, multipliers)
        )
        + coefficient_sum * (target % order + partner_multiplier)
    ) % order
    if residue:
        row["status"] = "origin_source_cert_failed"
        return row
    if row["origin_channel"]:
        known = (
            sum(
                scalar * multiplier
                for scalar, multiplier in zip(origin_relation[:-1], multipliers[:-1])
            )
            + coefficient_sum * partner_multiplier
        )
        recovered = (-known * pow(effective, -1, order)) % order
        row["origin_dl_recovered"] = int(recovered == target % order)
    return row


def selftest():
    coefficients = (1, 0, 0, 0, 0, 0, -1, -1, 0, 1)
    raw_points = (
        ("0", "1", "1"),
        ("2", "-7", "8"),
        ("56", "419", "1"),
        ("-6244", "24655", "21952"),
        ("5232472", "-8824453", "11089567"),
        ("8246188998", "30795303833", "588480472"),
        ("-51055373209680", "101098481076377", "85923747076383"),
        ("1796402375990961480", "-2098030206970736191", "2631958890650432000"),
        ("160221897655974195623120", "396235626125845757178647", "25634128246348207648607"),
    )
    points = [BASE.primitive(map(int, point)) for point in raw_points]
    assert all(BASE.on_cubic(coefficients, point) for point in points)
    target_origin = BASE.third_intersection(coefficients, points[-1], points[0])
    known_origin, _, _ = BASE.choose_chord_origin(coefficients, points, 8)
    assert target_origin not in set(points)

    global LAST_DIAGNOSTICS
    LAST_DIAGNOSTICS = None
    selected = find_relation(points, coefficients, known_origin, 635904, BASE.NBOX)
    assert LAST_DIAGNOSTICS is not None
    baseline = LAST_DIAGNOSTICS["baseline_recomputed"]
    assert baseline is not None
    assert (list(selected) if selected is not None else None) == baseline
    assert BASE.relation_sum(coefficients, known_origin, baseline, points) == known_origin

    origin_relation = LAST_DIAGNOSTICS["origin_relation"]
    if origin_relation is not None:
        assert (
            BASE.relation_sum(coefficients, target_origin, origin_relation, points)
            == target_origin
        )
        coefficient_sum = sum(origin_relation)
        multipliers = list(range(1, 10))
        residue = (
            sum(s * m for s, m in zip(origin_relation, multipliers))
            + coefficient_sum * (9 + multipliers[0])
        ) % 73
        assert residue == 0

    control = (-2, -1, 0, 0, 0, 0, 2, 0, 0)
    assert control[-1] == 0
    assert (
        BASE.relation_sum(coefficients, target_origin, control, points) == target_origin
    )
    assert BASE.relation_sum(coefficients, known_origin, control, points) != known_origin
    control_sum = sum(control)
    assert control_sum == -1
    multipliers = list(range(1, 10))
    residue = (
        sum(s * m for s, m in zip(control, multipliers))
        + control_sum * (9 + multipliers[0])
    ) % 73
    assert residue == 0
    effective = (control[-1] + control_sum) % 73
    assert math.gcd(effective, 73) == 1
    known = (
        sum(s * m for s, m in zip(control[:-1], multipliers[:-1]))
        + control_sum * multipliers[0]
    )
    recovered = (-known * pow(effective, -1, 73)) % 73
    assert recovered == 9
    return {
        "status": "PASS",
        "baseline_relation": list(baseline),
        "origin_relation": list(origin_relation) if origin_relation else None,
        "control_effective_coefficient": effective,
        "baseline_checks": LAST_DIAGNOSTICS["baseline_checks"],
        "origin_checks": LAST_DIAGNOSTICS["origin_checks"],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=("selftest", "run"))
    run = parser.add_argument("rest", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if args.command == "selftest":
        print(json.dumps(selftest(), sort_keys=True))
        return
    remainder = args.rest
    run_parser = argparse.ArgumentParser()
    run_parser.add_argument("--binary", required=True)
    run_parser.add_argument("--output", required=True)
    run_parser.add_argument("--master", required=True)
    run_parser.add_argument("--primes", required=True)
    run_parser.add_argument("--families", required=True)
    run_parser.add_argument("--lifts", required=True)
    run_parser.add_argument("--r-values", required=True)
    run_parser.add_argument("--trials", type=int, required=True)
    run_args = run_parser.parse_args(remainder)

    primes = tuple(map(int, run_args.primes.split(",")))
    families = tuple(run_args.families.split(","))
    lifts = tuple(run_args.lifts.split(","))
    r_values = tuple(map(int, run_args.r_values.split(",")))
    if not all(BASE.old.is_prime(prime) for prime in primes):
        raise SystemExit("non-prime in --primes")
    pools = {
        (prime, family): BASE.old.curve_pool(
            prime, family, random.Random(f"{run_args.master}|pool|{prime}|{family}")
        )
        for prime in primes
        for family in families
    }
    jobs = [
        (prime, family, lift, r, index)
        for prime in primes
        for family in families
        for lift in lifts
        for r in r_values
        for index in range(run_args.trials)
    ]
    BASE.find_relation = find_relation
    BASE.run_trial = run_trial
    output = Path(run_args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    import tempfile
    import time

    started = time.time()
    with tempfile.TemporaryDirectory() as tempdir:
        with output.open("w") as stream:
            for number, job in enumerate(jobs, 1):
                row = run_trial(run_args.binary, tempdir, *job, run_args.master, pools)
                stream.write(json.dumps(row, sort_keys=True) + "\n")
                stream.flush()
                if number % 25 == 0 or number == len(jobs):
                    print(f"{number}/{len(jobs)}", flush=True)
    print(json.dumps({"rows": len(jobs), "seconds": time.time() - started}))


if __name__ == "__main__":
    main()
