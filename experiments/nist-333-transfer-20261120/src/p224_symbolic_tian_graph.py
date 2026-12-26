#!/usr/bin/env python3
"""Construct the exact polynomial source side of the P-224 Tian graph.

The finite-field theta evaluator is rational in the six affine source
coordinates.  For the first eight level-2 quotient coordinates its
denominators have a common projective cancellation.  This module performs
that cancellation symbolically in

    F[x1,y1,x2,y2,x3,y3] / (yi^2 - xi^3 - a*xi - b)

and returns eight polynomial Kummer coordinates.  Applying the retained
eight-by-eight Weil-basis bridge gives polynomial ``good`` coordinates.  The
main-chart Tian graph is then presented, without expanding the disjoint
source/destination blocks, by

    curve_remainder_j(s,v) = 0,
    h_i(s,v) * G_0(source) - h_0(s,v) * G_i(source) = 0,

localized at ``disc(U)*v2*h0*G0``.

This is a symbolic graph *presentation* and degree audit.  It does not prove
that the localized ideal is prime, eliminate it to six rational formulas,
cover its exceptional components, or select a sign globally.
"""

from __future__ import annotations

import argparse
import functools
import hashlib
import importlib.util
import json
import sys
from pathlib import Path


ROOT = Path(__file__).parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


systems = load_module(
    "p224_weight_four_rational_systems_for_symbolic_graph",
    ROOT / "src" / "p224_weight_four_rational_systems.py",
)
additive = systems.additive
bridge = systems.bridge
lift = systems.lift
symmetric = load_module(
    "p224_symmetric_divisor_groebner_for_symbolic_graph",
    ROOT / "src" / "p224_symmetric_divisor_groebner.py",
)


SOURCE_VARIABLES = ("x1", "y1", "x2", "y2", "x3", "y3")
SOURCE_WEIGHTS = (2, 3, 2, 3, 2, 3)
GOOD_COORDINATES = tuple(f"G{index}" for index in range(8))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class SourceRing:
    """Six-variable source coordinate ring with eager elliptic reduction."""

    def __init__(self, field, a, b):
        self.field = field
        self.a = tuple(field.e(value) for value in a)
        self.b = tuple(field.e(value) for value in b)

    def zero(self):
        return SourcePoly(self)

    def one(self):
        return SourcePoly(self, {(0,) * 6: self.field.one})

    def constant(self, value):
        value = self.field.e(value)
        return SourcePoly(self, {(0,) * 6: value} if value else {})

    def variable(self, index: int):
        exponent = [0] * 6
        exponent[index] = 1
        return SourcePoly(self, {tuple(exponent): self.field.one})

    @functools.lru_cache(maxsize=None)
    def reduce_exponent(self, exponent):
        """Reduce all yi exponents with yi^2=xi^3+a_i*xi+b_i."""
        exponent = tuple(exponent)
        coordinate = next(
            (index for index in range(3) if exponent[2 * index + 1] >= 2),
            None,
        )
        if coordinate is None:
            return ((exponent, self.field.one),)
        x_index = 2 * coordinate
        y_index = x_index + 1
        base = list(exponent)
        base[y_index] -= 2
        branches = []
        for x_increment, coefficient in (
            (3, self.field.one),
            (1, self.a[coordinate]),
            (0, self.b[coordinate]),
        ):
            if not coefficient:
                continue
            changed = list(base)
            changed[x_index] += x_increment
            for reduced, factor in self.reduce_exponent(tuple(changed)):
                branches.append((reduced, coefficient * factor))
        combined = {}
        for reduced, factor in branches:
            value = combined.get(reduced, self.field.zero) + factor
            if value:
                combined[reduced] = value
            else:
                combined.pop(reduced, None)
        return tuple(sorted(combined.items()))

    def add_reduced(self, output, exponent, coefficient):
        if not coefficient:
            return
        for reduced, factor in self.reduce_exponent(tuple(exponent)):
            value = output.get(reduced, self.field.zero) + coefficient * factor
            if value:
                output[reduced] = value
            else:
                output.pop(reduced, None)


class SourcePoly:
    """Sparse canonical polynomial in the source coordinate ring."""

    def __init__(self, ring: SourceRing, terms=None):
        self.ring = ring
        self.terms = {}
        for exponent, coefficient in (terms or {}).items():
            ring.add_reduced(self.terms, exponent, ring.field.e(coefficient))

    @classmethod
    def from_canonical(cls, ring: SourceRing, terms):
        """Build from already-reduced terms without repeating field work."""
        value = cls.__new__(cls)
        value.ring = ring
        value.terms = {
            tuple(exponent): coefficient
            for exponent, coefficient in terms.items()
            if coefficient
        }
        return value

    def _coerce(self, other):
        return other if isinstance(other, SourcePoly) else self.ring.constant(other)

    def __add__(self, other):
        other = self._coerce(other)
        if other.ring is not self.ring:
            raise TypeError("source-ring mismatch")
        output = dict(self.terms)
        for exponent, coefficient in other.terms.items():
            value = output.get(exponent, self.ring.field.zero) + coefficient
            if value:
                output[exponent] = value
            else:
                output.pop(exponent, None)
        return SourcePoly.from_canonical(self.ring, output)

    __radd__ = __add__

    def __neg__(self):
        return self.scale(-1)

    def __sub__(self, other):
        return self + (-self._coerce(other))

    def __rsub__(self, other):
        return self._coerce(other) - self

    def __mul__(self, other):
        other = self._coerce(other)
        if other.ring is not self.ring:
            raise TypeError("source-ring mismatch")
        output = {}
        for left_exponent, left_coefficient in self.terms.items():
            for right_exponent, right_coefficient in other.terms.items():
                exponent = tuple(
                    left + right
                    for left, right in zip(left_exponent, right_exponent)
                )
                self.ring.add_reduced(
                    output, exponent, left_coefficient * right_coefficient
                )
        return SourcePoly.from_canonical(self.ring, output)

    __rmul__ = __mul__

    def __pow__(self, exponent: int):
        if exponent < 0:
            raise ValueError("negative source-polynomial exponent")
        result = self.ring.one()
        base = self
        while exponent:
            if exponent & 1:
                result = result * base
            exponent >>= 1
            if exponent:
                base = base * base
        return result

    def scale(self, coefficient):
        coefficient = self.ring.field.e(coefficient)
        if not coefficient:
            return self.ring.zero()
        output = {}
        for exponent, value in self.terms.items():
            product = coefficient * value
            if product:
                output[exponent] = product
        return SourcePoly.from_canonical(self.ring, output)

    def evaluate(self, argument):
        values = [coordinate for point in argument for coordinate in point]
        if len(values) != 6:
            raise ValueError("three affine source points required")
        powers = []
        for index, value in enumerate(values):
            maximum = max((e[index] for e in self.terms), default=0)
            row = [self.ring.field.one]
            for _ in range(maximum):
                row.append(row[-1] * value)
            powers.append(row)
        result = self.ring.field.zero
        for exponent, coefficient in self.terms.items():
            value = coefficient
            for index, power in enumerate(exponent):
                value *= powers[index][power]
            result += value
        return result

    def weighted_degree(self):
        return max(
            (
                sum(weight * power for weight, power in zip(SOURCE_WEIGHTS, exponent))
                for exponent in self.terms
            ),
            default=-1,
        )

    def coordinate_weighted_degrees(self):
        return [
            max(
                (
                    2 * exponent[2 * coordinate]
                    + 3 * exponent[2 * coordinate + 1]
                    for exponent in self.terms
                ),
                default=-1,
            )
            for coordinate in range(3)
        ]

    def digest(self):
        digest = hashlib.sha256()
        for exponent, coefficient in sorted(self.terms.items()):
            encoded = [list(exponent), bridge.encode(coefficient)]
            digest.update(
                json.dumps(encoded, sort_keys=True, separators=(",", ":")).encode()
            )
            digest.update(b"\n")
        return digest.hexdigest()

    def profile(self):
        return {
            "sha256": self.digest(),
            "term_count": len(self.terms),
            "source_weighted_degree": self.weighted_degree(),
            "per_factor_weighted_degrees": self.coordinate_weighted_degrees(),
        }


def translated_line_numerator(ring, engine, coordinate, shift, torsion):
    """Numerator of the retained Weil line after translating by ``shift``.

    The common denominator is ``(x-shift_x)^3``.  Returning that denominator
    for the constant torsion term gives every summand of a theta numerator the
    same denominator.
    """
    x = ring.variable(2 * coordinate)
    y = ring.variable(2 * coordinate + 1)
    shift_x, shift_y = shift
    difference = x - shift_x
    slope_numerator = y - shift_y
    x_numerator = slope_numerator**2 - (x + shift_x) * difference**2
    y_numerator = (
        slope_numerator * (x * difference**2 - x_numerator)
        - y * difference**3
    )
    denominator = difference**3
    if torsion is None:
        return denominator
    center_x, center_y = torsion[0], -torsion[1]
    curve_a = engine.a[coordinate]
    tangent_slope = (3 * center_x * center_x + curve_a) / (2 * center_y)
    return (
        y_numerator
        - denominator.scale(center_y)
        - (x_numerator * difference - denominator.scale(center_x)).scale(
            tangent_slope
        )
    )


def theta_numerators(ring, engine):
    cache = {}
    output = {}
    for index in range(8):
        bits = tuple((index >> coordinate) & 1 for coordinate in range(3))
        total = ring.zero()
        for coefficients, kernel_point in engine.kernel.items():
            term = ring.constant(engine.alpha[coefficients])
            for coordinate, torsion in enumerate(kernel_point):
                # theta(P+Q2) internally evaluates its Weil lines at
                # P+Q2+Q3=P+Q1.  For bit zero it evaluates at P+Q3.
                shift = (
                    engine.q1[coordinate]
                    if bits[coordinate]
                    else engine.q3[coordinate]
                )
                key = (coordinate, bits[coordinate], torsion)
                if key not in cache:
                    cache[key] = translated_line_numerator(
                        ring, engine, coordinate, shift, torsion
                    )
                term = term * cache[key]
            total = total + term
        if not total.terms:
            raise AssertionError(f"theta numerator {index} vanished symbolically")
        output[index] = total
    return output, cache


def formula_digest(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def source_kummer_factorization(ring, engine, quotient, theta_null):
    """Return a compact exact factorization of the polynomial coordinates."""
    theta, line_cache = theta_numerators(ring, engine)
    roots = bridge.ft.quotient_normalization_roots(quotient, ring.field)
    terms = {}
    for index in range(8):
        characteristic = engine.char_from_index(index)
        bits = characteristic[3:]
        factor_roots = []
        for coordinate, bit in enumerate(bits):
            root = engine.q3[coordinate][0] if bit else engine.q1[coordinate][0]
            factor_roots.append(root)
        scalar = quotient["scalar"][characteristic]
        scalar *= bridge.ft.quotient_normalization_factor(
            characteristic, roots, ring.field
        )
        theta_profile = theta[index].profile()
        # Squaring can replace one y_i^2 by three curve terms in each factor;
        # the three independent cubic factors contribute at most 4^3 terms.
        term_upper_bound = theta_profile["term_count"] ** 2 * 27 * 64
        profile = {
            "theta_numerator_sha256": theta_profile["sha256"],
            "characteristic": list(characteristic),
            "scalar": bridge.encode(scalar),
            "factor_roots": bridge.encode(factor_roots),
            "source_weighted_degree_upper_bound": (
                2 * theta_profile["source_weighted_degree"] + 18
            ),
            "expanded_term_count_upper_bound": term_upper_bound,
        }
        profile["sha256"] = formula_digest(profile)
        terms[index] = {
            "theta": theta[index],
            "scalar": scalar,
            "factor_roots": tuple(factor_roots),
            "profile": profile,
        }

    coordinate_profiles = []
    for row in range(8):
        profile = {
            "walsh_row": row,
            "theta_null_inverse": bridge.encode(theta_null[row].inverse()),
            "quotient_term_sha256": [terms[index]["profile"]["sha256"] for index in range(8)],
            "source_weighted_degree_upper_bound": max(
                terms[index]["profile"]["source_weighted_degree_upper_bound"]
                for index in range(8)
            ),
            "expanded_term_count_upper_bound": sum(
                terms[index]["profile"]["expanded_term_count_upper_bound"]
                for index in range(8)
            ),
        }
        profile["sha256"] = formula_digest(profile)
        coordinate_profiles.append(profile)
    return coordinate_profiles, theta, terms, line_cache


def evaluate_factorized_kummer(argument, terms, theta_null, field):
    theta_polynomials = [terms[index]["theta"] for index in range(8)]
    theta_values = evaluate_polynomial_family(theta_polynomials, argument)
    term_values = []
    for index in range(8):
        row = terms[index]
        value = row["scalar"] * theta_values[index] ** 2
        for coordinate, root in enumerate(row["factor_roots"]):
            value *= (argument[coordinate][0] - root) ** 3
        term_values.append(value)
    return [
        sum(
            (
                bridge.sign_pair(row, column) * term_values[column]
                for column in range(8)
            ),
            field.zero,
        )
        / theta_null[row]
        for row in range(8)
    ]


def evaluate_polynomial_family(polynomials, argument):
    """Evaluate polynomials with shared monomial powers computed once."""
    if not polynomials:
        return []
    ring = polynomials[0].ring
    if any(polynomial.ring is not ring for polynomial in polynomials):
        raise TypeError("source-ring mismatch in polynomial family")
    values = [coordinate for point in argument for coordinate in point]
    exponents = sorted(
        {exponent for polynomial in polynomials for exponent in polynomial.terms}
    )
    powers = []
    for index, value in enumerate(values):
        maximum = max((exponent[index] for exponent in exponents), default=0)
        row = [ring.field.one]
        for _ in range(maximum):
            row.append(row[-1] * value)
        powers.append(row)
    monomials = {}
    for exponent in exponents:
        value = ring.field.one
        for index, power in enumerate(exponent):
            value *= powers[index][power]
        monomials[exponent] = value
    return [
        sum(
            (
                coefficient * monomials[exponent]
                for exponent, coefficient in polynomial.terms.items()
            ),
            ring.field.zero,
        )
        for polynomial in polynomials
    ]


def bridged_coordinate_profiles(matrix, coordinate_profiles):
    output = []
    for index, row in enumerate(matrix):
        nonzero = [column for column, coefficient in enumerate(row) if coefficient]
        profile = {
            "bridge_row": index,
            "nonzero_source_coordinates": nonzero,
            "source_coordinate_sha256": [
                coordinate_profiles[column]["sha256"] for column in nonzero
            ],
            "source_weighted_degree_upper_bound": max(
                coordinate_profiles[column]["source_weighted_degree_upper_bound"]
                for column in nonzero
            ),
            "expanded_term_count_upper_bound": sum(
                coordinate_profiles[column]["expanded_term_count_upper_bound"]
                for column in nonzero
            ),
        }
        profile["sha256"] = formula_digest(profile)
        output.append(profile)
    return output


def destination_profile(polynomial):
    degrees = [sum(exponent[:6]) for exponent in polynomial.terms]
    return {
        "sha256": hashlib.sha256(
            json.dumps(
                polynomial.encoded_terms(), sort_keys=True, separators=(",", ":")
            ).encode()
        ).hexdigest(),
        "term_count": len(polynomial.terms),
        "total_degree": max(degrees, default=-1),
    }


def load_fixture_rows(paths, field):
    rows = {}
    hashes = {}
    for path, expected_format in paths:
        payload = json.loads(path.read_text())
        if payload.get("format") != expected_format or payload.get("curve") != "P-224":
            raise ValueError(f"unqualified source fixture artifact {path}")
        hashes[path.name] = sha256(path)
        for row in payload.get("fixtures", []):
            encoded = row.get("source_argument")
            if row.get("source_argument_sha256") != additive.json_digest(encoded):
                raise ValueError(f"source fixture digest mismatch for {row.get('name')}")
            name = row["name"]
            if name in rows:
                raise ValueError(f"duplicate source fixture {name}")
            rows[name] = additive.decode_argument(encoded, field)
    return rows, hashes


def load_expected_kummers(paths, field):
    rows = {}
    hashes = {}
    for path, expected_format in paths:
        payload = json.loads(path.read_text())
        if payload.get("format") != expected_format or payload.get("curve") != "P-224":
            raise ValueError(f"unqualified Tian-system artifact {path}")
        hashes[path.name] = sha256(path)
        for row in payload.get("systems", []):
            name = row.get("name")
            if not name or name in rows:
                raise ValueError(f"duplicate Tian-system fixture {name}")
            rows[name] = lift.decode_vector(row["source_kummer"], field)
    return rows, hashes


def projective_equal(left, right):
    pivot = next(
        (index for index, (a, b) in enumerate(zip(left, right)) if a and b),
        None,
    )
    if pivot is None:
        return not any(left) and not any(right)
    return all(
        left[index] * right[pivot] == right[index] * left[pivot]
        for index in range(len(left))
    )


def graph_relation_digest(index, good_profiles, h_profiles):
    payload = {
        "relation": f"h{index}*G0-h0*G{index}",
        "left": [h_profiles[index]["sha256"], good_profiles[0]["sha256"]],
        "right": [h_profiles[0]["sha256"], good_profiles[index]["sha256"]],
    }
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def build_certificate(
    bridge_path: Path,
    additive_path: Path,
    prior_source_path: Path,
    source_path: Path,
    additive_systems_path: Path,
    prior_systems_path: Path,
    systems_path: Path,
    interpolation_path: Path,
    protocol_path: Path,
):
    shared = additive.build_system_contexts(
        bridge_path, additive_path, context_names=()
    )
    field = shared["target"].field
    engine = shared["engine"]
    quotient = shared["quotient"]
    theta_null = shared["theta_null"]
    matrix = shared["matrix"]
    ring = SourceRing(field, engine.data["a"], engine.data["b"])

    coordinate_profiles, theta, quotient_terms, line_cache = source_kummer_factorization(
        ring, engine, quotient, theta_null
    )
    good_profiles = bridged_coordinate_profiles(matrix, coordinate_profiles)

    fixture_rows, fixture_hashes = load_fixture_rows(
        [
            (additive_path, "nist-p224-additive-source-fixtures-v1"),
            (prior_source_path, "nist-p224-interpolation-source-fixtures-v1"),
            (source_path, "nist-p224-weight-four-rational-source-fixtures-v1"),
        ],
        field,
    )
    expected_kummers, system_hashes = load_expected_kummers(
        [
            (additive_systems_path, "nist-p224-additive-tian-systems-v1"),
            (prior_systems_path, "nist-p224-interpolation-tian-systems-v1"),
            (systems_path, "nist-p224-weight-four-rational-tian-systems-v1"),
        ],
        field,
    )
    interpolation = json.loads(interpolation_path.read_text())
    if (
        interpolation.get("format")
        != "nist-p224-weight-four-rational-interpolation-v1"
        or interpolation.get("curve") != "P-224"
        or not interpolation.get("frozen_weight_four_rational_rung_rejected")
    ):
        raise ValueError("unqualified selected-sample artifact")
    selected = interpolation.get("selected_samples", {})
    if (
        not selected
        or not set(selected).issubset(fixture_rows)
        or not set(selected).issubset(expected_kummers)
    ):
        raise ValueError("selected symbolic-graph fixtures are incomplete")

    system = symmetric.SymmetricDivisorSystem(
        shared["target"], shared["labels"], shared["functions"], shared["r2"]
    )
    source_replays = []
    graph_replays = []
    for name in sorted(selected):
        argument = fixture_rows[name]
        expected_kummer = expected_kummers[name]
        actual_kummer = evaluate_factorized_kummer(
            argument, quotient_terms, theta_null, field
        )
        if not projective_equal(actual_kummer, expected_kummer):
            raise AssertionError(f"{name} symbolic source Kummer replay failed")
        expected_good = bridge.apply_bridge(matrix, expected_kummer, field)
        actual_good = bridge.apply_bridge(matrix, actual_kummer, field)
        if not projective_equal(actual_good, expected_good):
            raise AssertionError(f"{name} symbolic good-coordinate replay failed")

        symmetric_coordinates = [
            bridge.decode_p224(value, field)
            for value in selected[name]["symmetric_coordinates"]
        ]
        values = symmetric_coordinates + [field.zero]
        curve_residuals = [polynomial.evaluate(values) for polynomial in system.curves]
        h_values = [polynomial.evaluate(values) for polynomial in system.h]
        graph_residuals = [
            h_values[index] * actual_good[0]
            - h_values[0] * actual_good[index]
            for index in range(1, 8)
        ]
        discriminant = system.discriminant.evaluate(values)
        saturation = (
            discriminant
            * symmetric_coordinates[5]
            * h_values[0]
            * actual_good[0]
        )
        if any(curve_residuals) or any(graph_residuals) or not saturation:
            raise AssertionError(f"{name} factorized Tian graph replay failed")
        source_replays.append(
            {
                "name": name,
                "source_argument_sha256": selected[name]["source_argument_sha256"],
                "symbolic_kummer_sha256": additive.json_digest(
                    bridge.encode(actual_kummer)
                ),
                "symbolic_good_sha256": additive.json_digest(
                    bridge.encode(actual_good)
                ),
            }
        )
        graph_replays.append(
            {
                "name": name,
                "divisor_sha256": selected[name]["divisor_sha256"],
                "curve_residual_count": len(curve_residuals),
                "graph_residual_count": len(graph_residuals),
                "main_chart_saturation_nonzero": True,
            }
        )

    # A one-coefficient mutation must change the projective source image.
    first_name = sorted(selected)[0]
    first_argument = fixture_rows[first_name]
    unmutated_values = evaluate_factorized_kummer(
        first_argument, quotient_terms, theta_null, field
    )
    mutated_values = list(unmutated_values)
    mutated_values[0] += field.one
    if projective_equal(
        mutated_values,
        unmutated_values,
    ):
        raise AssertionError("unit source-coordinate mutation was not detected")

    theta_profiles = [theta[index].profile() for index in range(8)]
    quotient_profiles = [quotient_terms[index]["profile"] for index in range(8)]
    h_profiles = [destination_profile(polynomial) for polynomial in system.h]
    curve_profiles = [
        destination_profile(polynomial) for polynomial in system.curves
    ]
    graph_relations = []
    for index in range(1, 8):
        graph_relations.append(
            {
                "equation": f"h{index}(s,v)*G0(source)-h0(s,v)*G{index}(source)=0",
                "sha256": graph_relation_digest(index, good_profiles, h_profiles),
                "source_weighted_degree_upper_bound": max(
                    good_profiles[0]["source_weighted_degree_upper_bound"],
                    good_profiles[index]["source_weighted_degree_upper_bound"],
                ),
                "destination_total_degree": max(
                    h_profiles[0]["total_degree"],
                    h_profiles[index]["total_degree"],
                ),
            }
        )

    input_hashes = {
        bridge_path.name: sha256(bridge_path),
        interpolation_path.name: sha256(interpolation_path),
        protocol_path.name: sha256(protocol_path),
        **fixture_hashes,
        **system_hashes,
    }
    return {
        "format": "nist-p224-symbolic-tian-graph-presentation-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": dict(sorted(input_hashes.items())),
        "source_ring": {
            "coefficient_field": "accepted P-224 degree-six field",
            "variables": list(SOURCE_VARIABLES),
            "relations": [
                f"y{index}^2=x{index}^3+a*x{index}+b" for index in range(1, 4)
            ],
            "weights": dict(zip(SOURCE_VARIABLES, SOURCE_WEIGHTS)),
        },
        "projective_cancellation": {
            "theta_line_denominator": "product_i (xi-shift_i_x)^3",
            "quotient_coordinate_after_cancellation": (
                "c_b*T_b(source)^2*product_i "
                "((xi-e3)^3 if b_i=1 else (xi-e1)^3)"
            ),
            "kummer_coordinate": (
                "theta_null[a]^-1*sum_b (-1)^<a,b>*quotient_b"
            ),
            "common_denominator_removed_projectively": True,
        },
        "line_numerator_count": len(line_cache),
        "theta_numerators": theta_profiles,
        "quotient_terms": quotient_profiles,
        "source_kummer_coordinates": {
            "names": [f"K{index}" for index in range(8)],
            "profiles": coordinate_profiles,
        },
        "bridged_good_coordinates": {
            "names": list(GOOD_COORDINATES),
            "profiles": good_profiles,
        },
        "main_chart_graph_presentation": {
            "destination_curve_generators": curve_profiles,
            "destination_good_functions": h_profiles,
            "cross_relations": graph_relations,
            "localization_factors": ["disc(U)", "v2", "h0(s,v)", "G0(source)"],
            "rabinowitsch_equation": "tau*disc(U)*v2*h0(s,v)*G0(source)-1=0",
            "expanded_groebner_saturation_computed": False,
            "elimination_to_six_rational_coordinates_computed": False,
            "generic_sign_selected": False,
        },
        "fixture_replay": {
            "sample_count": len(source_replays),
            "source": source_replays,
            "graph": graph_replays,
        },
        "checks": {
            "all_symbolic_source_kummer_replays_projectively_exact": True,
            "all_symbolic_good_coordinate_replays_projectively_exact": True,
            "all_selected_divisors_satisfy_factorized_graph": True,
            "all_selected_divisors_lie_on_main_chart": True,
            "unit_source_coordinate_mutation_rejected": True,
        },
        "exceptional_atlas": {
            "disc_U_zero_covered": False,
            "v2_zero_covered": False,
            "good_pivot_zero_covered": False,
            "source_pivot_zero_covered": False,
        },
        "symbolic_source_kummer_verified": True,
        "factorized_main_chart_graph_presented": True,
        "symbolic_global_map_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            "exact polynomial source Kummer coordinates, retained Weil-basis "
            "bridge, factorized localized Tian graph presentation, and finite "
            "replay; no Groebner saturation, elimination formula, exceptional "
            "atlas, global sign, transpose, DLP reduction, or speed claim"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--bridge",
        type=Path,
        default=ROOT / "artifacts" / "p224_destination_weil_bridge.json",
    )
    parser.add_argument(
        "--additive",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_source_fixtures.json",
    )
    parser.add_argument(
        "--prior-source",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
    )
    parser.add_argument(
        "--source",
        type=Path,
        default=ROOT / "artifacts" / "p224_weight_four_rational_source_fixtures.json",
    )
    parser.add_argument(
        "--interpolation",
        type=Path,
        default=ROOT / "artifacts" / "p224_weight_four_rational_interpolation.json",
    )
    parser.add_argument(
        "--additive-systems",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_tian_systems.json",
    )
    parser.add_argument(
        "--prior-systems",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
    )
    parser.add_argument(
        "--systems",
        type=Path,
        default=ROOT / "artifacts" / "p224_weight_four_rational_tian_systems.json",
    )
    parser.add_argument(
        "--protocol",
        type=Path,
        default=ROOT / "SYMBOLIC_GRAPH_PROTOCOL.md",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "artifacts" / "p224_symbolic_tian_graph.json",
    )
    args = parser.parse_args()
    result = build_certificate(
        args.bridge,
        args.additive,
        args.prior_source,
        args.source,
        args.additive_systems,
        args.prior_systems,
        args.systems,
        args.interpolation,
        args.protocol,
    )
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
