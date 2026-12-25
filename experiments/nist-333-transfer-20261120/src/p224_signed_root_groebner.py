#!/usr/bin/env python3
"""Export the exact P-224 Tian lift system to a large-prime Singular ring.

Singular's ordinary finite-field coefficient syntax is limited to machine-size
characteristics.  This exporter instead realizes the retained degree-six
field as an irreducible quotient of ``(ZZ/p)[a]`` and places Tian's seven
unknowns in a higher monomial-ordering block.  The quotient uses the primitive
element ``a = z + u`` from the retained cubic-over-quadratic tower.

The generated script computes a producer-side standard basis only.  A signed
divisor is not claimed until a root is extracted and replayed through
``signed_divisor_lift.py --verify-source-root``.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "signed_divisor_lift", ROOT / "src" / "signed_divisor_lift.py"
)
lift = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["signed_divisor_lift"] = lift
SPEC.loader.exec_module(lift)


VARIABLES = ("x1", "y1", "x2", "y2", "x3", "y3", "t")


def solve_mod_prime(matrix, rhs, prime):
    """Solve a square linear system over F_p."""
    size = len(rhs)
    augmented = [
        [int(matrix[row][column]) % prime for column in range(size)]
        + [int(rhs[row]) % prime]
        for row in range(size)
    ]
    for column in range(size):
        pivot = next(
            (row for row in range(column, size) if augmented[row][column]),
            None,
        )
        if pivot is None:
            raise ZeroDivisionError("singular primitive-element basis")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        inverse = pow(augmented[column][column], -1, prime)
        augmented[column] = [
            value * inverse % prime for value in augmented[column]
        ]
        for row in range(size):
            if row == column:
                continue
            scale = augmented[row][column]
            if scale:
                augmented[row] = [
                    (left - scale * right) % prime
                    for left, right in zip(augmented[row], augmented[column])
                ]
    return [augmented[row][-1] for row in range(size)]


def tower_coordinates(value, prime):
    """Return coefficients on 1,z,z^2,u,uz,uz^2 for the P-224 tower."""
    if len(value.coeffs) != 3:
        raise TypeError("expected a cubic-over-quadratic field element")
    ordinary = []
    radical = []
    for coefficient in value.coeffs:
        if len(coefficient.a.coeffs) != 1 or len(coefficient.b.coeffs) != 1:
            raise TypeError("expected a prime-field quadratic base")
        ordinary.append(coefficient.a.coeffs[0] % prime)
        radical.append(coefficient.b.coeffs[0] % prime)
    return ordinary + radical


class PrimitiveModel:
    """The exact isomorphism from the retained tower to F_p[a]/(m(a))."""

    def __init__(self, field):
        self.field = field
        self.prime = field.base.base.p
        z = field.generator
        u = field.e([field.base.u, field.base.zero, field.base.zero])
        self.alpha = z + u
        self.powers = [field.one]
        for _ in range(6):
            self.powers.append(self.powers[-1] * self.alpha)
        self.basis_matrix = [
            [tower_coordinates(self.powers[column], self.prime)[row] for column in range(6)]
            for row in range(6)
        ]
        relation = solve_mod_prime(
            self.basis_matrix,
            tower_coordinates(self.powers[6], self.prime),
            self.prime,
        )
        self.minpoly = [(-coefficient) % self.prime for coefficient in relation] + [1]
        if self.encode(self.alpha) != [0, 1, 0, 0, 0, 0]:
            raise AssertionError("primitive element did not encode as a")
        residual = self.powers[6]
        for exponent, coefficient in enumerate(self.minpoly[:6]):
            residual += self.powers[exponent] * coefficient
        if residual:
            raise AssertionError("primitive minimal polynomial does not vanish")

    def encode(self, value):
        return solve_mod_prime(
            self.basis_matrix,
            tower_coordinates(value, self.prime),
            self.prime,
        )

    def decode(self, coefficients):
        if len(coefficients) != 6:
            raise ValueError("primitive-element encoding must have six coefficients")
        return sum(
            (
                self.powers[index] * (int(coefficient) % self.prime)
                for index, coefficient in enumerate(coefficients)
            ),
            self.field.zero,
        )


def singular_sum(terms):
    terms = [term for term in terms if term and term != "0"]
    return "+".join(terms) if terms else "0"


def singular_alpha_polynomial(coefficients):
    terms = []
    for exponent, coefficient in enumerate(coefficients):
        if not coefficient:
            continue
        monomial = (
            "1" if exponent == 0 else ("a" if exponent == 1 else f"a^{exponent}")
        )
        terms.append(monomial if coefficient == 1 else f"{coefficient}*{monomial}")
    return singular_sum(terms)


def singular_polynomial(polynomial, model, variables=VARIABLES):
    terms = []
    for exponents, coefficient in sorted(polynomial.terms.items()):
        factors = []
        encoded = singular_alpha_polynomial(model.encode(coefficient))
        factors.append(f"({encoded})")
        for variable, exponent in zip(variables, exponents):
            if exponent == 1:
                factors.append(variable)
            elif exponent:
                factors.append(f"{variable}^{exponent}")
        terms.append("*".join(factors))
    return singular_sum(terms)


def load_source_system(bridge_path):
    bridge_json = json.loads(bridge_path.read_text())
    if (
        bridge_json.get("format") != "nist-p224-destination-weil-bridge-v1"
        or bridge_json.get("curve") != "P-224"
        or bridge_json.get("fit_rank") != 8
    ):
        raise ValueError("expected the qualified P-224 destination bridge")
    setup, target, labels, functions, r2, hashes = lift.bridge.load_p224()
    system = lift.LiftSystem(target, labels, functions, r2)
    engine = lift.bridge.ft.P224ThetaEngine(setup)
    quotient = engine.quotient_theta_data()
    theta_null = lift.decode_vector(bridge_json["theta_null"], target.field)
    matrix = [
        lift.decode_vector(row, target.field)
        for row in bridge_json["good_from_kummer"]
    ]
    source_kummer = lift.source_kummer(engine, quotient, theta_null)
    source_image = lift.bridge.apply_bridge(matrix, source_kummer, target.field)
    pivot, normalized, equations = system.equations(source_image)
    pool = lift.bridge.contact_point_pool(target)
    control_indices = bridge_json["heldout"][0]["support_indices"]
    control_points = [pool[index] for index in control_indices]
    control_image = lift.bridge.good_values(
        control_points, r2, labels, functions, target.field
    )
    control_pivot, _, control_equations = system.equations(control_image)
    control_values = [
        coordinate for point in control_points for coordinate in point[:2]
    ] + [target.field.zero]
    omega = system.omega.evaluate(control_values)
    control_values[6] = (
        system.h[control_pivot].evaluate(control_values) * omega
    ).inverse()
    lift.require_exact_root(control_equations, control_values)
    return target, equations, control_equations, control_values, {
        "input_sha256": hashes,
        "pivot": pivot,
        "normalized_good_image": lift.bridge.encode(normalized),
        "system_sha256": lift.canonical_digest(equations),
        "julia_control_support_indices": control_indices,
        "julia_control_system_sha256": lift.canonical_digest(control_equations),
    }


def render_singular(equations, model, metadata_path, variables=VARIABLES):
    p = model.prime
    minpoly = singular_alpha_polynomial(model.minpoly)
    rendered = [
        singular_polynomial(polynomial, model, variables) for polynomial in equations
    ]
    unknowns = ",".join(variables)
    lines = [
        f"ring ambient=(ZZ/{p}),({unknowns},a),(dp({len(variables)}),dp(1));",
        f"ideal extension={minpoly};",
        "qring exact_field=std(extension);",
        "option(redSB);",
        "ideal source=" + ",\n".join(rendered) + ";",
        '"__SYSTEM_BEGIN__";',
        "size(source);",
        "int started=timer;",
        "ideal G=std(source);",
        '"__GB_SECONDS__";',
        "timer-started;",
        '"__VDIM__";',
        "vdim(G);",
        '"__GB_BEGIN__";',
        "G;",
        '"__GB_END__";',
        f'"__METADATA__ {metadata_path}";',
        "quit;",
    ]
    return "\n".join(lines) + "\n"


def julia_alpha_polynomial(coefficients):
    terms = []
    for exponent, coefficient in enumerate(coefficients):
        if not coefficient:
            continue
        monomial = "one(K)" if exponent == 0 else ("a" if exponent == 1 else f"a^{exponent}")
        terms.append(monomial if coefficient == 1 else f"K({coefficient})*{monomial}")
    return singular_sum(terms)


def julia_prime_polynomial(coefficients, variable="z"):
    terms = []
    for exponent, coefficient in enumerate(coefficients):
        if not coefficient:
            continue
        monomial = (
            "one(Ta)"
            if exponent == 0
            else (variable if exponent == 1 else f"{variable}^{exponent}")
        )
        terms.append(
            monomial if coefficient == 1 else f"Ta({coefficient})*{monomial}"
        )
    return singular_sum(terms)


def julia_polynomial(polynomial, model, variables=VARIABLES):
    terms = []
    for exponents, coefficient in sorted(polynomial.terms.items()):
        factors = [f"({julia_alpha_polynomial(model.encode(coefficient))})"]
        for variable, exponent in zip(variables, exponents):
            if exponent == 1:
                factors.append(variable)
            elif exponent:
                factors.append(f"{variable}^{exponent}")
        terms.append("*".join(factors))
    return singular_sum(terms)


def render_julia(
    equations,
    control_equations,
    control_values,
    model,
    basis_path,
    variables=VARIABLES,
):
    minpoly = julia_prime_polynomial(model.minpoly)
    rendered = [julia_polynomial(polynomial, model, variables) for polynomial in equations]
    rendered_control = [
        julia_polynomial(polynomial, model, variables)
        for polynomial in control_equations
    ]
    rendered_values = [
        julia_alpha_polynomial(model.encode(value)) for value in control_values
    ]
    variable_array = ",".join(f'"{variable}"' for variable in variables)
    assignments = ",".join(variables)
    lines = [
        "using Nemo, Groebner",
        f"p=ZZ({model.prime})",
        'Fp=GF(p)',
        'Ta,z=polynomial_ring(Fp,"z")',
        f"K,a=finite_field({minpoly},\"a\")",
        f"R,generators=polynomial_ring(K,[{variable_array}],internal_ordering=:degrevlex)",
        f"{assignments}=generators",
        "control=[" + ",\n".join(rendered_control) + "]",
        "control_values=[" + ",".join(rendered_values) + "]",
        "for polynomial in control",
        "  @assert iszero(evaluate(polynomial,control_values))",
        "end",
        'println("__CONTROL_OK__")',
        "source=[" + ",\n".join(rendered) + "]",
        'println("__SYSTEM_BEGIN__")',
        "println(length(source))",
        "flush(stdout)",
        "started=time()",
        "G=groebner(source,ordering=DegRevLex())",
        'println("__GB_SECONDS__")',
        "println(time()-started)",
        'println("__GB_LENGTH__")',
        "println(length(G))",
        f'open("{basis_path}","w") do io',
        "  for (index,polynomial) in enumerate(G)",
        '    println(io,"G[",index,"]=",polynomial)',
        "  end",
        "end",
        'println("__GB_END__")',
    ]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bridge", type=Path, required=True)
    parser.add_argument("--qualified-system", type=Path)
    parser.add_argument("--singular-script", type=Path, required=True)
    parser.add_argument("--julia-script", type=Path)
    parser.add_argument("--julia-basis", type=Path)
    parser.add_argument("--metadata-out", type=Path, required=True)
    args = parser.parse_args()

    target, equations, control_equations, control_values, source = load_source_system(
        args.bridge
    )
    if args.qualified_system:
        qualified = json.loads(args.qualified_system.read_text())
        retained = qualified.get("source_fixture", {}).get("system_sha256")
        if retained != source["system_sha256"]:
            raise ValueError("regenerated system does not match the qualified system")
    model = PrimitiveModel(target.field)
    metadata = {
        "format": "nist-p224-tian-singular-groebner-export-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "bridge_sha256": hashlib.sha256(args.bridge.read_bytes()).hexdigest(),
        "qualified_system_sha256": (
            hashlib.sha256(args.qualified_system.read_bytes()).hexdigest()
            if args.qualified_system
            else None
        ),
        "system_sha256": source["system_sha256"],
        "input_sha256": source["input_sha256"],
        "source_pivot": source["pivot"],
        "julia_control_support_indices": source["julia_control_support_indices"],
        "julia_control_system_sha256": source["julia_control_system_sha256"],
        "prime": hex(model.prime),
        "primitive_element": "a=z+u",
        "primitive_minpoly_low_to_high": [hex(value) for value in model.minpoly],
        "variables": list(VARIABLES),
        "equation_count": len(equations),
        "equation_term_counts": [len(polynomial.terms) for polynomial in equations],
        "monomial_order": "dp(x1,y1,x2,y2,x3,y3,t),dp(a)",
        "backend": "Singular std over (ZZ/p)[a]/(minpoly)",
        "roots_computed": False,
        "signed_divisor_constructed": False,
        "scope": "exact hash-bound Groebner export; no root or signed divisor is claimed",
    }
    args.metadata_out.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")
    args.singular_script.write_text(render_singular(equations, model, args.metadata_out))
    if bool(args.julia_script) != bool(args.julia_basis):
        parser.error("--julia-script and --julia-basis must be supplied together")
    if args.julia_script:
        args.julia_script.write_text(
            render_julia(
                equations,
                control_equations,
                control_values,
                model,
                args.julia_basis,
            )
        )
    print(json.dumps(metadata, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
