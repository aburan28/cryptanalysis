#!/usr/bin/env python3
"""Generate and import deterministic generic P-224 quartic points.

The destination bridge's original training set consists only of bitangent
contact points.  This helper emits a small Nemo script that intersects the
accepted quartic with deterministic affine lines over F_(p^6), factors the
degree-four restrictions, and records ordinary affine points.  The importer
maps the primitive-element coefficients back to the retained Python tower and
checks every point directly on the accepted quartic.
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
    "p224_signed_root_groebner", ROOT / "src" / "p224_signed_root_groebner.py"
)
groebner = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_signed_root_groebner"] = groebner
SPEC.loader.exec_module(groebner)
lift = groebner.lift


def render_sampler(target, model, raw_out, count, maximum_attempts):
    minpoly = groebner.julia_prime_polynomial(model.minpoly)
    quartic_terms = []
    for (x_degree, y_degree, _), coefficient in sorted(target.quartic.items()):
        factors = [f"({groebner.julia_alpha_polynomial(model.encode(coefficient))})"]
        if x_degree == 1:
            factors.append("x")
        elif x_degree:
            factors.append(f"x^{x_degree}")
        if y_degree == 1:
            factors.append("line_y")
        elif y_degree:
            factors.append(f"line_y^{y_degree}")
        quartic_terms.append("*".join(factors))
    quartic = groebner.singular_sum(quartic_terms)
    return "\n".join(
        [
            "using Nemo",
            f"p=ZZ({model.prime})",
            "Fp=GF(p)",
            'Ta,z=polynomial_ring(Fp,"z")',
            f'K,a=finite_field({minpoly},"a")',
            'Px,x=polynomial_ring(K,"x")',
            "seen=Set{String}()",
            "rows=String[]",
            f"for attempt in 1:{maximum_attempts}",
            "  m=a+K(attempt)",
            "  b=a^2+K(attempt^2+17)",
            "  line_y=m*x+b",
            f"  restriction={quartic}",
            "  for xr in roots(restriction)",
            "    yr=m*xr+b",
            "    @assert iszero(evaluate(restriction,xr))",
            "    values=vcat([coeff(xr,index) for index in 0:5],[coeff(yr,index) for index in 0:5])",
            "    row=join(string.(values),'\\t')",
            "    if !(row in seen)",
            "      push!(seen,row)",
            "      push!(rows,row)",
            "    end",
            "  end",
            f"  if length(rows)>={count}",
            "    break",
            "  end",
            "end",
            f"@assert length(rows)>={count}",
            f'open("{raw_out}","w") do io',
            f"  for row in rows[1:{count}]",
            "    println(io,row)",
            "  end",
            "end",
            'println("__GENERIC_POINTS__")',
            f"println({count})",
        ]
    ) + "\n"


def import_points(raw_path, sampler_path, out_path):
    _, target, _, _, _, hashes = lift.bridge.load_p224()
    model = groebner.PrimitiveModel(target.field)
    points = []
    seen = set()
    for line_number, line in enumerate(raw_path.read_text().splitlines(), 1):
        values = line.split("\t")
        if len(values) != 12:
            raise ValueError(f"raw point row {line_number} does not have 12 coefficients")
        coefficients = [int(value) for value in values]
        x = model.decode(coefficients[:6])
        y = model.decode(coefficients[6:])
        point = (x, y, target.field.one)
        key = tuple(coefficients)
        if key in seen:
            raise ValueError("duplicate generic point")
        seen.add(key)
        if target.curve_value([x], [y]):
            raise ValueError(f"generic point {line_number} is not on the quartic")
        points.append(point)
    if len(points) < 16:
        raise ValueError("generic point artifact must retain at least 16 points")
    artifact = {
        "format": "nist-p224-generic-quartic-points-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": hashes,
        "sampler_sha256": hashlib.sha256(sampler_path.read_bytes()).hexdigest(),
        "raw_sha256": hashlib.sha256(raw_path.read_bytes()).hexdigest(),
        "field_model": {
            "prime": hex(model.prime),
            "primitive_element": "a=z+u",
            "primitive_minpoly_low_to_high": [hex(value) for value in model.minpoly],
        },
        "point_count": len(points),
        "quartic_incidence_checks": len(points),
        "points": lift.bridge.encode(points),
        "scope": "deterministic generic destination samples for bridge fitting; no map, root, composition, DLP, or speedup claim",
    }
    out_path.write_text(json.dumps(artifact, indent=2, sort_keys=True) + "\n")
    return artifact


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit-julia", type=Path)
    parser.add_argument("--raw-out", type=Path, required=True)
    parser.add_argument("--count", type=int, default=64)
    parser.add_argument("--maximum-attempts", type=int, default=512)
    parser.add_argument("--import-raw", action="store_true")
    parser.add_argument("--sampler", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.import_raw:
        if not args.sampler or not args.out or args.emit_julia:
            parser.error("import requires --sampler and --out, without --emit-julia")
        artifact = import_points(args.raw_out, args.sampler, args.out)
        print(json.dumps(artifact, indent=2, sort_keys=True))
        return
    if not args.emit_julia or args.sampler or args.out:
        parser.error("emission requires --emit-julia only")
    if args.count < 16 or args.maximum_attempts < args.count:
        parser.error("invalid deterministic sampling bounds")
    _, target, _, _, _, _ = lift.bridge.load_p224()
    model = groebner.PrimitiveModel(target.field)
    args.emit_julia.write_text(
        render_sampler(target, model, args.raw_out, args.count, args.maximum_attempts)
    )


if __name__ == "__main__":
    main()
