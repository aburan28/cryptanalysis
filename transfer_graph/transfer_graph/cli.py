"""Command-line entry point for the transfer-graph tool.

Decision (recorded in the PR): the arithmetic core is PARI/GP via cypari2 and
the whole tool is Python, so a Rust shim in the lab CLI would only forward a
subprocess.  The documented entry point is therefore Python:

    python3 -m transfer_graph <subcommand> ...

installed as the console script ``ca-transfer`` (see pyproject.toml).  The lab
CLI ``ca-ic hec`` and the highgenus engines are reused for the attack and
relation-finding steps; this tool orchestrates construction and the cost model.

Subcommands:
  versions                 print external-library versions (recorded in outputs)
  coverage                 print the A1-A40 coverage table
  build  --p P --a4 A --a6 B [--out graph.json] [--ells 2,3,5,7]
                           build M1 (layer 1 + genus-2 existence filter)
  existence --p P --a4 A --a6 B
                           print the genus-2 existence filter for E
"""

from __future__ import annotations

import argparse
import json
import sys
from typing import List

from .curve import EllipticCurve
from .pari_session import session


def _ells(s: str):
    return tuple(int(x) for x in s.split(",") if x.strip())


def cmd_versions(a) -> int:
    print(json.dumps(session().versions().as_dict(), indent=2))
    return 0


def cmd_coverage(a) -> int:
    from .registry import markdown_table, summary
    print(markdown_table())
    print()
    print("Summary:", json.dumps(summary()))
    return 0


def cmd_build(a) -> int:
    from .builder import build_m1
    E = EllipticCurve(p=a.p, a4=a.a4, a6=a.a6)
    g = build_m1(E, ell_primes=_ells(a.ells),
                 exhaustive_max_p=a.exhaustive_max_p,
                 include_existence=not a.no_existence)
    js = g.to_json()
    if a.out:
        with open(a.out, "w") as f:
            f.write(js)
        print(f"wrote {a.out}: layer1_size={g.bounds.get('layer1_size')}, "
              f"nodes={len(g.nodes)}, edges={len(g.edges)}, "
              f"genus2_admissible={g.bounds.get('genus2_admissible')}")
        beats = g.any_beats_rho()
        if beats:
            print(f"!! beats_rho fired on {len(beats)} edge(s) -- escalated; see notes", file=sys.stderr)
    else:
        print(js)
    return 0


def cmd_existence(a) -> int:
    from . import lpoly
    E = EllipticCurve(p=a.p, a4=a.a4, a6=a.a6)
    cands = lpoly.existence_filter_genus2(E.p, E.trace)
    adm = [c for c in cands if c.admissible]
    print(json.dumps({
        "p": E.p, "trace": E.trace,
        "candidates": len(cands), "admissible": len(adm),
        "admissible_cofactor_traces": [c.cofactor_trace for c in adm],
    }, indent=2))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="ca-transfer", description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)

    sv = sub.add_parser("versions", help="print external-library versions")
    sv.set_defaults(func=cmd_versions)

    sc = sub.add_parser("coverage", help="print the A1-A40 coverage table")
    sc.set_defaults(func=cmd_coverage)

    sb = sub.add_parser("build", help="build M1 (layer 1 + genus-2 existence filter)")
    sb.add_argument("--p", type=int, required=True)
    sb.add_argument("--a4", type=int, required=True)
    sb.add_argument("--a6", type=int, required=True)
    sb.add_argument("--ells", default="2,3,5,7")
    sb.add_argument("--out", default=None)
    sb.add_argument("--exhaustive-max-p", type=int, default=1 << 20, dest="exhaustive_max_p")
    sb.add_argument("--no-existence", action="store_true")
    sb.set_defaults(func=cmd_build)

    se = sub.add_parser("existence", help="genus-2 existence filter for E")
    se.add_argument("--p", type=int, required=True)
    se.add_argument("--a4", type=int, required=True)
    se.add_argument("--a6", type=int, required=True)
    se.set_defaults(func=cmd_existence)

    return p


def main(argv: List[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
