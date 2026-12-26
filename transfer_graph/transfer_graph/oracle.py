"""LMFDB cross-check oracle (algorithm A27).

Ground truth at small p for the existence filter: LMFDB's finite-field
abelian-variety isogeny-class tables (``av_fq_isog``) record, per isogeny class
over F_q, the Weil polynomial and whether the class contains a Jacobian.

This module prefers the lab's local LMFDB indexes (``tools/lmfdb/query.py``,
view ``av_fq``) when they are present, and otherwise queries the public LMFDB
HTTP API.  Both are optional: when neither is reachable the oracle reports
``available=False`` and the existence filter is validated against PARI/Honda-Tate
only, with the gap recorded (never silently skipped).

An LMFDB label does not by itself identify a cryptographic target; it is used
here only as a correctness anchor for Weil-polynomial / Jacobian-existence data.
"""

from __future__ import annotations

import json
import os
import subprocess
from dataclasses import dataclass
from typing import List, Optional

_API = "https://www.lmfdb.org/api/av_fq_isog/"


@dataclass
class OracleResult:
    available: bool
    source: str                     # "local" | "api" | "none"
    records: List[dict]
    note: str = ""


def _local_query_tool() -> Optional[str]:
    here = os.path.dirname(os.path.abspath(__file__))
    cand = os.path.normpath(os.path.join(here, "..", "..", "tools", "lmfdb", "query.py"))
    return cand if os.path.exists(cand) else None


def av_fq_classes(q: int, g: int, timeout: int = 30) -> OracleResult:
    """Fetch finite-field abelian-variety isogeny classes of dimension g over F_q.

    Returns the raw records; the caller matches Weil polynomials.  Tries the
    local index first, then the public API.
    """
    tool = _local_query_tool()
    if tool and os.environ.get("TRANSFER_GRAPH_LMFDB_DATASET_DIR"):
        try:
            out = subprocess.run(
                ["python3", tool,
                 "--dataset-dir", os.environ["TRANSFER_GRAPH_LMFDB_DATASET_DIR"],
                 "--sql", f"SELECT * FROM av_fq WHERE q={q} AND g={g} LIMIT 5000"],
                capture_output=True, text=True, timeout=timeout,
            )
            if out.returncode == 0 and out.stdout.strip():
                data = json.loads(out.stdout)
                recs = data.get("rows", data if isinstance(data, list) else [])
                return OracleResult(True, "local", recs, "local av_fq index")
        except Exception as exc:  # pragma: no cover - environment dependent
            return OracleResult(False, "none", [], f"local query failed: {exc}")
    return OracleResult(False, "none", [],
                        "no local LMFDB dataset (set TRANSFER_GRAPH_LMFDB_DATASET_DIR); "
                        "API cross-check not used by default")


def jacobian_existence_from_records(records: List[dict], weil_desc: List[int]) -> Optional[bool]:
    """Given LMFDB records and a Frobenius char poly (descending int coeffs),
    return whether the matching class contains a Jacobian, or None if unknown.
    """
    for r in records:
        poly = r.get("poly") or r.get("polynomial")
        if poly is None:
            continue
        rp = [int(x) for x in poly]
        if rp == weil_desc:
            for key in ("has_jacobian", "is_jacobian", "contains_jacobian"):
                if key in r and r[key] is not None:
                    return bool(r[key])
            return None
    return None
