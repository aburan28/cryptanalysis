#!/usr/bin/env python3
"""Derive the frozen cost/yield diagnostic from Rust TSV outputs only."""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIELDS = (2027, 8087, 32003)


def rows(path):
    return [line.split("\t") for line in path.read_text().splitlines() if line]


def field_metrics(p, holdout=False):
    candidate = rows(ROOT / ("holdout-candidate.tsv" if holdout else f"dev-{p}.tsv"))
    audit = rows(ROOT / ("holdout-audit.tsv" if holdout else f"audit-v3-{p}.tsv"))
    rho = next(row for row in audit if row[0] == "rho")
    rho_fp = int(rho[2])
    reps = []
    for rep in range(8):
        bases = [row for row in candidate if row[0] == "base" and int(row[1]) == rep]
        table = next(row for row in candidate if row[0] == "table" and int(row[1]) == rep)
        queries = [row for row in candidate if row[0] == "query" and int(row[1]) == rep]
        support = next(row for row in audit if row[0] == "support" and int(row[1]) == rep)
        assert len(bases) == 6 and len(queries) == 8
        n_cols = sum(int(row[3]) for row in bases)
        setup_fp = sum(int(row[4]) for row in bases) + int(table[5])
        query_total_fp = sum(int(row[8]) for row in queries)
        numerator, denominator = int(support[2]), int(support[3])
        assert denominator == int(next(row for row in candidate if row[0] == "field")[4]) - 2
        assert sum(int(row[6]) for row in queries) == int(support[4])
        query_only = (n_cols * query_total_fp * denominator / (8 * numerator)
                      if numerator else None)
        projected = setup_fp + query_only if query_only is not None else None
        reps.append({
            "replicate": rep,
            "slot_sizes": [int(row[3]) for row in bases],
            "columns": n_cols,
            "base_fp": sum(int(row[4]) for row in bases),
            "table_fp": int(table[5]),
            "setup_fp": setup_fp,
            "query_fp_total_8": query_total_fp,
            "query_fp_mean": query_total_fp / 8,
            "p_rel_numerator": numerator,
            "p_rel_denominator": denominator,
            "observed_hits_8": int(support[4]),
            "left_triples": int(table[2]),
            "right_triples": int(table[3]),
            "right_unique_keys": int(table[4]),
            "table_payload_bytes_estimate": int(table[12]),
            "base_root_calls": sum(int(row[10]) for row in bases),
            "base_rejected_codes": sum(int(row[12]) for row in bases),
            "hash_word_multiplies": sum(int(row[13]) for row in bases),
            "hash_word_divisions": sum(int(row[14]) for row in bases),
            "query_only_fp_projection": query_only,
            "cold_fp_projection": projected,
            "query_only_over_rho": query_only / rho_fp if query_only is not None else None,
            "cold_over_rho": projected / rho_fp if projected is not None else None,
        })
    return {
        "p": p,
        "rho_log_recovered": int(rho[1]),
        "rho_fp": rho_fp,
        "rho_add": int(rho[3]),
        "rho_mul": int(rho[4]),
        "rho_sqr": int(rho[5]),
        "rho_inv": int(rho[6]),
        "rho_steps": int(rho[9]),
        "rho_restarts": int(rho[10]),
        "replicates": reps,
    }


def main():
    holdout = sys.argv[1:] == ["--holdout"]
    assert holdout or len(sys.argv) == 1, "usage: derive_metrics.py [--holdout]"
    data = {
        "schema": "m6-hashed-btn-derived-metrics/v1",
        "definition": "setup_Fp + columns*mean_query_Fp/p_rel; p_rel exact over T=Q+[u]G with u nonzero and T nonidentity; Fp=add+mul+sqr (inversion exponentiation already included)",
        "scope": "toy-only holdout component projection, not an end-to-end ECDLP result" if holdout else "toy-only component projection, not an end-to-end ECDLP result",
        "fields": [field_metrics(p, holdout) for p in ((131111,) if holdout else FIELDS)],
    }
    (ROOT / ("metrics-holdout.json" if holdout else "metrics-development.json")).write_text(json.dumps(data, indent=2) + "\n")
    for field in data["fields"]:
        ratios = [rep["cold_over_rho"] for rep in field["replicates"] if rep["cold_over_rho"] is not None]
        print(field["p"], "rhoFp", field["rho_fp"], "best_cold_ratio", min(ratios),
              "zero_yield_reps", sum(rep["p_rel_numerator"] == 0 for rep in field["replicates"]))


if __name__ == "__main__":
    main()
