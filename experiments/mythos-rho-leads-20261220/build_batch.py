#!/usr/bin/env python3
"""Build the mythos-rho leads batch:
  - curated experiment dirs from curated_protocols.py
  - imported experiment dirs for every remaining live heatmap record
    (verdict open/unexamined = live set; blocked/engineering = adjacent tier)
  - INDEX.md inventory
Source corpus:
  /home/adamburan/work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json
  /home/adamburan/mythos-run-rho/
"""
import json
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from curated_protocols import CURATED, CURATED_RECORD_IDS, RESOLVED_RECORD_IDS

BATCH = Path(__file__).parent
SRC = Path("/home/adamburan/mythos-run-rho")
HEATMAP = json.loads(Path(
    "/home/adamburan/work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json"
).read_text())
LEADS = {l["id"]: l for l in HEATMAP["leads"]}

TIER_LABEL = {
    "open": "live (open)",
    "unexamined": "live (unexamined)",
    "blocked": "adjacent (blocked)",
    "engineering": "adjacent (engineering)",
}


def slug(lead_id: str) -> str:
    s = lead_id.lower()
    s = re.sub(r"[^a-z0-9]+", "-", s).strip("-")
    return s


def render_import(rec: dict, tier: str) -> str:
    rt = rec.get("redteam")
    rt_txt = (
        f"redteam reviewed: {rt.get('reviewed')}; change: {rt.get('change')}; "
        f"prior verdict: {rt.get('prior_verdict')}; reason: {rt.get('reason')}"
        if rt else "redteam: none recorded"
    )
    sources = "\n".join(f"- {s}" for s in rec.get("sources_checked") or ["(none recorded)"])
    notes = rec.get("notes") or "(none recorded)"
    return f"""\
# {rec['id']} — {rec['label']}

**Source**: `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(verdict `{rec['verdict']}`; recorded disposition: {rec['recorded_disposition']})
**Tier**: {tier} — imported live record; not curated by mythos-run-rho
**Column**: {rec.get('column', '?')} · **Evidence strength**: {rec.get('evidence_strength', '?')} ·
**pcc**: {rec.get('pcc', '?')} · **worker**: {rec.get('worker', '?')} ·
**PR**: {rec.get('pr')} ({rec.get('pr_state')})
**Converted**: 2026-12-20
**Status**: `{rec['verdict']}` per the atlas; not yet triaged into the corpus's four fields

## Mechanism (as recorded)

{rec.get('mechanism', '(none recorded)')}

## Why this verdict (as recorded)

{rec.get('why_this_verdict', '(none recorded)')}

## Cheapest next test (as recorded)

{rec.get('cheapest_next_test') or '(none recorded — must be designed before the first run)'}

## Exponent delta / distance to rho (as recorded)

{rec.get('exponent_delta', '?')} / {rec.get('distance_to_rho', '?')}

## Sources checked (as recorded)

{sources}

## Notes (as recorded)

{notes}

## Redteam (as recorded)

{rt_txt}

## Corpus rule before the first run

LEADS.md closing rule: any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are the starting point, not a substitute; file
them in this directory before any compute, then convert them into a `RESULT.md`.

## Result

(pending — create RESULT.md when run)
"""


def main():
    # ---- curated experiments
    for name, text in CURATED.items():
        d = BATCH / name
        d.mkdir(parents=True, exist_ok=True)
        (d / "PROTOCOL.md").write_text(text)

    # ---- harness copies
    copies = {
        "A1-radix3-scaleup-2p18": [("g3/PLAN.md", "PLAN.md")],
        "A2-cm-small-d-131bit": [("a2_cm.py", "a2_cm.py"),
                                  ("a2_isogeny.py", "a2_isogeny.py"),
                                  ("LEAD-A2-COST.md", "LEAD-A2-COST.md")],
        "A4-slope-t45": [("a4_slope.py", "a4_slope.py")],
        "B5-velu-kernel-characterisation": [("b5_kernel_search.py", "b5_kernel_search.py"),
                                            ("b5_velu_representable.py", "b5_velu_representable.py"),
                                            ("LEAD-B5-RESULT.md", "LEAD-B5-RESULT.md")],
        "L1-fp40-aa-rootcause": [("aa_repl.py", "aa_repl.py"),
                                 ("aa_null.py", "aa_null.py")],
    }
    for dirname, files in copies.items():
        for src_rel, dst_name in files:
            src = SRC / src_rel
            dst = BATCH / dirname / dst_name
            if src.exists():
                shutil.copy2(src, dst)
            else:
                print(f"WARN: missing {src}", file=sys.stderr)

    # ---- imported live records
    imported_dir = BATCH / "imported"
    live, adjacent = [], []
    for rec in HEATMAP["leads"]:
        if rec["id"] in CURATED_RECORD_IDS:
            continue
        v = rec["verdict"]
        if v in ("open", "unexamined"):
            live.append(rec)
        elif v in ("blocked", "engineering"):
            adjacent.append(rec)
    for rec in live + adjacent:
        tier = TIER_LABEL[rec["verdict"]]
        d = imported_dir / slug(rec["id"])
        d.mkdir(parents=True, exist_ok=True)
        (d / "PROTOCOL.md").write_text(render_import(rec, tier))

    # ---- index
    rows_curated = []
    for name in sorted(CURATED):
        title = CURATED[name].splitlines()[0].lstrip("# ").strip()
        rows_curated.append(f"| `{name}/` | {title} |")
    rows_live = []
    for rec in live:
        rows_live.append(f"| `imported/{slug(rec['id'])}/` | {rec['id']} | {rec['label']} "
                         f"| {rec['verdict']} |")
    rows_adj = []
    for rec in adjacent:
        rows_adj.append(f"| `imported/{slug(rec['id'])}/` | {rec['id']} | {rec['label']} "
                        f"| {rec['verdict']} |")
    rows_resolved = "\n".join(f"| {rid} | {txt} |" for rid, txt in RESOLVED_RECORD_IDS.items())

    index = f"""# Mythos rho-parity leads — experiment batch, 2026-12-20

Every live lead in the local mythos corpus is now an experiment directory. Sources read:
`mythos-run-rho/{{LEADS.md, GOALS.md, goals.json, CLOSURE.md, LEDGER.md, TRANCHE-A.md,
LEAD-A2-COST.md, LEAD-B5-RESULT.md, LEAD-S4-RESULT.md, g3/PLAN.md}}` and the upstream
heatmap corpus `work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`
(304 records: 178 refuted, 69 out-of-scope, 21 unexamined, 13 engineering, 13 open,
10 blocked — the refuted and out-of-scope sets stay dead per LEADS.md; nothing there is
re-opened).

Batch root: `cryptanalysis-make-install/experiments/mythos-rho-leads-20261220/`

## Curated experiments (mythos-run-rho leads with claim/test/falsifier already on file)

| experiment | lead |
|---|---|
{chr(10).join(rows_curated)}

Plus two ledger open-item experiments (`L1-fp40-aa-rootcause/`,
`L2-hornerquad-paired-report/`) and the hygiene node `G42-atlas-key-sweep/`.

## Imported live records (heatmap verdict `open` / `unexamined`, not covered above)

Each carries the atlas record verbatim plus the corpus rule: register exact claim,
cheapest discriminating test and pre-registered falsifier before the first run.

| experiment | id | label | verdict |
|---|---|---|---|
{chr(10).join(rows_live)}

## Adjacent tier (heatmap verdict `blocked` / `engineering`)

Not part of the mythos live set (LEADS.md counts live = open + unexamined); converted
anyway so the whole non-dead corpus has a home.

| experiment | id | label | verdict |
|---|---|---|---|
{chr(10).join(rows_adj)}

## Resolved during the mythos program (no experiment; evidence on file)

| heatmap id | resolution |
|---|---|
{rows_resolved}

## Status snapshot (as of conversion)

- G0 closed negative for the documented lead family (2026-12-13, `CLOSURE.md`); reopen
  paths are experiments A1 (|V|=2^18 cell), A2 (131-bit CM), A3/A4 (memory-blocked cells),
  G42 (atlas KEY).
- Immediately runnable on this box: **A2** (`search_cm131.py`, minutes, decisive),
  B5 step 1 (kernel search), C4/C5 recorded kill screens, L2 (desk).
- Blocked on hardware: A1 (2^18), A3 (130-380 GB), A4 (t~45), L1 admission path (EKS).

## Provenance

- Compiled from: `mythos-run-rho/` (read in full), heatmap `leads.json` (304 records),
  `certicom131_rho_parity_20261023/pf64.h` (ECCp-131 prime), `goals.json` node states.
- Conversion rule applied: one experiment per live lead; corpus four fields
  (claim/test/falsifier/status) preserved verbatim where they existed; imported records
  keep the atlas fields unaltered and mark triage as pending.
"""
    (BATCH / "INDEX.md").write_text(index)
    print(f"curated: {len(CURATED)}  live imports: {len(live)}  adjacent imports: {len(adjacent)}")


if __name__ == "__main__":
    main()