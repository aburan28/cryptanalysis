#!/usr/bin/env python3
"""Build the crossmath-leadmix experiment batch.

Reads `experiments.py` (EXPERIMENTS: name -> PROTOCOL.md text) and renders:
  - one directory per experiment with PROTOCOL.md
  - INDEX.md inventory with provenance
Each PROTOCOL.md must carry the corpus four fields: claim / cheapest
discriminating test / pre-registered falsifier / status (corpus rule,
mythos-run-rho/LEADS.md closing rule).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from experiments import EXPERIMENTS, SOURCES, PROVENANCE

BATCH = Path(__file__).parent


def main():
    for name, text in EXPERIMENTS.items():
        d = BATCH / name
        d.mkdir(parents=True, exist_ok=True)
        (d / "PROTOCOL.md").write_text(text)

    rows = []
    for name in sorted(EXPERIMENTS):
        title = EXPERIMENTS[name].splitlines()[0].lstrip("# ").strip()
        rows.append(f"| `{name}/` | {title} |")

    index = f"""# Cross-math ECDLP lead batch — 2026-12-20

Consultation batch: Mr Mythos (claude-mythos-5-2) and Astra 6.3 (gpt-6.3-astra) were
asked for leads mixing ideas across mathematics toward a prime-field ECDLP
complexity improvement (index calculus below Pollard-rho cost), with the
house-lane fallback after the Astra refusals. Raw answers and refusal receipts
are under `answers/`; the shared brief is under `prompts/`.

Dedup targets (see `prior_art.py` and INDEX §Prior art): the 304-record heatmap
(`work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json`), the lead
atlas (`crypto-autoresearcher knowledge/leads/ecdlp/`), the 2026-12-18
random-math-ideas batch (`research/prime_ecdlp_random_math_ideas_20261218/`)
and the mythos-rho live set. Refuted and out-of-scope classes are not re-opened.

Batch root: `cryptanalysis-make-install/experiments/crossmath-leadmix-20261220/`

## Experiments

| experiment | lead |
|---|---|
{chr(10).join(rows)}

## Corpus rule before the first run

Any new lead must carry **exact claim, cheapest discriminating test,
pre-registered falsifier**. The fields above are pre-registered before any
compute; randomized steps freeze their seed manifest (docs/experiment-seeds.md)
before outcomes. Arithmetic probes follow the Rust-first rule
(`suite/src/cryptanalysis/`); desk-only analyses are labelled as such.

## Sources

{chr(10).join(f'- {s}' for s in SOURCES)}

## Provenance

{PROVENANCE}
"""
    (BATCH / "INDEX.md").write_text(index)
    print(f"experiments: {len(EXPERIMENTS)}")


if __name__ == "__main__":
    main()