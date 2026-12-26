# Experiment compliance

A study under `experiments/` counts as **run** when it has a `results/`
directory containing files, or a `REPORT.md`. Every run study must have both:

1. **YAML spec** — `experiments/<study>/spec.yaml` (schema
   `cryptanalysis.experiment/v1`) binding `PROTOCOL.md` (if present),
   `REPORT.md` (if present) and every `results/` artifact by SHA-256.
2. **Proof artifact** — `experiments/<study>/zkproof.json` (schema
   `cryptanalysis.experiment-attestation/v1`).

Check and fix with `tools/experiment_compliance.py` (stdlib only, from repo root):

```bash
python3 tools/experiment_compliance.py --report    # inventory + coverage
python3 tools/experiment_compliance.py --strict    # exit 1 if any run study lacks spec or attestation
python3 tools/experiment_compliance.py --verify    # re-hash every attestation
python3 tools/experiment_compliance.py --backfill  # draft spec.yaml + attestation for uncovered run studies
```

CI (`.github/workflows/experiment-compliance.yml`) runs `--verify` and
`--strict` on every change under `experiments/`. Studies with neither
`results/` nor `REPORT.md` are not yet run and are exempt; they become
subject to this rule the moment results are recorded.

## What the "zkproofs" are — and are not

No zero-knowledge circuit or verifier exists in this repository. The
`zkproof.json` files are **hash-chain integrity attestations**
(`kind: hash-attestation`, `zk_proof: false`): they bind the spec hash and
every artifact hash, plus a chain hash over the attestation itself. They
prove the recorded artifacts have not changed since generation. They do
**not** prove the computation that produced the artifacts was correct. A
real ZK-SNARK attestation plugs into the same location with
`kind: zk-snark`; until a circuit and verifier land, never describe these
files as zero-knowledge proofs.

## Backfilled run studies

The 86 run studies present on 2026-12-25 were backfilled as draft
`spec.yaml` + `zkproof.json` pairs generated from the files actually in the
tree (52 with a bound `PROTOCOL.md`, 34 with `protocol: null`). No protocol,
question, or result was invented. They are drafts; new studies must write
the spec before running and generate the attestation from the recorded
artifacts afterwards.
