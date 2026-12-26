# Protocol — `PRIME-FIELD-CENTENNIAL-20261222`

## 1. Objective & Scope

This centennial synthesis updates the prior campaign synthesis (PR `#3361`, covering `#3135–#3360`) with Waves 23B–28A (`#3362–#3374`) across the `isogeny-labs/cryptanalysis` prime-field ECDLP research campaign.

All empirical counts, ratios, exponents, theorem totals, and PR metadata citations are tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted by this study.

## 2. Primary Data Sources (Frozen Before Analysis)

1. Live GitHub PR index from `gh pr list --repo isogeny-labs/cryptanalysis --state all --limit 100 --json number,title,state,headRefName,url` covering PRs `#3275–#3374` (`100` PRs `[pcc:unverified]`).
2. Full PR metadata and body text from `gh pr view` for each PR in `#3350–#3374` (`25` PRs: `22` `research/*` PRs and `3` `optimize/ecc2k130-*` PRs `[pcc:unverified]`).
3. No new ECDLP target solves or synthetic curve benchmarks are executed; this is an archival synthesis and formal lower-bound unification study.

## 3. Three Synthesis Arcs

1. **Automorphism-Rho & 256-Bit Reality Check:** `j=0` GLV-6 + `best_of_k` stacking (`#3358`, `#3362`, `#3364`), `j=1728` `μ_4` 0-mul abscissa companion (`#3367`), and real 256-bit `secp256k1` `W in {16, 64, 256, 1024}` per-step pricing (`#3368`).
2. **Pure Prime-Field `m=5` IC Engineering & Unmasking Arc:** `#3357` (`0.438` finite-size slope flag `[pcc:unverified]`) -> `#3360` (`3/5 = 0.600` table-build turnover, `17.9x` wall vs `rho` `[pcc:unverified]`) -> `#3369` (radix + Montgomery batch build, `11.46x` `[pcc:unverified]`) -> `#3371` (fused OA + batch + 1LP/2-core miss-collision cache, `3.85x` at 24 bits `[pcc:unverified]`) -> `#3374` (unmasked `miss%` collapse `17.0%` at `16K`, `12.84 MB` vs `524 KiB` `bsgs` at `256K` `[pcc:unverified]`).
3. **Obstruction Completeness & Negative Results:** `#3350` (pairing recost), `#3351` (advice TMD & grumpy giants), `#3352` (low-degree query LB), `#3354` (Smith quartic), `#3355`/`#3359` (Ciani 1LP/2LP `q=31..251`), `#3356` (`GF(p^5)` cover floor), `#3363` (structured FB additive-energy collapse), `#3366` (hybrid DP+IC completing-the-square penalty), `#3370` (`ℓ=2,3` isogeny-walk bijection null), and `#3372` (`S_3` quadratic root vs MITM join).

## 4. Verification Stack

- **Zero-dependency Rust checker (`native/`):** `#![forbid(unsafe_code)]`, validates exponent ordering, `secp256k1` `W`-threshold inequality, completing-the-square hybrid penalty, and PR accounting invariants from `results/centennial_index.json`. Must pass `cargo test --release` and `cargo clippy --all-targets -- -D warnings`.
- **Zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`):** Proves the unified campaign lower-bound synthesis theorems with `0 sorry` and standard axioms only.
- **Otto ledger (`otto_lab/`):** `/home/adamburan/work/otto/bin/otto audit --reverify` must exit `0` with `accept` status, and `lint-prose` must pass cleanly.
- **Artifacts:** `REPORT.md`, `REPORT.svg` (`< 64 KiB`), `REPORT.pdf` (`< 64 KiB`).
- **Gate:** `python3 tools/prepush_research_gate.py` must return `STATUS: OK`.
