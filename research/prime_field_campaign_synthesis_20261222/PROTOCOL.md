# Protocol — `PRIME-FIELD-SYNTHESIS-20261222`

## Objective
Synthesize the prime-field ECDLP index-calculus and sub-rho research campaign in `isogeny-labs/cryptanalysis` (PRs `#3135–#3360`, plus repo-verified `origin/main` `benchmarks/records/` and `git log`) into a reproducible, Lean-4-proved, Otto-audited synthesis artifact.

## Grounding & Verification Rules
1. **No invented numbers:** Every PR number, title, state, URL, count, ratio, slope, or exponent cited in this study is extracted directly from `gh pr list` / `gh pr view` or `origin/main` repository files and recorded in `results/campaign_index.json`.
2. **Evidence tagging:** Every empirical count, ratio, exponent, or finding in `.md` files and the PR body carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
3. **Strict 3-Commit Protocol:**
   - **Commit 1 (Freeze):** `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, and top bullet in `docs/ACTIVE.md`.
   - **Commit 2 (Implement):** Zero-dependency Rust (`#![forbid(unsafe_code)]`) summary verifier in `native/` checking exact integer/rational exponent inequalities and table consistency; zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) formalization in `lean/` proving the campaign exponent hierarchy (`1/2 < 3/5 < 2/3 < 1`), `best_of_2` / `GLV6` multiplicative bound, and `m`-sum turnover dominance (`0 sorry`, standard axioms only).
   - **Commit 3 (Audit / Report):** Generate `results/campaign_index.json` strictly from verified `gh` / repo output; run `/home/adamburan/work/otto/bin/otto` (`init`, `add`, `audit --reverify`, `lint-prose`); render `REPORT.{md,svg,pdf}` (with `REPORT.svg` and `REPORT.pdf` each `< 64 KiB`); run `tools/prepush_research_gate.py`; delete `native/target/` and `lean/.lake/`.

## Taxonomy
1. **Closed Obstruction Families:** Semaev/Gröbner/F4/linearization (`#3135`, `#3197`, `#3253`, `#3256`), Zhang/lattice IC (`#3178`, `#3193`, `#3247`), genus-3 `Res_{F_{q^3}/F_q}(E)` trichotomy (`#3286`, `#3288`, `#3289`, `#3348`), `GF(p^5)` & cyclic cover floors (`#3271`, `#3347`, `#3349`, `#3356`), Smith/Ciani/Prym descent scaling (`#3276`, `#3354`, `#3355`, `#3359`), SAT/XOR PDP pricing (`#3340`), low-degree query lower bounds (`#3352`), advice-table TMD & store-all grumpy giants (`#3351`), pairing recost (`#3350`), and the `m=5` finite-size turnover resolution (`#3357` -> `#3360`).
2. **Verified Constant-Factor Engineering Wins:** Stateless cycle-free `j=0` GLV orbit rho (`#3171`), `best_of_2_shared_pm` batched lookahead with safe cycle escape (`#3290`, `#3293`, `#3341`, `#3358`), streaming `2`-core `col_G`-pivot + `1LP` (`#3251`, `#3273`, `#3341`, `#3357`), and fast `O(log q)` 2-division Vélu routing for `F_{q^3}` Ciani `(2,2,2)` (`#3270`, `#3355`, `#3359`).
3. **Open Sub-Rho Frontier:** Exact surviving gaps and concrete next research hypotheses.

## Non-Goals
- No new curve-search or asymptotic speedup claim is made here.
- No existing `benchmarks/records/` entry is modified or re-scored.
