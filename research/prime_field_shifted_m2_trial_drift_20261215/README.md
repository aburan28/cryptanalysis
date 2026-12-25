# Trial drift of the shifted-m2 hybrid (follow-up to PR isogeny-labs/cryptanalysis#2795)

Status: complete (retrospective attribution study). Decision: the trial drift reported in PR #2795 is a trial-semantics effect — walk schedule and stop rule dominant — and not a property of the decomposition arm, which returns the same relation sets as PR #2755's arm.

`REPORT.md` carries the tables and reading; `PROTOCOL.md` the (retrospective) hypothesis, predictions and falsifiers; `SEEDS.json` the frozen seeds; `native/trial-drift` the zero-dependency crate (`drift` and `summarise` subcommands, 4 tests); `summary.csv` the derived tables; `data/.artifacts.json` the pointer to the raw rows in the `isogeny-labs/artifacts` store (study `20261215-prime-shifted-m2-trial-drift`); `lean/TrialDrift.lean` the core-Lean proofs with `axioms.txt`; `FIGURE.svg` the figure.

Every number is an unverified assertion tagged `[pcc:unverified]`; no `PCC-*` id is minted; no speed, sub-rho or NIST-size claim.
