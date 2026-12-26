# Run report

- **Task:** Conductor `T-14029`; umbrella PR `#3048`.
- **Coordinator:** OpenCode `openrouter/moonshotai/kimi-k3.1-pro`.
- **Research worker:** Anthropic `claude-mythos-5-1`, `effort=max`, 128,000 maximum output tokens, through Delphi WIF.
- **Protocol request:** `special-endomorphism-ic-protocol-mythos51-20261218`: `succeeded`, `end_turn`, request hash `41b90f0c71fea7b8`. The draft corrects the initial j=1728 misconception: x(-P)=x(P), while x(iP)=-x(P), giving a nontrivial twofold x-only orbit. The unavailable-map p=3 mod4 arm is the negative control. Independent review and harness correction are in progress.

## Required evidence

The frozen protocol must distinguish full-point and x-only orbit sizes, prime-field and extension-field Frobenius actions, relation conservation and representation cost, and arithmetic-stage versus end-to-end gains. Every arm requires arbitrary-target verification, natural and planted controls, a common rank target, complete cold costs, and a replay certificate.

## Implementation

`suite/src/cryptanalysis/special_endomorphism_ic.rs` implements counted prime-field arithmetic, j=0/j=1728 maps and orbits, stabilizers, closed bases, special S3/S4 evaluation, coordinate-only targets, exact relation verification, scalar helpers, and limited quadratic-extension Frobenius arithmetic. It passes 17/17 standalone tests and 17/17 Cargo-selected tests (4,585 unrelated tests filtered). Warnings are pre-existing in unrelated suite files.

Missing: general `Fp^n`, extension-field Semaev systems, relation solver, complete IC/rho pipeline, and isogeny transport. These remain implementation gates, not negative results.

## Protocol review

`PROTOCOL_REVIEW.md` rejects the initial draft for execution. It confirms the central j=0, j=1728, transport, and Fp3 formulas but requires corrected implementation costs, same-base compatibility classes, genuine planted secrecy, one-sided statistical gates, Frobenius fixed-point handling, null-arm subgroup definitions, and censoring/multiplicity rules. Mythos revision request `special-endomorphism-ic-revision-mythos51-20261218` is pending. Driver infrastructure is being implemented with unfinished stages explicitly `BLOCKED`.

## Driver validation

`suite/examples/special_endomorphism_ic_experiment.rs` implements frozen RNG streams, secret-withheld planting, A/B pair tables, NF/OC/OI/T/Rnd arms, counters including square roots, dense rank certificates with reversed-pivot replay, arbitrary-target verification, and JSONL replay roots. All 7 driver tests pass after corrections to the B eigenvalue, nonzero planting, pair normalization, identical-base checks, and cofactor-scaled relation verification. C/Fp3, rho/GLV, R0, frozen 32-bit instances, null/generic panels, combined W, statistical gates, and the complete six-target endpoint remain `BLOCKED`.

## Protocol freeze

`PROTOCOL_REVIEW_V1_1.md` independently accepts SEF-IC/v1.2 after verifying the B `N²/2` and C `(N_orb²+2f_C)/3` formulas, exact RndC sizing, reason-specific censoring, the GLV band, and all integration clarifications. `PROTOCOL.md` is frozen with SHA-256 `e343379df2e3eede82b33b93425295cf2f5003a79abb3658d3929fa155c0c528`; `SEEDS.json` is `frozen_v1.2`. The full confirmatory panel remains blocked by missing components; only explicitly labelled A/B diagnostics may run.

## Diagnostic execution

The frozen driver checkpoint `20261218T194920Z` is stored in GCS and `/Volumes/data`, SHA-256 `bc30b508e39eb60232f3783b3ffabdea5874f575b0dd49c2de21e4aba25132c4`. A/B diagnostic runs were started after both copies were verified `[pcc:unverified]`. These are small implementation diagnostics, not the confirmatory 32-bit, Frobenius, rho/GLV, or six-target panel. Full-panel status remains `BLOCKED`.

## Diagnostic outcomes

The initial B diagnostic exposed the obsolete 10-entry table convention and was preserved as `run-b-invalid-old-table.jsonl`, not used as evidence. The corrected driver emits B OI/T tables with 8 entries at N=4, f_B=0, and two antipodal one-unknown rows. Both corrected replay roots verify. A has the exact 36-to-12 table reduction but main arms remain rank-capped; B has full native ranks 4-to-2 and zero transport-rank increment. Both have only three distinct verified `[pcc:unverified]` natural targets and lack the required six-target endpoint, so no speedup or scaling claim is made. `RESULTS_DIAGNOSTIC.md` records the evidence boundary. Mythos request `special-endomorphism-outcome-mythos51-20261218`: `succeeded`, `end_turn`; it confirms B's narrow certificates but identifies A's key-saturation artifact and requires multimap, holdout, hash, fold, and W-ledger corrections. Those corrections are applied to the report, and `special-endomorphism-v13-mythos51-20261218` is preparing the required protocol amendment before any pilot.

## v1.3 freeze

`PROTOCOL_REVIEW_V1_3.md` accepts all six integration corrections. `PROTOCOL_V1_3_AMENDMENTS.md` is frozen with SHA-256 `dd1900b221669225960ad68a342270cf9f8344fb7c9ed9788f5e045077f0ffbc`, supplementing accepted v1.2. `SEEDS.json` is `frozen_v1.3` with the `descent` phase and unchanged master. Any pilot remains blocked until the corrected driver passes the multimap, fold, hash, stream, and nontrivial-holdout tests.

## v1.3 driver

The corrected driver implements full x-key multimap emission, per-state deduplication, saturation invariants, one-time r-adding setup, Brent cycles, W40/W60/W100, domain-separated hashes, canonical fold certificates, exact stream identities, sequential out-of-base targets, and v1.3 replay roots. It passes 10/10 tests, including fixed-C three-probe/one-row and F17 fold `(5,2)`. Toy replay verifies `[pcc:unverified]` with five pair and five rank certificates. Pilots/gates, C arithmetic, rho/GLV, canonicalization SLP certification, S2.incremental accounting, and full geometric replay remain `BLOCKED`.

## Evidence limits

No experiment, benchmark, proof, or PCC claim has run. The protocol and seeds will be frozen before execution, and a durable GCS plus `/Volumes/data` checkpoint will precede measurements.
