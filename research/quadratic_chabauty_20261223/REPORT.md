# Rank-one global lift and the quadratic-Chabauty admission boundary

Status: the exact rank-one construction and exhaustive coordinate-only replay panel are complete; actual
quadratic Chabauty remains blocked on the missing global height/Coleman components. Every empirical statement in
this report is `[pcc:unverified]`.
No `PCC-*` claim is minted, and no ECDLP, general-target, quadratic-Chabauty recovery, or performance claim is made.

## Question and sources

Exotic lane 7 asks for a target-dependent global lift with certified Mordell–Weil rank one and a generator whose
reduction has a known logarithm, followed by actual quadratic Chabauty using Coleman integrals and a global
`p`-adic height. The non-substitution rule is strict: real-height relation proposals, finite-field enumeration,
simplified formal sigma series, and free Hensel gauges do not constitute quadratic Chabauty. `[pcc:unverified]`

The rank certificate is [LMFDB 37.a1](https://www.lmfdb.org/EllipticCurve/Q/37/a/1): Mordell–Weil group `Z`, rank
one, trivial rational torsion, and generator `(0,0)` on `y^2+y=x^3-x`. Its short model is
`E/Q: y^2=x^3-16x+16`, with `P=(0,4)`. The exact inverse map is
`(x_original,y_original)=(x_short/4,y_short/8-1/2)`. The QC requirements follow
[Balakrishnan–Besser, Coleman–Gross height pairings and the p-adic sigma function](https://doi.org/10.1515/crelle-2012-0095)
and [Balakrishnan–Besser–Müller, Quadratic Chabauty: p-adic heights and integral points](https://doi.org/10.1515/crelle-2014-0048).
The prior local-gauge and global-lifting evidence is in `research/prime_lifting_e2e_20261220/REPORT.md` and
`problems/lifts-only-decode-existing-short-relations.md`. `[pcc:unverified]`

The local LMFDB query tool could not start because `duckdb` is unavailable; the public LMFDB page was read directly.
The shared research-kb executable is unavailable, and the lead-atlas wrapper fails on missing `orchestration`.
Primary in-scope sources and the public literature above were used instead; no novelty inference is made.
`[pcc:unverified]`

## Actual construction

At `p=11`, exact Rust enumeration certifies `E/F_11: y^2=x^3+6x+5`, group order 17 (prime), generator `G=(0,4)`
of order 17, trace `-5`, and good ordinary reduction. The generator has known logarithm 1 with respect to itself.
The rank-one certificate is supplied by LMFDB, never inferred from finite enumeration or numerical heights.
`[pcc:unverified]`

For every nonzero source target, the evaluator passes only affine coordinates to the constructor. The constructor
enumerates exact rational multiples `[n]P`, `n=1,...,16`, reduces them modulo 11, and selects the unique match.
Rank one and trivial torsion make every rational point a multiple of `P`; the order-17 reduction makes the
coefficient unique modulo 17. This is a bounded generic construction, and the coefficient it finds is an
enumerated finite logarithm. It is not a quadratic-Chabauty mechanism or a sub-rho algorithm. `[pcc:unverified]`

Each row retains the rational target coordinates and three exact certificates: `Q~=[n]P` over `Q`, reduction to
the supplied source target, and `[n]G=Q` over `F_11`. A separate CLI replay uses double-and-add global scalar
multiplication and repeated-addition modular multiplication without invoking the constructor. No auxiliary point
or auxiliary unknown logarithm exists. `[pcc:unverified]`

## Frozen outcome

Both checkpoint-admitted invocations completed all 16 coordinate targets with 16 exact global lifts, 16 exact
modular relations, 822 diagnostic operations, and empty stderr. Separate replay certified 16/16 global and 16/16
modular relations for each report. C1–C4 and P1 pass; C5 remains blocked as preregistered. `[pcc:unverified]`

Execution source is `57b50172364d740ceaf35b6db675d32d988cedac`; ca-icx SHA-256 is
`2bfb947f181493b9f682a79ac4490e71dea15ac747e2e2b762bc74df6f907f51`, with receipt BLAKE3
`cd4eacd999777e86d47005f91504aa5f8cb0ba1c34dda9ff695d70aeb776b89e`. The full reports are byte-identical with
SHA-256 `9fb188bf6b1b18a6ca410f54a88b1d38b25cf3ed8301a7eb86dbe6b23f3b2b8d`. Canonical compact, sorted result
bytes (without a trailing newline) have SHA-256
`0a47effbce3947601a42b26233d245afe8263fc0d936dc905734927d787fed3e`. `[pcc:unverified]`

The pre-run Git checkpoints are `20261224T202230Z-57b50172364d` and
`20261224T202317Z-57b50172364d`; both gate checks passed before their respective invocations. The generated SVG
and one-page PDF were rendered, and the PNG was visually inspected. `[pcc:unverified]`

## Quadratic Chabauty: precise blocker

On torsion-free rank one, the required identities are `h_11([n]P)=n^2 h_11(P)` and additivity of the holomorphic
Coleman integral. An admitted implementation must evaluate the global `11`-adic height and required Coleman
integrals independently from the supplied global target coordinates, including finite-place local-height terms,
unit-root/second-kind normalization, and precision-loss controls. It may not read the construction coefficient or
reconstruct the target as `[n]P` before evaluating those quantities. `[pcc:unverified]`

The repository has no genuine global `p`-adic-height implementation with those local terms and no normalized
second-kind Coleman implementation meeting that contract. `mazur_tate_sigma.rs` documents its simplified sigma
stub, while `mw_basis_completion.rs` supplies real-height proposals only. Therefore the QC stage emits
`quadratic_chabauty_status="blocked"`, zero QC candidates, and zero QC recoveries. No height-pairing proposal is
substituted for quadratic Chabauty. `[pcc:unverified]`

There is also a construction circularity for a general target: on this fixed rank-one curve, constructing
`Q~=[n]P` from a finite target by enumerating `n` already performs generic discrete-log search. Independent
Hensel lifts instead leave a free formal discrepancy. A non-enumerative certified global target constructor is
still required. These are missing construction and implementation capabilities, not an impossibility theorem.
The open record is `problems/quadratic-chabauty-global-height-target-lift.md`. `[pcc:unverified]`

## Controls and amendments

The final quadratic-Chabauty release library set passes 6/6 and the real CLI/replay control passes 1/1. Controls
cover wrong rank-certificate and singular-model rejection, exact source order and known generator logarithm,
all 16 global/modular certificates, deterministic repetition, off-curve and missing-lift refusal, order-complement
selection, mutated-lift rejection, wrong-coefficient rejection, and refusal of a forged QC recovery.
`[pcc:unverified]`

Four pre-outcome amendments preserve the development corrections: the exact inverse model map; the finite order
search bound and valid missing-lift fixture; the distinction between `[16]P` and `-P` over `Q`; and the structured
CLI error channel. No frozen target, seed, rank certificate, or QC admission gate was weakened. Failed development
logs and the 900-second runner-timeout record are retained under `raw/qualification/`. `[pcc:unverified]`

## Lean proof map and formalization disposition

The new `formal/QuadraticChabauty.lean` uses Lean 4.35.0 and Mathlib revision
`cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`, pinned in `formal/lean-toolchain` and `formal/lakefile.toml`.
The actual checked file compiles with the shared pinned Mathlib build; `#print axioms` output is retained in
`raw/qualification/lean.log`. All declarations below use only standard Lean foundations (`propext`,
`Classical.choice`, and `Quot.sound` where applicable), with no holes, custom axioms, or native evaluation.
`lean4checker` is unavailable in this environment. `[pcc:unverified]`

| Mathematical component | Lean declaration and standing |
| --- | --- |
| Short-to-minimal and minimal-to-short model maps, generator map, and both inverse identities | Proved by `shortToOriginal_preserves`, `originalToShort_preserves`, `generator_transformation`, and `inverse_transformations`; generator curve equations are `short_generator_on_curve` and `original_generator_on_curve`. |
| Exact finite point count and primality | Proved by kernel reduction in `source_point_count` (`16+1=17`) and by `source_order_prime`. |
| Finite generator, order, known logarithm, trace, and ordinary reduction | Proved by `generator11_on_curve`, `generator11_order_seventeen`, `generator11_no_earlier_identity`, `generator11_known_log`, `trace11`, and `ordinary11`. The finite addition model uses `inv11(a)=a^9`, matching the Rust Fermat inverse. |
| Sixteen exact global relations `Q~=[n]P` | **Rust-certified, not yet Lean-formalized.** A Lean bridge still needs affine/infinity rational points, every addition/doubling/inverse exceptional branch, scalar multiplication, and a proof that this operation matches the emitted rational coordinates. Exact string decoding and global-to-finite reduction must be included in that bridge. |
| Mordell–Weil rank one, trivial torsion, and generator status | **External LMFDB 37.a1 evidence, not an in-repository rank or torsion proof.** Promoting it would require independent descent/saturation, MW-basis, and torsion certificates linked to this exact model. |
| Global `p`-adic heights and normalized second-kind Coleman integrals | **Missing definitions and implementation.** No Lean statement is claimed for QC; the required local-place, unit-root, normalization, precision, and candidate-extraction definitions do not yet exist. |

The finite proofs and model identities formalize only the elementary certificates shown. They do not supply the
missing rational group-law serialization bridge, an independent LMFDB rank/torsion proof, or any part of the QC
height/Coleman stage. In particular, formalizing those elementary identities would not by itself unblock quadratic
Chabauty. `[pcc:unverified]`

## Qualification and infrastructure

Coleman passes 8/8, Mazur–Tate 7/7, and the release `ca-icx` build passes. MW initially passed 7/8, with the
long target-curve test hitting its inherited 300-second cap at 323.558 seconds under host contention; the fresh
retry passes 8/8, with that test completing in 130.87 seconds. Both the failed and passing receipts are retained.
Strict Clippy retains exactly 40 inherited lint errors in unrelated modules, with no diagnostic in the new QC
module or changed CLI/test files. Final remote verification passes for all 21 qualification artifacts and all 8
frozen-panel artifacts, with zero problems. `[pcc:unverified]`
The full-crate `cargo fmt --all -- --check` is red on inherited formatting outside the new code;
the new module and appended code are rustfmt-clean. `tools/prepush_research_gate.py --base origin/main` passes.
PCC ledger verification is blocked by the inherited `pcc/keyring.json` difference from `origin/main`, unchanged
here. GitHub Actions failures on the final head are budget refusals with no job steps, including
`custody-and-rust`, both research gates, and PCC controls. `[pcc:unverified]`

`docs/ACTIVE.md` remains untouched: the assignment reserves it to T-948 and Conductor reports T-952 holding it.
`docs/session-logs/2026-12-22.md` is exclusively held by T-955 and also remains untouched. Those tracking blockers
do not change the mathematical outcome. `[pcc:unverified]`

## Reproduction and evidence

Protocol `EXP-QC-RANK1-37A-P11-20261223-V1`, `SEEDS.json`, and `rank1_37a_p11.json` are frozen. The target law
has no randomness or PRNG. Before each frozen invocation, `CHECKPOINT_TRANSPORT=git` push and gate receipts are
required. Raw reports, replay receipts, and qualification logs are archived through the artifact-store manifests.
`[pcc:unverified]`

```sh
suite/target/release/ca-icx quadratic-chabauty \
  --input research/quadratic_chabauty_20261223/rank1_37a_p11.json --json
suite/target/release/ca-icx quadratic-chabauty-verify --input RUN_REPORT.json --json
python3 research/quadratic_chabauty_20261223/render_report.py
ARTIFACTS_REMOTE=file:///mnt/nas-data/artifacts/store \
  python3 tools/artifacts/artifacts.py verify research/quadratic_chabauty_20261223/raw --remote
```

The evidence diagram is [REPORT.svg](REPORT.svg), with [REPORT.pdf](REPORT.pdf) for the visual report. No new
isogeny, curve transport map, or canonical graph edge was produced, so existing canonical graphs remain current.
`[pcc:unverified]`

![Rank-one construction and QC admission boundary](REPORT.svg)
