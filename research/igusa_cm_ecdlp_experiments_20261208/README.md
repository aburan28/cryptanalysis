# Igusa CM and coordinate experiment matrix

This package turns the [38 proposals from the preceding review](../igusa_cm_ecdlp_leads_20261207/reports/Igusa%20CM%20ECDLP%20experiments.md) into a versioned experiment matrix and adds five controls for the earlier projective-coordinate and wide-integer requests. It does **not** silently turn an exceptional CM reduction into an elliptic-curve DLP reduction. Every card has an exact source input, procedure, observable, falsifier, dependency list, required raw artifacts, and a stop-before-claim list. The machine-readable source and its SHA-256 are in [`protocols.json`](protocols.json).

## Coverage and readiness

| Cards | Topic | Current execution state |
| --- | --- | --- |
| ICM-01–03 | Target map, three-way replay, target relation rank | Algebra backend and a certified map required |
| ICM-04–17 | Igusa denominators, intersections, quaternion embeddings, anomalies | Exact CM/order and local arithmetic backend required |
| ICM-18–27 | Humbert loci, product descent, gluing, covers, kernel | Certified curve-map backend required |
| ICM-28–34 | Relation yield, rank, cycles, extraction | Certified map and relation backend required |
| ICM-35–38 | Blind classifier, hypotheses, extension contrast, cold crossover | Prior cards and matched benchmark pipeline required |
| ICM-39, 40, 42 | Existing Weierstrass/Edwards mixed-add and width tests | Runnable deterministic Rust tests |
| ICM-41 | Projective encoding history independence | Reversible normalization circuit required |
| ICM-43 | Reversible resource comparison at 256, 512, 521 bits | Audited reversible circuit and representation cost required |

`backend_required` means the experiment is **specified but unrun**. A command that prepares a run record does not execute the algebra. The three `existing_test` cards invoke code already in `suite/src/cryptanalysis/quantum_coordinate.rs`; their Rust tests check classical arithmetic, not a reversible quantum circuit. The earlier implementation stores `FieldInt` with `BigUint`, including values above 521 bits. The projective encoding problem remains explicit in ICM-41. ([Huang et al.](https://arxiv.org/abs/2502.12441); [Grundman et al.](https://arxiv.org/abs/1006.0208))

## Use

From the repository root:

```sh
python3 research/igusa_cm_ecdlp_experiments_20261208/protocolctl.py validate
python3 research/igusa_cm_ecdlp_experiments_20261208/protocolctl.py list
python3 research/igusa_cm_ecdlp_experiments_20261208/protocolctl.py show ICM-01
python3 research/igusa_cm_ecdlp_experiments_20261208/protocolctl.py prepare ICM-01 --replicate r0 --out /tmp/icm-01-r0
python3 research/igusa_cm_ecdlp_experiments_20261208/protocolctl.py prepare-all --replicate r0 --out /tmp/icm-panel-r0
python3 research/igusa_cm_ecdlp_experiments_20261208/protocolctl.py validate-run /tmp/icm-panel-r0/ICM-01/run.json
python3 research/igusa_cm_ecdlp_experiments_20261208/protocolctl.py run-existing ICM-39 --out /tmp/icm-39-r0
```

`prepare` creates a `run.json` with source revision, protocol and catalog hashes, fixture, derived per-stream seeds, required artifacts, and null outcome fields. `prepare-all` creates all 43 records for one frozen replicate. They refuse existing output directories so an earlier run is not overwritten. `validate-run` checks a record's pins and seed derivation; a completed record also needs every named raw artifact, costs, failures, observations, and independent replay. It does not verify the mathematics in those artifacts. `run-existing` is available only for the three existing Rust-test cards; it captures each command, exit code, wall time, and hashed stdout/stderr in a fresh output directory. Set `CARGO_TARGET_DIR` to a volume with adequate space if the local checkout is constrained. It makes no PCC or scientific claim. Use a new directory per run. Keep generated run directories out of the repository until reviewed and admitted under the repository's benchmark and artifact rules.

## Frozen input and seed contract

The `D29_P5_TARGET` control fixes $E: y^2=x^3+2x+1$ over $\mathbb F_5$, $P=(0,1)$, and subgroup order $7$; the solver receives only curve parameters, $P$, $Q$ coordinates, and $r$. The evaluator retains any scalar used to construct $Q$. ICM-01 and ICM-03 require all six nonidentity target points in a control census before a positive point-map or relation-rank claim. The field polynomials for the 13 paper rows are derived from the radicals printed in Table 1; **maximal-order bases, CM types, invariant normalizations, reflex ideals, and local multiplicities still require independent source transcription**. Their absence is an explicit execution blocker, not a guessed default.

The seed panel has three independently derived replicates `r0`–`r2`. SHA-256 domain separation uses study ID, replicate, fixture, phase, and logical stream; the arm label is excluded from shared target inputs. Cards with the same fixture, phase, and stream intentionally reuse that upstream stream for paired comparisons; record their input hashes and allocate disjoint logical indices where they consume it. The master seed is committed before randomized outcomes. Record failed constructions, zero-support cases, timeouts, and censored cells. See [`docs/experiment-seeds.md`](../../docs/experiment-seeds.md). A repeated execution of one replicate checks replay, not cross-instance variance.

## Required evidence and decisions

Each card names raw artifact filenames. For an arithmetic card, retain every denominator valuation, local term, embedding orbit, theorem-hypothesis flag, and mismatched term, including characteristic-two cancellation. For a geometry card, retain an explicit map, field of definition, degree, kernel, and commutative point checks; an Igusa invariant match alone is insufficient. For a relation card, retain raw relations, factor-base recipe and size, projection to both factors, target-subgroup matrix, rank, and extraction check. For a cost card, use identical public target identity and hardware, frozen separate setup and online accounting, all failures, paired wall and CPU, memory, and a matched same-target rho arm. All subgroup and map checks precede any speed comparison.

The first work package is ICM-02 with ICM-04 as a zero-support control, followed by ICM-01 and ICM-03 only when an explicit map exists. ICM-39/40/42 are code parity controls and can be run independently. ICM-41 requires a reversible history-independent encoding; classical projective representatives alone do not satisfy that condition. Numerical agreement outside Yang's stated hypotheses remains a recorded observation rather than an extension of the theorem.
