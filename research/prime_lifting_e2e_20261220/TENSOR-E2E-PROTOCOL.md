# Coordinate-only hashed-tensor E2E control protocol

Protocol `EXP-HASHED-TENSOR-E2E-COORDINATE-20261220-V1`, frozen before all-target outcomes. Tracking draft
cryptanalysis#3108. This validates the native implementation of the hashed-factor-base Boolean tensor
algorithm; it is not a finite-size performance test or an independent proof of the source asymptotics.

## Primary mechanism and existing machinery

Primary source: Akshima, Bacho, Huang, Kiltz, Nishaburi, Nooripoor, Tittelbach and Wiedijk, *A Subexponential Time
Algorithm for Elliptic Curve Discrete Logarithm*, ePrint 2026/3187. The implementation uses the pinned
Bochum v0.2 construction and OpenAI Appendix D contraction sources named in
`bindings/rust/hashed-ecdl-tensor/README.md`. The paper's expected subexponential bound is a source claim;
this protocol tests only exact finite control behavior.

Reuse `reduction::solve`, its original tensor oracle, version-one algebraic certificates and
`reduction::verify_with_rng`. The original prepared-pair and optimized collectors are outside this control.
A new evaluator and `hashed-ecdl coordinate-control` command will visit every nonidentity subgroup point;
`verify-coordinate` will replay a complete report in a fresh invocation without tensor hints.

## Input and custody

Public curve `E: y^2 = x^3 + 2x + 1` over `F_5`, prime order 7, cofactor 1, generator `(0,1)`.
Frozen input `tensor_e2e_p5.json`: two slots, 16 fresh-seed trials, 4096 columns, two billion charged steps,
2,000,000 vector entries, one million integer bits, target limit 6 and fixture seed 1. The input target is
an ignored placeholder. The evaluator generates `[d]G` for `d=1,...,6`; only the resulting `Point` reaches
the solver. The expected scalar stays in evaluator metadata. Every solver call uses the same frozen seed;
this is repeatability, not independent random sampling. Certificate replay uses a separately recorded seed.

The resource ceiling is six original-tensor solver calls, 96 fresh-seed trials and two independent complete
report invocations plus one separate replay invocation. No timing comparison, paid job or external pod is
used. The target limit rejects larger subgroups before solving; a rejected or partial panel is not complete.

## Output and acceptance

For every target retain its coordinates, evaluator-only expected scalar, complete certificate or solver
error, separate replay error, actual backend, per-target solve/replay/fixture-generation work and tensor
counters. Aggregate all failures and certificates. No failed call is discarded.

- Interface success: six distinct coordinate targets attempted, no expected scalar passed to the solve API,
  every row serialized and every returned certificate independently replayed with fresh work accounting.
- Complete control: six evaluator-replayed recoveries, expected scalar agreement modulo 7, zero solver or
  replay errors, `all_verified=true` and `work_complete=true`. `[pcc:unverified]`
- Partial control: fewer than six verified recoveries. Preserve all rows and diagnose the implementation;
  do not relax the acceptance rule after outcomes.
- Repeatability: two reports are byte-identical. `verify-coordinate` independently accepts each report.
- Backend custody: record Direct, Functional or Recursive actually used. Finite-size fallback and zero
  recursive calls do not validate the paper's asymptotic recursive bound.

## Decision and evidence

A complete panel establishes only coordinate-to-certificate-to-scalar machinery on this seven-element
subgroup. A larger all-target panel requires a new frozen input and resource admission. Performance and
novelty claims require the primary source, independent complexity review, full setup/query accounting and
matched same-target rho; none follows from this control.

Raw reports go to `raw/tensor-e2e-p5/` with protocol/input/source/binary hashes and test/replay logs.
Use `ARTIFACTS_REMOTE=file:///mnt/nas-data/artifacts/store` and Git resume checkpoints before the frozen run.
Add the outcome and an explanatory figure to the study's combined report.
