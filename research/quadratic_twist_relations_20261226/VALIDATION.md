# Validation and run report

Date: 2026-12-26. Runtime: Kimi K3.1. Task: package the quadratic-twist
relation-source experiment as a reviewable change. All mathematical and
operation-count statements remain producer-run and unverified by independent
PCC standing. [pcc:unverified]

## Revisions

- Fork base `main`: `6c664ddcc4760de110a395999dcefc38dc15bf10`.
- Branch: `kimi/quadratic-twist-relations-20261226`.
- Retrospective protocol commit: `d746179e03cb7f22b27bb9d7350c9afac3ee6822`.
- Rust source SHA-256:
  `f2051cb6fb42ab60fd1b590748f002348fab39735cdbd8dcf0d62a3ffc02b1ed`.
- Formal results SHA-256:
  `a272226d7c28b6084574f4610608012616298bd111d386687902ad7ee83685e9`.

## Environment

- Linux x86_64, kernel `6.18.62` in the agent container.
- `rustc 1.101.0 (4fe83d837 2026-12-22)`, minimal standalone toolchain.
- The experiment uses only the Rust standard library. No suite build, GPU,
  paid compute, private target, network secret, or wall-time comparison is
  involved. [pcc:unverified]

## Commands and outcomes

```sh
rustfmt --edition 2021 suite/examples/quadratic_twist_relations.rs

rustc --edition=2021 -O -D warnings \
  suite/examples/quadratic_twist_relations.rs -o twist_relations
./twist_relations > results.json

rustc --edition=2021 --test -D warnings \
  suite/examples/quadratic_twist_relations.rs -o twist_relations_test
./twist_relations_test --nocapture
```

Release and test compilation completed with warnings denied. Seven tests
passed, zero failed. The complete small-box and large-box replays finished and
all expected metrics passed. `results.json` and `test-output.txt` are retained.
The formal replay was also checked byte-for-byte against the pre-test release
output. [pcc:unverified]

## Controls retained

1. Frobenius `pi(R)=R` and `pi(T)=-T` checked for every selected base point.
2. Formal S4 degree/symmetry checks plus five independent symbolic polynomials.
3. One hundred fifty full-degree Sylvester/quartic-formula comparisons and
   additional full-degree S5 comparisons.
4. Fifteen independent symbolic formal-S5 values, including zero-leading-
   coefficient diagonal cases.
5. Every actual sampled S3 decomposition certified as an S3 root.
6. Both exhaustive expected-count replays, including exact projected-row and
   union-row equality.
7. Every accepted mixed decomposition checked by explicit extension-field
   group arithmetic with ordinary_sum = target and twist_sum = identity.
   [pcc:unverified]

## Failed development checks and correction

The final evidence retains the following correction history rather than
claiming a clean first implementation. [pcc:unverified]

- Initial exploratory sign accounting and target labels were corrected before
  the first complete comparison.
- A Rust-only Sylvester helper initially used ascending coefficients and did
  not handle degree-deficient test inputs correctly.
- Investigation then distinguished actual-degree specialized resultants from
  the formal-degree resultants defining generic recursive Semaev polynomials.
  The implementation of record now retains formal degrees at both levels.
- This correction changes raw degeneracy counts but not unique projected rows,
  rank, coverage, evaluation ratios, or the negative conclusion. Exact deltas
  are listed in REPORT.md section 7. [pcc:unverified]

## Scope of the measurement

This is an exact operation-count and relation-content experiment. It is not a
performance benchmark record, a cold end-to-end ECDLP solve, a matched-rho
wall-time comparison, a large-curve extrapolation, or an independent proof of
nonexistence. No new mathematical Lean theorem is claimed; the central
Frobenius proof is written explicitly in REPORT.md and every accepted finite
relation is checked computationally. [pcc:unverified]

## Submission limitations

The branch and protocol were written to `aburan28/cryptanalysis`. Creating the
upstream draft PR through the available GitHub app failed with HTTP 403 because
`isogeny-labs` enforces OAuth App access restrictions. The large shared
`docs/ACTIVE.md` was not replaced: the available writer requires full-file
replacement, which risks unrelated changes from the stale fork. No fork-local
PR is substituted for the requested upstream PR. [pcc:unverified]
