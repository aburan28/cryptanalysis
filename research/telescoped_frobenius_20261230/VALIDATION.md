# Validation record

Date: 2026-12-30. All results `[pcc:unverified]`.

## Environment

- Linux x86_64, kernel 6.18.68; AMD EPYC, 2 exposed CPUs, 1 socket, 1 thread/core.
- rustc/cargo 1.88.0. No wall-time, throughput, memory-speed, or cross-host comparison is claimed.
- ReportLab/svglib are used only by `render_report.py`, not for mathematical computation.

## Executed mathematical controls

### Frobenius replay

```sh
rustc --edition=2021 -O suite/examples/telescoped_frobenius_replay.rs -o /tmp/tfd_frobenius_replay
/tmp/tfd_frobenius_replay > research/telescoped_frobenius_20261230/frobenius-results.txt
rustc --edition=2021 --test -O suite/examples/telescoped_frobenius_replay.rs -o /tmp/tfd_frobenius_tests
/tmp/tfd_frobenius_tests
```

Two unit controls passed. The full output ends with `"kind":"complete","status":"pass"`. Exact curve-order recurrences, integral cyclotomic coefficients, degree checks, later-trace checks, and R/−R pairing assertions all passed.

### Tensor/convolution replay

The example was also compiled in a minimal dependency harness containing only `num-bigint`, `num-rational`, and `num-traits`, to avoid the repository's long full-release build window:

```sh
cargo run --release > research/telescoped_frobenius_20261230/tensor-results.txt
cargo test --release
cargo clippy -- -D warnings -A clippy::needless_range_loop -A clippy::too_many_arguments -A clippy::type_complexity
```

Two unit controls and isolated strict Clippy passed. The full output ends with `"kind":"complete","status":"pass"`. Exact rational ranks, modular-minor ranks, Schur-bound assertions, box/Fourier comparisons, Parseval checks, and Kummer-saturation assertions passed.

### Repository package check

```sh
cd suite
cargo check --example telescoped_frobenius_replay --example telescoped_tensor_replay
```

Passed. Two warnings originate in the pre-existing `hashed-ecdl-tensor` dependency. A whole-library strict-Clippy invocation failed on numerous pre-existing source files under the installed newer toolchain; no unrelated source was modified. Full-suite tests and a full-package release build are not claimed.

## Independent discrepancy checks

- Direct base-field enumeration independently confirmed the second p=5 target's trace counts.
- An independent finite-field library replay recovered leading coefficient 125 for that target, agreeing with the Rust recurrence replay and correcting the earlier exploratory value.
- The four-summand P1+P2+P3=O boundary was independently audited. Correct entry totals are 34,880 and 115,296 for p=43,61; a committed Rust regression assertion covers the first case.
- The p=31 test was excluded because the cubic discriminant vanishes there.

## Report checks

- `REPORT.pdf` has five A4 pages and includes `LEAD_MAP.svg`; it is ASCII-safe for text-only repository transport and passes `qpdf --check`.
- First-page and map-page raster previews were inspected: readable text, visible table structure, no clipped boxes, no blank map.
- `render_report.py` is non-arithmetic document glue; the PDF is not independent mathematical verification.

## Evidence limits

Exact rational ranks and nonzero modular minors are distinguished from f64 Fourier/dual diagnostics. No Lean proof, signed PCC verdict, full-suite build, end-to-end IC run, Pollard-rho comparison, deployed-curve run, or literature-wide novelty audit is claimed. The missing analytic telescoper remains open in `problems/telescoped-frobenius-telescoper.md`.
