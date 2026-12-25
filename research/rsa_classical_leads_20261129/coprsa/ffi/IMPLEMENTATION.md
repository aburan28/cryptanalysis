# fplll binding: implementation note (COPRSA lane)

Implements the plan in `FEASIBILITY.md`. Timings: local development check, not a benchmark record, [pcc:unverified]. 4-core container, one process, no isolation.

## What was built

| File | Change |
|---|---|
| `suite/Cargo.toml` | `fplll = []` feature, off by default, no crate dependency |
| `suite/build.rs` | `build_fplll_shim()` under `CARGO_FEATURE_FPLLL`: `CXX`/`c++ -std=c++11` compiles the shim, `ar` archives it (shim only), links `stdc++`, `fplll`, `mpfr`, `gmp` as `dylib`. `pkg-config --cflags fplll` or `FPLLL_INCLUDE_DIR`/`FPLLL_LIB_DIR`. No `cc` crate. Without the feature only extra `rerun-if-*` lines are printed; nothing is compiled or linked |
| `suite/csrc/fplll_shim.cpp` | extern "C": `fplll_lll_reduce`, `fplll_shim_free`. Hardened vs the probe: `mpz_set_str` return checked (code -3), partial allocations freed on error, no allocation before reduction succeeds, bad args -4, alloc -2, exception -1, fplll status > 0 passed through |
| `suite/src/cryptanalysis/lattice_fplll.rs` | `fplll_lll_reduce(&mut [Vec<BigInt>], delta) -> Result<(), &'static str>`, eta = 0.5; postconditions: `lattice::is_lll_reduced` (exact) and Gram determinant unchanged; basis untouched on Err. All `unsafe` is in `call_shim`, each block commented |
| `suite/src/cryptanalysis/mod.rs` | `#[cfg(feature = "fplll")] pub mod lattice_fplll;` |
| `suite/src/cryptanalysis/factoring/rsa_attacks.rs` | `#[cfg(feature = "fplll")] Fplll` variant, routed in `reduce`; default (`Lll`) unchanged; tests |
| `.github/workflows/suite.yml` | new job `rust-fplll` (apt install libfplll-dev libgmp-dev libmpfr-dev; clippy; `cargo test --release --lib --features fplll -- lattice_fplll rsa_attacks`); existing jobs untouched |

`suite/src/cryptanalysis/lattice.rs` is not edited (sha256 `622078bf...1e598` before and after).

## Licence and linking

fplll is LGPL-2.1-or-later; this repository is MIT. libfplll, libmpfr and libgmp are linked dynamically only (`ldd` of the test binary: `libfplll.so.8`, `libgmp.so.10`, `libmpfr.so.6`). fplll is not vendored and not statically linked; the static archive contains only the shim. The feature is off by default. A binary built with the feature and distributed must carry the libfplll source offer (a distro package satisfies this).

## Tests and results

- `cargo build --release` (default): exit 0.
- `cargo test --release --lib` (default): exit 0, 3628 passed, 0 failed, 117 ignored.
- `cargo test --release --lib --features fplll -- lattice_fplll factoring::rsa_attacks`: exit 0, 16 passed, 0 failed, 2 ignored. Tests: small bases agree with `lll_compress` on reducedness and determinant; bad input leaves the basis unchanged; malformed entries ("12x", "", "-", "0x10", "1.5") give Err through the test hook `call_shim`; RSA-155 m = 4 (dim 9, u = 112, constants from `make_seeds.py`) recovers p with p*q = N via `Fplll`, and u = 128 gives no factor.
- Ignored: `rsa155_partial_p_dim41_via_fplll` (m = 20, u = 122), run with `--ignored`: exit 0, passed, 80.6 s wall including the exact check; `rsa155_partial_p_m4_compress_wall` (timing only).
- rustfmt --check on `build.rs`, `lattice_fplll.rs`, `rsa_attacks.rs`: clean. Clippy with default features and with `--features fplll` reports no finding in the edited files; the crate as a whole fails `-D warnings` on this toolchain (rustc/clippy 1.97, `manual_is_multiple_of` and similar, pre-existing and elsewhere), so the CI clippy step in the new job may fail on a newer stable until those are fixed.

## Wall, RSA-155, m = 4, u = 112 (whole `coppersmith_partial_p` call, local, single runs)

| Arm | Wall |
|---|---|
| Fplll | 0.016, 0.016, 0.015 s (3 runs) |
| Compress | 0.138 s (1 run) |

At dim 9 the lattice is small, so the ratio (about 9x) is far below the dim-41 ratio in `FEASIBILITY.md` (about 1170x on the reduction alone); the exact check dominates the Fplll arm at dim 41.
