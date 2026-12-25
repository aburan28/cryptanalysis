# fplll through FFI for the suite: feasibility note (COPRSA lane)

All timings: local development check, not a benchmark record, [pcc:unverified]. 4-core container, one process, no isolation.
Probe sources are in `probe/` (about 9 KB); the 1 MB lattice and build trees stayed in the scratchpad.

## Verdict: GO (feature-gated, dynamic link, new module), with one caveat on exact-check cost

fplll 5.4.5 reduces the dim-41 RSA-155 Coppersmith lattice in 2.9-3.0 s from Rust through a 30-line C++ shim, about 1170x faster than `lll_compress` (3470 s). The output passes the suite's exact integer check and recovers p.

## 1. Availability

| Route | Result | Evidence |
|---|---|---|
| apt `libfplll-dev` | Works. Ubuntu noble 5.4.5-1.1build1 (runtime `libfplll8t64`, `libfplll.so.8`; `fplll.h` + `/usr/include/fplll/`; `pkg-config --modversion fplll` = 5.4.5). Install pulled libgmp-dev/libmpfr-dev. | `apt-get install -y libfplll-dev libgmp-dev libmpfr-dev` exit 0, 25.8 s wall |
| fpylll 0.6.4 wheel | Bundles `fpylll.libs/libfplll-7d3e1bd4.so.9.0.0` (built from fplll-5.5.0 per embedded path), plus gmp and mpfr. Runtime .so only, no headers, hashed soname; usable for dlopen but not a clean link target. Item 3's 2.6-3.0 s came from this build. | `ls fpylll.libs` |
| Source build | fplll 5.4.5 orig tarball from archive.ubuntu.com: autoreconf + configure + `make -j4` + install = **11 min 12 s wall** (21 m 52 s user). GitHub release tarball is not reachable from this session (proxy: repository access not enabled). `libqd` absent, so no dd/qd precisions (fine for LLL). | `time` output in `scratchpad/fplll-src/build.log`, exit 0 |

Licence: fplll is LGPL-2.1-or-later (`COPYING` is LGPL v2.1; README: "either version 2.1 ... or, at your option, any later version"; Debian copyright `License: LGPL-2.1+`). This repository is MIT (`/home/user/cryptanalysis/LICENSE`). Dynamic linking (`libfplll.so`, user can replace it) keeps the combined work compliant: the MIT source stays MIT, only a binary that is distributed with libfplll must also offer the library's source and allow relinking. Do not static-link and do not vendor fplll source into the tree. Note fpylll is GPL-2+; never depend on it from Rust (the PoC links libfplll only). `suite/deny.toml` checks crate licences only; a system library is outside it, but the feature, being off by default, adds no crate.

## 2. Binding shape

Existing crates (crates.io search, 2026-11-29, `cargo search`/`cargo info`): no `fplll`, `fplll-rs`, `fplll-sys` or `lattice-reduction` crate exists. Related: `lll-rs` 0.2.0 (MIT, pure Rust LLL/L2), `latred` 0.1.2 (MIT, rust 1.88, "fast lattice basis reduction", pure Rust), `lllreduce` 0.0.2 (MIT), `g6k-rs` 0.1.0 (MIT/Apache, research). None binds fplll; the pure-Rust ones are the same class as `lll_compress` and unevaluated; `latred` is worth its own speed test but is outside this question.

Recommendation: own shim. `probe/csrc/fplll_shim.cpp` is 30 lines of extern "C" over `ZZ_mat<mpz_t>` and `lll_reduction(M, delta, eta, LM_WRAPPER, FT_DEFAULT, 0, LLL_DEFAULT)` (the wrapper that fpylll's `LLL.reduction` defaults to). Interface used: `int fplll_lll_reduce(int rows, int cols, const char** entries_decimal, double delta, double eta, char*** out)` plus `fplll_shim_free`. Decimal strings cost nothing measurable next to 3 s (41x41 entries up to 10 235 bits); an `mpz_t` variant would need a `gmp-mpfr-sys` or `rug` dependency, which the suite does not have (num-bigint only), so strings are the smaller surface. Compile with the `cc` crate in the probe; for the suite see section 4 (no `cc` dependency).

## 3. Proof of concept (scratchpad crate, copied to `probe/`)

Input: `item3/work/rsa155_export.lattice.txt.gz` (41 lines of 41 whitespace-separated decimals, max entry 10 235 bits; p, N from make_seeds.py; u = 122). Build: `cargo build --release` exit 0 (14.9 s incl. deps). `ldd`: libfplll.so.8, libgmp.so.10, libmpfr.so.6, all dynamic.

| Item | Result |
|---|---|
| fplll reduce wall, delta 0.99, eta 0.51, 3 runs | 2.952 s, 2.935 s, 2.997 s |
| same, eta 0.50, 3 runs (second probe run) | 3.276 s, 3.624 s, 2.896 s |
| item 3 reference (fpylll `LLL.reduction`) | median 2.71 s (n = 3), RSA-155 |
| item 3 `lll_compress` | 3470 s (so 1170x slower than the 2.95 s probe; item 3 quotes 1281x vs fpylll) |
| Exact check, port of suite `int_gs`/`int_gs_is_reduced` (BigInt, no floats; delta read as floor(delta*2^53)/2^53) | eta 0.51 run: delta 0.99 with \|mu\| <= 0.51: true; with the suite's \|mu\| <= 1/2: **false**. eta 0.50 run: delta 0.99, \|mu\| <= 1/2: **true**. |
| Negative control (unreduced input through the same check) | false |
| Gram determinant of output equals input | true (same lattice) |
| p recovery from first reduced vector (exact coefficient division by X^k, real roots by the suite's derivative recursion, candidate must divide N) | p equals the known p; p*q == N: true (both runs) |
| Exact-check wall | 63-68 s per check |

Findings that matter for integration:
- fplll's default eta 0.51 leaves \|mu\| slightly above 1/2, so the suite's `is_lll_reduced` rejects it. Calling with **eta = 0.5 is accepted by fplll 5.4.5 and passes the suite check**, at the same speed. Fallback if a future fplll refuses 0.5: an exact size-reduction pass (row operations with integer rounding of mu; it leaves Gram-Schmidt norms and so Lovasz unchanged).
- The exact check (63-68 s) now dominates the 3 s reduction. It is the postcondition the lane requires, so keep it, but this makes the FFI arm about 21x slower than the bare reduce in wall terms. Cheaper exact checks are available later (check `d_i` incrementally, or fraction-free GS with early exit on first violation; a pass only needs the full cost when it succeeds). Not attempted.
- Lattice dimension here is 41; speed ratios at larger dimension untested.

## 4. Integration plan (not implemented)

1. Cargo: `[features] fplll = []` in `suite/Cargo.toml`, off by default, no new crate. `build.rs` (already compiles C for `gpu-emulator` by invoking `CC`/`cc` directly, no build dependency) gets a second branch under `CARGO_FEATURE_FPLLL`: run `c++ -std=c++11 -c csrc/fplll_shim.cpp` (+ `pkg-config --cflags fplll` when present), `ar` into `libfplll_shim.a`, then `cargo:rustc-link-lib=dylib=fplll` and `=mpfr`, `=gmp`. Honour `FPLLL_PREFIX`/`FPLLL_LIB_DIR` for source builds. The suite avoids the `cc` crate and has a strict `deny.toml`, so mirroring that style needs no deny change.
2. New module `suite/src/cryptanalysis/lattice_fplll.rs` (`#[cfg(feature = "fplll")]`), registered in `cryptanalysis/mod.rs`; the shim at `suite/cuda`-style sibling `suite/csrc/fplll_shim.cpp`. It exposes `pub fn lll_fplll(basis: &mut [Vec<BigInt>], delta: f64) -> Result<(), &'static str>` with the same contract as `lll_compress`: validate delta in (1/4, 1) and rectangular, n <= dim; call the shim with eta = 0.5; write back; then **call the existing public `is_lll_reduced(basis, delta)` and return `Err` if it fails**, and (cheap) check Gram determinant unchanged only in tests. The exact check stays the postcondition; fpylll's `is_reduced` is not used (item 5 false positives).
3. `rsa_attacks.rs`: add `#[cfg(feature = "fplll")] Fplll` to `LatticeReduction` and an arm `LatticeReduction::Fplll => lll_fplll(basis, COPPERSMITH_DELTA)`. Without the feature the variant does not exist, so existing matches compile unchanged (add `#[non_exhaustive]` only if external matches exist; grep shows none in `suite/src` besides `reduce`). Optionally `Auto` = fplll when compiled in, else `Compress`.
4. lattice.rs hash pin: no edit needed. The new module uses only the already `pub` `is_lll_reduced`; `int_gs` stays private. The pin is untouched. (If someone later wants the faster exact check, that is the one change that would need the pin updated; keep it out of the first PR.)
5. CI: default job unchanged (feature off; builds without libfplll). Add one job `suite-fplll` (ubuntu-24.04, `apt-get install -y libfplll-dev`) running `cargo test --features fplll lattice_fplll` with: a dim-7/dim-15 Coppersmith case, a deliberate eta/delta rejection test, a negative control (corrupt output must `Err`), and the p-recovery test through `coppersmith_partial_p(.., LatticeReduction::Fplll)`. Keep the dim-41 RSA-155 case behind `#[ignore]` (the exact check alone is about 65 s). Optionally a `cargo deny` unchanged check and a docs line stating the LGPL dynamic-link requirement in `suite/README.md`.
6. Packaging/licence note: binaries built with the feature must be distributed with the libfplll source offer (distro package satisfies this); the repository itself stays MIT.

## 5. Go / no-go

GO. Reasons: (a) works with the distro package in 26 s with no source build; (b) correct on the target lattice, exact-verified, p recovered; (c) about 1170x faster than `lll_compress` on the lane's own lattice; (d) risk is contained: feature off by default, system dynamic library, no edit to the hash-pinned `lattice.rs`, no new crate; (e) licence-compatible under dynamic linking.

Conditions: keep the exact postcondition; call fplll with eta 0.5 (or add exact size-reduction); do not ship a static or vendored fplll; treat the 63-68 s exact check as the next bottleneck.

Estimated implementation PR: about 350-450 added lines: shim 30, build.rs branch about 50, `lattice_fplll.rs` about 120 plus tests about 120, `rsa_attacks.rs` enum arm about 10, CI job about 30, README/licence note about 20. One new file for the shim, two touched files in `suite/` (`Cargo.toml`, `build.rs`) plus `mod.rs` and `rsa_attacks.rs`. One day of work including CI iteration. Not touched: `lattice.rs`.

## Not verified
- Dimensions other than 41; the synthetic lattice; behaviour at fplll 5.5.0 (wheel) through this shim; the source-built 5.4.5 was built but not linked into the probe (the apt build was used for all timings).
- Timings are unisolated single runs of 3; no A/A, no seed manifest (deterministic input, no randomness used).
