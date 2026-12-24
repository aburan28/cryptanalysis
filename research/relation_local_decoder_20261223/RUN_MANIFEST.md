# Run manifest RLD-20261223-v1

All results are `[pcc:unverified]`.

## Source and frozen inputs

- Repository/worktree: `isogeny-labs/cryptanalysis`, `/home/adamburan/work/wt-relation-local-decoder-20261223`.
- Branch/PR: `research/relation-local-decoder-20261223`, draft PR #3421.
- Run source: the commit containing this manifest and the Rust module; record `git rev-parse HEAD` with the run output.
- Initial protocol commit: `ec8137b5ee79e51251e9a92d5614bb1adad5dc5d`.
- Amended protocol SHA-256: `37043f73d06ef0ed3c09b4ac95f191b80897b8eefd708acac3d7a8e5edce3460`.
- Amended seed-manifest SHA-256: `117b6549bced15699556a5d637b0e2bf26dddfe62460525b9a219a13349d7096`.
- Inputs: public synthetic short-Weierstrass curves generated exactly by `PROTOCOL.md`; three replicates per case. Target scalars stay in evaluator fixture/replay code and are never solver inputs.

## Environment

- Linux `7.0.0-48-generic`, x86-64.
- AMD Ryzen Threadripper PRO 9975WX, 32 cores/64 threads, one exposed NUMA node.
- Rust/Cargo `1.100.1`; BLAKE3 `1.8.7` from `suite/Cargo.lock`.
- Host had substantial unrelated CPU load. No wall-time ratio or isolation tier is claimed. Measurements are deterministic query/operation counts.

## Commands

From `suite/`:

```
cargo build --release --bin ca-icx
cargo test --release --lib relation_local_decoder
cargo test --release --test icx relation_local_decoder_runs_frozen_controls_through_the_cli
cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings
cargo fmt --all -- --check
```

Frozen experiment and replay:

```
target/release/ca-icx relation-local-decoder \
  --protocol ../research/relation_local_decoder_20261223/PROTOCOL.md \
  --seeds ../research/relation_local_decoder_20261223/seeds.json \
  --output ../research/relation_local_decoder_20261223/results.jsonl

target/release/ca-icx relation-local-decoder \
  --protocol ../research/relation_local_decoder_20261223/PROTOCOL.md \
  --seeds ../research/relation_local_decoder_20261223/seeds.json \
  --output ../research/relation_local_decoder_20261223/replay.jsonl

cmp ../research/relation_local_decoder_20261223/results.jsonl \
    ../research/relation_local_decoder_20261223/replay.jsonl

python3 ../research/relation_local_decoder_20261223/summarize.py \
  ../research/relation_local_decoder_20261223/results.jsonl \
  ../research/relation_local_decoder_20261223/summary.json \
  ../research/relation_local_decoder_20261223/TABLES.md
```

The CLI refuses changed protocol/seed hashes and existing output paths. Raw JSONL and semantic replay are retained as deterministic `gzip -n` files if below the repository's 64 KiB data threshold; otherwise they must go through `tools/artifacts/artifacts.py` and remain uncommitted until that succeeds.

## Build/check history

- First compile: three Rust type/move errors in the new module, fixed before tests.
- A repository-wide `cargo fmt --all` reformatted unrelated files; all unrelated changes were reverted. Only lane files remain.
- Second build: killed by the 15-minute harness cap while compiling; zero tests executed.
- First completed test build: 5 controls passed and 3 assertions failed. Two were stale/incorrect test expectations (direct-join sign and four-query early kill), and one hard-coded order 5 although the frozen first `p=3` curve has order 7. The follow-up build passed 7 of 8 controls and established that no order-five curve exists over `F_3` under the deterministic discovery rule. The positive candidate controls are synthetic quadratics; independent actual-group replay now covers every nonzero target scalar on the order-seven control. A scalar-by-scalar BigUint/affine consistency control was added.
- Final release unit controls: 9 passed, 0 failed; all BigUint/affine scalar parity checks, every nonzero order-seven coordinate replay, and the root-stage wrong-`d` null passed.
- Queue timeouts retained: the first final `ca-icx` build and final strict-Clippy attempts were killed while waiting for Cargo's build-directory lock and ran no compiler or test. The unqueued final build subsequently passed in 11m16s.
- Final binary replay: a fresh third output reproduced all 85 rows and SHA-256 `64854f2a265a204b260d816ac15c8b867552ceee7c4a3be24e1f3cebf753e8a7`. One attempted replay stopped before execution because sparse checkout had removed the protocol after adding `pcc`; restoring `research/relation_local_decoder_20261223` fixed the path and no output was created by the failed attempt.
- Repository-wide fmt check: failed on pre-existing formatting in `suite/examples/decomp_parallel_bench.rs` and other untouched files; the changed decoder passes `rustfmt --check`.
- First strict release Clippy: 45 library errors, of which five were in the new decoder (`manual_is_multiple_of`/`manual_div_ceil`) and were fixed with equivalent idioms. The strict rerun on `b82eab0424` had 41 pre-existing errors and no decoder diagnostics. The final unqueued strict run had 40 pre-existing errors and no decoder diagnostics, beginning with `clippy::precedence` at `suite/src/cryptanalysis/sym_techniques/hash/characteristic_search.rs:611`. No suppression or unrelated edit was made.
- Artifact check: `artifacts check origin/main HEAD` passed (`no data files committed` means no policy-violating tracked data). `benchrec.py gate` is red on pre-existing `benchmarks/records/20261104T0352Z-descent-walks-k0n53.json`, which lacks the required integrity exclusion digest/reason; no bypass was used.
- Research pre-push gate passed (`claims_touched=0`, `unverified=0`). PCC ledger verification initially found the sparse checkout had no `pcc/keyring.json`; `git sparse-checkout add pcc` materialized the identical HEAD/origin-main blob `2b44e6daac45f78719c01f46131dab89cc69a934`, after which the 3,882-entry ledger chain passed.
- Report rendering: LuaLaTeX lacked Latin Modern metrics, and groff lacked both the PDF device and `ms` macros. The retained path is Pandoc plain text, ASCII transliteration, groff PostScript, ps2pdf and the vector diagram. The independently reviewed PDF is five pages and 46,270 bytes; this replaces the stale 46,203-byte note. Visual inspection covered the body and diagram pages.
- CI on the initial protocol commit: `lab-parity` did not start because the check-run annotation reported an Actions budget restriction. Later heads still need applicable checks before merge.

## Resume and storage

Authorized Git checkpoint route: `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push`, remote ref `refs/heads/checkpoints/cryptanalysis/research__relation-local-decoder-20261223`. No checkpoint bypass was used. `.resume/RESUME.md` carries live task state. The artifact-store status showed no configured remote; no large data file will be committed without the required manifest.
