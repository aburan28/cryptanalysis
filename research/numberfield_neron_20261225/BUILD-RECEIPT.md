# Build and replay receipt

All outcomes are `[pcc:unverified]`. Code revision: `4e0a8492bb4262495d115fba93dc0c32b778e5f7`.
Rust toolchain: `1.101.0 (4fe83d837 2026-12-22)`; Cargo `1.101.0 (6b5fa4792 2026-12-16)`.

## Rust qualification

From `suite/`:

```sh
cargo test --release --lib numberfield_neron
cargo test --release --lib neron_degeneration
cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings
```

The number-field suite passed 4/4 at the final code head. The unchanged rational Néron suite passed 8/8. Strict Clippy
stopped on 42 inherited findings and had no `numberfield_neron.rs` finding. Standalone `rustfmt --check` passed on both
touched Rust files `[pcc:unverified]`.

The certificate was run twice in independent release processes:

```sh
cargo run --release --example numberfield_neron > CERTIFICATE.json
cargo run --release --example numberfield_neron > CERTIFICATE.replay.json
cmp CERTIFICATE.json CERTIFICATE.replay.json
```

The final-head rerun wrote `.resume/CERTIFICATE-lintfix{,.replay}.json`; both matched each other and the committed pair.
The common 25,750-byte payload SHA-256 is
`b5f61ca36127975a947889bcffb10e8697e9a0f192fbb0cb8ea8c0008f26bee9`. The final release example SHA-256 is
`eac3644c08021f7ffab94d5e49c908725b316a420b2414c69abebcf873fcdba6` `[pcc:unverified]`.

One chained final-head invocation passed its 4/4 tests and then exited 127 before the replay command because
`/home/adamburan/.cargo/bin/cargo` could not be launched; the rustup shim target had disappeared. The successful rerun
used the still-installed pinned toolchain directly:

```sh
TOOLCHAIN=/home/adamburan/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin
PATH="$TOOLCHAIN:$PATH" RUSTC="$TOOLCHAIN/rustc" RUSTDOC="$TOOLCHAIN/rustdoc" \
  "$TOOLCHAIN/cargo" run --release --example numberfield_neron
```

This was an infrastructure failure between commands, not a certificate rejection `[pcc:unverified]`.

## Lean and report

Using crypto-lean revision `cc9cb0eac8164967dc12990d29cf51578a02e7ff` and Lean 4.35.0,
`lake env lean NumberfieldCertificates.lean` checked all declarations. `#print axioms` reported only `propext`,
`Classical.choice`, and `Quot.sound`. A standalone olean was built with
`-R research/numberfield_neron_20261225`; `leanchecker NumberfieldCertificates` exited 0 with `.resume` on `LEAN_PATH`.
Two `pdflatex -interaction=nonstopmode -halt-on-error REPORT.tex` invocations succeeded, and all three PDF pages were
rendered and inspected `[pcc:unverified]`.

## Gates and durable evidence

`tools/prepush_research_gate.py --base origin/research/neron-degeneration-20261223` and `--base origin/main` returned
`STATUS: OK`, with zero claims touched. `pcc lint-prose` returned zero findings. PCC ledger verification retains the
inherited keyring-parity blocker. `benchrec.py gate` retains the pre-existing
`20261104T0352Z-descent-walks-k0n53.json` integrity-exclusion finding; no benchmark was added. GitHub jobs did not
start because of the repository Actions budget `[pcc:unverified]`.

Supported Git checkpoints include `20261225T180239Z-4e0a8492bb42` before the final-code run and
`20261225T181519Z-242bdbf8d5bd` with the committed report/raw certificates. Raw mathematical evidence is
`CERTIFICATE.json` and `CERTIFICATE.replay.json`; the final-head additive replay remains in `.resume` and the Git
checkpoint `[pcc:unverified]`.
