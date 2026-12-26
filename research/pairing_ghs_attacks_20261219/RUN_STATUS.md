# Run status

- 2026-12-19: initial OpenCode provider request failed with `provider.no-route: Model unavailable: opencode/mythos-5-1`. No fallback or substitution was used.
- 2026-12-19: queued Delphi request `pairing-ghs-attacks-mythos51-20261219`, provider `anthropic`, model `claude-mythos-5-1`, effort `max`, maximum output 64,000 tokens. It remains queued: `delphi providers` reports that Anthropic requires `ANTHROPIC_API_KEY` or workload identity federation. No fallback or substitution was used.
- Protocol and lead register were frozen before that result. Any model-proposed additions require independent review before adoption.
- Rust harness: nine unit tests pass under `cargo test --lib pairing_ghs` (9 passed, 0 failed, re-run 2026-12-20 on wrx90 with the full toolchain). The earlier standalone `rustc --test` run reported 8 passed (0 failed) before the ninth test was added; full Cargo dependency builds were at that time blocked first by DNS and then by local disk pressure, and the generated temporary build artifacts were removed.
- Pairing implementation, actual GHS transport, NFS/FFS, external algebraic solvers, arbitrary-target end-to-end recovery, and growing-size performance evidence remain `BLOCKED` / unimplemented.
