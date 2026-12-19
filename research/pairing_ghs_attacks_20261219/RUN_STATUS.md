# Run status

- 2026-12-19: initial OpenCode provider request failed with `provider.no-route: Model unavailable: opencode/mythos-5-1`. No fallback or substitution was used.
- 2026-12-19: queued Delphi request `pairing-ghs-attacks-mythos51-20261219`, provider `anthropic`, model `claude-mythos-5-1`, effort `max`, maximum output 64,000 tokens. The existing Delphi service owns submission; result pending.
- Protocol and lead register were frozen before that result. Any model-proposed additions require independent review before adoption.
- Rust harness: eight unit tests added. Initial default Cargo attempt was blocked by DNS; isolated Cargo-home retry through the resolver-aware proxy is pending.
- Pairing implementation, actual GHS transport, NFS/FFS, external algebraic solvers, arbitrary-target end-to-end recovery, and growing-size performance evidence remain `BLOCKED` / unimplemented.
