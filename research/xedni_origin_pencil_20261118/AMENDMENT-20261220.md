# Execution binding for the target-origin-pencil panel

Date: 2026-12-20 (America/Los_Angeles)

Status: recorded before any natural panel row. This amendment binds the
prospectively fixed November 18 panel to the current executable and records a
runner startup repair. The master seed, source instances, grid, paired arms,
coefficient bound, ordering, exact checks, work counts, and strict analysis
decision boundary remain as specified in `PROTOCOL.md` and `AMENDMENT.md`.

## Runner repair

The frozen `runner.py` assigned `BASE.sys.argv`, but the imported base sweep
does not export `sys`. That raises `AttributeError` before a natural row can be
written. Commit `ddcb7a96e28417836e98e2612b161cb2bfc91f05` imports
`sys` and assigns `sys.argv` instead. The exact patched runner SHA-256 is
`b2304b0acbaf6b45e1c5570f5bc346848af238bce48d3b2e35a3c17f2a10dc4f`.
The patched runner self-test and strict analyzer self-test both pass.
[pcc:unverified]

## Executable binding

The November release executable with SHA-256
`f6b75d48dc957350ba9c9de0c7239cf6c30b4ea7396c7d051b84ee5f97dcf78e`
is unavailable in this workspace. The replacement was built from commit
`ddcb7a96e28417836e98e2612b161cb2bfc91f05` using Rust/Cargo 1.99.0 and
`cargo build --release --bin ca-icx --locked --manifest-path suite/Cargo.toml`.
Its SHA-256 is
`efd71ab6b79108c8dba8af62591af3349175607fa72e9129a0f91ad0e6c3066b`.

A source diff against the original runner commit
`b31c01eb1a4756d18f51a09818a942b69fb7ca37` shows that the body of
`optimize_plane_cubic_lift` is unchanged. The `xedni-lift --model plane-cubic`
CLI still deserializes `AffineLiftInput`, converts to `AffineLiftProblem`,
and calls that optimizer with the same options; the current CLI adds another
model branch. This is source-level path equivalence, not binary identity. Any
comparison with November executable performance must retain this limitation.
[pcc:unverified]

## Execution

`FREEZE-v3.json` records all input and executable hashes and the exact run
command. Before starting it, publish a complete resume checkpoint and require
`CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate` to return zero. Keep
every row and the timeout exit status. Analyze with `analyze-v2.py`. Do not
promote a partial panel or a stage gain to an end-to-end ECDLP claim.
