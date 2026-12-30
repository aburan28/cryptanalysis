# Paper-defined secp1024k1-B: deterministic tuple audit

The [pre-outcome protocol](SECP1024_TUPLE_PROTOCOL.md) and its exact command
amendment were pushed at `cbdcbe768b` before execution. The Rust source was
pushed at `5ff7e8b975`, SHA-256
`a6c6ed92da7b5e70e2a990c7cd3a817965724d72c8c7bc6fae234db0aca5cc14`.
The input is the user-pasted working paper, SHA-256
`62ed65a9e5f137c000c5d23f75f1942d590f2003c94a916a4ec76345ccab933d`,
not an authenticated historical standards record. The Git checkpoint gate
passed, storing snapshot `20261225T162903Z-cbdcbe768bd8` before the first
tuple assertion `[pcc:unverified]`.

The frozen release example built successfully. The targeted release test
`paper_tuple_identity_controls` passed `1/1` with 4,221 other library tests
filtered out. The exact example command exited zero and returned all true:
paper `p` equals `2^1024-2^32-729761`; `p` and stated `n` have 1,024 bits;
`H7,G7,H3,G3` have in-range coordinates on their stated curves; both
`G=[2]H` and `[n]G=O` relations hold; the displayed blocks reconstruct
`T166=Hx3` and `S*=Hx7` unreduced; `7/3` passes the sixth-power criterion;
and `2n` exceeds the conservative Hasse upper bound `p+1+2^513`
`[pcc:unverified]`.

FactorDB was checked before and after the run. On recheck at
2026-12-25T16:33:23Z, the field modulus was `P`,
[fid 1100000016600703251](https://factordb.com/index.php?id=1100000016600703251),
and the stated order was `P`,
[fid 1100000016600706019](https://factordb.com/index.php?id=1100000016600706019).
The full records list uploaded primality certificates, not just probable-prime
tests. Conditional on those certified-prime records, the fixed arithmetic,
and Hasse's bound, a nonidentity `G` with `[n]G=O` has order `n`, and the
group order must be `n` for each of the `b=7` and `b=3` curves: no second
multiple of `n` fits the bound `[pcc:unverified]`.

This confirms internal coherence of the paper-defined synthetic tuple under
one repository arithmetic backend. It does **not** show that SEC 2 published
this curve, that its constants have a particular historical origin, that
`S*` was selected before the published curves, or that a secret improves
arbitrary-target discrete logs. The coordinate identities can be checked
after choosing the tuple and are not themselves a provenance test. This is
a fixed deterministic control, not a population benchmark or an independent
signed PCC verification `[pcc:unverified]`.

The required release `ca-icx` build also passed. Strict repository Clippy
(`cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings`)
exited 101 on 31 diagnostics outside the new tuple module, including
existing `highgenus`, `isogeny`, and CLI code. This remains a PR readiness
blocker, not a failed tuple assertion `[pcc:unverified]`.

## Literal companion-rule mismatch

The companion repository's [`generate.py`](https://github.com/rickmark/curve-walk/blob/61229fcff367c8c3d134a7abcde627832532d4ee/generate.py)
tests coefficients in ascending order and sets `b` to
`prime_order_coefficients[0]`, the smallest eligible value at a chosen
field. This audit checks that the paper's `b=3` and `b=7` points both have
the same stated prime-order group under the certified-prime assumptions.
At this `p`, eligible `b=3` is smaller than `b=7`; the literal forward rule
therefore cannot output the paper's labeled `b=7` tuple. An additional
isomorphism-representative rule could choose `7`, but that rule would need
to be stated and dated independently. This is a scoped incompatibility
between a modern example rule and the synthetic tuple, not evidence of
malicious parameter generation `[pcc:unverified]`.
