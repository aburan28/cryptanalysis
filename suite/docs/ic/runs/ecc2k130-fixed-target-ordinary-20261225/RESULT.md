# Fixed-target S3 four-target ordinary A/B

The [prospective protocol](PROTOCOL.md) and [structural control](../ecc2k130-fixed-target-s3-20261225/RESULT.md)
were committed at `c483a4576` before any new ordinary query. This is a
matched follow-up to the [earlier four-target panel](../ecc2k130-two-arm-ordinary-20261225/RESULT.md):
identical committed coordinate-only targets (panel SHA-256
`1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`),
source, adjacent mask, native XOR backend, seed branch priority,
100-conflict budget, target order and 35-second/4-GiB per-process limits.
Only the last S3 link changed to a fixed-target one-multiplier equation.
The new Rust release example binary SHA-256 is
`a1f9e0918953dd72a04e210c7ea2a96ddabd40c2d311050ab633fcf77bf6cb11`.

All four fresh processes constructed the same reduced two-arm circuit:
389,964 variables, 1,140,759 original clauses and 8,384 XOR rows versus
425,072 / 1,209,534 / 9,039 in the baseline. All four reached the
external wall cap without a solver verdict or model. No relation was
returned for the separate native verifier. These are censored results;
the internal conflict budget did not cause a return before the wall cap.
[pcc:unverified]

| Target | New setup s | New complete wall s | Child user / sys s | New peak RSS KB | Baseline peak RSS KB | New receipt SHA-256 |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| blind-0 | 4.101 | 35.127 | 30.146 / 4.871 | 1,102,604 | 1,257,904 | `cafdc9ee36ff1fbbe2e3f77758a9bf42181d07737f5b0c2c78743673760acb8e` |
| blind-1 | 1.693 | 35.097 | 32.065 / 2.954 | 1,102,916 | 1,258,596 | `23ebc71907ef85a4529e29c4df07260051a5fb96c3d9b834af53f6ad936dc1b8` |
| blind-2 | 1.991 | 35.103 | 32.048 / 2.974 | 1,102,932 | 1,257,992 | `a3646b4de49550ac045d1a04861c4c5742008f2a911ac91e97935c2671a46c48` |
| blind-3 | 2.273 | 35.091 | 31.922 / 3.045 | 1,102,660 | 1,258,436 | `123c8cb168a4b1aca3968fab16e42b03e266fb267763f84cb3f1c3012aa75602` |

The [four receipts](blind-0.receipt.json) ([1](blind-1.receipt.json),
[2](blind-2.receipt.json), [3](blind-3.receipt.json)) preserve exact commands,
exit 124, caps and hashes. Complete query wall totals 140.418 s here and
140.287 s in the baseline; both totals consist of four external timeouts,
so their small difference is not a solve-time comparison. The new peak
child RSS is 155,060–155,776 KB lower per corresponding target, roughly
12.3%. Construction varied by invocation, with no demonstrated query
throughput improvement. The raw four stdout files are empty; their stderr
SHA-256s in ID order are `cccdec454f8eed1fe2318668292cf68012fc5e26707759bb6ce587dbee1faa6b`,
`6447c0104db6eaf70bbd2b08b56812ce9a8b4aaf67ad66e3ebdccba587c62a08`,
`047ad100342f84ea7e321d52ff8e8a8be788c9aaff00f30d8dc41b700885bfda`,
and `a9af35bd5179c4624c71fc5f101909f9b3c6b06f1b3abdeeb7daf954405ed1fa`.
They remain locally under `.resume/fixed-target-ordinary/`; artifact-store
upload was unavailable. No retry or omitted target occurred. [pcc:unverified]

The [isolated clean build receipt](build.receipt.json) records 464.004 s
wall, 1,199.453 s aggregate child user, 54.235 s aggregate child system and
4,032,224 KB peak child RSS, including all dependencies and the Rust1.88
release example. Its receipt SHA-256 is
`19ff82334f7886e4850ace8820a6d986086b1125ef28780e47747c91260e20e3`.
The binary is 1,252,696 bytes, the isolated target directory about 396 MiB,
and the five receipts plus raw stdout/stderr occupy 9,114 bytes. Build
stderr SHA-256 is `8e53f37855f18509e0010af669c6f8165ff93b501f2898525c2b9ddb85db1083`.
These setup/storage costs are separate from the four complete query walls.

The exact base still has 1,181,807 signed Frobenius log columns. Verified
ordinary relation yield and independent row rank remain **zero under this
four-target cap**; verification time is zero because no model existed.
There is no basis for a matched signed-Frobenius rho speed comparison,
public-target scalar, or `p^{o(1)}` claim. This A/B supports a smaller,
lower-memory encoding, but it rejects this bounded SAT search as the next
affordable relation oracle. The next candidate needs a different exact
decomposition search, with its own prospective control and query budget.
[pcc:unverified]

The final Rust1.88 release `ca-icx` build, touched-file rustfmt, Python
syntax, diff, research, artifact and checkpoint gates passed. Required
whole-suite release Clippy still exits on 167 existing library diagnostics;
none names either changed S3 module. The retained log is
`.resume/fixed-target-ordinary/clippy.stderr.txt`. A first Clippy command
from the repository root failed before checking code because it lacked a
Cargo manifest; the corrected command ran from `suite`.
