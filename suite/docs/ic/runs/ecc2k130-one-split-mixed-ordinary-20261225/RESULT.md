# One-split mixed-XOR ordinary ECC2K-130 panel

The [prospective protocol](PROTOCOL.md) and the unchanged four-target
[coordinate-only panel](../ecc2k130-two-arm-ordinary-20261225/panel.json)
were committed before outcome. The panel SHA-256 is
`1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`.
Commit `80d656743` added the explicit native Rust `query-mixed` mode and
capped runner before the cold build or queries. Query workers received
coordinates and target IDs, no generating scalars. The factor-base family,
adjacent mask, branch priority, fixed-target S3 and 100-conflict budget
were unchanged. [pcc:unverified]

The Rust1.88 release [cold build](cold-build.receipt.json) started with an
absent isolated Cargo target directory. It passed in 433.759 s wall,
1,124.980 s aggregate child user, 51.234 s child system and 4,071,952 KB
peak child RSS. Binary SHA-256:
`291106759ff628958b54681980c9c49bcf61a63c14be80f16aa9a2e8ff4dd94f`.
The binary occupies 1,287,896 bytes and the complete target directory
426,873,868 bytes. Build receipt SHA-256:
`150ccc43c29be57e3cc8ddf3341db6c67dfcb604cc8ae37628b83d14ec8ce9f4`.

All four IDs were queried **once, in order**, in fresh processes under
35 s wall and 4 GiB address space. All four returned process code 124
without a model or result file. These are censored timeouts, not UNSAT.
Each circuit had 311,248 variables, 888,561 CNF clauses and 16,415
native XOR rows; 6,181 short XOR rows were lowered to 26,586 clauses
before search. [pcc:unverified]

| ID | Setup s | Conversion s | Whole wall s | Peak RSS KB | Status | Receipt SHA-256 |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| blind-0 | 7.236 | 0.114 | 35.101 | 1,579,956 | timeout | `ce57bd1b7a4caa7bebbf3bf2913568cc5da90369c1c210df58521e22c072b616` |
| blind-1 | 8.050 | 0.108 | 35.121 | 1,580,000 | timeout | `3b00360fe255a9ef9eaf274fd53c40ce3a6b333ff2aa73a8de4e16adf3b5abfc` |
| blind-2 | 6.891 | 0.112 | 35.147 | 1,580,088 | timeout | `b70aa59e6f2b09764a8104735346eaa4e346f9da154de4d2a0635d3534ee0e05` |
| blind-3 | 8.467 | 0.162 | 35.148 | 1,580,000 | timeout | `e4314dbe9e65786ea0e26f9b830c79d4fc9fbc1740f3d812f8d3ef13986301b0` |

The four query processes cost 140.517 s wall, 120.749 s child user and
19.459 s child system in aggregate. Cold build plus queries cost 574.276 s
sequential wall, 1,245.729 s aggregate child user and 70.692 s child
system. The retained cold-build and query streams/receipts occupy 9,624
bytes, in addition to the 621-byte committed panel, the compiled binary
and target directory above. No persistent factor-base table was built;
per-query basis/circuit construction is charged in setup. There was no
verification child or replay output because no query returned a witness.
The raw streams remain under `.resume/one-split-mixed-ordinary/`, with
SHA-256s in the receipts. [pcc:unverified]

For the identical four points and limits, the original schoolbook panel
timed out all four with peak query RSS 1,257,904–1,258,596 KB; the
fixed-target schoolbook panel also timed out all four with peak RSS
1,102,604–1,102,932 KB. The present encoding likewise has **zero
independently replayed ordinary rows and rank zero** over this panel,
with higher query RSS. No solve-time, signed-Frobenius rho or `p^{o(1)}`
speedup follows. Neither a public-target relation nor a challenge scalar
was obtained. This bounded panel does not rule out decompositions at
larger budgets or under a different search algorithm. [pcc:unverified]

The final Rust1.88 release `ca-icx` build passed. Touched-file rustfmt,
Python syntax, staged diff, research, artifact, checkpoint and new-report
PCC prose lint gates passed. Required whole-suite release Clippy still
exits on 167 existing library diagnostics before checking the changed
example; its retained log is
`.resume/one-split-mixed-ordinary/clippy.stderr.txt`.
