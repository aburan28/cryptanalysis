# Threshold-32 Karatsuba two-arm gate

The [prospective protocol](PROTOCOL.md), optional Rust encoding, and exact
tests were committed at `cdcd622c8` before either control outcome. The
default schoolbook encoding and the full Karatsuba variant remain separate.
The fixed threshold was 32, with no tuning after the result.

The Rust1.88 release test [build](build.receipt.json) passed in 491.849 s
wall, 1,220.896 s aggregate child user, 45.900 s child system, and
5,306,388 KB peak child RSS (cached dependencies). The test binary SHA-256
was `6ef82768886f12772a1d78b99668e0d0bfc99781d0ab3471d4506c78f411518a`.
The build receipt SHA-256 was
`bedc9afdbd5c52bab4bbb8a11c12aa1b63929adda15c6fce931607c73835b37d`.

The [field-product control](product.receipt.json) passed all four frozen
operand pairs: the native field product was SAT and the bit-zero-flipped
output was UNSAT in every case. This is a bounded exact check, not an
exhaustive correctness proof. The isolated one-product systems (including
input/output registers) were:

| Encoding | Variables | Stored CNF clauses | XOR rows | Construction s |
| --- | ---: | ---: | ---: | ---: |
| Schoolbook | 17,554 | 51,483 | 131 | 0.016544 |
| Threshold-32 | 10,050 | 23,088 | 2,092 | 0.016512 |

The hybrid has 7,696 coefficient AND leaves versus 17,161 schoolbook,
but adds 1,961 XOR rows per product. The control took 0.567 s whole wall,
0.275 s child user, 0.040 s child system, and 39,272 KB peak child RSS
under 120 s/4 GiB. Receipt SHA-256:
`0407279b84485114f5d98a80638b4d0b9729c681aa1e255db6f2b137165c28e0`.

The [constructed five-point control](two_arm_fixed.receipt.json) built a
complete 224,876-variable circuit with 516,069 stored CNF clauses and
51,526 XOR rows in 14.825 s. The process then aborted during solving with
`memory allocation of 24480 bytes failed` under the 4-GiB address-space
cap. Its exit was `-6` after 95.634 s whole wall, 80.709 s child user,
14.742 s child system, and 3,715,780 KB peak child RSS. The receipt
SHA-256 is
`a3ee071c7083284372b67d0dba5ba23a65e9b8c65182e2faaa5484f517802c7f`.
Raw stdout/stderr hashes are recorded in the receipt; streams remain in
`.resume/karatsuba32/`. RSS falls short of 4 GiB because the address-space
limit also includes virtual mappings and reservations.
The complete cached-dependency build plus both controls cost 588.050 s
sequential wall time. Their nine retained raw streams and receipt files
occupy 4,417 bytes; the compiled binary and Cargo cache are outside that
small evidence count. No factor-base setup, ordinary query, or replay
storage was incurred by this gate.

The fixed positive never returned SAT, so there was no group/S6/signed-row
witness to replay; the altered-target negative was not reached. This is a
resource failure, not a decomposition impossibility result. The prior
schoolbook same-family control passed both positive and altered-target
negative at 389,964 variables, 1,140,759 clauses, 8,384 XOR rows and
2,166,100 KB peak RSS. Fewer CNF clauses did not yield a usable hybrid
full-circuit solver at this cap. The frozen protocol therefore excludes
ordinary-target queries for this variant. It produced **zero ordinary
relations and no rank or scalar result**. No `p^{o(1)}` claim follows.
[pcc:unverified]

The final Rust1.88 release `ca-icx` build passed. Touched-source rustfmt,
Python syntax, diff, research, artifact and checkpoint gates passed.
Required whole-suite release Clippy exits on the same 167 existing library
diagnostics, with none naming either changed Rust module; its retained log
is `.resume/karatsuba32/clippy.stderr.txt`. PCC prose lint passed for this
result and the separately frozen threshold-128 successor protocol.
