# Exact short-endomorphism factor-base pilot

The [prospective protocol](PROTOCOL.md) was committed at `b96dfbac1` before code, build or result. The native Rust example and capped runner were committed at `599837fc6` before their first use. The published ECC2K-130 curve, field and subgroup were used without a target or generating scalar. This is a producer census of a factor-base image family, not a relation-finding result or a novelty claim. [pcc:unverified]

The [isolated cold Rust 1.88 release build](build.receipt.json) passed in 486.466 s wall, 1,299.152 s child user, 61.554 s child system and 4,071,560 KB peak RSS. Its initially absent target directory occupied 411,132,692 bytes; the binary SHA-256 was `7e2e655b5b63a363f6a57a50f19a8b481b3d40a529829dd606b69ba4ba8a5f2c`. The one [120 s/4 GiB capped census](run.receipt.json) passed in 6.004 s wall, 5.897 s child user, 0.048 s child system and 57,544 KB peak child RSS. Build plus run took 492.470 s sequential wall. Raw run artifacts occupied 11,609 bytes; the create-new [result JSON](weight-three.json) was 3,325 bytes with SHA-256 `28451dab47864b9ef668a8ddd3ce279a070ac48365aaf0bb47251590b147a4f9`. [pcc:unverified]

All 2,862 normal-coordinate source abscissa orbits of weight at most three were visited. Exactly 1,392 rational projected source orbits contributed, matching the prior census. Every source point was checked in the prime subgroup. Every image was checked finite, on the curve, rational with two signs, and in a full 131-element Frobenius orbit; its subgroup membership follows from the verified source and the group endomorphism. The identities `1+tau^2=-(1+tau)`, `tau^3=2-tau` and `1+tau^4=3(1+tau)` were checked by full group operations on every source. Four deterministic sources additionally matched independent scalar multiplication by `(1+lambda^k) mod r` for each `k=1..4`. No check failed. [pcc:unverified]

| Image family | Distinct signed orbit columns | New columns in listed order |
| --- | ---: | ---: |
| `P` | 1,392 | 1,392 |
| `(1+tau)P` | 1,392 | 1,392 |
| `(1+tau^2)P` | 1,392 | 0 |
| `(1+tau^3)P` | 1,392 | 1,392 |
| `(1+tau^4)P` | 1,392 | 1,392 |

The pairwise matrix in the result shows no overlap between the four useful image families; `k=1` and `k=2` coincide exactly as predicted. Thus `{P,(1+tau)P,(1+tau^3)P,(1+tau^4)P}` contains **5,568 signed abscissa orbits and 1,458,816 signed points**, twice the original-plus-adjacent union. All images remain derived from the **same 1,392 source logarithm columns**, with known endomorphism coefficients. The preregistered 1.5× expansion criterion passed. [pcc:unverified]

This count does not show that Semaev decomposition over the image union is affordable or that its representation density translates into completed ordinary-target relations. No target query, witness, independent relation rank, matched signed-Frobenius rho comparison, public scalar or `p^{o(1)}` oracle was measured. The next permitted step is a separately frozen exact weight-five image census, followed by a coordinate-only solver experiment only if its added image families and costs justify one. [pcc:unverified]

After reviewing the outcome, image expansion alone is too weak a criterion for a full weight-five census: multiplying any prime-subgroup base by several nonzero public scalars similarly grows its union while reusing the same logarithms. The pilot establishes exact image counts, not cheaper decomposition, so the weight-five image census is deferred pending a solver-cost mechanism. The next lead will test whether a Frobenius union of low-dimensional **linear source spaces** simplifies the Boolean decomposition circuit at useful base size. [pcc:unverified]

## Post-outcome quality gates

Touched Rust formatting, Python syntax, `git diff --check` and the research prepush gate passed. The required [Rust 1.88 release ca-icx build](release_ca_icx.receipt.json) passed from its cache in 0.260 s. The required [whole-suite Clippy command](required_clippy.receipt.json) exited 101 after 97.737 s on the same 167 pre-existing library diagnostics; its stderr SHA-256 `c0ef27bad9803b85e2c69a17871422ca05da2b781a59888a8cf2b44657075b2e` was byte-identical to the previous panel. It did not name the new example and stopped before checking it. The raw stderr remains at `.resume/short-endomorphism-pilot/required_clippy.stderr.txt` because its trailing whitespace fails the repository diff check. [pcc:unverified]
