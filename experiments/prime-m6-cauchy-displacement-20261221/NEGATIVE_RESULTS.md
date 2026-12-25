# Negative-results ledger: homogeneous Cauchy filter

Entry `m6-cauchy-homogeneous-product`, 2026-12-21 UTC. This is a scoped toy component test of a target-conditioned 3SUM subroutine for the six-summand oracle, not an ECDLP attack. `PROTOCOL.md` was committed before the panel; `AMENDMENT.md` froze only extra exceptional-cell counters before the corrected repeat. The two raw files, source and two benchmark records retain both executions [pcc:unverified].

For `R_i=Q-P_i=(u_i,v_i)` and base `P_j=(x_j,y_j)`, the cleared addition numerator is

`N_ij=(u_i²+a)*x_j + u_i*(x_j²+a) + 2*v_i*y_j + 2*b`.

Thus `rank_Fp(N)<=4` by four explicit row/column outer products. With `D_ij=(u_i-x_j)²`, the tested exact x-only membership expression is `H_ij=prod_k(N_ij-x_k*D_ij)`. It is homogeneous, so it remains defined at denominator zero; a zero there still requires a full-point check. The source asserts the addition identity on every nonexceptional cell and independently re-sums every signed true relation. The `p=127` unit control exercises infinity, doubling, rational 2-torsion and all-equal triples [pcc:unverified].

| r | Base | B | rank N | rank H | H zeros | signed hits | candidate B-hit M+S proxy | direct B-hit M+S proxy |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 2621 | x from 0 | 14 | 4 | 14 | 55 | 24 | 123735 | 75595 |
| 2621 | x from p/3 | 14 | 4 | 14 | 61 | 27 | 109916 | 67050 |
| 33547 | x from 0 | 33 | 4 | 33 | 56 | 18 | 4529791 | 1779843 |
| 33547 | x from p/3 | 33 | 4 | 33 | 89 | 45 | 1814526 | 713956 |
| 63647 | x from 0 | 40 | 4 | 40 | 91 | 52 | 3344237 | 1215438 |
| 63647 | x from p/3 | 40 | 4 | 40 | 62 | 33 | 5265576 | 1912124 |

Each row covers the same 32 coordinate-only targets and all ordered base pairs. These are exact group *hits*, not independent logarithm rows. The `H` matrix has full ordinary rank in every one of the 192 target/base cells, while `N` has rank four. Every pre-existing field in the corrected run's 201 output rows matches the first run; the latter has SHA-256 `f11402eb5b929dc38d79d79a56b2f007dd5209959fbb0e80b9100be5e7e267ed`, the corrected file `cfddff51102a0b109e80df1eb004c0199c38deb5d5698fb450e259d91d9d8b7f`. The repeat is a semantic replay, not an independent sample [pcc:unverified]. `verify_replay.py` pins both raw SHA-256 digests and checks 201 row projections, 192 ranks and six cost inequalities. The corrected Rust source SHA-256 is `3bcb0c88fe5acbc6e7a623462f97850e47890aed2e50c315aad26196c177695a`, compiled with `rustc 1.93.1` [pcc:unverified].

The zero filter needs full signed recovery. Across the six rows, false positives arise from wrong signs and from tangent cells with `D=N=0`; the corrected counters identify those separately. Projective infinity collisions occur but produce no `H=0` in this panel. The code checks each zero against a full point and checks every returned relation by a fresh group sum. It counts every repeated pair, rejected factor-base x candidate, Legendre test, square root, M/S/A and inversion. Inversion exponentiation is already included in M/S and is not added twice. Matrix-rank diagnostic work is reported separately. The measured process peak RSS in the corrected run is 2,326,528 bytes; the explicit N and H payload alone is `16B²` bytes, excluding containers and source code [pcc:unverified].

**Exact implementation failure term.** Each of the B² cells computes B factors `(N-x_k D)` and multiplies them. The source executes at least `(2B-1)B²` Fp multiplications for this product per target, hence `Omega(B³)=Omega(r)` field work when `B³>=r`. It also stores two B-by-B matrices, `Omega(B²)=Omega(r^(2/3))` bytes. These terms exceed both the requested cube-root cold time and the square-root time screen before rank diagnostics, linear algebra, factor-log recovery, target descent, final verification, or further unsuccessful target queries. The measured candidate query cost is greater than the matched direct group-add evaluator in all six rows. The B-hit proxy charges base construction, all query attempts and full-point verification; it is still an optimistic hit proxy because duplicate or dependent rows have no certified rank. A full end-to-end comparison to the strongest IC implementation and same-target rho was not run, so no ECDLP performance claim follows [pcc:unverified].

The full ordinary rank of H excludes a constant-separable-rank representation of this explicit homogeneous matrix on these toy instances. It is not a general lower bound on all structured algorithms, alternative displacement operators, factor bases, or implicit preimage generators. The next search must avoid rebuilding the B²-by-B filter and must give a genuine sublinear per-query membership routine before solver plumbing [pcc:unverified].

FactorDB API returned status `P` for fids 127, 2579, 2621, 33647, 33547, 63211 and 63647, fetched before the work and again before this report on 2026-12-21 UTC. The harness independently counted each full curve order. General matrix-displacement context is [Golub and Van Loan, §12.1](https://www.ee.iitb.ac.in/~belur/uplod/golub-van-loan-matrix-computations-2012-edition-4th.pdf) [pcc:unverified].
