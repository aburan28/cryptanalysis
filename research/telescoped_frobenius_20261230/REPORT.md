# Telescoped Frobenius decomposition: exact local traces, failed compression routes, and the remaining telescoper obstruction

Date: 2026-12-30. Status: exploratory research; all measurements and conclusions are `[pcc:unverified]`. No production-curve experiment, Semaev/Nagao replacement algorithm, Pollard-rho improvement, PCC standing, or literature-wide novelty claim is made.

## 1. Question and decision

We tested whether the decomposition count
N_m(R) = #{(P₁, …, P_m) : P₁ + ⋯ + P_m = R, 0 ≤ x(P_i) < X}.
could be evaluated through additive-character traces and then compressed by convolution, low-rank matrices, or low-rank configuration tensors. The proposed route did not form a Semaev polynomial or a Riemann–Roch/Nagao divisor space.

The decision is mixed but narrow:

- **Positive local result:** the generic two-summand exponential-sum family has reciprocal L-degree 6, dropping to 3 on either coefficient axis. It varies with x(R), with the expected R ↔ −R symmetry.
- **Negative algorithmic results:** dual Fourier support is full; two-summand configuration rank satisfies a linear Frobenius-mass lower bound; four-summand balanced low rank is the usual intermediate-sum factorization; and the target family saturates the Kummer dimension even for small boxes.
- **Remaining gap:** no explicit non-low-rank analytic telescoper with bounded coefficient, precision, specialization, and witness-recovery cost was constructed. Consequently there is no decomposition oracle and no ECDLP speedup.

The acceptance criterion for a future useful oracle remains strict: at m=4 its complete per-target cost must be strictly below B, while at m=5 a cube-root balance would require polylogarithmic cost. The experiments below do not meet either condition.

## 2. Exact two-summand trace family

For a nontrivial additive character ψ of F_p, define
S_R(s,t) = ∑_{P∈E(F_p), P≠O,R} ψ(s·x(P) + t·x(R−P)).

Interval indicators are exact additive-Fourier sums:

1_[0,X)(u) = ∑_{s∈F_p} c_X(s)ψ(su), where c_X(s) = p⁻¹∑_{v=0}^{X−1} ψ(−sv).
Hence N_2(R)=∑_{s,t}c_X(s)c_X(t)S_R(s,t). These are additive characters of the coordinate field, not characters of E(F_p); no discrete-log oracle is used.

The Rust replay enumerates these sums over F_{p^e}, recovers reciprocal L-polynomials with Newton identities in Z[ζ_p], checks curve orders independently, and verifies later extension traces whenever available.

| Case | Degree | Leading coefficient in the declared cyclotomic basis | Controls |
| --- | ---: | --- | --- |
| p=5, R=(0,1), s=t=1 | 6 | [125,0,0,0] | Integral coefficients; traces 7 and 8 predicted exactly |
| p=5, R=(2,1), s=2,t=3 | 6 | [125,0,0,0] | Integral coefficients; traces 7 and 8 predicted exactly |
| p=5, s=0,t=1, boundary restored | 3 | [−5,0,−10,−10] | Traces 4 and 5 predicted exactly |
| p=5, s=1,t=0, boundary restored | 3 | [−5,0,−10,−10] | Traces 4 and 5 predicted exactly |
| p=7, R=(0,1), s=t=1 | 6 | [−343,0,0,0,0,0] | Integral degree-6 polynomial; curve-order recurrence passes |
| p=11, R=(0,1), s=2,t=3 | 6 | [1331,0,0,0,0,0,0,0,0,0] | Integral degree-6 polynomial; curve-order recurrence passes |

This confirms the conductor prediction 3+3=6 generically and 3 on an axis. It does not measure a Dwork evaluator or its per-target cost.

With s=t=1 fixed, p=5 gives four distinct degree-6 polynomials across eight affine targets, and p=7 gives two across four targets. In both cases exactly the R/−R pairs coincide. Thus the family is target-dependent through x(R), not deceptively target-independent.

## 3. Box-count controls and the two-summand rank bound

Nine direct box/Fourier comparisons at p=43,61,101 passed. The largest absolute floating-point error was 6.41×10^−14. The box convention is 0≤x<X throughout; p=31 was excluded because 4+27=496 vanishes there, making the test cubic singular.

Write S_R(s,t)=F C_R F^T, where F is the invertible additive Fourier matrix and C_R is the integer configuration matrix counting points by (x(P),x(R−P)). Exact rational ranks are:

| p | Exact rank of C_R | Frobenius square | Rank-bound check |
| ---: | ---: | ---: | --- |
| 43 | 16 | 32 | pass |
| 61 | 24 | 48 | pass |
| 101 | 52 | 103 | pass |
| 151 | 76 | 152 | pass |
| 251 | 140 | 280 | pass |

There is also a general elementary bound. Every row of C_R has sum at most 2 because at most two points have a prescribed x(P). Every column has sum at most 2 because at most two points Q=R−P have prescribed x(Q). The Schur test gives ||C_R||_2≤2, and therefore
rank(C_R) ≥ ||C_R||_F² / ||C_R||_2² ≥ ||C_R||_F² / 4.
Thus configuration rank grows at least linearly with configuration mass. This is a proved rank obstruction, not an extrapolation from the five examples. It rules out constant-rank primal compression but does not rule out every nonlinear or p-adic telescoper.

## 4. Dual-convolution diagnostic

For g(P)=ψ(x(P)), the complete two-summand trace is (g*g)(R), whose group-Fourier transform is ĝ(χ)^2. A useful dual compression would require small support or another strong concentration phenomenon. The numerical diagnostic instead found full support in every tested cyclic group:

| p | Group order | Nonzero coefficients | Parseval relative error |
| ---: | ---: | ---: | ---: |
| 43 | 34 | 34/34 | 2.36×10^−16 |
| 61 | 50 | 50/50 | 4.62×10^−16 |
| 101 | 105 | 105/105 | 4.56×10^−16 |
| 151 | 154 | 154/154 | 7.81×10^−16 |
| 251 | 282 | 282/282 | 1.69×10^−16 |

These are f64 diagnostics, not exact vanishing proofs. Character evaluation was used only to measure toy groups and is not part of a proposed algorithm. The arithmetic Fourier framework of Forey–Fresán–Kowalski supplies the relevant convolution language; it does not supply the missing fast evaluator.

## 5. Four-summand low rank is intermediate-sum factorization

For
A_R[(x₁,x₂),(x₃,x₄)] = #{P₁+P₂+P₃+P₄ = R : x(P_i)=x_i},
the balanced flattenings have unusually small rank:

| p | Curve-x support n | Entries, including P1+P2+P3=O | Rank/certificate |
| ---: | ---: | ---: | --- |
| 43 | 17 | 34,880 | exact rank 18 |
| 61 | 25 | 115,296 | exact rank 26 |
| 101 | 52 | 1,114,151 | sampled-minor rank 53 |

The pattern n+1 is explained by
A_R = ∑_{S∈E} B_S ⊗ B_{R−S}, where B_S[(x₁,x₂)] = #{P₁+P₂=S : x(P_i)=x_i}.
This is intermediate-sum/meet-in-the-middle factorization. Scalar contraction still pays the usual pair-count convolution cost; the observed low rank is not a sublinear oracle.

The target family was then tested for a reusable basis. Its dimension is exactly the number of Kummer classes x(R):

| p | Box X | Target-family rank | Kummer upper bound |
| ---: | ---: | ---: | ---: |
| 43 | 43 | 17 | 17 |
| 61 | 61 | 25 | 25 |
| 43 | 21 | 17 | 17 |
| 61 | 30 | 25 | 25 |
| 101 | 50 | 52 | 52 |
| 101 | 25 | 52 | 52 |
| 101 | 12 | 52 | 52 |

For p=43,61 the rank comes from exact rational ranks of target Gram matrices. For p=101 a sampled minor has rank 52 over a large prime; this proves a lower bound, while A_R=A_−R gives the Kummer upper bound. Equality therefore certifies saturation, including X=12. Generic tensor completion or a shared target basis offers no reduction beyond the sign quotient.

## 6. Corrections and negative controls

- **Axis domain:** when s=0 or t=0, a previously excluded point becomes a legitimate affine point of the sum. Restoring it is necessary for the degree-3 recurrence.
- **Second-target leading coefficient:** an exploratory root-of-unity factor was wrong. Independent finite-field library arithmetic and the Rust recurrence replay both give 125 for the second p=5 target.
- **Four-summand boundary:** an exploratory enumerator incorrectly skipped P1+P2+P3=O, for which P4=R. The corrected entry totals are 34,880 and 115,296 for p=43,61. Ranks and target-family conclusions are unchanged; a Rust regression assertion covers this stratum.
- **Singular control:** p=31 is not an elliptic test case for y²=x³+x+1 and was removed.
- **Timeouts:** two full target-Gram computations were replaced by minor certificates. The timeouts were implementation limits, not evidence of rank.

## 7. Complexity decision and next discriminating step

The measured structures do not improve relation collection, linear algebra, target descent, or any end-to-end metric. In particular:

1. Fixed L-degree 6 does not imply cheap evaluation of the box-weighted sum.
2. Full dual support eliminates the tested sparse-dual shortcut.
3. The two-summand rank bound blocks constant-rank primal compression.
4. Four-summand low rank is already accounted for by meet-in-the-middle.
5. Kummer saturation blocks a smaller shared target basis in the measured regime.

The next discriminating obligation is an **explicit non-low-rank analytic telescoper** for the Dirichlet-weighted family. It must publish its cohomology basis, connection coefficients, p-adic precision, failed-target specialization cost, and sub-box witness-recovery cost. At m=4 the complete oracle must cost strictly less than B; otherwise the standard cost balance gives no Pollard-rho improvement. A bounded failure to find such a telescoper would not prove that none exists.

The named open record is `problems/telescoped-frobenius-telescoper.md`.

## 8. Reproduction and evidence boundaries

The committed examples are:

- `suite/examples/telescoped_frobenius_replay.rs`: local extension-field and cyclotomic arithmetic, exact L-polynomial recovery, curve-order controls, and target-family checks.
- `suite/examples/telescoped_tensor_replay.rs`: exact rational and modular ranks, box/Fourier diagnostics, dual-support diagnostics, four-summand tensors, and Kummer-minor certificates.

From `suite/`:

```sh
cargo check --example telescoped_frobenius_replay --example telescoped_tensor_replay
cargo run --release --example telescoped_frobenius_replay
cargo run --release --example telescoped_tensor_replay
cargo test --release --example telescoped_frobenius_replay --example telescoped_tensor_replay
```

The raw committed outputs are `frobenius-results.txt` and `tensor-results.txt`. Isolated strict Clippy and unit controls pass for both new examples. Package typechecking passes. A whole-library strict-Clippy invocation is red on numerous pre-existing files under the installed newer toolchain; no unrelated source was changed. Full-suite tests are not claimed.

`render_report.py` is document-generation glue only. It performs no curve arithmetic or research measurement. `REPORT.pdf` includes this report and `LEAD_MAP.svg`.

## 9. Sources checked

- Arthur Forey, Javier Fresán, Emmanuel Kowalski, *Arithmetic Fourier transforms over finite fields: generic vanishing, convolution, and equidistribution*, Astérisque, in press; arXiv:2109.11961v6 and HAL hal-05392016. Used for arithmetic convolution and character-sheaf context, not for a complexity claim.
- Alan G. B. Lauder, *Deformation theory and the computation of zeta functions*, Proceedings of the London Mathematical Society (3) 88(3), 565–602, 2004, DOI 10.1112/S0024611503014461. Used only to identify the deformation-method background.
- Direct searches for elliptic point decomposition using theta/Heisenberg encodings, Lang-isogeny trace decomposition, elliptic Kloosterman convolution, and large-characteristic exponential-sum algorithms. These searches were not exhaustive and are not a novelty proof.

No Lean verification is claimed. A faithful Lean formalization of the elementary Schur/rank bound remains a partial-formalization obligation: the required matrix operator-norm test and rank/Frobenius inequality must be packaged with the same row/column hypotheses, without replacing them by a finite computation. The written proof in §3 is the current mathematical record.
