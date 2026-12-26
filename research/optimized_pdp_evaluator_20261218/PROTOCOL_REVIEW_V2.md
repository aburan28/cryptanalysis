# Protocol review v2: optimized PDP₃ evaluator

**Verdict: REVISE — do not freeze or reveal holdouts yet.** The substantive B2/B4/B6/B7 corrections are present and algebraically sound: the root signs now agree with `lambda_s`, the diagonal and coincident-target entries are finite/infinite as required, the projective diagonal is no longer `(0:0)`, A3 returns every target-table collision, and the common gate now uses actual matrix rank plus verification of the complete logarithm vector. Three blockers remain: the raw-representation census is off by one per T vector, several newly added operation counts do not follow from the stated formulas, and the “exact” natural-yield test still lacks an executable justification for its binomial model.

## Blocker 1 — B1: the T raw-representation count is wrong

**Locations:** PROTOCOL_V2 §0, table at lines 13–18; L8 at line 220.

For a fixed vector `epsilon*e_k`, the raw size-three representations are:

- `2*(n-1)` exactly-two-equal cancellation representations;
- `3` all-equal mixed-sign representations.

That is **`2*n+1`**, not `2*n+2`. There is no additional “direct” size-three representation of a singleton: all raw inputs are index multisets of size three. The two all-equal uniform-sign inputs produce `3*epsilon*e_k` and are already counted in H, not T.

Consequently, the total numbers of raw representations are:

```text
G: 8*C(n,3)
D: 4*n*(n-1)
H: 2*n
T: 2*n*(2*n+1)
```

and these sum to `8*C(n,3) + 8*n*(n-1) + 8*n`, as required. Replace `2n+2` by `2n+1`, remove the phantom “direct” raw representation, and make L8 certify these representation multiplicities as well as the distinct-vector cardinalities.

The actual G/D/H/T canonicalization and the exhaustive-oracle raw count are otherwise corrected. In particular, H-table keys cannot collide across distinct factor-base indices in the stated scope: `3` is invertible modulo N and distinct factor-base abscissae exclude `P_i = ±P_j`.

## Blocker 2 — B5: Table 1 and the target-polynomial ledger are not reproducible

**Locations:** PROTOCOL_V2 §1 lines 47–48 and Table 1 lines 50–68; the exact-`Ops` gates at lines 143 and 240.

The move to separate M/S/A units is correct, and the S₃, resultant, A0, generic quartic multiplication, and D-quadratic multiplication counts now agree with the review. However, the following entries do not follow from the displayed algorithms under the rule that negation and doubling each cost 1A.

1. **Generic affine pair and target tables: 8A, not 7A.** One subtraction forms the denominator, one forms the `+` numerator, two form the `-` numerator (add/negate or negate/subtract), and two subtractions per root form `lambda_s^2-x_1-x_2`. Thus the group-law route is `5M+2S+8A`, plus the stated batched-inversion charge.

2. **Affine diagonal: 6A, not 5A.** Forming `3*x^2+A` costs 3A, `2*y` costs 1A, and `lambda^2-2*x` costs 2A. The entry is therefore `4M+2S+6A` with the stated batched inversion.

3. **Coincident-target doubling is not a 4M+2S inversion-free entry.** A single target-specific `x(2R)` needs one field inversion. Directly, its arithmetic charge is `1M+2S+1I+6A`; the `4M+2S` figure is valid only with an explicitly stated batched-inversion schedule, in which case the `I/batch` term must also appear. The current table omits both the inversion and its additions.

4. **The A2-proj pair charge `3M+1S+10A` is unsupported by the stated construction.** From the displayed formula `(U_s:V)=(-a_1-4*s*y_i*y_j:2*a_2)`, constructing the S₃ triple costs `3M+2S+8A`, and `y_i*y_j` adds 1M. Two doublings form `4*y_i*y_j`; negation of `a_1`, two numerator additions/subtractions, and doubling `a_2` add four more A operations. The literal construction therefore costs **`4M+2S+14A`**. A different projective formula may have a different cost, but it must be displayed and counted; the present row cannot be used for an exact-`Ops` gate.

5. **The per-target `b_i(t)` construction is undercounted.** With `A^2`, `2B`, and `4B` precomputed per instance, the displayed formulas require `x_R^2` (1S), `A*x_R` (1M), and `4B*x_R` (1M): **2M+1S**, not 1M+1S. Reusing `-2*x_R` between `b_2` and `b_1`, the additions/negations/doublings total **12A**, not approximately 6A.

6. **The generic quartic setup has an exact 22A coefficient count, not an approximate count suitable for exact replay.** P/Q/W take 9A; forming the five coefficients of `P^2` takes 4A; convolution of Q and W takes 4A; and the final five coefficient subtractions take 5A. The multiplication/square counts `28M+3S` (or `25M+3S` Karatsuba) remain correct.

Replace the affected rows and propagate them into synthetic-stream `Ops` expectations. Since the feasibility gate says counts must reproduce Table 1 “exactly,” remove `≈` from all gated ledger entries or define precisely which operations the approximation is allowed to hide.

## Blocker 3 — B8: independence is fixed, but the exact binomial control is not yet justified

**Locations:** PROTOCOL_V2 §7 lines 155 and 197–198; target generation at line 119.

Drawing i.i.d. uniform nonzero scalars corrects the original incremental-walk defect. Nevertheless, `Binomial(T, m_c/(N-1))` is exact for a fixed T only if every target has at most one relation in class c **and** all `m_c` coefficient vectors have distinct images. Distinct G or D coefficient vectors can map to the same R; prime group order and distinct factor-base abscissae do not exclude such relations. Calling this the “multiplicity-≤1 hypothesis” does not specify how an instance qualifies for the test or what happens when it does not.

Make the control executable by requiring all of the following:

- T is fixed independently of observed relation/yield outcomes (or the control uses a separate prefixed target sample), rather than being the adaptive rank-stopping time;
- a per-instance/class injectivity or multiplicity certificate justifies `q_c=m_c/(N-1)` before the binomial test is applied; and
- otherwise the protocol uses the actual distinct-image probability `q_c=|{sum_i c_i P_i:c in class c}|/(N-1)` for target incidence, or reports only the i.i.d. multiplicities/per-target mean and the Poisson approximation without calling the binomial test exact.

The current natural D/H/T expectation arithmetic is otherwise consistent with the canonical class counts and the heuristic target budget. The H/T prediction of `≈1.5/n` is per class; the combined H+T expectation is `≈3/n`.

## B1–B9 disposition

| Item | Disposition |
|---|---|
| **B1** | **Partial.** G/D/H/T vectors and the exhaustive raw enumeration are restored, but Blocker 1 must be fixed. |
| **B2** | **Accepted mathematically.** Diagonal `rho_+`, infinite `rho_-`, coincident `tau_t`, projective `(a_0:-a_1)`, and sentinel skipping are correct. Associated costs remain subject to Blocker 2. |
| **B3** | **Accepted.** Two probes into a full-value multimap, full-key resolution, and enumeration of every `(k,t)` repair the collision loss. The stated in-cell early exit is sound. |
| **B4** | **Accepted.** `rho_s=(-a_1-4*s*y_1*y_2)/(2*a_2)` agrees with `lambda_s`; the worked example and witness signs are consistent. |
| **B5** | **Partial.** The previously flagged S₃/resultant/A0 and quartic/D-quadratic M/S corrections are present, but Blocker 2 lists remaining exact-ledger failures. |
| **B6** | **Accepted.** The degree-drop hypotheses, algebraic-closure wording, linear case, and strengthened L9 are correctly stated; in-stream G zeros consequently have `D != 0`. |
| **B7** | **Accepted.** Rank is now `rank_{F_N}(A)`, the pivot certificate is meaningful, and the common gate requires both `r=n` and verification of all recovered logs. |
| **B8** | **Partial.** Targets are now independent and uniform, but Blocker 3 remains for the claimed exact natural-yield calibration. |
| **B9** | **Accepted as a pre-freeze plan.** The old module is explicitly an oracle, production arms and M/S/A/I/E/Ld instrumentation are staged requirements, and byte equality/fuzzing/planted recall are hard feasibility gates. This is not evidence that those implementations or checks already exist. |

No benchmark or experimental validation was performed for this review.

---

## Final recheck — acceptance

**Verdict: ACCEPT.** All three blockers above are resolved in the current `PROTOCOL_V2.md`; no review blocker remains. This accepts the protocol as a pre-registered design, not as evidence that the staged implementation, proofs, controls, or benchmarks have run.

1. **T count resolved.** §0 now gives `2n+1 = 2(n-1)+3` raw representations per T vector and no phantom direct representation. L8's incorporation of the §0 cardinalities now covers the corrected census.
2. **Exact operation ledger resolved.** The per-target polynomial construction is now `2M+1S+12A`; quartic setup is 22A; generic pair/target tables are 8A; diagonal doubling is 6A; direct coincident-target doubling is `1M+2S+1I+6A`; and A2-proj pair construction is `4M+2S+14A`. The alternative batched coincident-target entry is subject to the document's global Montgomery-batch rule, including its amortized inversion charge. The gated Table 1 entries are now exact rather than approximate.
3. **Natural-yield control resolved.** §7 uses a separate target sample with T fixed independently of observed relations, requires an instance/class injectivity/multiplicity certificate before using `Binomial(T,m_c/(N-1))`, and otherwise uses the distinct-image incidence probability or explicitly downgrades to multiplicity/mean reporting and a Poisson approximation. This makes the exact-test branch conditional on a checkable certificate and prevents the adaptive rank-stopping time from invalidating the sampling model.

The previously accepted B2/B3/B4/B6/B7/B9 dispositions are unchanged.
