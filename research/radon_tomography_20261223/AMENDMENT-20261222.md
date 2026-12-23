# Pre-outcome implementation amendment — 2026-12-22

This records control-only corrections before the frozen natural-curve spectral
run. It does not change the protocol, seed manifest, instances, natural-curve
predictions, escalation gates or kill gates; their frozen SHA-256 values remain
those in commit `825af80743`.

1. The first release build rejected nested mutable borrows in counted group
   calls. The calls were split into separate statements. Seven tests then ran;
   five passed and two planted/control tests failed.
2. `finite_radon_matches_fourier_slices` failed with slice error 790. The
   offset `v*b` was passed to a subtraction routine requiring an already
   reduced residue. The implementation now reduces it modulo the grid order
   first. The Fourier-slice tolerance is unchanged.
3. `planted_cosine_and_permutation_controls_recover_exact_direction` recovered
   the planted direction but failed the top-4 concentration assertion. The
   synthetic cosine had period 101 while the frozen DFT length was 12, so its
   frequency was not DFT-bin aligned. The synthetic x-line now has period 120
   and fundamental `7/12` cycles per sample, with the same direction `d=37`,
   composition permutation `k -> 17k+9`, and unchanged `>0.95` control gate.
   This is a planted-control construction fix, not a natural-curve result or a
   relaxation of any frozen decision threshold.
4. The main JSON now serializes all four planted control outcomes rather than
   leaving them only in unit-test output. Null arms also report their 36 paired
   oracle queries and the inherited public-line cost explicitly.
5. `cargo fmt` initially reformatted unrelated files under the host toolchain.
   All incidental edits were restored; only the task's implementation files
   remain modified. The failed controls are retained in the session report.
6. A debug control build was cancelled after 13 minutes because subsequent
   source edits made its eventual binary stale. It had not reached test
   execution. The final implementation is being checked by a fresh release
   build; this cancellation is an infrastructure record, not a censored trial.
   A subsequent release build was likewise cancelled before test execution when
   the pre-outcome null tightening in item 7 changed the source.
7. Before any natural-curve spectral outcome, the four-null panel was tightened
   in response to the atlas's asymmetric-null correction. Replicates 0 and 1
   remain unconstrained permutations of the complete x-value multiset.
   Replicates 2 and 3 instead shuffle the `(k,-k)` pair values and fix the
   infinity sentinel, preserving both the exact multiset and the curve's
   negation symmetry. Targets, scalar indices, candidate sets, sample sizes,
   four stream IDs and all decision thresholds remain unchanged. Both null
   types will be reported separately; no outcome was used to select them.
8. The wrong-direction median now excludes the true candidate, as the frozen
   gate requires; the best-wrong residual already did so. This pre-outcome
   accounting correction does not change a threshold. A further stale release
   build was cancelled before test execution for this correction.
9. The first complete panel build executed every case but is **invalid as an
   instrument** and is retained as `results-invalid-offset.{json,stdout}`. The
   protocol identity contains an offset typo: for line parameters
   `F(c+u*t,v+t)`, the scalar is `c+d*v+(u+d*v)*t`, not `c+(u+d*v)*t`. Actual
   sampling correctly included the initial `[v]Q`, while synthetic/reference
   indexing omitted `d*v`; consequently the actual dev179 candidate was wrong
   (`30`, true rank 74) even though planted controls passed. Both indexing
   paths now include the offset, and a new release unit test directly asserts
   actual EC samples equal the public x-line at all 36 points. The CLI report
   also carries `status: complete`, matching the existing `icx` exit contract.
   No conclusion from the invalid panel is used; all frozen seeds, instances
   and decision thresholds remain unchanged. The corrected complete panel and
   replay are rerun in full rather than selecting cases.

No natural-curve spectral extraction, matched-null panel, growing-order cost
comparison or held-out result had been observed when these corrections were
made. The earlier direct BSGS/rho planted-target unit control passed at its
three smoke instances and is not a spectral outcome.
