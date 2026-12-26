# Can a p-adic / CM class-field-theoretic reformulation give a smoothness-free prime-field ECDLP algorithm?

Assessment, 2026-12-22, revision 2 (after the tier-2 reviews on PR #3291). Claude Code, branch `research/padic-cm-spectral-ecdlp-20261222`,
isogeny-labs/cryptanalysis PR #3291 and isogeny-labs/crypto PR #8785. Assessment only:
no code, no experiment, nothing claimed as a result. `[pcc:unverified]` throughout.
Full write-up: `REPORT.md`; diagram: `figures/reformulation.svg`; PDF: `REPORT.pdf`;
unexecuted experiment specification: `SPEC.md`; obstruction record:
`problems/padic-cm-spectral-inversion-wall.md` (cryptanalysis).

## 1. Verdict in one paragraph

The question was whether a new algorithm combining several fields (arithmetic
geometry, class field theory, p-adic L-functions, harmonic analysis), with no factor
base or other smoothness assumption, could attack the ECDLP on prime-field curves. The
answer found here is: no route found by this session, with one open question and one open
case, and with written arguments that nobody else has checked. The ECDLP on
`E(F_p)` (prime order `n ≠ p`, large embedding degree) can be rewritten exactly as:
the unique torsion lift to `E(Z/p^m)` (Lemma 3.1); for small-CM curves, naming the
Galois element of `K(Ẽ[𝔫])/K ≅ F_n^×` that carries `P̂` to `Q̂` (Theorem 5.1); and a
hidden shift on a p-adic signal whose Fourier transform over the ray class group is a
vector of Katz p-adic L-values (Theorem 6.1, cited). Each rewriting is exact and each
step but the last is polynomial time. The last step is blocked by three statements:
every p-adic homomorphism kills the torsion lift (Theorem 4.1), the `𝔫`-torsion has
small residue degree at exactly two primes, `𝔭` where Frobenius is trivial and `𝔭̄`
where its order is the MOV embedding degree (Theorem 4.3), and inverting the spectral
form needs either `~n` L-values of conductor `𝔫`, or the value of a *multiplicative*
character of the unknown scalar `k` computed from `kP`, for which no method and no reduction
is known (Proposition 6.2, informal; case (ii) is open and is not the MOV wall, which concerns
additive characters of `E(F_p)`). The anomalous attack and MOV fall out as the two
degenerate cases of Theorem 4.3, which is the memo's most useful by-product. The
cost of the resulting Algorithm FC as specified is `Θ(n)` by table or `O(√n)` with a
generic collision search inside the Galois group: no improvement over Pollard rho found,
and no lower bound on its inversion step proved.
What survives is a family of canonical, poly-time, non-homomorphic functions on
`E(F_p)` (p-adic digit coordinates of torsion lifts, with the Witt components a
fibrewise-bijective relabelling) and Conjecture 8.1 that they are
equidistributed against the discrete log; a falsification of 8.1 would be a
non-generic lever, its proof would close the p-adic route by theorem. `[pcc:unverified]`

## 2. What is proposed, and what is not

- **Proposed (unverified):** the reformulation chain; Theorems 4.1 and 4.3 and [pcc:unverified]
  Proposition 4.2 with written proofs (4.1 and 4.2 elementary; 4.3 rests on the cited CM main
  theorem and Chebotarev), none checked by others; Conjecture 8.1; the experiment
  protocol `SPEC.md` (five deterministic Rust experiments: torsion-lift verification,
  digit-coordinate statistics, near-pair distinguisher, Pollard rho baseline,
  embedding-degree survey).
- **Not claimed:** any speed-up, any measured number, any novelty beyond "not found by
  this session" (the shared knowledge base and the lead atlas could not be queried from
  this session; see `REPORT.md` §9a), any Lean-checked statement (§9b).

## 3. Disposition and next step

Disposition: **no attack route found by this session; the p-adic-homomorphism and
cross-prime routes are closed by one-line written arguments (unchecked by others); case (ii) of
the spectral trichotomy and Conjecture 8.1 are open.** The next discriminating step is cheap and is written down:
implement `SPEC.md` under the repository's Rust-first rule (`suite/src/cryptanalysis/`
or a standalone crate), run E2 and E3 on one `n ≈ 2^20` CM-generated `j = 0` curve with
seed 1, and compare the χ², autocorrelation and mutual-information statistics against
the shuffled baseline. Outcome rules: all statistics within noise ⇒ record 8.1 as
empirically supported at that size and route to a proof attempt (exponential sums
over the thin `Z/n ⊂ E(Z/p²)`); a statistic many standard deviations out that
replicates under a second seed and a second curve ⇒ a non-generic correlation, which
would be a new lead and would reopen this record. The owner decides whether the
proof attempt is worth a Lean/analytic-number-theory effort.

## 4. Rules compliance notes

- `docs/ACTIVE.md` line and draft PR opened first (both repositories).
- Anti-gate-inflation: no standalone `*_GATE`/`*_AUDIT`/`*_SCREEN` file; the
  parameter-side lemmas sit inside the report as part of one argument.
- Coordinate-input gate: no `PCC-*` claim is minted (no evaluator, no run).
- Name the obstruction: `problems/padic-cm-spectral-inversion-wall.md` records the
  spectral wall and the blocked experiment.
- Visual report: `figures/reformulation.svg`, `REPORT.pdf` built by `build_pdf.sh`.
- Knowledge base first: not satisfiable from this session; recorded in §9a.
- Resume checkpoint, benchmark record, seeds: not applicable (no run).

## 5. Review log

- 2026-12-22, tier-1 screen (Gemini): three low findings on `SPEC.md` and the problems index;
  the two valid ones are fixed in revision 2, the third answered on the PR.
- 2026-12-22, tier-2 reviews (Claude, Gemini 4, Codex): two findings accepted as errors and
  fixed in revision 2 (Proposition 4.2 had the canonical-lift splitting backwards; Proposition
  6.2(ii) conflated multiplicative characters of `G` with additive characters of `E(F_p)`);
  the density approximation in the diagram and problem record replaced by the exact count;
  `SPEC.md` inconsistencies (E2 precision, projective equality over `Z/p^m`, identity point in
  E3) fixed; "Witt coordinates" relabelled p-adic digit coordinates, with the relation to the
  true Witt components stated (and `f_x` identified as `12·w_1/x_0`); the sign convention in
  Theorem 6.1's `𝔞`-factor made explicit; the conductor-coprimality hypothesis in Theorem 5.1's
  proof made explicit (choose the lift `b̃` coprime to `n`); Conjecture 8.1 given its domain and
  the implication direction (exponential sums ⇒ discrepancy) corrected; step-2 cost formula
  refined; the diagram redrawn without text overflow and with a legend that no longer calls
  5.1/6.1 elementary; proof labels downgraded to "written, unchecked"; disposition reworded; a
  model identifier removed from the report header; `build_pdf.sh` now records source hashes in
  `README.md` so the PDF's provenance is checkable. The suggestion to call the result
  "no route found by this session" was adopted.
