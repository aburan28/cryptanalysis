# Can a p-adic / CM class-field-theoretic reformulation give a smoothness-free prime-field ECDLP algorithm?

Assessment, 2026-12-22. Claude Code, branch `research/padic-cm-spectral-ecdlp-20261222`,
isogeny-labs/cryptanalysis PR #3291 and isogeny-labs/crypto PR #8785. Assessment only:
no code, no experiment, nothing claimed as a result. `[pcc:unverified]` throughout.
Full write-up: `REPORT.md`; diagram: `figures/reformulation.svg`; PDF: `REPORT.pdf`;
unexecuted experiment specification: `SPEC.md`; obstruction record:
`problems/padic-cm-spectral-inversion-wall.md` (cryptanalysis).

## 1. Verdict in one paragraph

The question was whether a new algorithm combining several fields (arithmetic
geometry, class field theory, p-adic L-functions, harmonic analysis), with no factor
base or other smoothness assumption, could attack the ECDLP on prime-field curves. The
answer found here is a negative disposition with one open question. The ECDLP on
`E(F_p)` (prime order `n ≠ p`, large embedding degree) can be rewritten exactly as:
the unique torsion lift to `E(Z/p^m)` (Lemma 3.1); for small-CM curves, naming the
Galois element of `K(Ẽ[𝔫])/K ≅ F_n^×` that carries `P̂` to `Q̂` (Theorem 5.1); and a
hidden shift on a p-adic signal whose Fourier transform over the ray class group is a
vector of Katz p-adic L-values (Theorem 6.1, cited). Each rewriting is exact and each
step but the last is polynomial time. The last step is blocked by three statements:
every p-adic homomorphism kills the torsion lift (Theorem 4.1), the `𝔫`-torsion has
small residue degree at exactly two primes, `𝔭` where Frobenius is trivial and `𝔭̄`
where its order is the MOV embedding degree (Theorem 4.3), and inverting the spectral
form needs either `~n` L-values of conductor `𝔫` or a character of `E(F_p)`, i.e.
MOV again (Proposition 6.2, informal). The anomalous attack and MOV fall out as the two
degenerate cases of Theorem 4.3, which is the memo's most useful by-product. The
honest cost of the resulting Algorithm FC is `Θ(n)` by table or `Θ(√n)` with a
generic collision search inside the Galois group: no improvement over Pollard rho.
What survives is a family of canonical, poly-time, non-homomorphic functions on
`E(F_p)` (Witt coordinates of torsion lifts) and Conjecture 8.1 that they are
equidistributed against the discrete log; a falsification of 8.1 would be a
non-generic lever, its proof would close the p-adic route by theorem. `[pcc:unverified]`

## 2. What is proposed, and what is not

- **Proposed (unverified):** the reformulation chain; Theorems 4.1, 4.3 and [pcc:unverified]
  Proposition 4.2 with elementary written proofs; Conjecture 8.1; the experiment
  protocol `SPEC.md` (five deterministic Rust experiments: torsion-lift verification,
  Witt-coordinate statistics, near-pair distinguisher, Pollard rho baseline,
  embedding-degree survey).
- **Not claimed:** any speed-up, any measured number, any novelty beyond "not found by
  this session" (the shared knowledge base and the lead atlas could not be queried from
  this session; see `REPORT.md` §9a), any Lean-checked statement (§9b).

## 3. Disposition and next step

Disposition: **closed as an attack route by written argument; open as a mathematics
question (Conjecture 8.1).** The next discriminating step is cheap and is written down:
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
