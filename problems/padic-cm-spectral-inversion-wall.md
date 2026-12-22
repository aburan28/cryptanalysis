# p-adic / CM spectral reformulation of the prime-field ECDLP: inversion needs conductor-𝔫 p-adic L-values or a multiplicative character of the unknown scalar

- **Status:** `open` [pcc:unverified]
- **Kind:** proved obstruction (written, unformalized) for the p-adic-homomorphism route; proof gap (informal trichotomy) for the spectral route; assistance restriction and access/tool limit for the planned experiment and the knowledge-base check
- **Affected work:** `ecdlp-ideas/padic-cm-spectral-ecdlp-20261222/` (REPORT.md §4–§8, SPEC.md), isogeny-labs/cryptanalysis PR #3291, isogeny-labs/crypto PR #8785
- **Next action owner:** unassigned (owner decides whether Conjecture 8.1 merits an experiment and a proof attempt)
- **Last updated:** 2026-12-22 (revision 2)

## Problem

We cannot turn the exact reformulation of the ECDLP on `E(F_p)` (`n = #E(F_p)` prime,
`n ≠ p`, embedding degree `e = ord_n(p)` large) through canonical torsion lifts, the CM
main theorem and the p-adic Kronecker limit formula into an algorithm below `√n` group operations,
because the only step that is not polynomial, the inversion of the p-adic signal
`F(σ) = log_p Θ_𝔞(σP̂)` on the ray class group `G ≅ F_n^×/O^×` from its two samples
`F(1)` and `F(σ_k)`, needs either the full spectrum `(L_p(χ))_χ` of about `n/|O^×|`
Katz p-adic L-values of conductor dividing `𝔫 = (π−1)`, or the value `χ(k)` of a non-trivial
*multiplicative* character `χ` of `F_n^×/O^×` at the unknown scalar `k`, computed from the group
element `kP`; for the latter no method and no reduction to a known problem is given. (This is
not the MOV wall: MOV concerns additive characters of `E(F_p) ≅ (Z/n, +)`, which live over
`F_{p^e}`; an additive character value does not yield `χ(k)` without a discrete logarithm in
`μ_n`, and `χ(k)` is not governed by the embedding degree.) `[pcc:unverified]`

Instance identity: any ordinary prime-field curve with the hypotheses above; the CM
steps (§5–§7 of the report) additionally need small class number `h(O)` (the `j = 0`
family, `secp256k1`-type curves). Threat model: classical, no factor base, no use of
the factorization of `n − 1`. Original acceptance criterion: a smoothness-free
prime-field ECDLP algorithm with cost below Pollard rho.

## Evidence and uncertainty

- **Observed:** nothing measured. The planned experiments (`SPEC.md` E1–E5) were not
  run: the implementation sub-agent and the literature-check sub-agent were stopped by
  the platform's safeguards (category reported as "cryptanalysis"); the shared knowledge
  base and lead atlas were not reachable from the session (`scripts/research-kb`: no
  binary; no MCP server attached; atlas repository not attached).
- **Derived or proved (written, unformalized, `[pcc:unverified]`):**
  - Theorem 4.1: for `gcd(n, p) = 1`, every continuous homomorphism `Ẽ(Z_p) → A` into a
    torsion-free `Z_p`-module, and every homomorphism `Ẽ(Z/p^m) → B` into a `p`-group,
    vanishes on the torsion lift of `E(F_p)`. Scope: all lifts `Ẽ/Z_p`, all `m`, all
    Buium δ-characters. Proof: torsion maps to torsion.
  - Theorem 4.3 (needs the CM main theorem, cited): the residue degree of a prime `𝔮`
    of `K` in `K(Ẽ[𝔫])` is the order of `ψ(𝔮) mod 𝔫` in `F_n^×`; at `𝔭` it is 1, at
    `𝔭̄` it is `e`; primes of degree `≤ B` have density `(Σ_{d | n−1, d ≤ B} φ(d))/(n−1)`, at
    most `B²/(n−1)` and exactly `2/(n−1)` for `n = 2r+1`, `r` prime, `B < r`.
  - Proposition 4.2: `n = p ⇔ 𝔫 = 𝔭̄`, placing the anomalous attack as the degenerate
    case where Theorem 4.1's hypothesis fails; the canonical lift splits (`Z/p ⊕ Z/p`) and the
    attack needs a non-canonical lift (corrected in revision 2).
- **Suspected explanation:** Proposition 6.2 (report) is an informal trichotomy, not a
  lower bound: an inversion procedure either reconstructs the spectrum, or evaluates a
  multiplicative character of the scalar, or is generic. Case (ii) is open: nothing here shows
  that a multiplicative character of `k` is hard to compute from `kP`. A formal statement
  would need a model of "algorithms that use the Fourier structure"; none is given.
- **Missing capability:** (1) a sub-linear algorithm for Katz p-adic L-values of
  conductor `≈ 2^256` ray class characters (none known to the author); (1') any method, or any
  hardness reduction, for computing a multiplicative character of `k` from `kP`; (2) the
  experiment harness of `SPEC.md`; (3) a knowledge-base and lead-atlas check of the
  reformulation's novelty; (4) Lean statements for Lemma 3.1 and Theorem 4.1 (the group
  `E(Z/p^m)` and the formal group are believed absent from Mathlib, unverified).
- **What this evidence does not establish:** that no smoothness-free prime-field
  algorithm exists; that Conjecture 8.1 (equidistribution of p-adic digit coordinates of torsion
  lifts against the discrete log) is true or false; that the reformulation is new.

## What would unblock it

- [ ] Conjecture 8.1 tested: E2 and E3 of `SPEC.md` run on one CM-generated `j = 0`
  curve with `n ≈ 2^20`, seed 1, and a second seed and curve; χ² over 64 bins below
  82.5, lag-1 autocorrelation and Pearson correlation with `a` within `±3/√n`, mutual
  information with `a mod 4` within the shuffled baseline's spread; raw tables committed.
- [ ] Either a proof of 8.1 (exponential-sum bound over the thin subgroup
  `Z/n ⊂ Ẽ(Z/p²)`), which closes the p-adic route by theorem, or a replicated
  violation, which opens a non-generic lead and a new record.
- [ ] Knowledge-base and lead-atlas query of "torsion lift", "canonical lift discrete
  logarithm", "elliptic units discrete logarithm", "p-adic Kronecker limit formula ECDLP"
  with `source_id`s recorded, to settle the novelty question either way.

Meeting the first two conditions settles whether the canonical-lift functions carry
any discrete-log information at small scale and whether a proof is in reach; it does
not touch the spectral wall, which stays as stated. The third settles only novelty.

## Next discriminating step

- **Action or proof obligation:** implement `SPEC.md` E1–E3 as Rust under the
  Rust-first rule; run E2/E3 with seed 1 on the curve the `cm` search returns for 20 bits.
- **Inputs and controls:** curve `(p, b, n)` recorded; shuffled-`g` baseline for mutual
  information; random-`j` control group for the near-pair test; Pollard rho baseline E4
  for the cost reference.
- **Execution limits and stop condition:** CPU minutes on a laptop-class machine; stop
  after the two seeds and two curves named above.
- **Outcomes and next actions:** within noise ⇒ record "8.1 supported at 2^20", route
  to a proof attempt or park; replicated signal ⇒ new lead record, preregistered
  protocol, paired rho comparison; harness fails ⇒ fix and rerun, no inference.
- **Recheck trigger:** the experiment lands, or a knowledge-base hit shows prior work on
  canonical-lift functions and discrete logarithms.

## Resolution and history

- 2026-12-22: record created with the assessment (PR #3291). Unresolved.
- 2026-12-22, revision 2: after the tier-2 reviews on PR #3291, the title and problem statement
  corrected (multiplicative character of the scalar, not a character of `E(F_p)`), the density
  made exact, Proposition 4.2's canonical-lift statement corrected. Still unresolved; case (ii)
  added as an open question.
