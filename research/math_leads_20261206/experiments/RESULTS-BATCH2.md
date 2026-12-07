# math_leads_20261206 — batch 2 results

Exploratory runs of `BATCH2-EXPERIMENTS.md` (Sage/PARI, single runs, public
synthetic parameters, no speed claim). Verdicts use each lead's own gate.
All claims are unverified assertions [pcc:unverified].

| # | Verdict | What was measured |
|---|---------|-------------------|
| X1 | **SUPPORT** | x³−3x+21 is irreducible mod p: E[2](F_p) is trivial, as the summation-geometry lead required. |
| X2 | **SUPPORT (headline)** | Φ₃(j(E), X) has **4 roots in F_p**: End(E) is the maximal order O_K, not merely Z[π]. The full class group Cl(O_K) — order 11596, cyclic (X3) — acts on E by isogenies. Every Hecke-orbit / isogeny-expander lead inherits a genuinely larger structure than batch 1 assumed. |
| X3 | **SUPPORT** | h(O_K) = 11596 (cyclic), h(Z[π]) = 23192 = 2·h(O_K), exactly the conductor-3 class-number formula with (D_K/3) = 1. The E3 discrepancy is resolved: characters exist over the maximal order; the Hecke-FFT obstruction is only that the exponent 11596 ∤ n−1. |
| X4 | **KILL** | The circle-angle law: over 2000 triples (P, Q, P+Q), θ(x(P+Q)) equals neither θ(x(P))⊕θ(x(Q)) nor the sum (0 hits each; the Cayley torus angle of the x-coordinate has no first-order dependence on the individual angles). |
| X5 | **KILL** | The S₁₁ torus membership test (x+i)^{2^12} = (x²+1)^{2^11} selects {x : κ(x)^{2^11} = 1}, density ≈ 2⁻²⁰ (0/20000 observed, consistent): three orders of magnitude sparser than the 1.1e-3 pair-sum baseline. |
| X6 | **KILL** | The mod-p² Hensel-lift cocycle is not additive: median \|c(P)+c(Q)−c(P+Q)\| = 5.57e8 ≈ p/4 (the uniform expectation), near-additive fraction 1/300 ≈ uniform. No first-order steering signal. |
| X7 | **RECORDED** | The surrogate p' = 10007 is supersingular for y² = x³−3x+21 (a_{p'} = 0, #E = 10008 = 2³·3²·139): it fails as an ordinary analogue and a different p' is needed. Its B'=24 pair-sum coverage (0.003 vs 0.030 random) is 10× below random — x-coordinate clustering, worth a note. |
| X8 | **KILL** | The cyclic [31,21] code set (as a subset of F_p via binary digits) has additive closure rate 1.25e-4 vs the 9.8e-4 random-set baseline: binary-linear structure is anti-structured under F_p addition (carries destroy it). The code-defined base is additively sparser than random. |

## Batch-2 net effect

- End(E) = O_K maximal (X2+X3) is the batch's structural finding: the
  isogeny/Hecke family of leads should be re-priced against Cl(O_K) (11596
  cyclic) acting on E, and the E3 character-FFT route needs only a degree-2·223
  extension, not a new mechanism.
- Four representation/smoothness leads killed on their gates (X4, X5, X6,
  X8); one surrogate invalidated (X7).
- The six batch-1 kills and these four bring the index to 43 alive leads, of
  which the priority queue in BATCH2-PLAN.md orders the next runs.

Raw logs: `results-b2/X*.log`. Scripts: `batch2/X*.sage`.
