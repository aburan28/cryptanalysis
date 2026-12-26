# Source review — batch ag7

## Scope and verdict

Reviewed `MYTHOS_REPORT.md` against `prompts/AG_COMMON.md` and the three supplied source packs. This is a source-limited mathematical review, not independent verification of the cited papers. No experiments were run and no proof-carrying claims are made.

All nine assigned IDs occur exactly once below, in the required order. Coverage and exact titles agree with the arXiv source pack.

| Card | arXiv ID | Exact title | Review disposition |
|---|---|---|---|
| 55 | 2612.24020 | Analysis of Diagonal Anomaly and Heuristic Construction of Genus $2$ Degree $1$ Virtual Structure Constants of Projective Hypersurfaces | Keep a narrow no-go for the supplied invariants; remove universal nonexistence language. |
| 56 | 2612.24173 | Positivity of Schubert Structure Constants in $QK_T(G/B)$ | Keep a narrow no-go; the flag-variety constants supply no target-dependent map. |
| 57 | 2612.25107 | Global log canonical thresholds and basepoint-freeness thresholds on abelian varieties | No-go for the proposed bridge, but correct the higher-genus cost statement and scope claims. |
| 58 | 2004.04279 | Trace theories, Bokstedt periodicity and Bott periodicity | Real proof-only structure; the claimed algorithmic exclusion is too broad. |
| 59 | 2507.05374 | $p$-adic Fourier theory in families | Keep the $p$-power-torsion scope no-go; do not generalize it to every $\ell$-adic construction. |
| 60 | 2509.17929 | Questions d'injectivité cohomologique sur les sous-groupes de Bruhat-Tits | Kummer/Tate comparison is useful scope structure; remove the blanket isogeny-difficulty assertion. |
| 61 | 2512.12979 | Higher differentiation via higher formal groupoids | Narrow no-go for this lift/logarithm construction; dominated as a new direction by standard SSSA scope. |
| 62 | 2604.01316 | Non-vanishing for quartic Hecke $L$-functions and ranks of elliptic curves | Narrow no-go; rigidity is valid, but the rank-zero inference about selected lifts is not. |
| 63 | 2606.13246 | A $q$-analogue of the rational normal curve and linearized Reed-Solomon codes | **Conditional survivor, proof/structure only.** Repair the theorem before retaining the gate or any complexity consequence. |

## Cross-report corrections

1. **The baseline is outdated as a literature summary.** The report's absolute statement that no prime-field index calculus beats rho conflicts with the prior-art pack's December 2026 section. The safe statement is that no general, deployed-size practical sub-rho attack is established; recent tensor/counting/theta claims must be named as recent, conditional, incompletely reviewed, and carrying their stated crossovers and unaudited premises. Rho remains the required same-target practical reference. [pcc:unverified]
2. **A no-go must be construction-specific.** Abstract-only review does not support phrases such as “does not exist in the literature,” “the only algorithm is rho,” or “impossible” for broad mathematical families. The justified conclusion is that the paper ingredient, as extracted, does not supply the required coordinate-computable target-dependent mechanism.
3. **Shoup's bound is not an obstruction to coordinate methods.** Several arguments correctly note this distinction, but later impossibility prose occasionally treats a missing homomorphism as a universal lower-bound proof. Those are different statements.
4. **Duplicates and dominated branches.** Cards 59 and 61 are both standard anomalous-only $p$-adic scope closures; card 61 also dominates batch ag8's formal-group card. Card 57 is dominated by existing higher-genus/PDP assessments, and card 62 by Xedni plus known CM/automorphism speedups. Only card 63 presents a potentially reusable new structure gate.

## Card-specific mathematical review

### Cards 55–57

- **55:** Deformation invariance supports constancy of the particular GW/virtual structure constants in their original family. It does not rule out equivariant, twisted, local, or point-dependent invariants. The no-go is valid for the residue constants supplied by the abstract, not for every possible arithmetic GW construction.
- **56:** The positivity theorem concerns fixed flag-variety structure constants, not $(E,P,Q)$. The character argument explains why an easily evaluated faithful character would already solve the DLP, but “no such theory exists” and the characteristic-$p$ vanishing discussion go beyond what the supplied abstract establishes. No survivor.
- **57:** The displayed higher-genus assertion $\widetilde O(p^{2-2/g})\ge p^{4/3}$ requires an explicit genus range such as fixed $g\ge3$; it is false as written for genus 2. The lct/basepoint-freeness theorem does not yield a degree-of-regularity bound for a box-constrained PDP system. Keep only that missing-bridge conclusion and the existing higher-genus/PDP dedup.

### Cards 58–62

- **58:** The invertible-ideal/HKR route is genuine mathematical structure and is the report's best secondary proof-only item. However, constancy of numerical invariants does not imply that the only way to compare ideal classes is exhaustive search or rho; ideal-class/index-calculus representations are not excluded by that argument. The THH-with-coefficients formula and the Witt/crystalline analogue need exact hypotheses and sources. Advance, if at all, as a tightly stated constancy lemma, not an ECDLP impossibility theorem. [pcc:unverified]
- **59:** The $p$-divisible group sees only the $p$-primary part of the rational group, and the anomalous case is already covered by SSSA. That is a sound scope obstruction for the proposed transform. It does not prove that every $\ell$-adic Fourier, pairing, or cohomological construction is trivial. The random-curve embedding-degree statement is distributional, not a guarantee for an arbitrary input curve.
- **60:** The Kummer-coinvariant/Tate-pairing comparison is useful and worth a precise literature/proof check. The statement “isogeny walks do not change DLP difficulty (Jao–Miller–Venkatesan)” is overbroad: isogeny transfer can change difficulty in special settings, and any route must instead be judged by explicit maps, subgroup transport, reverse transport, and charged costs. No new survivor beyond the standard pairing scope lemma.
- **61:** The lift-dependence calculation supports a no-go for the displayed $\log(n\widetilde P)$ construction. “Iff” and “an $\ell$-adic logarithm … does not exist” must be restricted to that construction; pairings and other $\ell$-adic objects are separate. This is standard anomalous-curve scope, not a new attack lead.
- **62:** The two-point rigidity identity and small-exponent descent obstruction are valid. A positive proportion of rank-zero twists does **not**, without a congruence-family and lift-selection argument, show that a proposed two-point lift fails with the claimed probability or strengthen JKSST quantitatively. Keep the special-family rigidity no-go and known CM speedup; drop the broader lifting inference.

### Card 63 — conditional survivor

The combinatorial-Nullstellensatz/resultant idea is real structure, but the theorem is not yet sound as written.

- The proof's $R=O$ substitution $R'=R-2P_m$ need not give a root of $S_{m+1}$: it generally requires the doubled point $2P_m$, which a single signed summand cannot represent. A repair should choose a nonzero signed sum from the full set $\{\sum_i\epsilon_iP_i\}$ and use its negative; exclusion of 2-torsion ensures that not every signed sum vanishes. [pcc:unverified]
- Irreducibility, primitivity, the leading-coefficient degree bound, and the exact resultant degree inequality must be hypotheses or proved. Characteristic-specific failures cannot be hidden inside a citation to Semaev.
- The theorem concerns hypersurfaces vanishing on the **unspecialized relation set**. The report correctly admits that it does not bound the degree of regularity of the target-specialized system. Consequently, the subsequent XL column-count and end-to-end “above rho for every $m$” prose is an extrapolation, not a consequence, and should not be retained as a theorem.
- The proposed rank statistic is a sampling diagnostic, not a certificate of ideal membership. Rank saturation at $T$ and $2T$ does not prove vanishing on the full relation set. A positive-control hit rate also does not certify absence of extra hypersurfaces.
- The worthwhile deliverable is therefore a repaired low-degree relation-ideal theorem and, separately, a falsifiable Hilbert-structure diagnostic. It is **not yet an attack mechanism or an end-to-end lower bound**.

## Independent structure-first priority

1. **Card 63:** repair and independently check the signed-sum/resultant theorem first. Retain only its exact unspecialized scope. A later diagnostic is justified only if its controls can distinguish extra structured relations from sampling error. Kill this survivor if the theorem cannot be repaired with explicit hypotheses or if its only valid statement restates the already-known summation-polynomial/box ideal.
2. **Card 58:** optional, strictly proof-only HKR/THH constancy lemma with sourced hypotheses. Do not attach an “only rho” conclusion.
3. **Card 60:** optional literature/proof cleanup of the Kummer–Tate identification. This is standard scope infrastructure, below the preceding items and not a new lead.

All other cards should remain closed for the supplied mechanisms, with no independent experimental replay.

## Mandatory gate before any survivor becomes an ECDLP proposal

Any future attack claim derived from card 63 must use fresh arbitrary targets supplied only by affine coordinates, never known-scalar selection inside the evaluated algorithm. It must recover and independently verify every scalar on the same public target as a strong rho reference, with target generation outside both timed intervals.

Pre-register and charge factor-base setup, reusable precomputation, query generation, all failed/timed-out decompositions, relation checks, matrix construction, final linear algebra, target descent, scalar verification, and peak memory. Separate one-target online time from cold setup. Compare against matched same-target rho and the best applicable IC reference; describe recent asymptotic claims with their audit status rather than pretending they do not exist.

Controls must include frozen paired public inputs, matched random factor bases, planted decompositions used only as correctness controls, the degree-$N$ box polynomials as positive controls, and independent replay of every reported relation/scalar. Sampled rank data are not proof certificates. Kill the attack direction on failure to recover arbitrary targets, missing phase costs, lack of full-rank relation recovery, or no end-to-end advantage under the frozen comparison; a stage-rank difference alone is not survival.
