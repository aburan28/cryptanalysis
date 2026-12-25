# MG source review

## Scope and decision

Reviewed `MYTHOS_REPORT.md` against `prompts/COMMON.md`, `prompts/MG.md`, and both files in `source_packs/`. This review ran no experiments, performed no new literature search, and creates no PCC claim.

| Card | Verdict | Permissible disposition |
|---|---|---|
| M1 affine-hashed rho partitions | **Reject as a new mechanism** | Existing Pollard/Teske walk with a coordinate hash; negative constant factor and no proved path-level improvement. Optional isolated pairwise-label lemma only. |
| M2 Fourier–Weil Waring covering | **Retain with mathematical corrections** | Rigorous spectral bound and exact toy certification after fixing the cofactor exponent and cost conclusions. |
| M3 metric-leakage model | **Major revision required** | Preserve only the explicitly proved bias/TV subresults; the optimized lower bound and real-coordinate conclusion are not established as written. |

No card is an endorsed arbitrary-target coordinate attack. M2 is a supercritical decomposition-coverage theorem with dominated algorithmic cost. M3 is restricted-model proof work. M1 is exactly the kind of repackaged walk that the source pack says not to present as new metric geometry.

## Cross-cutting source findings

1. The prior-art pack's MG section explicitly rejects arbitrary coordinate norms, nearest-point language without a gap bound, and “calling Pollard walks metric geometry” (lines 104–119). M1 therefore needs a genuinely new proved walk theorem to survive; its current pairwise-independence observation is not enough. [pcc:unverified]
2. Existing atlas records cover decomposition-probability audits, generic/rho controls, and generic-oracle bounds. M2 belongs under `LEAD-ICE-decomposition-probability-audit`; M3 under the existing generic-oracle family. Neither justifies a new Semaev/PKM/Coppersmith lead.
3. The source pack records December 2026 coordinate/tensor/counting claims. Assertions that rho is simply “the comparator” or that no competitive IC exists must be dated and scoped to validated practical/older prime-field routes, not used as a current universal literature statement.
4. All Weil-based conclusions need exact exceptional-case hypotheses: nonconstant rational functions, poles, character cases, subgroup/cofactor dependence, and degree-dependent constants. An expected constant such as `c_W≤4` is not a theorem and cannot enter a frozen support gate.

## M1 — reject duplicate/dominated walk structure

The construction is van Oorschot–Wiener/Teske rho with `r`-adding steps, negation-map handling, distinguished points, and a different partition/hash. Changing `x mod k` to an affine coordinate hash supplies no new relation, target descent, or asymptotic mechanism. The report itself charges roughly 15% extra wall time and predicts no speed advantage.

The pairwise-label statement F1 is a valid elementary observation for distinct `±` classes: `(a,b) ↦ (ax(U)+b, ax(V)+b)` is bijective when the lifted `x` values differ. Binning gives only near-uniformity when `k∤p`, which the report acknowledges. This does not prove mixing or collision time for an adaptive rho trajectory. [pcc:unverified]

F2 is not established by the displayed sketch. In particular, the claimed average Diophantine bound on the character-sum multiplier needs a precise theorem with dependence on `N`, `k`, `r`, and exceptional step sets. Even a proved box-discrepancy estimate would not imply the required path-level collision theorem for length-`√r` adaptive walks. The report identifies this gap but still overstates the card as advancing rigorous collision analysis. [pcc:unverified]

**Disposition:** do not carry M1 forward as a mechanism or a new experiment program. At most retain F1 as a small lemma in walk-analysis notes. The proposed 64-core-hour A/B/C comparison would measure known rho variants, is dominated by the matched cheaper baseline, and cannot discharge the missing adaptive-path lemma. Its null result is not evidence of equivalent asymptotic collision times.

## M2 — retain the spectral certificate after correction

### Correct core

For a finite abelian group of prime order `r`, Fourier inversion gives

`R_m(Q) = r^−1 Σ_χ Ŝ(χ)^m χ̄(Q)`,

and Parseval gives

`|R_m(Q)−|S|^m/r| ≤ Δ^(m−2)|S|`.

This is a valid all-target statement. Positivity follows when `|S|^(m−1)/r > Δ^(m−2)`. For `χ≠1`, the zero-frequency interval-completion term vanishes because `Σ_{R∈G}χ(R)=0`; the remaining additive-character terms can be bounded using the assumed mixed Weil estimate. Exact FFT enumeration on toy prime-order curves is a sound independent certificate of `R_m`, occupancy, and the spectrum.

This advances decomposition auditing with a uniform rigorous supercritical bound. It does not find a decomposition, recover a scalar, or improve target descent. [pcc:unverified]

### Critical algebra error: the cofactor exponent is reversed

Let `h=#E(F_p)/r`, so `r≈p/h`, `|S_B|≈Br/p≈B/h`, and `Δ_W≈√p log p`. Ignoring constants, positivity requires

`(Br/p)^(m−1)/r > (√p log p)^(m−2)`.

Solving for `B` gives

`B^(m−1) > p^(m/2) h^(−m) (log p)^(m−2)`,

hence the threshold scales as

`B_m ∼ p^(m/(2(m−1))) · h^(−m/(m−1)) · (log p)^((m−2)/(m−1))`,

not with the positive power `h^((m−2)/(m−1))` printed in the report. The limit is `√p·log p/h`, not `h√p·log p`.

Consequently the subsequent claim `|S_B|≥√p/h` and the universal linear-algebra domination argument must also be recomputed using the corrected threshold and explicit assumptions on `h`. Do not quote the current exponent or the derived cost inequality.

### Other required corrections

- Keep the theorem conditional only on the cited, precisely stated Weil bound; do not make positivity additionally depend on the speculative random-spectrum hypothesis H2b.
- The support gate `Δ_B∈[0.5,3]√(|S_B|log r)` is a gate for H2b, not for T1. It must not be used to accept the Weil-based theorem. Exact `min_Q R_m(Q)>0` above a corrected, constant-explicit threshold is the relevant certificate.
- For small `B`, random-subset fluctuations and lower spectral bounds need computed null distributions; a fixed factor-`0.5` floor is not generally justified.
- Distinguish ordered representations `R_m` from nondegenerate unordered decompositions. Positive ordered coverage does not by itself give useful Semaev relations or a `1/m!` law.
- The statement “every rigorous claim below the barrier must come from non-spectral tools” is too broad. It should say that **this particular Parseval/Weil estimate** is vacuous there; other spectral or non-spectral arguments are not ruled out.

### Experiment/kill-gate assessment

The exact toy spectra, all-target minima, random-matched subsets, and structured AP sensitivity control are appropriate. A failure above the corrected theorem threshold first triggers checking constants, hypotheses, and implementation; it is not automatically a mathematical counterexample unless all theorem assumptions are certified. Any subthreshold excess over a random model is only an audit signal, not an attack lead without a separately costed arbitrary-target coordinate mechanism.

## M3 — preserve subresults, reject the current unconditional conclusion

### What is potentially sound

The report usefully separates the cyclic group metric from the archimedean coordinate metric and restricts tests to explicit coordinate boxes. A two-coordinate mixed Weil bound can, after precise hypotheses, bound joint proximity bias for small fixed multipliers. In the artificial model with independent leakage coins, a total-variation hybrid naturally accumulates a term proportional to `β` times the number of queried close pairs.

These are legitimate restricted proof obligations. The model must nevertheless be described as stochastic leakage, not as equivalent to deterministic real-coordinate tests: independent coins per pair discard correlations present when the same coordinate predicate is evaluated repeatedly.

### Defects and overclaims

1. **The optimized lower bound depends on unproved H3a.** The KL/Fano statement is explicitly a target. The proved-now TV hybrid does not, by itself, supply the claimed matching interval-localization/`√ℓ` lower bound for every algorithm. Therefore the final `Θ̃(√r)` proximity-attack conclusion cannot be presented as established. [pcc:unverified]
2. **The TV display needs explicit terms.** The natural hybrid is `O(T²/r + β T²ℓ/r)` (equivalently the displayed product up to constants), with query-pair counting and success probability stated. It must not be silently upgraded to the KL bound.
3. **The real-coordinate instantiation is separate from MLG.** A bound on individual box-test bias does not prove a transcript lower bound for an adaptive deterministic adversary using many correlated tests. The report's exclusion of large multipliers, walks, large-Fourier-norm tests, and algebraic/Semaev tests is essential and makes the claimed family closure narrower than the prose suggests.
4. **The attack is dominated in the proved parameter regime.** Its optimized cost is `Õ(r^(1/4)β^(−1/2))`, which improves on `√r` only for `β≫r^(−1/2)`; the cited Weil instantiation gives no such useful bias for the covered small-multiplier regime. It is a model upper-bound calibration, not a retained attack.
5. **The grid attack needs a precise indexing proof.** Baby/giant differences cover residue classes modulo the grid spacing, with `κ=Θ(ℓ/δ)` close pairs per correct residue/window. State how windows localize the scalar and charge pair generation, `L` queries, memory, false positives, and the final interval solve. Free oracle queries do not make pair enumeration free in a real implementation.
6. **The exact-bias experiment is under-costed.** `O(r)` per `(ℓ,κ)` cannot cover a maximum over all hidden distances, offsets/multipliers, and arbitrary two-dimensional boxes unless those variables are fixed and the enumeration algorithm is specified. Eight seeded boxes are a sample, not computation of the defined maximum over `𝒯`.
7. **The synthetic positive control validates only the synthetic model.** A coordinate map explicitly built from `⌊n p/r⌋` has engineered group-proximity leakage and says nothing about actual elliptic-curve coordinates.

### Experiment/kill-gate assessment

Retain exact small-curve measurements only as tests of explicitly fixed box statistics, with full enumeration costs and confidence intervals. A real-coordinate advantage in one prototype would not by itself falsify a correctly scoped theorem unless every model hypothesis is met; conversely, matching BSGS on sampled tests does not support the maximum-over-tests bound. The synthetic attack check may validate the grid analysis after its indexing and query costs are repaired.

## Final MG recommendation

Reject M1. Advance M2 only after replacing the cofactor-dependent threshold and rederiving its domination/cost paragraph; its exact all-target Fourier certificate is the lane's strongest retained item. Reduce M3 to clearly labelled restricted bias/TV lemmas until a complete KL/Fano or equivalent transcript proof exists. Do not adopt the proximity attack, do not claim an unconditional real-curve lower bound, and do not create duplicate walk, summation, PKM, or Coppersmith work.
