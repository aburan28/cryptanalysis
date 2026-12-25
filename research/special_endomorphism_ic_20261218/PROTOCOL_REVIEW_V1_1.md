# Independent review — SEF-IC/v1.1

## Verdict

**Not yet acceptable for promotion to `PROTOCOL.md`.** v1.1 correctly resolves the major algebraic, accounting, secrecy, certificate, and most statistical issues from the previous review. In particular, its replacement of the B pair count by **N²/2** is correct, and the previous review's `(N²+N)/2` was wrong for the protocol's actual entries, which are x-values of signed sums rather than point-level pair-orbit entries.

Three blocking integration problems remain: the exact-size π-closed `RndC` construction is not always possible, the censoring rule assigns an unjustified W lower bound to memory/wall censoring, and H_D2 specifies a band inconsistent with the general `G=` definition. Several smaller reproducibility clarifications should be made in the same revision. No `PROTOCOL.md` should be created until these are fixed.

## 1. B pair entries: v1.1 is correct; the earlier review is superseded

NF has, for each unordered pair of distinct x classes, the two x-values

```
x(P_i+P_j), x(P_i-P_j),
```

and, for each class, `x([2]P_i)`. Hence there are `2*N(N-1)/2+N=N²` entries.

Under ι, write `T=P_i+εP_j`. Then

```
ι(T) = ιP_i+ειP_j.
```

For an antipodal class pair `P_j=ιP_i`, this becomes, up to the global sign already invisible in an x-value,

```
ι(P_i+εP_j) = (1+εμ)P_i
             = ±(1-εμ)P_i   (using μ²=-1 and global negation as appropriate),
```

so ι exchanges the two signed-sum x-values. It does **not** fix either entry. More generally, an entry fixed at the level of x satisfies

```
x(ιT)=-x(T)=x(T) ⇒ x(T)=0.
```

Then T is 2-torsion; because T∈G and n>3 is prime, T=O, which has no affine x-entry and is not in the table. The diagonal action on all N² x-valued entries is therefore free, giving exactly

```
N²/2 entries,       NF/OI table ratio = 2.
```

The antipodal signed sums still yield valid one-unknown rows `(1±μ)e_i`; they are non-fixed entries paired by ι. Doublings are likewise paired, `x(2ιP_i)=-x(2P_i)`.

The worked F₁₃ check is consistent with this derivation. Consequently:

- v1.1 §0 item 7 and §4 B/OI are correct.
- H_B2 `G!(2)` is correct.
- `PROTOCOL_REVIEW.md` §“Pair-table counts for A and B” must not be used as the table-entry convention; it incorrectly treated antipodal entries as fixed.

No further change to the B count is needed.

## 2. Corrections verified as acceptable

### Algebra and formulas

- The j=1728 identities are now correct: `x(-P)=x(P)`, `x(ιP)=-x(P)`, generic x-orbit `{x,-x}`, and full orbit size four. The required Rust rename/proof correction is explicit.
- The j=0 S3 weight-one semi-invariance and both transport formulas remain correct.
- The F_p³ construction, N3 formula, N3/N1 quotient, eigenvalue equation, stable/fixed lines, and structural Fix rank-zero argument remain correct. The new explicit gcd assertion is appropriate.
- Excluding x=0 and restricting prime-field bases to G remove the exceptional-orbit and cofactor-yield ambiguities.

### C Burnside formula

v1.1 now uses the right fixed-point quantity. For an entry represented by `T=P_i+εP_j` or `[2]P_i`, its x-value is π-fixed exactly when `x(T)∈F_p`. By the odd-degree extension fact, this is equivalent to `T∈E(F_p)`. If `f_C` is the number of fixed **entries**, Burnside gives

```
(N_orb² + 2 f_C)/3.
```

This is correct. It is not `f_C²`: the earlier `f²` formula counted fixed base classes under a different fixed-entry analysis and is not applicable after x=0 is excluded and `f_C` is defined directly on entries. A fixed entry has `[h]T=O`, hence the valid row `e_i±e_j=0`. Recomputing `f_C` in the verifier is the right deterministic certificate. H_C2 is correct as stated.

The scale estimate `f_C≈N_orb²/n≈1/4` is reasonable as an unverified expectation and is not used as an exact count.

### Null constructions and order certification

- A-unavailable: prime n, `p=6n-1`, gives p≡2 mod 3 and `#E=p+1=6n` for nonsingular j=0 supersingular curves. h=6 is consistent.
- B-null: `p=4n-1`, a≠0 and −a nonsquare gives p≡3 mod 4, `#E=4n`, and h=4 is consistent.
- Deduplicated candidates, noninfinity P0/P, `[n]P=O`, primality, and the unique Hasse-interval multiple argument when `n>4√p` repair the previous random-point order test.
- Excluding S0 from N_B is appropriate because the null cofactor-membership costs differ, while S1–S3 operation-count comparisons remain meaningful.

### Costs and arithmetic accounting

- Affine doubling is correctly changed to `1I+2M+2S`.
- S3 coefficient generation and full evaluation are correctly separated, with `3M+2S`/`2M+2S` and `5M+3S`/`4M+3S` respectively.
- The old `semaev_s4` counts are correctly identified as oracle counts, while the lower S4 numbers are explicitly frozen targets for a new branch-free SLP rather than claims about existing code. Requiring agreement on 10⁴ deterministic stream inputs and keeping S4 off the cost path is acceptable for a pre-implementation protocol.
- Counting Tonelli–Shanks and Legendre internals in M/S removes the previous omitted-square-root cost. R and QR are call counters, so omitting a separate W square-root term now correctly avoids double counting.
- Canonical B representation is correctly reduced to negation and comparison.
- The step-weight arithmetic is consistent: `60I+2M+1S+2·probe` gives NF step W=64.8; adding A canonical 2M and two extra probes gives 70.8; adding B two probes and one negation gives 66.9. These support the approximate H_A1W/H_B1W predictions.

### Certificates and compatibility

The compatibility classes now contain only arms sharing `B_orb`; NF, random-small-base controls, and every C arm correctly receive per-arm certificates. Exact folded-log equality, common rank only inside a class, and quarantine without redrawing resolve the earlier endpoint defect.

### Secrecy and RNG

Removing SplitMix64 from protocol code paths, using one BLAKE3/ChaCha20 manifest, logging actual draws/bytes, and removing planted scalars from the public master are correct. The separate 256-bit OS-generated `K_plant`, restricted process access, 256-bit blinds, commitments, output-root freeze, and subsequent reveal provide the required sealing property.

### Gates and multiplicity

- `G≥`, `G≤`, and exact `G!` have the correct directions. H_A5 and H_D1o now use valid upper-sided gates.
- The paired-SD power formula correctly removes the factor 2.
- Numeric negative and surprise-positive E thresholds resolve the former untestable `≪1` criterion.
- Deterministic gates are properly separated from t intervals, and Holm adjustment is at least explicitly scoped to statistical gates within each panel.

## 3. Remaining blockers

### B1. `RndC` cannot generally have exact size `|B_raw|`

§4 defines `RndC` as a π-closed subset of `K*∖F_p` of size `|B_raw|`. Every π orbit in `K*∖F_p` has size 3, so every such subset has size divisible by 3. But `N_raw=|B_raw|` is the number of valid nonzero x-values on the unrelated raw line and has no divisibility-by-3 guarantee.

Thus the arm is literally impossible on most instances, and H_C4/N_C2 cannot be executed as frozen.

**Exact correction:** the cleanest correction that preserves full-line Raw and equal-size controls is to add `3|N_raw` to the C-inst and C-nosub acceptance conditions; instance search is uncharged and deterministic. Then sample exactly `N_raw/3` π-orbits for RndC. Alternatively, freeze `N_RndC=3⌊N_raw/3⌋` and rewrite every affected prediction/gate for unequal sizes, but merely saying “approximately the same size” is insufficient for the current exact construction.

### B2. Memory/wall censoring does not imply `W≥2³⁶`

§6 says exceeding any of W, memory, or wall caps gives censoring “with W≥cap known.” This is true only for exceeding the W cap. A run can exceed 2 GiB or 30 minutes with W well below `2³⁶`. Substituting `2³⁶` for such an arm is not conservative and can invalidate either a support or a kill decision.

**Exact correction:** distinguish censor reasons:

- W-cap censoring supplies `W_arm>2³⁶`.
- Memory/wall censoring supplies only `W_arm≥W_observed_at_stop` (if the counter is available); otherwise it supplies no numeric W bound and the replicate is undefined for W-ratio decisions.
- Use the corresponding actual lower bound in a ratio only when its direction is conservative for that decision. Do not automatically substitute the W cap.

The existing 90% defined-or-conservative rule can remain after this correction.

### B3. H_D2's ±5% band conflicts with `G=`

The general `G=(v)` band is `[0.91v,1.10v]`. H_D2 says `G=(2.0), band ±5%`, which would instead be `[1.90,2.10]`. Both cannot be frozen simultaneously.

**Exact correction:** define an explicit parameterized band, for example

```
G=(v,η): equivalence iff CI ⊂ [(1-η)v,(1+η)v],
```

use `G=(2.0,0.05)` for GLV doublings, and use the stated default η/band explicitly for all other equivalence gates. Apply the same band to its fail/inconclusive cases.

## 4. Required integration clarifications (not new algebraic objections)

1. **Freeze predictions before the pilot.** §5 says W predictions are fixed before the pilot, but §10 step 2 says to freeze predictions derived from certified constants after the pilot. Compute/certify constants and freeze every prediction before seeing pilot outcomes; the pilot should estimate only σ and R. Otherwise confirmatory gates can be tuned to pilot data.
2. **Specify pilot holdouts.** §10 seals planted targets only after the pilot, while the pilot otherwise appears to run the six-holdout protocol. State that the pilot uses only the four natural targets, or use a separate pilot-only planting key and disclose it after the pilot. Full-run planted targets must remain sealed until full-run output freeze.
3. **Specify byte encodings.** For cross-implementation replay, define ChaCha20 stream-byte to u64 conversion (for example little-endian chunks), fixed-width encoding of `s_j` in `BLAKE3(s_j‖ρ_j)`, and the 32-byte encoding of `ρ_j`. The secrecy design is sound, but concatenation without canonical encodings is not a complete replay specification.
4. **Define Holm decisions.** State that Holm is applied separately to the family of support p-values and the family of kill p-values within each panel, with unadjusted intervals also reported. Merely saying that a headline claim “applies Holm–Bonferroni” does not define how the CI rules become adjusted decisions.
5. **Break-even edge case.** Report “no finite positive K* under the estimated costs” when `W_rho,per-target−W_IC,per-target≤0`; do not emit a zero/negative break-even target count.
6. **Implementation scope remains large.** §0 and §10 accurately acknowledge that the existing Rust module does not implement the panel. Before any pilot, the implementation must include F_p³ arithmetic, counted QR/sqrt internals, the specified RNG, table builders with f_B/f_C certificates, relation/descent/LA/rho/GLV stages, secret planting/reveal, and independent verification. The current file alone cannot satisfy H_D3 or any panel gate.

## 5. Promotion condition

A v1.2 containing B1–B3 and the integration clarifications above can be accepted without changing the central algebraic predictions. In particular, preserve **B table entries `N²/2`**, **C table entries `(N_orb²+2f_C)/3`**, the new cost accounting, and the secret-planting design.

## 6. v1.2 final acceptance

**Accepted. No remaining mathematical blockers found.** `PROTOCOL.md` applies B1 by requiring `3|N_raw` for both C constructions; B2 by separating W-cap bounds from memory/wall bounds; and B3 by defining and using `G=(v,η)`. It also applies all requested integration clarifications: predictions are frozen before pilot outcomes, pilot planting uses a separate disclosed key, byte encodings and Holm families are specified, the nonpositive-denominator K* case is handled, implementation remains an explicit prerequisite, and the seed context is consistently renamed `experiment-seeds/v1.2`. The accepted B and C table formulas remain `N²/2` and `(N_orb²+2f_C)/3`, respectively. This is approval of the frozen pre-implementation protocol, not empirical validation of its predictions or implementation.
