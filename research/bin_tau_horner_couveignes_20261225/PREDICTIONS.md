# Preregistered Predictions: Wave 49D (`bin_tau_horner_couveignes_20261225`)

Frozen in Commit 1 prior to running any benchmark or census binary. All numerical references to prior literature or unverified measurements are tagged `[pcc:unverified]`.

## Panel 1A — `LEAD-ICB-tau-horner-chain` (`IDEA-20261018-f2cd4d`)

- **P1A-1 (No $m!$ advantage over symmetry breaking; exact $1/m$ lookup factor):**
  In the $(m-1)$-enumerated table-lookup model across all Koblitz cells ($n \in \{17, 19, 23\}$, $m \in \{2, 3\}$, $E_0$ and $E_1$), the cost-per-distinct-relation ratio `cost(tau_horner) / cost(symmetry_broken_lookup)` lies in `[0.42, 0.58]` for $m = 2$ (theory $1/2 = 0.50$) and `[0.27, 0.40]` for $m = 3$ (theory $1/3 \approx 0.333$), NOT $1/m! = 0.167$ at $m = 3$; and against full-$m!$ symmetry breaking, `cost(tau_horner) / cost(full_m!_SB)` lies in `[0.85, 1.15]` (theory $1.00$) `[pcc:unverified]`.
  - *Falsifier:* `cost(tau_horner) / cost(full_m!_SB) <= 0.67` at two or more Koblitz cells while failing on the ordinary-curve null.

- **P1A-2 (Not $\tau$-specific — ordinary-curve null equivalence):**
  On size-matched ordinary non-Koblitz binary curves $E_{\mathrm{ord}} / \mathbb{F}_{2^n}$ using fixed scalar multipliers $\phi = [2]$ (`ord_horner_chain`), the ratio `cost(ord_horner) / cost(ord_symmetry_broken_lookup)` matches the Koblitz ratio within $\pm 15\%$ (cross-curve ratio `ratio_koblitz / ratio_ordinary` in `[0.85, 1.15]`), confirming the saving is asymmetric-weight accounting and not a Koblitz $\tau$ effect `[pcc:unverified]`.
  - *Falsifier:* Koblitz `tau_horner` outperforms `ord_horner` by $> 1.35\times$ across matched cells after controlling for $|F|$ and $r$.

- **P1A-3 (Whole-solve gap to matched Pollard rho remains large):**
  Across all completed DLP solves ($n \in \{17, 19\}$, $m \in \{2, 3\}$), `tau_horner` whole-solve cost $S = \text{ops}/\sqrt{r}$ remains strictly above matched $\sqrt{2n}$-quotiented Koblitz Pollard rho ($S_\rho = \sqrt{\pi/(4n)}$) by $> 3$ bits (growing with $n$), with 100% of recovered discrete logs passing group replay $Q = [k]G$ `[pcc:unverified]`.

## Panel 1B — `w = 2` Frobenius-Stable Hamming Ball (`LEAD-ICB-nonlinear-frob-stable-bases`)

- **P1B-1 (Orbit-repeat penalty offsets raw yield in un-folded full solves):**
  At $n \in \{17, 19\}$ on Koblitz $E_0, E_1$, we measure exact sumset coverage $P_{\mathrm{sys}}$, Frobenius-orbit repeat rate, and full-rank solve ops for $B_{\le 2}^{\mathrm{norm}}$ vs $20$ matched random-basis balls $B_{\le 2}^{\mathrm{rand}}$.
  - Prediction: Any raw-yield gain of $B_{\le 2}^{\mathrm{norm}}$ does NOT translate into a $> 2\times$ reduction in whole-solve cost over matched random-basis balls, and when relations repeat along Frobenius orbits without an independent orbit-quotienting pipeline, the rank-per-relation efficiency of $B_{\le 2}^{\mathrm{norm}}$ degrades relative to random bases (and both remain strictly above matched $\sqrt{2n}$-rho) `[pcc:unverified]`.

## Panel 2 — Exact Exhaustive `g = 1..6` Over-$\mathbb{F}_2$ Weil-Polynomial & Honda–Tate Census

- **P2-1 (100% LMFDB completeness control for ALL $g = 1..6$):**
  Our zero-float exact Sturm + Rolle-derivative enumerator reproduces the exact unfiltered Weil $2$-polynomial counts for ALL six dimensions with `ambiguous_count == 0`:
  `g = 1: 5`, `g = 2: 35`, `g = 3: 215`, `g = 4: 1,645`, `g = 5: 14,325`, `g = 6: 164,937` `[pcc:unverified]`.
  - *Invalidation rule:* Any discrepancy from these 6 exact totals or any `ambiguous_count > 0` invalidates Panel 2.

- **P2-2 (Exact `131 | #A(F_2)` (`ECC2K-130`) and `163 | #A(F_2)` (`K-163`) hit counts for $g = 1..6$):**
  - For $131 \mid h(3)$: exact hit count is `0` for $g \in \{1, 2, 3, 4\}$, `24` for $g = 5$ (reproducing `EV-BINSTD-2d41c3` `[pcc:unverified]`), and a strictly positive exact count at $g = 6$ (resolving the `IMP-H1` impediment of `EV-FROB-a85eaf` and `EV-BINSTD-2d41c3`!).
  - For $163 \mid h(3)$: exact hit count is `0` for $g \in \{1, 2\}$, and exact counts are newly determined for $g \in \{3, 4, 5, 6\}$.

- **P2-3 (No sub-rho Couveignes–Lercier route at $g \le 6$ and `transfers_to_prime_field_fp: false`):**
  Even among surviving simple ordinary $g \in \{5, 6\}$ isogeny classes with $131 \mid \#A(\mathbb{F}_2)$, the Kummer projective embedding dimension ($2^5 - 1 = 31$ at $g=5$, $2^6 - 1 = 63$ at $g=6$) and non-linear membership equations exceed the linear subspace baseline while offering at most $\log_2(131) = 7.03$ bits of Frobenius-orbit reduction — already matched by $\sqrt{2n}$-quotiented Pollard rho — yielding no sub-rho factor base at $n = 131$ and zero transfer to prime-field $E(\mathbb{F}_p)$ `[pcc:unverified]`.

## Panel 3 — Lean 4 Formalization

- **P3-1:** `lean/BinTauHornerCouveignes.lean` builds cleanly under `leanprover/lean4:v4.34.1` with zero dependencies, `0 sorry`, standard axioms only, and $\ge 32$ proved theorems covering all four algebraic pillars.
