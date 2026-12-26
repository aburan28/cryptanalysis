# Predictions: ODD-PRIME-GHS-COVER-FLOOR-20261225

Frozen prior to implementation and measurement (`SEEDS.json` immutable after Commit 1). All empirical predictions below are `[pcc:unverified]` until measured.

## P1: Exact $\mathbb{F}_2[x]/(x^n - 1)$ Spectra & Floors ($n \in \{3, 5, 7, 11\}$)
- Allowed nontrivial cyclic-module dimensions $m$ equal divisor degrees of $x^n - 1$ over $\mathbb{F}_2$:
  - $n = 3$: $\{1, 2, 3\}$; split floor $g = 3$ at $(2, 6), (3, 5)$; `Z2` floor $3$ (`5` for $2 \bmod 4$); `odd` support $\{13, 17\}$.
  - $n = 5$: $\{1, 4, 5\}$; split floor $g = 5$ at $(4, 5)$; `Z2` floor $25$ (`33` for $2 \bmod 4$); `odd` support $\{33, 97, 129\}$.
  - $n = 7$: $\{1, 3, 4, 6, 7\}$; split floor $g = 7$ uniquely at $(3, 7)$ (`0` non-subfield covers with $g < 7$); `Z2` floor $161$ (`193` for $2 \bmod 4$); `odd` support $\{193, 577, 769\}$.
  - $n = 11$: $\{1, 10, 11\}$; split floor $g = 1793$ at $(10, 11)$ (exponential explosion from $\operatorname{ord}_{11}(2) = 10$, strictly exceeding even the loose $2^{10-1} + 1 = 513$ bound); `Z2` floor $4609$; `odd` floor $5121$.
- Non-$x$-line degree-2 torsors ($T \ne 0$, `IDEA-20261024-d84f20`) have minimum nontrivial genus $2^{n-2}(n - 2) + 1$ at $(m, r) = (n - 1, 2n)$: `3` at $n = 3$ (ties $x$-line), `25 > 5` at $n = 5$, `161 > 7` at $n = 7$, and `4609 > 1793` at $n = 11$.
- Char-2 positive control at $N = 7\ell$ ($\ell = 1, 2, 3$): exact counts $q - 1$, $2q^4 - 2q$, $q^7 - 2q^4 + q$ with `0` mismatches against $\deg \operatorname{lcm}(\operatorname{Ord}_b, x + 1)$.

## P2: Exact $n = 7$ $j$-Invariant Census ($q \in \{3, 5, 7, 11\}$) & $q = 3$ Stratified Structure Verification
- Exact constructive genus-7 counts will reproduce:
  - $q = 3$: `147 / 365` (`40.27%`)
  - $q = 5$: `1,253 / 13,021` (`9.62%`)
  - $q = 7$: `4,782 / 137,258` (`3.48%`)
  - $q = 11$: exact exhaustive count over `3,247,862` split $j$-invariants near `~12 / 11^3 ≈ 0.90%` (`~29,200` hits), with out-of-sample log-log density slope $\alpha \in [2.85, 3.15]$ confirming $\Theta(q^{-3})$ decay.
- Stratified `50,000`-class $q = 11$ non-subfield census will find `0` non-split curves in $J_7$ and `0` covers with $g < 7$.
- Exact $q = 3, n = 7$ stratified structure census (`24` curves/stratum + all `odd_jFq` + 2-isogeny neighbors, all $435{,}847{,}959$ structures accounted per model) will record `0` violations of `M7`, `D0`, `E7`, `T7`, `O7`, `100%` `P7` agreement with the `147`-element $J_7$ set, and `0%` hyperelliptic $(3, 7)$ covers.

## P3: Charged Isogeny-Walk Reach & Three-Metric Cost vs Pollard Rho
- Volcano split-count law (`IDEA-20261024-7be1c6`): `100%` exact match on $n = 3, 5$; `0` floor hits in any class with $4 \nmid \#E(K)$.
- $v_2(\#E(K)) = 2$ parity obstruction: `0` floor hits in $v_2 = 2$ classes when $q \equiv 3 \pmod 4$, versus positive hits when $q \equiv 1 \pmod 4$.
- Reached fraction of $4 \mid \#E(K)$ classes decreases with $q$ at $n = 5$ (exponent $-1/2$) and increases toward $1$ at $n = 7$ (exponent $+1/2$, restricted to unobstructed $v_2$ classes).
- Live odd-$\ell$ Vélu isogeny walks on $n = 7$ ($q = 3, 5$) will match the inverse split-locus density $\Theta(q^3)$ scaling (up to constant factor from $v_2$ conditioning).
- Under `M0, M1, M2`:
  - At $n = 5$: charged isogeny walk $\Theta(q^3)$ strictly loses to Pollard rho $\Theta(q^{2.5})$.
  - At $n = 7$: charged isogeny walk $\Theta(q^3)$ dominates genus-7 IC ($\Theta(q^{12/7})$ in `M0`, $\Theta(q^{19/7})$ in `M2`) by over $40$ bits at $q = 2^{37}$ (`259b`), leaving an extension-field-only theoretical exponent $3/7 < 1/2$ that fails on $4 \nmid \#E$ classes, produces non-hyperelliptic covers with unproved $\mathbb{F}_q$-descent/transfer, and has `transfers_to_prime_field_fp: false`.
  - At $n = 11$: $g \ge 1793$ causes exponential blowup, strictly losing to Pollard rho.

## P4: Core Lean 4 Formalization
- `lean/OddPrimeGhsCoverFloor.lean` will compile cleanly under `leanprover/lean4:v4.34.1` with `0 sorry`, `0` custom axioms, and `>= 40` constructive theorems certifying all finite algebraic and complexity inequalities above.
