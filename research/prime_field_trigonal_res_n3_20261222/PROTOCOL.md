# Protocol: TRIGONAL-RES-N3-PARITY-20261222

## Objective
Test whether smooth cyclic $C_3$ trigonal genus-3 (Picard) curves
$$C : y^3 = \lambda (x^4 + c_2 x^2 + c_1 x + c_0)$$
over $\mathbb{F}_q$ with $q \in \{7, 13, 19, 31\}$ ($q \equiv 1 \pmod 3$) realize ordinary non-subfield Weil-restriction $L$-polynomials
$$P_E(T^3) = T^6 - t_E T^3 + q^3$$
and whether matched Picard curves obey a $3$-adic parity restriction on $t_E \bmod 3$.

## Context
- Prior PRs `#3286` and `#3288` found that odd-$q$ genus-3 hyperelliptic ($C_2$) curves on the $(a_1, a_2) = (0, 0)$ slice realized only even $t_E$ (`0 / 900,000` odd matches [pcc:unverified]).
- Prior PR `#3289` found odd-$t_E$ smooth plane quartics were `0/380` `Aut`-trivial, while even-$t_E$ examples carried Galois-conjugate $V_4(\mathbb{F}_{q^3})$ Ciani subgroups [pcc:unverified].
- This experiment closes the loop for cyclic $C_3$ (Picard) genus-3 curves over prime fields $\mathbb{F}_q$ with $3 \mid (q - 1)$.

## Arms and Enumeration
For each prime $q \in \{7, 13, 19, 31\}$:
1. **Exhaustive canonical family:** Enumerate all $\lambda \in \{1, g, g^2\}$ (representatives of $\mathbb{F}_q^\times / (\mathbb{F}_q^\times)^3$ using the least primitive root $g \bmod q$) and all $(c_2, c_1, c_0) \in \mathbb{F}_q^3$, keeping all separable quartics ($\gcd(f, f') = 1$ in $\mathbb{F}_q[x]$). Because $\gcd(4, q) = 1$, every smooth Picard curve $y^3 = c_4 x^4 + c_3 x^3 + c_2 x^2 + c_1 x + c_0$ ($c_4 \neq 0$) is $\mathbb{F}_q$-isomorphic to a member of this $3 q^3$ family.
2. **200,000-curve sampled verification arm:** Using deterministic `SplitMix64` seeds from `SEEDS.json`, sample exactly `200,000` smooth Picard curves $y^3 = c_4 x^4 + c_3 x^3 + c_2 x^2 + c_1 x + c_0$ ($c_4 \in \mathbb{F}_q^\times$) per prime $q$ to verify invariance under general linear shifts and leading-coefficient scalings and confirm the $(a_1, a_2) = (0, 0)$ slice rate on random smooth Picard curves [pcc:unverified].

## Measurements
For each smooth curve $C$, compute exact point counts $\#C(\mathbb{F}_q)$, $\#C(\mathbb{F}_{q^2})$, $\#C(\mathbb{F}_{q^3})$ via exact cubic-residue tests in $\mathbb{F}_q$, $\mathbb{F}_{q^2}$, and $\mathbb{F}_{q^3}$, then derive exact Frobenius $L$-polynomial coefficients $(a_1, a_2, a_3)$ via Newton's identities:
- $s_k = q^k + 1 - \#C(\mathbb{F}_{q^k})$
- $a_1 = -s_1$
- $a_2 = (a_1^2 - s_2) / 2$
- $a_3 = (a_1^3 - 3 a_1 s_2 - 2 s_3) / 6$

Check exact divisibility in Newton's identities and verify $\#C(\mathbb{F}_q) \equiv 1 + \#\mathrm{roots}(f, \mathbb{F}_q) \pmod 3$ on every curve.

Define the target set $\mathcal{T}_q$ of distinct ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ traces $t_E$ by:
- $|t_E| \le \lfloor 2\sqrt{q^3} \rfloor$
- $q \nmid t_E$ (ordinary)
- $t_E \notin \{t_0^3 - 3 q t_0 : |t_0| \le \lfloor 2\sqrt{q} \rfloor\}$ (non-subfield)

For each prime $q$, record:
- (a) Fraction of smooth curves on the $(a_1, a_2) = (0, 0)$ slice vs the heuristic $1/q^2$.
- (b) Coverage of $\mathcal{T}_q$ realized by smooth Picard $C_3$ curves with $(a_1, a_2) = (0, 0)$ and $a_3 = -t_E$.
- (c) Residue distribution of realized $t_E \bmod 3 \in \{0, 1, 2\}$ (both distinct $t_E$ and curve-multiplicity counts).
- (d) Extra automorphism indicators for every $P_E(T^3)$-matched depressed curve:
  - `c_1 == 0` (extra $C_2$ involution $(x, y) \mapsto (-x, y)$ giving an elliptic quotient $C \to E: y^3 = z^2 + c_2 z + c_0$),
  - `c_2 == 0 && c_0 == 0` (extra $C_3$ scaling in $x$, $\mathrm{Aut}_{\overline{\mathbb{F}}_q}(C) \supseteq C_9$),
  - `c_2 == 0 && c_1 == 0` (extra $C_4$ scaling in $x$, $\mathrm{Aut}_{\overline{\mathbb{F}}_q}(C) \supseteq C_{12}$),
  - generic `C_3` (none of the above).

## Pre-registered Falsifier
The null/falsifying hypothesis is satisfied if smooth Picard $C_3$ genus-3 curves over $\mathbb{F}_q$ ($q \in \{7, 13, 19, 31\}$):
1. realize at least `10%` of distinct ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ $L$-polynomials at every prime $q \in \{7, 13, 19, 31\}$, **AND**
2. exhibit NO $\bmod 3$ residue restriction (all 3 residues $t_E \bmod 3 \in \{0, 1, 2\}$ are populated at every prime $q \ge 13$).

## Reproducibility and Verification
- Zero-dependency `#![forbid(unsafe_code)]` Rust binary in `native/`.
- Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`) proof in `lean/PicardMod3Parity.lean` with `0 sorry` and standard axioms only.
- Otto ledger in `otto_lab/` verified with `otto audit --reverify` [pcc:unverified].
- Benchmark record in `benchmarks/records/` closed as `measured`.
- All empirical claims tagged `[pcc:unverified]`. Zero `PCC-*` IDs minted.
