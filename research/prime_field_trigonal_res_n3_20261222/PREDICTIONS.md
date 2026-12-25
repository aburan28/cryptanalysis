# Pre-registered Predictions: TRIGONAL-RES-N3-PARITY-20261222

These predictions are frozen prior to implementing or executing the experiment.

## P1: Slice Rate vs `1/q^2`
The fraction of smooth Picard curves on the $(a_1, a_2) = (0, 0)$ slice is expected to be of the same order as $1/q^2$ (within roughly a factor of $0.1\times$ to $10\times$ across $q \in \{7, 13, 19, 31\}$), with the exact congruence constraint $a_1 \equiv \#\mathrm{roots}(f, \mathbb{F}_q) - 1 \pmod 3$ forcing $a_1 = 0$ curves to have $1$ or $4$ $\mathbb{F}_q$-roots.

## P2: Ordinary Non-Subfield `Res_{F_{q^3}/F_q}(E)` Coverage
Pre-registered threshold: `>= 10%` of distinct ordinary non-subfield $t_E \in \mathcal{T}_q$ realized at every prime $q \in \{7, 13, 19, 31\}$.

## P3: `3`-adic Parity Law (`t_E mod 3`)
Null hypothesis (no $3$-adic parity restriction): all 3 residue classes $t_E \bmod 3 \in \{0, 1, 2\}$ are populated among matched curves for every $q \ge 13$.
Alternative hypothesis (dual of the $C_2$ hyperelliptic even-$t_E$ law): matched Picard curves restrict $t_E \bmod 3$ to a proper subset of $\{0, 1, 2\}$ (for example $t_E \equiv 0 \pmod 3$ or $t_E \equiv 1 \pmod 3$).

## P4: Extra Automorphisms on Matched Curves
Test whether $P_E(T^3)$-matched smooth Picard curves require an extra $C_2$ involution ($c_1 = 0$, giving an elliptic quotient $C \to E: y^3 = z^2 + c_2 z + c_0$) or extra $C_3$/$C_4$ symmetry ($c_2 = c_0 = 0$ or $c_2 = c_1 = 0$), or whether generic `C_3` curves realize $P_E(T^3)$ without extra automorphisms.

## Formal Statement (Lean 4)
Prove with zero `sorry` and standard axioms only that for any prime $q \equiv 1 \pmod 3$ and any function $f : \mathbb{F}_q \to \mathbb{F}_q$, the Picard curve point count formula [pcc:unverified]
$$\#C(\mathbb{F}_q) = 1 + \sum_{x \in \mathbb{F}_q} N(f(x))$$
(with $N(0) = 1$ and $N(v) \in \{0, 3\}$ for $v \neq 0$) satisfies:
1. $\#C(\mathbb{F}_q) \equiv 1 + \#\{x \in \mathbb{F}_q : f(x) = 0\} \pmod 3$, and
2. $a_1 = \#C(\mathbb{F}_q) - (q + 1) \equiv \#\{x \in \mathbb{F}_q : f(x) = 0\} - 1 \pmod 3$ (in $\mathbb{Z}$ / `ZMod`-free integer arithmetic).
