# PROTOCOL: QUARTIC-ISOGENY-BRIDGE-N3-20261222

- **Experiment ID:** `QUARTIC-ISOGENY-BRIDGE-N3-20261222`
- **Follow-up To:** `WEIL-RESTRICTION-JACOBIAN-CLASS-20261222` (PR `#3286`, falsifier triggered at `q in {2, 3, 5, 7}`: `75.00%`–`96.55%` of ordinary non-subfield $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ $L$-polynomials realized by smooth genus-3 Jacobians) `[pcc:unverified]`
- **Branch:** `research/prime-quartic-isogeny-bridge-n3-20261222`
- **Frozen Date:** `2026-12-22`
- **PCC Standing:** Every empirical number and claim is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Scientific Question

The predecessor census showed that smooth genus-3 curves over $\mathbb{F}_q$ share $L(C) = T^6 - t_E T^3 + q^3$ with $\mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E)$ for `75%–96.6%` of ordinary non-subfield traces $t_E$, and that at odd $q$ hyperelliptic curves realize **only even** $t_E$ while smooth plane quartics hit **both parities** `[pcc:unverified]`.

Sharing an $L$-polynomial only implies $\mathbb{F}_q$-isogeny-class equality, not an efficiently computable homomorphism or cover $C \to E$ `[pcc:unverified]`. Here we test whether the matched smooth plane quartics (especially odd-$t_E$ non-hyperelliptic quartics) carry low-degree automorphisms or quotient covers:

1. **(a) Exact automorphism & involution census on matched quartics:** For smooth plane quartics $C/\mathbb{F}_q$ ($q \in \{2, 3, 5, 7\}$) inside the $P_E(T^3)$ slice ($a_1 = 0, a_2 = 0, a_3 = -t_E$):
   - Compute exact $|\mathrm{Aut}_{\mathbb{F}_q}(C)|$ via projective linear transformations in $\mathrm{PGL}_3(\mathbb{F}_q)$ (full scan for $q \in \{2, 3\}$, tangent-signature-invariant projective frame search for $q \in \{5, 7\}$).
   - For odd $q \in \{3, 5, 7\}$, compute the **exact** count of $\mathbb{F}_{q^3}$-rational involutions $|\mathrm{Inv}_{\mathbb{F}_{q^3}}(C)|$ using the odd-characteristic homology theorem: every involution $\sigma \in \mathrm{PGL}_3(\mathbb{F}_{q^3})$ has a unique center $p \in \mathbb{P}^2(\mathbb{F}_{q^3}) \setminus C$ and unique axis $L$ determined in $O(1)$ time by annihilating the $Z^3$ linear terms (`alpha = -c_{3,X} / (4 F(p))`, `beta = -c_{3,Y} / (4 F(p))`), preserving $C$ iff the $Z^1$ cubic form vanishes. Separate $\mathbb{F}_q$-rational centers ($p \in \mathbb{P}^2(\mathbb{F}_q)$) from strictly $\mathbb{F}_{q^3}$-rational Galois-conjugate centers ($p \in \mathbb{P}^2(\mathbb{F}_{q^3}) \setminus \mathbb{P}^2(\mathbb{F}_q)$), and detect commuting $V_4$ pairs.
   - For every detected involution $\sigma$, construct the explicit degree-2 elliptic quotient $E_\sigma : v^2 = f_2(u,1)^2 - 4 f_0 f_4(u,1)$ and record its trace $t(E_\sigma)$.
   - For $q = 7$ (where $q \equiv 1 \pmod 3$, so $\mathbb{F}_7$ contains a primitive cube root of unity $\omega$), additionally check $\mathbb{F}_q$-rational order-3 homologies $(1, 1, \omega)$ on $C(\mathbb{F}_q)$ and check full $|\mathrm{Aut}_{\mathbb{F}_q}(C)|$ divisibility by $3$.
2. **(b) Explicit Ciani $V_4$ smooth plane quartic census:** Exhaustively enumerate smooth Ciani quartics
   $$a_0 X^4 + a_1 Y^4 + a_2 Z^4 + b_0 Y^2 Z^2 + b_1 X^2 Z^2 + b_2 X^2 Y^2 = 0$$
   (normalized $a_0 = 1$) over $\mathbb{F}_q$ for $q \in \{3, 5, 7\}$ ($3^5 = 243$, $5^5 = 3{,}125$, $7^5 = 16{,}807$ curves). Verify whether Ciani $V_4$ curves match even, odd, or neither parity of ordinary non-subfield $t_E$, and verify that $L(C) = L(E_1) L(E_2) L(E_3)$ for the three coordinate elliptic quotients.
3. **(c) Match density comparison inside the $P_E(T^3)$ slice:** Partition sampled smooth plane quartics hitting target traces into $|\mathrm{Aut}_{\mathbb{F}_q}(C)| = 1$ vs $|\mathrm{Aut}_{\mathbb{F}_q}(C)| \ge 2$, and (for odd $q$) $|\mathrm{Inv}_{\mathbb{F}_{q^3}}(C)| = 0$ vs $|\mathrm{Inv}_{\mathbb{F}_{q^3}}(C)| \ge 1$, reporting separate counts for even-$t_E$ and odd-$t_E$ matches.
4. **(d) Group order, gcd, and planted positive controls:** Verify exact $\#\mathrm{Jac}(C)(\mathbb{F}_q) = q^3 + 1 - t_E = \#E(\mathbb{F}_{q^3})$ and $\gcd(\#\mathrm{Jac}(C)(\mathbb{F}_q), \#E(\mathbb{F}_{q^3})) = q^3 + 1 - t_E$ on every matched representative. Plant smooth Ciani $V_4$ positive controls at $q \in \{3, 5, 7\}$ and verify $|\mathrm{Aut}_{\mathbb{F}_q}(C)| \ge 4$, $|\mathrm{Inv}_{\mathbb{F}_q}(C)| \ge 3$, and exact $L(C) = L(E_1)L(E_2)L(E_3)$. Also verify $\mathrm{Aut}_{\mathbb{F}_q}$ counts on the Fermat/Klein-style benchmark curves and run an A/A replay + independent-seed replicate at `q = 5`.

## 2. Sampling & Exhaustive Coverage

Frozen seeds and trial counts are recorded in `SEEDS.json` (`splitmix64` PRNG). For each `q in {2, 3, 5, 7}`, we collect smooth plane quartics hitting the ordinary non-subfield `P_E(T^3)` slice (`a_1 = 0, a_2 = 0, a_3 = -t_E`) and audit their automorphism/involution structure:
- `q = 2`: `32,767` exhaustive plane quartics (full `PGL_3(F_2)` scan for `|Aut_{F_2}|`).
- `q = 3`: `200,000` sampled smooth plane quartics in the census + exact `|Aut_{F_3}|` and exact `|Inv_{F_27}|` on up to `200` matched odd-`t_E` and `200` matched even-`t_E` curves (plus all distinct target traces).
- `q = 5`: `200,000` sampled smooth plane quartics + exact `|Aut_{F_5}|` and exact `|Inv_{F_125}|` on up to `100` matched odd-`t_E` and `100` matched even-`t_E` curves.
- `q = 7`: `200,000` sampled smooth plane quartics + exact `|Aut_{F_7}|` and exact `|Inv_{F_343}|` on up to `50` matched odd-`t_E` and `50` matched even-`t_E` curves.
- Ciani $V_4$ family: 100% exhaustive at `q in {3, 5, 7}` (`243`, `3,125`, `16,807` curves).

## 3. Pre-registered Falsifier

The **automorphism-trivial obstruction hypothesis** is falsified (falsifier **TRIGGERED**) if **either**:
1. `>= 20%` of the audited matched **odd-$t_E$** smooth plane quartics at any $q \in \{3, 5, 7\}$ possess a non-trivial $\mathbb{F}_{q^3}$-rational automorphism/involution (`|Aut_{F_q}(C)| >= 2` or `|Inv_{F_{q^3}}(C)| >= 1`), **OR**
2. A Ciani $V_4$ or cyclic-$C_3$ cover achieves cold $\mathbb{F}_q$ DLP ops below `cyclefree_pollard_rho`.

## 4. Formal Verification & Tooling Gates

- **Rust (`native/`):** Zero external dependencies, `#![forbid(unsafe_code)]`, `cargo test --release` pass, `cargo clippy --all-targets -- -D warnings` pass.
- **Lean 4 (`lean/CianiAutQuotient.lean`):** Zero external dependencies, `leanprover/lean4:v4.34.1`, `lake build` exit `0`, `0 sorry`, standard axioms only. Proves Ciani $V_4$ involution invariance, Klein-four group closure, degree-2 quotient map onto $E_x : v^2 = (b_2 u^2 + b_1)^2 - 4 a_0 (a_1 u^4 + b_0 u^2 + a_2)$, and the Ciani $L$-polynomial slice identity `[pcc:unverified]`.
- **Otto (`otto_lab/`):** Executed with `/home/adamburan/work/otto/bin/otto` and checked with `otto audit --reverify` exit `0` `[pcc:unverified]`.
- **Benchrec:** Closed `measured` record with `commit_dirty: false`.
