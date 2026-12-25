# Wave 49C Protocol: Hard-to-Weak Split-Jacobian Gluing on Prime-Field `E(F_p)` (`PRIME-HARD-WEAK-GLUING-20261225`)

**Study ID:** `PRIME-HARD-WEAK-GLUING-20261225` (`EXP-HARD-WEAK-GLUING-001`)  
**Date:** 2026-12-25  
**Branch:** `research/prime-hard-weak-gluing-20261225`  
**Status:** Preregistered (Commit 1, frozen prior to code execution) [pcc:unverified]

---

## 1. Research Question

Can an attacker circumvent the prime-field ECDLP barrier on a hard ordinary elliptic curve $E_{\mathrm{hard}} / \mathbb{F}_p$ (of prime subgroup order $N_{\mathrm{hard}}$ with embedding degree $k > 2$ and trace $t \ne 1$) by explicitly gluing $E_{\mathrm{hard}}$ over the **same prime field $\mathbb{F}_p$** along $2$-torsion to an **explicitly weak auxiliary curve $E_{\mathrm{aux}} / \mathbb{F}_p$** — specifically:

1. **Weak Class A (Anomalous):** $\#E_{\mathrm{aux}}(\mathbb{F}_p) = p$, where Smart–Satoh–Araki $p$-adic lifting solves DLP in $1$ query;
2. **Weak Class B (Supersingular $k = 2$):** $p \equiv 3 \pmod 4$, $E_{\mathrm{aux}} : y^2 = x^3 - x$ with $\#E_{\mathrm{aux}}(\mathbb{F}_p) = p + 1$, where the MOV / Tate pairing transfers DLP into $\mathbb{F}_{p^2}^*$;

to obtain a smooth $\mathbb{F}_p$-rational genus-2 hyperelliptic curve $C / \mathbb{F}_p$ with an explicit $(2,2)$ Richelot isogeny $\Phi : E_{\mathrm{hard}} \times E_{\mathrm{aux}} \to \operatorname{Jac}(C)$ and dual projection $\widehat{\Phi} : \operatorname{Jac}(C) \to E_{\mathrm{hard}} \times E_{\mathrm{aux}}$ satisfying $\widehat{\Phi} \circ \Phi = [2]$, and then attempting to bleed $E_{\mathrm{aux}}$'s weakness across $\operatorname{Jac}(C)$ into $E_{\mathrm{hard}}$ via three concrete attack channels?

---

## 2. Explicit Construction (`(2,2)` Bielliptic Richelot Gluing over $\mathbb{F}_p$)

Let $E_1 : y_1^2 = f_1(x_1)$ and $E_2 : y_2^2 = f_2(x_2)$ be non-isomorphic, non-quadratic-twist monic-cubic elliptic curves over $\mathbb{F}_p$ ($\operatorname{char}(\mathbb{F}_p) \ge 5$) whose $2$-torsion cubics $f_1, f_2$ have matching Frobenius permutation type on their roots $(\alpha_1, \alpha_2, \alpha_3)$ and $(\beta_1, \beta_2, \beta_3)$ in $\overline{\mathbb{F}}_p$:

- **Family SS (Hard cofactor-4 $\times$ Supersingular $k = 2$):** $p \equiv 3 \pmod 4$, $E_{\mathrm{aux}} : y^2 = x^3 - x$ has full $\mathbb{F}_p$-rational $2$-torsion $\{0, 1, -1\}$, and $E_{\mathrm{hard}}$ has full $\mathbb{F}_p$-rational $2$-torsion with $\#E_{\mathrm{hard}}(\mathbb{F}_p) = 4 N_{\mathrm{hard}}$ ($N_{\mathrm{hard}}$ prime, $N_{\mathrm{hard}} \nmid (p^2 - 1)$). All $6$ bijections $\psi : E_{\mathrm{hard}}[2] \to E_{\mathrm{aux}}[2]$ are $\mathbb{F}_p$-rational.
- **Family ANOM (Prime-order Hard $\times$ Anomalous):** $\#E_{\mathrm{aux}}(\mathbb{F}_p) = p$ is odd, so $E_{\mathrm{aux}}[2](\mathbb{F}_p) = \{O\}$ and $f_2$ is irreducible over $\mathbb{F}_p$ (Frobenius acts as a $3$-cycle on $E_{\mathrm{aux}}[2] \setminus \{O\}$). We document both:
  1. The **rational-$2$-torsion obstruction**: if $2 \mid \#E_{\mathrm{hard}}(\mathbb{F}_p)$, no $\operatorname{Gal}(\overline{\mathbb{F}}_p/\mathbb{F}_p)$-equivariant isomorphism $E_{\mathrm{hard}}[2] \xrightarrow{\sim} E_{\mathrm{aux}}[2]$ exists over $\mathbb{F}_p$ (gluing requires extending to $\mathbb{F}_{p^3}$ where $E_{\mathrm{aux}}[2]$ splits).
  2. The **exact $\mathbb{F}_p$-rational prime-order gluing**: when $E_{\mathrm{hard}}$ has prime order $N_{\mathrm{hard}} \ne p$ (odd), $f_1$ is also irreducible over $\mathbb{F}_p$, so Frobenius acts as a $3$-cycle on both $E_{\mathrm{hard}}[2]$ and $E_{\mathrm{aux}}[2]$; all $3$ cyclic matchings yield an $\mathbb{F}_p$-rational Möbius transformation $M(x_1) = t + \delta / (x_1 - s)$ with $s, t, \delta \in \mathbb{F}_p$, $\delta \ne 0$, sending the roots of $f_1$ to the roots of $f_2$.

Setting $\mu = \delta \cdot f_1(s) \in \mathbb{F}_p^\times$ and selecting a matching (or curve) with $\mu \notin (\mathbb{F}_p^\times)^2$ (inert infinity), the smooth genus-2 hyperelliptic curve
$$C / \mathbb{F}_p : \quad Y^2 = f_6(X) := f_1(s + \mu X^2)$$
has leading coefficient $\mu^3 \notin (\mathbb{F}_p^\times)^2$, **zero $\mathbb{F}_p$-rational points at infinity**, and explicit $\mathbb{F}_p$-rational degree-$2$ projections:
$$\pi_1(X, Y) = (s + \mu X^2,\; Y) \in E_1, \qquad \pi_2(X, Y) = \left(t + \frac{1}{f_1(s) X^2},\; \frac{Y}{f_1(s)^2 X^3}\right) \in E_2.$$
Because $c_6 = \mu^3$ is a non-square in $\mathbb{F}_p$, every nonzero divisor class in $\operatorname{Jac}(C)(\mathbb{F}_p)$ has a unique reduced Mumford representation $\langle u(X), v(X) \rangle$ relative to $D_\infty = (\infty_+) + (\infty_-)$ with $\deg u = 2$, $u$ monic, $\deg v \le 1$, and $u \mid (v^2 - f_6)$, reducing in a single step whenever $\deg a = 4$. Moreover, $x_2 = t$ has no $\mathbb{F}_p$-rational points on $E_2$ (since $f_2(t) = \mu^3 / f_1(s)^4 \notin (\mathbb{F}_p^\times)^2$), so $\Phi(P, R) = \pi_1^*(P - O_1) + \pi_2^*(R - O_2)$ is nonsingular everywhere on $E_1(\mathbb{F}_p) \times E_2(\mathbb{F}_p)$.

---

## 3. Five-Panel Experimental Design

### Panel 1 — Explicit Hard $\times$ Weak `(2,2)` Gluing Construction & Homomorphism Audit (`12..18b`)
- Construct at least $28$ pairs ($14$ Hard $\times$ Supersingular $k=2$ + $14$ Prime-Order Hard $\times$ Anomalous across bit sizes $b \in \{12, 13, 14, 15, 16, 17, 18\}$, $2$ pairs per family per bit size) plus explicit verification of the rational-$2$-torsion Galois obstruction between cofactor-$4$ $E_{\mathrm{hard}}$ and anomalous $E_{\mathrm{aux}}$ over $\mathbb{F}_p$ (and its resolution over $\mathbb{F}_{p^3}$). [pcc:unverified]
- For every pair, sample $100$ random point pairs $(P_1, R_1), (P_2, R_2)$ (at least $2{,}800$ total pairs) and check:
  1. Smoothness of $C / \mathbb{F}_p$ ($\operatorname{disc}(f_6) \ne 0$) and $\pi_i(C(\mathbb{F}_p)) \subseteq E_i(\mathbb{F}_p)$;
  2. Exact Cantor–Mumford homomorphism: $\Phi(P_1 + P_2, R_1 + R_2) = \Phi(P_1, R_1) + \Phi(P_2, R_2)$;
  3. Exact dual projection: $\widehat{\Phi}(\Phi(P, R)) = ([2]P, [2]R)$.

### Panel 2 — Attack Channel 1: Genus-2 `p`-Adic Formal-Group Lift & Differential-Log Mixing Audit (Hard $\times$ Anomalous)
- Lift $\tilde{C} / (\mathbb{Z}/p^2\mathbb{Z}) : Y^2 = \tilde{f}_1(\tilde{s} + \tilde{\mu} X^2)$ directly to $\mathbb{Z}/p^2\mathbb{Z}$, preserving $\tilde{\pi}_1 : \tilde{C} \to \tilde{E}_1$ and $\tilde{\pi}_2 : \tilde{C} \to \tilde{E}_2$ modulo $p^2$.
- For $1{,}400$ random $(k_{\mathrm{hard}}, k_{\mathrm{aux}})$ instances across the $14$ Hard $\times$ Anomalous pairs ($100$ per curve pair), compute $[p N_{\mathrm{hard}} - 1]\tilde{D}$ directly via $\mathbb{Z}/p^2\mathbb{Z}$ Cantor–Mumford arithmetic on $\tilde{C}$ (where $\tilde{D}$ lifts $\Phi([k_{\mathrm{hard}}]G_1, [k_{\mathrm{aux}}]G_2)$) and extract the exact $2$-dimensional genus-2 formal-group logarithm $(\ell_1, \ell_2) \in (\mathbb{F}_p)^2$ on $(\omega_1, \omega_2) = (dX/2Y, X dX/2Y)$ from $\delta u = (\tilde{u}_1 - \tilde{u})/p \bmod p$:
  $$\ell_1 = \frac{d_1 v_0 - d_0 v_1}{2\operatorname{Res}(u, v)} \bmod p, \qquad \ell_2 = \frac{d_1 v_1 u_0 - d_1 v_0 u_1 + d_0 v_0}{2\operatorname{Res}(u, v)} \bmod p.$$
- **Positive control:** Recover $k_{\mathrm{aux}} = \ell_1(Q) / \ell_1(G) \bmod p$ in $1$ query.
- **Hard-target audit:** Measure (a) exact vanishing rate of $\ell_2 \bmod p$ on $[p N_{\mathrm{hard}}]\tilde{D}$, (b) mutual information and linear correlation of every linear combination $c_1 \ell_1 + c_2 \ell_2$ (sweeping $32$ pairs $(c_1, c_2)$) with $k_{\mathrm{hard}}$, and (c) lift-ambiguity uniformity of $[N_{\mathrm{hard}}]\tilde{P}$ across $32$ independent $\mathbb{Z}/p^2\mathbb{Z}$ lifts of the same $P \in E_{\mathrm{hard}}(\mathbb{F}_p)$.

### Panel 3 — Attack Channel 2: Genus-2 Miller Tate Pairing Orthogonality (Hard $\times$ Supersingular `k = 2`)
- On the $14$ $\mathbb{F}_p$-rational Hard $\times$ Supersingular $k=2$ genus-2 curves $C / \mathbb{F}_p$, implement exact genus-2 Miller's algorithm on $C(\mathbb{F}_p)$ evaluated on $\mathbb{F}_{p^2}$-divisors with final exponentiation to $(p^2 - 1)/m$.
- Across $2{,}800$ test instances ($200$ per curve pair), measure for odd prime factor $\ell_{\mathrm{aux}} \mid (p + 1)$ (largest prime factor of $(p+1)/4$):
  1. **Positive control:** Non-degeneracy of $e_{\ell_{\mathrm{aux}}}(\Phi(O, G_{\mathrm{aux}}), \Phi(O, \psi_{\mathrm{dist}}(G_{\mathrm{aux}}))) \ne 1$ in $\mu_{\ell_{\text{aux}}}(\mathbb{F}_{p^2})$, exact bilinearity, and $100\%$ exact recovery of $k_{\mathrm{aux}}$ via discrete log in $\mathbb{F}_{p^2}^*$.
  2. **Hard-factor annihilation:** $e_{\ell_{\mathrm{aux}}}(\Phi(O, R_1), \Phi(Q_{\mathrm{hard}}, O)) = 1$ identically.
  3. **Product decomposition & invariance:** $e_{\ell_{\mathrm{aux}}}(\Phi(O, R_1), \Phi(Q_{\mathrm{hard}}, R_2)) = e_{\ell_{\mathrm{aux}}}(\Phi(O, R_1), \Phi(O, R_2)) = e_{E_{\mathrm{aux}}, \ell_{\mathrm{aux}}}(R_1, R_2)^2$.
  4. **Shared $2$-torsion check:** $e_2(\Phi(T_1, T_2), \Phi(Q_{\mathrm{hard}}, O)) = 1$ for $Q_{\mathrm{hard}} \in G$ (prime subgroup of odd order $N_{\mathrm{hard}}$).

### Panel 4 — Attack Channel 3: Free-`R_aux` Coset Smooth-Divisor Splitting & E2E Benchmark vs Matched Pollard Rho (`12..18b`)
- **Part 4A (Coset-Projection Conservation Audit):** Across both families (`12..16b`), enumerate $>100{,}000$ smooth degree-$2$ divisors $(A_1) + (A_2) - D_\infty$ over factor bases $\mathcal{F} \subset C(\mathbb{F}_p)$ and compare the free-$R_{\mathrm{aux}}$ coset hits $D(R_{\mathrm{aux}}) = \Phi(Q_{\mathrm{hard}}, R_{\mathrm{aux}}) \in \mathcal{S}_2(\mathcal{F})$ against direct $E_{\mathrm{hard}}$ $2$-SUM pairs $\pi_1(A_1) + \pi_1(A_2) = [2]Q_{\mathrm{hard}}$. Verify $100\%$ forward inclusion on both families, $100\%$ exact two-way equivalence on odd-order Hard $\times$ Anomalous, and $\le 1.000$ hit-rate ratio on cofactor-$4$ Hard $\times$ Supersingular.
- **Part 4B (Matched E2E Benchmark, `12..18b`):** On the $14$ Hard $\times$ Supersingular and $14$ Hard $\times$ Anomalous pairs ($2$ curves $\times$ $8$ random targets per bit size per family = $112$ solves per family, $224$ total E2E solves per solver), benchmark:
  - **Baseline:** $W = 16$ cycle-free Pollard rho on $E_{\mathrm{hard}}(\mathbb{F}_p)$;
  - **Candidate:** Glued free-$R_{\mathrm{aux}}$ coset smooth-divisor even-cycle graph solver on $\operatorname{Jac}(C)(\mathbb{F}_p)$ with optimal factor base size $B = \lceil \sqrt{N_{\mathrm{hard}}} \rceil$.
  Record exact group/divisor operation counts, field multiplications (`fmuls`), `ops30` extrapolated scaling exponent $\alpha$, and wall time, with $100\%$ `[k_found] G == Q_hard` replay verification.

### Panel 5 — Core Lean 4 Formalization (`lean/HardWeakGluing.lean`)
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only, no `native_decide`).
- Formalize $\ge 32$ constructive algebraic theorems covering:
  1. Coprime-order homomorphism annihilation & product decoupling on $E_1 \times E_2$, plus odd-order $2$-torsion triviality (anomalous obstruction);
  2. Bilinear pairing left/right coprime annihilation, product splitting, and hard-factor invariance;
  3. $2$-dimensional differential/formal-group log decoupling under arbitrary linear combinations and $2 \times 2$ basis changes, plus coprime lift-ambiguity bijection;
  4. Free-$R_{\mathrm{aux}}$ coset smooth-divisor projection conservation (forward inclusion, odd-order exact iff, finite-list counting bound, and $B + N/B \ge 2\sqrt{N}$ lower bound).

---

## 4. Controls, Kill Criteria & Claim Ceiling

- **Positive controls:** (a) $100\%$ 1-query DLP recovery on $E_{\mathrm{aux}}$ via $\operatorname{Jac}(\tilde{C})$ formal-group log (Panel 2); (b) $100\%$ exact MOV DLP recovery on $E_{\mathrm{aux}}$ via genus-2 Miller Tate pairing in $\mathbb{F}_{p^2}^*$ (Panel 3); (c) $100\%$ exact homomorphism & dual-projection checks (Panel 1).
- **Kill criteria (testing cross-factor leakage):**
  - Channel 1 fails to leak if $\ell_2 = 0$ on $100\%$ of $[p N_{\mathrm{hard}}]\tilde{D}$ lifts and max MI / linear leakage across all $(c_1, c_2)$ is $0.000$ bits [pcc:unverified].
  - Channel 2 fails to leak if $e_{\ell_{\mathrm{aux}}}(\Phi(O, R_1), \Phi(Q_{\mathrm{hard}}, O)) = 1$ on $100\%$ of pairs and product invariance holds on $100\%$ of pairs [pcc:unverified].
  - Channel 3 fails to gain advantage if smooth coset hit ratio vs direct $E_{\mathrm{hard}}$ $2$-SUM is $\le 1.000$ and E2E scaling exponent $\alpha \ge 0.45$ with candidate ops / fmuls $\ge$ matched Pollard rho [pcc:unverified].
- **Claim ceiling:** Toy prime fields (`12..18b`) + exact machine-checked algebraic obstructions (Lean 4); no claim on cryptographic sizes (`128b+`). [pcc:unverified]
