# Protocol: Non-Archimedean Berkovich Skeletons, Baker–Norine Chip-Firing Jacobians `Jac(G)`, and Semaev Tropicalization `Trop(S_m)` vs Prime-Order `E(F_p)` ECDLP (`PRIME-TROPICAL-BERKOVICH-CHIPFIRING-20261225`)

- **Study ID:** `PRIME-TROPICAL-BERKOVICH-CHIPFIRING-20261225`
- **Expspec ID:** `EXP-PTBC-001`
- **Branch:** `research/prime-tropical-berkovich-chipfiring-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

We test whether non-Archimedean tropical and Berkovich geometry — specifically Baker–Norine graph chip-firing Jacobians $\mathrm{Jac}(G) = \mathrm{Pic}^0(G) = \mathbb{Z}^{|V|-1} / L_0(G) \mathbb{Z}^{|V|-1}$, Berkovich skeleton tropicalization $\mathrm{trop}: E^{\mathrm{an}} \to \Sigma(E)$, or Kapranov tropical hypersurfaces $\mathrm{Trop}(S_m)$ of Semaev summation polynomials $S_3, S_4$ — yields any polynomial-time or sub-rho discrete-log leverage on smooth prime-order elliptic curves $E(\mathbb{F}_p)$.

We address four falsifiable questions:
- **Q1 (Positive Controls — Polynomial-Time `Jac(G)` DLP & Tate Berkovich Skeleton):**
  - *(1A)* Across `19` explicit finite graphs (`70` DLP instances) spanning cycles $C_n$ / $C_n^{(w)}$, wheels $W_k$, Möbius ladders $M_k$, and genus-$g$ theta/banana/circulant graphs with $|V| \in [8..32]$ and Jacobian order $|\mathrm{Jac}(G)| = \kappa(G)$ spanning $2^{10..44}$, does our exact $O(|V|^3)$ Laplacian adjugate/CRT solver recover `100.0%` of exact discrete logs from Dhar-canonical $q$-reduced target divisors $D_2 = \mathrm{reduce}_q(k \cdot D_1)$ (verified via $L(G)\phi = D_2 - k_{\mathrm{rec}} D_1$), achieving $10^2\times\text{..}10^6\times$ speedup over Pollard $\rho$ `[pcc:unverified]`?
  - *(1B)* On split multiplicative-reduction Tate curves $E_q(\mathbb{Z}/p^M\mathbb{Z})$ with $v_p(q) = n \in \{5, 7, 11, 13\}$, does the Berkovich skeleton valuation map $\mathrm{trop}: E_q(\mathbb{Q}_p) \to \mathbb{Z}/n\mathbb{Z}$ satisfy $\mathrm{trop}(P + Q) \equiv \mathrm{trop}(P) + \mathrm{trop}(Q) \pmod n$ across `6,000` algebraic chord-and-tangent point additions (`100.0%`) and recover `k mod n` in $O(1)$ valuation time across `400` targets (`100.0%`) `[pcc:unverified]`?
- **Q2 (Good-Reduction `E(F_p)` Collapse & Synthetic Factor-Base Graph `Jac(G_B)` Audit):**
  - Across `24` prime-order generic curves $E(\mathbb{F}_p)$ (`12..18b`), do `100%` exhibit smooth good reduction ($v_p(\Delta(E)) = 0$, $v_p(j(E)) \ge 0$, trivial 1-vertex dual graph $G = \{v_0\}$, $|\mathrm{Jac}(G)| = 1$)?
  - On explicit synthetic factor-base graphs $G_B$ (`|B| in {16, 32, 64}`) across `x`-proximity/chord, `+G`-shift Cayley, and partial $m = 2$ collected-relation graphs $G_{\mathrm{rel}}$ ($R < |B|$ vs $R \ge |B|$), does exact homology rank satisfy $\mathrm{rank}(H_1(G_{\mathrm{rel}})) = R - |V| + c$ on `100%` of trials, do chip-firing / Laplacian potentials and Fiedler eigenvectors generate `0` new discrete-log relations beyond $E(G_{\mathrm{rel}})$, and does mutual information with unknown $k \bmod N$ match the permutation null (`mean |Z| < 2.0`) `[pcc:unverified]`?
- **Q3 (Kapranov Tropicalization `Trop(S_3)` & `Trop(S_4)` Under Mod-`p` Wraparound):**
  - On `3` char-0 elliptic curves $E(\mathbb{Q})$, do `100.0%` of genuine rational $S_3$ triples (`300`) and $S_4$ quadruples (`120`) satisfy $S_m = 0$ identically and attain the minimum $\ell$-adic valuation $\min_i v_\ell(m_i)$ at least twice for EVERY prime $\ell \in \{2, 3, 5, 7\}$ `[pcc:unverified]`?
  - Across `24` prime-order curves $E(\mathbb{F}_p)$ (`12..20b`), `24,000` genuine $S_3$ relations vs `24,000` matched random non-relation triples (and `4,800` vs `4,800` $S_4$ quadruples), do BOTH non-Archimedean $\ell$-adic ($\ell \in \{2, 3, 5, 7\}$) and Archimedean $\log$-tropicalization exhibit `0` enrichment (`|Z| < 2.0`) due to mod-$p$ wraparound $S_m(x) = q \cdot p$ `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 Formalization):**
  - Can we constructively prove `>= 55` theorems (`0 sorry`, zero external dependencies, standard Lean axioms only, `lake build` `< 15 s`) in `lean/TropicalBerkovichChipFiring.lean` covering graph Laplacian chip-firing linearity & degree-0 preservation, `Jac(G)` linear-equivalence DLP soundness, triviality of `Pic^0({v_0})` vs `|Pic^0(C_n)| = n`, the exact char-0 Kapranov min-attained-twice theorem, the mod-$p$ Kapranov destruction theorem (`t_min = 1`), and exact Betti / cycle-space conservation `rank(H_1(G_rel)) <= R - |V| + c` `[pcc:unverified]`?

## 2. Panel 1: Positive Controls (`Jac(G)` Polynomial-Time DLP & Tate Berkovich Skeleton)

### 2.1 Control 1A: Baker–Norine Chip-Firing `Jac(G)` DLP
- **Graph Corpus (`19` connected graphs, `|V| in [8..32]`, `70` instances):**
  - Plain cycles `C_16, C_24, C_32` (`2` targets each = `6` instances).
  - Multi-edge cycles `C_10^(2), C_12^(3), C_15^(4), C_18^(5)` (`|Jac| = 2^{12.3..43.6}`, `4` targets each = `16` instances).
  - Wheels `W_8, W_14, W_22, W_31` (`|V| in [9..32]`, `|Jac| = L_{2k} - 2 in 2^{11.1..43.0}`, `4` targets each = `16` instances).
  - Möbius ladders `M_6, M_9, M_12, M_16` (`|V| in [12..32]`, `|Jac| in 2^{13.0..33.4}`, `4` targets each = `16` instances).
  - Genus-$g$ theta/banana/circulant graphs: `Theta(3,4,5,5,5)`, `Theta(5,5,5,6,6,6)`, `BananaChain(10,3)`, `Circulant_31(1,2)` (`|V| in [10..31]`, `|Jac| in 2^{10.8..43.6}`, `4` targets each = `16` instances).
- **Exact Solver & Verification:**
  - Fix sink $q = |V| - 1$. Compute $\kappa(G) = \det(L_0(G))$ via exact fraction-free Bareiss elimination over arbitrary-precision `BigInt`.
  - Choose generator $D_1 \in \mathrm{Div}^0(G)$ (effective outside $q$), sample secret $k \in [1, \mathrm{ord}(D_1)-1]$, and compute the **canonical $q$-reduced** target $D_2 = \mathrm{reduce}_q(k \cdot D_1)$ via double-and-add with **Dhar's burning algorithm**.
  - Recover $k_{\mathrm{rec}}$ in $O(|V|^3)$ by solving $L_0(G) u_1 = \bar{D}_1$ and $L_0(G) u_2 = \bar{D}_2$ simultaneously via exact Bareiss adjugate ($a_1 = \mathrm{adj}(L_0) \bar{D}_1, a_2 = \mathrm{adj}(L_0) \bar{D}_2$) and solving the exact congruence system $k \cdot a_1 \equiv a_2 \pmod{\kappa}$ via extended Euclidean CRT.
  - Extract exact integer firing vector $\phi = (a_2 - k_{\mathrm{rec}} a_1) / \kappa \in \mathbb{Z}^{|V|-1}$ and assert $L(G) \tilde{\phi} == D_2 - k_{\mathrm{rec}} D_1$ AND $\mathrm{reduce}_q(k_{\mathrm{rec}} \cdot D_1) == D_2$ on `100%` of instances.
  - Compare against live Pollard $\rho$ on small graphs ($|\mathrm{Jac}(G)| \le 2^{20}$) and theoretical $\sqrt{\pi \cdot \mathrm{ord}(D_1) / 2}$ across all `70` instances.

### 2.2 Control 1B: Split Multiplicative-Reduction Tate Curve $E_q(\mathbb{Z}/p^M\mathbb{Z})$
- Parameters `(p, n) in [(5, 5), (7, 7), (11, 11), (13, 13)]` with exact $p$-adic precision $M = 4n + 8$ (`BigInt` mod $p^M$), $q = p^n \cdot u_q$ ($u_q \in \mathbb{Z}_p^*$).
- Evaluate Tate series $s_1(q), s_3(q), s_5(q)$, curve coefficients $a_4(q) = -5 s_3(q)$, $a_6(q) = -(5 s_3(q) + 7 s_5(q))/12$, verify $v_p(\Delta(E_q)) = n > 0$ and $v_p(j(E_q)) = -n < 0$.
- Generate points $P = \Phi(u) = (X(u), Y(u))$ on $E_q(\mathbb{Z}/p^M\mathbb{Z})$, verify exact Weierstrass equation $y^2 + xy \equiv x^3 + a_4 x + a_6 \pmod{p^{3n}}$, add `1,500` pairs per curve (`6,000` total) using pure algebraic Weierstrass chord-and-tangent addition, and verify $\mathrm{trop}(P + Q) \equiv \mathrm{trop}(P) + \mathrm{trop}(Q) \pmod n$ on `100%` of pairs and $O(1)$ valuation recovery of `k mod n` on `400/400` targets.

## 3. Panel 2: Smooth Good-Reduction `E(F_p)` Collapse & Factor-Base Graph `Jac(G_B)` Audit

- Deterministic corpus of `24` generic ($j \notin \{0, 1728\}$) prime-order elliptic curves $E(\mathbb{F}_p)$ across `[12, 13, 14, 15, 16, 18]` bits (`4` per bit-length).
- Verify $v_p(\Delta(E)) = 0$ and $v_p(j(E)) \ge 0$ (`24/24`, trivial dual graph $G = \{v_0\}$, $|\mathrm{Jac}(G)| = 1$).
- For factor-base sizes $|B| \in \{16, 32, 64\}$, construct `4` graph types per `(curve, |B|)` (`288` graphs total):
  1. `x_chord` (`4`-nearest $x$-proximity chord graph on $B$),
  2. `shift_cayley` (`+G`-shift nearest-$x$ Cayley subgraph on $B$),
  3. `rel_graph_under` (partial $m = 2$ collected-relation graph with $R = \lfloor 0.75 |B| \rfloor < |B|$ verified $E(\mathbb{F}_p)$ edges),
  4. `rel_graph_over` (collected-relation graph with $R = \lfloor 1.50 |B| \rfloor \ge |B|$ verified $E(\mathbb{F}_p)$ edges).
- Verify exact incidence-matrix homology rank $\mathrm{rank}(H_1(G)) == R - |V| + c$ on `100%` of graphs.
- Compute exact chip-firing $\mathrm{Jac}(G)$ spanning-tree count $\kappa(G)$ (per connected component), Dhar $q$-reduced divisor chip counts, Laplacian effective-resistance diagonal potentials, and Fiedler eigenvector coordinates. Verify `0` new $E(\mathbb{F}_p)$ discrete-log relations produced by elementary chip-firing vectors $L(G) e_v$ outside the span of collected edges, and measure permutation-null $Z$-scores of mutual information / correlation with unknown $k_v \bmod N$.

## 4. Panel 3: Kapranov Tropicalization `Trop(S_3)` & `Trop(S_4)` Under Mod-`p` Wraparound

- **Char-0 Positive Control $E(\mathbb{Q})$:** `3` curves ($y^2 = x^3 - 2$, $y^2 = x^3 - x + 1$, $y^2 = x^3 - 7x + 10$), `300` genuine rational $S_3$ triples and `120` genuine rational $S_4$ quadruples (plus matched random non-relation rational tuples). Evaluate exact rational monomials of $S_3$ (`13` monomials) and $S_4$ (exact Sylvester resultant $\mathrm{Res}_z(S_3(x_1, x_2, z), S_3(x_3, x_4, z))$), verifying `100.0%` exact zero sum and `100.0%` Kapranov minimum-valuation-attained-twice ($t_{\min} \ge 2$) for every $\ell \in \{2, 3, 5, 7\}$.
- **Prime-Field $E(\mathbb{F}_p)$ Audit:** `24` prime-order curves spanning `12..20b` (`4` each at `12, 14, 16, 17, 18, 20b`). On each curve, test `1,000` genuine $S_3$ relations vs `1,000` matched random non-relation triples (`24,000` vs `24,000` total) and `200` genuine $S_4$ relations vs `200` matched random quadruples (`4,800` vs `4,800` total) sampled from the exact same marginal $x$-coordinate distribution of $E(\mathbb{F}_p)$.
- Evaluate both non-Archimedean $\ell$-adic Kapranov hits ($\ell \in \{2, 3, 5, 7\}$, $t_{\min} \ge 2$) and Archimedean amoeba balance (`|m_(1)| <= sum_{j>=2} |m_(j)|` and near-tie `|m_(2)|/|m_(1)| >= 0.5`), reporting pooled two-proportion $Z$-scores, $\chi^2$, and wraparound quotient magnitude $\log_p(|S_3|/p)$.

## 5. Panel 4: Constructive Lean 4 Formalization

File: `lean/TropicalBerkovichChipFiring.lean`, toolchain `leanprover/lean4:v4.34.1`, zero dependencies, `>= 55` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard Lean axioms only, `lake build < 15 s`.

## 6. Invalidating & Censoring Conditions
- Any Panel 1A `Jac(G)` DLP recovery failure (`L(G) phi != D_2 - k D_1` or `reduce_q(k D_1) != D_2`) invalidates Panel 1A.
- Any Panel 1B Tate curve Weierstrass or homomorphism failure invalidates Panel 1B.
- Any Panel 2 homology rank mismatch (`rank(H_1) != R - |V| + c`) invalidates Panel 2.
- Any Panel 3 char-0 $E(\mathbb{Q})$ positive control failing $100.0\%$ Kapranov satisfaction invalidates Panel 3.
- Any Lean `sorry`, custom axiom, or build failure invalidates Panel 4.
