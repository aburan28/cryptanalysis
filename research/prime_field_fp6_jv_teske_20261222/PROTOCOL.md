# PROTOCOL — FP6-JV-WALK-AND-TESKE-20261222

## Scientific Question & Scope

Experiment **FP6-JV-WALK-AND-TESKE-20261222** tests two linked transfer-lane leads over cubic-over-quadratic extension fields $\mathbb{F}_{p^6} = \mathbb{F}_{p^2}[v]/(v^3 - \mathrm{nr}_6)$:

1. **`LEAD-TRF-jv-sieve-fp6-weak-class`:** Charge the *entire* public $2$-isogeny walk from a generic full-$2$-torsion elliptic curve $E/\mathbb{F}_{p^6}$ into a weak curve $E_w$ in its $\mathbb{F}_{p^6}$-rational $2$-isogeny class, plus cold cover-side relation collection and $2$-core `col_G`-pivot linear algebra, against matched `cyclefree_pollard_rho` on identical $(E, G, Q)$ targets.
2. **`LEAD-TRF-teske-trapdoor-fp6-weak-class`:** Measure the distribution of shortest $\mathbb{F}_{p^6}$-rational $2$-isogeny walk distances $d_{\mathrm{walk}}$ (`min, median, p95, max`) and exact $\mathbb{F}_p$-multiplication (`FPM`) walk cost to reach the nearest weak curve across ordinary full-$2$-torsion $\mathbb{F}_{p^6}$ isogeny classes (do any classes hide their weak curve beyond a cheap public walk, enabling a Teske-style trapdoor?).

## Standing

Public synthetic toy instances over odd primes $p \in \{7, 11, 13, 17\}$ only. Zero operational targets, zero `PCC-*` IDs minted. Every empirical number or claim in this directory is tagged `[pcc:unverified]`.

## Field Tower & Exact Cost Accounting

For each odd prime $p \in \{7, 11, 13, 17\}$:
- $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - \mathrm{nr}_2)$ with smallest quadratic non-residue $\mathrm{nr}_2 \in \mathbb{F}_p^\times$ (`6` for `7`, `10` for `11`, `2` for `13`, `3` for `17`).
- $\mathbb{F}_{p^6} = \mathbb{F}_{p^2}[v]/(v^3 - \mathrm{nr}_6)$ with deterministic smallest cubic non-residue $\mathrm{nr}_6 \in \mathbb{F}_{p^2}^\times$ verified by $\mathrm{nr}_6^{(p^2-1)/3} \neq 1$ `[pcc:unverified]`.
- **Exact cost unit:** `FPM` = exact count of base-field $\mathbb{F}_p$ multiplications charged identically across all four stages (`walk_fpm`, `sieve_fpm`, `la_fpm`, `rho_fpm`).
  - `fp_mul`: `1 FPM`; `fp_inv`: exact `fp_mul` count of Fermat square-and-multiply $x^{p-2}$.
  - `fp2_mul`: Karatsuba (`3` `fp_mul`s = `3 FPM`); `fp2_sqr`: `2 FPM`; `fp2_inv`: exact norm + `fp_inv` + `2` `fp_mul`s.
  - `fp6_mul`: Karatsuba (`6` `fp2_mul`s = `18 FPM`); `fp6_sqr`: Chung–Hasan / Karatsuba; `fp6_inv`: exact cubic norm + `fp2_inv` + exact `fp2_mul`s.
- Wall-clock nanoseconds are logged as secondary telemetry only.

## Weakness Predicate & `2`-Isogeny Graph

- **Full rational $2$-torsion:** $E: y^2 = (x - e_1)(x - e_2)(x - e_3)$ with distinct $e_1, e_2, e_3 \in \mathbb{F}_{p^6}$ and ordinary $j(E) \notin \{0, 1728\}$.
- **Weakness predicate (`is_jv_weak`):** $j(E_w) \in \mathbb{F}_{p^2}$ (i.e., $c_1 = c_2 = 0$ in $j = c_0 + c_1 v + c_2 v^2$). A curve with $j(E_w) \in \mathbb{F}_{p^2}$ admits the exact degree-3 Weil-descent / Frobenius splitting over the proper subfield $\mathbb{F}_{p^2}$.
- **Exact $2$-isogeny graph:** For each $j$-invariant, $\mathbb{F}_{p^6}$-rational $2$-isogenous neighbors are computed as the roots of the classical modular polynomial $\Phi_2(j, Y) \in \mathbb{F}_{p^6}[Y]$ (degree 3 in $Y$). Shortest-path distance $d_{\mathrm{walk}}$ is found by BFS (proven optimal in `lean/Fp6JvWalk.lean`) `[pcc:unverified]`.
- **Explicit Vélu chain:** Along a shortest path $j_0 \to j_1 \to \dots \to j_d$, each step finds a rational $2$-torsion point $(e, 0)$ of $E_k$ whose Vélu $2$-isogeny $\phi_k: E_k \to E_{k+1}$ lands on $j_{k+1}$, and pushes $(G, Q) \mapsto (\phi_d \circ \dots \circ \phi_1(G), \phi_d \circ \dots \circ \phi_1(Q))$. DLP invariance for $\gcd(2^d, r) = 1$ is proven in `lean/Fp6JvWalk.lean` `[pcc:unverified]`.

## Experimental Arms

1. **Part A — Walk-Distance & Weak-Class Census (`p in {7, 11, 13, 17}`):**
   - **Random ordinary census:** Sample $N_{\mathrm{rand}}$ uniform ordinary full-$2$-torsion curves over $\mathbb{F}_{p^6}$ (`N=500` for `p=7`, `N=400` for `p=11`, `N=300` for `p=13`, `N=200` for `p=17`). Run BFS (capped at `256` vertices per component) to record the exact fraction containing a weak curve ($j \in \mathbb{F}_{p^2}$).
   - **Stratified weak-class component census:** Root BFS at $N_{\mathrm{cls}}$ distinct ordinary full-$2$-torsion weak curves $j_0 \in \mathbb{F}_{p^2}$ (`N=24` for `p=7`, `N=32` for `p=11`, `N=32` for `p=13`, `N=24` for `p=17`). For every vertex in each component (up to cap `256`), record its exact shortest-path distance $d_{\mathrm{walk}}$ to the nearest weak vertex in the component (`min, median, p95, max`) and whether it has full rational $2$-torsion. Measure the exact `walk_fpm` on sampled full-$2$-torsion vertices at $d_{\mathrm{walk}} \ge 1$.
2. **Part B — Cold End-to-End JV Sieve + LA vs `cyclefree_pollard_rho` (`p in {7, 11, 13}`):**
   - On weak-class targets $(E, G, Q)$ with $d_{\mathrm{walk}} \ge 1$ and odd prime subgroup order $r$ (largest prime factor of $|E(\mathbb{F}_{p^6})| / N_2$, coprime to $2$):
     - **Arm JV:** Full cold `walk_fpm` (BFS + Vélu chain + push $(G, Q)$) + cold `sieve_fpm` (build $\mathbb{F}_{p^2}$-coordinate factor base $\mathcal{B} \subset \langle G_w \rangle$ cold via cofactor clearing, collect exact verified $(u, v, \pm P_i, \pm P_j)$ relations over $\mathbb{Z}_r$) + cold `la_fpm` (iterative $2$-core pruning protecting `col_G`/`col_Q`, then exact sparse Gaussian elimination over $\mathbb{F}_r$ with `col_G`-pivot elimination) `[pcc:unverified]`.
     - **Arm Rho:** Matched `cyclefree_pollard_rho` (Brent cycle detection with deterministic `r`-additive step table on $\langle G \rangle$, identical `FPM` counter) on the exact same $(E, G, Q)$ target.
   - **Controls:**
     - **Planted weak-curve positive control:** $d_{\mathrm{walk}} = 0$ ($E = E_w$) verifying JV pipeline recovers `[x_secret]G = Q` directly with zero walk cost.
     - **A/A replicate control:** Two independent RNG seeds per prime on the JV arm and Rho arm confirming consistent recovery and variance.
   - **Correctness requirement:** `100%` exact blind recovery `[x_recovered]G == Q` on every solved instance.

## Pre-Registered Falsifier

The experiment triggers a **falsifier / signal** if EITHER:
1. **Teske trapdoor signal:** $\ge 10\%$ of sampled weak-class full-$2$-torsion curves have $d_{\mathrm{walk}} > 4$ $2$-isogeny steps, OR mean `walk_fpm` exceeds `10%` of mean JV sieve `FPM` (`walk_fpm / sieve_fpm > 0.10`), OR
2. **JV advantage signal:** Total cold JV pipeline `FPM` (`walk_fpm + sieve_fpm + la_fpm`) is strictly less than matched `cyclefree_pollard_rho` `FPM` at $p \ge 11$.

Otherwise, the null conclusion holds: public `2`-isogeny walks into weak curves in these toy $\mathbb{F}_{p^6}$ classes are short and cheap relative to the sieve (no Teske trapdoor signal), and the naive cold JV sieve + LA does not beat `cyclefree_pollard_rho` at $p \ge 11$.
