# Protocol: `LEAD-ICB-oakley-quintic-tower` (`RQ-OAKLEY-264353`, `EXP-OAKLEY-2c0552`, `H-OAKLEY-602f93`, `H-OAKLEY-2fae30`) — Gaudry–Diem `n = 5` Point Decomposition on RFC 2409 Oakley EC2N Curves (`F_{2^{155}}` & `F_{2^{185}}`) vs GHS Genus-16 Transfer

Status: Frozen preregistration (Commit 1). Every empirical assertion is tagged `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

## 1. Research Question & Closure Discriminator

This study executes the exact open `next_action` of **`LEAD-ICB-oakley-quintic-tower`** (`RQ-OAKLEY-264353`, `EXP-OAKLEY-2c0552`, `H-OAKLEY-602f93`, `H-OAKLEY-2fae30`):

1. **Primary Closure Discriminator (Direct `n = 5` Gaudry–Diem vs GHS Genus-16 Transfer):** On RFC 2409 Oakley Well-Known Group 3 ($\mathbb{F}_{2^{155}} = \mathbb{F}_{(2^{31})^5}$, $152$-bit prime subgroup $r_3$) and Group 4 ($\mathbb{F}_{2^{185}} = \mathbb{F}_{(2^{37})^5}$, $183$-bit prime subgroup $r_4$), does fixed-$n = 5$ Gaudry–Diem point decomposition with subfield factor base $V = \mathbb{F}_{2^p}$ — via either (a) Gröbner bases (chained $S_3$, unchained $S_6$, or characteristic-2 Frobenius-square-reduced $\widetilde{S}_6$) or (b) SAT/CDCL — beat the GHS genus-16 Weil-descent transfer route (`+1.1` bits over rho on Group 3, `+10.9` bits over rho on Group 4 `[pcc:unverified]`), or is direct $n = 5$ decomposition dominated by GHS genus-16 across `M0` (time-only), `M1` (mesh AT), and `M2` (`TxM`)?
2. **Chained $S_3$ vs Unchained $S_6$ & Characteristic-2 Frobenius-Square Reduction at $n = 5$:**
   - Execute the exact Stage-0 `EXP-OAKLEY-2c0552` / `H-OAKLEY-2fae30` quadruple identity control on $y^2 = x^3 + x + 1 / \mathbb{F}_{17}$ ($17^4 = 83{,}521$ ordered quadruples) plus the characteristic-2 quintic-tower $n = 5$ chain-vs-sum identity check.
   - Derive the exact characteristic-2 symmetric summation polynomial $S_6(E_1, \dots, E_6, b)$ and $S_6(e_1, e_2, e_3, e_4, e_5; x_R, b)$ from the Riemann-Roch interpolation equations on $y^2 + xy = x^3 + b$ over $\mathbb{F}_2$, testing programmatically whether $(e_1, e_2, e_3, e_4)$ have strictly even exponents (yielding an exact Frobenius-square bijection $(u_1, u_2, u_3, u_4, e_5) = (e_1^2, e_2^2, e_3^2, e_4^2, e_5)$ dropping quotient dimension $16\times$ from $D_5 = 2^{20}$ to $D_{5,\text{red}} = 2^{16}$, analogous to `#3482`'s $8\times$ drop on $S_5$).
   - Run `msolve 0.11.0` F4 on identical instance bytes comparing `chained_s3` vs `sym_pair_chain_s3` vs `unchained_s6` vs `frob_s6_red` over Boolean Weil restrictions at $p \in \{2, 3, 4\}$ ($\mathbb{F}_{2^{10}}, \mathbb{F}_{2^{15}}, \mathbb{F}_{2^{20}}$), AND measure the exact $\mathbb{F}_q$-independent algebraic Gröbner ladder (`n = 3` $S_4/\widetilde{S}_4$, `n = 4` $S_5/\widetilde{S}_5$, and `n = 5` 1-variable-specialized slice $\widetilde{S}_6|_{e_5 = c}$ vs $S_6|_{e_5 = c}$) in both `msolve 0.11.0` and native zero-dependency Rust F4 to calibrate exact $K_5$.
3. **Live SAT/CDCL Arm (`cadical` & `kissat`) on $E / \mathbb{F}_{2^{5p}}$ (`V = \mathbb{F}_{2^p}`, `p in {2, 3, 4, 5}`):**
   - Emit exact Tseitin CNF encodings of the chained $S_3$ decomposition system for $n = 5$ (primary) and $n = 3$ (nearby-object bridge per `H-OAKLEY-602f93`), plus a size-matched random $p$-dim $\mathbb{F}_2$-subspace $V_{\text{rand}}$ control at $p \in \{2, 3\}$, and solve with bounded `cadical` and `kissat`.
   - Verify `100%` witness correctness on $E(\mathbb{F}_{2^{5p}})$ for planted-SAT draws and `0%` false-SAT on certified-UNSAT draws; fit OLS $\log_2(\text{conflicts})$ and $\log_2(\text{decisions})$ vs $p$ against `q^4 = 2^{4p}` (`H-OAKLEY-602f93`) and `q^{8/5} = 2^{1.6p}` (Gaudry–Diem asymptotic), computing the exact SAT-vs-Gröbner crossover $p^*$.
4. **Prime-Field Non-Transfer (`transfers_to_prime_field_fp: false`):** Verify zero transfer to `secp256k1`, `NIST-P256`, and prime-degree binary curves `c2tnb191..431`.

## 2. Experimental Panels

All executable code is zero-dependency `#![forbid(unsafe_code)]` Rust with strict bounded loop caps and total `benchrec` wall time $< 45\text{ s}$ (target $< 25\text{ s}$), using only public RFC 2409 Oakley parameters and public synthetic toy curves.

### Panel 1 — RFC 2409 Oakley Group 3 (`F_{2^{155}}`) & Group 4 (`F_{2^{185}}`) Exact Parameter Audit
- Verify irreducibility of $f_{155}(u) = u^{155} + u^{62} + 1$ and $f_{185}(u) = u^{185} + u^{69} + 1$ over $\mathbb{F}_2$ via exact Rabin polynomial irreducibility testing.
- Verify exact RFC 2409 group orders `#E_3 = 12 * r_3` (`r_3` 152-bit prime) and `#E_4 = 4 * r_4` (`r_4` 183-bit prime), exact Hasse traces, deterministic Miller–Rabin primality of $r_3, r_4$, exact lift of RFC 2409 generators $x_G = \text{0x7b}$ (Group 3) and $x_G = \text{0x18}$ (Group 4), and exact group-law verification `[#E] * G = O`, `[r] * ([cof] * G) = O`, `[cof] * G != O`.
- Verify quintic tower structure ($155 = 5 \cdot 31$, $185 = 5 \cdot 37$): confirm $b^{2^p} \neq b$ and $b^{2^5} \neq b$ (curves are non-Koblitz and not defined over $\mathbb{F}_{2^p}$ or $\mathbb{F}_{2^5}$), compute the exact GHS Artin–Schreier magic number $m(E) = \dim_{\mathbb{F}_2} \text{span}_{\mathbb{F}_2}\{\sigma^i(b^{1/2}) : 0 \le i < 5\}$ under $\sigma(x) = x^{2^p}$ and exact GHS genus $g = 2^{m-1}$, confirm structural non-existence of an $\mathbb{F}_{2^p}$-rational curve subgroup vs the $V = \mathbb{F}_{2^p}$ $x$-coordinate subfield factor base ($|V| = 2^p$), and verify `transfers_to_prime_field_fp: false` (`secp256k1`, `NIST-P256`, `c2tnb191/239/359/431`).

### Panel 2 — Chained `S_3` vs Unchained `S_6` & Frobenius-Square Reduction at `n = 5`
- **Stage-0 Identity (`EXP-OAKLEY-2c0552` / `H-OAKLEY-2fae30`):** Exhaustive sweep over all $17^4 = 83{,}521$ ordered quadruples on $y^2 = x^3 + x + 1 / \mathbb{F}_{17}$ checking `disagreement_count == 0`, plus characteristic-2 $n = 5$ chain-vs-$S_6$-vs-$\widetilde{S}_6$ identity verification across $p \in \{2, 3, 4\}$.
- **Symbolic $S_6$ Derivation & Frobenius Parity Audit:** Derive exact $S_6(E_1..E_6, b)$ and $S_6(e_1..e_5; x_R, b)$ from first principles over $\mathbb{F}_2$ in Rust; verify term counts, exact degree `16` in each $x_i$, even-exponent parity of $(e_1, e_2, e_3, e_4)$, and `100%` vanishing on planted decompositions vs `0%` false-vanishing on random targets.
- **Identical-Bytes `msolve 0.11.0` Head-to-Head (`p in {2, 3, 4}`):** Construct explicit quintic towers $\mathbb{F}_{2^{5p}} / \mathbb{F}_{2^p}$ (`p = 2, 3, 4`, $\mathbb{F}_{2^{10}}, \mathbb{F}_{2^{15}}, \mathbb{F}_{2^{20}}$) with non-subfield $b \notin \mathbb{F}_{2^p}$. On identical planted-SAT and certified-UNSAT targets, run `msolve 0.11.0` (`boolean`, bounded per-call timeout) on: (1) `chained_s3` ($20p$ vars), (2) `sym_pair_chain_s3`, (3) `unchained_s6` ($5p$ vars), and (4) `frob_s6_red` ($5p$ vars), checking `100%` answer agreement and exact `E(F_{2^{5p}})` witness verification.
- **$\mathbb{F}_q$-Independent Algebraic Ladder (`n = 3, 4, 5` Slice) & `K_5` Calibration:** Cross-verify native zero-dep Rust F4 against `msolve 0.11.0` (`2^4` / `2^8`) on $n = 3$ ($S_4$ vs $\widetilde{S}_4$, $D_3 = 64 \to 16$), $n = 4$ ($S_5$ vs $\widetilde{S}_5$, $D_4 = 4096 \to 512$), and the $n = 5$ 1-variable-specialized slice $\widetilde{S}_6(u_1..u_4; e_5 = c)$ vs $S_6(e_1..e_4; e_5 = c)$. Combine exact weighted Hilbert series $H_{\text{red}}(t) = (1 - t^{16})^5 / ((1 - t^2)^4 (1 - t))$ ($D_{5,\text{red}} = 2^{16} = 65{,}536$ vs $D_5 = 2^{20} = 1{,}048{,}576$), empirically measured multiplication-matrix density $\rho_{\text{nnz}}$, and measured Oakley point-addition $\mathbb{F}_q$-mult counts to pin exact $K_5$ (sparse-FGLM and dense-FGLM, both unreduced and Frobenius-reduced).

### Panel 3 — Live SAT / CDCL Arm (`cadical` & `kissat`) on `E / F_{2^{5p}}` (`p in {2, 3, 4, 5}`)
- Emit exact DIMACS Tseitin CNF encodings of the chained $S_3$ system over $\mathbb{F}_{2^{5p}}$ with $V = \mathbb{F}_{2^p}$ for $p \in \{2, 3, 4, 5\}$ ($\mathbb{F}_{2^{10}}, \mathbb{F}_{2^{15}}, \mathbb{F}_{2^{20}}, \mathbb{F}_{2^{25}}$) for both $n = 5$ (primary, planted-SAT and certified-UNSAT) and $n = 3$ (chained-$S_3$ nearby-object bridge), plus size-matched random $p$-dim $\mathbb{F}_2$-subspace $V_{\text{rand}}$ controls at $p \in \{2, 3\}$.
- Run bounded `cadical` and `kissat`, checking `100%` witness correctness on $E(\mathbb{F}_{2^{5p}})$ for all SAT outputs and `0%` false-SAT on certified-UNSAT draws (independently certified by exhaustive Rust search at $p = 2, 3$).
- Fit exact OLS slopes $\log_2(\text{conflicts})$ and $\log_2(\text{decisions})$ vs $p$ and compute exact SAT-vs-Gröbner crossover $p^*$.

### Panel 4 — Three-Metric (`M0`, `M1`, `M2`) Pricing vs GHS Genus-16 Transfer & Matched Rho
- Price on Oakley Group 3 ($\mathbb{F}_{2^{155}}$, $r_3 \approx 2^{152}$) and Group 4 ($\mathbb{F}_{2^{185}}$, $r_4 \approx 2^{183}$) across `M0` (time-only), `M1` (mesh AT), and `M2` (`TxM` vs vOW `6nW` & `MM-1`):
  1. Matched Pollard rho / vOW baseline,
  2. GHS genus-16 transfer (`+1.1` bits Group 3, `+10.9` bits Group 4 on `M0` + exact genus-16 GTTD memory for `M1`/`M2`),
  3. Direct $n = 5$ Gaudry–Diem Frobenius-reduced $\widetilde{S}_6$ ($D_{5,\text{red}} = 2^{16}$, Sparse-FGLM & Dense-FGLM, with and without 2LP),
  4. Direct $n = 5$ Gaudry–Diem unreduced $S_6$ ($D_5 = 2^{20}$, Sparse-FGLM & Dense-FGLM),
  5. Direct $n = 5$ SAT arm ($2^{4p}$ affine-core lower bound and fitted CDCL slope).
- Compute exact break-even $K_5^*$ thresholds against GHS genus-16 and matched rho, and issue the binary closure verdict for `LEAD-ICB-oakley-quintic-tower`.

### Panel 5 — Core Lean 4 Formalization (`lean/BinOakleyQuinticN5.lean`)
- Toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, $\ge 32$ theorems, `0 sorry`, standard axioms only (`#print axioms` verified).

## 3. Invalidation & Stopping Rules
- Any failure of RFC 2409 Oakley Group 3/4 polynomial irreducibility, primality of $r_3, r_4$, or `[r] * ([cof] * G) == O` invalidates Panel 1.
- Any `EXP-OAKLEY-2c0552` disagreement $> 0$, any native-vs-`msolve` discrepancy on $d_{\text{solv}}$ or $D$, or any false SAT witness on $E(\mathbb{F}_{2^{5p}})$ invalidates Panels 2–3.
- Any `sorry` or non-standard axiom in `lean/BinOakleyQuinticN5.lean` invalidates Panel 5.
- Total `benchrec` wall time must remain strictly $< 45\text{ s}$.
