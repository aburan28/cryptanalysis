# Protocol: Wave 49D — Binary Koblitz `tau`-Horner Chain (`LEAD-ICB-tau-horner-chain`) and Exact `g = 1..6` Over-`F_2` Honda–Tate / Couveignes–Lercier Weil-Polynomial Census (`LEAD-ICB-nonlinear-frob-stable-bases`)

- **Study directory:** `research/bin_tau_horner_couveignes_20261225/`
- **Branch:** `research/bin-tau-horner-couveignes-20261225`
- **Date frozen:** `2026-12-25`
- **Leads addressed:** `LEAD-ICB-tau-horner-chain` (`IDEA-20261018-f2cd4d`, `H-FROB-855915`) and `LEAD-ICB-nonlinear-frob-stable-bases` (`H-FROB-ff99bf`, `EV-FROB-a85eaf`, `EV-BINSTD-2d41c3`).
- **Scope & transfer:** Synthetic public binary curves over $\mathbb{F}_{2^n}$ ($n \in \{17, 19, 23\}$) and exact algebraic Weil-polynomial enumeration over $\mathbb{F}_2$ ($g \in \{1..6\}$). No deployed-curve key recovery, no prime-field transfer (`transfers_to_prime_field_fp: false`). Every empirical quantity carries `[pcc:unverified]`.

---

## 1. Scientific Questions

1. **Q1 (`LEAD-ICB-tau-horner-chain` / `IDEA-20261018-f2cd4d`):**
   Does $\tau$-Horner decomposition ($R = \tau^{m-1} P_1 + \dots + \tau P_{m-1} + P_m$ over one factor base $F$) yield a genuine $m!$ saving in cost per distinct relation over symmetry-broken unordered chains, OR is the saving merely:
   - $1.0\times$ (zero gain) against full-$m!$ symmetry breaking in $m$-coordinate / MITM search, and
   - $\approx 1/m$ (not $1/m!$) in $(m-1)$-enumerated table-lookup search, where the **identical** $1/m$ ratio is achieved on size-matched **ordinary non-Koblitz binary curves** $E_{\mathrm{ord}} / \mathbb{F}_{2^n}$ using fixed scalar multipliers $(c_1, \dots, c_m)$ (proving the effect is asymmetric-weight accounting, NOT $\tau$-specific, and never closes the gap to matched $\sqrt{2n}$-quotiented Pollard rho)?

2. **Q2 (`w = 2` Frobenius-Stable Hamming Ball Orbit-Repeat Penalty):**
   On Koblitz curves $E_0, E_1 / \mathbb{F}_{2^n}$ at $n \in \{17, 19\}$, comparing a Frobenius-stable normal-basis weight-$\le 2$ Hamming ball $B_{\le 2}^{\mathrm{norm}}$ against 20 size-matched random-basis weight-$\le 2$ balls $B_{\le 2}^{\mathrm{rand}}$:
   - Does $B_{\le 2}^{\mathrm{norm}}$ show higher raw relation yield $P_{\mathrm{sys}}$ while losing net efficiency on **independent linear-algebra rank / complete DLP solves** due to Frobenius-orbit repeats (when orbit-quotienting is not separately built to cancel the repeat penalty)?

3. **Q3 (Exact Exhaustive `g = 1..6` Over-$\mathbb{F}_2$ Honda–Tate / Couveignes–Lercier Census):**
   Which dimensions $g \in \{1, 2, 3, 4, 5, 6\}$ admit an abelian variety $A / \mathbb{F}_2$ with $131 \mid \#A(\mathbb{F}_2) = P_A(1) = h_A(3)$ (`ECC2K-130`) or $163 \mid \#A(\mathbb{F}_2)$ (`K-163`)?
   - Complete the previously blocked $g = 6$ unfiltered AND filtered exact census (clearing `EV-FROB-a85eaf` / `EV-BINSTD-2d41c3` `IMP-H1`), cross-checking unfiltered totals against LMFDB (`5, 35, 215, 1645, 14325, 164937` `[pcc:unverified]`),
   - Certify every candidate with **exact integer + $\mathbb{Z}[\sqrt{2}]$ Sturm root-counting** (zero floating-point acceptance decisions, `ambiguous_count == 0`),
   - Filter every $131$- and $163$-hit by exact Honda–Tate $2$-adic Newton polygon (ordinary vs non-ordinary, $2$-rank), $\mathbb{Q}$-irreducibility (simple vs split), and necessary Jacobian point-count condition ($a_r \ge 0$ for $1 \le r \le g$), AND price the Couveignes–Lercier algebraic-group membership degree / Kummer embedding dimension ($2^g - 1$) against matched $\sqrt{2n}$-quotiented Pollard rho at $n = 131$.

---

## 2. Experimental Design

### Panel 1A — `tau`-Horner vs Symmetry-Broken vs Plain Chains
- **Curves:**
  - Koblitz $E_0, E_1 / \mathbb{F}_{2^n}$: $y^2 + xy = x^3 + a x^2 + 1$ ($a \in \{0, 1\}$) for $n \in \{17, 19, 23\}$ using deterministic irreducible pentanomials/trinomials over $\mathbb{F}_2$:
    - $n = 17$: $t^{17} + t^3 + 1$
    - $n = 19$: $t^{19} + t^5 + t^2 + t + 1$
    - $n = 23$: $t^{23} + t^5 + 1$
  - Size-matched ordinary non-Koblitz binary curves $E_{\mathrm{ord}} / \mathbb{F}_{2^n}$: $y^2 + xy = x^3 + a_{\mathrm{ord}} x^2 + b_{\mathrm{ord}}$ with $b_{\mathrm{ord}} \notin \mathbb{F}_2$ selected deterministically from `SEEDS.json` to have a prime subgroup order $r_{\mathrm{ord}}$ within $2\times$ of $r(E_1 / \mathbb{F}_{2^n})$ and cofactor $\in \{2, 4\}$.
- **Cells & matched factor-base core sizes:**
  - $m = 2$: $(n, \ell) \in \{(17, 8), (19, 9), (23, 10)\}$ where $V \subset \mathbb{F}_{2^n}$ is a deterministic $\mathbb{F}_2$-subspace of dimension $\ell$ giving factor base $F = \{P \in \langle G \rangle : x(P) \in V,\; \text{canonical } y/x \text{ sign}\}$ (exact cardinality $|F|$ matched between Koblitz and ordinary curves by trimming or choosing $\ell$ identically).
  - $m = 3$: $(n, \ell) \in \{(17, 6), (19, 6), (23, 7)\}$.
- **Three matched relation-collection arms per cell (identical targets $R_t = [a_t]G + [b_t]Q$ from `SEEDS.json`):**
  1. `plain_ordered_chain`: iterates ordered $(m-1)$-tuples $(i_1, \dots, i_{m-1}) \in \{0, \dots, |F|-1\}^{m-1}$, tests $P_m = R - \sum_{k=1}^{m-1} P_{i_k} \in F$. Counts raw hits, distinct unordered relation vectors, and total group-op probes.
  2. `symmetry_broken_chain`: iterates canonical non-decreasing $(m-1)$-tuples $0 \le i_1 \le \dots \le i_{m-1} < |F|$, tests $P_m = R - \sum_{k=1}^{m-1} P_{i_k} \in F$ with $i_{m-1} \le i_m$. Also reports the exact **full-$m!$ SB reference** (dividing $m$-coordinate work by $m!$).
  3. `tau_horner_chain` (Koblitz) / `ord_horner_chain` (ordinary null): iterates ordered $(m-1)$-tuples $(i_1, \dots, i_{m-1})$, tests $P_m = R - (\phi^{m-1} P_{i_1} + \dots + \phi P_{i_{m-1}}) \in F$, where $\phi = \tau$ (Frobenius) on Koblitz curves and $\phi = [2]$ (doubling, or fixed invertible scalar $c \notin \{0, \pm 1\}$) on ordinary curves.
- **Metrics recorded (all deterministic & exact-counted):**
  - Distinct linearly independent relations per $1{,}000$ target trials (rank verified via exact Gaussian elimination $\pmod r$).
  - Group-op probes per distinct relation (and per full-rank linear-algebra solve with exact DLP recovery $Q = [k]G$ verified by group replay on $n = 17, 19$).
  - Cost ratio $\text{cost}(\text{horner}) / \text{cost}(\text{symmetry\_broken})$ with 95% deterministic bootstrap confidence intervals (`B = 1000` resamples from frozen seed).
  - Ordinary-curve non-specificity ratio: $\frac{\text{ratio}_{\text{Koblitz}}}{\text{ratio}_{\text{ordinary}}}$.
  - Whole-solve $S = \text{total\_ops} / \sqrt{r}$ and exact gap in bits $\log_2(S / S_\rho)$ against matched $\sqrt{2n}$-quotiented Koblitz Pollard rho ($S_\rho = \sqrt{\pi / (4n)}$ on Koblitz, $\sqrt{\pi / 4}$ on ordinary curves).

### Panel 1B — `w = 2` Frobenius-Stable Normal-Basis Hamming Ball vs Random-Basis Ball
- **Cells:** Koblitz $E_0, E_1 / \mathbb{F}_{2^n}$ at $n \in \{17, 19\}$.
- **Factor bases:**
  - `stable_ball`: weight-$\le 2$ Hamming ball $B_{\le 2}^{\mathrm{norm}}$ in a verified normal basis of $\mathbb{F}_{2^n}/\mathbb{F}_2$ ($|B_{\le 2}| = n(n+1)/2$, i.e. $153$ at $n=17$, $190$ at $n=19$), taking all subgroup points with $x(P) \in B_{\le 2}^{\mathrm{norm}}$ (Frobenius-stable by construction: $\tau(F) = F$).
  - `random_ball`: $20$ independent deterministic invertible $\mathbb{F}_2$-linear images $M \cdot B_{\le 2}$ ($M \in \mathrm{GL}_n(\mathbb{F}_2)$ from `SEEDS.json`), exact same weight-$\le 2$ cardinality and sparsity, non-stable under $\tau$.
- **Measurements:**
  - Exact sumset coverage $P_{\mathrm{sys}} = |\{P_1 + P_2 : P_1, P_2 \in F\}| / r$ (raw yield),
  - Exact Frobenius-orbit repeat fraction among collected relations,
  - Independent linear-algebra rank per $1{,}000$ trials (both un-folded $|F|$-column matrix and $\tau$-orbit-folded $|F|/n$-column matrix),
  - Complete DLP solve ops (collection + exact modular Gaussian elimination, verified $Q = [k]G$) and pooled $\log_2(\text{stable}/\text{random})$ cost difference with 95% bootstrap CI.

### Panel 2 — Exact Exhaustive `g = 1..6` Over-$\mathbb{F}_2$ Weil-Polynomial & Honda–Tate Census
- **Representation:** Real Weil polynomial $h(x) = x^g + b_1 x^{g-1} + \dots + b_g \in \mathbb{Z}[x]$ with $P_A(T) = T^g h(T + 2/T)$ and $\#A(\mathbb{F}_2) = P_A(1) = h(3)$.
- **Candidate generation:** Recursive Rolle-derivative branch-and-bound on $f_k(x) = h^{(g-k)}(x)$ ($k = 1 \dots g$) with conservative safety slack ($\ge 1$ integer unit on both ends of every interval $[L_k, U_k]$) so NO valid integer vector $(b_1, \dots, b_g)$ can be pruned.
- **Exact certification (zero floats):**
  - Strip all exact integer factors of $(x^2 - 8)$ (minimal polynomial of $\pm 2\sqrt{2}$).
  - Compute exact primitive integer square-free part $s(x) = \tilde{h}(x)/\gcd(\tilde{h}, \tilde{h}') \in \mathbb{Z}[x]$ and its primitive integer Sturm sequence $S_0, \dots, S_t \in \mathbb{Z}[x]$ using arbitrary-precision signed `BigInt`.
  - Evaluate exact signs of $S_j(\pm 2\sqrt{2}) \in \mathbb{Z}[\sqrt{2}]$ via pure integer comparison of $A^2$ vs $2 B^2$.
  - Accept iff $V(-2\sqrt{2}) - V(+2\sqrt{2}) = \deg(s)$. Guaranteed `ambiguous_count = 0`.
- **Positive completeness controls:**
  - Unfiltered counts at $g = 1, 2, 3, 4, 5, 6$ MUST match LMFDB `5, 35, 215, 1645, 14325, 164937` `[pcc:unverified]` identically.
  - Stage-2 modulus controls: `5 | h(3)` at $g = 1$ (1 hit), `1 | h(3)` equals unfiltered total at every $g = 1..6$.
- **Target filters & Honda–Tate diagnostics:**
  - Exact counts and full classification for `131 | h(3)` (`ECC2K-130`) and `163 | h(3)` (`K-163`) at every $g \in \{1..6\}$.
  - For every hit: exact $P_A(T)$ coefficients, $2$-adic Newton-polygon slopes, $2$-rank, ordinarity ($2 \nmid a_g$), $\mathbb{Q}$-irreducibility (simple vs split), curve point counts $N_r$ and place counts $a_r$ for $r = 1..g$ (necessary-only Jacobian check), and Couveignes–Lercier Kummer embedding dimension $2^g - 1$ / membership degree comparison against matched $\sqrt{2n}$-rho.

### Panel 3 — Zero-Dependency Core Lean 4 Formalization (`lean/BinTauHornerCouveignes.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only (`propext`, `Classical.choice`, `Quot.sound`).
- Formalize $\ge 32$ theorems covering:
  1. Exact $\tau$-Horner vs plain vs symmetry-broken cost-per-relation algebraic identities ($m!$, $1/m$, $1.0\times$ full-SB, and non-$\tau$ multiplier invariance),
  2. Frobenius-stable orbit partition & orbit-collapse rank bounds + $B_{\le 2}$ cardinality/orbit counts,
  3. Exact $P_A(1) = h(3)$ identity for $g = 1..6$, Pell-number exact integer ceilings $\lfloor (3+2\sqrt{2})^g \rfloor = 2 X_g - 1 \in \{5, 33, 197, 1153, 6725, 39201\}$, $g=1, 2$ impossibility for $131$, and exact $\mathbb{Z}[\sqrt{2}]$ sign-test soundness,
  4. Prime-field non-transfer (`transfers_to_prime_field_fp = false`: Frobenius is the identity on $\mathbb{F}_p$).

---

## 3. Instrumentation, Controls, and Runtime Budget

- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate in `native/`, strict bounded loop caps on all searches/solvers.
- **Runtime budget:** Total `benchrec` wall time strictly `< 45 s` (target `< 25 s`).
- **Verification:** `cargo test --release`, `cargo clippy --all-targets -- -D warnings` (0 warnings), `lake build` (`0 sorry`), `benchrec.py` (`commit_dirty: false`), `otto audit --reverify` (exit `0`), `otto lint-prose`, `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
- **Disallowed edits:** `SEEDS.json` is frozen in Commit 1 and never modified thereafter. No `PCC-*` IDs are minted.
