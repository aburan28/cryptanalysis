# Protocol: Wave 57C (`PRIME-TWOCORE-COLG-WIEDEMANN-20261225`)

**Experiment ID:** `EXP-PTCW-001`  
**Study ID:** `PRIME-TWOCORE-COLG-WIEDEMANN-20261225`  
**Target Lead:** `LEAD-ICE-two-core-colg-pivot-extraction`  
**Status:** Preregistered (Commit 1, frozen prior to code execution)

## 1. Scientific Question & Scope

This study directly resolves `LEAD-ICE-two-core-colg-pivot-extraction` by executing its exact `next_action`:

> Implement streaming union-find / 2-core `G`-`Q` connectivity detection paired with sparse Wiedemann `col_G`-solvability stopping in the medium-scale Pure-IC harness (`|B| in [256..16,384]`) and measure total cold relation-collection + LA work against `rank == |B| + 1` full-saturation stopping on identical seeded relation streams.

We answer four falsifiable questions across four independent panels:

- **Q1 (Medium-Scale Percolation vs Full Saturation, Panel 1):** On identical seeded weight-$m$ ($m \in \{2, 3\}$) relation streams over the prime field $\mathbb{F}_n$ ($n = 2^{31} - 1$) across $|B| \in \{256, 512, 1024, 2048, 4096, 8192, 16384\}$ ($8$ replicates per cell), how much does streaming 2-core leaf-peeling + sparse Wiedemann `col_G`-pivot stopping (`Arm B`) reduce relation count $R$, pruned matrix dimension $|V_{\mathrm{2core}}|$, MatVec count, $\mathbb{F}_n$ ops, and charged LA wall time relative to `rank == |B| + 1` full-saturation stopping (`Arm A`), while verifying $100\%$ of extracted kernel vectors (`A * v == 0 (mod n)` and `-v[col_Q] / v[col_G] == k (mod n)`) [pcc:unverified]?
- **Q2 (Live Prime-Field $E(\mathbb{F}_p)$ Pure-IC & Exponent Invariance, Panel 2):** On live scalar-blind prime-field elliptic curve index calculus over $18$ ordinary prime-order curves ($14\text{..}22$ bits, $j \neq 0, 1728$, $4$ targets/curve = $72$ targets, both $m = 2$ and $m = 3$), what real relation-count and collection-op speedup does `2-core col_G-pivot + Wiedemann` achieve over `full_saturation` on identical candidate streams, and does the OLS scaling exponent $\alpha$ of $\log_2(\text{total\_ops})$ vs $\log_2(N)$ remain strictly $\ge 0.50$ (losing to matched negation-map Pollard rho) [pcc:unverified]?
- **Q3 (Matched $\mathbb{F}_p^*$ Multiplicative Positive Control, Panel 3):** When the identical streaming 2-core peeling + sparse Wiedemann `col_G`-pivot solver is attached to a genuine sub-rho smoothness oracle ($\mathbb{F}_p^*$ smooth-base index calculus over $12$ safe primes $24\text{..}34$ bits, $3$ targets/prime = $36$ targets), does it deliver both $100\%$ verified $g^{k_{\mathrm{rec}}} \equiv h \pmod p$ solves, substantial 2-core relation savings, and a sub-rho OLS scaling exponent $\alpha < 0.50$ [pcc:unverified]?
- **Q4 (Constructive Lean 4 Formal Certification, Panel 4):** Can the exact `col_G`-pivot kernel extraction theorem, exact 2-core degree-$\le 1$ leaf-peeling equivalence theorem (zero false positives, zero false negatives), full-saturation coverage necessity theorem, sparse-Wiedemann preconditioning & Krylov soundness theorems, coupon-collector vs percolation $\Omega(\log |B|)$ separation, and prime-field exponent conservation theorem be constructively proved in zero-dependency core Lean 4 (`v4.34.1`, $\ge 55$ theorems, `0 sorry`, standard axioms only) [pcc:unverified]?

## 2. Exact Algebraic Convention

Every relation row over $\mathbb{F}_n$ ($n$ odd prime) has $|B| + 2$ columns ordered as:
- columns $0, \dots, |B| - 1$: factor-base elements $B_0, \dots, B_{|B|-1}$ with discrete logs $z_i = \mathrm{dlog}_G(B_i) \in \mathbb{F}_n$;
- column $|B|$ (`col_G`): generator $G$ with entry $c_G$;
- column $|B| + 1$ (`col_Q`): target $Q = [k]G$ with entry $c_Q$.

Each relation encodes the exact group identity:
$$[c_G]G - [c_Q]Q + \sum_{j=1}^{m} e_j B_{i_j} = \mathcal{O}$$
so the true discrete-log vector $z = (z_0, \dots, z_{|B|-1}, 1, -k)^T \in \mathbb{F}_n^{|B|+2}$ satisfies $A z \equiv 0 \pmod n$.

Consequently:
1. Any right-kernel vector $v \in \ker_{\mathbb{F}_n}(A_{\mathrm{sub}})$ proportional to $z$ satisfies $A_{\mathrm{sub}} v \equiv 0 \pmod n$ and recovers $k \equiv -v[\mathrm{col}_Q] \cdot v[\mathrm{col}_G]^{-1} \pmod n$.
2. Any left-kernel `col_G`-pivot row $\rho = \lambda^T A_{\mathrm{sub}} = (0, \dots, 0 \mid c_G^*, c_Q^*)$ vanishes on all factor-base columns and satisfies $c_G^* - c_Q^* k \equiv 0 \pmod n$, uniquely certifying $k \equiv c_G^* \cdot (c_Q^*)^{-1} \pmod n$ (or equivalently, under the sign convention $c_Q' = -c_Q$ with $c_G G + c_Q' Q + \sum e_j B_{i_j} = \mathcal{O}$, $c_G^* + c_Q'^* k \equiv 0 \pmod n \implies k \equiv -c_G^* \cdot (c_Q'^*)^{-1} \pmod n$), **regardless of whether the factor-base columns have full rank $|B|$**.

## 3. Experimental Arms & Exact Stopping Rules

### Panel 1: Medium-Scale Paired Relation-Stream Benchmark (`|B| in {256..16384}`)
- **Modulus:** Mersenne prime $n = 2^{31} - 1 = 2147483647$.
- **Parameters:** $|B| \in \{256, 512, 1024, 2048, 4096, 8192, 16384\}$, $m \in \{2, 3\}$, $8$ deterministic seeded replicates per $(|B|, m)$ cell ($112$ paired streams, $224$ end-to-end Wiedemann solves).
- **Stream generator:** For each replicate, sample planted discrete logs $z_i \in \mathbb{F}_n$ and target $k \in \mathbb{F}_n^\times$. Each stream relation draws $m$ distinct factor-base indices $(i_1, \dots, i_m)$ uniformly at random, signs $e_j \in \{+1, -1\}$, random nonzero $c_Q \in \mathbb{F}_n^\times$, and sets $c_G \equiv c_Q k - \sum_{j=1}^m e_j z_{i_j} \pmod n$ so $a_r \cdot z \equiv 0 \pmod n$ identically.
- **Arm A (`full_saturation_wiedemann`):** Stream relations until `rank(A) == |B| + 1` (requiring full coupon-collector coverage of all $|B|$ factor-base vertices plus zero isolated tree deficiencies and an excess-1 core). Extract a full-support $(|B|+1) \times (|B|+2)$ matrix and solve for the right-kernel vector $v$ via preconditioned sparse scalar Wiedemann + Berlekamp–Massey over $\mathbb{F}_n$. Verify $A_{\mathrm{sub}} v \equiv 0 \pmod n$ and $-v[\mathrm{col}_Q] / v[\mathrm{col}_G] \equiv k \pmod n$.
- **Arm B (`twocore_percolation_colg_wiedemann`):** On the **identical** relation stream, run streaming union-find (`m = 2`, tracking component edge surplus / cycle formation) and iterative 2-core leaf-peeling (`m = 2, 3`, peeling degree-$\le 1$ factor-base columns while preserving `col_G` and `col_Q`). Stop immediately at the first relation where the peeled 2-core has excess $r_c - v_c \ge 1$ (with nonzero `col_G, col_Q` support), extract the minimal excess-1 2-core submatrix $A_{\mathrm{core}}$ of dimension $(v_c + 1) \times (v_c + 2)$, and run preconditioned sparse scalar Wiedemann + Berlekamp–Massey over $\mathbb{F}_n$ to extract BOTH the right-kernel vector $v_{\mathrm{core}}$ (`A_core * v_core == 0`, `-v[col_Q]/v[col_G] == k`) and the dual `col_G`-pivot certificate (`lambda^T A_core` vanishes on all $v_c$ FB columns and recovers $k$).
- **Charged metrics:** Stopping relation counts $R_{\mathrm{full}}$, $R_{\mathrm{2core}}$, normalized thresholds $R / |B|$, reduction factor $R_{\mathrm{full}} / R_{\mathrm{2core}}$, pruned dimension ratio $|V_{\mathrm{2core}}| / |B|$, Wiedemann MatVec count, $\mathbb{F}_n$ op count, peeling ops, and per-solve single-thread wall time.

### Panel 2: Live Prime-Field $E(\mathbb{F}_p)$ Pure-IC (`14..22b`) vs Matched Pollard Rho
- **Curves:** $18$ deterministic prime-order ordinary curves ($2$ per bit length for $14, 15, 16, 17, 18, 19, 20, 21, 22$ bits), each verified prime $p$, prime order $N = \#E(\mathbb{F}_p)$, non-anomalous ($N \neq p$), $j(E) \notin \{0, 1728\}$.
- **Targets:** $4$ deterministic targets $Q = [k]G$ per curve ($72$ targets total).
- **Factor base & scalar-blind oracle:** First $|B|$ smallest $x$-coordinates on $E(\mathbb{F}_p)$ with canonical $y = \min(y, p - y)$ ($|B| = \max(24, \lfloor 0.9 \cdot p^{1/3} \rfloor)$ for $m = 2$ and $|B| = \max(24, \lfloor 0.7 \cdot p^{1/3} \rfloor)$ for $m = 3$). Build the scalar-blind pair table $\{\pm B_i \pm B_j : i < j\}$. Candidate points $R = [a]G - [b]Q$ are decomposed via exact pair-table lookup (`m = 2`) or shifted pair-table lookup $R \pm B_k$ with $k \notin \{i, j\}$ (`m = 3`). Every EC addition/doubling in setup and collection is charged honestly.
- **Arms:** (1) `E(F_p) full_saturation_IC` ($m = 2, 3$), (2) `E(F_p) twocore_colg_wiedemann_IC` ($m = 2, 3$) on the **identical** candidate stream, (3) matched negation-map $r$-adding ($r = 16$) Pollard rho.
- **Verification:** $100\%$ of all $360$ solves must satisfy $[k_{\mathrm{rec}}]G == Q$ on $E(\mathbb{F}_p)$.

### Panel 3: Matched $\mathbb{F}_p^*$ Multiplicative IC Positive Control (`24..34b` Safe Primes)
- **Groups:** $12$ deterministic safe primes $p = 2q + 1$ ($2$ per bit length for $24, 26, 28, 30, 32, 34$ bits), working in the order-$q$ quadratic-residue subgroup $\langle g \rangle \subset \mathbb{F}_p^*$, $3$ targets per prime ($36$ targets total).
- **Factor base:** First $|B|$ rational primes with $|B| \in \{40, 55, 75, 100, 130, 170\}$ respectively.
- **Oracle & Arms:** Scalar-blind trial-division smoothness test on $g^a h^{-b} \bmod p$, feeding the exact same streaming 2-core leaf-peeling + sparse Wiedemann `col_G`-pivot solver (`Arm B`) vs `full_saturation` (`Arm A`) on identical streams, plus matched order-$q$ Pollard rho.
- **Verification:** $100\%$ of all $108$ solves must satisfy $g^{k_{\mathrm{rec}}} \equiv h \pmod p$.

### Panel 4: Constructive Lean 4 (`v4.34.1`) Formal Verification
- Zero-dependency core Lean 4 crate (`lean/TwoCoreColGWiedemann.lean`), $\ge 55$ constructive proved theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only, `lake build` `< 15 s`.

## 4. Invalidation & Censoring Rules
- Any kernel verification failure (`A * v != 0`, recovered $k \neq k_{\mathrm{true}}$, $[k_{\mathrm{rec}}]G \neq Q$, or $g^{k_{\mathrm{rec}}} \not\equiv h \pmod p$) invalidates the run.
- Any modification to `SEEDS.json` after Commit 1 invalidates the preregistration.
- Any step exceeding its timeout is recorded as censored and never silently omitted.
- All empirical claims carry `[pcc:unverified]` and zero `PCC-*` claims are minted.
