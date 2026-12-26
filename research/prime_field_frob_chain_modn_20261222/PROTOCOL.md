# PROTOCOL: FROBENIUS-CHAIN-MOD-N-20261222

- **Experiment ID:** `FROBENIUS-CHAIN-MOD-N-20261222`
- **Lead:** `LEAD-ICE-subspace-frobenius-chain-mod-n`
- **Branch:** `research/prime-frob-chain-modn-20261222`
- **Directory:** `research/prime_field_frob_chain_modn_20261222/`
- **Date:** 2026-12-22
- **Status:** Frozen (Commit 1, prior to full benchmark execution)

## 1. Scientific Question

Does encoding the factor-base membership condition *"all roots of the monic polynomial
$N(X) = \prod_{i=1}^{m} (X - x_i) = X^m + \sum_{r=1}^{m} (-1)^r e_r X^{m-r}$ lie in $V$"*
as a degree-2 Frobenius/squaring chain modulo $N(X)$:

$$R_0(X) = X, \qquad R_{j+1}(X) \equiv R_j(X)^2 \pmod{N(X)}, \qquad R_k(X) \equiv c_V \pmod{N(X)}$$

(and its binary $\mathbb{F}_{2^n}$ linearized subspace analogue $L_V(X) = \sum_{j=0}^{k} \alpha_j X^{2^j} \equiv 0 \pmod{N(X)}$)
yield a **smaller F4/Macaulay matrix** or **lower solving degree $D_{\mathrm{wall}}$** than:
- `flat_sym_poly`: the eliminated $m$-variable symmetric system with $N(X) \mid (X^{2^k} - c_V)$ remainder $= 0$, and
- `point_level_chain`: the point-level $x_i$-indexed $k$-step squaring chain $z_{i,j+1} = z_{i,j}^2$, $z_{i,k} = c_V$?

## 2. Exact Mathematical Equivalence

Over any commutative ring / field $\mathbb{F}$:
1. $N(X) \mid L(X) \iff (L(X) \bmod N(X) = 0)$ for monic $N(X)$.
2. By induction on $j \ge 0$, $R_j(X) \equiv X^{2^j} \pmod{N(X)}$.
3. Therefore $R_k(X) - c_V \equiv 0 \pmod{N(X)}$ holds if and only if every root $r$ of $N(X)$ (over $\overline{\mathbb{F}}$) satisfies $r^{2^k} = c_V$, i.e. $r \in V = g \cdot \mu_{2^k}$ where $c_V = g^{2^k}$.
4. For the binary $\mathbb{F}_{2^n}$ subspace case, $\sum_{j=0}^{k} \alpha_j R_j(X) \equiv 0 \pmod{N(X)}$ holds iff every root of $N(X)$ lies in the $k$-dimensional $\mathbb{F}_2$-subspace $V = \ker(L_V)$.

## 3. Experimental Design

### 3.1 Parameters
- **Prime fields:** $p \in \{65537, 131713\}$ (both prime, both satisfy $32 \mid (p - 1)$).
- **Splitting arity:** $m \in \{2, 3\}$ (exact `msolve` runs). Analytical Macaulay size comparison covers $m \in \{2, 3, 4\}$ vs `chained_s3`.
- **Subgroup exponent:** $k \in \{3, 4, 5\}$, so $|V| = 2^k \in \{8, 16, 32\}$.
- **Coset definition:** generator $g = 3 \in \mathbb{F}_p^\times$, $\omega = 3^{(p-1)/2^k} \bmod p$ of exact order $2^k$, $V = \{g \cdot \omega^i \bmod p : 0 \le i < 2^k\}$, $c_V = g^{2^k} \bmod p$.
- **Cells:** $2 \times 2 \times 3 = 12$ cells $(p, m, k)$.
- **Instances per cell:** $10$ planted SAT targets + $10$ checked random UNSAT targets = $20$ targets/cell ($240$ total instances, $720$ exact `msolve` runs).
- **Target equation:** $e_1 - t = 0$ (i.e. $\sum_{i=1}^m x_i = t \bmod p$), identically passed as a degree-1 equation in all three arms.
  - Planted SAT targets: sample $m$ elements $x_1, \dots, x_m \in V$ deterministically from the frozen seed in `SEEDS.json`, set $t = \sum_{i=1}^m x_i \bmod p$.
  - Exhaustively checked UNSAT targets: sample $t \in \mathbb{F}_p$ deterministically and verify exhaustively against the exact set of all $\binom{|V|+m-1}{m}$ multiset sums $\sum_{i=1}^m v_i \bmod p$ that $t$ has zero solutions in $V^m$.
- **Solver:** `/home/adamburan/.local/bin/msolve -v 2 -t 1 -f <input.ms>` (exact finite-field F4 over $\mathbb{F}_p$, single thread, DRL order).

### 3.2 Three Exact `msolve` Arms
1. **`frob_chain_mod_n`:**
   - Variables: $e_1, \dots, e_m$ plus the coefficients of $R_j(X) = \sum_{r=0}^{m-1} c_{j,r} X^r$ for $j \in \{1, \dots, k-1\}$ (for $m=3$, $R_1 = X^2$ is already degree $< 3$, so auxiliary coefficients start at $j = 2$).
   - Equations: $e_1 - t = 0$, the exact coefficient equations of $R_{j+1} = R_j^2 \bmod N(X)$, and the final condition $R_{k-1}^2 - c_V \equiv 0 \pmod{N(X)}$.
2. **`flat_sym_poly`:**
   - Variables: $e_1, \dots, e_m$.
   - Equations: $e_1 - t = 0$ and the $m$ coefficient equations of $X^{2^k} - c_V \bmod N(X) = 0$ expanded directly in $\mathbb{F}_p[e_1, \dots, e_m]$.
3. **`point_level_chain`:**
   - Variables: $x_1, \dots, x_m$ plus $z_{i,1}, \dots, z_{i,k-1}$ for each $i \in \{1, \dots, m\}$.
   - Equations: $\sum_{i=1}^m x_i - t = 0$, $z_{i,1} - x_i^2 = 0$, $z_{i,j+1} - z_{i,j}^2 = 0$, and $z_{i,k-1}^2 - c_V = 0$.

### 3.3 Metrics
For every `(p, m, k, target_idx, kind, arm)` run:
- `sat_msolve`: exact stdout classification (`[0, ...]` = SAT, `[-1]:` = UNSAT), checked for **100% bijection** against ground truth.
- `d_wall`: maximum F4 round degree reported on `msolve -v 2` stderr.
- `max_f4_rows`, `max_f4_cols`: dimensions of the largest F4 matrix (by column count) reported on stderr.
- `wall_ms`: elapsed wall time in milliseconds.
- `rc`: process exit code (must be `0`).

### 3.4 Secondary Analyses
1. **Binary $\mathbb{F}_{2^n}$ linear subspace check:** run an exact `msolve` probe in characteristic $2$ for $L_V(X) = \sum_{j=0}^{k} \alpha_j X^{2^j}$ modulo $N(X)$ comparing `frob_chain_mod_n` vs `flat_sym_poly` vs `point_level_chain` (using an irreducible polynomial over $\mathbb{F}_2$ or $\mathbb{F}_2$-defined linear subspace).
2. **Analytical Macaulay size comparison vs `chained_s3`:** compute exact variable counts, equation counts, and Macaulay matrix column counts $\binom{n + D}{D}$ for `frob_chain_mod_n`, `flat_sym_poly`, `point_level_chain`, and `chained_s3` across $m \in \{2, 3, 4\}$ and $k \in \{3, 4, 5\}$.

## 4. Pre-Registered Falsifier

`frob_chain_mod_n` passes the falsifier **if and only if** it achieves:
- `> 15%` lower $\log_2(\text{max\_f4\_cols})$ growth slope with respect to $k$ **OR** `< 0.50x` `max_f4_cols` at $k = 5, m = 3$

versus **BOTH** `flat_sym_poly` **AND** `point_level_chain` (pooled over both prime fields $p \in \{65537, 131713\}$).

If it fails against either arm, the lead is **falsified** (weakly dominated in matrix column width by that arm, even if it wins on $D_{\mathrm{wall}}$ or against the other arm) [pcc:unverified].
