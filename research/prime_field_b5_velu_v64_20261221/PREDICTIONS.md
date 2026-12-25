# Frozen Predictions & Falsifiers — `B5-A5-VELU-V64-AND-CHAINED-XDBL-20261221`

Frozen in Commit 1 (`2026-12-21`) prior to writing any Rust/Lean code or executing any `msolve` or relation-collection runs. Companion protocol: [`PROTOCOL.md`](PROTOCOL.md). Seeds: [`SEEDS.json`](SEEDS.json). Every numerical threshold or prior baseline reference below is tagged `[pcc:unverified]`.

---

## 1. Pre-Registered Primary Falsifier (Joint Study Gate)

The null obstruction hypothesis $H_0$ ("the F4 Gröbner column growth exponent on $m$-summand Semaev decomposition depends on $(|V|, m)$ and tower arity rather than $2$-isogeny / `xDBL` group structure, and non-zero distinguished-point weight $w > 0$ cancels out of `ENC-0.2` relation yield without closing the gap to Pollard $\rho$") is **falsified** (triggering an **OPEN LEAD** verdict) if **EITHER**:

1. **Arm 1 Falsifier (`F1_F4_SLOPE`):** Either `velu_chain` or `xdbl_chain` achieves a **`> 15%` lower log-column growth slope** ($\text{slope}_k \log_2(\text{median max\_f4\_cols})$ across $k = 3..6$ on `S_3` and $k = 3..5$ on `S_4`) than **both** `random_split_poly` and `squaring_chain` on **both** `S_3` ($m = 2$) and `S_4` ($m = 3$) across both independent primes (`p_1 = 131713` and `p_2 = 65537`) [pcc:unverified]; **OR**
2. **Arm 2 Falsifier (`F2_A5_SUB_RHO`):** Pushing `ENC-0.2` to non-zero distinguished-point bit-weight $w \in \{2, 4, 6\}$ brings median total priced $\mathbb{F}_p$ operations **below `1.0x` matched distinguished-point Pollard $\rho$** at the same $w$ on any of the $20$-, $22$-, or $24$-bit prime-order curves [pcc:unverified].

If neither `F1_F4_SLOPE` nor `F2_A5_SUB_RHO` fires, $H_0$ is **CONFIRMED (obstruction stands / falsifier refuted)** for this protocol.

---

## 2. Granular Pre-Registered Predictions (`P1`–`P5`)

- **`P1` (Exact Algebraic Bijection, Mandatory Gate):** Across all $140$ planted SAT and $140$ uniform random UNSAT `(prime, arity, k, target_idx)` tuples ($280$ paired target instances $\times 3$ exact-coset presentations $= 840$ `msolve` runs), `velu_chain`, `xdbl_chain`, and `flat_kernel_poly` exhibit **`100%` (`0` disagreements) SAT/UNSAT bijection** and `100%` agreement with the independent Rust coset decomposition oracle [pcc:unverified]. Any disagreement voids the run as an instrument defect.
- **`P2` (Degree Collapse vs Macaulay Width Tradeoff in Arm 1):** Consistent with prior PKM/Dickson tower behaviour [pcc:unverified], auxiliary-variable chains (`velu_chain`, `squaring_chain`, `xdbl_chain`) keep first-GB solving degree $D_{\text{wall}}$ bounded ($D_{\text{wall}} \in [4, 9]$ across $k = 3..6$) while univariate eliminated degree-$2^k$ polynomials (`flat_kernel_poly`, `random_split_poly`) grow linearly with $|V| = 2^k$ ($D_{\text{wall}} \approx 2^k + 2$ on `S_3` and $2^k + 4$ on `S_4`) [pcc:unverified]; however, in $m + m(k-1)$ variables the F4 Macaulay column count of `velu_chain` grows at virtually the same exponential slope in $k$ (within `<= 15%` slope difference) as `squaring_chain` and never beats `random_split_poly` / `squaring_chain` by `> 15%` on both `S_3` and `S_4` [pcc:unverified].
- **`P3` (`flat_kernel_poly` vs `random_split_poly` Isogeny-Set Invariance):** At identical univariate presentation (`flat_kernel_poly` on the Vélu coset $V$ vs `random_split_poly` on unstructured $V_{\text{rand}}$), `D_wall` and `max_f4_cols` agree within `<= 5%` across all `(prime, arity, k)` cells, isolating presentation variables rather than the special Vélu roots $V$ as the sole source of degree change [pcc:unverified].
- **`P4` (`A5` DP Bit-Weight Invariance at `w in {0, 2, 4, 6}`):** In `ENC-0.2` DP-segmented collection, increasing $w$ from $0$ to $\{2, 4, 6\}$ leaves total relation-probe count invariant (within seed noise $\pm 20\%$) because $(1 / 2^w)$ DP flush frequency cancels $2^w$ expected segment length, yielding at most a modest constant-factor Montgomery batch-inversion saving (`<= 35%`, shared equally by matched DP Pollard $\rho$) while the `ENC-0.2 / rho` total priced $\mathbb{F}_p$-op ratio stays strictly `>> 1.0x` (inside `15x–150x`, growing approximately as $2^{(b-20)/2}$ from $20$ to $24$ bits) across every $w \in \{0, 2, 4, 6\}$ [pcc:unverified]. Under naive `dp_thinned` subsampling without segment buffering, total walk operations degrade as $\approx 2^w$ [pcc:unverified].
- **`P5` (Blind E2E Recovery & Otto Replay):** `100%` ($96 / 96$ `ENC-0.2` runs and $96 / 96$ matched Pollard $\rho$ runs) recover the exact blind discrete logarithm $x_{\text{secret}}$ verified by `[x_rec]G == Q`, and independent Otto audit (`otto audit --reverify`) plus deterministic replay pass with `0` mismatches [pcc:unverified].
