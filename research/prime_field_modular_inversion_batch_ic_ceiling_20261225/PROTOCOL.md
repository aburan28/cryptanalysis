# Wave 68A Protocol: Prime-Field Modular-Inversion Batching & Engineered Index-Calculus Constant-vs-Exponent Ceiling (`PRIME-MODULAR-INVERSION-BATCH-IC-CEILING-20261225`)

- **Study ID:** `PRIME-MODULAR-INVERSION-BATCH-IC-CEILING-20261225` (`EXP-PMIB-001`)
- **Lead Audited:** `LEAD-ICP-prime-ic-constant-engineering`
- **Branch:** `research/prime-modular-inversion-batch-ic-ceiling-20261225`
- **Status:** Preregistered (`[pcc:unverified]`, zero `PCC-*` claims minted)

## 1. Scientific Question

Can aggressive systems-level constant-factor engineering of a complete prime-field $E(\mathbb{F}_p)$ index-calculus pipeline — stacking **Montgomery `u64` `REDC` field arithmetic**, **`64`-way Montgomery simultaneous batch inversion**, **cache-blocked bitset/open-addressed hash `|B|` factor-base pair tables**, **`1LP` large-prime cycle-merging**, **`2`-core leaf-peeling**, and **exact sparse Wiedemann `mod N`** — achieve a genuine wall-time or `fmul`/`ops30` crossover against a **fairly matched, equally engineered `Montgomery u64` + `64`-way batch-inverted $\langle -1 \rangle$-quotient $W = 16$ Pollard rho** on cold prime-order $E(\mathbb{F}_p)$ curves? Or does engineering deliver a real, large constant-factor speedup over naive IC (`>> 4x..15x`) while leaving the $\Omega(N^{\alpha})$ ($\alpha > 1/2$) versus $O(N^{1/2})$ exponent gap completely unchanged, causing engineered IC to lose monotonically above a tiny crossover ceiling?

## 2. Experimental Panels

All curves are deterministically generated from `SEEDS.json` (`splitmix64-v1`) and certified as **strictly ordinary ($j \neq 0, 1728$, $a \neq 0, b \neq 0$), non-anomalous ($N \neq p$), prime-order $N = \#E(\mathbb{F}_p)$** curves over odd primes $p > 3$ (`p < 2^{62}`). Every discrete-logarithm solve is cold (blind to the secret scalar $k^*$) and verified by exact elliptic-curve scalar multiplication `[k_rec]G == Q`.

### Panel 1 — Positive Controls: Exact `Montgomery u64 REDC`, `64`-Way Batch Inversion, `1LP` Merging, `2`-Core Peeling & Engineered-vs-Naive IC Speedup

1. **Arithmetic & Batch-Inversion Bit-for-Bit Parity (`14..24b`, `12` curves):**
   - Implement zero-dep `#![forbid(unsafe_code)]` `Montgomery u64 REDC` ($R = 2^{64}$, `u128` intermediate only) and `B`-way Montgomery simultaneous batch inversion for $B \in \{1, 8, 32, 64\}$ (`1 finv + 3(B - 1) fmul`).
   - Verify `100.0%` bit-for-bit equality against naive `u128 % p` arithmetic across `30,000` field operations (`2,500`/curve), `14,400` affine EC additions/doublings (`1,200`/curve), and `12 * 32 * (1 + 8 + 32 + 64) = 40,320` batch-inverted field elements (`14..24b`).
   - Verify the exact algebraic batch-inversion cost identity (`finv = 1`, `fmul = 3*(B - 1)` per batch) and measure the wall-time speedup of `B = 64` Montgomery batch inversion over `B = 1` naive `u128` inversion.
2. **Engineered-vs-Naive IC Positive Control (`12..20b`, `16` curves, `4` targets/curve = `64` solves/solver):**
   - Compare `naive_ic_m2` (unbatched affine `u128 % p`, `HashMap`, full relations only, unpeeled dense Gaussian elimination `mod N`) against `engineered_ic_m2` (`Montgomery u64 REDC` + `64`-way batch inversion + compact open-addressed L1-bitset pair table + `1LP` cycle-merging + `2`-core leaf-peeling + exact sparse Wiedemann `mod N`).
   - Verify `100%` `[k_rec]G == Q` recovery and measure exact `fmul`, `finv`, `ops30 = fmul + 30 * finv`, `2`-core shrinkage, `1LP` merge count, peak RAM, and wall-time speedup (`>> 4x..15x` expected).

### Panel 2 — Apples-to-Apples Head-to-Head Shootout: Engineered `m = 2` & `m = 3` IC vs Matched Engineered `64`-Lane Batched $\langle -1 \rangle$-Quotient $W = 16$ Pollard Rho

Across `16` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b` + `20b`, `4` cold targets/curve = `64` instances per solver = `320` verified solves), benchmark all `5` solvers head-to-head on the exact same `(E, G, Q)` instances, plus `4` extra curves at `22b, 24b` (`4` targets/curve = `16` instances per rho solver = `32` verified solves) to anchor the `12..24b` Pollard rho scaling law (`352` total verified cold ECDLP solves):

1. **`naive_ic_m2`:** Unbatched affine `u128 % p` `m = 2` pair-table IC ($|B| = \max(14, \lceil 0.90 N^{1/3} \rceil)$), `HashMap` lookup, full relations only (`|B| + 4` rows), unpeeled dense Gaussian elimination `mod N`.
2. **`engineered_ic_m2`:** Full systems-engineered `m = 2` IC ($|B| = \max(12, \lceil 0.48 N^{1/3} \rceil)$, $|\mathcal{L}_1| = |B|$): `Montgomery u64 REDC` + `64`-way batch inversion for pair-table build and `64`-lane walk collection + compact open-addressed power-of-2 hash table with L1 bloom bitset + `1LP` cycle-merging + iterative `2`-core leaf-peeling (`core_rows > core_cols` early trigger) + exact sparse Wiedemann `mod N` (implicit $D M^T$ + Berlekamp-Massey over $\mathbb{F}_N$).
3. **`engineered_ic_m3`:** Same full systems-engineered stack for `m = 3` ($|B_3| = \max(10, \lceil 1.20 N^{1/4} \rceil)$): compact `B_3`-pair table $T_2 = \{P_i \pm P_j\}$ built with `64`-way batch inversion + `64`-way batched shift probes $R - P_k \in T_2$ + `2`-core leaf-peeling + exact sparse Wiedemann `mod N`.
4. **`naive_rho_affine`:** Unbatched affine `u128 % p` $W = 16$ `r`-adding Pollard rho with Brent's cycle detection (strict $O(1)$ RAM, `< 2 KiB`).
5. **`engineered_rho_batch64_neg`:** `Montgomery u64 REDC` + `64`-way batch inversion across `64` concurrent walkers + $\langle -1 \rangle$ negation-quotient canonicalization ($y \le (p-1)/2$) with canonical `2`-cycle doubling escape + $W = 16$ `r`-adding walk + fixed `512`-slot distinguished-point table (`dp_bits = max(0, (bits/2) - 8)`, strict constant $O(1)$ RAM independent of $N$).

Every phase of every solver (factor-base enumeration, pair-table construction, relation collection / rho walk, `1LP` merging, `2`-core peeling, and linear algebra) is fully metered in exact `fmul`, `finv`, `ops30 = fmul + 30 * finv`, peak working RAM bytes, and wall time (`us`). Fit OLS log-log scaling exponents in $\log_2 N$ with `95%` confidence intervals.

### Panel 3 — Constant-vs-Exponent Crossover Ceiling (`2^{16}..2^{256}`) & Hardware-Budget Audit

Using the calibrated per-operation constants from Panel 2 (`fmul / N^{1/2}` and `ops30 / N^{1/2}` for `engineered_rho_batch64_neg`; `fmul / N^{2/3}` and `ops30 / N^{2/3}` for `engineered_ic_m2`; `fmul / N^{3/4}` and `ops30 / N^{3/4}` for `engineered_ic_m3`, alongside the empirical OLS fits), compute:
1. Exact crossover bit-lengths $\log_2 N_0(K, \alpha) = \frac{\log_2(K \cdot C_\rho / C_{\text{IC}})}{\alpha - 1/2}$ across hypothetical additional constant speedups $K \in \{1, 10, 100, 10^4, 10^6\}$ and exponents $\alpha \in \{2/3, 3/4, 4/5, \hat{\alpha}_2, \hat{\alpha}_3\}$.
2. Exact $\log_2$ disadvantage ratio `(IC / K) / Rho` across `16..256b`.
3. Concrete `256b` compute-and-RAM hardware-budget audit comparing `engineered_rho_batch64_neg` ($O(1)$ RAM, $\sim 2^{128}$ steps) against `engineered_ic_m2` and `engineered_ic_m3`.

## 3. Formalization & Verification Gates

- **Rust crate (`native/`):** Zero external crates, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` (`0` warnings), `cargo test --release` (`< 2 s`).
- **Lean 4 formalization (`lean/ModularInversionBatchIcCeiling.lean`):** Zero external dependencies, `leanprover/lean4:v4.34.1`, `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `lake build < 15 s`, covering Montgomery `REDC` exactness, `B`-way batch inversion exactness & `1 + 3(B-1)` cost formula, `2`-core leaf-peeling kernel preservation, `1LP` cycle-merging elimination, the Constant-vs-Exponent Crossover Theorem with explicit `256b` witnesses for $\alpha \in \{2/3, 3/4, 4/5\}$, and the $\langle -1 \rangle$-quotient $\le \sqrt{2}$ speedup bound.
- **Clean-tree Benchmark & Audit:** `python3 tools/benchrec.py` (`commit_dirty: false`, `wall_s < 20 s`), `/home/adamburan/work/otto/bin/otto audit --reverify` (`status: accept`, exit `0`), `/home/adamburan/work/otto/bin/otto lint-prose REPORT.md` (exit `0`), `REPORT.svg` & `REPORT.pdf` (`< 64 KiB` each), and `python3 tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).

## 4. Invalidation & Censoring Rules

- Any Montgomery `REDC` or `B`-way batch-inversion mismatch against `u128 % p` invalidates Panel 1.
- Any solver failing `[k_rec]G == Q` on any cold target invalidates Panel 2.
- Any `sorry`, `axiom`, or `native_decide` in Lean 4 invalidates formalization.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
