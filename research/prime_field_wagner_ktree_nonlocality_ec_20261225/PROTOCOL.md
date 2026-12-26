# Protocol: `PRIME-WAGNER-KTREE-GENERALIZED-BIRTHDAY-NONLOCALITY-EC-20261225` (`EXP-PWAG-001`)

**Wave:** 95D (Permanent Prime-Field `E(F_p)` Research Campaign)
**Experiment ID:** `EXP-PWAG-001`
**Study Directory:** `research/prime_field_wagner_ktree_nonlocality_ec_20261225/`
**Branch:** `research/prime-wagner-ktree-nonlocality-ec-20261225`
**Status:** Preregistered before implementation and execution.

## 1. Research Question

Wagner's $k$-Tree Generalized Birthday Algorithm finds a $k$-sum $x_1 + \dots + x_k = 0$ in $\mathbb{F}_2^b$ (bitwise XOR) or $\mathbb{Z}/p\mathbb{Z}$ (modular addition) in strictly sub-rho time and memory $O(k \cdot N^{1 / (1 + \log_2 k)})$ ($k = 4 \implies O(N^{1/3})$, $k = 8 \implies O(N^{1/4})$) [pcc:unverified]. Why does Wagner's $k$-Tree fail completely to solve cold prime-order $E(\mathbb{F}_p)$ ECDLP in $O(N^{1/3})$ or $O(N^{1/4})$, even though an attacker can trivially generate $k$ independent lists of known elliptic-curve linear combinations $P_{i,j} = [a_{i,j}]G + [b_{i,j}]Q$ [pcc:unverified]?

We isolate the exact algebraic obstruction: **coordinate prefix non-locality of elliptic-curve addition**. In $\mathbb{F}_2^b$ XOR and $\mathbb{Z}/p\mathbb{Z}$ modular addition, Level-1 partial cancellations are **homomorphically preserved** (exact $100\%$ for XOR suffixes/prefixes; $\ge 50\%$ half-width/same-width survival for centered $\mathbb{Z}/p\mathbb{Z}$ prefixes) through Level-2 addition, shrinking the effective collision domain from $N$ to $N / 2^t$ at $O(L)$ Level-1 cost [pcc:unverified]. On cold prime-order $E(\mathbb{F}_p)$, Weierstrass point addition $x(U +_E V) = \lambda^2 - x(U) - x(V) \bmod p$ with rational slope $\lambda = (y_V - y_U)(x_V - x_U)^{-1} \bmod p$ injects a field inversion that destroys both low-$t$-bit suffixes and top-$t$-bit small-$x$ prefixes down to exact uniform $2^{-t}$, collapsing $O(N^{1/3})$ tree amplification to zero and forcing any brute-force filtered Level-1 merge above $\Omega(\sqrt{N} \cdot 2^{t/2})$ [pcc:unverified].

## 2. Five-Panel Experimental Design

All deterministic seeds, bit schedules, and parameters are frozen in `SEEDS.json` (`splitmix64-v1`, master seed `202612259504`).

### Panel 1: Live Wagner `4`-Tree $O(N^{1/3})$ & `8`-Tree $O(N^{1/4})$ Positive Control A (`F_2^b` XOR & `Z/pZ` Modular Addition)
- **Domains & Ladder:** `16` bit-sizes $b \in \{12, 13, \dots, 27\}$ (`4` deterministic seeds per bit-size) for:
  1. `wagner_4tree_xor` (`2` merge levels, $l_1 = \lfloor b/3 \rfloor$, $L = \lceil 1.8 \cdot 2^{b/3} \rceil$).
  2. `wagner_8tree_xor` (`3` merge levels, $l_1 = l_2 = \lfloor b/4 \rfloor$, $L = \lceil 1.35 \cdot 2^{b/4} \rceil$).
  3. `wagner_4tree_modp` (`2` merge levels over prime $\mathbb{Z}/p\mathbb{Z}$ via centered bucket-adjacent matching $|(x_0 + x_1) \bmod_{\pm} p| < B_1$, $B_1 = \lfloor p / 2^{\lfloor b/3 \rfloor} \rfloor$, $L = \lceil 1.7 \cdot p^{1/3} \rceil$; reporting both full `12b..27b` and `12b..24b` OLS slopes).
  4. Matched `birthday_2list_xor` and `birthday_2list_modp` baselines ($2$ lists of size $L_2 = \lceil 1.8 \cdot 2^{b/2} \rceil$).
- **Exact Checks:** Every reported solution is independently verified for exact `x_1 ^ ... ^ x_k == 0` or `(x_1 + ... + x_k) % p == 0`. Measure counted operations, per-list size $L$, OLS $\log_2(\text{ops})$ vs $b$ slopes, and speedup ratios at `24b..27b` [pcc:unverified].

### Panel 2: Live Wagner `4`-Tree $O(p^{1/3})$ `x`-Coordinate Zero-Sum on $E(\mathbb{F}_p)$ Points Positive Control B (`20` Curves `12b..21b`)
- **Curves:** `20` deterministic prime-order curves ($2$ per bit-size $b \in \{12, \dots, 21\}$, short Weierstrass $y^2 = x^3 + ax + b \bmod p$, prime order $N = \#E(\mathbb{F}_p) \neq p$).
- **Procedure:** Generate $4$ independent lists $L_0, L_1, L_2, L_3$ of known combinations $P_{i,j} = [a_{i,j}]G + [b_{i,j}]Q$ of size $L = \lceil 1.9 \cdot p^{1/3} \rceil$. Run the exact Panel 1 modular Wagner `4`-Tree on their affine $x$-coordinates to harvest exact $x$-zero-sums $(x(P_1)+x(P_2)+x(P_3)+x(P_4)) \bmod p = 0$ (target `> 200` total verified $x$-zero-sums across the `20` curves).
- **Decoupling Audit:** For every harvested $x$-zero-sum, evaluate the true elliptic-curve group sum $P_1 +_E P_2 +_E P_3 +_E P_4$ (and all $8$ non-trivial sign flips $\pm P_1 \pm P_2 \pm P_3 \pm P_4$) and count how many equal $\mathcal{O}$ [pcc:unverified].

### Panel 3: Core Prime-Field Cold $E(\mathbb{F}_p)$ Non-Locality & Prefix-Destruction Wall (`28` Cold Prime-Order Curves `12b..18b`)
- **Curves:** `28` deterministic cold prime-order curves ($4$ per bit-size $b \in \{12, \dots, 18\}$, all non-anomalous $N \neq p$, prime order verified by exact baby-step/giant-step + point counting).
- **Panel 3A (Level-1 $\to$ Level-2 Prefix Preservation Collapse — `28,000` Conditioned Pairs Across $t \in \{3, 4, 5, 6\}$):**
  - Sample `250` conditioned pairs per `(curve, t)` (`28 * 4 * 250 = 28,000` pairs) for:
    1. $\mathbb{F}_2^b$ XOR low-$t$ suffix (`u % 2^t == 0, v % 2^t == 0` $\implies$ `(u ^ v) % 2^t == 0`).
    2. $\mathbb{Z}/p\mathbb{Z}$ modular unsigned small-prefix (`u, v < p / 2^t` $\implies$ `(u + v) % p < p / 2^t`) and centered small-prefix (`|u|, |v| < p / 2^t` $\implies$ `|u + v| < p / 2^t`, plus half-width `|u|, |v| < p / 2^{t+1}` $\implies$ `|u + v| < p / 2^t`).
    3. Cold $E(\mathbb{F}_p)$ low-$t$-bit suffix (`x(U) % 2^t == 0, x(V) % 2^t == 0` $\implies$ `x(U +_E V) % 2^t == 0`).
    4. Cold $E(\mathbb{F}_p)$ top-$t$-bit small-$x$ prefix (`x(U), x(V) < p / 2^t` $\implies$ `x(U +_E V) < p / 2^t`).
  - Report exact survival rates, uniform $2^{-t}$ binomial Z-scores, and collapse Z-scores below $\mathbb{Z}/p\mathbb{Z}$ ($50\%$) and $\mathbb{F}_2^b$ ($100\%$) [pcc:unverified].
- **Panel 3B (Live Wagner `4`-Tree $E(\mathbb{F}_p)$ Group-Collision Failure & Zero Leakage — `28` Cold Curves):**
  - Run an exact $O(N^{1/3})$-budget Wagner `4`-Tree attempt on each cold curve (`L = ceil(1.6 * N^{1/3})`, $t = \max(3, \lfloor b/3 \rfloor)$): Level-1 bucket-merges pairs by coordinate prefix ($O(L)$ work), filters EC sums $U = P_1 +_E P_2$ by `x(U) % 2^t == 0`, and probes Level-2 for $U +_E V = \mathcal{O}$ (both filtered Wagner and unfiltered $L_{01} \times L_{23}$).
  - Measure exact filtered collisions (`0/28`), unfiltered collision ratio vs exact $|L_{01}||L_{23}| / N$, prefix-prediction ROC `AUC`, and Miller–Madow bias-corrected mutual information `MI_bc` (8x8 binned `(x(P_1)+x(P_2)) mod p` vs `x(P_1 +_E P_2)`) [pcc:unverified].
- **Panel 3C (Exact Davenport Constant $D(\mathbb{Z}/N\mathbb{Z}) = N$ vs $D(\mathbb{F}_2^b) = b + 1$):**
  - On `8` small prime-order curves ($N \in [17, 260]$), verify exhaustively that `N - 1` copies of $G$ contain exact `0` nonempty zero-sum subsequences while `N` copies sum to $\mathcal{O}$ ($D(E(\mathbb{F}_p)) = N$), contrasted against exact Gaussian-elimination verification of $D(\mathbb{F}_2^b) = b + 1$ across `8` bit-widths (`100%` nonempty zero-sum existence in `b + 1` random vectors) [pcc:unverified].

### Panel 4: End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + Live Wagner Controls)
Compare five live arms with exact operation counts, verification rates, and OLS scaling slopes:
1. `wagner_8tree_xor_n14_control` (`16/16` verified, `12b..27b`).
2. `wagner_4tree_modp_n13_control` (`16/16` verified, `12b..27b`).
3. `wagner_4tree_ec_xsum_n13_control` (`20/20` $x$-zero-sums, `0/20` valid EC group relations, `12b..21b`).
4. `cold_ec_pollard_rho_w16_neg` (`112/112` verified solves — `4` targets per curve across `28` cold curves `12b..18b`, $W = 16$ cycle-free negation Pollard rho, $O(1)$ RAM).
5. `cold_ec_wagner_4tree_group_probe` (`0/28` cold EC group collisions under filtered $O(N^{1/3})$ Wagner `4`-tree).

### Panel 5: Zero-Dependency Core Lean 4 Formalization (`lean/WagnerKTreePrefixNonlocalityEcWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies.
- Prove `>= 120` public constructive theorems with `0 sorry`, `0 admit`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, building in `< 15 s`:
  - $\mathbb{F}_2^b$ XOR bitwise suffix & prefix closure;
  - $\mathbb{Z}/p\mathbb{Z}$ centered-prefix & half-width modular invariance;
  - Wagner $k$-tree complexity hierarchy ($O(N^{1/(1+\log_2 k)})$, $b/4 < b/3 < b/2$);
  - Exact Davenport constant lower bound $D(\mathbb{Z}/N\mathbb{Z}) \ge N$ vs $D(\mathbb{F}_2^b) = b + 1$;
  - Prefix-destroyed tree collapse and brute-force Level-1 filter $\Omega(\sqrt{N} \cdot 2^{t/2})$ wall;
  - $x$-coordinate sign-ambiguity decoupling and `secp256k1` ($2^{256}$) concrete certification [pcc:unverified].

## 3. Execution, Safety & Verification Gates
- Zero external Rust crates (`Cargo.toml` empty `[dependencies]`), `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings.
- Mandatory timeouts: `timeout 15 cargo test --release` (`< 2 s`) and `timeout 30 <binary>` (`< 5 s` target, strictly `< 20 s`).
- Clean-tree `tools/benchrec.py` record (`commit_dirty: false`), Otto `verify` + `audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`, `REPORT.{md,svg,pdf}` all `< 64 KiB`, `tools/prepush_research_gate.py --base origin/main` = `STATUS: OK`.
- No `PCC-*` IDs minted; all empirical figures tagged `[pcc:unverified]`.
