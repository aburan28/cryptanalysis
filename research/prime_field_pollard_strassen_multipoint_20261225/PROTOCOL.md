# Experimental Protocol: Pollard–Strassen `O(M^{1/4} log^2 M)` Subproduct-Tree Multipoint Evaluation & Zero-Divisor Batching vs Prime-Field `E(F_p)` ECDLP (`PRIME-POLLARD-STRASSEN-MULTIPOINT-ZERODIVISOR-20261225`)

- **Study ID:** `PRIME-POLLARD-STRASSEN-MULTIPOINT-ZERODIVISOR-20261225` (`EXP-PSMZ-001`, Wave 78B)
- **Branch:** `research/prime-pollard-strassen-multipoint-20261225`
- **Status:** Preregistered before implementation and measurement (`[pcc:unverified]`)
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Question & Structural Hypothesis

Pollard–Strassen factoring evaluates a degree-$m$ monic block polynomial $F(X) = \prod_{j=0}^{m-1} (X + 2j + 1) \bmod M$ across $L$ shifted blocks via balanced subproduct-tree fast multipoint evaluation (FME) and takes $\gcd(F(a_i), M)$ in $\mathbb{Z}/pq\mathbb{Z}$. With $m, L = \Theta(M^{1/4})$, this covers all candidate odd divisors up to $\sqrt{M}$ and achieves $O(M^{1/4} \log^2 M)$ arithmetic operations — strictly sub-square-root relative to $O(M^{1/2})$ trial division.

This study audits **two independent algebraic obstructions** that prevent subproduct-tree fast multipoint evaluation from breaking the $\Omega(\sqrt{N})$ barrier on prime-order elliptic curves $E(\mathbb{F}_p)$:

1. **Integral-Domain Zero-Divisor Rigidity (`F_p` vs `Z/pqZ`):**
   - In a composite ring $\mathbb{Z}/pq\mathbb{Z}$, a batched product $P_{\text{batch}} = \prod_{j=1}^{m} u_j \bmod M$ can be **nonzero** modulo $M$ yet divisible by $p$, so $\gcd(P_{\text{batch}}, M) = p \in (1, M)$ extracts the secret factor in one batched step without requiring $P_{\text{batch}} \equiv 0 \pmod{M}$.
   - In a prime field $\mathbb{F}_p$, $\mathbb{F}_p$ is an integral domain: $\gcd(a, p) \in \{1, p\}$ for every $a \in \mathbb{Z}$, and $p \mid \prod_{j=1}^{m} u_j \iff \exists j,\, p \mid u_j$. Consequently, batching $m$ candidate $x$-coordinate differences $P_{\text{batch}} = \prod_{j=1}^{m} (x(Q) - x([j]G)) \bmod p$ can **never** leak a partial factor; $\gcd(P_{\text{batch}}, p) = p$ occurs if and only if an exact scalar hit $x(Q) = x([j]G)$ already occurred inside the batch.
2. **Covering-Space & Subproduct-Tree Polylogarithmic Overhead (`M^{1/4}` vs `N^{1/2} log^2 N`):**
   - Factoring a semiprime $M = pq$ only searches the divisor interval $[2, \lfloor\sqrt{M}\rfloor]$, so a baby/giant grid $m \cdot L \ge \sqrt{M}$ attains AM-GM balance at $m = L = \Theta(M^{1/4})$.
   - Solving $Q = [k]G$ on prime-order $E(\mathbb{F}_p)$ searches the entire scalar range $[0, N-1]$ with no $\sqrt{N}$ upper bound on $k$, so any baby/giant covering requires $M_1 \cdot M_2 \ge N$, forcing $(M_1 + M_2)^2 \ge 4N$ ($M_1 + M_2 \ge 2\sqrt{N}$). Replacing $O(1)$ hash lookup (`hash_bsgs`) with subproduct-tree fast multipoint evaluation (`multipoint_subproduct_bsgs`) preserves $M_1 = M_2 = \lceil\sqrt{N}\rceil$ while inflating both arithmetic cost to $\Theta(\sqrt{N} \log^2 N)$ and working memory to $\Theta(\sqrt{N} \log N)$, strictly losing to both `hash_bsgs` and $O(1)$-memory Pollard $\rho$ (`rho_neg_w16`).

## 2. Experimental Panels & Frozen Design

All pseudorandom generation is deterministically seeded from immutable `SEEDS.json` (`splitmix64-v1`). All native code is zero-dependency `#![forbid(unsafe_code)]` Rust (`cargo clippy --all-targets -- -D warnings` with `0` warnings; `cargo test --release < 2 s`).

### Panel 1 — Live Positive Control A: Exact Karatsuba/NTT Subproduct-Tree FME & Live Pollard–Strassen Factoring
- **Subpanel 1A (Exact FME Parity & Speedup over $\mathbb{F}_p$):**
  - Evaluation sizes $M \in \{16, 32, 64, 128, 256, 512, 1024\}$ over fixed 31-bit NTT-friendly prime $p_{\text{ntt}} = 2{,}013{,}265{,}921$ and generic Mersenne prime $p_{\text{gen}} = 2^{31} - 1 = 2{,}147{,}483{,}647$.
  - Compare three live zero-dependency evaluators on identical random degree-$(M-1)$ polynomials $F(X)$ and distinct evaluation points $a_0, \dots, a_{M-1}$:
    1. `horner_direct`: direct $O(M^2)$ Horner evaluation.
    2. `fme_karatsuba`: pure zero-dep Karatsuba polynomial multiplication + division-free monic Newton remainder / Bostan–Lecerf–Schost (BLS) transposed subproduct-tree FME (works over arbitrary $\mathbb{Z}/m\mathbb{Z}$).
    3. `fme_hybrid_ntt`: Karatsuba ($d < 32$) + exact radix-2 NTT ($d \ge 32$) subproduct-tree FME ($O(M \log^2 M)$).
  - Verify `100%` bit-exact evaluation parity across all $M$ points and measure exact `fmul`, wall-clock `ns`, and `horner / fme` speedup ratios (targeting $\ge 5\times\text{--}25\times$ at $M = 256\text{--}1024$) `[pcc:unverified]`.
- **Subpanel 1B (Live Pollard–Strassen $O(M^{1/4} \log^2 M)$ Factoring vs Trial Division):**
  - `32` balanced synthetic semiprimes $M = p \cdot q$ ($p / \sqrt{M} \in [0.72, 0.98]$): `24` core semiprimes across `16b..32b` (`16b, 20b, 24b, 26b, 28b, 30b, 32b`) plus `8` extended crossover semiprimes across `36b..48b` (`36b, 40b, 44b, 48b`).
  - Run live odd-only Pollard–Strassen subproduct-tree FME (`pollard_strassen_fme`, using zero-dep Karatsuba + 2-prime 59-bit Montgomery CRT NTT with pre-allocated scratch arena and division-free monic BLS middle-product evaluation, zero modular inversions mod $M$) against live fast odd trial division (`trial_division_odd`).
  - Verify `100%` (`32/32`) exact factor recovery $p \cdot q = M$ with $1 < p \le q < M$.
  - Measure exact ring ops, wall-clock `ns`, OLS log-log scaling exponents ($\alpha_{\text{PS}}$ vs $\alpha_{\text{trial}}$) on both the `16b..32b` core (`n = 24`) and full `16b..48b` sweep (`n = 32`), and report the exact empirical ops and wall-clock crossover bit-lengths `[pcc:unverified]`.

### Panel 2 — Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit
- **Curve Suite:** `32` cold generic prime-order elliptic curves $E(\mathbb{F}_p): y^2 = x^3 + ax + b$ (`8` curves each at `12b, 14b, 16b, 18b`), with no NTT-friendly prime restriction, verified prime $p$, prime group order $N = \#E(\mathbb{F}_p)$ via exact Hasse-interval BSGS/point-counting, non-anomalous ($N \ne p$), and verified generator $G$ of exact order $N$.
- **Subpanel 2A (Integral-Domain Zero-Divisor Rigidity Probe):**
  - On `32` cold prime-order $E(\mathbb{F}_p)$ curves: `2,000` batched products per curve = **`64,000` total `E(F_p)` batched products** across batch sizes $m \in \{16, 32, 64, 128\}$, computing $P_{\text{batch}} = \prod_{j=1}^{m} (x(Q) - x([j]G)) \bmod p$ and $g = \gcd(P_{\text{batch}}, p)$. Record counts of $g = 1$ (miss), $g = p$ (exact hit), and $1 < g < p$ (partial zero-divisor leak).
  - On `32` balanced semiprimes $M = p \cdot q$: `2,000` batched products per semiprime = **`64,000` total `Z/pqZ` batched products** across $m \in \{16, 32, 64, 128\}$ where one factor is $0 \bmod p$ and all entries are coprime to $q$, computing $P_{\text{batch}} \bmod M$ and $g = \gcd(P_{\text{batch}}, M)$. Record exact nontrivial factor extraction rate $1 < g < M$ (`g == p`).
- **Subpanel 2B (End-to-End Live ECDLP Benchmarks across `32` Curves `12b..18b`):**
  - Compare `5` live solvers (4 ECDLP solvers on all `32` cold curves + Pollard–Strassen composite-ring control from Panel 1B):
    1. `rho_neg_w16`: $W = 16$ Montgomery-batched negation-map Pollard $\rho$ (`4` independent targets per curve = `128` verified solves, $O(\sqrt{N})$ `fmul`, $O(1)$ RAM).
    2. `hash_bsgs`: Montgomery-batched affine BSGS with compact open-addressed hash table (`32` verified solves, $O(\sqrt{N})$ `fmul`, $O(\sqrt{N})$ RAM).
    3. `multipoint_subproduct_bsgs`: exact subproduct tree $F(X) = \prod_{j=0}^{M-1} (X - x([j]G)) \in \mathbb{F}_p[X]$ evaluated at $M = \lceil\sqrt{N}\rceil$ giant steps $x(Q - [iM]G)$ via zero-dep fast multipoint evaluation (`32` verified solves, $O(\sqrt{N} \log^2 N)$ `fmul`, $O(\sqrt{N} \log N)$ RAM).
    4. `horner_poly_bsgs`: exact polynomial $F(X)$ evaluated at $M$ giant steps via direct Horner evaluation (`32` verified solves, $O(N)$ `fmul`).
    5. `pollard_strassen_semiprime_control`: live $O(M^{1/4} \log^2 M)$ factoring positive control on $\mathbb{Z}/pq\mathbb{Z}$ (`32` verified factorizations).
  - Verify `100%` (`128/128` matched ECDLP + `128/128` `rho_neg_w16` = `256/256` total ECDLP solves) exact `[k_rec]G == Q`.
  - Record exact `fmul`, wall-clock `ns`, peak RAM bytes, and OLS log-log scaling exponents with 95% CIs `[pcc:unverified]`.

### Panel 3 — Zero-Dependency Core Lean 4 Formalization (`v4.34.1`)
- File: `lean/PollardStrassenMultipoint.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 80` constructive `0-sorry` theorems, no `axiom` or `native_decide`, standard axioms only).
- Formalizes:
  1. Prime integral-domain rigidity ($\gcd(a, p) \in \{1, p\}$, Euclid's lemma, list-product zero-divisor absence $p \mid L.\text{prod} \implies \exists x \in L,\, p \mid x$).
  2. Composite-ring $\mathbb{Z}/pq\mathbb{Z}$ exact zero-divisor extraction ($\gcd(u, pq) = p$ when $p \mid u$ and $\gcd(u, q) = 1$, batch product extraction, Pollard–Strassen block hit theorem).
  3. Exact AM-GM covering gap ($m^4 \ge M$ covers factors $\le \sqrt{M}$ vs $M_1 M_2 \ge N \implies (M_1 + M_2)^2 \ge 4N$), subproduct-tree depth & memory inflation, Karatsuba algebraic identity, and abstract integral-domain polynomial subproduct-tree degree/root/remainder theorems.

## 3. Stopping, Invalidation, & Verification Criteria

- **Invalidation triggers:** Any FME vs Horner mismatch, any failed semiprime factorization ($p \cdot q \ne M$), any failed ECDLP verification ($[k_{\text{rec}}]G \ne Q$), any `sorry`/`axiom`/`native_decide` in Lean 4, any Clippy warning, or `commit_dirty: true` in `benchrec.py`.
- **Clean-tree verification pipeline:**
  1. `cargo clippy --all-targets -- -D warnings` (`0` warnings) & `cargo test --release` (`< 2 s`).
  2. `lake build` (`< 15 s`, `>= 80` theorems, `0 sorry`).
  3. Clean-tree `tools/benchrec.py` run (`commit_dirty: false`, `< 20 s`).
  4. `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`) & `otto lint-prose REPORT.md` (exit `0`).
  5. `REPORT.{md,svg,pdf}` each `< 64 KiB`, `native/target/` and `lean/.lake/` removed before Commit 3, and `tools/prepush_research_gate.py --base origin/main` returning `STATUS: OK`.
