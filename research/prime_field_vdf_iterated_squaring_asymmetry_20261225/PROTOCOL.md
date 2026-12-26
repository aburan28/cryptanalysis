# Protocol: Prime-Field Verifiable Delay Function (VDF) Iterated-Squaring Asymmetry vs Cold `E(F_p)` ECDLP

- **Study ID:** `PRIME-VERIFIABLE-DELAY-VDF-ITERATED-SQUARING-VS-EC-20261225`
- **Experiment ID:** `EXP-PVDF-001`
- **Wave:** `91C`
- **Branch:** `research/prime-vdf-iterated-squaring-asymmetry-20261225`
- **Status:** Preregistered (`Commit 1`, before implementation and measurement)

## 1. Research Question

Wesolowski (2019) and Pietrzak (2019) Verifiable Delay Functions (VDFs) rely on $T$ sequential squarings $g^{2^T}$ in groups of unknown order (RSA groups $(\mathbb{Z}/M\mathbb{Z})^\times$ or imaginary quadratic class groups), where learning a multiple of the group order $\varphi(M)$ simultaneously collapses forward evaluation from $O(T)$ to $O(\log M)$ **and** breaks RSA factoring via Miller's square-root reduction.

On a cryptographic prime-order elliptic curve $E(\mathbb{F}_p)$ of publicly known prime order $N = \#E(\mathbb{F}_p)$ (computed in polynomial time by Schoof–Elkies–Atkin), forward iterated doubling $[2^T]G = [2^T \bmod N]G$, Wesolowski quotient proofs, and Pietrzak halving trees all collapse completely from $O(T)$ to $O(\log N)$ `[pcc:unverified]`.

**Core Question:** Does this known-order $O(\log N)$ fast-forwarding collapse — or Wesolowski quotient proofs, Pietrzak recursive halving trees, or doubling-orbit $[2^e]Q$ structure in $(\mathbb{Z}/N\mathbb{Z})^\times$ — yield **any** sub-$\rho$ ($o(\sqrt{N})$) advantage for inverting $[k]G = Q$ on cold prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`?

## 2. Five-Panel Experimental Design

All deterministic seeds, bit sizes, horizons, and target budgets are frozen in [SEEDS.json](SEEDS.json) (`splitmix64-v1`, master seed `202612259103`).

### Panel 1: Unknown-Order RSA Wesolowski & Pietrzak VDF Positive Control A
- **Corpus:** `20` balanced RSA moduli $M = p q$ ($p \neq q$ odd primes) spanning `24..48` bits (`SEEDS.json:panel1_rsa_bits`).
- **Sequential VDF Evaluation:** $y = g^{2^T} \bmod M$ with $T = 2^{14} = 16{,}384$ sequential modular squarings for a generator $g \in (\mathbb{Z}/M\mathbb{Z})^\times$ with $g^2 \not\equiv 1 \pmod M$.
- **Exact Wesolowski VDF:** Deterministic 31-bit odd prime challenge $\ell$; streaming long-division prover computes $\pi = g^{\lfloor 2^T / \ell \rfloor} \bmod M$ and $r = 2^T \bmod \ell$; verifier checks $\pi^\ell \cdot g^r \equiv y \pmod M$ in $O(\log T + \log \ell)$ multiplications.
- **Exact Pietrzak Recursive Halving VDF:** `14` halving rounds ($t = 2^{14}, 2^{13}, \dots, 2^1$); prover emits midpoints $\mu_i = x_i^{2^{t_i/2}} \bmod M$, Fiat–Shamir challenges $r_i$, updates $(x_{i+1}, y_{i+1}) = (x_i^{r_i} \mu_i, \mu_i^{r_i} y_i) \bmod M$; verifier replays all `14` rounds in $O(\log T)$ exponentiations and checks $x_{14}^2 \equiv y_{14} \pmod M$.
- **Trapdoor Order Collapse & Factoring:** Using $L = \varphi(M) = (p-1)(q-1)$, compute $e = 2^T \bmod L$ and $y_{\text{fast}} = g^e \bmod M$ plus trapdoor Wesolowski proof $\pi_{\text{fast}} = g^{(2^T - r)\ell^{-1} \bmod L} \bmod M$ in $O(\log M)$ operations; run Miller's randomized $O(1)$-trial square-root factoring from $L = 2^s d$ to recover exact nontrivial factors $(p_{\text{rec}}, q_{\text{rec}})$ with $p_{\text{rec}} q_{\text{rec}} = M$.

### Panel 2: Known-Order `E(F_p)` `O(log N)` VDF Collapse & Short-Doubling Positive Control B
- **Panel 2A (Known-Order `E(F_p)` Fast-Forward & Forgery):** `24` ordinary prime-order curves $E(\mathbb{F}_p)$ spanning `12..22` bits (`N = #E(F_p)` prime, $N \neq p$). At $T = 2^{14}$:
  - Verify exact equality $[2^T]G = [2^T \bmod N]G$ (`24/24`) and measure EC operation speedup (`> 500x` `[pcc:unverified]`).
  - Execute $O(\log N)$ **Wesolowski proof forgery** $\pi_{\text{forge}} = [(2^T - r)\ell^{-1} \bmod N]G$ with zero sequential $O(T)$ steps; verify $[\ell]\pi_{\text{forge}} + [r]G = [2^T]G$ and exact equality $\pi_{\text{forge}} = \pi_{\text{honest}}$ (`24/24`).
  - Execute $O(\log T \log N)$ **Pietrzak halving forgery** with known-order midpoints $\mu_i = [2^{t_i/2} \bmod N]X_i$ and verify acceptance (`24/24`).
- **Panel 2B (Short Doubling-Exponent Positive Control):** `16` prime-order curves spanning `12..26` bits, `4` targets each (`64` targets total), where $Q = [2^e \bmod N]G$ with promised short doubling exponent $e \in [0, W)$, $W = \lfloor \sqrt{N} \rfloor$.
  - Run doubling-orbit BSGS with $m = \lceil \sqrt{W} \rceil \approx N^{1/4}$: baby table $B_j = [2^j]G$ ($0 \le j < m$), giant steps $H_i = [2^{-i m} \bmod N]Q$ ($0 \le i \le m$).
  - Verify `100.0%` (`64/64`) exact exponent recovery $[2^{e_{\text{rec}}} \bmod N]G = Q$ and OLS log-log slope $\approx 0.25 \ll 0.50$ in doubling-action steps (and $< 0.36 \ll 0.50$ in raw EC ops) `[pcc:unverified]`.
  - Include a Mersenne prime-order diagnostic ($N = 2^{13}-1, 2^{17}-1, 2^{19}-1$) confirming $\operatorname{ord}_N(2) = d = O(\log N)$ collapses $\langle 2 \rangle G$ to $O(\log N)$ while covering only $d / (N-1)$ of scalar targets `[pcc:unverified]`.

### Panel 3: Core Prime-Field Cold `E(F_p)` Forward-vs-Inverse Asymmetry Wall
- **Corpus:** `28` cold ordinary prime-order curves $E(\mathbb{F}_p)$ spanning `12..18` bits (`4` curves per bit width), `1,000` uniform cold targets $k \in [1, N-1]$ per curve (`28,000` cold targets total).
- **Panel 3A (Doubling Orbit Order $\operatorname{ord}_N(2)$ Wall):** Compute exact $\operatorname{ord}_N(2)$ in $(\mathbb{Z}/N\mathbb{Z})^\times$ by factoring $N-1$; verify OLS slope of $\operatorname{ord}_N(2)$ vs $N$ is $\approx 1.0$, large median $\operatorname{ord}_N(2)/N$, `0/28` tiny orbits ($\operatorname{ord}_N(2) < \sqrt{N}$), and measure exact membership rate $k^{\operatorname{ord}_N(2)} \equiv 1 \pmod N$ across all `28,000` targets (verifying $\le 50\%$ membership whenever $(2/N)=+1$) `[pcc:unverified]`.
- **Panel 3B (Bijective Fast-Forward Equivalence & Zero Coordinate Leakage):** Across all `28,000` targets and all `4` horizons $T \in \{1, 2^8, 2^{14}, 2^{20}\}$ (`112,000` pairs):
  - Verify `100.0%` exact invertibility $[((N+1)/2)^T \bmod N]([2^T \bmod N]Q) = Q$.
  - Measure ROC `AUC` and Miller–Madow bias-corrected mutual information `MI_bc` (bits) between secret $k$ ($\operatorname{LSB}(k)$, $\operatorname{MSB}(k)$, and 4-bin $k/N$) and fast-forwarded coordinates $x([2^T]Q)$ (plus $x(\pi_Q)$) `[pcc:unverified]`.
- **Panel 3C (Wesolowski Quotient & Pietrzak Halving `100%` Trivial $k$-Cancellation):** Across all `28,000` targets, compute $\pi_Q = [q_\ell \bmod N]Q$ and Pietrzak halving $v_Q = [2^{T/2} \bmod N]Q$; verify `28,000/28,000` (`100.0%`) satisfy $[\ell]\pi_Q + [r]Q - [2^T \bmod N]Q = \mathcal{O}$ and $[2^{T/2} \bmod N]v_Q - [2^T \bmod N]Q = \mathcal{O}$ identically, yielding `0` bits of information on $k$ and `0/28,000` nontrivial linear relations in $(G, Q)$ `[pcc:unverified]`.

### Panel 4: End-to-End Live Solver & Control Benchmarks
- Evaluated across the `28` cold curves (`12..18` bits, `4` cold targets/curve = `112` cold targets) plus Panel 1 & 2 controls:
  1. `ec_known_order_vdf_shortcut` (`24/24`) & `rsa_trapdoor_vdf_shortcut` (`20/20`): $O(\log N)$ forward collapse.
  2. `short_doubling_exp_bsgs_control` (`64/64`): live $O(N^{1/4})$ doubling-orbit BSGS.
  3. `cold_ec_pollard_rho_w16_neg` (`112/112`): Teske $W=16$ $r$-adding walk with negation-map canonicalization, $O(\sqrt{N})$ scaling and $O(1)$ RAM (`< 2 KiB`).
  4. `cold_ec_vdf_augmented_rho` (`112/112` on identical cold targets): Teske $W=16$ negation-map Pollard $\rho$ whose step table is built from Wesolowski/Pietrzak fast-forwarded multiples $[2^{T_j} \bmod N]Q$ and quotient points $\pi_{Q,j} = [q_j \bmod N]Q$; compare both pure walk steps and total charged EC ops (including setup) against bare `(G, Q)` Pollard $\rho$ (`~1.00x` ratio, zero sub-$\rho$ gain `[pcc:unverified]`).
  5. `cold_ec_wesolowski_quotient_probe` (`28` curves, `112` targets × `32` prime challenges = `3,584` probes): test whether any linear combination from Wesolowski/Pietrzak transcripts produces a non-zero $Q$-coefficient modulo $N$ (`0/28` curves, `0/112` solves `[pcc:unverified]`).

### Panel 5: Zero-Dependency Core Lean 4 Formalization
- File: `lean/VerifiableDelayVdfAsymmetryEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies).
- Target: `>= 120` public constructive `theorem` declarations, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`.
- Certifies: Wesolowski soundness, Pietrzak halving recursion, known-order $[2^T]G = [2^T \bmod N]G$ collapse, odd-order `2`-invertibility & explicit Forward-vs-Inverse bijection on $\mathbb{Z}/N\mathbb{Z}$ (black-box $O(\log N)$ simulability), `100%` $k$-cancellation $((\ell q + r) - 2^T) k \equiv 0 \pmod N$, quadratic-residue index-2 subgroup obstruction, AM–GM/birthday $\Omega(\sqrt{N})$ generic wall, and concrete `secp256k1` $2^{256}$ arithmetic certification.

## 3. Verification, Censoring & Integrity Gates
- Zero external Rust dependencies (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings).
- Mandatory execution timeouts (`timeout 15 cargo test --release`, `timeout 30 <binary>`); target `benchrec` wall time `< 5 s` (hard bound `< 20 s`).
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`), Otto certificate verification (`otto verify`, `otto audit --reverify`), `otto lint-prose REPORT.md`, `REPORT.{md,svg,pdf}` all `< 64 KiB`, `tools/prepush_research_gate.py --base origin/main` = `STATUS: OK`.
- Zero `PCC-*` IDs minted; every empirical figure carries `[pcc:unverified]`.
