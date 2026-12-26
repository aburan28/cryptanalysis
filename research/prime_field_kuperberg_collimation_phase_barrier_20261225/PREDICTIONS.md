# Pre-Registered Predictions (`PRIME-KUPERBERG-COLLIMATION-PHASE-BARRIER-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Control 1A — Live Subexponential Kuperberg Phase-Collimation Sieve):** Across `80` independent single-bit runs (`16` per $b \in \{12, 16, 20, 24, 28\}$) and `48` full-$b$-bit runs (`16` per $b \in \{12, 16, 20\}$), the exact complex-amplitude CNOT + Born-rule Kuperberg sieve achieves **`100.0%`** exact recovery (`80/80` parity, `48/48` full secret) with max amplitude-phase error `< 10^{-10}`. The OLS exponent of $\log_2 Q_{\text{kup}}(b)$ vs $b$ is **`< 0.35`** (`<< 0.50`), linear in $\sqrt{b}$ ($R^2 > 0.95$), and beats the birthday bound $2^{b/2}$ by **`> 4x`** at $b = 24$ and **`> 10x`** at $b = 28$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any extraction error, amplitude coherence drift `>= 10^{-10}`, or OLS exponent vs $b$ `>= 0.42` `[pcc:unverified]`.

- **P2 (Control 1B — Classical Wagner `4`-Tree `O(N^{1/3})` Modular `4`-Sum):** Across `64` runs (`16` per $b \in \{18, 21, 24, 27\}$), the 2-level Wagner `4`-tree achieves **`100.0%`** (`64/64`) exact modular `4`-sum recovery, **`100.0%`** Level-1 $m$-bit zero-LSB inheritance, and an OLS `ops` scaling exponent in **`[0.30, 0.37]`** (`~ 0.333 << 0.50`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed sum check, Level-1 inheritance `< 100.0%`, or OLS exponent `>= 0.40` `[pcc:unverified]`.

- **P3 (Obstruction #1 — Odd-Prime `[2^m]` Bijectivity & Zero Parity Leakage):** On `12` even-order positive control curves (`768` targets), `[n_G/2]Q == O` recovers `k mod 2` with **`100.0%`** (`768/768`) accuracy (`MI = 1.0000` bit). On `24` prime-order curves (`12..20b`), `[2^m]` has **`0`** non-identity kernel points across all $m = 1 \dots 32$ (`100.0%` bijection), and across all five pooled leakage statistics (`signed_x_parity_r`, `lsb_parity_r`, `binned_mi_parity`, `all_bits_mean_abs_r`, `fwht_parity_energy`) calibrated against `200` permutations, **`max |pooled Z| < 2.0`** (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* Any prime-order leakage statistic with `|pooled Z| >= 3.0` (`p < 0.005`) surviving replication `[pcc:unverified]`.

- **P4 (Obstruction #2 — `x`-Coordinate LSB Collimation Zero-Inheritance):** Across `24` prime-order curves (`12..20b`) and $m \in \{4, 6, 8, 10\}$ with `72,000` (`>= 65,536`) non-degenerate matched pairs per $m$ (`288,000` total pairs), both `Pr[2^m | x(R_1 - R_2)]` and `Pr[2^m | x(R_1 + R_2)]` match the uniform random null $2^{-m}$ AND the unmatched random-pair control with **`max |pooled Z| < 2.0`** (contrasting with `100.0%` in Wagner Control 1B) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* Any $m \in \{4, 6, 8, 10\}$ exhibiting `|pooled Z| >= 3.0` above $2^{-m}$ (positive LSB carry-over) `[pcc:unverified]`.

- **P5 (Cold ECDLP — `2`-Level `x`-Collimation vs Matched `W = 16` Pollard $\rho$):** Across `64/64` verified cold solves (`16` prime-order curves `12..18b` $\times$ `4` targets/curve), both `x_collim_2lvl` and `pollard_rho_w16` achieve `64/64` exact `[k_rec]G == Q` verification. `x_collim_2lvl` fails to break $O(\sqrt{N})$ (OLS `ec_ops` and `ops30` slope in `[0.45, 0.58]`, never sub-`0.45`), incurs strict mean EC-op / `ops30` overhead (`>= 1.5x` slower than matched `pollard_rho_w16`), and consumes growing $O(\sqrt{N})$ RAM versus `< 2 KiB` $O(1)$ RAM for Pollard $\rho$ (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If `x_collim_2lvl` achieved OLS `ops30` slope `< 0.45` or beat matched `pollard_rho_w16` in mean `ops30` at `16..18b` `[pcc:unverified]`.

- **P6 (Core Lean 4 Formalization):** `lean/PrimeKuperbergCollimationBarrier.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 55` constructive theorems**, **`0 sorry`**, zero `native_decide`, and standard axioms only (`[pcc:unverified]`).
