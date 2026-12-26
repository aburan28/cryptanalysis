# Pre-Registered Predictions (`PRIME-ECDSA-LATTICE-RECURRENCE-VS-COLD-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Control 1A — Live `O(1)` Linear-Recurrence `ECDSA` Recovery):** Across all `24` prime-order curves (`16..32b`, `120` instances), BOTH known-`(a, b)` `2`-signature linear recovery and unknown-`(a, b)` `4`-signature exact quadratic elimination achieve **`120/120` (`100.0%`)** exact `[d_rec]G == Q` recovery. Known-`(a, b)` `ops30` scaling slope is exact **`0.00`** (`[-0.01, +0.01]`), unknown-`(a, b)` `ops30` scaling slope is `< 0.08` (`O(log N)` from Tonelli–Shanks), vs `[0.45, 0.55]` for matched cold `W = 16` Pollard $\rho$ (`48/48` verified), beating cold Pollard $\rho$ by **`> 100x`** at `16b` and **`> 10,000x`** at `32b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed linear-recurrence recovery (`< 120/120`) or any failed ECDSA signature verification `[pcc:unverified]`.

- **P2 (Control 1B — Live `LLL` + Babai-`CVP` Biased-Nonce `HNP` Recovery):** Across all `16` prime-order curves (`16..28b`, `64` instances per $\ell$), exact zero-dep `LLL` ($\delta = 0.99$) + Babai nearest-plane `CVP` / Kannan $(m+2)\times(m+2)$ lattice solver achieves **`>= 95%`** (expected `100%` at $\ell \in \{6, 4\}$, `>= 95%` at $\ell = 3$) verified `[d_rec]G == Q` recovery in polynomial time (`< 5 ms/instance`), with mean $\|v_{\text{target}}\|_2 / \text{GH}(L) < 0.85$ for all $\ell \in \{6, 4, 3\}$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Recovery rate `< 90%` at $\ell \in \{6, 4\}$ or any false positive `[d_rec]G != Q` `[pcc:unverified]`.

- **P3 (Panel 2A — Sharp $\ell \to 0$ `HNP` Leakage Cliff & Cold Uniform Nonce Null):** Sweeping $\ell \in \{6, 4, 3, 2, 1, 0\}$ across `64` instances per $\ell$ (`16..28b`), `HNP` recovery undergoes a sharp phase transition around $\|v_{\text{target}}\|_2 / \text{GH}(L) \approx 1.0$ ($\ell \in \{2, 1\}$), and at $\ell = 0$ (cold uniform nonces) achieves **`0/64` (`0.0%`)** recoveries with **`64/64` (`100.0%`)** instances satisfying $\|v_{\text{target}}\|_2 / \text{GH}(L) > 1.0$ (`[pcc:unverified]`).
  - *Falsification / positive lead:* Any verified key recovery (`>= 1/64`) at $\ell = 0$ from `HNP` lattice reduction alone `[pcc:unverified]`.

- **P4 (Panel 2B — Multi-Target `L`-Instance Kuhn–Struik Scaling & Fixed-Target Invariance):** Across `8` curves (`16..22b`, `8` trials/curve, $L \in \{1, 4, 16, 64\}$, `100%` verified `[k_rec]G == Q_j`):
  - *(a)* Parallel lockstep first-target hit depth achieves $1/\sqrt{L}$ speedup within `±20%` of `[1.0x, 2.0x, 4.0x, 8.0x]` for $L \in \{1, 4, 16, 64\}$ (while total group ops across all $L+1$ walkers remain $\ge \Omega(\sqrt{N})$),
  - *(b)* Sequential Kuhn–Struik all-$L$-target total steps grow as $\Theta(\sqrt{L N})$ (ratio vs $L = 1$ in `[1.7, 2.7]`, `[3.5, 5.5]`, `[7.0, 11.0]` for $L = 4, 16, 64$; amortized per-target speedup approaching $\sqrt{L}$), with OLS exponent $\alpha_N \in [0.45, 0.55]$ for EVERY $L \in \{1, 4, 16, 64\}$,
  - *(c)* Fixed-target $Q_1$ hit depth in the presence of $L - 1$ decoys remains within `[0.85x, 1.15x]` of `1.00x` across all $L \in \{1, 4, 16, 64\}$ (`[pcc:unverified]`).

- **P5 (Panel 3 — Montgomery `B`-Way Batch Inversion Speedup & $\Omega(\sqrt{N})$ Exponent Invariance):** Across `10` curves (`16..24b`, `4` targets/curve = `160/160` verified solves):
  - `100.0%` (`10,240/10,240`) bit-exact agreement between Montgomery $B$-way batch inversion (`1 inv + 3(B-1) mul`) and $B$ individual inversions,
  - `ops30/step` drops monotonically from `34.0` ($B = 1$) to `~7.42` ($B = 64$, **`~4.58x`** speedup), and median wall time per step drops by **`~2.5x..6.0x`** at $B = 64$ vs $B = 1$,
  - Group-operation OLS scaling exponent $\alpha_N$ lies in **`[0.45, 0.55]`** for EVERY $B \in \{1, 4, 16, 64\}$ (confirming zero sub-$\sqrt{N}$ exponent shift) (`[pcc:unverified]`).

- **P6 (Zero-Dependency Core Lean 4 Formalization):** `lean/EcdsaLatticeRecurrenceVsCold.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 65`** constructive theorems, `0 sorry`, `0` custom axioms, and `0 native_decide` (`[pcc:unverified]`).
