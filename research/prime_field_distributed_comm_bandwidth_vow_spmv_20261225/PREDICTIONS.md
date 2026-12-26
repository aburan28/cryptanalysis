# Pre-Registered Predictions (`PRIME-DISTRIBUTED-COMMUNICATION-BANDWIDTH-VOW-SPMV-20261225`)

All thresholds and expected ranges below are frozen prior to implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — `100%` Verified Solves & Exact Simulator Calibration across $P \in \{1, 4, 16, 64\}$):**
  - `dist_vow_dp` (`128/128` on `14..20b`), `dist_bsgs` (`32/32` on `14..20b`), and `dist_ic_m2_spmv` (`32/32` on `12..18b`) recover exact verified `[k_rec]G == Q` (`100%` verification rate, `0` failures) `[pcc:unverified]`.
  - `dist_vow_dp` achieves near-linear parallel latency speedup across $P \in \{1, 4, 16, 64\}$ at `18..20b` with OLS $\log_2 T_{\text{par}}(P)$ vs $\log_2 P$ slope in `[-1.08, -0.82]` and satisfies strict work conservation $P \cdot T_{\text{par}}(P) \ge \Omega(\sqrt{N})$ on `100%` of cells `[pcc:unverified]`.
  - `dist_bsgs` and `dist_ic_m2_spmv` (`SpMV` halo traffic) reproduce the exact theoretical remote-shard fraction $(P - 1)/P$ (`0.000`, `0.750`, `0.9375`, `0.9844`) within `+-0.03` across all $P \in \{1, 4, 16, 64\}$ `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed `[k_rec]G == Q`, any work-conservation violation $P \cdot T_{\text{par}}(P) < \sum_p w_p$, or remote-shard fraction deviating by `> 0.05` from $(P-1)/P$ at $P \ge 4$ `[pcc:unverified]`.

- **P2 (Panel 2 — `dist_vow_dp` Dominates `dist_bsgs` in BOTH `M_agg` and `B_net` while Matching `O(sqrt(N))` Work):**
  - Across `18` fresh curves (`12..20b`) at $P = 16$ (`72` `vOW` + `18` `BSGS` solves) and $P = 64$ (`72` `vOW` + `18` `BSGS` solves):
    - Both `dist_vow_dp` and `dist_bsgs` exhibit OLS `Work` (`P * T`) slopes in `[0.44, 0.56]` ($\Theta(\sqrt{N})$) `[pcc:unverified]`.
    - `dist_vow_dp` exhibits near-flat `O(P)` aggregate RAM ($M_{\text{agg}}$ slope `< 0.15` at $P = 16$) and `O(P)` network bytes ($B_{\text{net}}$ slope `< 0.15` at $P = 16$), vs `dist_bsgs` scaling at `[0.46, 0.54]` for BOTH `M_agg` and `B_net` `[pcc:unverified]`.
    - Consequently, `dist_vow_dp` achieves OLS `M * T` slope in `[0.42, 0.62]` ($O(\sqrt{N})$) versus `[0.92, 1.08]` ($O(N)$) for `dist_bsgs` `[pcc:unverified]`.
    - At `20b, P = 16`, `dist_vow_dp` beats `dist_bsgs` by `>= 15x` in `M_agg`, `>= 25x` in `B_net`, and `>= 12x` in `M * T` (and beats `dist_bsgs` in `M_agg`, `B_net`, and `M * T` at `20b, P = 64` as well) `[pcc:unverified]`.

- **P3 (Panel 2 — `dist_vow_dp` Dominates `dist_ic_m2_spmv` Across ALL FOUR Resource Axes Simultaneously):**
  - Across `14` fresh curves (`12..18b`) at $P = 16$ and $P = 64$ (`28/28` verified `IC + SpMV` solves):
    - `dist_ic_m2_spmv` exhibits `Work` OLS slope in `[0.80, 1.10]`, `RAM` OLS slope in `[0.28, 0.42]`, `B_net` OLS slope in `[0.60, 0.78]` (confirming $\Omega(|B|^2) = \Omega(N^{2/3})$ `SpMV` halo explosion!), and `M * T` OLS slope in `[1.15, 1.50]` ($\Omega(N^{4/3})$!) `[pcc:unverified]`.
    - At `18b, P = 16`, `dist_vow_dp` dominates `dist_ic_m2_spmv` by `>= 50x` in `Work`, `>= 40x` in `M_agg`, `>= 2,000x` in `B_net`, and `>= 5,000x` in `M * T` simultaneously `[pcc:unverified]`.
  - *Falsification threshold:* If `dist_ic_m2_spmv` beat `dist_vow_dp` on ANY of the four resource axes at `16..18b` or had `B_net` slope `< 0.55` `[pcc:unverified]`.

- **P4 (Panel 3 — Cryptographic-Scale `64..256b`, $P = 2^{20}$ Extrapolation & $\mathbb{F}_p^*$ Contrast):**
  - At `256b` with $P = 2^{20}$ nodes:
    - $\mathbb{F}_p^*$ distributed $L_p[1/2]$ `SpMV` keeps cross-node bandwidth (`~2^{62}` ops/msgs) strictly below $\sqrt{p} = 2^{128}$ across the entire `64..256b` range `[pcc:unverified]`.
    - Prime-order $E(\mathbb{F}_p)$ `m = 2` IC even with an idealized 2D-mesh $O(|B|^2/\sqrt{P})$ `SpMV` topology blows past `vOW` bandwidth by `> 2^{80}x` (under optimal $\theta = P/\sqrt{N}$) and `> 2^{40}x` (even under fixed $\theta = 2^{-30}$!) `[pcc:unverified]`.

- **P5 (Zero-Dependency Core Lean 4 Formalization):**
  - `lean/DistributedCommBandwidthVowSpmv.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms (`#print axioms` verified) `[pcc:unverified]`.
