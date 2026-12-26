# Pre-Registered Predictions (`PRIME-HYPERGRAPH-K3-K4-MOLLOY-XORSAT-RANK-SEMAEV-20261225`)

All quantitative thresholds, confidence bands, and falsification gates below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Random $H_k(n, m)$ First-Order $2$-Core Jump & Dubois–Mandler Kernel Birth):**
  Across $n \in \{128, 256, 512\}$ and $r \in [0.40, 1.10]$, exact `2`-core peeling (`SGE`) and $\mathbb{F}_N$-rank match `100%` of full-matrix vs `2`-core-peeled nullity checks (`0` discrepancies, `0` nonzero kernels on empty `2`-cores) and reproduce:
  - $k = 2$: continuous $2$-core & cycle birth around $c_2 = 0.500$ (smooth rise from `0.00`),
  - $k = 3$: discontinuous first-order $2$-core jump across Molloy's $c_3 = 0.81847$ (at $n = 512$, `v_core < 0.05` at $r = 0.77$ jumping to `v_core > 0.55` by $r = 0.88$ and `0.64..0.78` at $r \in [0.95, 1.00]$) and sharp $\mathbb{F}_N$-kernel birth across Dubois–Mandler's $c_3^* = 0.91794$ (`P(ker > 0) < 0.05` at $r \le 0.86$, `> 0.90` by $r = 0.97$),
  - $k = 4$: sharper first-order $2$-core jump across Molloy's $c_4 = 0.77228$ (at $n = 512$, `v_core < 0.05` at $r = 0.74$ jumping to `> 0.72` by $r = 0.82$ and `0.83..0.92` at $r \in [0.95, 1.00]$) and sharp kernel birth across $c_4^* = 0.97677$ (`P(ker > 0) < 0.05` at $r \le 0.92$, `> 0.90` by $r = 1.05$) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any full-vs-core nullity mismatch or $\hat{c}_k$ / $\hat{c}_k^*$ deviating by `> 0.04` from theory at $n = 512$ `[pcc:unverified]`.

- **P2 (Positive Control B — Planted Subgroup-Clique Early Collapse at $r \le 0.35$):**
  For both $k = 3$ and $k = 4$ across $n \in \{128, 256, 512\}$, planting `70%` of relations inside a clique subset $C$ of size $\lfloor 0.15 n \rfloor$ causes `100%` of trials to exhibit BOTH surviving $2$-core (`v_core >= 0.10`) AND nonzero $\mathbb{F}_N$-kernel (`nu_row >= 1`) by $r = 0.35 \ll c_3 = 0.81847$, separating from matched uniform random $H_k(n, m)$ by **`> 20 sigma`** in both `2`-core survival and top-`15%` clique-overlap concentration (`[pcc:unverified]`).
  - *Instrument failure threshold:* Separation `< 15 sigma` or `< 95%` early-kernel detection at $r = 0.35$ `[pcc:unverified]`.

- **P3 (Core Cold $E(\mathbb{F}_p)$ Audit — Real `S_4` ($k=3$) & `S_5` ($k=4$) Hypergraphs Match Uniform Random $H_k(n, m)$):**
  Across all `28` prime-order curves (`12b..18b`, $|B| \in \{64, 128, 256\}$, `100%` exact curve-verified relations), real $E(\mathbb{F}_p)$ `S_4` ($k = 3$) and `S_5` ($k = 4$) relation hypergraphs show:
  - **(i) $2$-Core Survival:** aggregate mean $Z$-score vs matched uniform random $H_k(|B|, m)$ satisfies `|Z| < 2.0` across $r \in [0.65, 1.05]$, with `0` early $2$-core collapse and a rigid `65%..90%` $2$-core stalling SGE leaf peeling at $r \in [0.95, 1.02]$,
  - **(ii) $\mathbb{F}_N$-Kernel Birth:** **`0`** early kernel dependencies across all `28` curves for $r \le 0.80$ ($k = 3$) and $r \le 0.90$ ($k = 4$), with empirical kernel-birth curves matching Dubois–Mandler $c_3^* = 0.91794$ and $c_4^* = 0.97677$ within `|Z| < 2.0`,
  - **(iii) Degree Distribution & Clique-Overlap:** vertex degrees match $\text{Pois}(k r)$ / matched $H_k$ (`|Z| < 2.0`) and top-`15%` clique-overlap concentration matches uniform random $H_k$ (`|Z| < 2.0`, zero planted-clique enrichment) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* Repeated (`>= 5/28` curves) early $\mathbb{F}_N$-kernel birth at $r \le 0.80$ ($k = 3$) or $r \le 0.90$ ($k = 4$), or aggregate $|Z| > 3.5$ early $2$-core/clique enrichment `[pcc:unverified]`.

- **P4 (End-to-End Live ECDLP Benchmarks, `28` Curves, `12b..18b`):**
  All `28/28` `s4_ic_m3_mitm`, `28/28` `s3_ic_m2`, and `112/112` `pollard_rho_w16_neg` solves verify `[k_rec]G == Q` (`100%`):
  - `s4_ic_m3_mitm` requires mean first-kernel solve ratio $r_{\text{solve}} \in [0.85, 1.05]$ (around $c_3^* = 0.918$) and full $|B|$-log recovery ratio $r_{\text{full}} \ge 1.00$, faces a rigid `~65%..85%` $2$-core during LA, scales with OLS `ops30` slope `>= 0.62` (consistent with $\Omega(p^{2/3})$ MITM + rigid $2$-core LA), and loses strictly in `ops30` to `pollard_rho_w16_neg` on **`28/28`** (`100%`) curves,
  - `s3_ic_m2` scales with OLS `ops30` slope `>= 0.85` (consistent with $\Omega(p)$ unknown-log harvest) and loses strictly on **`28/28`** curves,
  - `pollard_rho_w16_neg` scales with OLS `ops30` slope in `[0.44, 0.56]` (`~0.50`) using constant $O(1)$ RAM (`< 2 KiB`) (`[pcc:unverified]`).

- **P5 (Zero-Dependency Core Lean 4 Formalization):**
  `lean/HypergraphMolloyXorsat.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 80`** constructive theorems, `0 sorry`, and standard axioms only (`[propext, Quot.sound]` or `Classical.choice` at most) (`[pcc:unverified]`).
