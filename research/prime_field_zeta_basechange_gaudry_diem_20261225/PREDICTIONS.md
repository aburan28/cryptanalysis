# Preregistered Quantitative Predictions (`PRIME-ZETA-BASECHANGE-GAUDRY-DIEM-SUBFIELD-COLLAPSE-20261225`)

All numeric targets, ratios, and exponents below are preregistered predictions and remain tagged `[pcc:unverified]`.

- **P1 (Weil Zeta Tower Exactness & Cofactor Blowup — Positive Control A):**
  - Across all `24` small prime-order curves ($p \in [11, 251]$), exhaustive point counts on both $E(\mathbb{F}_{p^2})$ and $E(\mathbb{F}_{p^3})$ match $p^n + 1 - t_n$ at **`100.0%`** (`24/24` each) `[pcc:unverified]`.
  - Across all `32` cold `12b..20b` curves ($n = 1..6$), exact divisibility $N \mid M_n$ holds on **`192/192`** (`100.0%`), $\log_2(C_n)/\log_2(p) \to n - 1$ within $\pm 0.05$ at $20\text{b}$, $\gcd(N, C_n) > 1$ occurs on **`0/160`** pairs ($n = 2..6$, `100.0%` coprimality), and **`384/384`** (`100.0%`) explicit extension points $P \in E(\mathbb{F}_{p^n}) \setminus E(\mathbb{F}_p)$ ($n = 2, 3, 4$) satisfy $[M_n]P = \mathcal{O}$ and $[N]P \ne \mathcal{O}$ `[pcc:unverified]`.
- **P2 (Native Non-Subfield `E(F_{p^3})` Gaudry–Diem Sub-Rho Win — Positive Control B):**
  - Across all `12` native non-subfield prime-order curves $E/\mathbb{F}_{p^3}$ ($j(E) \notin \mathbb{F}_p$, $p \in [11, 67]$, `10.4b..18.2b`), $|\mathcal{B}_{\text{sub}}| \approx p/2 \ll p^3$ generates the full group with **`0.0%`** Frobenius-fixed points `[pcc:unverified]`.
  - Live Gaudry–Diem `S_4` Weil-descent achieves **`12/12`** (`100.0%`) verified `[k_rec]G == Q` solves with OLS scaling slope $\alpha \in [0.28, 0.42]$ (`< 0.42 < 0.50`) in both `fp_muls` and `wall_us` vs $\log_2(p^3)$, cleanly separating from matched $E(\mathbb{F}_{p^3})$ $W = 16$ Pollard $\rho$ (`48/48` verified, OLS slope $\alpha_{\rho} \in [0.44, 0.56]$) `[pcc:unverified]`.
- **P3 (Base-Changed Subfield Factor-Base Collapse — Core Test 1):**
  - Across all `32` cold `12b..20b` curves, exhaustive $x \in \mathbb{F}_p$ classification yields **`100.0%`** exact match to $N$ (QR) and $N' = p + 1 + t_E$ (QNR) `[pcc:unverified]`.
  - For odd extension $n = 3$, **`100.0%`** of $\{P \in E(\mathbb{F}_{p^3}) : x(P) \in \mathbb{F}_p\}$ satisfy $\text{Frob}_p(P) = +P$ (`0` points outside $E(\mathbb{F}_p)$, `0` QNR lifts, `1.000x` zero compression) `[pcc:unverified]`.
  - For even extensions $n \in \{2, 4\}$, **`100.0%`** of QR lifts satisfy $\text{Frob}_p(P) = +P$ and **`100.0%`** of QNR lifts satisfy $\text{Frob}_p(P) = -P$, $\text{Tr}_{\mathbb{F}_{p^2}/\mathbb{F}_p}(P) = \mathcal{O}$, $[N']P = \mathcal{O}$, and $[N]P \ne \mathcal{O}$ (`0` cross-relations with $E(\mathbb{F}_p)$) `[pcc:unverified]`.
- **P4 (Base-Change Exponent Inversion & Extension-Field Penalty — Core Test 2):**
  - Across all `26` cold `12b..18b` curves, native $E(\mathbb{F}_p)$ (`104/104`), base-changed $E(\mathbb{F}_{p^2})$ (`104/104`), and base-changed $E(\mathbb{F}_{p^3})$ (`104/104`) $W = 16$ $\langle -1 \rangle$-Pollard $\rho$ verify `100.0%` `[k_rec]G == Q` with **exact `1.0000x` group-op parity** and OLS slope $\in [0.46, 0.54]$, while base-changed $E(\mathbb{F}_{p^2})$ and $E(\mathbb{F}_{p^3})$ incur strict **`3x..9x`** `fp_muls` extension-field penalties `[pcc:unverified]`.
  - Native $E(\mathbb{F}_p)$ $m = 2$ `S_3` index calculus (`26/26` verified `[k_rec]G == Q`, `100%` $S_3 = 0$ relations) scales at OLS slope $\in [0.90, 1.10]$ (strictly dominated by `0.50` Pollard $\rho$) `[pcc:unverified]`.
  - Base-change Gaudry–Diem effective exponent $2 - 2/n$ strictly increases from `1.0000` ($n=2$) to `1.7500` ($n=8$), creating a `+128.00b..+320.00b` deficit above `128.00b` prime-field Pollard $\rho$ at `256b` `[pcc:unverified]`.
- **P5 (Zero-Dependency Core Lean 4 Formalization):**
  - `lean/ZetaBasechangeGaudryDiem.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 80`** constructive theorems, **`0 sorry`**, zero external dependencies, and standard axioms only `[pcc:unverified]`.
