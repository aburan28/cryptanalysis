# Pre-Registered Predictions (`PRIME-SERRE-OPEN-IMAGE-GL2-MOD-ELL-GALOIS-REP-EC-WALL-20261225`)

All thresholds, expected ranges, and falsification gates below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Positive Control A: `GL_2(F_ell)` Schoof–CRT `#E(F_p)` Recovery & Borel Smooth-Order PH):**
  - (1A) Across `24` curves (`12..18b`) and $\ell \in \{2, 3, 5, 7, 11, 13, 17\}$ ($\prod \ell = 510{,}510 > 4\sqrt{2^{24}}$), live Schoof `GL_2(F_ell)` trace extraction + CRT recovers `#E(F_p) = p + 1 - t` exactly on `24/24` (`100.0%`) curves (`168/168` trace residues) with field-mul `OLS` slope in `log2(p)` `<= 0.25 << 0.50` (`[pcc:unverified]`).
  - (1B) Across `16` Borel-reducible smooth-order curves (`14..22b`, `19`-smooth `#E(F_p)`), exact Borel parity `det(I - M_{pi, ell}) == 0 mod ell <-> ell | #E(F_p)` holds on `128/128` (`100.0%`) curve-prime pairs ($\ell \in \{2, 3, 5, 7, 11, 13, 17, 19\}$), and live EC Pohlig–Hellman verifies `16/16` curves (`800/800` exact targets) with group-op `OLS < 0.15 << 0.50` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed Schoof–CRT recovery (`< 24/24`), any Borel parity mismatch (`< 128/128`), any missed PH solve (`< 800/800`), or PH `OLS >= 0.20` (`[pcc:unverified]`).

- **P2 (Panel 2 — Positive Control B: `M_{pi, N} = diag(1, p mod N)` Eigenspace Splitting on `k = 2` Curves):**
  - Across `16` `k = 2` supersingular curves $y^2 = x^3 + x$ ($p \equiv 3 \pmod 4$, $p \equiv -1 \pmod N$, `12..20b`), Frobenius satisfies $\pi(P) = P$ on `1,600/1,600` $G_1 = E(\mathbb{F}_p)[N]$ points and $\pi(Q) = -Q = [p]Q$ on `1,600/1,600` $G_2 \subset E[N](\mathbb{F}_{p^2})$ points, with $G_1 \cap G_2 = \{\mathcal{O}\}$ on `16/16` curves and non-degenerate Tate pairing $e_N(G_1, G_2)$ solving `16/16` targets (`100.0%` verified `[k_rec]G == Q`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Fewer than `1,600/1,600` checks on $G_1$ or $G_2$, any nontrivial $G_1 \cap G_2$, or fewer than `16/16` verified Tate pairing solves (`[pcc:unverified]`).

- **P3 (Panel 3A — Cold Prime-Order `E(F_p)` Zero-Borel-Eigenvalue & `G_2` Isolation Wall):**
  - Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, prime $N > 19$), `196/196` (`100.0%`) curve-prime pairs ($\ell \in \{2, 3, 5, 7, 11, 13, 17\}$) satisfy `det(I - M_{pi, ell}) == N != 0 mod ell` (`0/196` Borel `1`-eigenvalues, `28/28` non-split Cartan at $\ell = 2$), and odd-prime split-vs-non-split Cartan balance matches Chebotarev density (`split_frac in [0.35, 0.65]`) (`[pcc:unverified]`).
  - At $\ell = N$, `28/28` curves satisfy $p \not\equiv 1 \pmod N$ (distinct eigenvalues $\{1, p \bmod N\}$), exponential embedding degree $k = \operatorname{ord}_N(p)$ (`min k > 12`, `median k/N >= 0.20`), and `0/28` curves admit any $\mathbb{F}_p$-rational $p$-eigenvector ($G_2 \cap E(\mathbb{F}_p) = \{\mathcal{O}\}$) (`[pcc:unverified]`).
  - *Falsification of null:* Any cold curve-prime pair with `det(I - M_{pi, ell}) == 0 mod ell` or any cold curve with $p \equiv 1 \pmod N$ or $k \le 12$ (`[pcc:unverified]`).

- **P4 (Panel 3B — Cold `E(F_p)` `GL_2(F_ell)` Curve-Invariance & Division-Orbit Scalar Independence Wall):**
  - Across `28` cold curves (`12..18b`, `28,000` cold targets $Q = [k]G$), `GL_2(F_ell)` Frobenius conjugacy classes are `100.0%` target-independent (`MI = 0.000000` bits), and point-level division-polynomial Legendre residues $\left(\frac{\psi_\ell(x(Q))}{p}\right)$ ($\ell \in \{3, 5, 7\}$, `0/84,000` zeros) yield `0/28` curves leaked: `mean AUC in [0.490, 0.510]`, `mean MI_bc <= 0.005` bits, `max |Z| < 3.5` across all `84` `(curve, ell)` tests, and `0/28` cold solves (`[pcc:unverified]`).
  - *Falsification of null:* Any cold curve with `|Z| >= 3.5` (replicated) or `MI_bc >= 0.02` bits (`[pcc:unverified]`).

- **P5 (Panel 4 — E2E Head-to-Head Benchmarks):**
  - `W = 16` negation Pollard $\rho$ verifies `112/112` (`100.0%`) exact cold solves across `28` curves (`12..18b`) with `OLS` slope in `[0.42, 0.58]` (`~ 0.50`) and `O(1)` RAM (`< 1 KiB`), while Borel-PH (`16/16`, `OLS < 0.15` on smooth controls) achieves `0/28` cold solves, Schoof–CRT (`24/24` curve order) achieves `0/28` cold ECDLP solves, and the `E[N]` $G_2$-eigenspace bit-width floor $\operatorname{ord}_N(p)\log_2 p$ scales at `OLS in [0.80, 1.20]` (`~ 1.00 >> 0.50`) (`[pcc:unverified]`).

- **P6 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/SerreOpenImageGl2ModEllGaloisEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, zero external dependencies, and standard axioms `[propext, Quot.sound]` only, including `frob_det_one_minus_eq_order`, `prime_order_no_small_borel_eigenvalue`, `frob_eigenspaces_disjoint`, `g2_rational_iff_ord_divides`, and concrete `secp256k1` certification for all $\ell \in \{2, 3, 5, 7, 11, 13, 17, 19, 23, 29\}$ (`[pcc:unverified]`).
