# Pre-Registered Predictions (`PRIME-KOBLITZ-SUBFIELD-FROBENIUS-TAU-ORBIT-EC-WALL-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Live Binary Koblitz `E_a(F_{2^m})` `<-1, tau>` Quotient Pollard Rho):** Across all `4` binary Koblitz curves (`m in {11, 13, 17, 19}`, `64` targets total):
  - `100.0%` (`400/400`) subgroup points satisfy exact $[\lambda_\tau]P = \tau(P)$, $\tau^2(P) - [\mu]\tau(P) + [2]P = \mathcal{O}$, and $|\text{Orb}_{\langle -1, \tau \rangle}(P)| = 2 m$ `[pcc:unverified]`.
  - All `3` engines (`plain`, `neg`, `frob_neg`) achieve `64/64` (`100.0%`) exact `[k_rec]G == Q` solves `[pcc:unverified]`.
  - `frob_neg` achieves empirical step speedup in `[2.5x, 5.2x]` (`~ sqrt(m)`) over negation-only rho and `[3.5x, 7.5x]` (`~ sqrt(2*m)`) over plain rho across `m in {11, 13, 17, 19}` (reaching `>= 4.0x` over plain rho at `m = 17, 19`), while all `3` engines remain locked at OLS steps-vs-`N` slope in `[0.42, 0.58]` (`~ 0.50` in `log2(N)`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed solve, any eigenvalue/orbit discrepancy, or `m = 19` plain/`<-1, tau>` speedup `< 3.5x` `[pcc:unverified]`.

- **P2 (Positive Control B — Live Doubling-Free `tau`-adic Scalar Multiplication):** Across all `4` Koblitz curves (`640` targets = `160` scalars/curve), exact Solinas `TNAF` scalar multiplication agrees `640/640` (`100.0%`) with binary double-and-add while executing strictly `0` elliptic-curve point doublings (vs `> 0` doublings per scalar in binary double-and-add) and `100.0%` NAF non-adjacency `[pcc:unverified]`.
  - *Instrument failure threshold:* Any single scalar mismatch or any non-zero EC point doubling in `TNAF` `[pcc:unverified]`.

- **P3 (Prime-Field `m = 1` Frobenius Triviality & Base-Change Fixed-Point Wall):**
  - Across `28` cold generic prime-order `E(F_p)` curves (`12..18b`, `28,000` cold points $P = [k]G$), `28,000/28,000` (`100.0%`) satisfy $\pi(P) = (x^p, y^p) = P$ (`|Orb_pi(P)| == 1`), `0/28` curves have `|Orb_pi| > 1`, and `28/28` satisfy $j(E) \notin \{0, 1728\}$ (`|Aut(E)| = 2`, `|<-1, pi>| = 2`) `[pcc:unverified]`.
  - Across `16` curves lifted to `E(F_{p^3})` (`F_{p^3} = F_p[u]/(u^3 - c)`), `1,600/1,600` (`100.0%`) genuine extension points $R \in E(\mathbb{F}_{p^3}) \setminus E(\mathbb{F}_p)$ satisfy `|Orb_pi(R)| == 3`, whereas `1,600/1,600` (`100.0%`) base-changed $\mathbb{F}_p$-rational points $P \in E(\mathbb{F}_p) \subset E(\mathbb{F}_{p^3})$ STILL satisfy $\pi(P) = P$ (`|Orb_pi(P)| == 1`) `[pcc:unverified]`.

- **P4 (Cold `E(F_p)` Quotient-Rho Equivalence-Class Ceiling):** Across all `28` cold prime-order `E(F_p)` curves (`112` cold targets), `fp_rho_plain`, `fp_rho_neg`, and `fp_rho_frob_neg` all verify `112/112` (`100.0%`) exact `[k_rec]G == Q` solves with OLS steps-vs-`N` slopes in `[0.45, 0.55]` (`O(1)` working memory `< 2 KiB`), `fp_rho_neg` beats `fp_rho_plain` by `[1.20x, 1.65x]` (`~ sqrt(2) = 1.414x`), and adding $\pi$ over negation alone yields exact `1.000x` (`|Welch Z| < 1.0`, `0.000` bits gained!) in steps while strictly increasing `fmul` cost `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* If `fp_rho_frob_neg` beat `fp_rho_neg` by `> 1.05x` (`Welch Z > 2.0`) or achieved OLS slope `< 0.44` `[pcc:unverified]`.

- **P5 (Core Lean 4 Formalization):** `lean/KoblitzSubfieldFrobeniusTauOrbitEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, and standard axioms `[propext, Quot.sound]` only, certifying prime-field Frobenius triviality (`|Orb_pi(P)| = 1` including under base change), Koblitz $\tau^2 - \mu\tau + 2 = 0$ and `<= sqrt(2*m)` logarithmic bound, and concrete `NIST K-283`, `NIST P-256`, and `secp256k1` security bounds `[pcc:unverified]`.
