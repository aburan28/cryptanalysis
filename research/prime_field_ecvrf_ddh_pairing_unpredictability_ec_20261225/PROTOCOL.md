# Preregistered Protocol — Wave 107C (`PRIME-ELLIPTIC-CURVE-VERIFIABLE-RANDOM-FUNCTION-VRF-DDH-PAIRING-WALL-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-CURVE-VERIFIABLE-RANDOM-FUNCTION-VRF-DDH-PAIRING-WALL-20261225` (`EXP-PVRF-001`)
- **Branch:** `research/prime-ecvrf-ddh-pairing-unpredictability-ec-20261225`
- **Owner:** Antigravity Wave 107C (`2026-12-25`)
- **Scope:** Rigorous empirical and formal audit of whether Elliptic-Curve Verifiable Random Function (`ECVRF`, RFC 9381) outputs $(H(m_i), \Gamma_i = [sk] H(m_i))$ or their Chaum–Pedersen DLEQ proof transcripts $(U, V, c, s)$ leak any DDH/pseudorandomness or scalar-bit information on cold prime-order $E(\mathbb{F}_p)$, contrasted against supersingular $k = 2$ pairing curves (where modified Tate pairings break `ECVRF` unpredictability in $O(\log p)$) and nonce-reuse Chaum–Pedersen transcripts (where $sk$ collapses in $O(1)$) `[pcc:unverified]`.
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, count, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Research Questions

1. **Q1 (Positive Control A — Complete `ECVRF` Prove/Verify & Pairing `k = 2` DDH Unpredictability Collapse):**
   Does our zero-dependency RFC-9381-style `ECVRF` implementation achieve `240/240` (`100.0%`) completeness, `240/240` (`100.0%`) uniqueness, and `240/240` (`100.0%`) tampered-$\Gamma'$ rejection across `24` prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `10` messages/curve), while on `16` supersingular $k = 2$ curves $E(\mathbb{F}_p): y^2 = x^3 + x$ ($p \equiv 3 \pmod 4$, distortion map $\phi(x, y) = (-x, i y)$ over $\mathbb{F}_{p^2}$, prime subgroup order $N \mid (p + 1)$), the exact modified Tate pairing $\hat{e}(G, \Gamma) = e_N(G, \phi(\Gamma))^{(p^2-1)/N}$ vs $\hat{e}(pk, H(m))$ breaks `ECVRF` DDH unpredictability on `16/16` curves (`160/160` real VRF outputs pass `100.0%`, `160/160` random $R$ rejected `100.0%`, `ROC-AUC = 1.0000`, `MI_bc = 1.0000` bits, $O(\log p)$ distinguishing ops) `[pcc:unverified]`?

2. **Q2 (Positive Control B — Nonce-Reuse Chaum–Pedersen DLEQ `O(1)` Secret-Key Extraction):**
   Across `24` prime-order curves (`12..18b`, `10` nonce-reuse pairs/curve = `240` pairs), when the same DLEQ nonce $r$ is reused across two distinct messages $(m_1, m_2)$ with $c_1 \ne c_2 \pmod N$, does $sk_{\mathrm{rec}} = (s_1 - s_2)(c_1 - c_2)^{-1} \bmod N$ recover the exact secret key `[sk_rec]G == pk` on `240/240` (`100.0%`) pairs in $O(1)$ operations `[pcc:unverified]`?

3. **Q3 (Cold Prime-Order $E(\mathbb{F}_p)$ DDH / `ECVRF` Output Pseudorandomness Wall — Panel 3A):**
   Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4`/bitwidth `12..18b`, verifying `28/28` satisfy $\gcd(N, p^d - 1) = 1$ for all $d \le 12$), do `28,000` tuples (`500` real VRF tuples `(pk, H(m_i), [sk] H(m_i))` and `500` random tuples `(pk, H(m_i), [r_i] G)` per curve) plus `14,000` fresh-key tuples (`500`/curve for `LSB(sk)`) exhibit zero DDH distinguishability and zero `LSB(sk)` leakage across coordinate, Legendre, raw Miller-line, and pairwise-difference features (`0/28` curves distinguishable, `mean ROC-AUC ~ 0.50`, `MI_bc ~ 0`, `max |Z| < 3.5`, `0/28` cold VRF DDH breaks) `[pcc:unverified]`?

4. **Q4 (Cold Prime-Order $E(\mathbb{F}_p)$ Chaum–Pedersen HVZK Transcript Zero-Knowledge Wall — Panel 3B):**
   Across the same `28` cold prime-order $E(\mathbb{F}_p)$ curves (`28,000` transcripts: `500` honest-prover DLEQ proofs `(U, V, c, s)` + `500` HVZK-simulated proofs `(sG - c*pk, sH - c*Gamma, c, s)` created without `sk` per curve, plus `14,000` fresh-key transcripts for `LSB(sk)`), do `14,000/14,000` (`100.0%`) HVZK-simulated proofs pass the exact `ECVRF` verifier while remaining statistically indistinguishable from honest transcripts on `(c, s, x(U), x(V))` with zero `LSB(sk)` leakage (`0/28` curves distinguishable, `mean ROC-AUC ~ 0.50`, `MI_bc ~ 0`, `max |Z| < 3.5`, `0/28` cold transcript key-recovery solves) `[pcc:unverified]`?

5. **Q5 (E2E Head-to-Head Benchmark & Pure Core Lean 4 Formalization — Panels 4 & 5):**
   Across all `28` cold curves (`4` keys/curve = `112` targets), does live `W = 16` negation Pollard rho verify `112/112` (`100.0%`) solves in $O(1)$ RAM (`< 1 KiB`, OLS slope `~0.50`) versus `0/28` cold `ECVRF` DDH / multi-query / DLEQ-transcript solves, and can Chaum–Pedersen completeness, special-soundness extraction, VRF uniqueness, exact HVZK bijection (`TVD == 0`), bilinear pairing DDH collapse, and `secp256k1` embedding-degree coprimality be certified in zero-dep core Lean 4 `v4.34.1` with `>= 165` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, and `< 15 s` build time `[pcc:unverified]`?

---

## 2. Experimental Design & Frozen Controls

All curves, keys, messages, nonces, random tuples, and Pollard-rho walks are generated deterministically from `SEEDS.json` (`splitmix64-v1`) with domain-separated SHA-256 hashing. Zero parameters are tuned after observing outputs.

### Panel 1 — Positive Control A: Exact `ECVRF` Prove/Verify & Supersingular `k = 2` Pairing DDH Collapse
- **Part 1A (`ECVRF` Completeness, Uniqueness, Tampered-$\Gamma'$ Rejection):**
  - `24` prime-order curves $E(\mathbb{F}_p)$ spanning `12..18b` (`3` each at `12, 13, 14, 15b`; `4` each at `16, 17, 18b`), `10` messages/curve = `240` proofs.
  - Exact RFC-9381-style `hash_to_curve` (SHA-256 try-and-increment), `ECVRF_Prove` ($\Gamma = [sk]H$, $U = [r]G$, $V = [r]H$, $c = H_{\mathrm{pts}}(G, pk, H, \Gamma, U, V) \bmod N$, $s = (r + c \cdot sk) \bmod N$, $\beta = \mathrm{SHA256}(\text{"ECVRF\_proof\_to\_hash"} \parallel \Gamma)$), and `ECVRF_Verify`.
  - Verify `240/240` completeness, `240/240` uniqueness (independent nonce $r' \ne r$ gives identical $\Gamma$ and $\beta$), and `240/240` tampered-$\Gamma'$ rejection.
- **Part 1B (Supersingular `k = 2` Pairing DDH Unpredictability Collapse):**
  - `16` supersingular $k = 2$ curves $E(\mathbb{F}_p): y^2 = x^3 + x$ with $p \equiv 3 \pmod 4$, prime subgroup order $N \mid (p + 1)$ (`12..18b`), distortion map $\phi(x, y) = (-x, i y)$ over $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$.
  - Exact Miller-loop reduced modified Tate pairing $\hat{e}(P, Q) = f_{N, P}(\phi(Q))^{(p^2 - 1)/N} \in \mu_N \subset \mathbb{F}_{p^2}^*$.
  - Per curve: verify non-degeneracy $\hat{e}(G, G) \ne 1$, order $\hat{e}(G, G)^N = 1$, and exact bilinearity; then test `10` real VRF outputs `(pk, H(m_i), [sk] H(m_i))` vs `10` random outputs `(pk, H(m_i), [r_i] G)` (`160` real + `160` random = `320` tuples) via $\hat{e}(G, Y) \stackrel{?}{=} \hat{e}(pk, H(m_i))$, recording exact `ROC-AUC`, `MI_bc`, and $\mathbb{F}_p$-multiplication cost $O(\log p)$.

### Panel 2 — Positive Control B: Nonce-Reuse Chaum–Pedersen DLEQ `O(1)` Key Extraction
- `24` prime-order curves (`12..18b`), `10` nonce-reuse message pairs/curve = `240` pairs.
- For each pair $(m_1, m_2)$ proved with reused nonce $r$ ($c_1 \ne c_2 \pmod N$), compute $sk_{\mathrm{rec}} = (s_1 - s_2)(c_1 - c_2)^{-1} \bmod N$ in $O(1)$ and verify exact `sk_rec == sk` and `[sk_rec]G == pk` on `240/240` (`100.0%`) pairs.

### Panel 3A — Cold Prime-Order `E(F_p)` DDH / `ECVRF` Output Pseudorandomness Wall
- `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4`/bitwidth across `12..18b`), verifying `28/28` satisfy $\gcd(N, p^d - 1) = 1$ for all $1 \le d \le 12$ and measuring exact $k_{\mathrm{emb}} = \mathrm{ord}_N(p)$.
- Per curve: `500` real VRF tuples `(pk, H(m_i), [sk] H(m_i))` and `500` random tuples `(pk, H(m_i), [r_i] G)` (`28,000` tuples total), plus `500` fresh-key tuples/curve (`14,000` keys) for `LSB(sk)`.
- Probe `4` feature families: (1) normalized coordinate `x(Y)/p`, (2) cross-Legendre symbol product $\left(\frac{x(Y)-x(H)}{p}\right)\left(\frac{x(pk)-x(G)}{p}\right)$, (3) raw Miller-line evaluation $\ell_{G, pk}(Y) / p$, (4) pairwise coordinate difference $((x(Y) - x(pk)) \bmod p) / p$. Compute exact `ROC-AUC`, Mann-Whitney `Z`, and Miller-Madow bias-corrected `MI_bc` (8 bins).

### Panel 3B — Cold Prime-Order `E(F_p)` Chaum–Pedersen HVZK Transcript Zero-Knowledge Wall
- Same `28` cold prime-order curves: per curve `500` honest-prover DLEQ proofs `(U, V, c, s)` and `500` HVZK-simulated proofs `(U = [s]G - [c]pk, V = [s]H - [c]\Gamma, c, s)` created without `sk` (`28,000` transcripts total), plus `500` fresh-key transcripts/curve (`14,000` keys) for `LSB(sk)`.
- Verify `14,000/14,000` (`100.0%`) HVZK-simulated proofs pass the exact `ECVRF` verifier (algebraic DLEQ equations + programmed-RO challenge equality).
- Probe statistical distinguishability on `(c/N, s/N, x(U)/p, x(V)/p)` and `LSB(sk)` predictability: exact `ROC-AUC`, Mann-Whitney `Z`, and `MI_bc`.

### Panel 4 — E2E Head-to-Head Benchmark
- Live `W = 16` negation Pollard rho (`4` keys/curve = `112` targets across all `28` cold curves): verify `112/112` (`100.0%`) exact `[sk_rec]G == pk`, `O(1)` RAM `< 1 KiB`, OLS `log_2(gops)` slope `~0.50`, contrasted against `0/28` cold `ECVRF` DDH / multi-query / DLEQ-transcript solves, `16/16` pairing DDH breaks, and `240/240` nonce-reuse key extractions.

### Panel 5 — Pure Core Lean 4 Formalization
- File: `lean/EcvrfDdhPairingUnpredictabilityEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 165` public constructive theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `[propext, Quot.sound]` only, `timeout 15 lake build`).

---

## 3. Invalidation & Runtime Gates

- Zero-dependency `#![forbid(unsafe_code)]` Rust crate, `0` `cargo clippy --all-targets -- -D warnings` warnings, `timeout 15 cargo test --release` `< 2 s`, full benchmark `< 5 s`.
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`, `< 20 s`), Otto `verify` (`accept`), `otto audit --reverify` (exit `0`), `otto lint-prose REPORT.md` (exit `0`), `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
- Any verification mismatch in Panel 1/2/3B/4, any pairing bilinearity failure, or any `sorry` / custom axiom / `native_decide` in Lean 4 invalidates the run `[pcc:unverified]`.
