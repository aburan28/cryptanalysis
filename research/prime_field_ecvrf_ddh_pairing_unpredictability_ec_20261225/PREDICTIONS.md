# Pre-Registered Predictions (`PRIME-ELLIPTIC-CURVE-VERIFIABLE-RANDOM-FUNCTION-VRF-DDH-PAIRING-WALL-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Exact `ECVRF` Prove/Verify & Supersingular `k = 2` Pairing DDH Collapse):**
  - Across `24` prime-order curves (`12..18b`, `10` messages/curve = `240` proofs), RFC-9381-style `ECVRF` achieves `240/240` (`100.0%`) completeness (`Verify == true`), `240/240` (`100.0%`) uniqueness (identical $\Gamma$ and $\beta$ under independent nonces), and `240/240` (`100.0%`) tampered-$\Gamma'$ rejection `[pcc:unverified]`.
  - Across `16` supersingular $k = 2$ curves ($p \equiv 3 \pmod 4$, $y^2 = x^3 + x$, prime subgroup order $N \mid (p + 1)$), the modified Tate pairing $\hat{e}(G, \Gamma) \stackrel{?}{=} \hat{e}(pk, H(m))$ breaks `ECVRF` unpredictability on `16/16` curves: `160/160` (`100.0%`) real VRF outputs pass, `160/160` (`100.0%`) random $R$ rejected, `ROC-AUC = 1.0000`, `MI_bc = 1.0000` bits, with polylog $O(\log p)$ distinguishing field-op cost `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed proof check, tampered acceptance, pairing bilinearity error, or `ROC-AUC < 1.0` on $k = 2$ curves `[pcc:unverified]`.

- **P2 (Positive Control B — Nonce-Reuse Chaum–Pedersen DLEQ `O(1)` Key Extraction):**
  - Across `24` prime-order curves (`10` nonce-reuse pairs/curve = `240` pairs), $sk_{\mathrm{rec}} = (s_1 - s_2)(c_1 - c_2)^{-1} \bmod N$ recovers exact `sk` (`[sk_rec]G == pk`) on `240/240` (`100.0%`) pairs in $O(1)$ modular operations `[pcc:unverified]`.
  - *Instrument failure threshold:* Any recovery failure among the `240` nonce-reuse pairs `[pcc:unverified]`.

- **P3 (Cold Prime-Order `E(F_p)` DDH / `ECVRF` Output Pseudorandomness Wall — Panel 3A):**
  - All `28/28` cold prime-order $E(\mathbb{F}_p)$ curves (`4`/bitwidth `12..18b`) satisfy $\gcd(N, p^d - 1) = 1$ for all $d \le 12$ (`0/28` small-degree pairing transfer).
  - Across `28,000` DDH tuples (`500` real + `500` random per curve) and `14,000` fresh-key tuples (`LSB(sk)`), coordinate, Legendre, raw Miller-line, and pairwise-difference features yield `0/28` distinguishable curves (`mean ROC-AUC` in `[0.495, 0.505]`, `MI_bc ~ 0`, `max |Z| < 3.5`), `0/28` cold VRF DDH breaks `[pcc:unverified]`.
  - *Falsification of wall / positive lead:* Any curve showing reproducible Bonferroni-significant DDH distinguishability (`|Z| >= 4.0`, `AUC >= 0.55`) or `LSB(sk)` leakage across fresh seeds `[pcc:unverified]`.

- **P4 (Cold Prime-Order `E(F_p)` Chaum–Pedersen HVZK Transcript Zero-Knowledge Wall — Panel 3B):**
  - Across `28` cold curves (`28,000` transcripts: `14,000` honest + `14,000` HVZK-simulated), `14,000/14,000` (`100.0%`) HVZK-simulated proofs pass the exact `ECVRF` verifier.
  - Real vs HVZK-simulated transcripts on `(c, s, x(U), x(V))` and fresh-key `LSB(sk)` probes yield `0/28` distinguishable curves (`mean ROC-AUC` in `[0.495, 0.505]`, `MI_bc ~ 0`, `max |Z| < 3.5`), `0/28` cold transcript key-recovery solves `[pcc:unverified]`.

- **P5 (E2E Head-to-Head Benchmark & Pure Core Lean 4 Formalization — Panels 4 & 5):**
  - Live `W = 16` negation Pollard rho solves `112/112` (`100.0%`) targets across all `28` cold curves with `O(1)` RAM `< 1 KiB` and OLS `log_2(gops)` slope in `[0.44, 0.56]` (`~0.50`), vs `0/28` cold `ECVRF` DDH / multi-query / DLEQ-transcript solves `[pcc:unverified]`.
  - `lean/EcvrfDdhPairingUnpredictabilityEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 165` public constructive theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, and `[propext, Quot.sound]` only `[pcc:unverified]`.
