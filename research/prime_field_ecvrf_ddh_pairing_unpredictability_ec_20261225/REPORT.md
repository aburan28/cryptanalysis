# Wave 107C Report: Prime-Field `E(F_p)` Elliptic-Curve Verifiable Random Function (`ECVRF`, RFC 9381) DDH Pseudorandomness, Chaum–Pedersen HVZK Zero-Knowledge Wall, Supersingular `k = 2` Pairing Collapse & Nonce-Reuse Extraction (`PRIME-ELLIPTIC-CURVE-VERIFIABLE-RANDOM-FUNCTION-VRF-DDH-PAIRING-WALL-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-CURVE-VERIFIABLE-RANDOM-FUNCTION-VRF-DDH-PAIRING-WALL-20261225` (`EXP-PVRF-001`)
- **Branch:** `research/prime-ecvrf-ddh-pairing-unpredictability-ec-20261225` (Commit 2 engine SHA `2ae52102bc`)
- **Bench Record:** `benchmarks/records/20261226T1717Z-prime-ecvrf-ddh-pairing-unpredictability-ec.json` (`commit_dirty: false`, `wall_s: 1.439 s`, raw `benchmarks/20261225-prime-ecvrf-ddh-pairing-unpredictability-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/{sha256,arith,ec,pairing,vrf,rho,stats,panels,lib,main}.rs`, `5/5` release tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/EcvrfDdhPairingUnpredictabilityEcWall.lean`, `leanprover/lean4:v4.34.1`, `265` public constructive theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `[propext, Quot.sound]` only, `1.444 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, count, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 107C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed cold prime-order `E(F_p)` `ECVRF` DDH pseudorandomness and Chaum–Pedersen HVZK zero-knowledge wall, sharply contrasted against `100.0%` polylog `k = 2` pairing unpredictability collapse and `100.0%` `O(1)` nonce-reuse key extraction `[pcc:unverified]`.**

1. **Positive Control A (`ECVRF` Prove/Verify + Supersingular `k = 2` Pairing DDH Collapse):** Across `24` prime-order curves (`12..18b`, `10` messages/curve), our RFC-9381-style `ECVRF` achieves **`240/240` (`100.0%`)** completeness (`Verify == true`), **`240/240` (`100.0%`)** uniqueness (identical $\Gamma$ and $\beta$ across independent nonces), and **`240/240` (`100.0%`)** tampered-$\Gamma'$ rejection. Conversely, across `16` supersingular $k = 2$ curves $E(\mathbb{F}_p): y^2 = x^3 + x$ ($p \equiv 3 \pmod 4$, prime subgroup order $N \mid (p + 1)$, distortion map $\phi(x, y) = (-x, i y)$ over $\mathbb{F}_{p^2}$), the exact modified Tate pairing $\hat{e}(G, \Gamma) \stackrel{?}{=} \hat{e}(pk, H(m))$ verifies bilinearity on **`16/16`** curves and shatters `ECVRF` unpredictability on **`16/16`** curves: **`160/160` (`100.0%`)** real VRF outputs pass, **`160/160` (`100.0%`)** random $R$ are rejected, pooled **`ROC-AUC = 1.0000`**, **`MI_bc = 1.0000` bits**, in polylog $O(\log p)$ cost (`431.1` mean $\mathbb{F}_p$-muls, OLS slope **`0.0884 [0.0714, 0.1055]`**, $R^2 = 0.900$) `[pcc:unverified]`.
2. **Positive Control B (Nonce-Reuse Chaum–Pedersen DLEQ `O(1)` Extraction):** Across `24` prime-order curves (`12..18b`, `10` pairs/curve), reusing a single DLEQ nonce $r$ across two distinct messages $(m_1, m_2)$ (`c_1 != c_2`) recovers exact secret keys `sk_rec = (s_1 - s_2)(c_1 - c_2)^{-1} mod N` with `[sk_rec]G == pk` on **`240/240` (`100.0%`)** pairs in constant `4` modular operations (`O(1)`) `[pcc:unverified]`.
3. **Cold Prime-Order `E(F_p)` DDH & HVZK Zero-Knowledge Walls (Panels 3A & 3B):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4`/bitwidth `12..18b`), **`28/28` (`100.0%`)** satisfy $\gcd(N, p^d - 1) = 1$ for all $d \le 12$ (`min k_emb = 1,031`, zero small-degree pairing transfer). In **Panel 3A** (`28,000` DDH tuples + `14,000` fresh-key `LSB(sk)` tuples), coordinate, cross-Legendre, raw Miller-line, and pairwise-difference probes yield **`0/28` distinguishable curves** (`mean ROC-AUC = 0.4977`, `mean MI_bc = 0.0008` bits, `pooled MI_bc = 0.0002` bits, `max |Z| = 2.815 < 3.5`, `pooled LSB Z = -0.807`, **`0/28` cold VRF DDH breaks**). In **Panel 3B** (`28,000` transcripts + `14,000` fresh-key `LSB(sk)` transcripts), **`14,000/14,000` (`100.0%`)** `sk`-free HVZK-simulated proofs pass the exact `ECVRF` verifier alongside `14,000/14,000` honest proofs, with **`0/28` distinguishable curves** on `(c, s, x(U), x(V))` or `LSB(sk)` (`mean ROC-AUC = 0.4987`, `mean MI_bc = 0.0008` bits, `pooled MI_bc = 0.0001` bits, `max |Z| = 2.660 < 3.5`, `pooled LSB Z = +0.987`, **`0/28` cold transcript key-recovery solves**) `[pcc:unverified]`.
4. **End-to-End Head-to-Head Benchmark & Pure Core Lean 4 Formalization (Panels 4 & 5):** Across all `28` cold curves (`4` keys/curve = `112` targets), live `W = 16` cycle-free negation Pollard rho verifies **`112/112` (`100.0%`)** `[sk_rec]G == pk` solves in strictly $O(1)$ RAM (**`720 B < 1 KiB`**), `mean S = 1.487`, OLS `gops` slope **`0.4642 [0.3728, 0.5555]`** (`fmuls` slope **`0.4647 [0.3733, 0.5561]`**, $R^2 = 0.808$, `0.50` inside 95% CI), versus **`0/28`** cold `ECVRF` DDH / multi-query / DLEQ-transcript solves. Panel 5 certifies **`265`** public constructive theorems in zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`, `[propext, Quot.sound]` only, `1.444 s` build) `[pcc:unverified]`.

---

## 2. Panel 1 & Panel 2 — Positive Controls (`ECVRF`, `k = 2` Pairing Collapse & Nonce-Reuse Extraction)

| Control Panel | Curves | Instances | Exact Pass / Recovery | Statistical / Cost Metric `[pcc:unverified]` | Complexity |
|---|---:|---:|---:|---|---|
| **P1A: RFC-9381 `ECVRF` Prove/Verify** | `24` (`12..18b`) | `240` proofs | **`240/240`** complete, **`240/240`** unique, **`240/240`** tamper rej | `100.0%` sound & complete `[pcc:unverified]` | $O(\log N)$ |
| **P1B: Supersingular `k = 2` Modified Tate Pairing** | `16` (`12..18b`) | `160` real + `160` rand | **`16/16`** curves broken (`160/160` pass, `160/160` rej) | `ROC-AUC = 1.0000`, `MI_bc = 1.0000` bits, `431.1` mean fmuls (`slope = 0.0884`) `[pcc:unverified]` | **$O(\log p)$** |
| **P2: Chaum–Pedersen DLEQ Nonce Reuse** | `24` (`12..18b`) | `240` pairs | **`240/240` (`100.0%`)** `[sk_rec]G == pk` | `4.0` mod-ops/recovery (`sk_rec = (s_1-s_2)(c_1-c_2)^{-1} mod N`) `[pcc:unverified]` | **$O(1)$** |

---

## 3. Panel 3A & Panel 3B — Cold Prime-Order `E(F_p)` DDH & HVZK Zero-Knowledge Walls (`28` Curves, `12..18b`)

Every cold curve (`4`/bitwidth across `12..18b`) satisfies $\gcd(N, p^d - 1) = 1$ for all $1 \le d \le 12$ (`28/28`, `min k_emb = 1,031`) `[pcc:unverified]`.

| Bitwidth | Curves | `min k_emb` | P3A DDH Mean AUC | P3A `max \|Z\|` | P3A `max MI_bc` | P3B Sim Verify | P3B HVZK Mean AUC | P3B `max \|Z\|` | P3B `max MI_bc` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4` | `1,031` | `0.4961` | `2.159` | `0.0097` | `2,000/2,000` | `0.5017` | `1.938` | `0.0076` |
| `13b` | `4` | `1,424` | `0.4940` | `1.792` | `0.0105` | `2,000/2,000` | `0.4978` | `1.895` | `0.0078` |
| `14b` | `4` | `1,271` | `0.4980` | `2.815` | `0.0071` | `2,000/2,000` | `0.4941` | `1.890` | `0.0241` |
| `15b` | `4` | `3,203` | `0.5012` | `2.384` | `0.0085` | `2,000/2,000` | `0.4950` | `2.660` | `0.0056` |
| `16b` | `4` | `2,834` | `0.4965` | `1.867` | `0.0074` | `2,000/2,000` | `0.4977` | `2.287` | `0.0117` |
| `17b` | `4` | `5,320` | `0.4946` | `2.337` | `0.0022` | `2,000/2,000` | `0.4985` | `1.662` | `0.0059` |
| `18b` | `4` | `21,859` | `0.5032` | `2.195` | `0.0058` | `2,000/2,000` | `0.5060` | `2.149` | `0.0101` |
| **All (`28`)** | **`28`** | **`1,031`** | **`0.4977`** | **`2.815`** (`<3.5`) | **`0.0002`** (pooled) | **`14,000/14,000`** | **`0.4987`** | **`2.660`** (`<3.5`) | **`0.0001`** (pooled) |

- **Pooled `LSB(sk)` Neutrality:** Across `14,000` fresh keys in Panel 3A (`x(Gamma)` vs `LSB(sk)`), `pooled AUC = 0.4961` (`Z = -0.807`); across `14,000` fresh keys in Panel 3B (`s = (r + c*sk) mod N` vs `LSB(sk)`), `pooled AUC = 0.5048` (`Z = +0.987`). Zero distinguishable curves (`0/28` in Panel 3A, `0/28` in Panel 3B) `[pcc:unverified]`.

---

## 4. Panel 4 — End-to-End Head-to-Head Benchmark (`28` Cold Curves, `112` Targets) `[pcc:unverified]`

| Bitwidth | Cold Targets | `W=16` Neg-Rho Verified | Mean Rho `gops` | Mean Rho `fmuls` | Mean `S = gops/sqrt(N)` | Rho RAM | `k=2` Pairing `fmuls` | Cold VRF / DLEQ Solves `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `16` | `16/16` | `85.6` | `258.7` | `1.746` | `720 B` | `352.0` | `0 / 0` |
| `13b` | `16` | `16/16` | `88.5` | `266.9` | `1.292` | `720 B` | `368.0` | `0 / 0` |
| `14b` | `16` | `16/16` | `210.8` | `637.1` | `1.988` | `720 B` | `397.0` | `0 / 0` |
| `15b` | `16` | `16/16` | `166.5` | `503.6` | `1.058` | `720 B` | `426.0` | `0 / 0` |
| `16b` | `16` | `16/16` | `261.4` | `791.4` | `1.155` | `720 B` | `455.0` | `0 / 0` |
| `17b` | `16` | `16/16` | `592.2` | `1,791.0` | `1.832` | `720 B` | `464.7` | `0 / 0` |
| `18b` | `16` | `16/16` | `606.4` | `1,834.9` | `1.340` | `720 B` | `502.7` | `0 / 0` |
| **Total / OLS** | **`112`** | **`112/112` (`100%`)** | **slope `0.4642`** `[0.373, 0.556]` | **slope `0.4647`** `[0.373, 0.556]` | **`1.487`** | **`720 B`** (`<1 KiB`) | **slope `0.0884`** (`O(log p)`) | **`0/28` / `0/28`** |

---

## 5. Panel 5 — Pure Core Lean 4 Formalization (`265` Theorems, `0 sorry`)

File: `lean/EcvrfDdhPairingUnpredictabilityEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, **`265`** public constructive theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `#print axioms` strictly `[propext, Quot.sound]` / `[propext]`, `1.444 s` fresh clean build) `[pcc:unverified]`.

Key machine-checked theorem families:
- **Chaum–Pedersen DLEQ Completeness, Special Soundness & VRF Uniqueness:** `dleq_completeness`, `dleq_special_soundness_extract_pk`, `dleq_special_soundness_extract_gamma`, `dleq_special_soundness_full`, `ecvrf_uniqueness_from_witnesses`, `ecvrf_soundness_rejects_wrong_gamma`, `ecvrf_tamper_gamma_changes_v`, and exact `O(1)` nonce-reuse extraction (`nonce_reuse_s_diff_mod`, `nonce_reuse_exact_sk_recovery`, `nonce_reuse_verifies_pk`, `nonce_reuse_recovers_r`) `[pcc:unverified]`.
- **Exact HVZK Bijection & Zero Total Variation Distance (`TVD == 0`):** `hvzk_shift_left_inv`, `hvzk_shift_right_inv`, `hvzk_shift_bijective` (`r |-> (r + c*sk) mod N` on `Fin N`), `hvzk_sim_verifies_dleq`, `hvzk_sim_matches_honest_transcript`, `sumNat_shift_any`, `hvzk_event_count_eq`, **`hvzk_tvd_zero`**, **`hvzk_full_transcript_tvd_zero`**, `hvzk_lsb_sk_zero_bias`, and `hvzk_multi_query_tvd_zero` `[pcc:unverified]`.
- **Bilinear Pairing DDH Decision Collapse & Supersingular `k = 2` Distortion Map:** `pairing_smul_both`, `pairing_ddh_eq_of_vrf`, `pairing_ddh_rejects_non_vrf`, `pairing_ddh_iff_vrf`, `supersingular_distortion_map_on_curve` ($(i y)^2 = (-x)^3 + (-x)$ over any `CommRingLike` with $i^2 = -1$), `supersingular_exact_k_eq_2` ($p \not\equiv 1 \pmod N \wedge p^2 \equiv 1 \pmod N$), and `supersingular_final_exp_factor` `[pcc:unverified]`.
- **Concrete `secp256k1`, `P-256` & `Ed25519` Coprimality & Master Dichotomy:** kernel-verified quotient-remainder and Bézout proofs establishing `secp256k1_no_embedding_le_24` ($k_{\mathrm{emb}}(\mathrm{secp256k1}) > 24$), `secp256k1_gcd_p_n`, `secp256k1_gcd_d1_eq_one`..`secp256k1_gcd_d12_eq_one`, `secp256k1_hvzk_tvd_zero`, `p256_no_embedding_le_12`, `ed25519_no_embedding_le_12`, `rho_w16_ram_lt_1kib`, and `wave107c_master_dichotomy_theorem` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `240/240` `ECVRF` complete/unique/tamper-rej; `16/16` `k=2` curves broken (`160/160` real, `160/160` rand, `AUC=1.0`, `MI_bc=1.0`, `O(log p)`) | `240/240` complete, unique, tamper-rej; `16/16` broken (`160/160` pass, `160/160` rej, `AUC=1.0000`, `MI_bc=1.0000` bits, `slope=0.0884`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `240/240` (`100.0%`) exact `O(1)` secret-key recoveries under Chaum–Pedersen DLEQ nonce reuse | `240/240` (`100.0%`) exact `sk_rec == sk` & `[sk_rec]G == pk` in `4` mod-ops | **Confirmed** `[pcc:unverified]` |
| **P3** | `28/28` cold curves coprime for `d<=12`; `0/28` distinguishable across `28,000` DDH tuples & `LSB(sk)` (`AUC~0.50`, `MI_bc~0`, `max|Z|<3.5`) | `28/28` coprime (`min k_emb=1,031`); `0/28` dist, `AUC=0.4977`, `pooled MI_bc=0.0002` bits, `max|Z|=2.815<3.5`, `0/28` breaks | **Confirmed** `[pcc:unverified]` |
| **P4** | `14,000/14,000` HVZK-simulated proofs pass exact verifier; `0/28` distinguishable on `(c,s,x(U),x(V))` or `LSB(sk)` (`max|Z|<3.5`, `0/28` solves) | `14,000/14,000` sim & `14,000/14,000` real pass; `0/28` dist, `AUC=0.4987`, `pooled MI_bc=0.0001` bits, `max|Z|=2.660<3.5`, `0/28` solves | **Confirmed** `[pcc:unverified]` |
| **P5** | `112/112` verified `W=16` neg-rho (`<1 KiB` RAM, `OLS~0.50`) vs `0/28` cold VRF/DLEQ solves; `>=165` Lean 4 theorems (`0 sorry`, `<15 s`) | `112/112` verified (`720 B` RAM, `gops` slope `0.4642`, `fmuls` `0.4647`) vs `0/28`; `265` Lean theorems (`0 sorry`, `[propext, Quot.sound]`, `1.444 s`) | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PVRF-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{sha256,arith,ec,pairing,vrf,rho,stats,panels,lib,main}.rs`, `lean/EcvrfDdhPairingUnpredictabilityEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1717Z-prime-ecvrf-ddh-pairing-unpredictability-ec.json`, `benchmarks/20261225-prime-ecvrf-ddh-pairing-unpredictability-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave107c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
