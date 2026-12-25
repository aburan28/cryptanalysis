# MD5 / SHA-1 Legacy Hash Cryptanalysis — Research Lane Note

**Assessment date:** 2026-12-17  
**Model knowledge boundary:** My training data is dense through roughly late 2024 and thin/partial through early-to-mid 2025. Nothing after that boundary is asserted below; everything from mid-2025 to the assessment date is pushed into §8 (“Post-cutoff verification required”). I did not browse or run tools; no experiments were executed. All new assessments, cost extrapolations, and unexecuted predictions are tagged **[pcc:unverified]**.

**Evidence labels used:** **[E]** established (peer-reviewed/standards, widely reproduced) · **[V]** bibliographic or numeric detail I recall but could not re-check (verify before citing) · **[X]** extrapolation from established results · **[N]** new proposal in this note.

---

## 1. Constructions, parameters, assumptions, generic baselines

### 1.1 MD5 (RFC 1321, Rivest, 1992) [E]
- Merkle–Damgård (MD) iteration with Davies–Meyer-style feed-forward; 512-bit message blocks; 128-bit chaining value (4 × 32-bit words A,B,C,D); 64 steps in 4 rounds (Boolean functions F, G, H, I); MD-strengthening padding with 64-bit length.
- Step: `a ← b + ((a + f(b,c,d) + M_k + K_i) <<< s_i)`, with round-dependent message-word permutation and rotation amounts.
- Security assumption (as originally intended): collision resistance 2^64, (second-)preimage resistance 2^128, pseudo-randomness of the compression function for HMAC (Bellare, CRYPTO 2006 reduction needs only PRF-ness of the keyed compression function, not collision resistance) [E].

### 1.2 SHA-1 (FIPS 180-1, 1995; current text FIPS 180-4, 2015) [E]
- MD iteration; 512-bit blocks; 160-bit chaining value (5 × 32-bit words); 80 steps in 4 rounds of 20 with f = IF, XOR, MAJ, XOR; message expansion `W_i = (W_{i-3} ⊕ W_{i-8} ⊕ W_{i-14} ⊕ W_{i-16}) <<< 1` (the `<<< 1` is the only difference from SHA-0 and is what defeats pure Chabaud–Joux linear characteristics).
- Step: `a_{i+1} = (a_i <<< 5) + f_i(b,c,d) + e + K_i + W_i`.
- Status: NIST SP 800-131A Rev. 2 (2019) disallows SHA-1 for signature generation; NIST announced (15 Dec 2022) a plan to withdraw SHA-1 entirely by 31 Dec 2030 (FIPS 180-5 to remove it; SP 800-131A Rev. 3 to transition) — final document status is post-cutoff (§8) [E/V]. IETF: RFC 6151 (MD5/HMAC-MD5 security considerations, 2011), RFC 6194 (SHA-0/SHA-1, 2011), RFC 9155 (deprecating MD5/SHA-1 signature hashes in TLS 1.2/DTLS 1.2, 2021) [E].

### 1.3 Attack-model vocabulary (used strictly below) [E]
- **Collision** (identical-prefix, IPC): same IV/prefix, two messages differing only in collision blocks. **Chosen-prefix collision (CPC):** attacker picks arbitrary P ≠ P′, then finds suffixes S, S′ with H(P‖S) = H(P′‖S′); suffix-extensible by MD structure.
- **Near-collision block:** a block pair that maps a chaining-value difference δ_in to a chosen δ_out (used to cancel the birthday-phase difference in CPC).
- **Free-start (pseudo-)collision:** attacker chooses *both* IVs (compression-function collision with IV difference). **Semi-free-start:** a single chosen IV (same for both). Neither directly yields hash collisions; they are compression-function results and strict precursors.
- **Preimage / second-preimage / pseudo-preimage** (the latter with free IV; converts to a preimage at cost ~2^{(n+k)/2+1} for a 2^k-cost pseudo-preimage, Menezes–van Oorschot–Vanstone Fact 9.99).
- **Distinguisher** (e.g., distinguishing-H on HMAC), **forgery**, **key recovery** (HMAC/NMAC), **implementation/side-channel/fault** (relevant only for keyed uses).

### 1.4 Generic baselines (classical) [E]
| Goal | MD5 (n=128) | SHA-1 (n=160) | Notes |
|---|---|---|---|
| Collision (IPC and CPC alike) | 2^64 | 2^80 | van Oorschot–Wiener parallel collision search (J. Cryptology 1999): distinguished points; memory small; constant-factor overhead ≈ 2–3× |
| Preimage / 2nd preimage (short msgs) | 2^128 | 2^160 | |
| 2nd preimage, 2^k-block message | ≈ 2^{128−k} + k·2^65 | ≈ 2^{160−k} + k·2^81 | Kelsey–Schneier, EUROCRYPT 2005 (expandable messages) |
| 2^t-multicollision | t·2^64 | t·2^80 | Joux, CRYPTO 2004 |
| Herding (Nostradamus) | ≈ 2^{128−k} + 2^{(128+k)/2+2}, min ≈ 2^87 | min ≈ 2^109 | Kelsey–Kohno, EUROCRYPT 2006 (diamond structure) |
| Length extension | 1 compression | 1 compression | Structural; not a “break” of the hash, a property of MD |

### 1.5 Generic baselines (quantum) [E/X]
- Preimage: Grover 2^{n/2} queries (MD5 2^64, SHA-1 2^80) but with long serial depth; realistic depth-limited cost far higher.
- Collision: Brassard–Høyer–Tapp (LATIN 1998) 2^{n/3} with 2^{n/3} qRAM; Chailloux–Naya-Plasencia–Schrottenloher (ASIACRYPT 2017) 2^{2n/5} time with poly quantum memory and 2^{n/5} classical memory. Bernstein (SHARCS 2009, “Cost analysis of hash collisions: will quantum computers make SHARCS obsolete?”) argues that under realistic hardware-cost accounting, classical parallel rho (2^{n/2} total work, massively parallel) is not beaten by BHT. For SHA-1 the *cryptanalytic* 2^61–2^63 classical attacks already beat every quantum generic bound in practical terms.

---

## 2. Frontier tables (through my cutoff)

Complexities are in compression-function evaluations of the target unless stated; “practical” means an actual colliding pair/forgery was produced and published.

### 2.1 MD5

| Result | Type | Steps | Time | Data/Memory | Practical | Source | Label |
|---|---|---|---|---|---|---|---|
| First full collisions (two-block, identical prefix) | collision | 64/64 | ≈2^39 (block 1) + 2^32 (block 2) | negligible | yes | Wang–Feng–Lai–Yu, ePrint 2004/199; Wang–Yu, “How to Break MD5 and Other Hash Functions,” EUROCRYPT 2005 | [E] |
| Tunnels | collision | 64 | ~1 minute on 2006 PC | — | yes | Klima, “Tunnels in Hash Functions: MD5 Collisions Within a Minute,” ePrint 2006/105 | [E] |
| Fast collision attack / fastcoll | collision | 64 | seconds on 2006–07 PC; reported ≈2^2x compressions (exact exponent: verify in Stevens 2006/2007) | — | yes | Stevens, “Fast Collision Attack on MD5,” ePrint 2006/104; Stevens MSc thesis “On collisions for MD5,” TU/e 2007 | [E]/[V] |
| Single-block collision | collision | 64 | ≈2^50 class (example published; details withheld initially) | — | yes | Xie–Feng, ePrint 2010/643; Stevens, “Single-block collision for MD5,” ePrint 2012/040 (≈2^49.8 — verify exponent) | [E]/[V] |
| Chosen-prefix collision (first) | CPC | 64 | ≈2^50 (birthday + 8 near-collision blocks) | distinguished-point birthday, moderate RAM | yes (colliding X.509 certs, different identities) | Stevens–Lenstra–de Weger, EUROCRYPT 2007 | [E] |
| Short CPC / rogue CA | CPC | 64 | ≈2^39 total (3 near-collision blocks); birthday on 200 PS3s ≈1–2 days | birthday phase memory: tens of GB class (verify) | yes (rogue CA, Dec 2008) | Stevens–Sotirov–Appelbaum–Lenstra–Molnar–Osvik–de Weger, CRYPTO 2009; journal version IJACT 2012 | [E]/[V] |
| Single-block CPC | CPC | 64 | ≈2^53.2 | — | yes (example in paper) | same CRYPTO 2009 paper | [E] |
| Flame variant | CPC | 64 | unknown (not public) | — | yes (forged Microsoft TS Licensing cert, 2012) | Stevens, “Counter-cryptanalysis,” CRYPTO 2013 (forensic reconstruction shows a previously unknown path family) | [E] |
| Blast-RADIUS CPC | CPC (online, time-bounded) | 64 | minutes on a mid-size cluster with improved HashClash (reported 3–6 min; verify hardware) | — | yes (RADIUS Access-Accept forgery, CVE-2024-3596) | Goldberg–Haller–Heninger–Milano–Shumow–Stevens–Suhl, “RADIUS/UDP Considered Harmful,” USENIX Security 2024 | [E]/[V] |
| Preimage, full MD5 | preimage | 64 | 2^123.4 (pseudo-preimage 2^116.9) | 2^45 × 11 words memory | no | Sasaki–Aoki, “Finding Preimages in Full MD5 Faster than Exhaustive Search,” EUROCRYPT 2009 | [E] |
| Preimage, reduced | preimage | 63 | 2^121 | — | no | Aoki–Sasaki, SAC 2008 | [E] |
| Concatenated-combiner weakness | distinguisher/pseudo-collision | 64 | — | — | no | Mendel–Rechberger–Schläffer, “MD5 is Weaker than Weak,” ASIACRYPT 2009 | [E] |
| HMAC-MD5 distinguishing-H; MD5-MAC key recovery | distinguisher / key rec. | 64 | 2^97 queries (dist-H) | 2^97 chosen msgs | no | Wang–Yu–Wang–Zhang, EUROCRYPT 2009 | [E]/[V] |
| NMAC-MD5 key recovery (related-key IV model) | key recovery | 64 | ≈2^51 class | — | no (model not HMAC) | Fouque–Leurent–Nguyen, CRYPTO 2007; Contini–Yin, ASIACRYPT 2006 (partial) | [E]/[V] |
| SAT finds Wang-path collision blocks | collision via SAT | 64 | hours (2006 solvers) given the path | — | yes | Mironov–Zhang, “Applications of SAT Solvers to Cryptanalysis of Hash Functions,” SAT 2006 | [E] |

Negative/structural: HMAC-MD5 has no published forgery or key recovery in the standard HMAC model; RFC 6151 states this and still deprecates for new designs [E]. Secret-suffix MAC H(m‖k) *is* existentially forgeable from any collision (Preneel–van Oorschot, CRYPTO 1995 analysis) — with fastcoll this is trivially practical [E].

### 2.2 SHA-1

| Result | Type | Steps | Time | Memory / hardware | Practical | Source | Label |
|---|---|---|---|---|---|---|---|
| Theoretical full collision | collision | 80 | 2^69 | — | no | Wang–Yin–Yu, “Finding Collisions in the Full SHA-1,” CRYPTO 2005 | [E] |
| 2^63 claim (rump 2005) | collision | 80 | 2^63 (never fully verified publicly) | — | no | Wang et al., CRYPTO 2005 rump; see Cochran, ePrint 2007/474 (critique) | [V] |
| 2^52 claim (withdrawn) | collision | 80 | — | — | no | McDonald–Hawkes–Pieprzyk, EUROCRYPT 2009 rump; later retracted | [E] |
| Automated characteristics; 64-step collision | collision | 64 | practical | — | yes | De Cannière–Rechberger, ASIACRYPT 2006 | [E] |
| 70-step collision | collision | 70 | ≈2^44 class (verify) | — | yes | De Cannière–Mendel–Rechberger, SAC 2007 | [E]/[V] |
| 73-step, 75-step collisions | collision | 73 / 75 | GPU-days class | GPUs | yes | Grechnikov, ePrint 2010/413; Grechnikov–Adinetz, ePrint 2011/641 | [E]/[V] |
| Optimal joint local-collision analysis | collision (theory) | 80 | 2^61 (near-collision 2^57.5) | — | no | Stevens, EUROCRYPT 2013 (ePrint id: verify) | [E] |
| 76-step free-start collision | free-start | 76 | ≈2^50 class; days on 64 GPUs (verify) | 64 × GTX 970 | yes | Karpman–Peyrin–Stevens, CRYPTO 2015, ePrint 2015/530 | [E]/[V] |
| Full free-start collision (“SHAppening”) | free-start | 80 | 2^57.5; ≈10 days on 64 GPUs | 64 × GTX 970 | yes | Stevens–Karpman–Peyrin, EUROCRYPT 2016, ePrint 2015/967 | [E] |
| SHAttered: first full collision | IPC (2 near-collision blocks) | 80 | 2^63.1 total; phase 1 ≈6,500 CPU-years, phase 2 ≈110 GPU-years | Google cluster; K20/K40/K80 GPUs | yes (two PDFs) | Stevens–Bursztein–Karpman–Albertini–Markov, CRYPTO 2017, ePrint 2017/190 | [E] |
| Improved IPC + first CPC theory | IPC / CPC | 80 | IPC 2^61.2; CPC ≈2^66.9 (est.) | — | no (cost estimates) | Leurent–Peyrin, EUROCRYPT 2019, ePrint 2019/459 | [E] |
| SHA-mbles: first full CPC | CPC (multi-block near-collisions) | 80 | 2^63.4; 900 × GTX 1060 for ≈2 months; cost estimates ≈$75k then, ≈$45k projected for 2025; IPC projected ≈$11k | hundreds-of-GB-class DP storage for birthday phase (verify) | yes (two PGP keys with colliding certifications) | Leurent–Peyrin, USENIX Security 2020, ePrint 2020/014 | [E]/[V] |
| Preimage, reduced | preimage | 48 | ≈2^159.3 (verify) | — | no | Aoki–Sasaki, CRYPTO 2009 | [E]/[V] |
| Preimage, reduced | preimage | 57 (52 one-block) | ≈2^158.8 (verify) | — | no | Knellwolf–Khovratovich, CRYPTO 2012 | [E]/[V] |
| Preimage, reduced (higher-order diff MITM) | preimage | 62 | ≈2^159 (marginal) | — | no | Espitau–Fouque–Karpman, CRYPTO 2015 | [E]/[V] |
| Algebraic | collision (algebraic) | 58 | — | — | partial | Sugita–Kawazoe–Perret–Imai, FSE 2007 | [E] |
| HMAC/NMAC-SHA-1 reduced | distinguisher / forgery / key rec. | ≤34 (rectangle), ≤53 (verify) | — | — | no | Kim–Biryukov–Preneel–Hong, SCN 2006; Rechberger–Rijmen, FC 2007 / JUCS 2008 | [E]/[V] |
| Generic HMAC attacks (any n-bit MD hash) | state recovery / universal forgery | — | state recovery ≈2^{n−ℓ} with 2^ℓ-block msgs (ℓ ≤ n/2); universal forgery ≈2^{3n/4}–2^{5n/6} | long messages | no | Leurent–Peyrin–Wang, ASIACRYPT 2013; Peyrin–Wang, EUROCRYPT 2014; Dinur–Leurent, CRYPTO 2014; Guo–Peyrin–Sasaki–Wang, CRYPTO 2014 | [E]/[V] |
| Counter-cryptanalysis / sha1dc | detection | 80 | ≈2× SHA-1 cost; FP ≈2^−90 | — | deployed (Git, GitHub, …) | Stevens, CRYPTO 2013; Stevens–Shumow library `sha1collisiondetection` | [E] |

**Not applicable / no meaningful results:** rotational (constants and asymmetric rounds kill rotational structure), integral/cube/division-property (no useful degree structure through ≥ 20 steps), linear/truncated/impossible differential distinguishers on the *hash* (meaningful only for keyed/HMAC variants, where results stop far below full rounds), rebound (designed for AES-like permutations; ARX variants exist but give nothing on full MD5/SHA-1) [E/X].

### 2.3 Multicollision / herding / length extension on these specific hashes [E/X]
- Joux multicollisions: for MD5 with fastcoll, a 2^t-multicollision costs t·(seconds) — practical for any t; consequence: MD5‖SHA-1 concatenation (TLS ≤1.1 PRF/signatures) is no stronger than SHA-1 for collisions, and with SHA-1 CPC now practical, the combiner inherits it.
- Herding: with CPC-based diamond construction the tree costs 2^k CPCs but the final linking step remains 2^{n−k}: ≥ 2^88 for MD5 at k = 40 — not practical. Stevens–Lenstra–de Weger’s 2007 “predict the 2008 US election” demo was a 12-way CPC multicollision (one PDF per candidate), not a herding attack; it is often mis-cited [E].
- Length extension affects H(k‖m) MACs and some hash-based commitment/“secure cookie” designs; HMAC and prefix-free encodings are immune. Not an attack on collision resistance.

---

## 3. Consensus, disagreements, misleading comparisons

### 3.1 What is actually broken (full round, practical)
- **MD5:** IPC (sub-second), single-block IPC (≈2^50, done), CPC (minutes–hours on commodity clusters), signature forgery on anything that signs attacker-controlled MD5 input (rogue CA 2008, Flame 2012, SLOTH TLS 1.2 RSA-MD5 client-auth transcript collisions (Bhargavan–Leurent, NDSS 2016), Blast-RADIUS 2024). [E]
- **SHA-1:** IPC (SHAttered 2017, 2^63.1 then; ≈2^61.2 now), full free-start (2016), CPC (SHA-mbles 2020, 2^63.4, ≈$45k projected 2025). Real-world: PGP/GnuPG certification forgery demonstrated; GnuPG rejects SHA-1 signatures post-2019-01-19 (v2.2.18); CA/B Forum stopped SHA-1 issuance in 2016; OpenSSH disabled `ssh-rsa` (RSA/SHA-1) by default in 8.8 (2021); TLS 1.3 removed MD5/SHA-1 signatures; Git uses sha1dc and has an experimental SHA-256 object format. [E]

### 3.2 What is *not* broken
- Preimage/second-preimage: MD5 2^123.4 (theoretical only); SHA-1 full preimage no better than generic (reduced to 62 steps with ≈2^159). Hash-based commitments that need only second-preimage resistance of *honestly generated* data (e.g., verifying a known-good file by SHA-1) are not attacked by collisions — unless the file was attacker-influenced before hashing. [E]
- HMAC-MD5 and HMAC-SHA-1 as MACs: no forgery/key recovery beyond generic (2^97-query distinguishing-H for HMAC-MD5 is the best; generic long-message state-recovery bounds apply). Deprecated for agility, not because of a break. [E]
- Keyed/secret-suffix MACs with these hashes *are* broken via collisions (see §2.1). [E]

### 3.3 Open problems
- SHA-1 IPC/CPC cost below ≈2^61 / ≈2^63: open; the near-collision block cost is bounded by Stevens’ joint local-collision analysis given the DV; gains would need better DVs/boomerang sets, or better nonlinear-part search reducing early-step conditions [X].
- MD5/SHA-1 preimages below 2^{n−5}: open; MITM frameworks stall.
- Quantum collision attacks on SHA-1 that beat 2^61 classical under honest cost models: none known; Hosoyamada–Sasaki (EUROCRYPT 2020, ASIACRYPT 2021) quantum differential collisions target SHA-2 and do not change the SHA-1 picture [E/X].
- Detection of *unknown* CPC variants (Flame-style): sha1dc covers 32 DVs; MD5 counter-cryptanalysis covers known path families; completeness unknown.

### 3.4 Misleading comparisons commonly repeated
1. “2^63.1 ≈ brute force” — the SHAttered figure counts attack steps on a 2-block differential, not generic 2^80 birthday; the ratio is ≈2^17 cheaper than generic. Conversely, Bitcoin hashrate (SHA-256d) is not a SHA-1 throughput proxy.
2. MD5 CPC cost “2^39” vs SHA-1 CPC “2^63.4”: both in compressions of *their own* function, obtained with different early-abort strategies; also the MD5 number is from 2009 hand-tuned code, the 2024 Blast-RADIUS variant is tuned for wall-clock on a cluster, not minimal compressions.
3. “An identical-prefix collision lets you forge a signature” — only if the victim signs attacker-chosen bytes that include the collision blocks and the format tolerates garbage (PDF/JPEG tricks). CPC is what enables arbitrary distinct identities.
4. “Quantum breaks SHA-1 at 2^53” — ignores qRAM; Bernstein’s cost analysis; and classical cryptanalysis is already at 2^61.
5. “HMAC-MD5 is broken because MD5 is broken” — false (Bellare 2006 reduction; RFC 6151).
6. “Git is broken by SHAttered” — Git hashes `"blob <len>\0"`-prefixed content and runs sha1dc; a practical attack needs a CPC on Git-prefixed content *and* bypassing detection; cost is SHA-mbles-class per collision.
7. Generic MD5 birthday 2^64 is often presented as “infeasible”: at ≈2^37 MD5/s per modern GPU (hashcat-class figures) it is ≈4 GPU-years, i.e., tens of thousands of USD — irrelevant given fastcoll but important for “truncated/unknown-structure” MD5 variants [X][pcc:unverified].

---

## 4. Tooling and reproducible artifacts; gaps

**Attack/generation tooling (public):** [pcc:unverified]
- **HashClash** (Stevens; github.com/cr-marcstevens/hashclash): `md5_fastcoll`, differential-path tools (`md5_diffpathforward`, `md5_diffpathbackward`, `md5_diffpathconnect`, `md5_diffpathhelper`), `md5_birthdaysearch` (CUDA/CPU), CPC scripts (`cpc.sh`), identical-prefix PoC scripts, text-only collision tool (`md5_textcoll`; year added: verify). C++/CUDA. [E]/[V]
- **sha1_gpu_nearcollisionattacks** (cr-marcstevens): CUDA code for freestart76/freestart80/SHAttered near-collision searches [V].
- **sha1collisiondetection** (Stevens–Shumow, C; MIT) — the sha1dc library; Rust port exists as RustCrypto `sha1-checked` (verify crate name/status) [V].
- **corkami/collisions** (Albertini): format-level collision frameworks (PDF/JPEG/PNG/GIF/MP4), UniColl/FastColl/Shattered prefix reuse, documentation of “hash collisions exploitation” [E].
- **SHAttered artifacts** (`shattered-1.pdf`, `shattered-2.pdf`, shattered.io), **SHA-mbles artifacts** (two PGP keys and colliding signatures; sha-mbles.github.io), **rogue CA cert pair** (HashClash site), freestart76/80 example blocks (ePrint), 64/70/73/75-step colliding pairs (papers), Wang 2004 and Klima 2006 MD5 pairs, Xie–Feng and Stevens single-block pairs. [E]
- **SAT/SMT:** CryptoMiniSat (Soos–Nohl–Castelluccia, SAT 2009; native XOR + Gauss–Jordan), CaDiCaL (≥1.9) and Kissat (Biere), IPASIR-UP user propagators (Fazekas–Niemetz–Preiner–Kirchweger–Szeider–Biere, SAT 2023), Bitwuzla/Boolector/STP/Yices2/Z3 (QF_BV), CryptoSMT (Kölbl; STP-based ARX characteristic search — MD5/SHA-1 models absent or incomplete: verify), Transalg (Semenov–Otpuschennikov; crypto → SAT), Mironov–Zhang encodings (2006), Nossum’s SAT-based SHA-1 preimage encodings (MSc, Oslo 2012), Nejati et al. programmatic SAT for SHA (CP 2018; CASCON 2019), Alamgir–Nejati–Bright programmatic-SAT SHA-256 collision work (2024; venue: verify), Li–Liu–Wang SAT-based SHA-2 characteristics (EUROCRYPT 2024). [E]/[V]
- **Rust ecosystem (for the suite):** RustCrypto `md-5`, `sha1`, `sha1-checked`; `rustsat` (solver-agnostic SAT/MaxSAT interfaces, PB encodings), `cadical`/`kissat` bindings, `cryptominisat` C-API bindings, `z3` crate, `easy-smt` (SMT-LIB pipe), `cudarc`/`wgpu` for GPU, `proptest`, `kani` for bounded model checking of step functions. [V]
- **Verified specs usable as formalization anchors:** HACL* (F*) includes legacy MD5/SHA-1 implementations with functional-correctness proofs (verify scope) [V].

**Gaps between reference implementations and real attack evaluation:**
1. Reference hashes compute full compressions; attack kernels compute *partial* steps with early abort, neutral-bit/boomerang amortization, and per-step condition checks. No public, language-neutral benchmark expresses attack cost in both “step-equivalents” and wall-clock on named hardware.
2. No public, machine-checkable verifier that, from a colliding pair, recovers and validates the *differential path* (signed bit differences, carry expansions, local-collision structure) rather than merely checking H(m)=H(m′).
3. HashClash’s path-construction is C++/CUDA with heuristics that are hard to replay bit-exactly; the SHA-1 nonlinear-path tools used for SHAttered/SHA-mbles are only partially public (SHA-mbles code release status: verify).
4. sha1dc’s DV table is a fixed list; there is no public MD5 analogue packaged as a library, and no measured false-negative rate against *novel* path families.
5. SAT literature results (Mironov–Zhang, Nossum, Semenov et al.) use ad hoc encodings that are not cross-comparable; no standard “MD5/SHA-1 differential-path CNF/SMT-LIB benchmark set” exists.

---

## 5. Research leads [N] (all gates/predictions **[pcc:unverified]**)

Shared cost model notation: `S` = solver wall-clock (core-hours), `E` = encoding build time (seconds), `C` = compressions or step-equivalents, `G` = GPU-hours on a named card, `R` = RAM (GB). All leads: Rust-first implementation in the cryptanalysis suite; external solvers called via FFI/IPC; every artifact emitted with a replay certificate (§5.4).

### L1 — MaxSAT/CP-SAT discovery of MD5/SHA-1 nonlinear differential paths with explicit carry-chain variables
- **Mechanism / stage replaced:** Replaces the heuristic “connect” step (Stevens’ `md5_diffpathconnect`; De Cannière–Rechberger generalized-condition propagation) with an exact optimization: hard constraints = dual-execution consistency of steps 1–T (MD5: T≈24; SHA-1: steps 1–16 plus the first local collisions through ≈ step 24) with fixed message difference δM and fixed boundary differences (IV-side δ_in, late-side linear/DV-derived signed differences); soft constraints = “bit condition is free” (penalize each sufficient condition in steps ≥ 17 for MD5, ≥ 13 for SHA-1, which dominate the search cost).
- **Encoding (size argument):** Dual-execution CNF: per MD5 step ≈ 1,750 clauses / ≈ 300 aux vars (three 32-bit full-adder chains at ≈14 clauses per full adder, one constant add, Boolean function Tseitin); 64 steps ≈ 112k clauses per execution, ≈ 225k clauses and ≈ 40k vars for the pair; SHA-1: ≈ 165k clauses per execution incl. message expansion (2,048 five-literal XORs — native XOR constraints in CryptoMiniSat), ≈ 330k clauses / ≈ 60k vars for the pair. Carry-aware extras: explicit `c, c′` carry variables already present; add redundant *difference channel* variables `Δx = x ⊕ x′`, `Δc = c ⊕ c′` and signed-difference indicator literals per bit (4 bits/position, the De Cannière–Rechberger 16-condition alphabet) with channeling clauses (≈ 10 clauses/bit) so unit propagation reasons in the difference domain and the value domain simultaneously. Total ≈ 0.4–0.6M clauses — small; hardness is combinatorial, not size.
- **Solver-specific advantages:** core-guided MaxSAT (RC2/MaxHS/EvalMaxSAT) when few conditions can be freed; anytime solvers (Loandra, Open-WBO-inc) for descent from a feasible HashClash path; CP-SAT (OR-Tools) for native table constraints over (x,x′,c_in,c_in′ → s,s′,c_out,c_out′) tuples per bit, LNS, and multi-worker portfolios; CryptoMiniSat for XOR-rich SHA-1 expansion. Symmetry breaking: fix the ⊕-vs-signed representation of each message-word difference to its NAF (BSDR) unless the path requires carry expansion.
- **Novelty boundary:** Prior art: Mironov–Zhang (SAT given a path), Mendel–Nad–Schläffer (two-bit conditions, SHA-2), Eichlseder et al. (branching heuristics), Li–Liu–Wang (SAT characteristic search for SHA-2 with signed differences). Not previously published: a MaxSAT *objective over condition counts* tied to Stevens’ MD5/SHA-1 near-collision cost model with explicit carry/difference channeling for MD5 and SHA-1 specifically.
- **Hypothesis:** For Wang’s MD5 message difference (δm4 = 2^31, δm11 = 2^15, δm14 = 2^31) and the standard block-1 boundary differences, MaxSAT finds a steps-1–24 path with ≤ the condition count of Stevens’ published path in ≤ 48 core-hours; for SHA-1 with a published DV it finds a steps-1–16 nonlinear path with ≤ the SHAttered first-block early-step condition count in ≤ 500 core-hours.
- **Cost model:** `E` ≤ 5 s; `S` ≤ 48 (MD5) / 500 (SHA-1) core-hours; `R` ≤ 32 GB; verification `C` ≈ 10^6 (one pass of condition checking); no precomputation.
- **Smallest discriminating experiment:** MD5, steps 1–24 only, fixed boundaries from HashClash output; compare condition count and solve time vs. `md5_diffpathconnect` on the same boundaries.
- **Controls:** Positive — assert Stevens’ published path as assumptions → must be SAT in < 1 min. Negative — δM = single bit in m0 only with Wang boundaries → should be UNSAT (or prove infeasible by propagation) quickly; scrambled-round-constants control should not change SAT/UNSAT status (sanity on encoding).
- **Support gate:** ≥ 1 path with condition count ≤ baseline, verified by L4, within budget; and ≥ 10× speedup over a plain CDCL feasibility call without the difference channel.
- **Kill:** no feasible path within 4× budget, or condition count ≥ baseline + 10 on all runs.
- **Resource limit:** 2,000 core-hours total; 64 GB RAM.
- **Replay certificate:** CNF/WCNF hash, solver version/seed, DRAT/VeriPB proof for UNSAT sub-calls where available, extracted path in JSON, L4 verification log.
- **Proof obligations:** (i) encoding soundness: Kani-checked equivalence between the Rust step function and the bit-blasted CNF for random inputs (bounded model checking per step); (ii) condition-count ↔ cost mapping proven to match Stevens’ probability model for steps ≥ 17 (a lemma: independent sufficient conditions ⇒ success probability 2^−#conditions, with the known caveats about dependent carries documented explicitly).

### L2 — Carry-aware bit-vector (QF_BV) vs. CNF vs. generalized-condition encodings: a controlled benchmark for near-collision block search
- **Mechanism / stage replaced:** Replaces ad hoc encodings with a measured choice. Four encodings of the same connect/block problems: (a) dual-execution CNF (L1 baseline); (b) dual-execution QF_BV with word-level `bvadd` and signed-difference bit-vectors `δ = x′ − x` as first-class terms; (c) XOR-difference-only encoding (Lipmaa–Moriai-style `xdp+` propagation, probability counted via adder-carry constraints); (d) CP table encoding over generalized conditions.
- **Why word-level can win:** SMT solvers (Bitwuzla, STP, Yices2) apply rewriting (`bvadd` normalization, constant folding of K_i, rotation elimination) and bit-blast with adder-specific propagators; difference variables in BV allow asserting `δ ∈ allowed set` compactly (one-hot over ≤ 2^12 candidates) — unlike CNF where each candidate expands.
- **Encoding size:** (b) ≈ 2 × 64 (steps) × 4 (adds) 32-bit terms + 64 difference terms: < 2k BV terms, bit-blasted to ≈ CNF sizes of (a); (c) ≈ 40% of (a); (d) ≈ 2,048 table constraints per block with tables of ≤ 256 rows.
- **Novelty boundary:** Benchmarks exist for ARX ciphers (CryptoSMT) but not for MD5/SHA-1 connect problems with carry-explicit differences; prior “carry-graph”/two-bit-condition reasoning (Mendel–Nad–Schläffer) is not compared head-to-head with word-level solvers.
- **Hypothesis:** For dense MD5 steps 1–16 with fixed boundaries, (a)+(difference channel) beats (c) by ≥ 10× in median solve time; (b) is within 3× of (a); (d) wins only when the objective (L1) is present.
- **Cost model:** `E` < 10 s/instance; `S` ≤ 2 core-hours/instance × 200 instances; `R` ≤ 16 GB.
- **Smallest experiment:** 50 MD5 instances (steps 1–16) generated from HashClash boundaries; 3 solvers per encoding; report median/PAR-2.
- **Controls:** Positive — instances with known solutions (HashClash output) must be SAT; negative — perturb one boundary bit so no solution exists (confirmed by HashClash exhaustive connect failing) → UNSAT.
- **Support gate:** ranking stable (Kendall τ ≥ 0.7) across solvers and instance seeds.
- **Kill:** all encodings within 2× of each other → encoding choice is not the lever; redirect effort to search structure (L3).
- **Resource limit:** 600 core-hours.
- **Replay certificate:** SMT-LIB2/CNF files + solver outputs, model-checker log (L4) for every SAT answer; DRAT/VeriPB for UNSAT where supported.
- **Proof obligations:** per-encoding equivalence proofs (bounded, via Kani) to the Rust reference for all 64/80 steps; a written lemma that the XOR-difference encoding (c) under-approximates feasibility (it discards signed information) so its UNSAT answers are *not* certificates for the signed problem.

### L3 — Conflict-guided nonlinear-path search with IPASIR-UP propagators and learned-clause recycling (SHA-1 first block)
- **Mechanism / stage replaced:** Replaces the greedy “guess-and-determine with contradiction checks” outer loop (De Cannière–Rechberger; Mendel–Nad–Schläffer) with a CDCL-native loop: the path-search decisions (choose a generalized condition for bit (i,j)) become solver decisions; a user propagator (IPASIR-UP in CaDiCaL ≥ 1.9) does (i) DV/local-collision structure propagation (which bits *must* carry a signed difference given the DV through the expansion), (ii) carry-chain feasibility of signed differences, (iii) condition counting with early cut if the running count exceeds the best known. Learned clauses from failed sub-searches are retained across restarts and across *different* DVs sharing steps 1–16 structure (clause database export/import).
- **“Learned” component (optional, second phase):** train a lightweight scorer (e.g., gradient-boosted trees on features: step, bit position, local DV density, LBD of recent conflicts touching the literal) to order decisions; evaluate strictly against VSIDS-only.
- **Novelty boundary:** Programmatic SAT for SHA-256 collisions (Alamgir–Nejati–Bright 2024) and SHA fault attacks (Nejati et al. CP 2018) exist; IPASIR-UP-driven SHA-1 near-collision nonlinear path search with DV-structure propagation and cross-DV clause reuse is not in the literature I know.
- **Hypothesis:** For the SHAttered DV (first block) the propagator-guided search reaches a feasible steps-1–16 path with ≥ 20% fewer failed sub-searches (solver conflicts normalized per solution) than L1’s plain MaxSAT, and ≥ 50% fewer than a reimplementation of DC&R greedy search.
- **Cost model:** `E` < 30 s; `S` ≤ 200 core-hours per DV; `R` ≤ 32 GB; optional ML training ≤ 10 GPU-hours (RTX-class).
- **Smallest experiment:** reduced-step SHA-1 (64 steps, De Cannière–Rechberger 2006 setting) — recover a path equivalent in cost to the published one; measure conflicts/time.
- **Controls:** Positive — published 64-step path asserted as assumptions → SAT instantly. Negative — DV with a known contradiction in steps 1–16 (choose one shown infeasible in Manuel’s DV classification; verify which) → UNSAT within budget.
- **Support gate:** hypothesis met on 64-step and 70-step settings; path verified by L4.
- **Kill:** propagator overhead makes per-conflict time > 5× plain CDCL with no reduction in conflicts; or learned ordering does not beat VSIDS on held-out DVs.
- **Resource limit:** 1,500 core-hours + 20 GPU-hours.
- **Replay certificate:** solver trace (decisions/conflicts counts), exported clause DB hash, path JSON, L4 log.
- **Proof obligations:** propagator soundness (every propagated literal is implied by the hard constraints) — write the propagation rules as a Rust function and check with Kani on bounded instances; document that learned clauses imported across DVs are sound only if the shared constraint subset is identical (state the exact shared clause set).

### L4 — Rust collision-block verifier and replay-certificate format (“pathcheck”) over public known-answer artifacts
- **Mechanism / stage replaced:** Replaces “H(m)=H(m′)” spot checks and Python scripts with a verifier that (1) recomputes both executions step-by-step, (2) extracts the signed difference sequence and carry expansions per step, (3) checks a supplied or inferred differential path (generalized conditions) step by step, (4) checks near-collision δ_out against the claimed DV/local-collision set (SHA-1) or claimed δ (MD5), (5) runs sha1dc/MD5 counter-cryptanalysis checks, (6) emits a certificate: all intermediate state words, per-step condition satisfaction bitmaps, DV/family classification, tool versions, and a hash chain over the certificate.
- **Novelty boundary:** sha1dc detects known DVs; HashClash has internal verification; Albertini documents formats. A standalone, format-agnostic, path-reconstructing verifier with a stable certificate schema and a corpus of all public artifacts does not exist publicly.
- **Hypothesis:** The verifier classifies every public artifact (Wang 2004, Klima 2006, Stevens fastcoll samples, Xie–Feng 2010, Stevens 2012 single-block, SLdW 2007 certs, rogue CA 2008, Flame cert pair (as available), corkami prefixes, 64/70/73/75-step SHA-1 pairs, freestart76/80, SHAttered PDFs, SHA-mbles keys) into a path family with full per-step condition reconstruction and zero unexplained steps; Flame is flagged as “unknown MD5 family” consistent with Stevens 2013.
- **Cost model:** `C` ≈ 2 compressions + ≈ 64·32 condition checks per block pair; wall-clock < 1 s per artifact; corpus build ≈ 2 person-days; no precomputation.
- **Smallest experiment:** SHAttered PDFs → recover both near-collision block paths and match to the DV reported in ePrint 2017/190 (verify which DV).
- **Controls:** Positive — artifacts above. Negative — random block pairs (must be “no path”), and *mutated* artifacts (flip one message bit) must fail at the first violated step with a precise step index.
- **Support gate:** 100% of artifacts classified; mutation tests localize failures correctly in ≥ 99% of 10^4 mutations.
- **Kill:** any genuine artifact that cannot be reconstructed after excluding format-level containers (would indicate a wrong model of the attack, which itself is a finding).
- **Resource limit:** 5 person-days; negligible compute.
- **Replay certificate:** the tool’s own output is the certificate; third parties replay with `pathcheck --verify cert.json`.
- **Proof obligations:** Kani/proptest equivalence of the step-level Rust implementation with RustCrypto `md-5`/`sha1` on 10^6 random inputs plus bounded proofs per step; certificate schema with a documented, versioned JSON schema; optionally, a Lean/F* statement that “certificate accepted ⇒ H(m)=H(m′) and all listed conditions hold” via HACL*’s spec (scope: verify).

### L5 — Defensible reduced-cost reproduction of SHA-1 near-collision block search (GPU) with throughput and probability calibration
- **Mechanism / stage replaced:** Replaces cost claims copied from papers with measured cost on named 2025–2026-era hardware. Rust host (`cudarc`/`wgpu`) + CUDA kernels reimplementing the Stevens–Karpman–Peyrin pipeline: base-solution generation (steps 1–~17 fully conditioned), neutral bits (Biham–Chen) and boomerangs (Joux–Peyrin) for amortized extension to ~step 25–30, then probabilistic tail with early abort; measure (i) kernel throughput in step-equivalents/s and in “full-compression equivalents”, (ii) empirical pass rates per step vs. predicted 2^−#conditions.
- **Novelty boundary:** Public CUDA code for freestart76/80 and SHAttered exists (C++/CUDA); a Rust-host reimplementation with explicit calibration and a public cost table is new; the science is reproduction, not new attacks.
- **Hypothesis:** On one RTX-class GPU, the 76-step free-start search attains ≥ 8× the per-GPU rate of the 2015 GTX 970 figures (so a full 76-step reproduction fits in ≤ 40 GPU-days), and measured per-step success rates agree with predicted condition counts within a factor 1.5 for every step ≥ 20.
- **Cost model:** engineering ≈ 4 person-weeks; calibration runs `G` ≤ 50 GPU-hours; full 76-step reproduction `G` ≤ 1,000 GPU-hours (≈ 40 GPU-days) [pcc:unverified]; `R` ≤ 24 GB VRAM; verification via L4.
- **Smallest experiment:** 64-step collision (De Cannière–Rechberger path) end-to-end in < 1 GPU-hour; then measure 70/73-step rates.
- **Controls:** Positive — feed the published freestart76 base solution and confirm the kernel reproduces the published colliding pair deterministically. Negative — remove one boomerang: amortization factor should drop by the predicted ratio; use a random DV: no base solutions.
- **Support gate:** 64/70-step reproductions pass L4; throughput and probability calibration within hypothesis bounds.
- **Kill:** measured tail probability deviates > 2× from prediction at any step (signals unmodeled condition dependencies — would still be a result, but blocks cost extrapolation); or throughput < 2× GTX 970.
- **Resource limit:** 1,200 GPU-hours total.
- **Replay certificate:** base-solution seeds, kernel git hash, per-step counters, final blocks, L4 certificate.
- **Proof obligations:** kernel correctness vs. Rust reference on 10^7 random inputs; a written derivation of the amortization factor from neutral-bit/boomerang counts (cross-checked against the paper’s stated factors).

### L6 — Chosen-prefix cost calibration: birthday phase vs. near-collision blocks vs. memory, MD5 measured, SHA-1 extrapolated
- **Mechanism / stage replaced:** Replaces single-number cost claims with a parametric model fitted to measurements: for MD5 CPC (HashClash `cpc.sh`, plus the Blast-RADIUS-style tuning), vary (a) size of the allowed-difference set A, (b) number of near-collision blocks k (≤ 9 vs. 3 vs. 1), (c) distinguished-point density; measure birthday wall-clock, RAM for DP tables, near-collision time per block, and failure/restart rates. Fit `T_total(A, k, hardware)`; then instantiate the same model with SHA-1 near-collision costs from Leurent–Peyrin’s graph-based multi-block analysis to produce an *auditable* SHA-1 CPC estimate for 2026 hardware.
- **Novelty boundary:** The tradeoff is described qualitatively in Stevens et al. (2007/2009) and Leurent–Peyrin (2019/2020); an open, fitted model with measured MD5 constants and a transparent SHA-1 instantiation is not public.
- **Hypothesis:** MD5 CPC median wall-clock on one RTX-class GPU + 16 cores is ≤ 2 hours for 20 random 1-KB prefix pairs with k ≤ 9, and ≤ 30 minutes with 128 cores [pcc:unverified]; the fitted model predicts the 2009 rogue-CA (≈2^39, 3 blocks) and the 2024 Blast-RADIUS timings within 2×.
- **Cost model:** `G` ≤ 100 GPU-hours; CPU ≤ 2,000 core-hours; `R` ≤ 64 GB; verification trivial (L4).
- **Smallest experiment:** 5 prefix pairs, k unrestricted, default A; log all phases.
- **Controls:** Positive — reproduce a HashClash-published CPC example from its logged seeds. Negative — set A to a single difference: birthday time must scale as predicted (≈ 2^64/|A| compressions-class) and exceed budget → confirms the model’s dependence on |A|.
- **Support gate:** model residuals ≤ 2× on all measured runs and on the two historical datapoints.
- **Kill:** residuals > 4× or non-monotonic behaviour not explained by restarts.
- **Resource limit:** as cost model.
- **Replay certificate:** HashClash config, seeds, per-phase timings, resulting pairs with L4 certificates.
- **Proof obligations:** none formal; a documented derivation of expected birthday cost `≈ sqrt(π·2^n/(2|A|))` adjusted for the DP method and for the fraction of birthday collisions that are usable (Stevens’ “useful collision” rate), with assumptions explicit.

### L7 — Enumerating practical MD5 near-collision block families and shipping an “md5dc” detector with measured coverage
- **Mechanism / stage replaced:** Replaces the known-path-only MD5 detection (Stevens 2013) with a systematically enumerated family table. Use L1/L2 machinery to enumerate low-weight message differences δM (one or two words, weight ≤ 2 signed bits per word, all 16 positions) and δ_in ∈ {0} ∪ (low-weight CPC-style differences), compute for each the minimal condition count of a full 64-step path (rounds 3–4 linearized; rounds 1–2 via MaxSAT), keep families with estimated cost ≤ 2^42, and derive detection conditions (as sha1dc does for DVs: recompute the block with the family’s δM and check for an unlikely near-collision).
- **Novelty boundary:** Xie–Feng (2010/643) enumerated weak input differences for identical-prefix single-block collisions; Stevens 2013 defined counter-cryptanalysis and analyzed Flame; a public, complete enumeration under a stated cost threshold with measured detection FN/FP rates is new.
- **Hypothesis:** there exist ≥ 20 δM families with cost ≤ 2^42 beyond those used by HashClash’s CPC scripts, and a detector covering the enumerated table has false-positive rate ≤ 2^−60 per block (measured by 2^36 random blocks + extrapolation) and detects 100% of public MD5 artifacts (incl. Flame’s, if its family lies in the enumerated space — if not, that is a documented negative result, not a proof of absence).
- **Cost model:** enumeration ≈ 10^4 MaxSAT calls × ≤ 0.5 core-hour = ≤ 5,000 core-hours; detector cost ≈ (1 + #families) × MD5 compression per block (sha1dc-style unavoidable overhead; families with shared δM can be batched); `R` ≤ 32 GB.
- **Smallest experiment:** restrict to single-word δM of weight 1 (16 words × 32 positions × sign = 1,024 cases); classify.
- **Controls:** Positive — Wang’s and Xie–Feng’s δM must appear with costs in the expected range. Negative — δM with difference only in m0 (first step, no cancellation possible) must be classified infeasible/≥ 2^64.
- **Support gate:** hypothesis counts met; detector passes artifact corpus; FP bound measured.
- **Kill:** enumeration yields no family under 2^48 beyond known ones (then the result is “known families are close to exhaustive under the model” — publish as negative with explicit model limits).
- **Resource limit:** 6,000 core-hours.
- **Replay certificate:** family table (δM, δ_in, δ_out, condition count, witness path), MaxSAT proofs where UNSAT, detector test logs.
- **Proof obligations:** the detector’s soundness statement (“flag ⇒ a near-collision block with family F exists for this input”) proven as a simple lemma from the recomputation; FP bound stated as an empirical estimate only.

**Why not more leads:** quantum, preimage, and herding directions were considered and rejected as leads: no plausible experiment at suite scale discriminates between competing hypotheses, and the literature indicates saturation (preimage ≈ 2^{n−5}; herding ≥ 2^87 for MD5). They remain in §3.3 as open problems.

---

## 6. Protocol-impact boundaries (what a collision does and does not buy)

| Use | Needed attack | Status | Comment |
|---|---|---|---|
| X.509 / code-signing with attacker-submitted TBS data | CPC (or IPC + format trick if CA copies attacker bytes) | MD5 practical (2008, 2012); SHA-1 practical at SHA-mbles cost | CA/B Forum serial randomization (≥64 bits entropy) kills the predictability CPC needs — a *protocol* mitigation independent of the hash [E] |
| TLS 1.2 signatures over transcripts (RSA-MD5 / RSA-SHA1) | CPC on transcript (SLOTH) | MD5: practical; SHA-1: SHA-mbles-class cost | RFC 9155 deprecation; TLS 1.3 unaffected [E] |
| RADIUS/UDP Response Authenticator | MD5 CPC with timing constraint (minutes) | practical (Blast-RADIUS 2024) | Mitigation: Message-Authenticator attribute mandatory / RADIUS over TLS; post-cutoff RFC status in §8 [E] |
| OpenPGP v4 certifications/fingerprints (SHA-1) | CPC | practical (SHA-mbles) | GnuPG rejects recent SHA-1 sigs [E] |
| Git object IDs | CPC on `blob`-prefixed data + evade sha1dc | not demonstrated; cost ≥ SHA-mbles class and detection blocks known DVs | SHA-256 transition is the fix [E/X] |
| HMAC-MD5 / HMAC-SHA-1 | key recovery/forgery | none beyond generic | deprecate for agility, not urgency [E] |
| H(k‖m) (secret prefix) | length extension | trivial | structural |
| H(m‖k) (secret suffix) | collision | trivial for MD5; SHA-1 at IPC cost | [E] |
| File integrity of honestly produced data | 2nd preimage | not broken | but attacker-supplied files (e.g., installers) are a CPC/IPC scenario |
| DNSSEC RSASHA1 | CPC on zone data with attacker-controlled records | not demonstrated publicly in my window; theoretically SHA-mbles-class | deprecation status post-cutoff (§8) |

---

## 7. Prioritized next actions

| # | Action | Lead | Why first | Budget | Gate |
|---|---|---|---|---|---|
| 1 | Build `pathcheck` and ingest the full artifact corpus | L4 | Everything else needs a trusted verifier; zero compute cost; may surface misunderstandings of published paths | 5 person-days | 100% artifact reconstruction |
| 2 | MD5 steps-1–16 encoding benchmark (50 instances, 3 solvers) | L2 | Decides encoding for L1/L3/L7 cheaply | 600 core-hours | stable ranking |
| 3 | MaxSAT MD5 connect on Wang δM | L1 | First “beat-the-baseline” test with crisp kill criterion | 2,000 core-hours | ≤ baseline conditions |
| 4 | MD5 CPC calibration runs | L6 | Produces defensible 2026 cost numbers for advisories; validates model against 2009/2024 datapoints | 100 GPU-h + 2,000 core-h | residuals ≤ 2× |
| 5 | SHA-1 64/70-step GPU reproduction + calibration | L5 | Establishes measured SHA-1 step costs on current GPUs; prerequisite for any SHA-1 extrapolation | 200 GPU-hours initial | throughput/probability gates |
| 6 | IPASIR-UP propagator for SHA-1 nonlinear part | L3 | Highest-upside research lead; depends on 1–3 | 1,500 core-hours | ≥ 20% fewer conflicts |
| 7 | MD5 family enumeration → md5dc | L7 | Defensive deliverable; depends on 1–3 | 6,000 core-hours | ≥ 20 new families or a documented negative |

---

## 8. Post-cutoff verification required (mid-2025 → 2026-12-17)

Exact queries (run against primary sources; record date and URL): [pcc:unverified]
1. `site:eprint.iacr.org "SHA-1" collision 2025` and `… 2026`; `"chosen-prefix" "SHA-1" 2025 eprint`; look for any improvement below 2^61.2 (IPC) / 2^63.4 (CPC), new DV analyses, or new GPU cost estimates. Also CRYPTO 2025, EUROCRYPT 2026, ASIACRYPT 2025, ToSC 2025–2026 programs.
2. `site:eprint.iacr.org "MD5" "chosen-prefix" 2025`; `"single-block" "chosen-prefix" MD5`; any faster MD5 CPC variants post Blast-RADIUS; `github cr-marcstevens/hashclash commits 2025 2026` (textcoll, cpc improvements).
3. NIST: `"FIPS 180-5"` status; `"SP 800-131A Rev. 3"` final publication; NIST SHA-1 transition page updates; `"SP 800-107"` withdrawal status.
4. IETF: `RFC 9155` successors; `draft-ietf-tls-deprecate-obsolete-kex`/TLS 1.2 freeze documents; `draft-ietf-radext-deprecating-radius` and `"Message-Authenticator"` requirement RFC number (Blast-RADIUS mitigations); DNSSEC: `draft-ietf-dnsop-must-not-sha1` / RFC 8624-bis status for RSASHA1 deprecation.
5. Git: `git 3.0 sha256 default` (object-format default change) and sha1dc status; `sha1collisiondetection releases 2025`; RustCrypto `sha1-checked` crate status.
6. OpenSSH/OpenSSL: `OpenSSH 10 ssh-rsa` and `OpenSSL 3.5 SHA-1 signatures default security level` for current defaults.
7. SAT tooling: `CaDiCaL 2.x IPASIR-UP changes`, `Kissat 4 release`, `SAT Competition 2025 results`, `CryptoMiniSat 5.12+`, `rustsat crate 2025`; programmatic-SAT hash papers: `"programmatic SAT" SHA-1 2025`, `Alamgir Nejati Bright SHA-256 collision venue`.
8. Quantum: `eprint "quantum collision" SHA-1 2025`, `Hosoyamada Sasaki 2025 quantum collision`, any depth-aware cost analyses changing §1.5.
9. Hardware calibration: `hashcat benchmark RTX 5090 MD5 SHA-1` (full-compression throughput for L5/L6 baselines).
10. Bibliographic checks flagged [V]: Stevens 2006/2007 fastcoll complexity exponent; Stevens 2012 single-block exponent; Stevens EUROCRYPT 2013 ePrint id; DVs used in SHAttered and SHA-mbles and SHA-mbles block count; Grechnikov 2010/2011 complexities; preimage exponents (Aoki–Sasaki 2009, Knellwolf–Khovratovich 2012, Espitau–Fouque–Karpman 2015); Rechberger–Rijmen HMAC-SHA-1 step counts; Blast-RADIUS cluster details; SHA-mbles birthday-phase memory; HashClash `md5_textcoll` date; HACL* MD5/SHA-1 coverage; SHA-mbles code release status.

---

## 9. Sources checked (from memory; verify stable identifiers)

Standards/RFCs: RFC 1321 (MD5, 1992); FIPS 180-1 (1995), FIPS 180-4 (2015); NIST SP 800-131A Rev. 2 (2019); NIST announcement “NIST Retires SHA-1 Cryptographic Algorithm” (2022-12-15); RFC 6151 (Turner–Chen, 2011); RFC 6194 (Polk–Chen–Turner–Hoffman, 2011); RFC 9155 (2021); RFC 2104 (HMAC, 1997).

MD5: Wang–Feng–Lai–Yu ePrint 2004/199; Wang–Yu EUROCRYPT 2005; Klima ePrint 2006/105; Stevens ePrint 2006/104 and TU/e MSc thesis 2007; Stevens–Lenstra–de Weger EUROCRYPT 2007; Stevens et al. CRYPTO 2009 (rogue CA) and IJACT 2012; Xie–Feng ePrint 2010/643; Stevens ePrint 2012/040; Stevens “Counter-cryptanalysis” CRYPTO 2013; Sasaki–Aoki EUROCRYPT 2009; Aoki–Sasaki SAC 2008; Mendel–Rechberger–Schläffer ASIACRYPT 2009; Lenstra–Wang–de Weger ePrint 2005/067; Stevens–Lenstra–de Weger “Predicting the winner of the 2008 US Presidential Elections…” (2007 web note); Bhargavan–Leurent NDSS 2016 (SLOTH); Goldberg et al. USENIX Security 2024 (Blast-RADIUS, CVE-2024-3596); Stevens PhD thesis, Leiden 2012.

SHA-0/SHA-1: Chabaud–Joux CRYPTO 1998; Biham–Chen CRYPTO 2004; Biham–Chen–Joux–Carribault–Lemuet–Jalby EUROCRYPT 2005; Wang–Yin–Yu CRYPTO 2005; Cochran ePrint 2007/474; De Cannière–Rechberger ASIACRYPT 2006; De Cannière–Mendel–Rechberger SAC 2007; Joux–Peyrin CRYPTO 2007; Manuel–Peyrin FSE 2008; Manuel DCC 2011; Grechnikov ePrint 2010/413; Grechnikov–Adinetz ePrint 2011/641; Stevens EUROCRYPT 2013; Karpman–Peyrin–Stevens CRYPTO 2015 (ePrint 2015/530); Stevens–Karpman–Peyrin EUROCRYPT 2016 (ePrint 2015/967); Stevens–Bursztein–Karpman–Albertini–Markov CRYPTO 2017 (ePrint 2017/190); Leurent–Peyrin EUROCRYPT 2019 (ePrint 2019/459); Leurent–Peyrin USENIX Security 2020 (ePrint 2020/014); De Cannière–Rechberger CRYPTO 2008 (preimages); Aoki–Sasaki CRYPTO 2009; Knellwolf–Khovratovich CRYPTO 2012; Espitau–Fouque–Karpman CRYPTO 2015; Sugita–Kawazoe–Perret–Imai FSE 2007; McDonald–Hawkes–Pieprzyk 2009 rump (withdrawn).

Generic/structural: Merkle 1989, Damgård 1989; van Oorschot–Wiener J. Cryptology 1999; Joux CRYPTO 2004; Kelsey–Schneier EUROCRYPT 2005; Kelsey–Kohno EUROCRYPT 2006; Andreeva–Bouillaguet–Dunkelman–Kelsey SAC 2009; Coron–Dodis–Malinaud–Puniya CRYPTO 2005; Preneel–van Oorschot CRYPTO 1995; Bellare CRYPTO 2006; Contini–Yin ASIACRYPT 2006; Fouque–Leurent–Nguyen CRYPTO 2007; Wang–Yu–Wang–Zhang EUROCRYPT 2009; Kim–Biryukov–Preneel–Hong SCN 2006; Rechberger–Rijmen FC 2007/JUCS 2008; Leurent–Peyrin–Wang ASIACRYPT 2013; Peyrin–Wang EUROCRYPT 2014; Dinur–Leurent CRYPTO 2014; Guo–Peyrin–Sasaki–Wang CRYPTO 2014; AlFardan–Paterson “Lucky Thirteen” IEEE S&P 2013 (HMAC-SHA1 timing in TLS); McEvoy–Tunstall–Murphy–Marnane WISA 2007 (DPA on HMAC); Hemme–Hoffmann FDTC 2011 (DFA on SHA-1 compression).

Quantum: Brassard–Høyer–Tapp LATIN 1998; Bernstein SHARCS 2009; Chailloux–Naya-Plasencia–Schrottenloher ASIACRYPT 2017; Hosoyamada–Sasaki EUROCRYPT 2020, ASIACRYPT 2021.

Automation/SAT/CP: Mironov–Zhang SAT 2006; Mendel–Nad–Schläffer ASIACRYPT 2011; Eichlseder–Mendel–Schläffer FSE 2014; Leurent ASIACRYPT 2012 / CRYPTO 2013 (ARX toolkit); Liu–Mendel–Wang CRYPTO 2019; Li–Liu–Wang EUROCRYPT 2024; Soos–Nohl–Castelluccia SAT 2009; Fazekas et al. SAT 2023 (IPASIR-UP); Nejati et al. CP 2018, CASCON 2019; Alamgir–Nejati–Bright 2024 [V]; Nossum MSc 2012 [V]; Semenov–Zaikin et al. (Transalg, SAT-based MDx inversions) [V]; Kölbl CryptoSMT [V].

Tooling/artifacts: HashClash (cr-marcstevens/hashclash); sha1_gpu_nearcollisionattacks [V]; sha1collisiondetection (Stevens–Shumow); corkami/collisions (Albertini); shattered.io; sha-mbles.github.io; HACL* (Zinzindohoué–Bhargavan–Protzenko–Beurdouche, CCS 2017) [V scope]; RustCrypto hashes, `sha1-checked` [V]; `rustsat`, `cudarc`, `wgpu`, Kani [V].

**Caveat:** failure to recall an attack is not evidence of security; every “no result known” above is bounded by my knowledge window and must be rechecked under §8 before use in any 2026 assessment.
