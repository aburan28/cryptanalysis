# SHA-2 Family (SHA-224/256/384/512/512-224/512-256): Cryptanalytic State of the Art and Research Leads

**Lane:** SHA-2 family. **Assessment date:** 2026-12-17.
**Model knowledge cutoff:** my training knowledge is reliable only through approximately early 2025. Everything dated after that is unknown to me and is listed under "Post-cutoff verification required". Bibliographic details recalled from memory are marked **[verify]** where I am not certain; no browsing or tool use was performed.

**Label conventions.** `[EST]` established (peer-reviewed, reproduced or widely confirmed); `[CLM]` published claim I cannot fully confirm from memory; `[EXT]` extrapolation; `[pcc:unverified]` new assessment/prediction of this note, unexecuted.

---

## 1. Construction, parameter sets, assumptions, generic baselines

### 1.1 Specification (FIPS 180-4) [EST]
- Source: NIST FIPS 180-4, *Secure Hash Standard (SHS)*, Aug. 2015, https://doi.org/10.6028/NIST.FIPS.180-4; code in RFC 6234 (Eastlake, Hansen, 2011), https://www.rfc-editor.org/rfc/rfc6234.
- **Two compression functions.** SHA-256-CF: 32-bit words, 512-bit block, 64 steps, 8-word (256-bit) chaining state. SHA-512-CF: 64-bit words, 1024-bit block, 80 steps, 8-word (512-bit) state. Both are Davies–Meyer (DM) over the "SHACAL-2"-type block cipher: `H_{i+1} = E_{M_i}(H_i) + H_i` (word-wise modular feed-forward).
- **Step function** (both CFs; K_t are fractional cube roots of primes, IV words are fractional square roots):
  `T1 = h + Σ1(e) + Ch(e,f,g) + K_t + W_t`, `T2 = Σ0(a) + Maj(a,b,c)`, `(a,b,c,d,e,f,g,h) ← (T1+T2, a, b, c, d+T1, e, f, g)`.
  SHA-256: Σ0 = ROTR2⊕ROTR13⊕ROTR22, Σ1 = ROTR6⊕ROTR11⊕ROTR25, σ0 = ROTR7⊕ROTR18⊕SHR3, σ1 = ROTR17⊕ROTR19⊕SHR10. SHA-512: Σ0 = ROTR28⊕ROTR34⊕ROTR39, Σ1 = ROTR14⊕ROTR18⊕ROTR41, σ0 = ROTR1⊕ROTR8⊕SHR7, σ1 = ROTR19⊕ROTR61⊕SHR6.
- **Message expansion:** `W_t = σ1(W_{t−2}) + W_{t−7} + σ0(W_{t−15}) + W_{t−16}` (modular; invertible in both directions: any 16 consecutive W's determine all others).
- **Alternative description used by all modern differential work:** only two new words per step (A_i, E_i); the full state after step i is (A_i..A_{i−3}, E_i..E_{i−3}). This is the variable set over which signed/generalized conditions are placed.
- **Padding / MD strengthening:** 0x80, zeros, then 64-bit (SHA-256-CF) or 128-bit (SHA-512-CF) message length.
- **Variants** (output = leftmost bits of final state after feed-forward):

| Variant | CF | IV | Output | Truncated words |
|---|---|---|---|---|
| SHA-256 | 256-CF | √primes | 256 | none |
| SHA-224 | 256-CF | distinct (FIPS 180-4 §5.3.2) | 224 | word h (32 bits) |
| SHA-512 | 512-CF | √primes | 512 | none |
| SHA-384 | 512-CF | distinct (§5.3.4) | 384 | words g,h (128 bits) |
| SHA-512/256 | 512-CF | SHA-512(IV⊕0xa5…a5)("SHA-512/256") (§5.3.6) | 256 | words e..h |
| SHA-512/224 | 512-CF | same generator with "SHA-512/224" | 224 | low 32 bits of d, words e..h |

The final-state-to-output map matters for cryptanalysis: output words (a,b,c,d,e,f,g,h) = (A_N, A_{N−1}, A_{N−2}, A_{N−3}, E_N, E_{N−1}, E_{N−2}, E_{N−3}) + IV. Because feed-forward is modular addition with a fixed IV, a modular difference in a final state word is exactly the modular difference in the output word. Hence **truncation makes the last E-words (and for SHA-512/224 half of A_{N−3}) difference-free from the attacker's point of view**: SHA-224 frees ΔE_{N−3}; SHA-384 frees ΔE_{N−2}, ΔE_{N−3}; SHA-512/256 frees ΔE_{N..N−3}; SHA-512/224 frees ΔE_{N..N−3} and the low 32 bits of ΔA_{N−3}. [EST] (algebraic fact; its exploitation in published attacks is discussed in §2.)

### 1.2 Security assumptions and reductions [EST]
- **Merkle–Damgård (Merkle 1989, Damgård 1989, CRYPTO'89):** collision resistance of the hash reduces to collision resistance of the CF with fixed/any IV; a CF collision with the *standard* IV and *same* IV for both inputs is a hash collision. Semi-free-start (SFS; chosen but equal IV) and free-start (FS; different IVs) collisions do **not** yield hash collisions; they are evidence about the CF only.
- **DM in the ideal-cipher model:** Black, Rogaway, Shrimpton, "Black-box analysis of the block-cipher-based hash-function constructions from PGV", CRYPTO 2002: collision ≈ 2^{n/2}, preimage ≈ 2^n queries. DM has trivially computable fixed points (h = E_M^{-1}(0)), which is what makes expandable-message tricks cheap (Dean 1999; Kelsey–Schneier 2005).
- **Indifferentiability:** plain MD (SHA-256/512) is *not* indifferentiable from a random oracle (length extension); chop-MD is (Coron, Dodis, Malinaud, Puniya, "Merkle–Damgård revisited", CRYPTO 2005), which is the formal reason SHA-512/256, SHA-512/224, SHA-384 and (with only 32 chopped bits) SHA-224 resist length extension to the extent of the chopped bits.
- **HMAC/NMAC:** security without collision resistance (Bellare, CRYPTO 2006); FIPS 198-1, RFC 2104; HKDF RFC 5869. Indifferentiability of HMAC with caveats on ambiguous key lengths: Dodis, Ristenpart, Steinberger, Shrimpton, CRYPTO 2012.

### 1.3 Generic baselines (classical) [EST]
NIST SP 800-107 Rev. 1 (2012, https://doi.org/10.6028/NIST.SP.800-107r1) and SP 800-57 Part 1 Rev. 5 security strengths:

| Variant | Collision | Preimage | 2nd preimage (M = log2 message blocks) |
|---|---|---|---|
| SHA-224 | 2^112 | 2^224 | min(2^224, 2^{256−M}) |
| SHA-256 | 2^128 | 2^256 | 2^{256−M} (Kelsey–Schneier) |
| SHA-384 | 2^192 | 2^384 | 2^384 (chop: internal collisions cost 2^256 > 2^192? — careful: internal state 512 bits, so expandable-message internal collisions cost 2^256; SP 800-107 lists 384) |
| SHA-512 | 2^256 | 2^512 | 2^{512−M} |
| SHA-512/224 | 2^112 | 2^224 | 2^224 |
| SHA-512/256 | 2^128 | 2^256 | 2^256 |

Collision search in practice: parallel collision search (van Oorschot–Wiener, J. Cryptology 1999) with negligible memory. Multicollisions: Joux (CRYPTO 2004) gives 2^k-multicollisions for k·2^{n/2} on MD; herding (Kelsey–Kohno, EUROCRYPT 2006) ≈ 2^{2n/3}-ish. These apply to SHA-256/512 at the internal-state width, i.e. for the chopped variants the internal width (512 for SHA-512/t) dominates.

### 1.4 Generic baselines (quantum) [EST unless marked]
- Preimage: Grover, 2^{n/2} evaluations of the quantum SHA circuit. Concrete cost: Amy, Di Matteo, Gheorghiu, Mosca, Parent, Schanck, "Estimating the cost of generic quantum pre-image attacks on SHA-2 and SHA-3", SAC 2016 (ePrint 2016/992): SHA-256 preimage ≈ 2^{153.8} surface-code cycles with ≈2^{12.6} logical qubits **[verify exact figures]**.
- Collision: BHT (Brassard–Høyer–Tapp 1998) 2^{n/3} queries assuming 2^{n/3} qRAM; Chailloux–Naya-Plasencia–Schrottenloher (ASIACRYPT 2017) 2^{2n/5} time with 2^{n/5} classical memory and no qRAM. Bernstein, "Cost analysis of hash collisions" (SHARCS 2009): under realistic cost accounting, classical parallel collision search is not beaten by BHT. NIST PQC categories: Cat. 2 = SHA-256 collision search, Cat. 4 = SHA-384 collision search.

---

## 2. Source-linked frontier table (through early 2025)

Step counts are out of 64 (SHA-256-CF) or 80 (SHA-512-CF). "Practical" means an actual colliding pair/instance is published. Complexity units are compression-function (CF) evaluations unless stated. All reduced-step results below are for the **first N steps with the standard K_t and standard expansion** unless a window is noted; always re-check indexing before reproducing.

### 2.1 Collision-type attacks (hash function; fixed standard IV)

| Target | Steps | Cost / status | Source |
|---|---|---|---|
| SHA-256 | ≤19 | first dedicated local-collision analyses | Mendel, Pramstaller, Rechberger, Rijmen, "Analysis of step-reduced SHA-256", FSE 2006 [EST] |
| SHA-256 | 21 | practical | Nikolić, Biryukov, "Collisions for step-reduced SHA-256", FSE 2008 [EST] |
| SHA-256 | 23, 24 | practical (24: ≈2^{28.5}) | Indesteege, Mendel, Preneel, Rechberger, SAC 2008 [EST]; Sanadhya, Sarkar, "New collision attacks against up to 24-step SHA-2", INDOCRYPT 2008 (ePrint 2008/270 [verify]) — 22-step deterministic, 24-step practical for both SHA-256 and SHA-512 [EST] |
| SHA-256 | 27 | practical | Mendel, Nad, Schläffer, "Finding SHA-2 characteristics: searching through a minefield of contradictions", ASIACRYPT 2011 [EST] |
| SHA-256 | 28 | practical | Mendel, Nad, Schläffer, "Improving local collisions: new attacks on reduced SHA-256", EUROCRYPT 2013 [EST] |
| SHA-256 | 31 | 2^{65.5} (two-block; theoretical) | same, EUROCRYPT 2013 [EST] |
| SHA-256 | 31 | ≈2^{49.8} [verify] and a **practical pair** announced (FSE 2024 rump session) | Li, Liu, Wang (+Dong, Sun for the practical pair [verify]), "New records in collision attacks on SHA-2", EUROCRYPT 2024, ePrint 2024/349 [CLM: exact attribution of the 31-step practical pair and its venue to verify] |
| SHA-512 | 24 | practical | Sanadhya–Sarkar 2008 [EST] |
| SHA-512 | 27 | practical | Eichlseder, Mendel, Schläffer, "Branching heuristics in differential collision search with applications to SHA-512", FSE 2014 (ePrint 2014/302 [verify]) [EST] |
| SHA-512 | 28 | practical | Li, Liu, Wang, EUROCRYPT 2024 [EST] |
| SHA-512 | 31 | theoretical, ≈2^{115.6} [verify] | Li, Liu, Wang, EUROCRYPT 2024 [CLM] |
| SHA-512/224, SHA-512/256 | 27 | practical | Dobraunig, Eichlseder, Mendel, "Analysis of SHA-512/224 and SHA-512/256", ASIACRYPT 2015 (ePrint 2016/374 [verify]) [EST] |
| SHA-224, SHA-384 | — | no variant-specific *hash* collision records I can cite; SHA-256/512 techniques transfer only after re-solving with the variant IV | [EXT] |

### 2.2 Compression-function attacks (SFS = same chosen IV; FS = different IVs)

| Target | Type | Steps | Status | Source |
|---|---|---|---|---|
| SHA-256-CF | SFS | 32 | practical | Mendel–Nad–Schläffer AC 2011 [EST] |
| SHA-256-CF | SFS | 38 | practical | Mendel–Nad–Schläffer EC 2013 [EST] |
| SHA-256-CF | SFS | 38 | practical, found by CDCL with programmatic propagation | Alamgir, Nejati, Bright, "SHA-256 collision attack with programmatic SAT", 2024, arXiv:2406.20072 [verify ID/venue] [CLM] |
| SHA-256-CF | SFS | 39 | practical | Li–Liu–Wang EC 2024 [EST] |
| SHA-224 (truncated CF) | FS | 40 | practical | Li–Liu–Wang EC 2024 [EST] (note: FS *and* 32-bit truncation; see §3) |
| SHA-512-CF | SFS | 38 | practical | Eichlseder–Mendel–Schläffer FSE 2014 [EST] |
| SHA-512-CF | SFS | 39 | practical | Dobraunig–Eichlseder–Mendel AC 2015 [EST] |
| SHA-512/224, SHA-512/256 | FS | high 30s–low 40s | practical [verify exact counts] | Dobraunig–Eichlseder–Mendel AC 2015 [CLM] |
| SHA-256-CF | pseudo-collision via MITM | ~43 [verify] | theoretical near 2^{128} | Li, Isobe, Shibutani, "Converting MITM preimage attack into pseudo collision attack: application to SHA-2", FSE 2012 [CLM] |
| SHA-256-CF | 2nd-order differential (boomerang) distinguisher | 46 / 47 | 46: Lamberger, Mendel, ePrint 2011/037; 47: Biryukov, Lamberger, Mendel, Nikolić, "Second-order differential collisions for reduced SHA-256", ASIACRYPT 2011 — low complexity [verify exact] [EST/CLM] |
| SHA-512-CF | boomerang distinguisher | 48 | Yu, Bai, "Boomerang attack on step-reduced SHA-512", ePrint 2014/945 [verify ID] [CLM] |
| SHACAL-2 (the cipher) | related-key rectangle | 42–44 rounds | Lu, Kim, Keller, Dunkelman, ISC 2006 (42); Lu, Kim, IEICE 2008 (44) [verify]. Related-key = FS-type in hash terms; not a hash attack [EST/CLM] |

### 2.3 Preimage / second preimage

| Target | Type | Steps | Time / memory | Source |
|---|---|---|---|---|
| SHA-256 | preimage | 42 | 2^{251.7}, small memory [verify] | Guo, Ling, Rechberger, Wang, "Advanced meet-in-the-middle preimage attacks…", ASIACRYPT 2010 [EST] |
| SHA-256 | preimage | 43 | 2^{254.9} | Aoki, Guo, Matusiewicz, Sasaki, Wang, "Preimages for step-reduced SHA-2", ASIACRYPT 2009 [EST] |
| SHA-256 | preimage | 45 | 2^{255.5}, memory ≈2^6 | Khovratovich, Rechberger, Savelieva, "Bicliques for preimages: attacks on Skein-512 and the SHA-2 family", FSE 2012, ePrint 2011/286 [EST] |
| SHA-256 | pseudo-preimage | 52 | 2^{255} | same [EST] |
| SHA-512 | preimage | 42 / 46 / 50 | 2^{502.3} (AC 2010) / 2^{511.5} (AC 2009) / 2^{511.5} (FSE 2012) | as above [EST] |
| SHA-512 | pseudo-preimage | 57 | 2^{511} | KRS FSE 2012 [EST] |
| all | long-message 2nd preimage | full | 2^{n−M}-type (Kelsey–Schneier EC 2005), generic to MD; blunted for chopped variants | [EST] |

All preimage numbers exclude nothing: they are total CF-equivalents including matching, but gains over 2^n are ≤ 2^{0.5}–2^{4}; none is practically meaningful.

### 2.4 Quantum dedicated attacks
- Hosoyamada, Sasaki, "Quantum collision attacks on reduced SHA-256 and SHA-512", CRYPTO 2021, ePrint 2021/292: dedicated quantum collision attacks on **38-step SHA-256** and **39-step SHA-512** built on the SFS differential characteristics, beating generic quantum collision bounds in stated qRAM/no-qRAM models [EST; verify which model each count holds in]. Note these are hash-collision (not SFS) claims in a quantum cost model, i.e., a different metric from the classical table; do not compare step counts directly.

### 2.5 Implementation / side-channel / fault / protocol-misuse
- DPA on HMAC-SHA-2 (key-derived inner/outer states): McEvoy, Tunstall, Murphy, Marnane, WISA 2007 [EST]; Belaïd, Bettale, Dottax, Genelle, Rondepierre, "Differential power analysis of HMAC SHA-2 in the Hamming weight model", SECRYPT 2013 (journal extension ~2015) [EST].
- DPA on SHA-512 inside Ed25519 (secret prefix b leaks through the hash of (b‖M)): Samwel, Batina, Bertoni, Daemen, Susella, "Breaking Ed25519 in WolfSSL", CT-RSA 2018, ePrint 2017/985 [EST]. Fault on EdDSA hashing path: Romailler, Pelissier, FDTC 2017 [EST].
- Algebraic fault attacks on SHA-256 with programmatic SAT: Nejati, Horáček, Gebotys, Ganesh, CP 2018 [EST]; DFA on SHA-1 CF: Hemme, Hoffmann, FDTC 2011 (methodology transfers to SHA-2 under single-word fault models) [EXT].
- Timing: SHA-2 has no data-dependent table lookups; the known practical timing issue is protocol-level (compression-call counts: AlFardan, Paterson, "Lucky Thirteen", IEEE S&P 2013). SHA-NI/ARMv8 SHA extensions change power profiles, not algorithmic security.
- Protocol misuse: length extension on SHA-256/512 (Flickr API, Duong–Rizzo 2009, MD5 but identical for SHA-256); mitigated by HMAC, chopped variants, or double hashing. Using SHA-512/256 vs SHA-256 is a real, if modest, protocol-robustness difference.

---

## 3. Consensus, disagreements, misleading comparisons

**What is broken (full round):** nothing. No full-round collision, preimage, second-preimage, or non-trivial distinguisher on any SHA-2 member is known as of my cutoff. Best practical hash collision: 31/64 steps of SHA-256 (2024, pending verification of the published record) and 28/80 of SHA-512; best practical CF results: 39/64 SFS (SHA-256), 40/64 FS (SHA-224), 39/80 SFS (SHA-512); best distinguishers: 47/64 and 48/80 boomerang. Preimage: 45/64 and 50/80 with ≤2^{0.5} gain. [pcc:unverified]

**Where the consensus is firm.**
1. Reduced-step collision progress is driven entirely by **search tooling** for dense nonlinear characteristics in steps ≈ 5–20 combined with sparse message-word difference patterns compatible with the expansion (Mendel et al. 2011/2013; Eichlseder 2014; Li–Liu–Wang 2024). Each step gained since 2013 came from better automation (look-ahead branching, MILP/SAT modelling of signed differences, memory-efficient solving) rather than new structural weaknesses.
2. The step-count gap between SFS (39) and collision (31) is not closable by "just more compute": SFS characteristics consume IV freedom in the dense part; converting to hash collisions requires a first block to hit a chaining value satisfying many conditions (the EC 2013 31-step two-block structure), and the number of CV conditions is the real bottleneck.
3. Preimage attacks are at a plateau: MITM/biclique gains are within 2^{4} of brute force and cannot exceed ~2^{n−something small} by their nature.

**Disagreements / open questions.**
- Whether MILP/SAT-driven search will plateau at ~33 steps for SHA-256 collisions or continue; no quantitative model of "characteristic density vs. steps" exists. [EXT]
- Whether the 2024 31-step practical pair's cost was ≈2^{49.8} CF-equivalents or lower; GPU-time reporting is not in CF units. [verify]
- The value of boomerang distinguishers at 47/48 steps: they are compression-function properties with no known path to collisions or preimages.
- SHA-384 is systematically under-analyzed relative to SHA-512/t; no public claim that this is because it is harder.

**Misleading comparisons to avoid.**
- SFS/FS step counts vs collision step counts ("SHA-256 is 39/64 attacked"): different attack models; FS on SHA-224 additionally ignores 32 output bits.
- Pseudo-preimage (52/57 steps) vs preimage (45/50).
- "2^{255.5} preimage" as a break: it is a 1.4× gain and ignores the cost of the verification oracle.
- SHA-1 → SHA-2 analogies: SHA-2's expansion mixes modular addition with σ (nonlinear over GF(2)), the step has two Boolean functions and two 3-rotation Σ's; no long sparse linear characteristics exist, which is why the SHA-1 chaining of local collisions over 80 steps has no SHA-2 analogue. [EST]
- SHA-512 "stronger per step" than SHA-256 because 28/80 vs 31/64: the 64-bit words make characteristic search harder for the attacker tool, not necessarily the function stronger; per-step margin claims are unsupported.
- Quantum "halving": Grover halves the exponent for preimages only in query count; realistic cost (Amy et al.) remains far beyond classical feasibility; BHT 2^{n/3} collision is not cheaper than classical parallel search under standard cost accounting (Bernstein 2009).
- "SAT found a 38-step SFS" (2024) is a reproduction of a 2013 result by a different method — a tooling milestone, not a frontier advance.
- Any "N-step collision" that uses free (non-expanded) message words beyond W_15 or non-standard constants is not comparable to the table.

**Negative/security-reduction results that bound expectations:** MD collision-resistance preservation; DM ICM bounds; chop-MD indifferentiability; HMAC proofs. None addresses reduced-step dedicated attacks, and failure to extend characteristics beyond 31/39 steps is not evidence of security.

---

## 4. Tooling and reproducible artifacts; gaps

**Published/public tooling (as of cutoff; availability to verify):**
- Mendel–Nad–Schläffer characteristic search tool (generalized conditions, bitslice propagation over multi-operand additions, two-bit-condition contradiction detection, guess-and-determine with restarts; look-ahead branching added by Eichlseder et al.). Source availability: I do not recall a public release of the full tool **[verify]**.
- Li–Liu–Wang EC 2024: MILP/SAT-based modelling of signed differences (lineage: Liu et al. EC 2023 RIPEMD-160 MILP tool; Liu et al. CRYPTO 2019). Public code: **[verify]**.
- Alamgir–Nejati–Bright 2024: CaDiCaL with programmatic propagation implementing De Cannière–Rechberger-style conditions; code reportedly public **[verify]**.
- Generic ARX differential tools: CryptoSMT (Kölbl; STP/CryptoMiniSat), CASCADA/ArxPy (Ranea, Rijmen), Mouha–Preneel SAT-based ARX search (ePrint 2013/328), S-functions (Mouha, Velichkov, De Cannière, Preneel, SAC 2010), Leurent's ARX toolkit (ASIACRYPT 2012). None ships a validated SHA-2 model with the dense-nonlinear-part heuristics that the record attacks need.
- Solvers: CaDiCaL (IPASIR-UP external propagator API: Fazekas, Niemetz, Preiner, Kirchweger, Szeider, Biere, "IPASIR-UP: user propagators for CDCL", SAT 2023), Kissat, CryptoMiniSat (native XOR/Gauss–Jordan), OR-Tools CP-SAT, RC2/EvalMaxSAT, Gurobi; Rust ecosystem: `rustsat`, `varisat`, `splr`, `batsat`, `cadical-sys`/`kissat-rs` bindings, `z3`/`bitwuzla-sys` bindings **[verify crate maturity]**.
- Reference implementations: RustCrypto `sha2`, OpenSSL, RFC 6234 C — none exposes step count, IV override, per-step state taps, or condition counting.

**Gaps between reference implementations and attack evaluation.**
1. No shared, machine-readable **certificate format** for reduced-step pairs (variant, step window, IV(s), blocks, digests, characteristic). Published pairs live in PDF appendices with inconsistent indexing (0- vs 1-based steps; whether padding is included; whether the final feed-forward is included for CF attacks).
2. No matched-metric reporting: SAT core-hours, GPU-days and CF counts are mixed. A conversion convention is needed (§5, L6).
3. No standard positive/negative control suite (e.g., deterministic 22/24-step pairs, known-UNSAT windows).
4. The chopped variants' output map (§1.1) is rarely modelled explicitly in generic tools.

**Internal repository items (treated as leads to verify, not results).**
- *20-step route*: must be checked for (i) window [0,20) with W_16..W_19 computed by expansion (not free), (ii) standard K_t/IV, (iii) distinct messages, (iv) actual digest equality including feed-forward. Literature context: 21–24 steps were practical in 2008; a 20-step route is a pipeline smoke test.
- *Reported 25-step SFS line*: far below the 32/38/39 literature; useful only as an intermediate tool-validation target. Check that "SFS" means *equal* chosen IV (not FS), and record time-to-solution.
- *27-step "open problem"*: not open in the literature — 27-step SHA-256 collisions were practical in 2011, 28 in 2013, 31 in 2024. Reclassify as a **reproduction milestone** with the EC 2013 28-step pair as the next gate.
- *38-step verification checker*: valuable as a certificate component; it must verify (a) exact step semantics, (b) same IV for both messages, (c) M ≠ M′, (d) full 256-bit CF output equality after feed-forward, (e) accept the EC 2013 38-step and EC 2024 39-step published pairs and the Alamgir et al. pairs, (f) reject single-bit perturbations. Its passing the published pairs is the acceptance test.

---

## 5. Research leads

Common cost conventions [pcc:unverified]: a modern CPU core computes ≈2^{24}–2^{25.5} SHA-256 CF/s (≈1–3 GB/s), so **1 core-hour ≈ 2^{36}–2^{37.5} CF**; SHA-512 CF ≈ 1.5–2× costlier per block. SAT/CP time is always reported in core-seconds *and* converted to CF-equivalents with this convention. Rust-first for all new code (crate names indicative).

### L1 — CARRY-SAT: carry-difference-explicit CNF with a programmatic multi-operand propagator (IPASIR-UP)
- **Mechanism / stage replaced.** Replaces the bitslice generalized-condition propagation + guess-and-determine stage of the Mendel-style tool (and the plain-CNF stage of SAT approaches) with a CNF in which each modular addition is encoded for *both* message instances with explicit carries (c, c′) plus derived difference literals δx = x⊕x′, δc = c⊕c′, and with the whole 5-operand T1 sum (and the 4-operand expansion sum) propagated as one unit by an external propagator implementing the S-function carry-state automaton (Mouha et al. SAC 2010) over generalized conditions, returning reason clauses. Signed/generalized conditions are unit literals or small clauses over (x, x′).
- **Encoding size (SHA-256, 38-step SFS, pair encoding) [pcc:unverified]:** per 32-bit 2-operand add ≈ 448 clauses / 64 aux vars (3-XOR sum: 8 clauses/bit; majority carry: 6 clauses/bit); per step 7 adds + Σ0/Σ1 (3-XOR, 2×32×8) + Ch/Maj (≈6 clauses/bit) ≈ 4.1k clauses per instance → ≈8.2k/step for the pair → ≈310k clauses over 38 steps; expansion 22 words × (3 adds + σ0/σ1) × 2 instances ≈ 82k; difference-link XORs ≈ 15k. Total ≈ 4×10^5 clauses, ≈1.1×10^5 variables. Full 64-step ≈ 7×10^5 clauses. SHA-512 39-step SFS ≈ 8.5×10^5 clauses. Carry-save (3:2 compressor) encoding of T1 cuts adds from 4 chained to 2 CSA layers + 1 CPA, ≈25% fewer clauses but worse unit propagation [pcc:unverified].
- **Solver-specific advantages.** CaDiCaL+IPASIR-UP: the propagator sees partial assignments and returns reason clauses, so multi-operand carry reasoning and two-bit conditions (x_i = x_j / x_i ≠ x_j relations induced by Σ) become learned clauses, i.e., CDCL does the "conflict learning" that the MNS tool approximates with restarts. CryptoMiniSat: native XOR + Gauss–Jordan handles Σ/σ linear layers and two-bit-condition cycles as linear systems. Kissat: best raw throughput for the final "find a conforming pair given a fully fixed characteristic" phase (no incrementality needed). Bit-vector SMT (Bitwuzla/STP) bit-blasts to essentially the same CNF; its advantage is word-level simplification of K_t/IV constants, not search — use it for model generation, not solving.
- **Novelty / prior art boundary.** Prior: De Cannière–Rechberger (AC 2006) conditions; MNS bitslice propagation; Alamgir–Nejati–Bright programmatic propagation (whose propagator, as I recall, works on 2-operand adds and DC&R rules [verify]). New: (i) explicit δc literals as branching targets, (ii) multi-operand S-function propagation returning minimal reasons, (iii) redundant value-free Lipmaa–Moriai validity clauses (`eq(α≪1, β≪1, γ≪1) ⇒ α⊕β⊕γ = β≪1`) per add to prune differences before values are assigned.
- **Hypothesis.** H1: on matched instances (same CNF skeleton, same seeds), CARRY-SAT reduces median time-to-first-conforming-pair by ≥2× vs plain CNF on 27-step collision and 38-step SFS instances. [pcc:unverified]
- **Cost model.** Setup: encoder in Rust (`sha2-cnf`), ≈2 person-weeks; propagator (`sha2-prop`, C ABI to CaDiCaL) ≈3 person-weeks; CNF generation <1 s/instance. Online: 27-step collision: expect 10^1–10^3 core-s per solve; 38-step SFS: 10^3–10^5 core-s [pcc:unverified; Alamgir et al. reported hours–days, verify]. Verification: 2 CF evaluations. Memory: <4 GB per solver instance.
- **Smallest discriminating experiment.** 20 seeds × {plain CNF, +LM clauses, +propagator} on the 27-step instance with the AC 2011 starting point fixed; compare time-to-solution distributions.
- **Baseline and controls.** Baseline: plain CNF, same solver build. Positive controls: 24-step Sanadhya–Sarkar instance (must solve in <60 core-s), published 38-step SFS pair must be a model (completeness check by assumption injection). Negative control: 27-step instance with one inserted contradictory two-bit condition → UNSAT with checkable proof.
- **Support gate.** ≥2× median speedup with log-rank p<0.05 on n≥20 seeds, at 27 and 38 steps; no completeness failures.
- **Kill criterion.** <1.3× speedup after 300 core-hours total, or any published pair rejected by the encoding.
- **Resource limit.** 500 core-hours, 1 GPU-free; 8 weeks.
- **Certificate.** JSON: variant, window, IV(s), blocks (hex), digests, CNF SHA-256 hash, solver version+seed, propagator commit, wall/core time, CF-equivalent; UNSAT runs: DRAT/LRAT proof checked by `drat-trim`/`lrat-check` (valid because propagator clauses are implied by the explicit-carry CNF).
- **Proof obligations.** Soundness/completeness of the adder/Σ/Ch/Maj encodings via exhaustive tests on 4- and 8-bit scaled words in Rust property tests; propagator reasons validated by DRAT on sampled runs; written proof that the S-function automaton transitions are exactly the valid (x,x′,c,c′) tuples.

### L2 — 2BIT-LEARN: cross-instance conflict mining of condition clauses
- **Mechanism / stage replaced.** Replaces the static two-bit-condition check and per-run restarts with mined clause libraries: run CARRY-SAT (L1) on a family of instances (same step window, different starting points), extract short learned clauses (≤4 literals) over condition variables from LRAT proofs/clause database, canonicalize by step-relative renaming, and inject them as a "condition dictionary" into subsequent instances (incremental CaDiCaL or CryptoMiniSat with clause import).
- **Novelty boundary.** Prior art: two-bit conditions (MNS AC 2011), look-ahead branching (FSE 2014), clause sharing in portfolio SAT; new: step-relative canonicalization of learned condition clauses for SHA-2 and quantitative reuse across starting points.
- **Hypothesis.** H2: ≥30% of short learned clauses are step-relative invariants (reappear after renaming across ≥50% of instances), and importing them yields ≥1.5× median speedup at 38 steps. [pcc:unverified]
- **Cost model.** Setup: proof mining tool in Rust (`sha2-clausemine`) 2 person-weeks; LRAT proofs for SAT runs are unavailable, so mine the final learned-clause DB (CaDiCaL `--lrat` for UNSAT sub-calls only). Online: 50 instances × ≤2 core-h each = 100 core-h for the corpus; reuse evaluation 20 seeds × 2 configs ≈ 100 core-h.
- **Smallest discriminating experiment.** Mine on 27-step instances; test on held-out 27-step starting points; then transfer to 38-step.
- **Baseline/controls.** Baseline: L1 without import. Positive control: injecting *manually derived* two-bit conditions (known valid) must not hurt. Negative control: injecting random short clauses of same size must cause UNSAT or no speedup (detects selection artefacts).
- **Support gate.** ≥1.5× speedup (p<0.05, n≥20), all imported clauses DRAT-verifiable against the base CNF.
- **Kill.** Invariant rate <10% or speedup <1.1× after 200 core-h.
- **Resource limit.** 300 core-h, 6 weeks.
- **Certificate.** Clause library with per-clause DRAT certificate vs the step-window CNF; benchmark JSON as in L1.
- **Proof obligations.** Lemma: a clause valid for window [s, s+k) under step-relative renaming is valid for [s′, s′+k) only when K_t constants are not involved; constants are involved via T1, so the tool must tag constant-dependent clauses and prove/discard them (formalize the renaming soundness condition).

### L3 — WORDSET-MILP: exact message-word-difference set selection
- **Mechanism / stage replaced.** Replaces manual/heuristic choice of which W_t carry differences (the "starting point") by an exact optimization over the GF(2)-linearized expansion with modular-carry penalties: variables = per-bit XOR differences of W_0..W_{N−1}; constraints = σ-linear relations (over GF(2)) with slack variables for modular-addition carry effects, each penalized by its ≈ −log2 probability (Lipmaa–Moriai cost for 2-operand adds; S-function cost for 4-operand); objective = minimize (number of active W bits in the "sparse" region + weighted carry cost + estimated state conditions from local-collision templates). Solve with Gurobi/CP-SAT; enumerate the top-k patterns; feed to L1.
- **Novelty boundary.** Prior: EC 2013 local-collision spanning (differences in few W's cancelling via expansion); Li–Liu–Wang 2024 MILP of signed differences for the *characteristic*. New claim: an exact, enumerable word-set optimizer with explicit carry penalties and the truncation-aware tail (L4) and padding constraints (W_14, W_15 fixed when the block is final) as options. Prior-art check required: Li–Liu–Wang may already do a similar starting-point search **[verify]**.
- **Hypothesis.** H3: for SHA-256 windows of 31–33 steps, the optimizer finds ≥3 word-sets with predicted total condition count ≤ that of the EC 2013/2024 31-step starting point. [pcc:unverified]
- **Cost model.** Model size: 33×32 ≈ 1.1k binary difference variables + ≈2.3k slack/carry indicator variables + ≈3k linear/XOR constraints (XOR via auxiliary parity formulations). MILP solve: seconds–hours per pattern class; enumeration of top-100 patterns ≤ 50 core-h. Setup: Rust model generator (`sha2-wordset`) + solver bindings, 3 person-weeks.
- **Smallest discriminating experiment.** Run on 27- and 28-step windows; check that the known AC 2011/EC 2013 word-sets are recovered within the top-10 (recall test) before exploring 32+.
- **Baseline/controls.** Baseline: published starting points. Positive control: recall of known word-sets. Negative control: a window with no admissible local collision (e.g., 9-step local collision forced to overlap W_16 constraints) must be reported infeasible.
- **Support gate.** Known word-sets recovered at ≤10 enumeration rank; ≥1 new 32-step word-set whose L1-found characteristic has estimated cost ≤2^{60} CF.
- **Kill.** Recall failure, or after 100 core-h no 32-step word-set with predicted cost <2^{70}.
- **Resource limit.** 200 core-h, 8 weeks (plus L1 for downstream evaluation).
- **Certificate.** Word-set JSON + MILP model hash + objective value + reproduced characteristic/pair via L1.
- **Proof obligations.** Prove the linearized constraints are a relaxation (every real differential pattern satisfies them with some slack), so infeasibility in the model implies infeasibility of XOR-difference patterns with the given slack budget — this is the only direction that yields a *negative* certificate; state explicitly that feasibility proves nothing until L1 confirms.

### L4 — TAIL-TRUNC: truncation-aware characteristic tails for SHA-512/256, SHA-512/224, SHA-384, SHA-224
- **Mechanism / stage replaced.** Replaces the "zero output difference at step N" terminal constraint by the exact chopped-output map of §1.1: allow nonzero ΔE_{N..N−3} (SHA-512/256), additionally low-32 ΔA_{N−3} (SHA-512/224), ΔE_{N−2..N−3} (SHA-384), ΔE_{N−3} (SHA-224). Adds the final-block padding constraint (length words fixed, equal lengths) because the colliding block must be last. Also applies to FS/SFS settings with the chopped equality criterion, to make reported FS numbers on chopped variants comparable.
- **Novelty boundary.** Dobraunig–Eichlseder–Mendel AC 2015 analyzed SHA-512/t and (I believe) exploited final-step freedom **[verify]**; Li–Liu–Wang's SHA-224 FS 40-step uses the 32-bit truncation **[verify]**. The specific new element: combining the 4-word E-freedom of SHA-512/256 with the 28-step SHA-512 characteristic family and padding constraints, quantified as "how many extra steps does the freed tail buy".
- **Hypothesis.** H4: a 29-step (or longer) SHA-512/256 collision characteristic with total estimated cost ≤2^{60} CF exists in the family obtained by appending a free E-tail to 28-step SHA-512 characteristics; and the same freedom yields a practical 29–30-step SHA-512/224 collision. [pcc:unverified]
- **Cost model.** Setup: variant-aware encoder options in L1 (1 person-week). Online: L1 solves at 64-bit words: 10^4–10^6 core-s per attempt [pcc:unverified]; pair search for a found characteristic: if cost ≤2^{50} CF, ≤2^{14} core-h at 2^{36} CF/core-h — plan GPU conforming-pair search in Rust+CUDA/wgpu (`sha2-gpu-conform`) only after characteristic cost is certified.
- **Smallest discriminating experiment.** Take the published 27-step SHA-512/256 and 28-step SHA-512 starting points; re-solve with the freed tail and padding constraints; measure the minimal number of conditions in the last 4 steps versus the untruncated model.
- **Baseline/controls.** Baseline: the untruncated SHA-512 28-step model. Positive control: with the tail *not* freed, the model must still reproduce 28 steps. Negative control: freeing the tail for SHA-512 (no truncation) is a modelling bug — the checker must reject any "collision" whose digests differ in the full 512 bits.
- **Support gate.** A verified 29-step SHA-512/256 colliding pair (actual pair, with padding, verified by two independent implementations) or a characteristic with certified cost ≤2^{56} CF and a partial conforming pair through step 20.
- **Kill.** No characteristic with cost <2^{80} for 29 steps after 2,000 core-h.
- **Resource limit.** 2,000 core-h CPU + 200 GPU-h; 12 weeks.
- **Certificate.** Two full messages (with padding) in hex, variant, digests; per-step signed-difference trace; tail-freedom proof (output map).
- **Proof obligations.** One-page algebraic proof of the output map and modular-difference preservation through feed-forward; proof that padding constraints are correctly encoded (length word bits as constants); explicit statement that FS/SFS numbers obtained under chopped equality are *not* comparable to full-CF numbers.

### L5 — EXACT-VERIFY: reduced-step oracle, certificate format, and pair verifier (infrastructure lead)
- **Mechanism / stage replaced.** Replaces the ad-hoc internal 38-step checker and the implicit semantics of "N-step" with a Rust crate `sha2-redux` providing: all six variants; parametrized step window [s0, s1) with standard K_t; IV override; per-step (A_i, E_i, W_i) taps; CF-only vs full-hash modes; padding on/off; chopped-equality predicate; condition counting against a characteristic; exhaustive small-word toy instances (8/16-bit words with scaled rotations) for encoder testing; and a canonical certificate (JSON) with a SHA-256 of the canonical serialization.
- **Novelty boundary.** Engineering, not science; prior art is scattered per-paper code. New: single format + independent dual implementation (Rust vs RFC 6234 C via FFI) cross-check.
- **Hypothesis.** H5: at least one published reduced-step pair in the literature corpus will fail naive verification due to indexing/feed-forward/IV convention mismatches, and the certificate format resolves all such ambiguities. [pcc:unverified]
- **Cost model.** 2 person-weeks; runtime negligible (≤10^3 CF per check).
- **Smallest discriminating experiment.** Verify the corpus: Sanadhya–Sarkar 22/24-step, Indesteege et al. 23/24, MNS 27/28/32/38, EMS 27/38 (SHA-512), DEM 27/39, Li–Liu–Wang 28/39/40, Alamgir et al. 38, and the internal 20/25/27/38 artifacts.
- **Baseline/controls.** Positive: all published pairs pass with their stated conventions. Negative: single-bit perturbations, swapped IVs, off-by-one windows all fail; FS pair must fail an SFS check.
- **Support gate.** 100% corpus pass with explicit convention fields; differential-trace output matches published characteristic tables where given.
- **Kill.** N/A (infrastructure) — but if the internal 38-step checker and `sha2-redux` disagree on any published pair, the checker is quarantined until resolved.
- **Resource limit.** 3 weeks.
- **Certificate.** The format itself; include test vectors from FIPS 180-4 examples for full-round sanity.
- **Proof obligations.** Property tests: for s1 = 64/80 and padding on, output equals RustCrypto `sha2`; for any window, expansion invertibility tests; Kani/Prusti-style bounded proofs for the step function are optional stretch work.

### L6 — MATCHED-RUNTIME: time-to-solution protocol and CF-equivalent reporting
- **Mechanism / stage replaced.** Replaces anecdotal "solved in X hours" with a protocol: fixed hardware class, n≥20 seeds per configuration, right-censored runs at a budget, Kaplan–Meier time-to-solution curves, log-rank tests, and dual reporting in core-seconds and CF-equivalents (measured per host by a built-in SHA-2 throughput microbenchmark rather than the §5 constant).
- **Novelty boundary.** Standard in SAT competitions (PAR-2 scoring) but not applied to SHA-2 characteristic/pair search; the 2024 results report single runs.
- **Hypothesis.** H6: variance of time-to-solution across seeds at 38 steps spans ≥1.5 orders of magnitude, so single-run comparisons in the literature are statistically uninformative. [pcc:unverified]
- **Cost model.** Harness in Rust (`sha2-bench`) 1 person-week; experiments: 20 seeds × 3 configs × 38-step ≤ 10^5 core-s each → ≤1,700 core-h worst case; use 27-step for cheap iteration (≤20 core-h).
- **Smallest discriminating experiment.** 20 seeds of plain CNF at 27 steps; report dispersion.
- **Baseline/controls.** The MNS-style guess-and-determine reimplementation (if the repository has one) at equal core-seconds; positive control: 24-step deterministic instance (near-zero variance expected); negative control: an UNSAT window (variance irrelevant; all runs must terminate UNSAT or censor).
- **Support gate.** Protocol adopted for every subsequent claim; dispersion quantified.
- **Kill.** None; this is methodology. If dispersion is <0.3 orders of magnitude, single runs are acceptable and the protocol is lightened.
- **Resource limit.** 500 core-h.
- **Certificate.** Benchmark JSON with per-run seeds, versions, host throughput calibration, censoring flags.
- **Proof obligations.** Pre-registered analysis script; declare the CF-equivalent conversion as a reporting convention, not a claim of attack complexity.

### L7 — CONN-2BLOCK: minimizing chaining-value conditions to convert SFS characteristics into two-block collisions
- **Mechanism / stage replaced.** Replaces the "find an SFS characteristic, then hope the IV conditions are few" ordering by making the number and structure of conditions on the chaining value H_1 (output of block 1) an explicit MaxSAT/CP-SAT objective during characteristic search: soft clauses penalize each conditioned IV bit (and each two-bit relation involving IV bits); block 1 then satisfies the conditioned bits by generic search (2^{c} CF for c conditioned bits, or less if conditions are on a few words and neutral bits exist).
- **Novelty boundary.** EC 2013's 31-step attack is exactly a two-block construction with IV conditions; Li–Liu–Wang 2024 improved it. New: optimizing c as a first-class objective with core-guided MaxSAT (RC2) or CP-SAT LNS, and measuring the c-vs-steps trade-off curve for 31–34 steps.
- **Solver specifics.** MaxSAT instance = L1 hard clauses (≈4×10^5) + ≈256 soft unit clauses (IV bits unconditioned) with weights; RC2 is suited because the optimum c is in the tens (few cores); CP-SAT alternative gives anytime bounds and LNS over the dense part; MILP is a poor fit for XOR-heavy hard constraints.
- **Hypothesis.** H7: for 32-step SHA-256, a characteristic with c ≤ 60 conditioned IV bits exists, giving a two-block collision with cost ≤2^{62} CF (block-1 search) + conforming-pair cost. [pcc:unverified] (H7 is deliberately conservative relative to the 31-step record; a 33-step variant is the stretch target.)
- **Cost model.** Setup: soft-clause instrumentation 1 person-week. Online: MaxSAT runs 10^4–10^6 core-s each [pcc:unverified], 10 runs ≈ 1,500 core-h worst case. Block-1 search at c=60: 2^{60} CF ≈ 2^{23} core-h at 2^{37} CF/core-h — **infeasible on CPU; only GPU-scale (≈10^4 GPU-h at ≈2^{31} CF/s/GPU) and only if c ≤ ~50 after neutral-bit amplification** [pcc:unverified]. The experiment therefore targets the *c curve*, not the final pair.
- **Smallest discriminating experiment.** Instrument the known 31-step EC 2013 starting point; confirm the solver recovers c in the range implied by the 2^{65.5} and ≈2^{49.8} [verify] costs; then run at 32 steps.
- **Baseline/controls.** Baseline: SFS-only search ignoring c (expect c ≈ 200+). Positive control: 28-step single-block characteristic should give c = 0. Negative control: forcing c = 0 at 38 steps must be UNSAT/time out (sanity on objective wiring).
- **Support gate.** 32-step characteristic with c ≤ 70 and certified conforming-pair cost ≤2^{50} for block 2.
- **Kill.** Best c at 32 steps >110 after 1,500 core-h.
- **Resource limit.** 2,000 core-h; 12 weeks; no GPU campaign unless gate passes.
- **Certificate.** Characteristic table, c, list of IV conditions, MaxSAT optimum proof (core certificates where available), partial conforming pair through the dense part.
- **Proof obligations.** Prove that block-1 generic cost is 2^{c−ν} where ν counts verified neutral bits, and that two-bit conditions on IV words are counted correctly (each independent linear relation = 1 bit).

**Why no preimage lead.** No credible path exists to beat 2^{255.5}/2^{511.5} by more than a small constant; a discriminating experiment that could change the frontier does not exist, so a lead would be unfalsifiable. Monitor only (see §6). [pcc:unverified]

---

## 6. Prioritized next actions

| Priority | Action | Lead | Cost | Gate |
|---|---|---|---|---|
| 1 | Build `sha2-redux` + certificate format; verify literature corpus and internal 20/25/27/38 artifacts | L5 | 3 wk | 100% corpus pass; internal items re-labelled per §4 |
| 2 | Reproduce 27- and 28-step collisions and 38-step SFS with plain CNF; establish dispersion | L6 (+L1 baseline) | 100–500 core-h | Kaplan–Meier curves published internally |
| 3 | Implement carry-explicit encoding + IPASIR-UP propagator; A/B at 27 and 38 steps | L1 | 500 core-h | ≥2× median speedup |
| 4 | Variant-aware tails + padding; re-solve 27/28-step SHA-512/t with freed tails | L4 | 2,000 core-h | ≤2^{56}-cost 29-step SHA-512/256 characteristic |
| 5 | Word-set optimizer; recall test on known starting points, then 32-step enumeration | L3 | 200 core-h | known sets recalled; new 32-step set |
| 6 | MaxSAT IV-condition minimization at 31→32 steps | L7 | 2,000 core-h | c ≤ 70 at 32 steps |
| 7 | Clause mining across starting points | L2 | 300 core-h | ≥1.5× speedup |
| 8 | Literature monitor (post-cutoff list below); no preimage work | — | 1 day/month | — |

**Post-cutoff verification required (exact checks for 2025-01 → 2026-12).**
1. IACR ePrint search: `"SHA-256" collision` and `"SHA-512" collision` for 2025–2026; specifically whether 32+ step SHA-256 collisions, 40+ step SFS, or SHA-384/SHA-512/t updates were published (FSE/ToSC 2025–2026, EUROCRYPT/CRYPTO/ASIACRYPT 2025–2026 programs).
2. ePrint 2024/349 latest version and its final venue list; whether the 31-step practical SHA-256 pair was formally published and its stated cost in CF units [verify].
3. Alamgir–Nejati–Bright follow-ups (39-step SFS via SAT? SHA-512?); any IPASIR-UP-based SHA-2 tools released (GitHub).
4. Hosoyamada–Sasaki follow-ups on quantum collision attacks beyond 38/39 steps; updated quantum resource estimates for SHA-256 Grover (any revision of Amy et al.).
5. NIST: status of SP 800-107 revision, SP 800-131A Rev. 3 (draft Oct 2024 proposed deprecation timelines for 112-bit-strength primitives including SHA-224/SHA-512/224 — confirm final text and dates) [verify]; any FIPS 180 revision notice; NIST IR 8547 final.
6. Exact FS step counts in Dobraunig–Eichlseder–Mendel AC 2015 and whether final-step truncation freedom was explicitly exploited (bears on L4 novelty).
7. Boomerang distinguisher records (47/48) — any 50+ step CF distinguisher.
8. Side-channel: new DPA/fault results on SHA-NI/ARMv8 SHA-2 implementations or on SHA-512 in EdDSA/ML-DSA-adjacent hashing paths (2025–2026).

---

## 7. Sources checked (from memory; confidence annotated)

Standards: FIPS 180-4 (2015) [high]; SP 800-107r1 (2012) [high; table values medium]; SP 800-57 Pt.1 r5 (2020) [high]; SP 800-131Ar2 (2019) [high]; FIPS 198-1 [high]; RFC 6234, RFC 2104, RFC 5869 [high]; NIST PQC CFP security categories (2016) [high].
Collision/SFS/FS: Mendel–Pramstaller–Rechberger–Rijmen FSE 2006 [high]; Nikolić–Biryukov FSE 2008 [high]; Indesteege–Mendel–Preneel–Rechberger SAC 2008 [high]; Sanadhya–Sarkar INDOCRYPT 2008 [high; ePrint ID medium]; Mendel–Nad–Schläffer AC 2011 [high]; Mendel–Nad–Schläffer EC 2013 [high]; Eichlseder–Mendel–Schläffer FSE 2014 [high; ePrint ID medium]; Dobraunig–Eichlseder–Mendel AC 2015 [high; FS counts low]; Li–Liu–Wang EC 2024 / ePrint 2024/349 [high for 39-SFS, 40-FS SHA-224, 28-step SHA-512; medium for 31-step figures]; Alamgir–Nejati–Bright 2024 [medium]; Li–Isobe–Shibutani FSE 2012 [medium]; Lamberger–Mendel ePrint 2011/037 and Biryukov et al. AC 2011 [high/medium]; Yu–Bai SHA-512 boomerang [low on ID].
Preimage: Aoki et al. AC 2009 [high]; Guo et al. AC 2010 [high; numbers medium]; Khovratovich–Rechberger–Savelieva FSE 2012 / ePrint 2011/286 [high].
Generic/proofs: Merkle/Damgård 1989; Black–Rogaway–Shrimpton CRYPTO 2002; Coron et al. CRYPTO 2005; Joux CRYPTO 2004; Kelsey–Schneier EC 2005; Kelsey–Kohno EC 2006; van Oorschot–Wiener JoC 1999; Bellare CRYPTO 2006; Dodis et al. CRYPTO 2012 [all high].
Quantum: Grover 1996; BHT 1998; Chailloux–Naya-Plasencia–Schrottenloher AC 2017; Bernstein SHARCS 2009; Amy et al. SAC 2016 / ePrint 2016/992 [high; numeric figures medium]; Hosoyamada–Sasaki CRYPTO 2021 / ePrint 2021/292 [high].
Tools/techniques: Wang–Yu EC 2005; De Cannière–Rechberger AC 2006; Lipmaa–Moriai FSE 2001; Mouha–Velichkov–De Cannière–Preneel SAC 2010; Leurent AC 2012; Mouha–Preneel ePrint 2013/328; Liu et al. EC 2023 (RIPEMD-160 MILP); Liu et al. CRYPTO 2019; Fazekas et al. SAT 2023 (IPASIR-UP); CryptoSMT; CASCADA [high on existence; medium on details].
Implementation: McEvoy et al. WISA 2007; Belaïd et al. SECRYPT 2013; Samwel et al. CT-RSA 2018 / ePrint 2017/985; Romailler–Pelissier FDTC 2017; Nejati et al. CP 2018; Hemme–Hoffmann FDTC 2011; AlFardan–Paterson S&P 2013; Duong–Rizzo 2009 [high on existence].
Block cipher: Handschuh–Naccache SHACAL (NESSIE); Lu et al. ISC 2006; Lu–Kim 2008 [medium].

All research assessments, encoding-size estimates, cost projections and hypotheses in §5 are **[pcc:unverified]**; nothing in this note constitutes evidence of a full-round weakness in any SHA-2 member.
