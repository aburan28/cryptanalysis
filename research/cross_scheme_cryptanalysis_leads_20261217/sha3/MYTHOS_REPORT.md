# SHA-3 / Keccak-f[1600] Cryptanalysis Lane — Research Note (Assessment date 2026-12-17)

**Model knowledge cutoff:** my reliable literature knowledge ends in approximately early 2025. Nothing below asserts a result dated after that; everything in the frontier tables is "as known to me through early 2025" and the §8 list enumerates what must be checked for the rest of 2025 and all of 2026. I did not browse or execute anything while producing this note. Bibliographic details I am not certain of are marked **[verify]**. New assessments and unexecuted predictions are marked **[pcc:unverified]**.

Legend used throughout: **[E]** established (primary source, widely replicated); **[C]** claimed in a primary source but not independently replicated to my knowledge, or numbers I recall only approximately; **[X]** extrapolation by me; **[N]** new proposal in this note.

---

## 1. Construction, standardized parameter sets, assumption, generic baselines

### 1.1 Keccak-p/Keccak-f[1600] round function [E]

State: 5×5 lanes of 64 bits, bit `a[x][y][z]`, 1600 bits. Keccak-f[1600] = 24 rounds `R = ι∘χ∘π∘ρ∘θ`:

- **θ** (column-parity mixing): `C[x][z] = ⊕_y a[x][y][z]`; `a[x][y][z] ← a[x][y][z] ⊕ C[x−1][z] ⊕ C[x+1][z−1]`. Linear, translation-invariant in z. States whose column parities are all zero form the **column-parity (CP) kernel**, on which θ is the identity. [pcc:unverified]
- **ρ**: per-lane rotation along z by fixed offsets (triangular numbers mod 64; lane (0,0) has offset 0). Linear, translation-invariant.
- **π**: lane transposition `(x,y) → (y, 2x+3y mod 5)`. Linear.
- **χ**: row-wise, `a[x] ← a[x] ⊕ (¬a[x+1] ∧ a[x+2])` on 5-bit rows (320 rows). Algebraic degree 2 forward; χ⁻¹ has degree 3. The only nonlinear step.
- **ι**: XOR of a 64-bit round constant into lane (0,0); the only step that breaks z-translation symmetry and (x,y)-slice symmetry of symmetric states.

Denote λ = π∘ρ∘θ (linear layer).

Primary sources: *The Keccak reference* v3.0 (Bertoni, Daemen, Peeters, Van Assche, 2011, https://keccak.team/files/Keccak-reference-3.0.pdf); FIPS 202 (NIST, Aug 2015, https://doi.org/10.6028/NIST.FIPS.202), which defines Keccak-p[b, n_r] and the SHA-3 family.

### 1.2 Standardized instances and the exact security assumption [E]

Sponge with rate r, capacity c, r+c = 1600, padding pad10*1 after domain-separation suffix bits.

| Instance | Suffix (hex, incl. first pad bit) | r (bits) | c (bits) | d (bits) | FIPS 202 claimed collision / preimage / 2nd-preimage strength (bits) |
|---|---|---|---|---|---|
| SHA3-224 | 0x06 | 1152 | 448 | 224 | 112 / 224 / 224 |
| SHA3-256 | 0x06 | 1088 | 512 | 256 | 128 / 256 / 256 |
| SHA3-384 | 0x06 | 832 | 768 | 384 | 192 / 384 / 384 |
| SHA3-512 | 0x06 | 576 | 1024 | 512 | 256 / 512 / 512 |
| SHAKE128 | 0x1F | 1344 | 256 | variable d | min(d/2,128) / min(d,128) / min(d,128) |
| SHAKE256 | 0x1F | 1088 | 512 | variable d | min(d/2,256) / min(d,256) / min(d,256) |
| cSHAKE128/256 (SP 800-185) | 0x04 when N or S nonempty, else = SHAKE | as SHAKE | as SHAKE | variable | as SHAKE (domain-separated) |
| KMAC128/256, KMACXOF (SP 800-185) | via cSHAKE with N="KMAC" | as SHAKE | 256 / 512 | variable | PRF/MAC strength capped at 128 / 256 (and by key length) |

Sources: FIPS 202 Table 4; NIST SP 800-185 (Dec 2016, https://doi.org/10.6028/NIST.SP.800-185). KMAC absorbs `bytepad(encode_string(K), r)` as the first full block(s), then the message, then `right_encode(L)` (or `right_encode(0)` for KMACXOF). Consequence for cryptanalysis: in KMAC the attacker-controlled message is XORed into the state **after** one full Keccak-p application on the key block, so the "secret" is a 1600-bit pseudorandom state, not a 1600-bit state with a known zero capacity. This differs from the literature's "Keccak-MAC" (`Keccak(K‖M)`, key in the first rate block), and round counts/complexities do not transfer verbatim (see §4).

**Security assumption.** All SHA-3 claims are instances of the "flat sponge claim": Keccak-f[1600] behaves as a random permutation with respect to all attacks of cost below 2^{c/2}; the sponge construction is indifferentiable from a random oracle up to ~N²/2^{c+1} (Bertoni, Daemen, Peeters, Van Assche, *On the Indifferentiability of the Sponge Construction*, EUROCRYPT 2008). There is no reduction from any standard hard problem; security rests on (i) the indifferentiability proof and (ii) absence of structural distinguishers of Keccak-f[1600] exploitable below 2^{c/2}. Keyed modes rely on the keyed-sponge/duplex PRF bounds (Andreeva–Daemen–Mennink–Van Assche FSE 2015; Gaži–Pietrzak–Tessaro CRYPTO 2015; Mennink–Reyhanitabar–Vizár ASIACRYPT 2015; Daemen–Mennink–Van Assche ASIACRYPT 2017 full-state keyed duplex) **[E, exact bound forms verify]**.

### 1.3 Generic baselines [E] (costs in function/permutation evaluations; no precomputation)

- Collision: birthday 2^{d/2}, or inner-state collision 2^{c/2} if smaller (only bites for SHAKE128 with large d).
- Preimage / 2nd preimage: 2^{d}, or the sponge-generic 2^{c/2} meet-in-the-middle (invert f on a target outer part, meet on the c-bit inner state); for all SHA3-d instances c = 2d so both coincide.
- Quantum generic (query/time counts, gate-level overhead excluded): Grover preimage 2^{d/2}; BHT collision 2^{d/3} assuming qRAM; Chailloux–Naya-Plasencia–Schrottenloher (ASIACRYPT 2017) collision 2^{2d/5} time with 2^{d/5} classical memory and no qRAM. NIST PQC categories: SHA3-256 collision = Category 2, SHA3-384 collision = Category 4.

Numerically (collision classical / Grover preimage / BHT / CNS): SHA3-224: 2^{112} / 2^{112} / 2^{74.7} / 2^{89.6}; SHA3-256: 2^{128} / 2^{128} / 2^{85.3} / 2^{102.4}; SHA3-384: 2^{192} / 2^{192} / 2^{128} / 2^{153.6}; SHA3-512: 2^{256} / 2^{256} / 2^{170.7} / 2^{204.8}; SHAKE128 (strength 128): 2^{128} inner-collision cap, Grover 2^{64}.

---

## 2. Structural facts that drive every reduced-round result

### 2.1 χ differential and linear behavior [E; weight distribution derived here, verify against the Keccak reference tables]

For a row input difference b and compatible output difference a, Pr = 2^{−w(b)} with the **compatible outputs forming an affine space of dimension w(b)** (Keccak reference, inherited from Daemen's thesis on χ-type maps). Direct computation on `χ_j = x_j ⊕ (x_{j+1}⊕1)·x_{j+2}`:

- 1 active bit: output difference `e_i ⊕ x_{i+1}·e_{i−1} ⊕ (¬x_{i−1})·e_{i−2}` → 4 outputs, w = 2 (5 such differences).
- 2 active bits, adjacent or not: 3 independent affine conditions → w = 3 (all 10).
- 3 active bits: three consecutive → w = 4 (5); pattern {i, i+1, i+3} → w = 3 (5).
- 4 and 5 active bits: w = 4 (5 + 1).

So the per-row weight distribution over the 31 nonzero input differences is {w=2: 5, w=3: 15, w=4: 11}, giving 317 nonzero DDT entries (incl. (0,0)) **[derived; verify]**. Consequences: (i) trail weight is additive over active rows and lies in {2,3,4} per row; (ii) the round-i χ conditions are **affine in the actual round-i input bits**, so round-0 conditions can be satisfied deterministically by sampling from an affine subspace — this is the basis of connectors/target-difference algorithms and of exact probability validation (Lead L3); (iii) minimum reverse weight w^rev(a) = min over compatible b of w(b) is a per-row table lookup (single-bit output difference has w^rev = 2).

Linear: for a single-bit output mask the compatible input masks are `e_i + span(e_{i+1}, e_{i+2})`, each with correlation ±2^{−1} (correlation weight 2). The Keccak reference states that for a given output mask the compatible input masks form an affine space with equal correlation magnitude **[verify exact statement]**. Linear trails for Keccak-f are much less explored than differential ones in the attack literature; most keyed-mode results use algebraic (cube) rather than linear methods.

### 2.2 θ, kernel, trail terminology [E]

- A difference with an odd column parity in column (x,z) flips all 5 bits of columns (x−1,z) and (x+1,z−1): one isolated active bit outside the kernel becomes 11 active bits ("θ-effect"). Two odd columns at (x,z) and (x+2,z−1) share an affected column, which cancels: 2 bits → 12 bits.
- **Trail** Q = (a_0, b_0, a_1, …, a_r) with b_i = λ(a_i), a_{i+1} compatible with b_i; w(Q) = Σ_{i<r} w(b_i). **Trail core** of an r-round trail = (a_1, …, a_{r−1}) with weight w^rev(a_1) + Σ_{i=1}^{r−1} w(b_i): a lower bound on all trails sharing the core. Kernel structures: **orbital** = two active bits in one column; **vortex** = in-kernel chain surviving ρ∘π over two rounds; "parity-bare" out-of-kernel states are classified by their parity pattern and runs of odd columns.
- Minimal 2-round trail (weight 8): an orbital (two single-bit rows, w=4) whose two bits land after ρ∘π again in a common column (second orbital, w=4). A plausible profile of a weight-32 3-round trail is (4, 4, 24): orbital → orbital → two bits in θ-cancelling columns → 12 active bits in 12 single-bit rows **[X; the repository's trail should be matched against the FSE 2012 trail-core list rather than this reasoning]**.

### 2.3 Symmetries relevant to search [E]

- **z-translation**: θ, ρ, π, χ commute with cyclic shifts along z; only ι breaks it. Trail sets (differences/masks ignore ι) are exactly invariant under Z_64; canonicalize trails by orbit representative (≈64× reduction, less for z-periodic trails). [pcc:unverified]
- **Matryoshka**: a trail in Keccak-f[25·2^ℓ] lifts to Keccak-f[25·2^{ℓ'}], ℓ' > ℓ, by z-periodic repetition with weight multiplied by 2^{ℓ'−ℓ}; z-periodic trails of Keccak-f[1600] are exactly such lifts. Small widths are therefore exact test oracles for tooling but give only upper bounds on minimum weights at width 1600.
- **No x/y symmetry**: ρ offsets and π destroy it; χ is not symmetric under row reversal.
- **Lane complementing** (Keccak implementation overview, §"lane complementing transform") is a *representation* trick: storing selected lanes complemented reduces NOT operations in χ from 5 to 1 per plane. It commutes with XOR differences (so it is irrelevant to differential trails), flips signs of some linear correlations (irrelevant to absolute correlation weight), and changes constants in algebraic models. It is relevant only to (a) implementation-correctness testing of encoders (Lead L2 negative control) and (b) side-channel leakage models, since stored values (hence Hamming-weight leakage) differ (Lead L7).
- **Symmetric-state (internal differential / rotational) structure**: states invariant under z-rotation by 2^k stay invariant under θ, ρ, π, χ and are perturbed only by ι; the slow symmetry breaking by round constants is what "squeeze" collision attacks and rotational distinguishers exploit.

---

## 3. Frontier tables (through my cutoff)

Costs are as stated by the authors in their own units (mostly reduced-round Keccak-f or hash evaluations); memory omitted where the paper does not state it. "Practical" = actual colliding/preimage pair published.

### 3.1 Trail bounds and negative/structural results

| Result | Rounds | Statement | Status | Source |
|---|---|---|---|---|
| Min differential trail weight | 1 / 2 / 3 | 2 / 8 / 32 (3-round minimum proved by exhaustive scan of all 3-round trail cores up to weight 36) | [E] | Keccak reference v3.0 §6 [verify section]; Daemen, Van Assche, *Differential propagation analysis of Keccak*, FSE 2012, LNCS 7549, https://doi.org/10.1007/978-3-642-34047-5_24 |
| 6-round lower bound | 6 | ≥ 74 (from the T=36 scan); improved to ≥ 92 by scanning all 3-round cores up to weight 45 | [E; 92 verify] | Mella, Daemen, Van Assche, *New techniques for trail bounds and application to differential trails in Keccak*, ToSC 2017(1), https://doi.org/10.13154/tosc.v2017.i1.329-357 |
| Best known trails (upper bounds) | 4 / 5 / 6 | 134 / 510 / 1360 | [C; verify in KeccakTools documentation] | KeccakTools, https://github.com/KeccakTeam/KeccakTools |
| Linear trails | 2 / 3 | min 2-round correlation weight 8; 3-round minimum reported in the Keccak reference (I recall 24) | [C; verify] | Keccak reference v3.0 |
| Alignment / superbox reasoning | — | Keccak's weak alignment means bounds must come from bit-level trail scanning, not wide-trail counting; CRYPTO 2021 paper formalizes "box" bounds for Keccak-like permutations | [E] | Bordes, Daemen, Kuijsters, Van Assche, *Thinking outside the superbox*, CRYPTO 2021 |
| Algebraic degree | r | deg ≤ 2^r forward (χ degree 2); inverse ≤ 3^r; improved bound on degree of composed permutations | [E] | Boura, Canteaut, De Cannière, *Higher-order differential properties of Keccak and Luffa*, FSE 2011 |
| Sponge indifferentiability | — | N²/2^{c+1} | [E] | Bertoni et al., EUROCRYPT 2008 |
| Quantum security of sponge | — | collision-resistance / (quantum) indifferentiability results for sponges with random (permutation) oracle | [C; verify scope: random function vs permutation] | Czajkowski, Groot Bruinderink, Hülsing, Schaffner, Unruh, *Post-quantum security of the sponge construction*, PQCrypto 2018; Czajkowski, *Quantum indifferentiability of SHA-3*, ePrint 2021/192 [verify] |

### 3.2 Permutation-level distinguishers (not attacks on SHA-3 as a hash)

| Method | Rounds of Keccak-f[1600] | Cost | Status | Source |
|---|---|---|---|---|
| Zero-sum (degree) | 16 → 20 → 24 (full) | 2^{1590} (24 r.), later 2^{1579}, 2^{1575} | [E for existence; exact exponents verify] | Aumasson, Meier 2009 (NIST hash-forum note); Boura, Canteaut, SAC 2010; Boura, Canteaut, De Cannière, FSE 2011; Duan, Lai, ePrint 2011 [verify id]; Guo, Liu, Song, ASIACRYPT 2016 |
| Unaligned rebound | 8 | 2^{491.47} | [E] | Duc, Guo, Peyrin, Wei, *Unaligned rebound attack: application to Keccak*, FSE 2012 |
| Practical differential distinguishers / near-collisions | 4 (dist.), 3 (near-coll.), 2 (coll.) | practical | [E] | Naya-Plasencia, Röck, Meier, *Practical analysis of reduced-round Keccak*, INDOCRYPT 2011 |
| Internal differential boomerang | 6 practical; 7–8 theoretical [verify] | — | [C] | Jean, Nikolić, *Internal differential boomerangs: practical analysis of the round-reduced Keccak-f permutation*, FSE 2015 |
| Rotational | up to 5 [verify] | — | [C] | Morawiecki, Pieprzyk, Srebrny, *Rotational cryptanalysis of round-reduced Keccak*, FSE 2013 |

These are evidence about the permutation's structure only; all are far above 2^{c/2} for every SHA-3 instance.

### 3.3 Collision attacks (classical unless marked Q)

| Target | Rounds | Cost | Practical? | Method | Status | Source |
|---|---|---|---|---|---|---|
| Keccak-224/256 | 4 | practical | yes (pairs published) | 3-round low-weight trail + 1-round connector (target difference algorithm) | [E] | Dinur, Dunkelman, Shamir, *New attacks on Keccak-224 and Keccak-256*, FSE 2012 |
| Keccak-384/512 | 3 | practical | yes | generalized internal differentials ("squeeze") | [E] | Dinur, Dunkelman, Shamir, *Collision attacks on up to 5 rounds of SHA-3 using generalized internal differentials*, FSE 2013 |
| Keccak-384 / Keccak-256 | 4 / 5 | 2^{147} / 2^{115} | no | internal differentials | [E, numbers verify] | same |
| SHAKE128 (d=256); Keccak[1440,160] | 5 | practical | yes | S-box linearization + 2-round connector | [E] | Qiao, Song, Liu, Guo, *New collision attacks on round-reduced Keccak*, EUROCRYPT 2017 |
| SHA3-224; Keccak[1440,160] 6-round contest instance | 5 / 6 | practical | yes | non-full S-box linearization | [E] | Song, Liao, Guo, *Non-full Sbox linearization: applications to collision attacks on round-reduced Keccak*, CRYPTO 2017 |
| SHA3-256 | 5 | practical | yes | consolidated connector techniques | [E; verify that the actual 5-round SHA3-256 pair is in this JoC version] | Guo, Liao, Liu, Liu, Qiao, Song, *Practical collision attacks against round-reduced SHA-3*, J. Cryptology 33 (2020) |
| SHA3-384 | 4 | practical | yes | 2-round connector + internal structures, SAT-assisted [verify] | [E] | Huang, Ben-Yehuda, Dunkelman, Maximov, *Finding collisions against 4-round SHA3-384 in practical time*, ToSC 2022(3) |
| SHAKE128 | 6 | ≈2^{123.5} | no (below 2^{128} generic only marginally) | SAT-found 3-round cores + 3-round connectors | [C] | Guo, Liu, Song, Tu, *Exploring SAT for cryptanalysis: (quantum) collision attacks against 6-round SHA-3*, ASIACRYPT 2022 |
| SHA3-224 / SHA3-256 (Q) | 6 | quantum collision below the respective quantum generic bounds (exact exponents verify) | no | same, Grover-ized | [C] | same |
| SHA3-512 (4 r.), SHA3-384 (5 r.), SHAKE256 (5 r.) [instances verify] | 4–5 | theoretical, below generic | no | conditional internal differentials | [C] | Zhang, Hou, Liu, *Collision attacks on round-reduced SHA-3 using conditional internal differentials*, EUROCRYPT 2023 |
| SHA-3/SHAKE instances up to 6 rounds (incl., per my recollection, first 5-round SHA3-512 collision attack) | 5–6 | theoretical | no | probabilistic linearization of internal differentials | [C; instances and costs verify] | Zhang, Hou, Liu, *Probabilistic linearization: internal differential collisions in up to 6 rounds of SHA-3*, CRYPTO 2024 |

### 3.4 Preimage attacks (all theoretical except where noted; costs as reported, units vary — see §4)

| Target | Rounds | Cost (approx.) | Method | Status | Source |
|---|---|---|---|---|---|
| Keccak-224/256 | 2 | practical | linear structures (up to 194 free variables over 2 rounds [verify]) | [E] | Guo, Liu, Song, *Linear structures: applications to cryptanalysis of round-reduced Keccak*, ASIACRYPT 2016 |
| Keccak-224 / -256 | 3 | 2^{97} / 2^{192} [verify] | linear structures | [C] | same |
| Keccak-224 / -256 | 4 | 2^{213} / 2^{251} [verify] | linear structures | [C] | same |
| Keccak-224 / -256 | 3 | ≈2^{38} / ≈2^{81} [verify]; 4 r.: 2^{207} / 2^{239} [verify] | allocating approach | [C] | Li, Sun, *Preimage attacks on round-reduced Keccak-224/256 via an allocating approach*, EUROCRYPT 2019 |
| Keccak-224 / -256 | 4 | ≈2^{192} / ≈2^{218} [verify] | improved linearization | [C] | He, Lin, Yu, *Improved preimage attacks on 4-round Keccak-224/256*, ToSC 2021 [issue verify] |
| Keccak-384 / -512 | 4 | ≈2^{378} / ≈2^{506} [verify], later improved by a few bits | non-linear structures; algebraic | [C] | Rajasree, INDOCRYPT 2019; Liu, Isobe, Meier, Yang, *Algebraic attacks on round-reduced Keccak*, ACISP 2021 |
| SHA3-512 / others | 4 | below 2^{512} by a modest margin [verify] | MITM on sponge with MILP-aided partitioning | [C] | Qin, Hua, Dong, Yan, Wang, *Meet-in-the-middle preimage attacks on sponge-based hashing*, EUROCRYPT 2023 |
| Crunchy contest preimages (c=160, small widths) | 3 solved; 4-round status | — | various | [C; check contest page] | https://keccak.team/crunchy_contest.html |
| Keccak with 1024-bit rate [instance verify] | 4 | theoretical | rotational | [C] | Morawiecki, Pieprzyk, Srebrny, FSE 2013 |

No preimage attack reaches 5 rounds of any FIPS 202 instance to my knowledge; all 4-round results are theoretical and several are within 2^{10}–2^{20} of generic.

### 3.5 Keyed modes (key recovery; chosen-plaintext/nonce assumptions)

| Target | Rounds | Cost | Method | Status | Source |
|---|---|---|---|---|---|
| Keccak-MAC (various c) | 5 practical; 6 ≈2^{66}; Keyak 7 [verify] | — | cube / cube-attack-like (divide-and-conquer on key) | [E/C] | Dinur, Morawiecki, Pieprzyk, Srebrny, Straus, *Cube attacks and cube-attack-like cryptanalysis on the round-reduced Keccak sponge function*, EUROCRYPT 2015 |
| Keccak-MAC-128 7 r. (≈2^{72}), -384 6 r., -512 5 r., Keyak 8 r. [verify] | 5–8 | — | conditional cube (bit-condition-controlled degree) | [C] | Huang, Wang, Xu, Wang, Wang, *Conditional cube attack on reduced-round Keccak sponge function*, EUROCRYPT 2017 |
| Keccak-MAC-512 / -384, Ketje | 6–7 | — | MILP-chosen conditional cube variables | [C] | Li, Bi, Dong, Wang, *Improved conditional cube attacks on Keccak keyed modes with MILP method*, ASIACRYPT 2017 |
| Keccak-MAC-512 7 r.; **KMAC128/256** (first analysis; up to 7 rounds [verify exact]) | 7 | ≈2^{111} for MAC-512 [verify] | new MILP model | [C] | Song, Guo, Shi, Ling, *New MILP modeling: improved conditional cube attacks on Keccak-based constructions*, ASIACRYPT 2018 |
| Keccak keyed modes | 7–8 | — | MILP-aided cube-attack-like | [C] | Bi, Dong, Li, Zong, Wang, DCC 2019 |
| Ketje Sr | reduced init | — | cube-like | [C] | Dong, Li, Wang, Qin, ToSC 2017 |

Full-state Keyak/Ketje are 12-round; TurboSHAKE/KangarooTwelve use 12-round Keccak-p[1600,12] (Bertoni et al., ACNS 2018; TurboSHAKE ePrint 2023/342 [verify]). Best keyed attacks (≤ 8–9 rounds under favorable models) leave those a ≥3-round margin; SHA-3's 24 rounds leave ≥15.

### 3.6 Implementation, side-channel, fault

| Class | Result | Status | Source |
|---|---|---|---|
| Software bug | XKCP sponge absorb integer overflow → buffer overflow (CVE-2022-37454), affected downstream SHA-3 implementations (Python, PHP, …) | [E] | Mouha, 2022 (CVE-2022-37454; XKCP commit) |
| DPA on keyed Keccak | first-round θ (column parity) and χ leak key-dependent intermediates; works for any key length | [E] | Taha, Schaumont, *Side-channel analysis of MAC-Keccak*, HOST 2013; *Differential power analysis of MAC-Keccak at any key-length*, IWSEC 2013 |
| Single-trace SCA | belief-propagation (SASCA) on Keccak recovers inputs from one trace in PQ-signature seed-expansion contexts | [E] | Kannwischer, Pessl, Primas, *Single-trace attacks on Keccak*, TCHES 2020(3) |
| Countermeasures | 3-share TI for χ; uniform sharing via "changing of the guards"; DOM; low-latency TI | [E] | Bertoni et al. 2010 (SHA-3 conf.); Bertoni et al., CARDIS 2013; Daemen, *Changing of the guards*, CHES 2017; Gross, Schaffenrath, Mangard, DSD 2017; Arribas, Bilgin, Petrides, Nikova, Rijmen, *Rhythmic Keccak*, TCHES 2018 |
| Fault attacks | DFA on SHA-3 (single-bit faults in late rounds), AFA (SAT-based) with relaxed fault models; statistical fault attacks on Keccak-based AEAD | [E] | Bagheri, Ghaedi, Sanadhya, INDOCRYPT 2015; Luo, Fei, Luo, Ding, Kaeli, FDTC 2016; Luo, Fei, Kaeli, *Algebraic fault analysis of SHA-3*, DATE 2017 (journal version TIFS 2018 [verify]); Dobraunig, Eichlseder, Korak, Lomné, Mendel, ASIACRYPT 2016 |
| Timing | Keccak has no data-dependent table lookups or branches; constant-time by construction in straightforward implementations | [E] | Keccak implementation overview |

### 3.7 Quantum (beyond §1.3 generic bounds)

| Result | Status | Source |
|---|---|---|
| Grover preimage cost model for SHA3-256 ≈ 2^{166} surface-code-cycle-equivalents (similar to SHA-256) [verify exponent] | [C] | Amy, Di Matteo, Gheorghiu, Mosca, Parent, Schanck, *Estimating the cost of generic quantum pre-image attacks on SHA-2 and SHA-3*, SAC 2016 |
| Quantum circuit optimizations for Keccak-f (T-depth / qubit count trade-offs) | [C] | several 2022–2024 papers (e.g., by Jang/Seo et al. and others) [verify titles] |
| 6-round SHA3-224/256 quantum collision attacks | [C] | Guo, Liu, Song, Tu, ASIACRYPT 2022 (see §3.3) |

No dedicated quantum attack beats Grover/BHT/CNS on full-round SHA-3; the reduced-round quantum collision results are 6-round only. [pcc:unverified]

---

## 4. Consensus, disagreements, misleading comparisons

**What is actually broken:** nothing standardized. Full 24-round SHA3-224/256/384/512, SHAKE128/256, cSHAKE, KMAC have no attack below their FIPS 202 / SP 800-185 claims. [E] [pcc:unverified]

**Reduced-round reality:**
- Collisions: practical up to 5 rounds for SHA3-224/256/SHAKE128, 4 rounds for SHA3-384, 3 rounds for SHA3-512 (plus theoretical 4–6-round internal-differential results); the single 6-round SHAKE128 classical result (≈2^{123.5}) is only ~2^{4.5} below generic. [E/C]
- Preimages: ≤ 4 rounds, all theoretical, mostly near-generic. [E/C]
- Keyed key recovery: ≤ 7 rounds of Keccak-MAC/KMAC-like modes, ≤ 8–9 for full-state keyed duplex variants under favorable nonce/control assumptions. [C]
- Permutation distinguishers: full 24 rounds (zero-sum), but with costs ≈2^{1575}, structurally irrelevant to the sponge claims. [E]

**Open questions (genuinely unresolved):**
1. Tight lower bounds for 4- and 5-round differential trails (only the 6-round ≥ 92 and the scan-derived facts are known; best known 4-round weight 134 vs. a much lower proven bound). [E]
2. Whether differential *probability* (clustering of trails) materially exceeds 2^{−w} for the lightest 3–4-round trails of Keccak-f[1600]; the standard assumption is "no significant clustering" but it is empirically underexplored at width 1600 (Lead L3). [X]
3. Linear/differential-linear cryptanalysis of keyed Keccak is thin; it is unknown whether linear hulls over 4–6 rounds could rival cube attacks for KMAC. [X]
4. KMAC-specific analysis under the SP 800-185 key placement is scarce; most "KMAC" numbers come from one paper's model. [C]

**Misleading comparisons commonly repeated:** [pcc:unverified]
- "6 rounds of SHA-3 broken": the 6-round results concern SHAKE128 (c=256, huge rate ⇒ freedom for connectors) or quantum settings; SHA3-512 at 6 rounds is untouched. Round counts across instances with different c are not comparable.
- Zero-sum "full-round distinguisher" vs hash attacks: 2^{1575} > 2^{c/2}; not a weakness of SHA-3. Comparing it with collision costs mixes incomparable objects.
- Trail weight vs attack cost: a 3-round trail of weight 32 does not give a 2^{−32} 3-round collision cost; collision attacks pay the trail only for the rounds not covered by connectors and must pay connector construction (linearization DoF accounting). Conversely, lower bounds on trail weight bound only single-trail probability.
- Preimage "complexities" quoted in different units (Keccak-f evaluations vs linear-system solves vs bit operations); several 4-round numbers within 2^{10} of generic become ≥ generic under uniform accounting. Always restate in reduced-round-permutation evaluations with the verification cost included.
- Keccak-MAC ≠ KMAC: key placement, bytepad, and the extra `right_encode(L)` change the degrees of freedom and the first attackable round.
- Quantum collision costs stated in quantum evaluations with implicit qRAM vs classical costs; CNS vs BHT baselines differ by 2^{d/15}.

---

## 5. Tooling, reproducible artifacts, and gaps

**Existing:**
- KeccakTools (C++, Keccak team): trail representation, χ DDT/LAT, in-kernel vortex/orbital generation, 3-round trail-core scanning (the FSE 2012 / ToSC 2017 scans), trail weight/verification utilities. Reference artifact for the 2/8/32 facts. Maintenance status: low [verify last commit].
- XKCP (C): reference and optimized Keccak-p, sponge, cSHAKE/KMAC; the canonical implementation oracle (post-CVE-2022-37454 versions).
- Rust: `sha3`/`keccak` (RustCrypto), `tiny-keccak` — implementations only; no Rust trail or cube tooling to my knowledge.
- Attack code: the 2017–2022 collision papers released some trails/connector descriptions; SAT models of Guo–Liu–Song–Tu 2022 and MILP models for conditional cubes are, to my knowledge, not consistently published as runnable artifacts [verify GitHub].
- Solvers suitable for this lane: CryptoMiniSat (native XOR, Gauss–Jordan — ideal for θ), CaDiCaL/Kissat (DRAT/LRAT proofs for certified UNSAT; CaDiCaL incremental), OR-Tools CP-SAT (table constraints, Bool-XOR, LNS for optimization), RC2/EvalMaxSAT (core-guided MaxSAT giving anytime lower bounds), RoundingSat (native pseudo-Boolean), BreakID (symmetry breaking), ApproxMC/GANAK (model counting), drat-trim/cake_lpr (proof checking).

**Gaps:** (i) no independently maintained, test-covered re-derivation of the 3-round scan outside KeccakTools; (ii) no published machine-checkable certificates (UNSAT proofs) for any Keccak trail bound; (iii) no uniform cost accounting harness that re-executes reduced-round attacks and reports evaluations/memory/success rate; (iv) no Rust-native χ-DDT/kernel/trail library with exhaustive small-width oracles; (v) KMAC-exact keyed models (bytepad, suffix 0x04, right_encode) are not used by most keyed-mode papers.

**Repository baseline inspection checklist (unverified internal claim: 2-round min 8 reproduced; 3-round weight-32 trail found)** [pcc:unverified]:
1. Weight definition: confirm w(Q) = Σ over χ layers of Σ_rows w_row with w_row ∈ {2,3,4} from the exact DDT (distribution {5,15,11}); confirm θ/ι contribute nothing; confirm a 2-round trail counts exactly two χ layers.
2. Distinguish trail vs trail core: "weight 32" must be a full 3-round trail (a_0 → a_3) with all three b_i → a_{i+1} compatibilities checked row-by-row, or a core with w^rev(a_1) computed from the exact reverse-weight table.
3. Canonicalize under z-rotation and compare against the FSE 2012 list of 3-round trail cores of weight ≤ 36 (number of weight-32 cores up to translation [verify]); check whether the trail is z-periodic (a Matryoshka lift) and whether its profile is (4,4,24).
4. Validate probability: with round-0 conditions enforced by affine sampling, run ≈2^{30} pairs expecting ≈2^{30−28} = 4 successes for the remaining weight 28 — or 2^{36} unconstrained pairs expecting ≈16; report confidence interval.
5. Check the "2-round minimum 8" was established by exhaustive canonical enumeration (orbital → orbital via ρ∘π mapping) and not by a bounded heuristic search that happened to find 8.

---

## 6. Research leads

All cost models assume a modern x86-64 core (~3 GHz), a Rust bitsliced Keccak-p[1600] reduced-round evaluator at ≈40 cycles/round, and solvers run single-threaded unless stated. All assessments are [pcc:unverified] and [N] unless a prior-art boundary note says otherwise.

### L1 — Orbit-canonical exhaustive 3-round trail-core scan with small-width exact oracles

- **Mechanism / stage replaced:** replaces the repository's heuristic trail search with a structured enumeration: (a) in-kernel 2-round structures via orbitals/vortices (z-canonical), (b) out-of-kernel states via parity patterns (runs of odd columns and affected columns), (c) extension by one round forward/backward with w^rev, pruned by the target weight T. Enumeration is over Z_64-orbit representatives (fix the lexicographically smallest rotation using a lane-ordered bit string).
- **Prior-art boundary:** this is a re-implementation of the Daemen–Van Assche FSE 2012 / Mella et al. 2017 methodology (and KeccakTools). Novelty is limited to: Rust, test-oracle validation at widths 200/400 by brute force over bounded-weight structures, and a replayable certificate format. No new bound is claimed.
- **Hypothesis H1:** the Rust scan with T = 36 reproduces exactly the set (up to z-translation) and count of 3-round trail cores of weight ≤ 36 reported in FSE 2012, with minimum 32, in ≤ 48 core-hours.
- **Cost model:** setup: χ DDT/w^rev tables (2^{10} evaluations, negligible); orbital/vortex generation for weight ≤ T: estimated 10^8–10^10 node expansions at ~100 ns each ⇒ 0.3–30 core-hours; out-of-kernel parity-pattern enumeration up to T: comparable [X; KeccakTools timing for T=36/45 to verify]. Online: none. Verification: each produced core re-checked by an independent naive checker (bit-level θ, ρ, π, DDT) — O(#cores).
- **Smallest discriminating experiment:** Keccak-f[200] (z=8): enumerate all 2-round trails of weight ≤ 12 and 3-round trail cores up to the width-200 minimum + 4 by (i) the structured generator and (ii) a brute-force generator over all states with ≤ 6 active rows; sets must coincide.
- **Baseline / controls:** baseline = KeccakTools output on the same width and T. Positive control: the weight-8 2-round orbital trails at width 1600 (count must match). Negative control: generator run with θ replaced by identity must produce *only* in-kernel cores (any out-of-kernel core = bug).
- **Support gate:** exact set equality at widths 200 and 400 for all T up to minimum+4; at width 1600, count of weight-32 cores equals the published count [verify] and minimum = 32.
- **Kill criterion:** any missing core relative to KeccakTools at width 200/400 not attributable to a documented KeccakTools bug; or runtime > 20× KeccakTools after one engineer-month.
- **Resource limit:** 1 engineer-month, 500 core-hours.
- **Certificate:** `trails.jsonl` with (a_i) as 25×64-bit lanes, per-round weight vector, canonical rotation index, SHA-256 of the file; a 200-line standalone checker in Rust that recomputes compatibility and weights.
- **Proof/formalization obligations:** proof that the canonicalization is a bijection on orbits; proof that the generator is complete up to T (completeness lemmas of FSE 2012 §4–5 restated for the implementation); property tests of λ against XKCP.

### L2 — Certified SAT/MaxSAT/CP models of Keccak-f trails (χ DDT with exact weights, θ via parity variables), with checked UNSAT proofs for lower bounds

- **Mechanism / stage replaced:** replaces structured enumeration (L1) by declarative models to (i) find minimum-weight r-round trails/trail cores and (ii) *certify* lower bounds ("no 3-round trail of weight ≤ 31") with DRAT/LRAT proofs checked by a verified checker. Also provides the connector-aware search used in collision work. [pcc:unverified]
- **Encoding (per round):** variables: a_i (1600), column parities p (320), θ output (1600; ρ, π are variable renamings), χ output a_{i+1} (1600), per-row weight indicators u1 (active), u2 (w≥3), u3 (w≥4) (960). χ: per row, a minimized CNF of the 13-variable relation {(b_row, a_row, u1,u2,u3) valid}, obtained by Espresso/QM from the 317-entry DDT; estimated 60–120 clauses/row ⇒ 20–40k clauses/round [X; measure]. θ as CNF: parity XOR-5 via Tseitin (≈16 clauses, 3 aux per column ⇒ ≈5k) and XOR-3 per bit (8 clauses ⇒ ≈13k); or as 1,920 native XOR constraints in CryptoMiniSat with no auxiliaries. Round total ≈ 40–55k clauses, ≈6k variables; 3 rounds ≈ 150k clauses. Weight bound Σ(2u1+u2+u3) ≤ W: totalizer over ≈3,840 literals (≈50k clauses) or sequential counter (≈ n·W ≈ 120k at W=31); for trail cores add the w^rev table on a_1. Symmetry breaking: sound partial predicate "some active bit of a_1 lies in slice z=0" (320-literal clause) — every nonzero a_1 has a rotation satisfying it; stronger lex-leader constraints (63 comparators × ~5k clauses) only if needed; alternatively BreakID on the ι-free CNF, which should detect the Z_64 generator automatically (test).
- **Solver-specific advantages:** CryptoMiniSat — Gauss–Jordan on XORs makes θ propagation exact and cheap (parity reasoning is exactly what the kernel structure needs); CaDiCaL/Kissat — produce DRAT/LRAT proofs for UNSAT at W ≤ 31 (CryptoMiniSat's XOR reasoning is not DRAT-certifiable, so run CMS for SAT/finding and Kissat for certified UNSAT); CP-SAT — `AddAllowedAssignments` on (b_row,a_row,weight) tables (317 tuples) with compact-table propagation plus native linear objective and LNS, strong for "find weight-32 fast", and it reports a proven optimum (but no external certificate); MaxSAT (RC2) — soft unit clauses ¬u1 (weight 2), ¬u2, ¬u3 (weight 1) give core-guided *anytime lower bounds*, directly useful for the open 4-round bound; RoundingSat — native PB cutting planes handle the weighted sum without totalizer blow-up and its proofs are checkable with VeriPB.
- **Prior-art boundary:** SAT models for Keccak trails exist (Guo–Liu–Song–Tu 2022; earlier MILP/SAT work for connectors; generic S-box CNF minimization by Sun–Wang–Wang ToSC 2021 and Boura–Coggia ToSC 2020). Novel elements: certified UNSAT lower bounds with a verified checker, head-to-head encoding comparison (CNF-XOR vs CNF vs CP vs PB vs MaxSAT) on identical instances, and the lane-complementing representation as a negative control (the differential model must be invariant under complementing any lane set).
- **Hypothesis H2:** (a) CMS finds a weight-32 3-round trail in ≤ 1 CPU-hour; (b) Kissat proves W ≤ 31 UNSAT for 3 rounds in ≤ 72 CPU-hours with an LRAT proof ≤ 200 GB that cake_lpr checks; (c) RC2 yields a certified 4-round lower bound ≥ 48 within 1 CPU-week [X; ambitious].
- **Cost model:** encoding generation < 1 s; CNF size as above; proof checking O(proof size). Memory: Kissat ≤ 32 GB; proof storage up to 1 TB.
- **Smallest discriminating experiment:** width 200: compute the 2-round and 3-round minima by SAT and compare with L1 brute force; then width 1600, 2 rounds: SAT must find weight 8 and prove ≤ 7 UNSAT in minutes (expected easy: the only weight-6/7 candidates are single rows per round, impossible given θ-effect).
- **Baseline / controls:** baseline = KeccakTools/L1 results. Positive control: inject a known weight-32 trail as assumptions ⇒ SAT instantly. Negative control: same model with ι added as *difference* constants (should change nothing) and with lanes complemented (should change nothing); a model with the row-reversed χ must give different trail sets at width 200 (detects accidental symmetric encodings).
- **Support gate:** H2(a)+(b) achieved with checked proof.
- **Kill criterion:** 3-round W ≤ 31 UNSAT not proven within 400 CPU-hours by any solver, or proof too large to check — then downgrade L2 to "SAT for finding only" and rely on L1 for bounds.
- **Resource limit:** 1,000 CPU-hours, 1 TB disk, 1.5 engineer-months.
- **Certificate:** DIMACS + solver logs + LRAT proof + cake_lpr verdict + the encoder's unit tests (row CNF exhaustively checked against the DDT for all 2^{13} assignments; θ encoding checked against XKCP on 10^6 random states).
- **Proof obligations:** soundness/completeness of the row CNF (exhaustive), correctness of the θ/ρ/π wiring (random differential testing), soundness of symmetry-breaking predicate (lemma), and the statement that the CNF bound implies the trail bound (weight additivity).

### L3 — Exact trail probability vs weight (independence and clustering) at widths 200/400/1600

- **Mechanism / stage replaced:** replaces "probability = 2^{−w}" with measured or exactly counted probabilities. Round-0 conditions are affine in the input and are satisfied by construction (affine subspace sampling), so the residual probability isolates rounds 1..r−1. Exact counting via #SAT (GANAK/ApproxMC) at width 200 on the model from L2 with the difference fixed; sampling at width 1600.
- **Prior-art boundary:** the Keccak reference discusses weight-vs-probability and clustering qualitatively; Daemen–Van Assche 2012 report cluster scans at small widths [verify]. A systematic empirical validation of the published lightest 3-round 1600-bit trails, and #SAT exact counts at width 200, are to my knowledge not published.
- **Hypothesis H3:** for every 3-round trail core of weight ≤ 36 at width 1600, the measured probability of the full trail, conditioned on round-0 satisfaction, equals 2^{−(w−w(b_0))} within 3σ; and the *differential* (sum over trails with the same (a_0, a_3)) exceeds the single-trail probability by < 2× for all of them.
- **Cost model:** per core: 2^{w−w(b_0)+6} pair evaluations of 3 rounds ≈ 2^{34}·2·120 cycles ≈ 2^{41.9} cycles ≈ 25 CPU-min for residual weight 28; across ≈ 100 cores [count verify] ≈ 2 CPU-days. #SAT at width 200 for 2-round trails: minutes each.
- **Smallest discriminating experiment:** the weight-8 2-round trail at width 1600: 2^{20} constrained pairs must give exactly 2^{16}·(1 ± 0.01) successes; then one deliberately dependent case (two active bits in one row, w=3) to show the measurement distinguishes dependency structures.
- **Baseline / controls:** baseline = 2^{−w}. Positive control above; negative control: an incompatible a_3 (zero successes).
- **Support gate:** all cores within 3σ; any core deviating by > 2× is a genuine finding (report, not a failure).
- **Kill criterion:** none in the usual sense — any outcome is informative; abort only if the evaluator fails equivalence tests against XKCP.
- **Resource limit:** 100 CPU-hours.
- **Certificate:** seeds, counts, Wilson confidence intervals, and #SAT witnesses; replay by a 50-line Rust harness.
- **Proof obligations:** lemma that round-0 conditions are affine (from §2.1) and that the affine sampler is uniform on the solution subspace.

### L4 — Internal-differential (symmetric-state) replay: 3-round SHA3-512 collision and squeeze statistics under ι

- **Mechanism:** enumerate states invariant under z-rotation by 2^k (k=4,5), compute exact per-round "internal difference" transition weights (χ on symmetric rows, ι as the sole perturbation), and reproduce the practical 3-round Keccak-512 collision of DDS FSE 2013 end-to-end in Rust; extend measurements to the conditional/probabilistic-linearization variants (Zhang–Hou–Liu 2023/2024) at the 4-round level without claiming new attacks.
- **Prior-art boundary:** pure replay plus measurement; novelty only in independent replication and cost accounting.
- **Hypothesis H4:** the 3-round SHA3-512 collision is reproducible in ≤ 4 CPU-hours with the paper's symmetry period, and the measured probability that a 2^{32}-periodic state remains "almost symmetric" (Hamming distance ≤ t from its rotation) after 2 rounds matches the paper's squeeze model within 2×.
- **Cost model:** symmetric-state sampling: 2^{32} evaluations ≈ 2^{32}·120 cycles ≈ 3 CPU-min; collision search as in the paper (reported practical [E]) — estimate ≤ 4 CPU-hours [X].
- **Smallest discriminating experiment:** 1-round internal differential transition counts vs exact formula on 2^{16} samples.
- **Controls:** positive: ι removed ⇒ symmetry preserved exactly (probability 1). Negative: random non-symmetric starting states ⇒ no squeeze.
- **Support gate / kill:** collision found within 10× the reported effort; kill if > 100 CPU-hours without a collision (then re-derive the attack's conditions).
- **Resource limit:** 200 CPU-hours, 3 engineer-weeks.
- **Certificate:** the colliding message pair with 3-round SHA3-512 digests computed by XKCP.
- **Proof obligations:** none beyond test equivalence.

### L5 — Linear-structure preimage replay with exact degrees-of-freedom accounting (2–3 rounds, SHA3-224/256, SHAKE128)

- **Mechanism:** implement linear structures (Guo–Liu–Song 2016) as explicit affine subspaces of the rate on which 1–2 rounds (θ, χ) stay linear, derive the linear system from digest bits, and measure solving cost in uniform units (Keccak-p evaluations plus Gaussian elimination operations converted via measured cycle counts).
- **Prior-art boundary:** replay; the new element is unit-uniform cost reporting and empirical success probability of the linearization constraints.
- **Hypothesis H5:** 2-round SHA3-256 preimages are found with ≤ 2^{35} uniform-unit work; the DoF bound (reported up to 194 free variables for 2 rounds [verify]) is confirmed by rank computation; the 3-round variant's reported 2^{97}/2^{192} figures decompose into (#systems × cost/system) that, under uniform accounting, change by ≤ 2^{3}.
- **Cost model:** rank computations over GF(2) on ≤ 1600×1600 matrices: ~1 ms each in Rust bitset arithmetic; 2-round experiment ≤ 10 CPU-hours.
- **Smallest discriminating experiment:** 1-round preimage of SHA3-256 (trivial, exact), then 2-round SHA3-224.
- **Controls:** positive: XKCP recomputation of each preimage; negative: structure with one bit outside the subspace must break linearity (detected by rank drop).
- **Support gate / kill:** 2-round preimages found; kill if DoF count differs from the paper by > 8 after reconciliation.
- **Resource limit:** 50 CPU-hours, 3 engineer-weeks.
- **Certificate:** preimages + the affine subspace basis + rank logs.
- **Proof obligations:** lemma that χ restricted to the chosen subspace is affine (check all 32 row patterns).

### L6 — KMAC-exact conditional cube evaluation (SP 800-185 key placement) on 4–6 rounds

- **Mechanism:** build the keyed model exactly as SP 800-185 prescribes (bytepad(encode_string(K)) block, permutation, then message block with cube variables; suffix 0x04; right_encode(L) in the last block), select conditional cube variables by MILP/CP-SAT over the first two rounds, and run key(-state)-recovery on 4, 5, then 6 rounds, measuring cube dimension, number of conditions, and total queries. [pcc:unverified]
- **Prior-art boundary:** Song–Guo–Shi–Ling 2018 analyzed KMAC [exact model verify]; most other keyed results assume Keccak-MAC placement. Novelty: a faithful-encoding harness and a direct test of whether KMAC's post-permutation secret state changes attainable rounds or cube sizes.
- **Hypothesis H6:** with the faithful encoding, 5-round KMAC128 state recovery succeeds with the same cube dimension as the corresponding Keccak-MAC-128 attack (≤ 2× queries); 6-round requires ≥ 2^{40} queries.
- **Cost model:** MILP variable selection: minutes (Gurobi) / CP-SAT ≤ 1 hour; 5-round attack: 2^{cube dim + log #conditions} queries ≈ 2^{36}–2^{40} Keccak-p[5 rounds] evaluations ≈ 2^{47} cycles ≈ 12 CPU-hours.
- **Smallest discriminating experiment:** 3-round KMAC128 recovery of the 1600-bit secret state via cubes of dimension 16 (minutes).
- **Controls:** positive: Keccak-MAC placement reproduces published 5-round numbers; negative: cubes violating a bit condition must produce nonzero superpolys at the predicted rate.
- **Support gate / kill:** 5-round success; kill if no valid conditional cube of dimension ≥ 32 exists for 5 rounds under the faithful encoding after 100 solver-hours (that itself is a reportable negative).
- **Resource limit:** 300 CPU-hours.
- **Certificate:** cube index sets, conditions, recovered state, and XKCP-verified KMAC tags.
- **Proof obligations:** degree argument for the chosen variables (one-round non-multiplication) checked symbolically over 2 rounds.

### L7 — Simulated single-trace SASCA on χ for SHAKE seed expansion: standard vs lane-complemented representation

- **Mechanism:** Hamming-weight (and optionally HD) leakage simulation on 64-bit lanes for a Keccak-p software model; factor-graph belief propagation over θ/χ (as in Kannwischer–Pessl–Primas 2020) to recover the absorbed secret seed from one trace; compare success rate vs SNR for the straightforward representation and for the lane-complemented representation, since complementing changes the stored values and hence the leakage of each lane.
- **Prior-art boundary:** SASCA on Keccak is established [E]; the effect of the lane-complementing representation on single-trace attacks is, to my knowledge, unstudied.
- **Hypothesis H7:** under HW leakage with equal SNR, success rate differs by ≤ 5% between representations (complementing is a bijection on each lane and HW(¬x) = 64 − HW(x), so information content is identical); any larger gap indicates a modelling artifact.
- **Cost model:** BP over ≈ 10^4 variable nodes per round, 3 rounds, 50 iterations: seconds per trace; 10^3 traces × 10 SNR levels ≈ 10 CPU-hours.
- **Smallest discriminating experiment:** noiseless HW leakage must yield full recovery in both representations (sanity); then SNR sweep.
- **Controls:** positive: noiseless; negative: leakage from a wrong (random) intermediate ⇒ chance-level.
- **Support/kill:** support = curves overlap; kill = none (any gap is a result requiring explanation).
- **Resource limit:** 20 CPU-hours.
- **Certificate:** seeds, leakage model parameters, success-rate tables.
- **Proof obligations:** none; document factor-graph structure.

### L8 — SAT-based algebraic fault analysis replay (single-bit faults in rounds 22–23) with proof-backed fault-count lower bounds

- **Mechanism:** model Keccak-p rounds 22–24 in CNF (from L2's encoder), inject faults as unknown single-bit flips at round-22/23 input, add correct/faulty digests, and solve for the pre-fault state; count faults needed for SHA3-224 vs SHA3-512 (the latter leaks fewer output bits). [pcc:unverified]
- **Prior-art boundary:** Luo–Fei–Kaeli AFA [E]; novelty is uniform re-measurement and using MaxSAT/model counting to bound the remaining entropy after k faults.
- **Hypothesis H8:** SHA3-512 state recovery needs ≤ 1.3× the number of faults reported in the AFA paper [exact numbers verify]; model counting shows residual entropy ≤ 8 bits after that count.
- **Cost model:** CNF ≈ 100k clauses; SAT solves ≤ minutes each; 100 fault sets ≈ 10 CPU-hours.
- **Smallest discriminating experiment:** fault at round 23 input, SHA3-224: should recover with a handful of faults.
- **Controls:** positive: full-state known ⇒ SAT in seconds; negative: faults at round 20 ⇒ no recovery (degree too high).
- **Support/kill:** reproduce published counts within 1.3×; kill if solver time > 1 hour/instance at round 22.
- **Resource limit:** 50 CPU-hours.
- **Certificate:** fault positions, digests, recovered states, solver logs.
- **Proof obligations:** correctness of the χ⁻¹ encoding (degree-3) for backward reasoning.

*(Why no separate quantum lead:* the quantum frontier in this lane is generic-bound resource estimation and Grover-ization of the 6-round collision; neither admits a cheap discriminating experiment that would change priorities, so quantum work is folded into the cost-accounting of L2/L3 outputs rather than a stand-alone lead.)

---

## 7. Prioritized next-action table [pcc:unverified]

| Priority | Action | Depends on | Effort | Decision it informs |
|---|---|---|---|---|
| 1 | Run the §5 baseline checklist on the repository's 2-round/3-round claims; canonicalize and compare with FSE 2012 cores | — | 2 days | Whether internal baseline is trustworthy |
| 2 | Build the Rust core library: χ DDT/LAT/w^rev tables ({5,15,11} distribution test), λ, kernel predicate, z-canonicalization, XKCP equivalence tests | — | 1 week | Everything below |
| 3 | L2 encoder + width-200 SAT/CP/MaxSAT cross-check against L1 brute force | 2 | 2 weeks | Choice of solver stack; certified-bounds feasibility |
| 4 | L3 probability validation of the repo's weight-32 trail and of the weight-8 trails | 2 | 3 days | Whether weight ⇒ probability holds for the baseline |
| 5 | L1 structured scan at width 1600 to T=36 | 2 | 4 weeks | Independent confirmation of the 3-round minimum |
| 6 | L2 certified UNSAT for 3 rounds, W ≤ 31; then MaxSAT 4-round lower bound | 3 | 4–8 weeks | First machine-checked Keccak trail bound |
| 7 | L4, L5 replays (collision / preimage) | 2 | 3 weeks each | Uniform cost-unit tables for §3 |
| 8 | L6 KMAC-faithful cube harness | 2 | 4 weeks | KMAC-specific margin statement |
| 9 | L7, L8 implementation-attack simulations | 2, 3 | 2 weeks each | Side-channel/fault guidance for Keccak users in PQC stacks |

---

## 8. Post-cutoff verification required (2025-H2 through 2026-12)

Exact queries to run and primary sources to read:

1. IACR ePrint full-text search: `"Keccak" OR "SHA-3" OR "SHAKE" OR "KMAC" OR "TurboSHAKE"` restricted to 2025–2026; focus on titles containing "collision", "preimage", "conditional cube", "internal differential", "linearization", "trail", "SAT", "MILP", "quantum". [pcc:unverified]
2. ToSC volumes 2025(1–4) and 2026(1–4) tables of contents (https://tosc.iacr.org) for Keccak/SHA-3 papers; CRYPTO 2025/2026, EUROCRYPT 2025/2026, ASIACRYPT 2025/2026, CHES/TCHES 2025–2026 accepted-paper lists.
3. Keccak team "Crunchy Crypto Collision and Pre-image Contest" page (https://keccak.team/crunchy_contest.html): newly solved instances, especially 4-round preimages and 7-round collisions.
4. KeccakTools and XKCP GitHub (https://github.com/KeccakTeam/): releases, bug fixes, any new trail-bound announcements; XKCP security advisories.
5. CVE/NVD search: `XKCP`, `Keccak`, `sha3` (2025–2026); RustSec advisories for `sha3`, `keccak`, `tiny-keccak`.
6. NIST: any revision of FIPS 202 or SP 800-185 (https://csrc.nist.gov/publications), NIST IR documents on SHA-3 derived functions, and NIST PQC FIPS 203/204/205 errata touching SHAKE usage.
7. CFRG/IRTF: status of KangarooTwelve/TurboSHAKE Internet-Draft (`draft-irtf-cfrg-kangarootwelve`) — RFC number if published, and any security considerations text referencing new reduced-round attacks.
8. Follow-ups to Zhang–Hou–Liu (EUROCRYPT 2023, CRYPTO 2024) and Guo–Liu–Song–Tu (ASIACRYPT 2022): check whether any 6-round SHA3-256 classical collision or 5-round preimage has appeared.
9. Certified-bound work: search `"LRAT" OR "DRAT" OR "VeriPB"` with `"Keccak"` to see if anyone has published machine-checked trail bounds (affects L2 novelty claim).
10. Quantum: new resource estimates for Grover on SHA-3/SHAKE (search `"Keccak" "quantum circuit" 2025 2026`), and any qRAM-free collision improvements over CNS.

---

## 9. Sources checked (from memory; no browsing performed)

Confidence: **H** = high (core facts used in §1–2), **M** = medium (venue/year likely right, numbers approximate), **L** = low (flagged [verify] in text).

- NIST FIPS 202 (2015) — H. NIST SP 800-185 (2016) — H.
- Bertoni, Daemen, Peeters, Van Assche: *The Keccak reference* v3.0 (2011) — H for structure, M for the linear-trail minimum; *On the indifferentiability of the sponge construction*, EUROCRYPT 2008 — H; *Keccak implementation overview* (lane complementing) — H.
- Daemen, Van Assche, *Differential propagation analysis of Keccak*, FSE 2012 — H (3-round min 32; T=36 scan; 6-round ≥ 74).
- Mella, Daemen, Van Assche, ToSC 2017(1) — M (T=45; ≥ 92).
- Bordes, Daemen, Kuijsters, Van Assche, CRYPTO 2021 — M.
- Boura, Canteaut, De Cannière, FSE 2011; Boura, Canteaut, SAC 2010; Aumasson, Meier 2009; Duan, Lai 2011 — M (exponents L).
- Duc, Guo, Peyrin, Wei, FSE 2012 — H (8-round, 2^{491.47}).
- Naya-Plasencia, Röck, Meier, INDOCRYPT 2011 — H.
- Dinur, Dunkelman, Shamir, FSE 2012; FSE 2013 — H (practical 4-round 224/256; 3-round 384/512), M for 2^{115}/2^{147}.
- Jean, Nikolić, FSE 2015 — M. Morawiecki, Pieprzyk, Srebrny, FSE 2013 — M.
- Qiao, Song, Liu, Guo, EUROCRYPT 2017; Song, Liao, Guo, CRYPTO 2017; Guo et al., JoC 2020 — H for venues, M for which instance became practical in which paper.
- Huang, Ben-Yehuda, Dunkelman, Maximov, ToSC 2022 — M/H.
- Guo, Liu, Song, Tu, ASIACRYPT 2022 — M (2^{123.5}).
- Zhang, Hou, Liu, EUROCRYPT 2023; CRYPTO 2024 — M for existence, L for instances/costs.
- Guo, Liu, Song, ASIACRYPT 2016 (linear structures) — H for method, L for exact complexities.
- Li, Sun, EUROCRYPT 2019; He, Lin, Yu, ToSC 2021; Rajasree, INDOCRYPT 2019; Liu, Isobe, Meier, Yang, ACISP 2021; Qin, Hua, Dong, Yan, Wang, EUROCRYPT 2023 — M for existence, L for numbers.
- Dinur, Morawiecki, Pieprzyk, Srebrny, Straus, EUROCRYPT 2015; Huang, Wang, Xu, Wang, Wang, EUROCRYPT 2017; Li, Bi, Dong, Wang, ASIACRYPT 2017; Song, Guo, Shi, Ling, ASIACRYPT 2018; Bi et al., DCC 2019; Dong et al., ToSC 2017 — M for existence, L for round/cost specifics.
- Andreeva–Daemen–Mennink–Van Assche FSE 2015; Gaži–Pietrzak–Tessaro CRYPTO 2015; Mennink–Reyhanitabar–Vizár ASIACRYPT 2015; Daemen–Mennink–Van Assche ASIACRYPT 2017 — M.
- Czajkowski et al., PQCrypto 2018; Czajkowski ePrint 2021/192 — M/L.
- Chailloux, Naya-Plasencia, Schrottenloher, ASIACRYPT 2017 — H. Amy et al., SAC 2016 — M.
- Taha, Schaumont, HOST 2013 / IWSEC 2013 — H. Kannwischer, Pessl, Primas, TCHES 2020 — H. Daemen, CHES 2017 — H. Gross et al. DSD 2017; Arribas et al. TCHES 2018; Bertoni et al. CARDIS 2013 — M.
- Bagheri, Ghaedi, Sanadhya, INDOCRYPT 2015; Luo et al., FDTC 2016; Luo, Fei, Kaeli, DATE 2017 — M. Dobraunig et al., ASIACRYPT 2016 — H.
- CVE-2022-37454 (XKCP, Mouha) — H.
- Bertoni et al., KangarooTwelve, ACNS 2018 — H; TurboSHAKE ePrint 2023/342 — L (id).
- Tooling references (CryptoMiniSat, CaDiCaL, Kissat, OR-Tools CP-SAT, RC2, RoundingSat/VeriPB, BreakID, GANAK/ApproxMC, cake_lpr) — H for existence and the stated capabilities.

Nothing in this note should be read as a security proof for any reduced-round or full-round instance; absence of an attack in the tables reflects the literature as I know it through early 2025, not a bound.
