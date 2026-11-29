# Source check: SIMON32 integral distinguishers and ChaCha PNB

Status: every figure of ours quoted here is `[pcc:unverified]`. This page records a comparison of our SIMON32 and ChaCha PNB figures with the text of four papers; it is not a verification of our numbers and not a reproduction of the papers' results.

**Provenance of the sources.** All four papers were read as **Wayback Machine copies of the IACR ePrint PDFs** (`web.archive.org/web/<year>/https://eprint.iacr.org/...`), not as the proceedings (LNCS) versions. The direct `eprint.iacr.org` and `iacr.org` downloads returned a Cloudflare challenge (HTTP 403), so the ePrint text was the only full text obtained. Wording, page numbers and figures may differ from the published versions. Page numbers below are PDF pages of those ePrint copies. Quotes are from `pdftotext` output; superscripts and subscripts are flattened in the text (for example "2139" is 2^139). The ChaCha figures were confirmed against rendered page images (p. 7 and p. 10).

Collected on 2026-11-29 for the `claude/sym-r3e` branch. The working copies of the PDFs and `pdftotext` output were kept in the session scratchpad and are not part of the repository.

## 0. Sources read, and every attempt

| Item | Source actually read | Notes |
|---|---|---|
| Aumasson et al. (ePrint 2007/472) | https://web.archive.org/web/2012/https://eprint.iacr.org/2007/472.pdf (HTTP 200, 19 pp.) | PDF metadata date 14 Mar 2008. This is the **ePrint PDF**, not the FSE 2008 LNCS text. Page numbers below are PDF pages. |
| Todo-Morii (ePrint 2016/285) | https://web.archive.org/web/2020/https://eprint.iacr.org/2016/285.pdf (200, 26 pp.) | PDF metadata date 15 Mar 2016. This is the ePrint text, not the FSE 2016 LNCS text. |
| Todo (ePrint 2015/090) | https://web.archive.org/web/2020/https://eprint.iacr.org/2015/090.pdf (200, 25 pp.) | PDF metadata date 2 Jul 2015. |
| Hao et al. (ePrint 2020/441) | https://web.archive.org/web/2021/https://eprint.iacr.org/2020/441.pdf (200, 45 pp.) | Title page confirms "Modeling for Three-Subset Division Property without Unknown Subset". Number 2020/441 confirmed. |

Failed or non-useful attempts, all with `curl` through the agent proxy:

- https://eprint.iacr.org/2007/472.pdf, /2016/285.pdf, /2015/090.pdf, /2020/441.pdf: HTTP 403 text/html (Cloudflare challenge page).
- https://eprint.iacr.org/2007/472 and https://eprint.iacr.org/2020/441 (abstract pages): HTTP 200, HTML. I did not use them as figure sources.
- https://www.iacr.org/archive/fse2008/50860473/50860473.pdf: HTTP 403. (This path was a guess.)
- https://131002.net/data/papers/AFKMR08.pdf: HTTP 200 but HTML (a bot-challenge or landing page, 7054 bytes), not a PDF.
- https://aumasson.jp/: HTTP 200 HTML, same 7054-byte page.
- https://web.archive.org/web/2020/https://eprint.iacr.org/2007/472.pdf: curl exit 000 (connection reset, "ws_closed_mid_exchange"). The /web/2012/ variant worked.
- https://web.archive.org/web/2016id_/http://eprint.iacr.org/2007/472.pdf: curl (35) connection reset.
- https://web.archive.org/web/2015/http://131002.net/data/papers/AFKMR08.pdf: HTTP 200 but a different 4-page PDF. I did not use it.
- https://web.archive.org/web/2010/https://www.iacr.org/archive/fse2008/50860473/50860473.pdf: 404.
- https://web.archive.org/web/2020/https://eprint.iacr.org/eprint-bin/getfile.pl?...: 404.
- https://api.semanticscholar.org/graph/v1/paper/search?...: HTTP 429 (rate limit).
- https://dblp.org/search/publ/api?...: HTTP 202 with an "Making sure you're not a bot" page.
- research-kb: scripts/research-kb needs a catalog at /home/user/research-kb/data/catalog.sqlite and a binary under crypto-autoresearcher/research-kb/.venv or on PATH. Neither exists here (no research-kb directory, `which research-kb` empty), so it was not usable. WebSearch and WebFetch were not needed once the Wayback copies worked.
- Todo's, Khazaei's and iacr.org archive pages for Todo and Todo-Morii were not tried, because the Wayback PDFs were obtained.

Caveat: all four texts are ePrint versions read through the Wayback Machine, not the proceedings versions (FSE 2008, FSE 2016, EUROCRYPT 2015, EUROCRYPT 2020), so the numbers could differ from the published ones. For ChaCha, the Table 1 summary and the §3.5 text agree with each other.

## 1. SIMON32

### 1.0 Conventions in the papers (verified)

- Todo-Morii §2.4 (pdf p5-6), verbatim: "The output of the ith round function is denoted by (Li , Ri ) and is calculated as (Li , Ri ) = ((L≪1_{i-1} ∧ L≪8_{i-1}) ⊕ L≪2_{i-1} ⊕ R_{i-1} ⊕ k_i , L_{i-1} )". So L is the half entering f. Paper L = our word 1 (x) and paper R = our word 0 (y).
- Todo-Morii §3.3 (pdf p8), verbatim: "We prepare chosen plaintexts such that the first bit is constant and the others are active. Then, the set of chosen plaintexts has the division property D^{1^32}_K, where K = {[0, 1, 1, . . . , 1]}."
- Balanced bits are written as strings, e.g. "(?b??,????,b???,???b)" for the right half. The 14th-round vector list in §4.7 uses hex with (L-half R-half). Its right-half singletons present are 0002, 0004, ..., 0100..., 2000, 8000. Combined with 0081, 4001 and 4080, **the singleton unit vectors 0001, 0080 and 4000 are absent**.
- These absent singletons are bits 0, 7 and 14, counting from the LSB. In the string "(?b??,????,b???,???b)" the balanced positions are 0-based indices 1, 8 and 15 from the left. Index i from the left equals LSB-numbered bit 15-i, which gives bits 14, 7 and 0. The two notations therefore agree, so **the string is MSB-first and the "first bit" of the 32-bit state is the MSB of L**. This is my reconciliation of the string with the hex list, not a sentence in the paper.

### 1.1 Round counting differs by one from our headline numbers

- Todo-Morii analyse the division property of the *output of the Nth round function* starting from the state with one constant bit. They then add one round "for free" and quote that as the headline. Table 1, pdf p2, verbatim:
  - "Conventional bit-based division 14 (bbbb,bbbb,bbbb,bbbb) Sect. 3"
  - "Bit-based division using 3 subsets 15 (?b??,????,b???,???b) Sect. 4"
- The text, §3.3 (pdf p8): "The output of the 14th round function has the division property D^{1^32}_K , where K has 32 distinct vectors whose Hamming weight is one. Therefore, the conventional bit-based division property cannot show whether or not the output of the 14th round function is balanced. On the other hand, the output of the 13th round function has the division property ... (????,????,????,????, bbbb,bbbb,bbbb,bbbb) ... In the Simon family, since round keys are XORed with the right half only after the round function is applied to the left half, we can easily get a 14-round integral characteristic from the 13-round one. ... Therefore, we conclude that 14-round Simon32 has the integral characteristic with 2^31 chosen plaintexts."
- §4.7 (pdf p12-13): "the output of the 14th round function takes the following integral property (????,????,????,????, ?b??,????,b???,???b), ... we can easily get a 15-round integral characteristic from the 14-round one".
- The extra round is a prepended round (Appendix B and F, "Here, 2^31 plaintexts are chosen as (L0 , F (L0 ) ⊕ R0 ), where the first bit of R0 is constant and the others are active").

So in the **analysis frame** (division property on 32 state bits with one constant bit, N rounds) the paper has 13 rounds conventional and 14 rounds three-subset. That is exactly the crate's numbers. In the paper's **headline frame** (+1 free round) they are 14 and 15. Any doc that says "the paper reaches 15" or "we match 14" must say which frame.

### 1.2 Figure-by-figure

| # | Our figure | Paper value (location) | Verdict |
|---|---|---|---|
| S1 | Conventional bit-based division property reaches 13 rounds (best over all 32 single-constant positions) | 13 analysed rounds, 14 headline, with the **first bit** (MSB of L) constant. See §1.1 quotes (§3.3 pdf p8; Table 1 pdf p2). | **Match in analysis frame** (paper headline 14). The "best over all 32 positions" part is **not stated**; the paper tests only the first bit. The crate says 12 for a constant in word 0, which the paper does not mention. |
| S2 | Three-subset without unknown subset reaches 14 rounds, constant bit 16 | TM16 three-subset *with* unknown subset: 14 analysed, 15 headline (§4.7, Table 1). Hao et al. 2020 do **not** report SIMON32 results themselves: "The three-subset division property enables us to prove the 15-round integral distinguisher of Simon32 [TM16]." (Hao et al., pdf p2, intro). | **Match in analysis frame** against TM16 (paper headline 15). The "without unknown subset" model is not applied to SIMON32 in Hao et al., so **not stated** for that model. The crate's own 3SDP-wo-U reaches the same set as TM16's variant, which is consistent but not a published number. |
| S3 | Block bit numbering, y = bits 0-15 (word 0), x = bits 16-31 (word 1, enters f); bit 16 = x bit 0 | Paper: L enters f (matches x). Paper's constant is the **MSB of L**, i.e. x bit 15 = block bit 31, not bit 16. | **Differs** in the position (see mapping in §1.3). Equivalent under rotation of both halves by 1, which is my argument, not a statement in the paper. |
| S4 | Balanced after 14 rounds: {1, 8, 15} of word 0 (y half) | 14th round output, right half (R = our y): "(?b??,????,b???,???b)", i.e. paper indices 1, 8, 15 from the left, which are LSB bits 14, 7, 0 (§1.0 hex check). §4.7 pdf p12-13. | **Match up to the rotation by 1** (paper bits {14,7,0} for constant at bit 15; ours {15,8,1} for constant at bit 0). Not a literal match of labels. Both are the same pattern shifted by +1. |
| S5 | After 13 rounds: all of word 0 plus bits 17, 24, 31 | Conventional, 13th round: left half all "?", right half all balanced: "(????,????,????,????, bbbb,bbbb,bbbb,bbbb)" (§3.3 pdf p8). The extra three bits are not in the paper for round 13. | **Right half match; the extra bits 17, 24, 31 are not stated** for round 13. They follow from the 14th-round result because R_14 = L_13 (the Feistel swap, from the §2.4 formula): paper right-half {1,8,15}-pattern of round 14 = left-half pattern of round 13. In our labels, word-1 bits 1, 8, 15 = block bits 17, 24, 31. That is consistent with our labels, a derivation of mine rather than a quote. Note it comes from the three-subset result, not the conventional model. |
| S6 | Exhaustive summation over 2^31 inputs for 18 keys agrees | The paper's reference is [WLV+14] experiments: "In [WLV+ 14], authors experimentally showed that Simon32 has the 15-round integral characteristic with 2^31 chosen plaintexts. Since their characteristic is confirmed under 2^13 secret keys..." (§2.5 pdf p6). | **Not stated** for 18 keys. The paper's own experimental source used 2^13 keys. Our check agrees with the *proved* characteristic, not a published count. |
| S7 | Input set: "constant bit 16" | 2^31 chosen plaintexts, state with one constant bit (first bit) and 31 active (§3.3). Plaintext form (L0, F(L0) xor R0) with the first bit of R0 constant (Appendix B, F). | Consistent; position differs, see S3. |

Also for context, Todo 2015 (EUROCRYPT; pdf p14 Table 3 "(16, 2)-Feistel [Simon 32]" and p1 abstract): "it theoretically proves that Simon 32, 48, 64, 96, and 128 have 9-, 11-, 11-, 13-, and 13-round integral distinguishers, respectively." Table 3 row "(16, 2)-Feistel [Simon 32]": 2^17 texts at r=6, 2^25 at r=7, 2^29 at r=8, 2^31 at r=9. Todo-Morii later cite it as: "9-, 11-, 11-, 13-, 13-round ... Therefore, 10-, 12-, 12-, 14-, and 14-round integral characteristics are proved" (§2.5 pdf p6, adding the free round). Todo 2015 gives no balanced-bit positions or input-set details for SIMON32 beyond "degree-2 F-function, all but ... plaintexts", so the position comparison cannot be made against it.

### 1.3 Explicit bit mapping (ours <- paper)

Paper convention (§1.0): halves are 16-bit words L (enters f) and R. Strings and "first bit" are MSB-first. Paper bit b (LSB numbering within the half) corresponds to our block bit 16+b for L (= our x, word 1) and block bit b for R (= our y, word 0).

- Paper constant: L MSB (L bit 15) = our block bit 31.
- Paper balanced after 14 rounds, R bits {14, 7, 0} = our block bits {14, 7, 0}.
- Our setting: constant at block bit 16 (x bit 0), balanced y {1, 8, 15}.
- Mapping paper -> ours: rotate both words by +1 (b -> b+1 mod 16). Constant 31 -> 16 (x bit 15 -> bit 0); balanced {14, 7, 0} -> {15, 8, 1}.
- This relies on the SIMON round function commuting with rotating both words equally (f = (x<<<1 & x<<<8) xor x<<<2, formula in §2.4; the key XOR does not change the division property result). I did not find this stated in the papers. It is an inference, and the crate's own results for the constant bit at 16 are exactly the rotated paper pattern, which supports it.

## 2. ChaCha PNB (Aumasson, Fischer, Khazaei, Meier, Rechberger; ePrint 2007/472 PDF)

### 2.1 Quotes, with locations

Differential and bias, §3.1 (pdf p5):
- "We use (truncated) input/output differentials for the input X, with a single-bit input-difference [Δ0_i]_j = 1 in the nonce, and consider a single-bit output-difference [Δr_p]_q after r rounds in Xr."
- "Pr{[Δr_p]_q = 1 | [Δ0_i]_j} = ½(1 + ε_d)", "considering key as a random variable, we denote the median value of ε_d by ε*_d."

Neutrality, §3.3 (pdf p6):
- "Definition 1. The neutrality measure of the key bit k_i with respect to the function f(k, W) is defined as γ_i, where Pr = ½(1 + γ_i) is the probability (over all k and W) that complementing the key bit k_i does not change the output of f(k, W)."
- "In practice, we set a threshold γ and put all key bits with γ_i ≤ γ in the set of significant key bits. ... Having found significant and non-significant key bits, we simply let k̄ be the significant key bits and define g(k̄, W) as f(k, W) with non-significant key bits being set to a fixed value (e.g. all zero)."
- Precomputation step 5 (§3.4, pdf p7) says "γ_i < γ" instead of "≤" (a minor inconsistency in the paper).
- Algorithm 1, Appendix B (pdf p19): random state X, apply the ID to get X', compute Z, Z', invert r-R rounds, "Flip the i-th key bit in X and X'", "Increment ctr if the OD's are equal", "Output γ_i = 2·ctr/T − 1". That is exactly the definition above, with key and nonce random.

Bias relations, §3.2 (pdf p6): "Under some reasonable independency assumptions, the equality ε = ε_d·ε_a holds. Again, we denote ε* the median bias over all keys (we verified in experiments that ε* can be well estimated by the median of ε_d·ε_a)." So ε* = ε_a·ε_d (as our docs assume), with the stars denoting medians over keys.

Complexity, §3.4 (Eq. (9) on pdf p7, confirmed on the page image; the following sentences, total-complexity formula and footnote 4 are on pdf p8): N ≈ ( (√(α log 4) + 3√(1 − ε²)) / ε )², "samples suffices to achieve pnd = 1.3 × 10^-3 and pfa = 2^-α". "we use the median bias ε* in place of ε in Eq. 9". Then: "the complexity of step (b) is 2^n p_fa, showing a total complexity of 2^m (N + 2^n p_fa) = 2^m N + 2^{256−α} for the effective attack. In practice, α (and hence N) is chosen such that it minimizes 2^m N + 2^{256−α}." Data: "The data complexity of our attack is N keystream block pairs." Footnote 4: "More precisely the complexity is about 2(R − r)/R N times the required time for producing one keystream block."

The base of "log" in Eq. (9) is not stated in the text. See numerical test below.

Results, §3.5 (pdf p10), verbatim:
- "Attack on 256-bit ChaCha6. We use the differential ([Δ3_11]_0 | [Δ0_13]_13) with |ε*_d| = 0.026. The OD is observed after working three rounds backward from an 6-round keystream block. For the threshold γ = 0.6 we find n = 147, |ε*_a| = 0.018, and |ε*| = 0.00048. For α = 123, this results in time 2^139 and data 2^30."
- "Attack on 256-bit ChaCha7. We use again the differential ([Δ3_11]_0 | [Δ0_13]_13) with |ε*_d| = 0.026. The OD is observed after working four rounds backward from an 7-round keystream block. For the threshold γ = 0.5 we find n = 35, |ε*_a| = 0.023, and |ε*| = 0.00059. For α = 11, this results in time 2^248 and data 2^27. The list of PNB's is {3, 6, 15, 16, 31, 35, 67, 68, 71, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 103, 104, 127, 136, 191, 223, 224, 225, 248, 249, 250, 251, 252, 253, 254, 255}."
- Table 1 (pdf p2): "Now 2^139 (ChaCha6) 2^248 (ChaCha7)", success probability 1/2. (The ChaCha6 PNB list is not printed.)
- §3.6 (pdf p10): "For ChaCha, we use a 3-round differential to break 7 rounds."

In the paper's notation n is the number of PNBs (non-significant bits) and m = 256 − n. Our m (147 for ChaCha6, 35 for ChaCha7) is the paper's **n**, the number of PNBs. In the paper's terms, our "m" has the wrong name: the significant subkey size is m = 109 (ChaCha6) and 221 (ChaCha7).

### 2.2 Figure-by-figure

| # | Our figure | Paper (location) | Verdict |
|---|---|---|---|
| C1 | ID (13,13), OD (11,0) | ID [Δ0_13]_13 (word 13, bit 13); OD [Δ3_11]_0 (word 11, bit 0); §3.5 pdf p10 | **Match** (word, bit) for both. |
| C2 | Backward rounds r = 3 | ChaCha6: "three rounds backward from an 6-round keystream block". ChaCha7: "**four** rounds backward from an 7-round keystream block". Differential is 3 rounds in both. | **Differs for ChaCha7 if r means backward rounds**; the crate's `r` is the differential length ("distinguisher on the first r rounds"), so r = 3 is right for both as a differential length. The docs should say r is the forward differential rounds, backward = R − r (3 for ChaCha6, 4 for ChaCha7). |
| C3 | ChaCha6 γ = 0.6, m = 147 | γ = 0.6, n = 147 PNBs | **Match** in value; our "m" is the paper's n (PNB count). |
| C4 | ChaCha7 γ = 0.5, m = 35 | γ = 0.5, n = 35 | **Match** (same naming caveat). |
| C5 | ε_d = −0.02748 ± 0.00024 | |ε*_d| = 0.026 (median over keys, both ChaCha6 and ChaCha7); sign not stated | **Differs**: ours is about 5.7% larger in magnitude (0.02748 vs 0.026), and the paper gives two digits only and a median. Sign not stated. |
| C6 | Random PNB guess ε_a 0.0494 / 0.0438, log2 T 136.2 / 246.3 | Paper does not describe a random-PNB-guess variant. | **Not stated.** Our figures are 2.7x / 1.9x the paper's ε*_a and give 2^136.2 / 2^246.3 vs the paper's 2^139 / 2^248. |
| C7 | PNBs guessed 0: ε_a 0.0214 / 0.0307, log2 T 138.5 / 247.3 | "non-significant key bits being set to a fixed value (e.g. all zero)" (§3.3). Reported |ε*_a| = 0.018 (ChaCha6), 0.023 (ChaCha7). | **The method matches, the values differ**: ours are 19% (ChaCha6) and 33% (ChaCha7) larger than the paper's ε*_a, giving 2^138.5 / 2^247.3 against 2^139 / 2^248. The paper's phrase is "a fixed value (e.g. all zero)" and the experiments section does not say which value was used. |
| C8 | Published values 2^139 (ChaCha6), 2^248 (ChaCha7) | 2^139 data 2^30 (α = 123); 2^248 data 2^27 (α = 11) | **Match.** |
| C9 | Back-solved ε_a ≈ 0.018 / 0.024 | The paper **states** ε*_a directly: 0.018 and **0.023** (not 0.024); ε* = 0.00048 and 0.00059 | ChaCha6 **match**; ChaCha7 **differs** (0.023 in the paper; ours 0.024 was back-solved). |
| C10 | T = 2^(n−m)·N + 2^(n−α), N = ((√(α ln 4) + 3√(1−ε*²))/ε*)², ε* = ε_a·ε_d, minimised over α | T = 2^m N + 2^{256−α} with the paper's m (significant bits); N as in Eq. (9) with ε → ε*; ε* = ε_a·ε_d (medians). Our "2^(n−m)" with our n = 256 (key size) and our m = PNB count equals the paper's 2^m. | **Match** structurally, with the naming caveat. The paper writes "log 4" without a base. |
| C11 | Data | N pairs of keystream blocks: 2^30 (ChaCha6), 2^27 (ChaCha7) | Not in our list, given for reference. |

Numerical check of the log base (my computation, using the paper's printed inputs; not text from the paper):

- ChaCha6: m = 109, ε* = 0.00048, α = 123. With ln 4: log2 N = 30.06, log2 T = 139.08. With log2 4 = 2: log2 N = 30.50, log2 T = 139.51.
- ChaCha7: m = 221, ε* = 0.00059, α = 11. With ln 4: log2 N = 27.03, log2 T = 248.20. With log2 4: log2 N = 27.34, log2 T = 248.48.
- The printed data 2^30 and 2^27 and the times 2^139 and 2^248 fit the natural log (ln 4) better, especially N = 2^27.03 for ChaCha7. Minimising over α with ln gives α = 124 and 12 versus the paper's 123 and 11, which is within the paper's rounding of ε*.
- Using our ε_d and our ε_a with the same formula gives 136.11, 246.25, 138.50, 247.22. Those agree with our figures (136.2, 246.3, 138.5, 247.3) to within 0.1, so the formula in our code reproduces our table.

Conclusion on the formula: our formula is the paper's. The paper does not specify the log base; ln reproduces the printed numbers better, so ln is a reasonable reading, but that is inference.

### 2.3 EXACTLY how the attacker sets PNB key bits when computing backwards

Verbatim from §3.3 (pdf p6): "we simply let k̄ be the significant key bits and define g(k̄, W) as f(k, W) with non-significant key bits being set to a fixed value (e.g. all zero)."
The online attack (§3.4, "Effective attack", step 2) enumerates only the m significant bits. Step 2(b) then does an exhaustive search over the n non-significant bits when the distinguisher accepts. The paper therefore describes a **fixed** value for the PNBs, with all-zero as the example ("e.g."), not random. It never states that the zero choice was the one used in the reported experiments, and "random" is not discussed as an alternative. The neutrality measure itself (Algorithm 1) is computed with random keys, with a flipped bit tested on both X and X'.
The §3.5 values were measured over "at most 2^24 random nonces and counters for each of the 2^10 random keys" ("we can only measure a bias of about |ε*_a| > c·2^-12 (where c ≈ 10 ...)", pdf p9), so ChaCha ε*_a = 0.018 and 0.023 are close to that measurable floor, which argues for treating the 3rd digit as noise.

## 3. Correction list

Status of each item is recorded in the section "Where the corrections landed" below.

1. "PNBs guessed 0 matches the paper's method": the paper's method is "a fixed value (e.g. all zero)" (§3.3). So zero is a legitimate reading and the random-guess variant is **not** the paper's method. But our zero-fill numbers (ε_a 0.0214 / 0.0307; T 2^138.5 / 2^247.3) do **not** equal the paper's (0.018 / 0.023; 2^139 / 2^248). Reword to: "zero-fill is the paper's stated method (e.g. all zero); our ε_a is 19% / 33% above the paper's, and the paper does not say what the experiments used."
2. The ChaCha7 back-solved ε_a (0.024) should be replaced by the paper's stated 0.023, and ε* = 0.00059 (ChaCha6: ε*_a 0.018, ε* = 0.00048). These are printed in the paper, not back-solved. The statement "we believed the published values are 2^139 and 2^248" is **verified**: 2^139 data 2^30 (α = 123) and 2^248 data 2^27 (α = 11).
3. Compare ε_d: paper |ε*_d| = 0.026 (median over keys, both ciphers); ours 0.02748 ± 0.00024. Ours is about 5.7% larger. Say "differs" and do not cite them as equal. State the sign as not given by the paper.
4. Naming: our "m" (147 and 35) is the paper's **n** (number of PNBs); the paper's m = 256 − n is the significant-subkey size (109 and 221). Fix the formula label or add a note.
5. Backward rounds: the paper uses three backward rounds for ChaCha6 and **four** for ChaCha7 (both with a 3-round differential). Our "r = 3" is the differential length. Say so, or ChaCha7 reads as differing.
6. The paper's formula has ε* (median) in Eq. (9); write that, not just ε. Note log base is unspecified in the paper; ln reproduces the printed numbers best.
7. The paper's success probability is 1/2 (Table 1 caption: "success probability 1/2"), and it multiplies 2^m·N by a factor of about 2(R−r)/R in footnote 4 (time in units of one keystream block). If our T is in a different unit, say so.
8. SIMON32 round frame: the paper's headline is 14 (conventional) and 15 (three-subset) because it adds one free round at the front (Appendix B and F: plaintexts (L0, F(L0) xor R0)). Our 13 and 14 are the analysis-frame counts (output of the 13th and 14th round function). Docs must state the frame; if they say "the paper reaches 14/15" that matches our 13/14 only after this +1.
9. Bit numbering: the paper's constant bit is the MSB of the half that enters f (paper L bit 15 = our block bit 31), and balanced bits after 14 rounds are R bits {14, 7, 0}. Ours uses constant at block bit 16 and balanced {1, 8, 15}. These are the same pattern rotated by +1 within each half (derived in §1.3); do not state them as the paper's labels.
10. "Best over all 32 single-constant positions" and "18 keys" have no counterpart in the papers (the paper tests the first bit only; its experimental reference [WLV+14] used 2^13 keys), so present them as our own results.
11. Hao et al. (EUROCRYPT 2020) do not give SIMON32 rounds themselves; they cite TM16 for the 15-round (headline) SIMON32 distinguisher. Do not attribute a "three-subset without unknown subset reaches 14" number to that paper.
12. Round 13 extra balanced bits 17, 24, 31: not in TM16 for round 13. They follow from R_14 = L_13 applied to the 14th-round result. Flag as derived.

## 4. Where the corrections landed

Paths are under `suite/src/cryptanalysis/sym_techniques/`. Items refer to the numbered list in section 3. Doc comments only; no behaviour changed.

| Item | Where applied |
|---|---|
| 1 zero-fill wording, not a reproduction, median versus mean | `arx/pnb.rs` module docs (about lines 62-77), `PnbFill::Zero` (line 198-202), `PnbTarget::backward_bias` docs; `arx/tests.rs` docs of `chacha_pnb_full_width_estimates` and `pnb_variant_table` |
| 2 paper's own `ε*_a` 0.018 / 0.023, `ε*` 0.00048 / 0.00059 | `arx/pnb.rs` module docs; `arx/tests.rs` |
| 3 `ε_d` 0.026 (median) against our 0.02748, sign not stated | `arx/tests.rs` docs of the 3-round control (about line 162); `panel.rs` comment at the published control |
| 4 `m` is the paper's `n` | `arx/pnb.rs` module docs (line 10), `PnbRow::m`, `BackwardStats::m`, `PnbComplexity::m`, `attack_complexity`; `arx/tests.rs` |
| 5 backward rounds `R − r` | `arx/pnb.rs` conventions (line 98); confirmed in code: `PnbTarget::backward_pair` calls `backward(.., num_rounds(), r)`, which undoes rounds `r..R` |
| 6 Eq. (9), median `ε*`, log base | `arx/pnb.rs` module docs (line 32) and `required_pairs` |
| 7 unit and factors (success probability 1/2, `2(R−r)/R`) | `arx/pnb.rs` module docs (line 32 onward) |
| 8 SIMON32 round frames | `integral/three_subset.rs` module docs; `integral/tests.rs`; `integral/tests_arx.rs` |
| 9 bit labels, rotation by +1 as inference | `integral/three_subset.rs`; `integral/tests.rs`; `integral/tests_arx.rs` (`simon32` helper docs) |
| 10 "best over 32 positions" is ours | `integral/three_subset.rs`; `integral/tests_arx.rs` (`simon32_conventional_all_constant_positions`). "18 keys" does not occur in the repository; the code documents 10 random keys. |
| 11 Hao et al. have no SIMON32 result | `integral/three_subset.rs`; `integral/tests_arx.rs` (`simon32_three_subset`) |
| 12 extra round-13 bits 17, 24, 31 are derived | already stated as derived from the Feistel swap in `integral/tests_arx.rs` (`simon32_three_subset_targeted`) |

Not touched: the function name `simon32_structure_bit_based_reaches_13_rounds_shortfall_vs_published_14` (renaming is a code change; its doc now says the difference is a one-round frame difference), and the string `"published_abs_eps": 0.027` in the panel output (behaviour).
