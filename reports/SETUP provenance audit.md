# Formal games expose transport and framing gaps

The synthetic X25519 and Elligator2 ECDSA study is a **component falsification study, not an established SETUP or asymmetric ASA**. Its initial planted decoder received an independent ephemeral point outside the signature, changing a standard `(r,s)` interface. A later [ordered signature-only control](../research/klepto-asa-20261225/BOOTSTRAP_ECDSA_RESULT.md) carried that point through 248 bootstrap signatures and recovered from 140 payload signatures, but an [unlabelled shuffle](../research/klepto-asa-20261225/BOOTSTRAP_UNORDERED_RESULT.md) defeated that decoder. A new [dual-layer control](../research/klepto-asa-20261225/DUAL_LAYER_RESULT.md) used 248 ordinary signatures with the same bootstrap and payload role; one planted key was recovered even after full shuffling. Complete output, owner-known-key detection, saved-state resets, timing, and adversarial holder exclusivity still lack a joint proof. A curve-constant escrow claim requires a different observable: authenticated parameter history or a secret-assisted computation on fresh arbitrary curve targets. Published curve constants and signatures cannot identify an undocumented parameter-selection story when the public tuple and signer laws are fixed. These conclusions are scoped to the stated models and current artifacts. ([Young and Yung](https://cryptome.org/2013/09/klepto-crypto.pdf#page=3); [FIPS 186-5](https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-5.pdf)) [pcc:unverified]

## The output interface and stage boundary are part of the game

Young and Yung's regular SETUP requires conformity to the original public input and output specification, extraction by a secret holder, output indistinguishability to other observers, and protection of past and future secrets after the modified implementation is discovered. Their weak variant explicitly relaxes the detector's knowledge of the user's private key; their strong variant adds post-use reverse-engineering protection. **A saved-state snapshot fork is a distinct later experiment**, not the definition of strong SETUP in the 1997 paper. BPR14's detection and surveillance games are written for symmetric encryption; its asymmetric appendix gives the detector the deployed public subversion key and the surveillance adversary the private extraction key. Applying these games to ECDSA requires a new signer oracle, output alphabet, key-knowledge rule, and reset rule. ([Young and Yung, Definitions 1–3](https://cryptome.org/2013/09/klepto-crypto.pdf#page=3); [BPR14, Section 3 and Appendix B](https://opencryptology.org/2014/438/text); [Hodges and Stebila, Sections 1.2 and 3](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf)) [pcc:unverified]

The initial frozen evaluator keeps `ephemeral_public` outside its `(r,s)` records and gives it to the holder decoder. If that field appeared on a signer whose honest response is only a canonical ECDSA pair, a one-query syntax or length test would distinguish it. The staged signature-only control removes the extra field but assumes a known 248-signature bootstrap boundary. The dual-layer control removes that boundary by filtering each nonce on both point and key equations, then recovers from a fully shuffled 248-signature multiset. Its research JSON includes the preinstalled holder public abscissa as setup metadata, not as signer output. If a host protocol already carries an auxiliary field, its honest byte law, parsing, lifecycle, and failure behavior must be specified. The idealized collision coupling for an `r`-only random-function selector concerns the **signature projection**; it excludes actual fixed HMAC, timing, and generator resets. ([FIPS 186-5, Section 6.4.1](https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-5.pdf); [ordered control](../research/klepto-asa-20261225/BOOTSTRAP_ECDSA_RESULT.md); [dual-layer control](../research/klepto-asa-20261225/DUAL_LAYER_RESULT.md)) [pcc:unverified]

| Obligation | Authoritative current evidence | Remaining test or contradiction |
| --- | --- | --- |
| Conforming signer output | The initial frozen holder consumes a separately supplied `E`; the augmented control adds `aux[32]`. Both later controls emit only ECDSA pairs; the dual-layer version has no stage boundary. ([FIPS 186-5](https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-5.pdf); [ordered protocol](../research/klepto-asa-20261225/BOOTSTRAP_ECDSA_PROTOCOL.md); [dual-layer protocol](../research/klepto-asa-20261225/DUAL_LAYER_PROTOCOL.md)) | The augmented control is distinguishable by syntax on a strict signature-only API. Pair-format conformity for dual-layer output is only one SETUP obligation; full-output stealth remains unproved. [pcc:unverified] |
| Owner-known-key stealth | The proof-only random-function coupling covers the signature projection. The augmented audit now defines a computational byte-output game and identifies an unproved DH-key hybrid; its paired control shares 34 signatures across arms by design. ([study](../research/klepto-asa-20261225/RESULT.md); [paired control](../research/klepto-asa-20261225/FULLTRANSCRIPT_RESULT.md)) | No real-HMAC, full-output, timing, or reset proof; fixed histograms and paired replay do not establish stealth. [pcc:unverified] |
| Holder recovery and exclusivity | Augmented and ordered controls recover on planted transcripts. The dual-layer 248-signature holder recovered one key from both original and shuffled inputs after trying 256 `E` encodings; honest and one wrong-holder controls returned none. ([ordered control](../research/klepto-asa-20261225/BOOTSTRAP_ECDSA_RESULT.md); [dual-layer control](../research/klepto-asa-20261225/DUAL_LAYER_RESULT.md)) | One seed and one wrong-holder scalar do not prove adversarial non-exploitation or growing-session reliability. [pcc:unverified] |
| Unordered and reset survival | The staged decoder failed a full unlabelled shuffle; the dual-layer decoder recovered from a full shuffle of all 248 signatures. A fixed-`E`, fresh-nonce fork of the staged version gave a public consistency detector. ([unordered audit](../research/klepto-asa-20261225/BOOTSTRAP_UNORDERED_RESULT.md); [dual-layer control](../research/klepto-asa-20261225/DUAL_LAYER_RESULT.md); [fork check](../research/klepto-asa-20261225/BOOTSTRAP_RESET_RESULT.md)) | The dual-layer result is one planted multiset, with no erased-signature threshold or saved-state indistinguishability proof. Reusing its `E` would expose the same accumulation mechanism under the specified fork law. [pcc:unverified] |
| Curve-constant escrow | SEC 2 v2 has no `secp1024k1`. The paper-defined synthetic tuple passed fixed arithmetic checks, while the companion repository's literal first-coefficient rule selects `b=3` rather than its labeled `b=7`. ([SEC 2](https://www.secg.org/sec2-v2.pdf#page=8); [tuple audit](../research/klepto-asa-20261225/SECP1024_TUPLE_RESULT.md)) | Neither tuple coherence nor a modern generator script supplies authenticated historical provenance or a secret-assisted arbitrary-target solver. [pcc:unverified] |

The randomized honest signer is essential to the signature-projection
coupling. A deterministic ECDSA host returns the same canonical signature
for repeated calls on the same message and key. The frozen benchmark uses
one repeated message; its first two `r` values differ in all four arms.
Thus the two-query test `r_1 != r_2` rejects this candidate on the frozen
samples while it never fires on that deterministic host. In the ideal
random-function model, the candidate event-rate gap is at least
`1-36/(n-9)`, `1-164/(n-9)`, or `1-2948/(n-9)` for `b=1,2,4`.
This is a scoped host-law failure, not a test of the randomized reference
or a generic impossibility result. ([FIPS 186-5, Section 6.3.2](https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-5.pdf#page=32); [RFC 6979, Section 3.2](https://www.rfc-editor.org/rfc/rfc6979#section-3.2); [study](../research/klepto-asa-20261225/RESULT.md)) [pcc:unverified]

## Published Elligator mapping fixes only one output marginal

Bernstein, Hamburg, Krasnova, and Lange already give the Curve25519 Elligator direct and inverse branches and prove that canonical representatives map injectively to their image. The paper's specialization uses `p=2^255-19`, `A=486662`, nonsquare `u=2`, the lower square root, and `r=0` mapping to `(0,0)`. The Python control matched 257 published direct and 545 inverse vectors; the Rust control checked 131 deterministic representatives against an independent cross-language digest, plus fixed DH, torsion, sampler, and edge cases. These are substantial **fixed-case conformance checks**, not an exhaustive backend or serialization proof. Full-group or low-order mixing and random padding also appear in Fischlin's earlier stealth-TLS analysis, so this is not a new transport primitive. ([Elligator, Theorems 5, 7, and 8](https://www.shiftleft.org/papers/elligator/elligator.pdf); [Fischlin, Section 4.2](https://opencryptology.org/2023/651/versions/20230511T232127Z.pdf); [vector control](../research/klepto-asa-20261225/ELLIGATOR_RESULT.md); [Rust control](../research/klepto-asa-20261225/FULLGROUP_RESULT.md)) [pcc:unverified]

In the **ideal uniform-byte model**, an independent uniform subgroup scalar and uniform eight-torsion point make `E=[e]G+T` uniform in the full Curve25519 group. Elligator inverse rejection then accepts with probability `R/(8l)`, where `R=(p+1)/2=2^254-9` and `l` is the prime subgroup order; it returns a uniform canonical representative if the implementation conforms to the published map. Two independent high pad bits produce `4R=2^256-36` possible 256-bit strings, at exact total-variation distance `36/2^256` from uniform bytes. The modeled means are `8l/R` full-point attempts and `2^256/R` masked scalar draws per accepted representative. These identities say nothing about a host whose honest field is structured X25519 output rather than uniform bytes. FactorDB returned proven-prime status `P` for `p`, [fid 1100000000294462680](https://factordb.com/index.php?id=1100000000294462680), and `l`, [fid 1100000001059905418](https://factordb.com/index.php?id=1100000001059905418), fetched 2026-12-25T15:35:48Z. ([Elligator, Theorem 8](https://www.shiftleft.org/papers/elligator/elligator.pdf); [RFC 7748, Sections 4–5](https://www.rfc-editor.org/rfc/rfc7748); [fixed controls](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/FULLGROUP_RESULT.md)) [pcc:unverified]

Inverse rejection conditions the scalar distribution, so high entropy alone is not a DH-security result. A narrow reduction is available for a public auxiliary representative: given a prime-subgroup DDH challenge, add uniform torsion, attempt inversion, and output a fair bit on rejection. Under compatible uniform-scalar assumptions, the conditional detector's TV gap is bounded by the underlying DDH TV gap divided by the acceptance probability `R/(8l)`. This does **not** establish static X25519 KDF security, the clamped-scalar law, timing stealth, or asymmetric SETUP. ([RFC 7748](https://www.rfc-editor.org/rfc/rfc7748); [Elligator image theorem](https://www.shiftleft.org/papers/elligator/elligator.pdf)) [pcc:unverified]

### The clamped holder exponent is a separate assumption

[RFC 7748, Section 5](https://www.rfc-editor.org/rfc/rfc7748#section-5)
maps uniform 32-byte X25519 secret input to an integer
`a=2^254+8u`, with `u` uniform on `[0,2^251)`. The synthetic control
implements those exact bit masks in
[`clamp_scalar`](../suite/src/cryptanalysis/klepto_asa/mod.rs). Write the Curve25519
prime-subgroup order as `l=2^252+delta`, where
`delta=27742317777372353535851937790883648493`. Since `l` is odd and
`2^251<l`, the `2^251` clamped values are distinct modulo `l`. None is
zero modulo `l`: every value lies strictly between `3l` and `8l` and is
divisible by eight, while no multiple `ml` with `m=4,5,6,7` is divisible
by eight. The clamped exponent therefore has exactly 251 bits of support
entropy. In this augmented protocol, the factor of eight kills the
order-eight torsion component of `E`, so `a mod l` is the DH exponent on
the prime subgroup. Its exact TV from a uniform **nonzero** subgroup scalar is
`1-2^251/(l-1) = 1/2+(delta-1)/(2(l-1))`, about
`0.5000000000000000000000000000000000000019167`; from a uniform scalar
including zero it is `1-2^251/l`. The full prime-subgroup point `[a]G`
inherits that information-theoretic TV by bijection; the exposed
Montgomery abscissa may have a different law because it identifies `P`
and `-P`. None of these support facts supplies an efficient x-only
distinguisher or breaks X25519. They show that a uniform-exponent DDH bound
cannot be inserted into `delta_K` without a reduction or a stated
restricted-exponent assumption. FactorDB returned `P` for `l`,
[fid 1100000001059905418](https://factordb.com/index.php?id=1100000001059905418),
fetched 2026-12-25T17:49:52Z `[pcc:unverified]`.

The published **holder abscissa** has a much smaller support gap in this
idealized scalar-law comparison. Let `S={2^254+8u mod l: 0<=u<2^251}` and
`N=2^251`. Two exponents in `S` give the same subgroup abscissa exactly
when they are negatives modulo `l`. Writing them as `8N+8u` and `8N+8v`,
the negation equation reduces to `u+v=delta`: the left side is below `l`,
and `16N=8(l-delta)`. Hence `S` intersects `-S` in exactly `delta+1`
residues. Among the `(l-1)/2=N+(delta-1)/2` nonzero subgroup abscissae,
exactly `delta` are absent from the clamped image. Each present abscissa
has probability `1/N` or `2/N`, both at least the uniform reference
probability `2/(l-1)`. Therefore the **exact** TV between a clamped holder
abscissa and the abscissa of a uniform nonzero subgroup point is
`2*delta/(l-1)`, about `7.6668e-39` (roughly `2^-126.62`). This is an
algebraic identity for the idealized input law, not a computational DDH
reduction, a bound on the derived key `KDF([a]E)`, or an output-security
claim for the augmented transcript `[pcc:unverified]`.

## A bounded augmented byte-output game

Fix the hypothetical `start_session -> aux[32]`, then `sign(m) -> (r,s)` interface, with one fixed auxiliary field per session in *both* arms. Give the detector the ECDSA signing scalar `d`, the published holder abscissa `A_x=x(A)`, adaptive message choice, and all response bytes, but not the holder scalar or internal trial counts. Let the honest arm draw a uniform 256-bit `aux` and fresh independent valid ECDSA nonces. Let the candidate draw the nonzero-`e` full-group Elligator auxiliary field and select each valid nonce when its two HMAC bits match the two public `r`-row parities of `d`. This is a specified byte-only game, distinct from a standard signature-only API and from a time, reset, or state-inspection game. ([augmented control](../research/klepto-asa-20261225/FULLTRANSCRIPT_PROTOCOL.md)) [pcc:unverified]

The key hybrid cannot be statistical. On candidate-supported `(A_x,aux)`, the auxiliary field decodes to `E`, and `A_x` specifies the holder subgroup point up to sign. If clamped scalars `a_1,a_2` share that abscissa, then `a_2-s*a_1` is a multiple of `l` for some `s` in `{+1,-1}`. It is also divisible by eight, so it is a multiple of `8l` and `[a_2]E=s[a_1]E`. Their shared-point abscissae agree. Thus `KDF(x([a]E))` is a deterministic function of the public pair, even though computing it may require a discrete logarithm. The **exact TV** between `(A_x,aux,KDF(x([a]E)))` and `(A_x,aux,U_256)` is consequently `1-2^-256`: an unbounded detector recomputes the key. A TV-based stealth claim from this hybrid is vacuous `[pcc:unverified]`.

Instead, fix a time bound `t` and define `Adv_byte(t,q)` as the maximum event-rate gap of a `t`-time detector making at most `q` adaptive signing queries. Define `delta_K(t')` as the corresponding *computational* distinguishing advantage for the exact retained distribution of `(A_x,aux,KDF(x([a]E)))` versus `(A_x,aux,U_256)`, including the clamped holder-scalar law; this key-exposed hybrid is stronger than the byte-output API. Define `delta_PRF(t'',B)` as the computational advantage for replacing a uniformly keyed HMAC selector by one lazy random function during at most `B` nonce trials. The reduction time bounds `t'` and `t''` include simulation overhead and are not instantiated here. Put `u=2^-b` and `n` for the ECDSA subgroup order. Equal-prior guessing advantage is `Adv_byte(t,q)/2`. With ideal independent uniform point, pad, and nonce streams, the published Elligator bijection, and no observable retries, a sequence of hybrids gives the following conditional bound:

```text
Adv_byte(t,q) <= delta_K(t') + delta_PRF(t'',B) + 48/2^256
                 + min(1, q(q+1-2u) * 4/(n-9) / (2u^2)) + beta_abort.
```

Here `beta_abort` covers the finite point/nonce caps and any mismatch between the abstract valid-nonce trial law and the implementation's invalid-signature retry rule. In the ideal fresh-coin game with point cap `C` and raw nonce cap `B`, its contribution is at most `(1-alpha)^C + Pr[Bin(B,u)<q] + 8B/(n-1)`, where `alpha=(R-3)/(8l)`, `R=2^254-9`, and `l` is the Curve25519 prime-subgroup order; the last term union-bounds at most eight invalid ECDSA nonce scalars per message. Repeated-`r` dependence is charged separately to the collision term. The frozen control uses `B=C=10000`. The `48/2^256` term is the exact ideal auxiliary-support TV after the [exhaustive eight-torsion control](../research/klepto-asa-20261225/TORSION_IMAGE_RESULT.md) found three image torsion points. After replacing the derived key and HMAC, the auxiliary field is independent of the signatures; the prior owner-known-key random-function coupling bounds the remaining selected-signature view by the displayed collision term, even for adaptive messages. For `b=2,q=150` that term is below `6.24e-72` on secp256k1 under its stated valid-nonce law. ([collision derivation](../research/klepto-asa-20261225/RESULT.md); [torsion result](../research/klepto-asa-20261225/TORSION_IMAGE_RESULT.md)) [pcc:unverified]

That displayed `beta_abort` expression is **not** a bound on all exits of
the actual evaluator. The [source](../suite/src/cryptanalysis/klepto_asa/mod.rs)
also rejects equal independently drawn holder scalars, a point/transport
arithmetic mismatch, a failed signature verification, and any failed
post-generation decoder control. Under ideal independent uniform clamped
inputs, `wrong_a==a` alone occurs with probability `2^-251`. More
materially, the evaluator refuses to return its 150-signature candidate
unless the decoder retains rank 256 after dropping the first ten: 140
signatures leave 280 public GF(2) rows. **If** those rows were independent
uniform 256-bit vectors, the exact rank-failure probability would be
`1-prod_{j=0}^{255}(1-2^(j-280))`, approximately `5.96046436e-8`
(`2^-24`). This is much larger than the displayed collision term. Actual
rows are fixed SHA-256 functions of selected `r`, so this model probability
is not an empirical or proved abort rate. The frozen one-seed control passed
the gate; it cannot estimate the rate. Any security game using the evaluator
as an endpoint must expose or charge these exits, whereas a different
signer that omits the decoder self-test needs its own source and game.
Post-selecting successful outputs can change their distribution by the
abort probability, and an observable error gives a direct event-rate gap
`[pcc:unverified]`.

This bound is **not** a proved property of the Rust signer. The next subsection gives a conditional computational reduction for `delta_K`, but does not establish the needed DDH and fixed-hash extraction assumptions; `delta_PRF` is not established for this keyed HMAC use, and `beta_abort` has not been bounded for the exact source. The frozen one-seed control does not measure those terms. The bound excludes timing, cache/power, saved-state resets, post-use source or memory inspection, and any extra metadata. It also says nothing about holder recovery probability or asymmetric exclusivity: those need a separate game and independent decoder evidence. A standard ECDSA-only endpoint still distinguishes the extra auxiliary field by syntax in one query. ([Young–Yung](https://cryptome.org/2013/09/klepto-crypto.pdf#page=3); [BPR14](https://opencryptology.org/2014/438/text)) [pcc:unverified]

### X-only holder law and a conditional key hybrid

The [RFC 7748 clamping rule](https://datatracker.ietf.org/doc/html/rfc7748#section-5) makes `a=8(N+v)` with `N=2^251` and uniform `0<=v<N`. Write the prime subgroup order as `l=2N+c`, where `c=27742317777372353535851937790883648493`. For the `N` scalar choices `w=N+v`, the interval `W=[N,2N-1]` overlaps `-W=[c+1,N+c]`; exactly `c` of the `M=(l-1)/2` nonzero sign classes are absent. Every present class has probability at least `1/M`, so the exact TV distance between the clamped and uniform-nonzero laws of `A_x=x([a]G)` is `epsilon_x=c/M=2c/(l-1)`, about `7.67e-39` (`2^-126.62`). By contrast, revealing the *full signed point* gives TV `1-N/(l-1)`, near `1/2`. The frozen evaluator publishes only `holder_public_x_le`; this x-only distinction matters. Since `x([e]A)` is unchanged by `A -> -A`, the same `epsilon_x` bounds the joint real-key view after independently sampling and conditioning the ephemeral. This is a distribution identity, not a fast distinguisher. ([RFC 7748](https://datatracker.ietf.org/doc/html/rfc7748#section-5); [frozen source](../suite/src/cryptanalysis/klepto_asa/mod.rs)) [pcc:unverified]

For a further *computational* hybrid, replace the clamped holder exponent by a uniform nonzero subgroup exponent in both the real-key and independent-key endpoints, paying at most `2 epsilon_x`. Give a nonzero-exponent DDH challenger `(A=[a]G,B=[e]G,C)`, where `C=[ae]G` or an independent uniform nonidentity subgroup point. Add independent uniform eight-torsion `T` to `B`, reject unless `E=B+T` has an Elligator inverse, and otherwise feed the detector `A_x`, the padded inverse, and `SHA-256(domain || x(C))`. The inverse event depends on `B,T` but not on `C`; its probability is `alpha_star=(R-3)/(8(l-1))`, with `R=2^254-9` and three excluded image-torsion points. Returning an independent fixed decision on rejection gives the conditional reduction

```text
delta_K(t') <= 2 epsilon_x + Adv_DDH_nonzero(t_DDH)/alpha_star
               + delta_extract(t_hash).
```

Here `delta_extract(t_hash)` distinguishes `SHA-256(domain || x(Z))`, for independent uniform nonidentity subgroup `Z`, from 256 uniform bits with the reduction's bounded resources. `t_DDH` and `t_hash` include reduction overhead and are not instantiated. DDH alone does not bound extraction for the fixed SHA-256 instance. In a *separate random-oracle idealization* with at most `Q` oracle queries, the hidden abscissa is uniform over `M` values and a query-hit coupling gives `delta_extract <= Q/M`; this statement does not instantiate SHA-256. Information-theoretically the hash output has support at most `M`, so its TV from uniform 256-bit keys is at least `1-M/2^256`, close to `31/32`: the needed key claim is computational. The reduction still excludes timing, reset, PRF security, and holder exclusivity. FactorDB returned `P` for the field [fid 1100000000294462680](https://factordb.com/index.php?id=1100000000294462680) and subgroup order [fid 1100000001059905418](https://factordb.com/index.php?id=1100000001059905418), fetched 2026-12-25T16:58:12Z. ([Elligator, Theorem 8](https://www.shiftleft.org/papers/elligator/elligator.pdf#page=12); [RFC 7748](https://datatracker.ietf.org/doc/html/rfc7748#section-5)) [pcc:unverified]

### What the wrong-holder control measures

The frozen candidate has 150 distinct `r` values and a public 256-rank row
matrix. The [`decode_rows`](../suite/src/cryptanalysis/klepto_asa/mod.rs)
routine returns the signing key only if all 300 selector bits equal the
corresponding row parities of that key. Under an **independently keyed ideal
random function** for a wrong holder, conditional on the frozen public rows,
that event has probability exactly `2^-300`. The recorded `wrong_rank=254`
is the partial rank where the decoder stopped at its first inconsistent
equation; it is not the rank of the complete public row matrix.

There is a separate key-collision caveat. For independent uniform clamped
scalars `a,a'` conditioned on `a'!=a`, the exact probability that their
published subgroup abscissae coincide is `(delta+1)/(N*(N-1))`, about
`2^-377.62`, by the `S`/`-S` count above. For the retained nonzero `e`, a
collision of those abscissae also makes the DH shared abscissae equal. In
a further random-oracle idealization for the fixed-hash KDF, distinct DH
abscissae produce the same 256-bit key with probability `2^-256`.
Combining these **idealized random-wrong-holder** events gives the union
bound `2^-300 + 2^-256 + (delta+1)/(N*(N-1))` on a public-key-matching
wrong decode. This does not bound an adversary that chooses its holder
state adaptively, extracts keys from code or memory, or attacks DH/HMAC;
it is not Young–Yung asymmetric exclusivity. ([frozen result](../research/klepto-asa-20261225/FULLTRANSCRIPT_RESULT.md); [decoder source](../suite/src/cryptanalysis/klepto_asa/mod.rs)) `[pcc:unverified]`.

## Timing and reset expose distinct failures

When the ideal nonce selector accepts each candidate with probability `a=2^-b`, its candidate count is geometric. Against a reference that always uses one candidate, observing whether the count exceeds one gives exact one-query TV `1-a`: **1/2, 3/4, and 15/16** for `b=1,2,4`; the corresponding equal-prior guessing advantages are **1/4, 3/8, and 15/32**. The dual-layer control uses three simultaneous predicate bits: 2,009 trials for 248 outputs, versus an ideal mean of eight trials per output. Under a perfect count-visible oracle its ideal full-session TV is `1-2^-744`; a fixed batch meeting a `2^-40` session-abort union bound costs 61,752 candidate scalar multiplications. A fixed batch hides the count only if iterations and failures remain unobservable; it does not make the current arithmetic constant-time or match an honest signer's time distribution. No wall-clock, cache, power, or error-response comparison has been run against a specified honest host. ([Fischlin, Section 4.2](https://opencryptology.org/2023/651/versions/20230511T232127Z.pdf); [dual-layer control](../research/klepto-asa-20261225/DUAL_LAYER_RESULT.md)) [pcc:unverified]

Unordered recovery has a separate throughput and detection cost. A stateless 128-coupon schedule for two-bit chunks needs `128 H_128≈695.44` retained signatures on average, assuming independent uniform indices, before every chunk has appeared; the corresponding ideal two-bit nonce selector averages four candidates per signature. Public linear fountain redundancy can reach rank earlier, but its equations give an observer a consistency test: at 300 public carrier bits and full 256-bit rank, independent honest bits fit some 256-bit payload with probability `2^-44`. The dual-layer control avoids stage framing by keeping public bootstrap equations at 248 and enumerating 256 possible ephemeral encodings; its two secret-keyed payload equations per signature supply enough rows for planted recovery. Its ideal 248-row public bootstrap TV was about 0.00195, but that ideal calculation does not bound the real output distribution. Saved-state forks distinguish studied fixed-ephemeral variants under their specified honest laws; an empty-state reboot is weaker than a saved-state reset experiment. ([ideal rank result](../research/klepto-asa-20261225/BOOTSTRAP_RESULT.md); [dual-layer control](../research/klepto-asa-20261225/DUAL_LAYER_RESULT.md); [Hodges and Stebila, Section 3](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf)) [pcc:unverified]

## Curve history needs an independent observable

SEC 2 v2 defines a public domain-parameter tuple `T=(p,a,b,G,n,h)` and lists eight prime-field curves, including `secp256k1` but **no `secp1024k1`**. The user-pasted working paper supplies an exact, independently defined synthetic `secp1024k1-B` tuple. Its [frozen Rust audit](../research/klepto-asa-20261225/SECP1024_TUPLE_RESULT.md) finds the displayed `G=[2]H`, `[n]G=O`, coordinate, and isomorphism-criterion identities internally consistent; FactorDB has certificate-backed `P` records for the field and stated order. This does not make it a published SEC 2 parameter set or establish when or why its constants were selected. A seed-to-tuple replay can verify a stated recipe, but an undocumented historical choice needs a dated commitment or independent custody record. ([SEC 2 v2, Section 2.1 and Table 1](https://www.secg.org/sec2-v2.pdf#page=8); [tuple audit](../research/klepto-asa-20261225/SECP1024_TUPLE_RESULT.md)) [pcc:unverified]

Dual_EC is an analogy for a generator dependency, not for a hidden solver on the underlying curve: its standardized state and output use two points `P,Q`, and practical exploitation depends on exposed bits and implementation behavior. Checkoway and colleagues tested controlled modified constants; their result does not prove possession of a secret for the historical standardized points. If an inspected signer has no path from such a generator to its nonce, that mechanism has no established effect on its signatures. Conversely, a signer-level hypothesis requires an actual code path, permitted-output holder decoder, and owner-key detection test. A curve-level hypothesis needs a specified secret-assisted algorithm that solves fresh coordinate-only arbitrary targets on the unchanged tuple, with independent solution checks and full setup and query cost against same-target automorphism-aware rho. ([NIST SP 800-90A, Section 10.3.1](https://nvlpubs.nist.gov/nistpubs/legacy/SP/nistspecialpublication800-90a.pdf#page=69); [Checkoway et al.](https://www.usenix.org/system/files/conference/usenixsecurity14/sec14-paper-checkoway.pdf)) [pcc:unverified]

Formally, if the public tuple, signing function, key law, message law, and randomness law are identical, the two resulting signature distributions are identical regardless of the hidden historical narrative for selecting that tuple. **Transcript-only provenance detection then has zero advantage by construction.** That identity neither certifies curve security nor excludes a separate signer substitution. It tells us which evidence to seek: authenticated generation records for history, an arbitrary-target secret computation for a curve weakness, or implementation and transcript evidence for a signer ASA. ([SEC 2 v2, Section 2.1](https://www.secg.org/sec2-v2.pdf#page=7); [BPR14](https://opencryptology.org/2014/438/text)) [pcc:unverified]

### Companion repository and the direction of derivation

By 2026-12-25T16:38:03Z, the inspected `rickmark/curve-walk` default head was [`61229fc`](https://github.com/rickmark/curve-walk/commit/61229fcff367c8c3d134a7abcde627832532d4ee). Its three other branches, [`claude/fips186-dsa`](https://github.com/rickmark/curve-walk/compare/main...claude/fips186-dsa), [`claude/generator-path`](https://github.com/rickmark/curve-walk/compare/main...claude/generator-path), and [`claude/jacobian-order-test`](https://github.com/rickmark/curve-walk/compare/main...claude/jacobian-order-test), each had zero commits ahead of `main` and respectively one, six, and four behind. The current branch set therefore adds no independent, later generation record beyond that head. This is a snapshot of those refs, not a claim about all external archives or future commits `[pcc:unverified]`.

The [README](https://github.com/rickmark/curve-walk/blob/61229fcff367c8c3d134a7abcde627832532d4ee/README.md) and [`generate.py`](https://github.com/rickmark/curve-walk/blob/61229fcff367c8c3d134a7abcde627832532d4ee/generate.py) specify a reproducible *forward* rule from arbitrary pinned octets: search a Solinas-shaped field prime and small coefficient, lift an input-derived abscissa, then double the point. They describe generated parameters as illustrative. Reproducing that rule or verifying the paper's constructed 1,024-bit tuple establishes arithmetic consistency; it cannot reverse the historical arrow and show that the SEC 2 base points were chosen from a particular prepublication input. The paper's exact `S*` and synthetic parent are observable today; the missing falsifier is an independently dated input, rule, and search trace bound to the published parameters before selection `[pcc:unverified]`.

There is also a literal rule mismatch at the synthetic parent. `generate.py` enumerates eligible `b` values in ascending order and chooses the first. The paper's `b=3` and `b=7` curves at the same `p` both satisfy the audited prime-order relations, and `3<7`; that rule would choose at most `3`, not the labeled `b=7` tuple. One could add a rule that selects an isomorphic representative after the prime-order test, but it would be a new selection degree of freedom that must be fixed before seeing the target coordinates. The mismatch falsifies this exact forward rule as a derivation of the labeled tuple; it does not refute the tuple's arithmetic or prove any historical malice. ([companion source](https://github.com/rickmark/curve-walk/blob/61229fcff367c8c3d134a7abcde627832532d4ee/generate.py); [tuple audit](../research/klepto-asa-20261225/SECP1024_TUPLE_RESULT.md)) [pcc:unverified]

The two coefficient order checks are **not independent rarity events**. The tuple audit established that `7/3` is a sixth power in the stated prime field. For any `u` with `u^6=7/3`, the explicit map `phi(x,y)=(u^2 x,u^3 y)` sends `y^2=x^3+3` to `y^2=x^3+7` and preserves the group law. Consequently, once the `b=7` group order is established, the `b=3` group has that same order by isomorphism; multiplying two prime-order-hit probabilities would double-count one algebraic condition. Membership and doubling of the *displayed* points remain separate arithmetic checks, but no prepublication commitment makes them historical evidence. A future claimed curve-level arbitrary-target solver should also transfer across this map: solve fresh coordinate-only targets on `b=3` and their images on `b=7`, including any extra base-point conversion queries and their costs. A failure of a literal constant-byte signer mechanism under that representation change would narrow that mechanism, but would not by itself identify the parameter history. FactorDB rechecked the field [fid 1100000016600703251](https://factordb.com/index.php?id=1100000016600703251) and stated order [fid 1100000016600706019](https://factordb.com/index.php?id=1100000016600706019) as `P` on 2026-12-25T17:06:25Z. ([tuple audit](../research/klepto-asa-20261225/SECP1024_TUPLE_RESULT.md)) [pcc:unverified]

Any surprise probability for the shared block or parent fit also needs a frozen search universe: which curve widths and families were eligible, which divisors and byte framings were tried, how many `c`, `b`, isomorphisms, CRT lifts and upper-subkey indices were scanned, and which success statistic was primary. A probability conditioned only on the final displayed fit does not account for those choices. The current tuple audit measures none of those selection frequencies and should not be cited as a provenance likelihood ratio `[pcc:unverified]`.

## Freeze the next full-transcript falsification test

The next experiment should first specify **two honest interfaces**: a strict `(r,s)` ECDSA endpoint and a separate augmented endpoint whose independently generated 32-byte cover field has a frozen distribution and lifecycle. Pin source commits, parser behavior, key and message laws, seed manifest, observer access to the owner signing key and embedded public key, saved-state fork point, treatment of external randomness, and an explicit failure response before sampling. The candidate must use the same response schema as the chosen honest endpoint. Use fresh independent signer keys and held-out message sets; keep planted secrets withheld until the detector outputs and holder roots are frozen. Include a no-escrow honest arm, raw subgroup arm, full-group Elligator arm, wrong-holder key, erased and reordered signatures, and a snapshot fork after auxiliary state exists. Record the complete bytes, point membership, candidate and inverse-attempt counts, failures, and measured time under matched workloads. Pre-register sample sizes and primary detector advantage, equivalence margin, censoring, and multiplicity rule; do not infer equivalence from a CI that merely includes zero. This protocol tests a *specified* host and still needs an independently verified end-to-end holder decoder before any SETUP claim. ([Young and Yung](https://cryptome.org/2013/09/klepto-crypto.pdf#page=3); [Hodges and Stebila](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf); [FIPS 186-5](https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-5.pdf)) [pcc:unverified]

## Conclusion

The dual-layer 248-signature control delivers an ephemeral through ECDSA pairs and demonstrates planted holder recovery under full reordering for one seed. The decisive next question is whether that mechanism survives owner-known-key, timing, reset, and adversarial exclusivity games under a specified honest signer. The fixed-`E` fork and trial-count-visible model already expose scoped detection paths. The provenance branch remains separable: pin the alleged curve tuple and historical source, then demand either authenticated generation evidence or a secret-assisted arbitrary-target computation. [pcc:unverified]
