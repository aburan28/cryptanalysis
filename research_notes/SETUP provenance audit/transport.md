# Elligator transport and observable-cost audit

## What distribution does full-group Elligator transport establish?

### Takeaway

The abstract Curve25519 Elligator2 canonical-representative bijection is already a published theorem. The remaining mathematical-to-implementation step is to establish that this Rust map, sampler, serialization, and failure rule implement that theorem for every input; a four-case replay is only a fixed correctness control `[pcc:unverified]`.

### Cited Findings

- The original Elligator paper's Theorems 5, 7, and 8 specify the direct map, its two preimages `r` and `-r`, the inverse branches, and an injective restriction to representatives `0..(q-1)/2`; its Curve25519 specialization fixes `q=2^255-19`, `A=486662`, `B=1`, nonsquare `u=2`, and the lower of two square roots. It treats `r=0` as `(0,0)`. — [Bernstein, Hamburg, Krasnova, and Lange, *Elligator*, Sections 5.2–5.5](https://www.shiftleft.org/papers/elligator/elligator.pdf)
- The current Rust `direct` matches the paper's `epsilon=+1` branch with `x=w`, `y=-root`, and `epsilon=-1` branch with `x=-w-A`, `y=root`; `inverse` chooses the paper's corresponding formula by lower versus upper ordinate, handles zero separately, and checks `direct(rep)==point` before admitting an inverse. Its sampler masks three scalar high bits, rejects candidates `>=l`, draws a torsion index from three low bits, and rejects points without an inverse. — [Committed Rust source](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/suite/src/cryptanalysis/klepto_asa/mod.rs)
- RFC 7748 specifies Curve25519's field, Montgomery coefficient, prime-order subgroup order, cofactor eight, basepoint, scalar clamping, and X25519's u-coordinate-only interface. FactorDB returned `P` for `p` [fid 1100000000294462680](https://factordb.com/index.php?id=1100000000294462680) and `l` [fid 1100000001059905418](https://factordb.com/index.php?id=1100000001059905418) on 2026-12-25T15:30:43Z. — [RFC 7748, Section 4.1 and Section 5](https://www.rfc-editor.org/rfc/rfc7748)
- The frozen Rust result reports one published vector, 24 fixed torsion/DH cases, four seeded accepted sampler cases with point attempts `1,2,7,2` and scalar draws `1,2,11,4`, and field-edge tests; it explicitly disclaims population uniformity, timing, and signer-level stealth. — [Committed fixed-control result](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/FULLGROUP_RESULT.md)
- The original paper explains that a proper subgroup is distinguishable from a full cyclic group; Fischlin's later stealth-TLS analysis already suggests a full-group base or adding a low-order point, plus two random high bits, for Curve25519. — [Elligator, Section 2](https://www.shiftleft.org/papers/elligator/elligator.pdf); [Fischlin, *Stealth Key Exchange*, Section 4.2](https://opencryptology.org/2023/651/versions/20230511T232127Z.pdf)

### Inferences

- Conditional on exactly uniform independent `e` in `Z_l` and `T` in the order-eight torsion group, `E=[e]G+T` is uniform on the `8l`-point group. Theorem 8's image has `R=(p+1)/2=2^254-9` points, so inverse rejection accepts with `alpha=R/(8l)`, yields a uniform canonical representative, and needs mean `8l/R` full-point attempts. The scalar sampler's acceptance probability is `gamma=l/2^253`, giving mean `2^256/R` raw scalar draws per retained representative. These are model identities, not measurements of the four seeded cases. — [Elligator, Theorem 8](https://www.shiftleft.org/papers/elligator/elligator.pdf); [RFC 7748](https://www.rfc-editor.org/rfc/rfc7748); [local sampler](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/suite/src/cryptanalysis/klepto_asa/mod.rs) `[pcc:unverified]`
- If two independent pad bits fill the high positions, the one-message encoded-byte support has size `4R=2^256-36`, hence exact total variation `36/2^256` from uniform 256-bit bytes. For `k` independent messages it is `1-(1-36/2^256)^k`; this is the same support-test logic as the paper's Section 2.6. The claim applies only against an honest *uniform-byte cover*, not against arbitrary host-protocol fields. — [Elligator, Section 2.6 and Theorem 8](https://www.shiftleft.org/papers/elligator/elligator.pdf) `[pcc:unverified]`
- Conditioning on invertibility changes the ephemeral scalar law: `Pr[e=t | E in image]=c_t/R`, where `c_t` is the number of the eight torsion translates of `[t]G` in the image. Thus `0<=c_t<=8`, and each scalar has probability at most `8/R`, about twice the unconditioned `1/l`. High marginal entropy alone is not a DH-security proof. — [Elligator image characterization, Theorem 7](https://www.shiftleft.org/papers/elligator/elligator.pdf); [RFC 7748 group parameters](https://www.rfc-editor.org/rfc/rfc7748) `[pcc:unverified]`
- There is a narrow conditional DDH reduction for the *group-valued DH secret*: given a prime-subgroup DDH challenge `(A=[a]G, X=[e]G, Z)`, sample uniform `T`, form `E=X+T`, and run a detector on `(A, rep(E), Z)` only if `E` lies in the Elligator image; otherwise output a fair bit. Its advantage is `alpha` times the detector's conditional advantage, so the latter is at most `Adv_DDH/alpha` under the stated uniform-scalar game. Public `E` does not hide its torsion: since `l` is odd, `T=[l^{-1} mod 8][l]E`, and `X=E-T` is publicly recoverable. This reduction assumes a real auxiliary representative is in the observation interface, a subgroup-DDH premise, and compatible scalar sampling. It does not prove X25519 KDF pseudorandomness, static-holder multi-session security, timing stealth, or ASA security. — [RFC 7748 group and scalar rules](https://www.rfc-editor.org/rfc/rfc7748); [Elligator image theorem](https://www.shiftleft.org/papers/elligator/elligator.pdf) `[pcc:unverified]`

### Gaps

- Independent implementation conformance remains unverified for the entire field, square-root routine, inverse exceptional branches, serialization/padding decoder, and rejection path. The published abstract theorem does not automatically certify a particular BigUint implementation. — [Current fixed-control scope](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/FULLGROUP_RESULT.md)
- The toy holder scalar `40` validates the algebraic torsion cancellation in fixed cases, not the exact RFC clamped-scalar law or a DH/KDF security game. — [Current Rust tests](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/suite/src/cryptanalysis/klepto_asa/mod.rs); [RFC 7748](https://www.rfc-editor.org/rfc/rfc7748)

## What do rejection and timing reveal?

### Takeaway

Ideal byte-law proximity says nothing about the time or work-count law. The current implementation is explicitly variable-time, and the literature already identifies Elligator embedding time as a possible distinguishable feature `[pcc:unverified]`.

### Cited Findings

- Fischlin notes that embedding may create timing-based side channels because it costs more than choosing nonces, and expressly leaves them outside that paper's analysis. — [Fischlin, Section 4.2](https://opencryptology.org/2023/651/versions/20230511T232127Z.pdf)
- RFC 7748 says a fixed field-operation sequence alone does not rule out side channels: memory access, jumps, and arithmetic behavior also matter. — [RFC 7748, Section 5.1](https://www.rfc-editor.org/rfc/rfc7748)
- The Rust helper labels itself variable-time and uses BigUint scalar multiplication, Legendre tests, square roots, inversion, a scalar rejection loop, and a point inverse-rejection loop. Its fixed replay records counts but no wall-clock or hardware trace. — [Committed Rust source](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/suite/src/cryptanalysis/klepto_asa/mod.rs); [fixed-control result](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/FULLGROUP_RESULT.md)
- The existing ECDSA study separately models visible nonce-rejection count as geometric with success `a=2^-b`; against an honest fixed one-candidate count, observing `count>1` has exact one-query distinguishing advantage `1-a`. The study did not measure wall-clock timing. — [Committed ASA result](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md)

### Inferences

- A fixed-work abstraction could reserve `C` masked 253-bit scalar draws per point attempt, `B` point attempts per auxiliary ephemeral, and `L` ECDSA nonce candidates per signature. With `gamma=l/2^253`, `alpha=R/(8l)`, and `a=2^-b`, a union bound on any batch exhaustion across `q` signatures is `q*[B*(1-gamma)^C+(1-alpha)^B+(1-a)^L]`. This is an analytic *failure bound* only; the first-success selection, all branches, failure response, and honest reference must be made observationally compatible to infer timing stealth. — [Elligator's rejection-cost discussion](https://www.shiftleft.org/papers/elligator/elligator.pdf); [Fischlin's timing caveat](https://opencryptology.org/2023/651/versions/20230511T232127Z.pdf) `[pcc:unverified]`
- When the ideal sampler's exact point-attempt count is observable and the chosen honest cover always uses one point attempt, the event `count>1` alone has advantage `1-alpha`. This is a *chosen observation contract*, not a wall-clock result or a comparison with every legitimate host implementation. — [Elligator rejection discussion](https://www.shiftleft.org/papers/elligator/elligator.pdf) `[pcc:unverified]`

### Gaps

- No frozen matched workload measures wall-clock, cache, power, error response, or multi-session timing distributions against a specified honest signer or honest auxiliary-channel implementation. — [Existing evidence boundary](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/FULLGROUP_RESULT.md)
- A fixed number of loop iterations would remove visible count variance only if the count itself is hidden; it does not make the variable-time BigUint and field operations constant-time or equal the honest workload. — [Rust helper](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/suite/src/cryptanalysis/klepto_asa/mod.rs); [RFC 7748 side-channel guidance](https://www.rfc-editor.org/rfc/rfc7748)

## Can the transport appear in a signature-only ECDSA transcript?

### Takeaway

The full-group point encoding addresses the law of an *auxiliary 32-byte field*. It does not supply such a field to a standard ECDSA signature, whose specified output is only `(r,s)`, nor does it establish how a holder receives the independent ephemeral without a detectable protocol change `[pcc:unverified]`.

### Cited Findings

- FIPS 186-5's ECDSA generation algorithm outputs a pair of integers `(r,s)`; its per-message point is an internal computation, not a separately returned independent X25519 point. — [FIPS 186-5, Section 6.4.1](https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-5.pdf)
- The original Elligator paper's own applications transmit encoded curve points, including a Schnorr-style signature with an encoded nonce point `R`; that is a different output alphabet from FIPS ECDSA `(r,s)`. — [Elligator, Section 2.5](https://www.shiftleft.org/papers/elligator/elligator.pdf); [FIPS 186-5](https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-5.pdf)
- The frozen ECDSA evaluator stores `ephemeral_public` as a separate top-level artifact that its decoder reads. The result file correctly treats a newly emitted field on a signature-only API as a one-query syntax distinguisher and leaves a matching honest cover channel unspecified. — [Committed study result](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md)
- Elligator's implementation notes caution that ordinary X25519 key generation should not be used for public points intended for inversion, and that real inverse-map outputs need proper random-looking padding. — [Elligator implementation vectors](https://elligator.org/vectors/)

### Inferences

- For a strict ECDSA `(r,s)` interface, sending `rep(E)` changes message syntax and length, making the auxiliary transport independently detectable even if its bytes are nearly uniform. For an augmented host, the relevant comparison is the joint law of `(r,s,auxiliary bytes, timing, failures, reset behavior)` against that host's exact cover law; the `36/2^256` byte result controls only one marginal. — [FIPS 186-5](https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-5.pdf); [Elligator, Section 2.6](https://www.shiftleft.org/papers/elligator/elligator.pdf); [committed full-transcript analysis](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) `[pcc:unverified]`
- Even when a host has a 32-byte field, its honest law may be a standard X25519 public u-coordinate, a uniform opaque nonce, or a structured protocol value. Uniform padded Elligator bytes are only a valid stealth comparison if that host field is actually uniform bytes with the same parsing and lifecycle. — [RFC 7748 u-coordinate and scalar rules](https://www.rfc-editor.org/rfc/rfc7748); [Elligator, Section 2.6](https://www.shiftleft.org/papers/elligator/elligator.pdf) `[pcc:unverified]`

### Gaps

- No specified honest API in the study carries an independent ephemeral public point. There is no signature-only holder decoder for it, no full-transcript distinguisher benchmark against a concrete augmented host, and no reset-robust unordered framing proof. — [Committed study result](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md)
- The original Elligator paper proves its map's abstract distribution but does not certify this proposed ASA's output law, replay behavior, or asymmetric key-recovery property. — [Elligator, Theorem 8](https://www.shiftleft.org/papers/elligator/elligator.pdf); [local study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) `[pcc:unverified]`
