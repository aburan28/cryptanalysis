# Synthetic ECDSA ASA study: result and limits

The separate [parameterized challenger diagnostic](CHALLENGER_RESULT.md)
reports the frozen `b=1,2,4` output and timing comparison, including raw and
abstract padded byte-channel controls `[pcc:unverified]`.
The [Elligator2 point-source control](ELLIGATOR_RESULT.md) checks the actual
Curve25519 map, a prime-subgroup detector, torsion mixing and X25519 DH
agreement `[pcc:unverified]`.
The [augmented-session control](FULLTRANSCRIPT_RESULT.md) and its
[exhaustive eight-torsion follow-up](TORSION_IMAGE_RESULT.md) found `t=3`
for the implemented Elligator image. The integrated nonzero-ephemeral
sampler therefore has ideal padded auxiliary-byte TV `48/2^256` under the
stated uniform-source and map-bijection assumptions; this is not a
full-transcript stealth claim `[pcc:unverified]`.

All empirical statements here are `[pcc:unverified]`. This is a synthetic,
toy-only component study, not evidence of a deployed signer or a curve-constant
trapdoor. The frozen protocol is in [PROTOCOL.md](PROTOCOL.md); the seed
commitment and environment are in [MANIFEST.json](MANIFEST.json). The output
was frozen in commit `e610f45dd0e93faf8c9bb9c469060ce374c11510` before
the seed was disclosed in [REVEAL.json](REVEAL.json). Its SHA-256 root is
`6965e6b07808975f6413765f4038ce0e4f77eac1ebc6074937a00e967d56d106`.
The result can be regenerated with `python3
research/klepto-asa-20261225/verify_frozen.py`; this checks the root, all
signatures with `cryptography`, both key-recovery controls with a separate
low-pivot eliminator, and the distribution statistics. Replay uses the
disclosed seed, so it is a correctness check rather than a new sample.

## SETUP and ASA criteria

Young and Yung's [SETUP account](https://pure.tue.nl/ws/portalfiles/portal/46913835/801620-1.pdf#page=55)
requires more than extracting a planted key: an output observer must not
distinguish the altered signer, while the holder of an asymmetric trapdoor can
exploit the outputs. The [BPR14 ASA framework](https://opencryptology.org/2014/438/text)
makes the attacker, detector, and state model explicit. These are the games
against which this study assesses two candidate components.

### Prior-art boundary: asymmetric ASA types

[Hodges and Stebila (2021), Sections 1.2 and 6](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf)
already distinguish two asymmetric goals. **Type 1** asks for augmented
undetectability even when the detector has the *embedded* subversion key.
**Type 2** permits that detector to recognize the subversion, but requires
that possession of the embedded key alone does not enable exploitation.
Their generic transformations encrypt a leakable value under a public-key
encryption scheme and feed the resulting ciphertext into a *flexible*
symmetric ASA. In their type-1 transformation, ciphertext bits are leaked
one at a time; Theorem 5 states an augmented reset-detection bound in terms
of the underlying random-bit detection advantage and the encryption scheme's
IND$ advantage. The saved-state transition in that bound needs the separate
check below. Theorem 6 gives a different type-2 bound, including
the underlying primitive's security game. Thus neither public-key wrapping,
nonce rejection sampling, nor a stateless leak index is novel by itself.

Our planted independent-ephemeral experiment instantiates **neither** theorem.
It assumes external delivery of `E` and has no tested full-transcript
detectability game. The Elligator experiment rules out one raw X25519
transport law by a subgroup distinguisher; torsion mixing only removes that
measured fingerprint. To claim type 1, a complete candidate must specify
all bytes and timing visible to an owner who knows the signing key **and**
embedded public key, then bound saved-state reset detection and recovery
under reordered or erased signatures. To claim type 2, it must additionally
show that a party with only the embedded key cannot exploit the signer and
state which signature-security game survives. The current work establishes
planted recovery for a component, not either asymmetric ASA property
`[pcc:unverified]`.

The published generic route also sharpens the bootstrap choice: encrypt the
target value first and leak the ciphertext through a security-analyzed flexible ASA, or
give a complete, separately indistinguishable public-key channel for `E`.
The former is prior art and its sequential ciphertext-bit delivery has an
erasure/reordering and reset-recovery cost; the latter remains open here.
Public linear redundancy on either route retains the consistency
distinguisher below. A new construction would need a new security argument
for its transport and recovery, not just a different curve encoding.

[Ateniese, Magri and Venturi (2018), Section 4.1 and Theorem 1](https://eprint.iacr.org/2015/517.pdf#page=16)
give a more direct signature-only baseline. Their stateless subversion
samples candidate signatures until a secret PRF maps one signature to a
bit/index pair `(v,i)` with `v=sk[i]`, or a trial cap is reached. The holder
of that *symmetric* PRF key reads pairs from unordered signatures and
recovers the signing key by coupon collection. For a 256-bit ECDSA key,
their stated example uses 2,048 signatures and a 15-trial cap for a
recovery lower bound near 0.85, under its PRF and signature-min-entropy
assumptions. Their "secret undetectability" gives the detector the signing
key but **not** the embedded PRF key; their "strong" qualifier means the
subversion is stateless. These are substantial prior results, so
signature-only stateless recovery and subversion-state reset tolerance are
not novel here. Their game does not give the detector the embedded key, as
Young–Yung post-use reverse-engineering protection and Hodges–Stebila
type-1 augmented detectability would require. In the ideal
PRF game, giving a detector both `sk` and the embedded PRF key lets it test
`v=sk[i]`: one-query detection advantage is
`1/4 - 2^(-tau-1)` for trial cap `tau`, up to signature-collision terms.
This also explains why the *public-index* consistency test below does not
apply to their hidden-index construction `[pcc:unverified]`.
Their output game does not charge elapsed time. If candidate-signature
count is visible, its ideal one-output TV from one honest attempt is `1/2`.
For 2,048 outputs, a fixed batch of 51 attempts per output makes the
union bound `2048*2^-51 = 2^-40` on any missed one-bit match, at a cost of
104,448 candidate signing calls. This counts signing calls only; it is
not a full timing, memory, or implementation-cost result
`[pcc:unverified]`.

### Full-group Elligator control

The [stealth-TLS Elligator analysis, Section 4.2](https://opencryptology.org/2023/651/versions/20230511T232127Z.pdf#page=15)
already identifies a full-group base or added low-order point as ways to
avoid the prime-subgroup fingerprint. The [Rust fixed control](FULLGROUP_RESULT.md)
uses rejection sampling for `e` modulo the prime-subgroup order `l`, samples
`T` from the eight-element torsion group, and forms `E=[e]G+T`. The subgroup
and torsion orders are coprime and together cover the full Curve25519 group, so
`E` is uniform over that group *before* Elligator rejection. It rejects until
`inverse(E)` succeeds. The result file gives an algebraic proof sketch that
the direct map is a bijection from canonical representatives to its image;
under that condition, retained representatives are exactly uniform and
independent two-bit padding has byte-law distance `36/2^256`
`[pcc:unverified]`.

This remains a synthetic correctness control, not a completed signer or a
new Elligator claim. Four frozen seeded cases, 24 fixed DH controls, one
published vector, and field edge cases passed in Rust. The image argument
still needs independent verification, and the implementation needs complete
projective and timing costs. For a holder scalar divisible by eight,
`[a]E=[ae]G` because `[a]T=O`; the fixed controls checked that equality.
Conditioning on Elligator success may change the `e` law, so key secrecy
needs its own argument. Uniform representative bytes still do not put `E`
into a signature-only output alphabet; framing and timing remain open
`[pcc:unverified]`.

### Full-transcript detector contract

Fix the honest output alphabet before testing a subversion. In a signature-only
API, one call returns canonical `(r,s)` bytes. In our owner-known-key type-1
test, the detector gets the signing key and embedded subversion key, chooses
messages, and, in the strong reset game, forks a saved state. Define its
observation to include the exact response bytes and any auxiliary field;
add trial count or timing
only when the stated game exposes them. For any projection `pi` of that
observation, `TV(full honest, full subverted) >= TV(pi honest, pi subverted)`.
Below, an event's rate gap is `Delta=P[event|subverted]-P[event|honest]`.
With equally likely hidden arms, guessing advantage over `1/2` is
`|Delta|/2`, while TV uses `|Delta|`.
Thus a small `r`-marginal difference cannot certify full-output stealth
`[pcc:unverified]`.

### Deterministic honest signing changes the game

[FIPS 186-5, Section 6.3.2](https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.186-5.pdf#page=32)
and [RFC 6979, Section 3.2](https://www.rfc-editor.org/rfc/rfc6979#section-3.2)
define deterministic ECDSA nonce generation from the key and message.
For a fixed key, repeated message, fixed hash, and canonical low-S output,
such a host returns the same `r` on every call. A two-query detector asks
for the same message twice and guesses "candidate" when `r_1 != r_2`;
its honest event probability is zero. This is a separate host game from the
uniform-nonce reference used throughout the frozen challenger benchmark.
The frozen raw output, SHA-256
`14907cf14bfde243776cd0b2f62b87d2c9460f1706441e58bb61d192cc7d280d`,
has different first-two `r` values and 1,024 distinct `r` values in each
of its honest and `b=1,2,4` candidate arms. Those are four fixed sample
observations, not population event probabilities `[pcc:unverified]`.

In the earlier *ideal random-function selector* model, let
`a=2^-b` and let `kappa` be the collision probability of one uniform-valid
nonce's `r`. Its two-output coupling bound gives candidate event probability
at least `1-[1+(3-2a)/a^2]kappa`. Since
`kappa<=4/(n-9)`, the event-rate gap against the deterministic host is at
least `1-36/(n-9)`, `1-164/(n-9)`, and `1-2948/(n-9)` for `b=1,2,4`
respectively; equal-prior guessing advantage is half that gap. These are
model-conditional bounds, not a proof for the fixed HMAC implementation.
An owner who knows the signing key and exact deterministic algorithm can
also compute the expected signature from one message. If the honest host
uses a counter, extra entropy, or a randomized nonce law, its own output
distribution must replace this deterministic reference. The result rules
out stealth of the studied rejection selector under this deterministic
host, not every possible signer substitution `[pcc:unverified]`.

In the frozen evaluator, each signature record contains only `r,s`, while
`ephemeral_public` is a separate top-level artifact field read by the
decoder. If that field were sent by a signer whose honest interface returns
only a signature, a one-query syntax/length test would distinguish perfectly.
If a host protocol already has an auxiliary point field, its *honest cover
law* must be fixed instead. Under the frozen uniform-representative cover,
the raw X25519 Elligator arm's subgroup detector scored `512/512` against
`62/512` for cover, an observed event-rate gap of `0.8789` and equal-prior
guessing advantage `0.43945` on those samples.
Torsion mixing removed this one observed detector, not the obligation to
compare the full auxiliary-field law `[pcc:unverified]`.

If candidate count is observable and honest signing uses one valid candidate,
the rejection selector's `Geom(a)` law gives exact one-query TV `1-a` by the
test `count > 1`. Fixed `L>1` work changes this count law to a point mass at
`L`, whose TV from the one-candidate reference is one; it only removes
variance. Wall-clock timing with noise needs measured distributions rather
than that exact count result `[pcc:unverified]`.

Saved-state behavior depends on when an auxiliary ephemeral is sampled. In an
augmented host where honest cover `E` is fresh on each call, but the
subverted signer caches one `E` across calls, fork a snapshot after the cache
is populated and compare the next two `E` outputs. Equality has probability
one in the cached arm and `kappa_E=sum_e Pr[E=e]^2` in the fresh-cover arm,
giving event-rate gap `1-kappa_E` and guessing advantage
`(1-kappa_E)/2`. If both arms cache `E` in the saved
state, this particular test has no advantage. The lifecycle and cover law
must therefore be part of any reset claim `[pcc:unverified]`.

The nonce-randomness boundary matters independently of `E`. If a VM snapshot
clones the subverted candidate generator and selector state, two forks asked
to sign the same message return the same low-S signature. Against an honest
reference with *fresh external* uniform valid nonces on each fork, an equal
signature occurs with probability at most the equal-`r` probability
`4/(n-9)`, so this equality test has event-rate gap at least
`1-4/(n-9)` and guessing advantage at least
`(1-4/(n-9))/2` on the
tested curves. If the honest reference also clones a deterministic DRBG,
the same test may have no differential advantage. A reset experiment must
state which randomness is inside the snapshot `[pcc:unverified]`.

Raw Elligator2 representatives confined to `[0,(p-1)/2]` for
`p=2^255-19` are readily distinguishable from uniform 256-bit strings. Their
support has `2^254-9` values, so the exact total variation distance is
`1-(2^254-9)/2^256 = 3/4+9/2^256`. A point encoding alone does not flatten
this range; any proposed full-string transport needs an explicit, reversible
randomization and a test of its actual output law. This calculation does not
say that the present ECDSA component uses raw representatives: it does not.

Fixed two-bit sequential framing loses its position after deletion or
reordering. A stateless coupon schedule can use a public nonce-derived index
for each of 128 two-bit chunks; under independent uniform indices it needs
`128 H_128 = 695.44` retained signatures on average to visit every chunk,
about `5.43` times the ordered 128-signature count. At a two-bit acceptance
predicate it also needs four nonce candidates per signature on average, or
about 2,782 candidates for the coupon schedule. Packet loss multiplies this
expectation by `1/(1-loss rate)` under independent erasure. A random linear
row schedule avoids the coupon-collection requirement: 256 uniform GF(2)
rows need `256 + 1.6067...` rows on average for full rank. This is only a
rank/throughput calculation; row transport and asymmetry still need a game.

A public random index can avoid direct sequential-reset replay, but its
repetitions create evidence. In an ideal coupon carrier, each output exposes an
independent uniform index `J` among `L` chunks and a visible `b`-bit symbol
`Y`; the candidate always sets `Y=C[J]` for one fixed payload `C`, while
honest `Y` values are independent uniform symbols conditional on the indices.
For any observed index sequence of length `m` with `D` distinct indices,
the public test "all symbols at equal indices agree" always accepts the
candidate and accepts honest output with exact probability
`2^(-b(m-D))`. With `L=128`, `b=2`, and all coupons seen after `m=696`
signatures, this conditional honest probability is `2^-1136`; the expected
coupon-completion time is `695.44` signatures. The displayed probability
is **conditional on that index sequence**, not a tail probability at the
random stopping time. With an `s`-trial capped selector, if a miss returns a
uniform one of the other `2^b-1` symbols, each repeated-index pair agrees
with probability `q^2+(1-q)^2/(2^b-1)` for
`q=1-(1-2^-b)^s`, versus `2^-b` for honest independent symbols.
This is a scoped negative for a *publicly readable* stateless repair under
the stated index and error laws. It does not apply directly when only the
holder can read the payload symbol or when index and symbol laws differ
`[pcc:unverified]`.

A naive *public* fountain code for the 256-bit ephemeral is itself a
black-box distinguisher. Let `M` be its public `m x 256` GF(2) row matrix of
rank `r` and let the observable carrier bits be `y`. The encoded transcript
satisfies `y=M E`; under the ideal honest model of independent uniform
carrier bits, the probability that *any* `E` satisfies those same equations
is exactly `2^(r-m)`. At 150 signatures and two bits each, `m=300` and
full rank `r=256` give honest false-positive probability `2^-44` for the
public consistency test. Even after ten erased signatures, `m=280` gives
`2^-24` at full rank. This is a scoped negative for public linear redundancy,
not an impossibility result for a holder-keyed or computationally hidden
channel `[pcc:unverified]`. It explains why near-threshold fountain recovery
alone does not establish SETUP output indistinguishability.
Keying the redundant equations would defeat this *public* consistency test,
but the present key is `K=X25519(e,A)`: the holder needs the ephemeral `E`
before computing `K`. A claim that the same hidden key protects delivery of
`E` must specify an independent bootstrap or a complete public-key channel;
otherwise it assumes the value it is trying to deliver. This is a design
obligation, not a general impossibility theorem.

## Saved-state reset falsification

For the prior q=256, N=117 count-vector carrier, a snapshot taken after the
first carrier retains at most 116 target buckets. Cloning it 512 times with
fresh nonce randomness yields at most 116 distinct buckets even if the signer
reshuffles its remaining urn. An ideal honest independent-uniform bucket
source satisfies the same condition with probability at most
`C(256,116)(116/256)^512 < 2^-334.65`. A fixed continuation is even easier:
two forks agree with probability one versus `1/256` in the ideal model. These
are mathematical bounds under stated bucket assumptions, not empirical
indistinguishability claims for real ECDSA `[pcc:unverified]`. Rebooting a
device from an empty state does not test this saved-state game. The reset
distinction follows the concern in [Hodges and Stebila's reset study](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf).

### A reset-game transition in the published type-1 construction

This is a **provisional proof-gap finding**, not a claim about a deployed
signer. In [Hodges and Stebila (2021), Figures 2, 7, 8, 15, 16 and Theorems
2 and 5](https://d-nb.info/1240924720/34), `Reset(j)` restores a previously
saved subversion state. Their type-1 state includes both a public-key
ciphertext and the index of its next carrier bit. The Theorem 5 hybrid
replaces that ciphertext with a uniform string, then identifies the result
with a game that samples a *fresh* uniform leak bit on each oracle call.
That identification does not preserve a saved-state fork: uniform bits at
distinct positions are independent, but reading the same position of one
restored string twice gives the same bit.

A three-output detector in the paper's augmented game calls the algorithm
twice, invokes `Reset(1)` to restore the state after output 1, then calls it
again. The second and third outputs therefore target the same ciphertext
bit. For the concrete Figure 7 construction, the detector queries the public
random oracle `H` on outputs 2 and 3 and guesses "subverted" when those
bits agree. Assume ciphertext length at least two, fresh encryption coins
after the fork, no candidate-ciphertext collisions, and independent ideal
hash bits. In the honest arm, agreement has probability `1/2`. With an
`s`-trial rejection cap, one output matches its targeted bit with probability
`q_s = 1 - 2^-s`; agreement across the two forks has probability
`q_s^2 + (1-q_s)^2`. The game's advantage convention is half the difference
in these event probabilities. Exact enumeration of the `2^(2s)` candidate-bit
pairs gives:

| Trial cap `s` | Subverted agreement | Detection advantage |
| ---: | ---: | ---: |
| 1 | `1/2` | `0` |
| 2 | `5/8` | `1/16` |
| 4 | `113/128` | `49/256` |
| 8 | `32513/32768` | `16129/65536` |

The detector makes its two random-oracle queries only *after* outputs 2 and
3, so it has no prior queries. If each fresh honest encryption has
min-entropy at least `eta`, couple the at most `3s` candidate ciphertexts
to distinct ideal-oracle inputs. A union bound puts coupling failure at
`epsilon <= C(3s,2) 2^-eta`; the honest outputs 2 and 3 collide with
probability at most `2^-eta`. Therefore the actual game advantage is at
least `(q_s^2 + (1-q_s)^2 - 1/2 - epsilon - 2^(-eta-1))/2` whenever this
quantity is positive. For `s=4`, this is at least
`49/256 - (133/4) 2^-eta`. The detector uses three encryption-oracle
calls and two random-oracle queries, whereas Theorem 2's stated upper
bound for these counts is `2 Adv_IND$(PKE) + 90 2^-eta`. The reset test
does not use the ciphertext's distribution: either value of the repeated
bit gives the same agreement probability. Thus negligible PKE IND$ advantage
and large `eta` cannot account for this constant gap under the written game
`[pcc:unverified]`.

An abstract countermodel also isolates the generic Theorem 5 transition.
Let the honest algorithm return a uniform string from an even-size set,
and let a stateless `fSub` use a secret balanced predicate `F_k` to select
outputs whose predicate bit equals its requested leak bit, with the same
`s`-trial cap. The embedded-key holder reads `F_k(y)` from each output.
When the comparison game independently samples a uniform leak bit on
every call, averaging over that bit gives exactly independent uniform
honest outputs, even after a reset. In `Gamma_1`, a fork after output 1
requests the same saved ciphertext bit twice, so the holder's two predicate
bits have the table's agreement bias. A keyed pseudorandom balanced
predicate supplies the usual hidden-key interpretation; the stated gap in
the *augmented* game already holds for a fixed balanced predicate. Thus the
written `Pr[L1]=Pr[L2]` step in Theorem 5, and the analogous
`Pr[G1]=Pr[G2]` step
in Theorem 2, appear invalid for the stated saved-state reset oracle. This
does **not** refute a no-reset version, the type-2 construction, or every
possible asymmetric ASA. Independent review should check the game parsing
and collision correction before treating this as a corrected theorem or
formal disclosure `[pcc:unverified]`.

More generally, suppose a saved state fixes one bit `B`, the augmented
detector can read a bit from each output using the embedded key, and two
fresh continuations from that state each read `B` correctly with probability
`q`, independently conditional on `B`. If honest readouts are independent
unbiased bits, the equality test has detection-game advantage
`(q-1/2)^2`. This is a conditional *public-readout* reset lemma, not an
impossibility theorem for holder-secret readouts. The X25519-keyed ECDSA
component has no completed `E` transport or full reset game, so this lemma
neither certifies nor falsifies its end-to-end stealth `[pcc:unverified]`.

## Independent-ephemeral leakage component

The component assumes an independent X25519 ephemeral public point `E` has
already reached the holder. For each candidate ECDSA nonce, it compares two
HMAC bits under `X25519(e,A)` with two public `r`-derived GF(2) row parities of
the signing scalar, accepting on a match. The signer has an independent `e`;
using the ECDSA nonce as the DH ephemeral would let an owner who knows the
signing key reconstruct the nonce and test the selection rule.

There is a limited ideal-model reason to study this `r`-only selector despite
the negative transport result. Fix a signing key and message. Selection is a
predicate of `r` alone, so the conditional law of the final low-S `s` given
`r` is exactly the honest law, even for a detector that knows the signing
key. In a separate idealization with `M` equally likely possible `r` values
and an independent random-function acceptance bit of probability
`p=2^-b` at every `r`, the accepted set is an exchangeable random subset.
Conditional on all `q` emitted `r` values being distinct, their ordered law
equals the honest uniform law. A conservative total-variation bound is
`q(q-1)/(pM) + q(q-1)/(2M) + exp(-pM/8)`, using a lower-tail bound on the
accepted-set size. This is only an identity/bound in the stated ideal model
`[pcc:unverified]`. Real ECDSA `r` is not exactly uniform, a fixed HMAC key
is not a random function, and the publicly transmitted ephemeral and timing
remain in the detector's view. A computational SETUP argument would have to
replace each idealization and establish holder exclusivity under an explicit
X25519 and PRF assumption.

An alternative coupling removes the *uniform-`r`* assumption while still
idealizing the selector as one independently random Bernoulli-`a` bit per
distinct `r`, where `a=2^-b`. Let `P` be the honest `r` law for a fixed
key and message, and `kappa=sum_r P(r)^2` its collision probability.
Couple the rejection sampler with one using fresh independent acceptance
coins for every candidate. Until a candidate `r` repeats, the samplers
agree; the fresh-coin sampler emits exactly independent honest `P` values.
Its candidate count `N` to emit `q` signatures is negative binomial, with
`E[N(N-1)]=q(q+1-2a)/a^2`. A union bound therefore gives
`TV <= min(1, q(q+1-2a) kappa/(2a^2))` for the *ordered `r` transcript*
in this random-function game. Because selection depends only on `r`, the
same bound extends to the ordered `(r,s)` transcript for that fixed key
and message: the conditional law of `s` given `r` is unchanged. For either
tested curve, the field modulus is less than twice the subgroup order, so
each `r` has at most two possible
abscissae and four nonce points. Excluding `r=0` and `s=0` removes at most
eight nonce scalars, so `kappa <= 4/(n-9)` for uniform valid nonces and
subgroup order `n`. The resulting bound is below `6.24e-72` for
`q=150, b=2`, and below `4.65e-69` for `q=1024, b=4`, on either tested curve.
This is a proof-only, model-conditional upper bound
`[pcc:unverified]`; it does not cover a fixed HMAC, an emitted `E`, retries
visible in timing, or deterministic honest nonces.

The same collision argument extends to an owner-known-key detector choosing
each next message from the signatures already observed. For every message
`m`, independently sampled valid nonces give a candidate law `P_m` with
`max_r P_m(r) <= 4/(n-9)`. In a lazy-sampled random-function selector, every
previously unseen `r` gets a fresh independent acceptance coin. Until any
candidate `r` repeats across *all* calls, the interactive chosen-message
signature transcript is identical to honest randomized signing. Each later
candidate has conditional collision probability at most `4/(n-9)` against
any one earlier candidate; the fresh-coin candidate count still has the
negative-binomial factorial moment above. Thus the same displayed bound
holds with `kappa` replaced by `4/(n-9)` for `q` adaptive calls. This is a
proof-only ideal game with fresh independent nonce coins, no emitted `E` or
timing, and no reset of the nonce generator `[pcc:unverified]`.

The same coupling makes the **hidden-ephemeral bootstrap gap** precise. In
this ideal game, sample the signing key `d`, the holder's master secret `a`,
and the selector function `F(r)` independently; give the holder `a`, its
public point, the signing public key, and the ordered signatures, but neither
`E` nor any oracle for `F`. For every fixed `d,a`, acceptance at a previously
unseen `r` is an independent `2^-b` coin. The joint holder view is therefore
within the displayed collision bound of its view of honest randomized
signing. By data processing, *any* holder decoder using only that view can
raise its probability of a correct-key output over its honest-game
probability by at most the same bound. Thus merely possessing `a` cannot
bootstrap the planted decoder from a signature-only transcript in this
model. This is a proof-only scoped negative `[pcc:unverified]`: actual
`K=X25519(e,A)` and HMAC have not been reduced to an independent random
function, and an emitted `E`, key-oracle access, timing, later state
disclosure, or nonce-generator reset changes the observation game.

### Static same-curve DH bootstrap: a detectable repair

One signature-only repair would replace the independent, untransmitted `E`
with the signer's *existing* secp256k1 secret. Let `Q=[d]G` be the ordinary
ECDSA public key and `A=[a]G` the embedded holder public key on that same
curve. The signer can compute `K=H(x([d]A))`, and the holder can compute the
identical key as `H(x([a]Q))` without an extra output field. Reuse the
two-bit row selector, accepting a valid nonce only if
`F_K(r)=L_d(r)`, where `L_d(r)` is the public row function evaluated at the
secret scalar `d`. This is an algebraic bootstrap proposal, not an
implemented or validated attack `[pcc:unverified]`.

It fails the owner-known-key detection game for this selector. The owner
knows `d` and the embedded `A`, so they compute the same `K` and check the
predicate on any returned signature. In the ideal independent random-function
game, the candidate passes with probability one; one honest randomized
signature passes with probability `u=2^-b`, even when its `r` law is
nonuniform. The one-query detector therefore has event-rate gap `1-u`
and guessing advantage `(1-u)/2`: `1/4`, `3/8`, or `15/32` for
`b=1,2,4`. This is a scoped failure of
[Young–Yung regular SETUP's owner indistinguishability](https://cryptome.org/2013/09/klepto-crypto.pdf#page=3)
and the owner-known-key type-1 ASA game, not an impossibility theorem for
all signature-only constructions. It may be considered only under a weaker
detector model, and its holder recovery, exclusivity, real-HMAC behavior,
timing, and resets remain untested. FactorDB returned `P` for secp256k1
subgroup order [fid 1100000000497304883](https://factordb.com/index.php?id=1100000000497304883),
fetched 2026-12-25T17:10:33Z. ([Hodges–Stebila, Section 1.2](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf))
`[pcc:unverified]`.

### First-signature nonce point: the same owner test returns

A closer analogy to [Young–Yung's two-output DH construction](https://cryptome.org/2013/09/klepto-crypto.pdf#page=5)
takes a first signature with an independent uniform valid nonce in both
arms and uses its nonce point `R_1=[k_1]G` as the public bootstrap. The
signer could derive `K=H(x([k_1]A))` for the holder point `A=[a]G`. The
holder sees `r_1=x(R_1) mod n` and can compute candidates for the same key
from `[a]R_1`: on secp256k1, `p<2n`, so the only possible field abscissae
are `r_1` and, when below `p`, `r_1+n`. Each valid abscissa has two point
signs with the same DH abscissa. Thus at most two key candidates need
testing; the second abscissa is even possible only when `r_1<p-n`. For a
first *uniform valid* nonce, that small-`r_1` event has probability at most
`4(p-n)/(n-9)` by counting at most four nonce points per residue and at
most eight excluded invalid scalars. This is a key-agreement sketch, not a
working holder decoder or an experiment `[pcc:unverified]`.

The owner does not face that ambiguity. From a valid low-S signature on
message hash `z_1`, the owner who knows `d` computes
`k_hat=(z_1+r_1*d)/s_1 mod n`; low-S normalization makes `k_hat` either
`k_1` or `-k_1`. Hence `x([k_hat]A)=x([k_1]A)` exactly, and the owner
recovers `K`. If a later signature is selected by the same known-key row
predicate `F_K(r)=L_d(r)`, the owner checks it with one query. In the ideal
independent random-function game, this two-signature detector again has
event-rate gap `1-2^-b` and guessing advantage `(1-2^-b)/2`, or `3/8`
at two bits per selected signature. The actual
fixed-HMAC advantage has not been measured. Young–Yung explicitly require
that their strong DH device **not output its chosen exponents**; ECDSA
reveals the signing nonce to its owner once `d` and the signature are known.
This rules out transferring that particular exponent-hiding argument to this
row-selector bootstrap, not all ECDSA kleptographic designs. FactorDB
returned `P` for secp256k1 field [fid 1100000000625901502](https://factordb.com/index.php?id=1100000000625901502)
and subgroup order [fid 1100000000497304883](https://factordb.com/index.php?id=1100000000497304883),
fetched 2026-12-25T17:13:31Z–17:13:32Z. ([Young–Yung, Section 3.3](https://cryptome.org/2013/09/klepto-crypto.pdf#page=8))
`[pcc:unverified]`.

The reconstruction extends to any fixed collection of earlier signatures
under the same known `d`: for each `(z_j,r_j,s_j)`, compute
`k_hat_j=(z_j+r_j*d)/s_j mod n`. Every shared key built only from public
inputs and the x-coordinates `x([k_j]A)` is then exactly owner-computable,
because `k_hat_j=+/-k_j` and elliptic-curve negation preserves x. A scheme
using full signed points may leave one sign choice per normalized signature;
this argument alone does not prove that every such scheme is detectable.
An independent hidden scalar `e` escapes this reconstruction, but its
public point still needs an honest-format transport before the holder can
use it. This is a scoped algebraic obstruction to nonce-derived x-only
escrow, not a general impossibility result for signature ASAs
`[pcc:unverified]`.

The [post-reveal verifier](verify_frozen.py) now replays the existing frozen
nonce stream and checks that formula against every retained synthetic
signature. On secp256k1, `k_hat` equals the sampled nonce 74 times and its
negation 76 times; on P-256, the counts are 82 and 68. For all 300 cases,
the verifier confirms the signature `r` and equality of the ECDH
x-coordinate against the fixed control point `A_3=[3]G`. The original
frozen output root remains
`6965e6b07808975f6413765f4038ce0e4f77eac1ebc6074937a00e967d56d106`.
This is a deterministic correctness replay after seed reveal, not an
independent sample or an end-to-end SETUP test `[pcc:unverified]`.

| Frozen arm | Valid signatures | Candidates | Rank | Reverse + 10 erasures | Wrong master |
| --- | ---: | ---: | ---: | --- | --- |
| secp256k1 | 150 | 588 | 256 | Recovered public key | Failed public-key check |
| P-256 | 150 | 608 | 256 | Recovered public key | Failed public-key check |

These are planted correctness controls `[pcc:unverified]`. The independent
verifier checks all 300 signatures with a library and solves with a different
pivot order. The wrong master has rank 255 on secp256k1 and 256 on P-256, but
neither yields the signing public key. No key material from external systems
was used.

On one exploratory secp256k1 sample of 4,000 honest and 4,000 selected `r`
values, the 32-bin `r mod 32` histogram difference was `0.04475`, chi-square
`p=0.82138`; the two-sample KS statistic on `r/n` was `D=0.01475`,
`p=0.77110` `[pcc:unverified]`. The histogram difference is a finite-sample
statistic, not population TV. These tests have no pre-registered power against
all distinguishers; non-rejection does not establish equivalence. The selector
did not constrain nonce magnitude or reveal a bounded nonce error, so no HNP
lattice advantage follows.

The ideal two-bit selector has geometric mean four trials per signature.
If trial count is visible, a one-query test of whether it exceeded one has TV
`3/4` against a fixed one-trial signer. A constant-work batch of 114 candidates
per signature gives a union-bound failure below `2^-40` for 150 signatures,
at 17,100 candidate scalar multiplications; it also needs a defensible
failure rule and reset-safe randomness. The frozen run measured candidate
counts, not wall-clock timing, cache behavior, or production stealth.

## Curve-constant provenance and falsification

A static curve-parameter hypothesis and a signer-level ASA have different
observables. A signer ASA can change nonce selection while preserving the
published curve and group law; its tests require signer/RNG code, signatures,
state-reset access, and a holder decoder. A curve-constant trapdoor would need
specified secret generation evidence or an algorithm that uses the alleged
secret to solve fresh coordinate-only arbitrary-target discrete logs on the
unchanged public curve, with verified points, growing sizes, full cost, and
stronger baselines. Published constants and ordinary signatures alone cannot
identify a historical secret derivation or distinguish a malicious signer from
an honest one with the same curve parameters. The cited [SEC 2 edition](https://www.secg.org/sec2-v2.pdf)
does not define the synthetic label `secp1024k1-B`; no security conclusion
about that label is licensed here. The user-pasted working paper does,
however, define a complete **synthetic** `secp1024k1-B` tuple. The
[frozen Rust tuple audit](SECP1024_TUPLE_RESULT.md) checks its displayed
points, generator doubling, stated order, and polynomial-coordinate
identities; this resolves the tuple's internal-coherence question under one
arithmetic backend, not its SEC 2 attribution or historical selection.
The X25519 anchor is therefore a hypothesis
to test against an implementation, not a demonstrated weakness in Curve25519
or any SEC curve `[pcc:unverified]`.

### Provenance observables and decision tests

There is a simple conditional identifiability limit. Fix the complete public
tuple `C=(p,a,b,G,n,h)`, a signing algorithm `Sign_C`, and the same key,
message, and randomness laws. Two different historical stories about how
`C` was selected then induce *identical* signature-transcript distributions.
No transcript-only test can distinguish those stories under these conditions.
This identity does not establish that `C` is secure `[pcc:unverified]`. It says that a claim of
hidden provenance needs either authenticated generation evidence or a
trapdoor-enabled computation that changes an observable outcome.

| Hypothesis | Required observable | What a negative test can establish |
| --- | --- | --- |
| Signer/DRBG ASA | A concrete code path from an embedded public point or secret state into nonce selection, plus a holder decoder and owner-key detection experiment | Absence of that path rules out the *inspected implementation and version*, not every signer using `C`. |
| Dual_EC-style point relation | An actual generator using both public points, exposed generator output, and state-prediction advantage from a supplied secret relation | If the implementation never invokes that generator, this particular mechanism has no causal path to its signatures. |
| Underlying-curve trapdoor | A specified secret-assisted algorithm solving fresh coordinate-only arbitrary targets on the unchanged tuple, with full setup/query cost against same-target rho | Failure on a finite control or holdout is a scoped negative; it cannot disprove every possible secret algorithm. |
| Historical parameter derivation | A dated generation transcript, seed commitment, or independent custody record bound to the exact tuple | Missing records leave provenance unresolved; a fitted relation alone does not identify the generator. |

The [historical NIST Dual_EC_DRBG specification](https://nvlpubs.nist.gov/nistpubs/legacy/SP/nistspecialpublication800-90a.pdf#page=70)
defines state transitions using points `P` and `Q` and truncated output. Its
potential point-relation escrow belongs to that *generator algorithm*; it is
not evidence that the underlying elliptic curve has a secret ECDLP solver.
[BPR14](https://opencryptology.org/2014/438/text) formalizes key-aware
detection for symmetric encryption, while
[Ateniese–Magri–Venturi](https://eprint.iacr.org/2015/517.pdf)
give signature-specific subversion games. The former cannot be applied to
ECDSA signatures without stating the changed oracle, key knowledge, reset,
and observation rules. Finally, [SEC 2 v2](https://www.secg.org/sec2-v2.pdf)
enumerates its recommended curves and defines `secp256k1` by a precise
sextuple; it lists no `secp1024k1`. Any proposed `secp1024k1-B` test must
start by pinning its actual tuple and source, not assuming SEC 2 provenance.
For the pasted paper, that input step is now pinned by
[the deterministic audit protocol](SECP1024_TUPLE_PROTOCOL.md). FactorDB
returned certificate-backed `P` for its field modulus,
[fid 1100000016600703251](https://factordb.com/index.php?id=1100000016600703251),
and stated order,
[fid 1100000016600706019](https://factordb.com/index.php?id=1100000016600706019),
rechecked 2026-12-25T16:33:23Z. The Rust control found no tuple-level
contradiction; an historical-origin or secret-shortcut claim still needs its
own independent observable `[pcc:unverified]`.

The companion's forward `generate.py` selects the smallest prime-order
coefficient. Since the paper's audited `b=3` and `b=7` curves share the
stated prime order at its chosen field, that literal rule cannot select
the labeled `b=7` tuple without an additional isomorphism normalization.
This is a scoped rule mismatch, not a historical or security verdict
`[pcc:unverified]`.

## Evidence classification and publication block

The Elligator range and reset calculations are identities/model bounds. The
two-curve recovery and Elligator2 DH agreement are planted component checks.
The prime-subgroup fingerprint is a natural structural mechanism in the
synthetic point-source game. Both the 4,000-per-arm
two-bit diagnostic and the separate 1,024-per-arm parameterized diagnostics
are inconclusive for full output indistinguishability. There is no natural
deployed-system finding, end-to-end asymmetric SETUP, E transport, owner-key
detection proof, saved-state resistance, or curve-constant break.

The repository's artifact policy keeps raw outputs in its S3 artifact store.
Uploading this 581,572-byte frozen JSON to
`s3://setec-astronomy-artifacts/store/sha256/69/6965e6...` is blocked:
`artifacts.py push` received S3 `403 Forbidden` on `head-object`, and a
write-once `put-object --if-none-match '*'` received `AllAccessDisabled`.
The raw file was removed from the PR tip; the frozen commit and SHA-256 root
remain in Git history, and the disclosed seed plus source regenerate it.
The draft PR remains blocked on artifact-store access. The repository-wide
`benchrec.py gate` also fails on the pre-existing
`benchmarks/records/20261104T0352Z-descent-walks-k0n53.json`, whose commands
3 and 4 lack successful integer exit codes. Neither unrelated record nor
third-party repository has been edited.
