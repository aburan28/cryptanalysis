# Formal SETUP and ASA games

## What exactly does the original SETUP definition require?

### Takeaway

Young and Yung define a regular SETUP as a *modified implementation* whose inputs and outputs conform to the original specification, while its outputs permit the holder of a private extraction function to recover secret material and remain computationally indistinguishable to everyone else. Their strong variant adds a particular post-use reverse-engineering guarantee; it is not a synonym for saved-state reset undetectability. [pcc:unverified]

### Cited Findings

- The 1997 paper's Definition 1 requires matching public input and output specifications; efficient use of an embedded public encryption function; absence of the private decryption function from the device; recoverable published secret bits; polynomial output indistinguishability except to the attacker; and inability of others to obtain past or future keys after discovering the implementation. — [Young and Yung, EUROCRYPT 1997, pp. 64–65](https://cryptome.org/2013/09/klepto-crypto.pdf#page=3) [pcc:unverified]
- Definition 2 weakens the indistinguishability clause by exempting the device owner who knows their own private key. This makes an owner-known-key distinguisher decisive for the distinction between a regular and a weak SETUP. — [Young and Yung, EUROCRYPT 1997, p. 65](https://cryptome.org/2013/09/klepto-crypto.pdf#page=3) [pcc:unverified]
- Definition 3's strong SETUP permits users to reverse engineer the device after past use and before future use, yet requires prior/future keys to remain inaccessible and, when the SETUP is applied only to some keys, SETUP and ordinary keys to remain indistinguishable. Its example does **not** give the observer the randomness that produced the historical output. — [Young and Yung, EUROCRYPT 1997, pp. 65–66](https://cryptome.org/2013/09/klepto-crypto.pdf#page=4) [pcc:unverified]
- The same paper calls removal of algebraic output bias “probabilistic bias removal”; a flat output law is therefore a real SETUP design obligation rather than a novelty claim of the present Elligator study. — [Young and Yung, EUROCRYPT 1997, pp. 62–64](https://cryptome.org/2013/09/klepto-crypto.pdf#page=1) [pcc:unverified]

### Inferences

- For an ECDSA signer, the exact public output alphabet must be fixed first. A separate ephemeral point `E` in an evaluator artifact cannot establish Definition 1 if the honest API emits only signature bytes. The present artifact explicitly keeps `E` outside each `(r,s)` record. — [Current study, result and limits](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) [pcc:unverified]
- “Black-box stealth,” “owner-known-key stealth,” “post-use code disclosure,” and “snapshot reset stealth” should be four separately labelled experiments; the last is a later model, not a literal clause in the 1997 strong SETUP definition. — [Young and Yung, EUROCRYPT 1997](https://cryptome.org/2013/09/klepto-crypto.pdf#page=4); [Hodges and Stebila, ToSC 2021, §3](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf#page=8) [pcc:unverified]

### Gaps

- No exact signer implementation and complete honest/subverted public transcript has been fixed for a Young–Yung claim; the current study's planted decoder assumes delivery of `E`. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) [pcc:unverified]
- No reduction shows that disclosure of the embedded public key, code, and historical outputs leaves past/future signing keys inaccessible to everyone except the holder. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) [pcc:unverified]

## Which BPR and later asymmetric/reset games apply?

### Takeaway

BPR14 formally models *symmetric encryption*, not ECDSA signing. Its detection game gives the user ordinary secret keys but withholds the embedded master key; Appendix B gives the detector the deployed asymmetric key. Hodges and Stebila later distinguish type 1 and type 2 asymmetric ASAs and add saved-state reset access, which makes the present count-vector and cached-ephemeral controls relevant but does not certify an attack. [pcc:unverified]

### Cited Findings

- In BPR14, the subverted encryption algorithm takes a user key, embedded master key, message, associated data, state, and user index, returning a ciphertext and updated state; decryptability under the ordinary decryption algorithm is a correctness condition, distinct from output undetectability. The paper explicitly limits its formal analysis to symmetric encryption privacy compromise and leaves other primitives for extension. — [Bellare, Paterson, and Rogaway, CRYPTO 2014, §3](https://opencryptology.org/2014/438/text) [pcc:unverified]
- Its `DETECT` game permits multiple users, a key oracle returning each user's secret key, and chosen encryption queries, but hides the embedded master key from the detector. `SURV` gives that master key to the surveillance adversary while hiding user keys. An observed indistinguishability experiment that omits owner keys is weaker than BPR `DETECT`. — [BPR14, Fig. 1 and surrounding text](https://opencryptology.org/2014/438/text) [pcc:unverified]
- Appendix B replaces a single subversion key with deployed/public and private/extraction keys. Its `DETECT2` gives the deployed key to the detector, while `SURV2` gives the private extraction key to the surveillance adversary. — [BPR14, Appendix B, Fig. 2](https://opencryptology.org/2014/438/text) [pcc:unverified]
- Hodges and Stebila define type 1 as augmented undetectability even when the detector has the embedded key, and type 2 as ordinary undetectability plus non-exploitability by a party that has the embedded key. Their saved-state game allows resetting to **any previously saved state**, without exposing the state bytes; this differs from an initial-state reboot. — [Hodges and Stebila, ToSC 2021, §§1.2, 3 and Fig. 2](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf) [pcc:unverified]
- Their general type-1 transformation from a flexible symmetric ASA assumes a random-bit leak detection property and IND$ public-key encryption; Theorem 5 bounds augmented reset detection by the underlying game plus twice the encryption advantage. Theorem 6's type-2 result also invokes a separate underlying security game. These are prior art, and a proposed signer cannot invoke them merely by using an X25519 public key. — [Hodges and Stebila, ToSC 2021, §6, Theorems 5–6](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf#page=28) [pcc:unverified]
- The same paper explicitly leaves timing outside its formalism and observes that a small rejection limit may still be easy to detect by timing. — [Hodges and Stebila, ToSC 2021, §5.3](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf#page=26) [pcc:unverified]

### Inferences

- A defensible ECDSA adaptation should define `Sign(sk, m; coins)` and `SubSign(sk, ek, m, state; coins)`, the exact emitted bytes (including any host auxiliary field), the allowed chosen-message and reset oracles, whether the detector gets `sk` and `ek`, and a holder recovery game on arbitrary signer keys/messages. BPR's encryption notation cannot simply be relabelled as a signature theorem. — [BPR14, §3](https://opencryptology.org/2014/438/text); [Hodges and Stebila, §6](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf#page=28) [pcc:unverified]
- If claiming type 1, give an augmented detector `ek` and owner signing key `sk`, with adaptive signing queries and saved-state forks; if claiming only type 2, explicitly identify the signature-security/non-exploitation game that an `ek` holder cannot win. The two claims have different obligations. — [Hodges and Stebila, §§1.2, 6](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf) [pcc:unverified]

### Gaps

- No current proof treats the real HMAC selector, X25519 escrow and auxiliary-point carrier as one full transcript in either detection game. The random-function collision coupling covers the signature projection only. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) [pcc:unverified]
- There is no `ek`-only non-exploitation reduction or complete ECDSA signature-security game, and no saved-state proof for a full signer. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) [pcc:unverified]

## How does the local evidence map to those obligations?

### Takeaway

The present record is strongest as a *falsification study*: it gives concrete distinguishers for some full-transcript and reset models, and an idealized small bound for signature-only output. It does not prove Young–Yung regular/strong SETUP, BPR Appendix-B asymmetric detection security, or Hodges–Stebila type 1/type 2 security. [pcc:unverified]

### Cited Findings

| Obligation | Current evidence | Status |
| --- | --- | --- |
| Output conforms to the honest signer API | `E` is delivered separately to the decoder in the frozen evaluator; a signature-only host would expose an extra field. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) | Contradicted for the signature-only interpretation. [pcc:unverified] |
| Owner-known-key output stealth | A conditional random-function collision bound covers the `(r,s)` projection; a raw subgroup source has a measured distinguisher; timing and `E` are not covered. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) | Incomplete, model-conditional. [pcc:unverified] |
| Saved-state reset stealth | The count-vector carrier has a fork distinguisher under the stated bucket model; cached `E` and cloned nonce RNG admit other conditional tests. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) | Contradicted for those specified variants; untested for a new full signer. [pcc:unverified] |
| Holder recovery | Frozen planted recovery succeeds when the independent ephemeral `E` is externally supplied. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) | Component correctness only; not end-to-end recovery. [pcc:unverified] |
| Asymmetric exclusivity after key/code exposure | X25519 is used as an intuition; no reduction rules out recovery by an observer with only `ek`, signer code, and outputs. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) | Missing. [pcc:unverified] |
| Unordered/erased recovery | The study analyzes public fountain redundancy and gives an honest consistency false-positive risk, but the complete `E` bootstrap is unresolved. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) | Missing for the actual full transcript. [pcc:unverified] |

### Inferences

- The next *discriminating* theoretical result is a complete signer/output-alphabet specification with an explicit honest cover law for every auxiliary byte. Then prove or refute augmented chosen-message/reset detection and end-to-end holder recovery in that same law. A further signature-only construction would need to carry every bootstrap bit inside canonical signatures, or state clearly that it targets an augmented host protocol. — [BPR14, Appendix B](https://opencryptology.org/2014/438/text); [Hodges and Stebila, Fig. 2](https://d1kjwivbowugqa.cloudfront.net/files/research/papers/TOSC-HodSte21.pdf); [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) [pcc:unverified]

### Gaps

- A complete candidate signer, independent verifier, and source-backed formal proof are absent, so the exact maximal claim is a set of scoped negative and proof-only component findings. — [Current study](https://github.com/aburan28/cryptanalysis/blob/f277875dccc43361567d0129d2912cf40feb7f31/research/klepto-asa-20261225/RESULT.md) [pcc:unverified]
