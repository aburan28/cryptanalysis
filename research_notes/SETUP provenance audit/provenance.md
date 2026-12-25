# Curve parameter provenance and falsification

## What does SEC 2 actually define?

### Takeaway
SEC 2 v2.0 defines named public domain parameters, including `secp256k1`, but not `secp1024k1` or `secp1024k1-B`. A proposed 1024-bit label needs an independently supplied exact parameter tuple and source before it can be tested or attributed. [pcc:unverified]

### Cited Findings
- SEC 2 §2.1 defines a prime-field domain-parameter sextuple `T=(p,a,b,G,n,h)` and restricts the field bit sizes in that edition to 192, 224, 256, 384, and 521. [SEC 2 v2.0, PDF pp. 6–7](https://www.secg.org/sec2-v2.pdf#page=7). [pcc:unverified]
- SEC 2 Table 1 enumerates its eight recommended prime-field curves; its only prime-field Koblitz entry at 256 bits is `secp256k1`. §2.4.1 specifies that curve's sextuple. [SEC 2 v2.0, PDF pp. 7 and 12](https://www.secg.org/sec2-v2.pdf#page=8). [pcc:unverified]
- SEC 2 describes separate Koblitz and seed-derived parameter-selection processes and says a seed for verifiably random parameters **may** be retained for verification. Its statement about resistance to planted trapdoors is a claim about the documented generation process, not an authenticated record of every historical choice. [SEC 2 v2.0 §2.1](https://www.secg.org/sec2-v2.pdf#page=8). [pcc:unverified]

### Inferences
- The SEC 2 list cannot authenticate an alleged `secp1024k1-B` provenance story; absence from this edition neither proves nor disproves a separately defined research curve. Pin its exact `T`, version, author, generation rule, and dated source before mathematical tests. [SEC 2 v2.0 §2.1 and Table 1](https://www.secg.org/sec2-v2.pdf#page=8). [pcc:unverified]
- A reproducible seed-to-curve computation can verify consistency with a **specified** recipe, but cannot by itself establish who selected the seed, whether alternatives were screened, or the historical order of choices. A pre-commitment or independent custody record would address those separate historical claims. [SEC 2 v2.0 §2.1](https://www.secg.org/sec2-v2.pdf#page=8). [pcc:unverified]

### Gaps
- No authenticated generation transcript, seed commitment, or independently sourced `secp1024k1-B` tuple was present in the local study reviewed here. The provenance claim remains untestable at that identity level. [Local study, curve provenance section](../../research/klepto-asa-20261225/RESULT.md). [pcc:unverified]

## What does the Dual_EC analogy establish?

### Takeaway
The known Dual_EC relation is between two points used by a **generator algorithm**. It is a model for an RNG or signer dependency and output-exposure test, not evidence of a secret solver for arbitrary discrete logs on the underlying curve. [pcc:unverified]

### Cited Findings
- The withdrawn 2012 NIST specification defines Dual_EC state and output through scalar multiplication by two points `P` and `Q`; its equations use `s_i=x(s_{i-1}P)` and output derived from `x(s_iQ)`. [NIST SP 800-90A (2012) §10.3.1](https://nvlpubs.nist.gov/nistpubs/legacy/SP/nistspecialpublication800-90a.pdf#page=69). [pcc:unverified]
- Checkoway et al. identify knowledge of the relation between `P` and `Q` as the relevant trapdoor and explicitly condition practical exploitation on sufficient exposed generator bits and implementation behavior. They tested modified implementations with new controlled constants, not possession of a secret for the historical standardized constants. [Checkoway et al., USENIX Security 2014, pp. 319–335](https://www.usenix.org/system/files/conference/usenixsecurity14/sec14-paper-checkoway.pdf). [pcc:unverified]
- NIST announced removal of Dual_EC_DRBG from its revised recommendation and advised users to move to other listed generators. That standards action does not by itself identify who chose the earlier points or prove a trapdoor holder existed. [NIST announcement, 21 April 2014](https://www.nist.gov/news-events/news/2014/04/nist-removes-cryptography-algorithm-random-number-generator-recommendations). [pcc:unverified]

### Inferences
- If an inspected signer never invokes a Dual_EC-like generator or its outputs never influence a signature nonce, the two-point relation has no established causal route to those signatures. If it does invoke one, test the exact code path, exposed output length, reset and reseed behavior, and holder state-recovery experiment. [NIST SP 800-90A §10.3.1](https://nvlpubs.nist.gov/nistpubs/legacy/SP/nistspecialpublication800-90a.pdf#page=69); [Checkoway et al.](https://www.usenix.org/system/files/conference/usenixsecurity14/sec14-paper-checkoway.pdf). [pcc:unverified]
- A scalar relation between two published points exists mathematically in a suitable cyclic group. Merely fitting or asserting one does not show that a standards author knew it, that a real implementation used the paired-point generator, or that the underlying curve admits an arbitrary-target ECDLP speedup. [NIST SP 800-90A §10.3.1](https://nvlpubs.nist.gov/nistpubs/legacy/SP/nistspecialpublication800-90a.pdf#page=69); [Checkoway et al.](https://www.usenix.org/system/files/conference/usenixsecurity14/sec14-paper-checkoway.pdf). [pcc:unverified]

### Gaps
- The local study supplies neither an observed production Dual_EC code path nor a holder relation for historical NIST points; its X25519 escrow is synthetic. [Local study, evidence classification](../../research/klepto-asa-20261225/RESULT.md). [pcc:unverified]

## What observation would discriminate the hypotheses?

### Takeaway
The same public curve tuple, signing code, key law, message law, and randomness law induce the same signature distribution regardless of the historical selection story. Discrimination requires either authenticated generation evidence, a secret-assisted curve computation on arbitrary targets, or an observable signer/RNG deviation tied to code and a decoder. [pcc:unverified]

### Cited Findings
- SEC 2 specifies the public curve through its sextuple; the withdrawn Dual_EC standard separately specifies a point-based generator using `P` and `Q`. These are distinct specifications and causal surfaces. [SEC 2 v2.0 §2.1](https://www.secg.org/sec2-v2.pdf#page=7); [NIST SP 800-90A (2012) §10.3.1](https://nvlpubs.nist.gov/nistpubs/legacy/SP/nistspecialpublication800-90a.pdf#page=69). [pcc:unverified]
- Checkoway et al. show that even an assumed point relation did not alone settle exploitability: exposed bits, output caching, application behavior, and particular implementation paths mattered. [Checkoway et al., abstract and §1](https://www.usenix.org/system/files/conference/usenixsecurity14/sec14-paper-checkoway.pdf). [pcc:unverified]

### Inferences
- **Historical provenance:** verify a dated, independently witnessed seed commitment or generation transcript bound to the exact tuple; a successful replay tests consistency with the recipe but not unauthenticated chronology. [SEC 2 v2.0 §2.1](https://www.secg.org/sec2-v2.pdf#page=8). [pcc:unverified]
- **Curve-level trapdoor:** demand a specified secret-assisted algorithm that solves fresh arbitrary coordinate-only targets on the unchanged tuple, with independently checked solutions and full setup/query cost against same-target automorphism-aware rho. This would be a curve computation; a planted known-scalar witness or special two-point relation is insufficient. [SEC 2 v2.0 §2.1](https://www.secg.org/sec2-v2.pdf#page=7); [NIST SP 800-90A §10.3.1](https://nvlpubs.nist.gov/nistpubs/legacy/SP/nistspecialpublication800-90a.pdf#page=69). [pcc:unverified]
- **Signer/RNG ASA:** verify an actual dependency from embedded state or points to nonce generation, a receiver that recovers withheld state or keys from permitted outputs, and a full-transcript owner-key detector with timing and reset rules pinned. A null result excludes only the inspected version and observation contract. [Checkoway et al.](https://www.usenix.org/system/files/conference/usenixsecurity14/sec14-paper-checkoway.pdf); [NIST SP 800-90A §10.3.1](https://nvlpubs.nist.gov/nistpubs/legacy/SP/nistspecialpublication800-90a.pdf#page=69). [pcc:unverified]
- **Identifiability:** if all public tuple and signer input laws are equal, the signature transcript is the pushforward of the same random inputs through the same signing function, so a transcript-only test has zero advantage between two stories differing only in undocumented past selection. This is a conditional mathematical identity, not a security proof for that curve. [SEC 2 v2.0 §2.1](https://www.secg.org/sec2-v2.pdf#page=7). [pcc:unverified]

### Gaps
- No authenticated provenance record, arbitrary-target secret solver, or production signer/DRBG implementation has been supplied for the alleged `secp1024k1-B` claim. The current evidence cannot choose among historical parameter stories. [Local study, provenance section](../../research/klepto-asa-20261225/RESULT.md). [pcc:unverified]
