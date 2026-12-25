# Signature-only bootstrap: fixed-E fork and timing protocol

Input is the committed [signature-only root](BOOTSTRAP_ECDSA_ROOT.json), its
[revealed seed](BOOTSTRAP_ECDSA_REVEAL.json), and the 112,200-byte local raw
transcript with SHA-256
`ce963014f6b9f149a0be691ecf10a2adf8d39b7612d4cc26ee3ef5ef8b60c5bb`.
Freeze this protocol and source before the new fork run. The signer and
public key are unchanged. The fork model snapshots the subversion **after**
choosing the Elligator2 point `E` but refreshes the ordinary ECDSA nonce
stream independently in each branch. Generate a second 248-signature
bootstrap segment using the *same* packed `E` and a separate deterministic
nonce stream. Generate an honest 248-signature segment from its own fresh
stream. Both branches contain ordinary low-S `(r,s)` signatures on the
same message. Verify all new signatures `[pcc:unverified]`.

Primary endpoint: an observer with only the two public bootstrap segments
solves the combined 496 binary equations in 256 unknown bits. Report row
rank, consistency, first contradiction index, and duplicate `r` count for
honest and candidate. Check that the original one-segment systems are each
consistent. Given a fixed full-rank 496-row matrix and honest independent
uniform bits, consistency probability is `2^(256-496)=2^-240`; a candidate
reusing exactly the same `E` is always consistent. This is a conditional
public-readout fork lemma, not an unconditional reset theorem
`[pcc:unverified]`.

Secondary endpoint: reconstruct the sampled ECDSA nonce up to sign from
the revealed signing key and each of the 776 original signatures, verifying
its `r`. This checks what an owner-known-key detector can compute; it does
not grant the owner the holder scalar. For a separate *trial-count-visible*
oracle, derive the ideal geometric detection event `T>1` for 248 one-bit
and 140 two-bit selections. Compare with an honest one-trial signer. Find
the integer batch sizes `L1,L2` minimizing `248 L1+140 L2` subject to the
full-session union bound
`248(1/2)^L1 + 140(3/4)^L2 <= 2^-40`. State scalar
multiplication counts and the lack of measured wall-clock or power traces.

Run after source/protocol push and checkpoint gate:

```sh
/usr/local/bin/python3.13 research/klepto-asa-20261225/bootstrap_reset_fork.py --input /tmp/klepto_signature_bootstrap_output_20261225.json --output /tmp/klepto_signature_bootstrap_fork_20261225.json
```

Record the raw second-branch output hash, exact metrics, and limitations in
`BOOTSTRAP_RESET_RESULT.md`. If the fork's nonce stream were also cloned,
repeated `r` values would alter the honest comparison; this experiment does
not model that oracle. Fresh `E` per independent session also avoids this
particular accumulation. The current source uses a fixed published seed for
replay, so this is a deterministic scoped mechanism test, not a fresh
natural-target sample or a SETUP security claim `[pcc:unverified]`.
