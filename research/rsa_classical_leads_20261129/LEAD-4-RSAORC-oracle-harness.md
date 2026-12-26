# LEAD-4 — RSAORC: RSA padding and timing oracle harness

- **Date frozen:** 2026-11-29. **Status:** preregistered; not run.
- **Kind:** reusable instrument plus a measured comparison against the lab's
  current practice (hand-written per-library proofs of concept).
- **Scope guard:** lab-operated loopback servers with throwaway test keys
  only. No network target, no third-party service, no production key. Any
  finding in a public library follows the disclosure practice of
  workspace:`docs/notes/rustls-go-crypto-audit-20261121.md` (details held
  until upstream is told).

## Mechanism

- **Bleichenbacher 1998** (PKCS#1 v1.5): an oracle that says whether
  c·sᵉ mod N decrypts to a conformant padding narrows the plaintext interval
  by a factor about 2 per accepted query; Bardou–Focardi–Kawamoto–Simionato–
  Steel–Tsay 2012 cut the query count to about 10⁴–10⁵ for a 2048-bit key
  with a strong oracle.
- **Manger 2001** (OAEP): the "y ≥ B" check leaks one bit per query; about
  1,100 queries for 1024-bit.
- **Marvin 2023** (Kario): the same oracles reappear as timing differences in
  the decryption and error paths of most TLS and library implementations
  even after the 1998 fixes; detection is a statistical test over timing
  classes of crafted ciphertexts.

## Why it is a lead here

The 2026-11-21 audit found two confirmed JWE padding oracles (josekit N-2,
python-jose N-3) by hand, one library at a time. A harness turns that into
a repeatable measurement with controls, and the Marvin detector covers the
timing form that code reading misses.

## Hypotheses (preregistered)

**H1 (positive control).** Against a lab server built with a deliberately
leaky PKCS#1 v1.5 decryptor (error type distinguishes bad padding), the
harness recovers a 2048-bit RSA-encrypted plaintext within 1.5× the
Bardou et al. median query count for that oracle strength.

**H2 (negative control).** Against servers built on rustls 0.23.x and Go
`crypto/rsa` (audited "timing mitigated in source"), the Marvin detector
reports no distinguishable timing class at n = 10⁵ samples per class, with
the test's false-positive rate measured on the A/A arm.

**H3 (sensitivity).** The detector flags an injected timing difference of
Δ ns at n samples with the power curve predicted by the chosen test; the
smallest detectable Δ at n = 10⁵ on loopback is reported as the instrument's
resolution. This is the number that matters: it says what the lab can and
cannot see.

## Controls

- **Positive control:** the deliberately leaky server (H1); also a second
  server with a planted Δ = 1 µs decrypt-path delay on bad padding (H3).
- **Negative control:** rustls and Go servers (H2), with the lab's own
  2026-11-21 reading as the prior.
- **A/A arm:** two identical rustls servers; whatever the detector reports
  between them is the false-positive floor.
- **Confounders isolated:** loopback only, pinned CPU, fixed frequency where
  the host allows it, interleaved ciphertext classes, randomised query order,
  the same client binary for every arm, analyst masked to server identity.
- **Seeds:** ciphertext class generation and query order from a frozen panel
  (`experiment-seeds/v1`, stream `rsaorc/<server>/<class>/<replicate>`).
- **Instrument check:** every recovered plaintext is compared with the
  plaintext the harness itself encrypted; a recovery that "succeeds" against
  the negative control is a harness bug, not a finding.

## Cheapest discriminating test

The **Marvin detector alone** on three loopback servers (leaky, rustls, A/A
twin), 10⁵ samples per class, 5 ciphertext classes. It is a client that
times decrypt requests and a statistical test; no adaptive attack logic is
needed. It decides H2 and H3 and tells whether the full Bleichenbacher
driver (H1) is worth building. Under an hour of loopback traffic.

## Falsification

- H1 false if the leaky server survives 3× the published query budget.
- H2 "false" (a positive finding against rustls or Go) is handled as the
  audit note handles findings: re-run on fresh seeds, red-team, then
  disclose; it is never written into this repository before upstream is
  told.
- H3 false if the A/A arm shows a "difference" at the same power as the
  planted Δ: the instrument cannot see what it claims to.

## What a success is

A `bench.record/v1` record with the detector's measured resolution (Δ at
n), the A/A false-positive rate, and H1's query count against the published
median, plus the SVG/PDF under `benchmarks/<date>-rsaorc/`. A reusable
client under `suite/src/cryptanalysis/rsa_oracle/` with tests that use only
the lab's test servers. No claim about any deployed system.

## Not in scope

Any host not operated by the lab; the Bleichenbacher-on-TLS (ROBOT-style)
scan of public servers; signature forgery via the same oracle (Bleichenbacher
2006 e = 3 forgery is a separate, parser-side lead).

## Deviations and amendments (2026-11-29, after the first local test)

Local development check, not a benchmark record, [pcc:unverified]. Disclosed in `rsaorc/RESULTS.md` and `rsaorc/VERIFY.md` (rounds 1 and 2); red-team finding numbers in `RED_TEAM.md`. **None of these changes a preregistered threshold retroactively; they are amendments for the next frozen manifest.** The text above is left as written.

- **rustls and Go targets were not built.** H2 is `not_tested`; the only correct-arm server run was cryptography/OpenSSL, which does not decide H2. H1 (Bleichenbacher driver) is also `not_tested`.
- **A/A arm replaced** by planted expected-same pairs (and a cross-server same-class pair set on OpenSSL), in place of the card's two rustls servers.
- **Frozen after the v1 data:** the stage-2 skip list, the 120 s rule, the D ladder, the resolution rule and the D = 0 pass rule. They are a post-hoc design, not the card's.
- **The D axis is nominal (red-team finding 7).** The realised shift at D = 1 us was about 0.7 us (710 ns at n = 10^5); the server-side cost of the planted delay was not measured.
- **The pairwise Bonferroni rule understates resolution (finding 6)** against the pooled delayed-versus-not test: at n = 10^4, D = 1 us is 0/36 flagged pairwise while the secondary Friedman test rejects in all three replicates. Preregister a pooled primary test for H3.
- **The H3 control was not load-matched (finding 5):** the D = 0 and D = 1 arms at n = 10^5 ran sequentially, one run each, under a changing host load from the concurrent COPRSA/FACTEXP lanes and their verifiers of the same workflow.
