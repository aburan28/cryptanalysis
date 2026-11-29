# RSA classical leads 2-4: consolidated report of the first local tests (2026-11-29)

**Local development check, not a benchmark record, [pcc:unverified].** Nothing here is frozen, replayed, validated or priced against a matched rho; the lane directories, tools and edited library files are working-tree only (red-team finding 1). Review: [RED_TEAM.md](RED_TEAM.md). Per-lane evidence: `coprsa/`, `factexp/`, `rsaorc/` (`RESULTS.md`, `VERIFY.md`). Cards were not edited for thresholds; deviations are appended to each card.

## Per lane

| lane | hypotheses and outcome | the number behind it | verifier verdict | distance remaining | exact next step |
|:--|:--|:--|:--|:--|:--|
| COPRSA (`coprsa/`) | H1 tooling: **capability added, not a speed result**. H2 reach: **not supported as stated** (at the finite bound, not N^(1/4)). H3 speed vs fplll: **not supported**. | `lll_compress` exactly reduced 564/564 vs `lll_reduce_hp` 14/564 vs f64 0/564 at N >= 511 bits (`coprsa/RESULTS.md`, H1). Reach at m = 5: 116 unknown bits against N^(1/4) = 127.93 and finite bound 115.7 (RESULTS, H2). fplll 96x-694x faster than compress at dim 7-21 (RESULTS, H3; `coprsa/h3_fplll.json`). | PASS_WITH_NOTES (`coprsa/VERIFY.md`: 0 mismatches on 327 re-run reductions; N2 says cite H1 as mixed, not supported) | 1/96 to 1/694 of fplll at dim 7-21; dim >= 40 unmeasured; reviewer's extrapolation (labelled as such, four points) is about 100 h at dim 41 and over a year at dim 81 | One 512-bit lattice at m = 20 (dim 41), `lll_compress` and fplll, 2 h cap. Then: commit tools and `lattice.rs`/`rsa_attacks.rs` at one SHA, rebuild the panel at that SHA (finding 1), amend the card (finding 14). |
| FACTEXP (`factexp/`) | P1, P2, S1-S4: **not run** (no claim). Post hoc: control slope usable **not supported**; A/A no drift weak; `qs` accepts all sizes supported. | Control wall slope 0.0254 [0.0208, 0.0299] log2(s)/bit at 60-120 bits against L[1/2,1] local slope about 0.141 (`factexp/RESULTS.md`; `factexp/VERIFY.md` note 1); 32/32 runs verified by multiplication. | PASS_WITH_NOTES (`factexp/VERIFY.md`); n/a for the untested P1/P2/S1-S4 | S3 has no usable control slope at any size; RSA-100..129 not run (`crax qs` refuses without `--force`) | `crax qs --force` and `crax gnfs` on RSA-100 under a 1 CPU-day cap; amend S3's panel to sizes where the control slope is within 20 % of L[1/2] (finding 8). |
| RSAORC (`rsaorc/`) | H1 driver: **not tested**. H2 rustls/Go: **not tested** (rustls and Go not built). H3 sensitivity: **supported on the repaired server, thin replication**. | D = 0 control 0/36 and 0/12 flagged; D = 1 us flagged 12/12 at n = 10^5 (one run, realised shift 0.71 us) and 0/36 at n = 10^4; D = 3 us 11/12 at n = 10^4 (`rsaorc/RESULTS.md`, H3). | Round 2: **FAIL**, on one hand-typed number (n = 10^5 drift range -134, raw -138.4). Fixed by the coordinator (data-derived range, "Round 3" note in `rsaorc/RESULTS.md`); **awaiting a round-3 verifier**. H1/H2: n/a. | Resolution 1 us nominal, about 0.7 us realised, one run deep at n = 10^5 and not load-matched; no Bleichenbacher driver, no rustls/Go | Three interleaved D = 0 / D = 1 pairs at n = 10^5 on an idle host with a pooled primary test (findings 5, 6); record server-side delay (finding 7); round-3 verification. |

## Red-team findings 1-16

Status as of this commit. "Fixed" means the documentation or generated text was corrected; none of it adds a measurement.

- [ ] 1. Nothing frozen; report file missing (blocking). Open: this file now exists; one commit at one SHA, raw files to the store, and the `compress_runner` source still outstanding.
- [ ] 2. Dim 9/11 result under a dim 40-200 card; scaling extrapolation. Open: README now states the extrapolation and the next test; the m = 20 run is not done.
- [x] 3. H1 "SUPPORTED" and compress-vs-hp ratio. Fixed in this commit (README H1 row, one table, hp ratio footnoted); `coprsa/RESULTS.md` own wording left as written.
- [~] 4. Hard-coded drift range. Partial: `make_results.py` derives it from the data and `rsaorc/RESULTS.md` is regenerated (-100.0 to -138.4); round-3 verification not yet done.
- [ ] 5. H3 headline is one run, control not load-matched. Open.
- [ ] 6. Resolution is a property of the 21-pair Bonferroni rule. Open (card amendment recorded).
- [ ] 7. D axis about 30 % off at 1 us. Open (card amendment recorded).
- [ ] 8. FACTEXP S3 control cannot execute. Open (card amendment recorded).
- [ ] 9. Negative control too far from the bound. Open (card amendment recorded).
- [ ] 10. H3 fplll comparison not reproducible from source. Open.
- [~] 11. `lll_reduce_hp`/`lll_reduce` silent `Ok`. Record opened: [problems/lll-reduce-hp-silent-ok.md](../../problems/lll-reduce-hp-silent-ok.md), status open; no code changed.
- [ ] 12. Reducedness certificate shares code with the routine. Open.
- [x] 13. Verdicts on untested rows; load attribution. Fixed in this commit (README verdict column "n/a" for FACTEXP P1/P2/S1-S4 and RSAORC H1/H2; README had no "another agent" wording to replace; RESULTS files' own wording left alone, except the regenerated RSAORC sentence).
- [~] 14. Preregistration drift. Docs fixed: "Deviations and amendments" section appended to each card; a fresh held-out manifest is still required before any number is cited as a card outcome.
- [ ] 15. Verifier lineage; KB-first not done. Open.
- [ ] 16. cryptography/OpenSSL Friedman signal. Open (rerun with 32-byte messages on every conformant class).

Fixed in this commit: 3, 13; partial: 4, 11 (record), 14 (docs). Open: 1, 2, 5, 6, 7, 8, 9, 10, 12, 15, 16.
