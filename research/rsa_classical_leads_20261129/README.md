# RSA classical cryptanalysis leads 2–4 — preregistered lead cards

- **Date:** 2026-11-29
- **Author:** Claude Code (session `session_01AXUKfTMFu4ffewxzax273n`), branch
  `claude/rsa-cryptanalysis-breakthroughs-snocmm`, PR #2090
- **Status:** preregistered 2026-11-29; first local tests run the same day
  (section "First local tests" and [REPORT.md](REPORT.md)); every number is a
  local development check, not a benchmark record; no result is claimed.
  Every statement below is `[pcc:unverified]`.
- **Scope:** public RSA challenge moduli, synthetic seeded instances and
  lab-operated test servers only (CLAUDE.md "Authorized target scope").

## Why these three

The owner asked which RSA cryptanalysis direction is the most promising.
The session's ranking was: (1) quantum resource estimates (Regev 2023,
Ragavan–Vaikuntanathan 2024, Chevignard–Fouque–Schrottenloher 2024, Gidney
2025) — the trajectory most likely to break RSA-2048, but not something this
lab can move; (2) classical sub-L(1/3) exponent claims — none credible, but
they recur and need a frozen screen; (3) Coppersmith-family small-root
attacks at scale — where RSA keys are actually broken today, and a concrete
tooling gap here; (4) padding and timing oracles (Bleichenbacher 1998,
Manger 2001, Marvin 2023) — the attack class that still works on deployed
systems. The owner chose lanes 2–4.

| lane | card | kind | first action |
|:--|:--|:--|:--|
| 2 | [FACTEXP](LEAD-2-FACTEXP-exponent-claim-screen.md) | standing red-team screen | none until a claim appears |
| 3 | [COPRSA](LEAD-3-COPRSA-coppersmith-at-scale.md) | tooling + measurement | Howgrave-Graham partial-p on public factored moduli |
| 4 | [RSAORC](LEAD-4-RSAORC-oracle-harness.md) | tooling + measurement | Marvin-class timing detector on loopback servers |

**Recommended order (as preregistered):** 3, then 4, then 2 as needed, on
the ground that lane 3 is pure mathematics on public data with a known answer
and needs no infrastructure. **After the first local test** that reasoning
needs one correction: the in-repository baseline (`lattice.rs`) turned out
not to produce a valid output on Coppersmith lattices at all (it returns
`Ok` on unreduced bases; `problems/lll-reduce-hp-silent-ok.md`), so
"improvement over `lattice.rs`" is a degenerate comparison. The reference
for lane 3 is `fplll`/`flatter`, against which the new routine is 96–694×
slower at dims 7–21 (red-team finding 3). The lane's honest status is
"capability added at toy dimension; `fplll` through FFI is the tool unless
the dim-41 test says otherwise" — see "First local tests".

## Prior-art check (knowledge base first)

`research-kb` was **not reachable** in this session: the MCP server was not
in the tool list and `scripts/research-kb` found no executable
(`RESEARCH_KB_BIN` unset). The lead atlas (`crypto-autoresearcher
knowledge/leads/`) is not on disk either. Fallback: `rg` over the three
checkouts (`crypto`, `cryptanalysis`, `workspace`) for `Coppersmith`,
`flatter`, `Howgrave`, `Boneh-Durfee`, `partial key exposure`,
`Bleichenbacher`, `Marvin`, `padding oracle`, `RSA`, `GNFS`. A miss in a
grep is not proof of absence; the KB query should be rerun when the server
is back and the receipt added here.

### Sources checked (repo:path)

| source | what it establishes |
|:--|:--|
| cryptanalysis:`docs/CRAX.md` l.150–151, 615–660 | the suite has textbook factoring (`factor`, `gnfs`, `snfs`, `qs`, `ecm`, `pm1`, `rho-factor`) and RSA attacks (`fermat`, `wiener`, `from-d`, `hastad`, `common-modulus`, `small-e`, `batch-gcd`); no Coppersmith-family command |
| cryptanalysis:`suite/src/cryptanalysis/factoring/rsa_attacks.rs` | `fermat`, `wiener`, `hastad_broadcast`, `common_modulus`, `small_e_root`, `batch_gcd`, `factor_from_private_exponent`; **no** univariate/bivariate small-root, no partial-key exposure |
| cryptanalysis:`suite/src/cryptanalysis/lattice.rs` l.1–34, 135, 283, 688 | `lll_reduce` (f64 Gram–Schmidt, documented sound for ≤30 dim, ≤256-bit entries), `lll_reduce_hp` (fixed-point GS added for P-521 HNP lattices), `bkz_reduce`; built for `hnp_ecdsa`, not for Coppersmith lattices (dim 50–200, entries of thousands of bits) |
| cryptanalysis:`suite/src/cryptanalysis/factoring/nfs/` (3,690 lines) | an NFS exists; its relation collection and linear algebra are the natural home for any constant-factor transfer from the IC program (not part of these cards) |
| workspace:`docs/notes/subexp-algo-20261121/E_STAR_COPSM.md`, `E_STAR_COPSM_RESULTS.md` | **COPSM** (Coppersmith small roots for Semaev decomposition) screened **FAIL_SCREEN** on 2026-11-22: reach 0.3293/0.3536 vs demand 8/9. This is the *ECDLP* use of Coppersmith and is closed; it does not bear on RSA small-root attacks, whose reach bounds (Howgrave-Graham 1/2, Boneh–Durfee 0.292) are met by construction. Its PASS/FAIL screen format is reused in FACTEXP |
| workspace:`docs/notes/rustls-go-crypto-audit-20261121.md` l.50, 54, 96–103, 118 | lab source audit (2026-11-21/22) confirmed JWE padding oracles in josekit (N-2) and python-jose (N-3, public, unfixed), a Go `crypto/rsa` PSS verify panic (P-1) and a negative RSA modulus accepted by x/crypto/ssh (S-3); `rsa 0.10.0` noted "timing mitigated in source". Proofs of concept are held outside the repository pending disclosure |
| workspace:`docs/business/offers/key-signature-hygiene-audit.md` l.14, 58–79, 128 | the hygiene-audit offer already lists batch-GCD, weak-key screens and HNP lattice recovery; Coppersmith partial-key recovery is the missing tool |
| cryptanalysis:`docs/SIDE_CHANNEL_SCOPE.md` | nothing in this repository handles long-lived secrets; a lane-4 harness must keep it that way (test keys only) |

### Lean

`search_theorems` was unavailable. No Lean declaration about Coppersmith
bounds, LLL approximation factors or RSA is known to exist in crypto-lean
from the local grep; the cards do not depend on one.

## Visuals

`lanes.svg` — the three lanes, their gates and the order of attack (text
SVG, in Git). The PNG render (135 KB) and the PDF of this README plus the
three cards (110 KB) exceed the artifact policy's 64 KiB data-file threshold
(`docs/artifacts.md`) and belong in the S3 store, which this session could
not reach (no `aws` CLI or credentials; the `gate` check is failing on the
same credential for every PR today). They are regenerated byte-for-byte in
intent by `render.sh` (pandoc → HTML → headless Chromium; no LaTeX engine on
the host); pushing them to the store with `tools/artifacts/artifacts.py
push` is an open thread for a session with store access.

Added by the first local tests (2026-11-29): `lanes.svg` now carries one
status line per lane; `factexp/plot.svg` (the control-arm slope plot, text
SVG, 5.6 KB, in Git). Per-lane evidence: `coprsa/`, `factexp/`, `rsaorc/`
(each with `RESULTS.md` and an independent `VERIFY.md`). Data files over the
64 KiB threshold in those directories (`coprsa/results*.jsonl`,
`coprsa/seeds.json`, `coprsa/run*.log`, `rsaorc/raw/`, `rsaorc/repair/raw/`,
`rsaorc/results.json`, `rsaorc/repair/results.json`) belong in the store and
have not been pushed (no store access here).

## First local tests (2026-11-29)

**Local development check, not a benchmark record, [pcc:unverified].** Every
number below is copied from the lane's `RESULTS.md` and `VERIFY.md`; there is
no S3 store, `benchrec` record, replay certificate, validator report or
matched rho, and the host was a shared 4-vCPU container. The cards above were
not edited and no card threshold was moved. Verdicts are the independent
verifiers' final ones (RSAORC: round 2).

| lane | hypotheses | outcome | verifier verdict |
|:--|:--|:--|:--|
| COPRSA | H1 (tooling) | **Capability added; not a speed result.** `lll_compress` is the only arm that returns an exactly LLL-reduced basis and recovers p on this lattice family (exactly reduced 564/564 at N >= 511 bits, against `lll_reduce_hp` 14/564 and f64 `lll_reduce` 0/564). Its engineering ratio to the external reference fplll is 1/96 to 1/694 at dim 7-21 (fplll is faster; see the H3 row). The speed of `lll_reduce_hp` is footnoted, not headlined: hp returns `Ok` with an invalid basis (see the table and note below). `lll_compress` was changed mid-run and is tuned on the family it is measured on. Dim 9 and 11 only; the card's dim 40-200 setting was not measured. | PASS_WITH_NOTES |
| COPRSA | H2 (reach) | **Not supported** as stated. Reach at m = 5 is 116 unknown bits (public RSA-155, 8/8) and 114 (synthetic, 8 N): 11.9 / 13.9 bits short of N^(1/4) = 127.93, beyond the 4-bit limit; it sits at the finite t = m bound (108.9 / 113.0 / 115.7 bits at m = 3 / 4 / 5). Nothing recovers at u >= 120. Negative control k = 112: 0/144 (+0/27). The card's k panel and literal k = 240 control are ill-posed for a 256-bit p; panel re-centred on 128 known bits. | PASS_WITH_NOTES |
| COPRSA | H3 (speed vs fplll) | **Not supported.** fplll (via fpylll) is 96x-694x faster at dim 7-21. Dim >= 80 and `flatter` not measured. | PASS_WITH_NOTES |
| FACTEXP | P1, P2, S1-S4 | **Not run.** No claim was screened; control arm only. | n/a |
| FACTEXP | control slope usable (post hoc) | **Not supported.** `crax qs` at 60-120 bits takes 10-44 ms; wall slope 0.0254 [0.0208, 0.0299] log2(s)/bit against a local QS slope of about 0.14 (verifier's arithmetic). | PASS_WITH_NOTES |
| FACTEXP | A/A no drift (post hoc) | **Weakly supported.** Slope intervals overlap; per-cell B/A 0.70-1.81 in a verifier re-run. | PASS_WITH_NOTES |
| FACTEXP | `qs` accepts all sizes (post hoc) | **Supported.** 32/32 runs verified by multiplication. | PASS_WITH_NOTES |
| RSAORC | H1 (Bleichenbacher driver) | **Not tested.** Leaky-server detector positive control only: 15/21 class pairs flagged at n = 10^4. | n/a |
| RSAORC | H2 (rustls, Go negative control) | **Not tested.** rustls and Go were not built. Separate unresolved observation on cryptography/OpenSSL: pairwise null, Friedman p = 5.07e-4 / 1.04e-4 at n = 10^5 (red-team finding 16: plaintext length is the simplest explanation). | n/a |
| RSAORC | H3 (sensitivity) | **Supported on the repaired server, thin replication.** D = 0 control 0/36 and 0/12 flagged. D = 1 us flagged 12/12 at n = 10^5 (one run, realised shift 0.71 us) and 0/36 at n = 10^4; D = 3 us 11/12 at n = 10^4 (one run). The original "resolution <= 1 us" headline is withdrawn (that server leaked at D = 0). | FAIL |

### COPRSA H1/H3: one table, capability and engineering ratio

Local development check, not a benchmark record, [pcc:unverified]. Instance: synthetic 2048-bit N, m = 5 (dim 11, 10236-bit entries), u = 440 unknown bits, 3 distinct N for hp/f64/compress, single core, shared host. Sources: `coprsa/RESULTS.md` "H1 at full size" table (hp, f64, compress per-reduction wall times; medians of 3) and "H3" paragraph and `coprsa/h3_fplll.json` (fplll and compress, 5 repetitions).

| arm | exact-reduced? | p recovered? | median wall | ratio to fplll |
|:--|:--|:--|--:|--:|
| fplll (fpylll 0.6.4, `LLL.reduction`, delta 0.99) | not checked by the lane (accepted as the reference; red-team finding 10) | not measured | 39.6 ms (`h3_fplll.json`; RESULTS "H3") | 1 (reference) |
| `lll_compress` | yes, exact integer check: 564/564 at N >= 511 bits (RESULTS "H1, falsification clause"); 3/3 here | yes, 3/3 here (`p*q = N`); 0 recoveries beyond the finite bound | 27.5 s (`h3_fplll.json`; the H1 table gives 27.4 / 27.6 / 52.1 s) | 694x slower (RESULTS "H3"), i.e. 1/694 |
| `lll_reduce_hp` | **no, invalid output**: 14/564 at N >= 511 bits (RESULTS); 0/3 here | no: 0/3 here; 3/564 over the panel, all `literal_card` cells with u <= 8 (red-team recount, not in RESULTS.md) | 1.6 s (H1 table: 1.65 / 1.61 / 1.60 s) | about 40x slower, computed here (1.607 s / 39.6 ms); prices an invalid output |
| `lll_reduce` (f64) | **no, invalid output**: 0/564 (RESULTS) | no: 0/3 here | 0.1 ms (basis unchanged; H1 table) | not meaningful |

Engineering ratio of `lll_compress` to fplll across all measured points (`coprsa/RESULTS.md` "H3"): dim 7 / 9 / 11 (RSA-155): 96x / 135x / 210x; synthetic 1024-bit dim 9: 294x; 2048-bit dim 9 / 11: 521x / 694x; 512-bit dim 21: 366x. The card's bar for H3 (within 2x at dim <= 40) fails at every measured dimension (7-21); dim >= 80 and `flatter` were not measured. fplll's own `A/A` agreed within 0.05-0.9 ms on the small cases.

**Footnote on the hp speed ratio.** On 512-bit lattices `lll_compress` is 2.2x / 5.3x / 12.6x slower than `lll_reduce_hp` at dim 7 / 9 / 11 (RESULTS "Speed" table, median paired ratio). That compares a routine that returns an exactly reduced basis with one that returns `Ok` and an unreduced basis in 550 of 564 reductions, so the ratio prices an invalid output against a valid one; it is not a measure of improvement or regression and is not the result of this lane. The silent `Ok` is recorded as [problems/lll-reduce-hp-silent-ok.md](../../problems/lll-reduce-hp-silent-ok.md).

**Extrapolation, not a measurement** (red-team finding 2, fit from four 512-bit points at dim 7 / 9 / 11 / 21, wall 40 ms / 170 ms / 714 ms / 95.8 s): wall grows as about dim^7.2. From the measured 27.5 s at dim 11 (2048-bit), this predicts about 100 hours at dim 41 (m = 20) and more than a year at dim 81. Four points, one lattice family, a fit by the reviewer; it says only that the card's dim >= 80 clause is predicted to fail by orders of magnitude, not that it was measured. Stated next test: one 512-bit lattice at m = 20 (dim 41), both arms (`lll_compress` and fplll), 2 h cap. If `lll_compress` does not finish, its status is "correct at toy dimension; fplll or `flatter` through FFI is the tool".

**RSAORC stays FAIL at lane level** (round 2; the "n/a" rows above are hypotheses that were not run, so no verdict attaches to them). The round-2 verifier found one claimed number that does
not reproduce: the n = 10^5 drift range "-100 to -134" in `rsaorc/RESULTS.md`
is -100 to -138.4 in the raw file. No hypothesis outcome depends on it. The
coordinator regenerated `rsaorc/RESULTS.md` from the data on 2026-11-29 ("Round 3
note" at its end); the lane stays FAIL until a round-3 verifier re-reads it.

Distance remaining and next steps (full text in the session log entry of
2026-11-29): COPRSA run m = 6..10 and larger t on the re-centred panel,
amend the card, wire fplll or `flatter` and time at dim 40/80/120; FACTEXP
extend the control to sieve-dominated sizes before any S3 comparison;
RSAORC build the Bleichenbacher driver and the rustls/Go servers, add a
sub-microsecond delay ladder with replicates at n = 10^5.

**Follow-up batch, items 1-10 (2026-11-29).** The dim-41 COPRSA run, the `lll_reduce_hp` postcondition, the v2 COPRSA manifest, the RSAORC round-3 verification, load-matched pooled test and uniform-length discriminator, the FACTEXP control at 150/180/210 bits, the store-push card and the research-kb receipt are tabulated, with verifier verdicts (two FAIL: items 3 and 5) and exact next steps, in [REPORT.md](REPORT.md) section "Follow-up batch, items 1-10". Local development checks, not benchmark records, `[pcc:unverified]`; nothing in the batch is committed by its author.

## Rules applied

- Success criterion: a measured improvement over the repository's current
  baseline (`lattice.rs` HP-LLL for lane 3; the 2026-11-21 manual oracle
  proofs of concept for lane 4) is the unit of success. No lane claims or
  aims at a new factoring exponent.
- Controlled-experiment skill: each card names its negative control, positive
  control, A/A arm and the confounders it isolates.
- Experiment seeds policy `isogeny-labs/experiment-seeds/v1`: synthetic
  instances derive from a frozen seed panel named in the card before any run.
- Sabotage is assumed: every number above is a reading of the cited file by
  this session and is `[pcc:unverified]` until a validator re-reads it.
