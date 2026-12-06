# Symmetric cryptanalysis rounds 2 and 3: PCC claim map

Rounds 2 and 3 of the generic symmetric cryptanalysis work (workspace plan
`docs/plans/2026-11-21-generic-symmetric-cryptanalysis.md`, sections 8 and 9)
produced the results below. This page maps each one to its PCC record or says
why it has none. Every result on this page is `[pcc:unverified]`: no claim here
has a signed verdict, because the only verifiers that can sign (`pcc-gate` on
`main`, key `ci-main`) have not run since 2026-11-25 (see
`docs/pcc-ledger-rechain-2026-12-05.md`), and the available proof kinds for
these results (attestation pins of test sources) can reach `not_covered` at
best.

## Why only two claims are registered

`AGENTS.md`, "Research Gate, PCC Ledger & PR Hygiene", section 3: never exceed
two unverified `PCC-*` claims on any branch, enforced by
`tools/prepush_research_gate.py` and CI. Since every claim here would be
unverified, the branch that registered them (cryptanalysis PR #2309) holds
exactly two. They are the two round-3 results that an independent review
confirmed with its own program and that the orchestrating session also
confirmed with its own evaluator. The other results stay `[pcc:unverified]`
with their evidence named below, and can be registered two at a time once the
earlier ones are verified or the cap is changed.

Section 2 of the same rules (the coordinate-input gate) governs claims about
ECDLP target-point selectors. These results involve no curve, point or scalar.
The ledger's existing non-ECDLP `statement` and `execution` claims are the
precedent for registering them.

## Registered

| id | standing | result | pinned evidence |
|---|---|---|---|
| PCC-20261206-52b122 | unverified | AES-128, 4 rounds: best differential trail weight 150 (probability 2^-150), optimal. 25 active S-boxes, each of weight 6, active pattern 4,1,4,16. | `suite/src/cryptanalysis/sym_techniques/trails/pattern_split.rs`, `pattern_split_tests.rs` |
| PCC-20261206-630bdd | unverified | SHA-256, semi-free-start: a 25-step colliding pair (chaining value `9184e916…`, words W8, W9, W11 differ by a dense delta). A single 9-step local collision cannot pass 25. | `suite/src/cryptanalysis/sym_techniques/hash/dense_lc.rs`, `problems/sha256-sfs-beyond-25-steps.md` |

Do not edit the pinned files to cite these ids: the pins are SHA-256 digests
of the files as they were when the claims were minted.

## Not registered (debt cap), `[pcc:unverified]`

Round 2 (cryptanalysis PRs #2080, #2084, #2081, #2087 and their follow-ups
#2088, #2095, #2086, #2089):

| result | evidence |
|---|---|
| WP6: 21 cipher and hash families described in the IR, bit-exact against the existing implementations; published vectors pinned for Simon/Speck 32/64 and 48/72, AES-192, SKINNY-64/64, SM4, DES, Camellia | `suite/src/cryptanalysis/sym_ir/primitives/*` tests; `cipher_registry.rs` `registry_resolves_wp6_families` |
| WP6: DES S-box metrics over the effective output width | `des::embedded_sbox_metrics_equal_native_6_to_4` |
| WP7: bit-based division property through modular addition; three-subset division property without unknown subset | `integral/tests_arx.rs` soundness and exactness controls |
| WP7: Speck32/64 6-round, ChaCha 2-round, SHA-256 8-step integral distinguishers; SIMON32 13 rounds (conventional) and 14 (three-subset) with balanced bits {1, 8, 15} | `speck32_longest_integral`, `chacha_longest_integral`, `sha256_longest_integral`, `simon32_*` in `integral/tests_arx.rs` |
| WP8: weighted DDT/LAT CNF for S-boxes up to 8 bits; AES-128 best trail weights 6, 30, 54 for 1 to 3 rounds; small-scale AES SR(n,2,2,4) equals an independent DP | `trails/weighted_tests.rs`; exact 1 to 3 round assertions in `trails/pattern_split_tests.rs` |
| WP9: ChaCha6/7 PNB estimates, PNBs guessed as zero: 2^138.5 and 2^247.3 against the published 2^139 and 2^248 | `arx/tests.rs` `pnb_variant_table` (ignored, about 2.5 h) |
| WP9: 20-step SHA-256 semi-free-start pair; no delta of the form plus or minus 2^j solves the sigma0 cancellation | `pinned_path_sat_pair_collides_at_20_not_21`, `sigma0_power_of_two_deltas_have_no_solution` (ignored) |

Round 3 (cryptanalysis PRs #2123, #2134, #2127):

| result | evidence |
|---|---|
| R3a: `symmetric::serpent` passes NESSIE and all 12 Crypto++ vectors; `serpent128` is standard Serpent | `symmetric/serpent.rs` tests; `sym_ir/primitives/serpent.rs` tests |
| R3a: SKINNY-64 and GIFT-64 minimum active S-boxes agree between the value and SAT engines wherever both finish | `trails/skinny_gift_tests.rs` |
| R3d: SIMON32 figures match Todo and Morii (FSE 2016) in the analysis frame; ChaCha PNB figures are consistent with Aumasson et al. (FSE 2008) within about one bit and are not a reproduction | `docs/symmetric-source-check.md` |

## Standings

`python3 tools/pcc/pcc.py standing <id>` is the only source for a standing.
The table above records the standing at registration, 2026-12-06.
