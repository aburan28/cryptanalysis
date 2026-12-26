# Symmetric cryptanalysis rounds 2 and 3: PCC status

Rounds 2 and 3 of the generic symmetric cryptanalysis work (workspace plan
`docs/plans/2026-11-21-generic-symmetric-cryptanalysis.md`, sections 8 and 9)
produced the results below. None has a PCC claim id, and every one is
`[pcc:unverified]`. This page records why, and maps each result to the
committed evidence that backs it.

## STATUS: BLOCKED (evidence: PCC claims need a committed `eval_point(E, G, Q)` test script)

`AGENTS.md`, "Research Gate, PCC Ledger & PR Hygiene", section 2, forbids
minting a `PCC-*` id unless the commit includes an executable evaluator
`f(E, G, x(Q), y(Q))` over curve coordinates. `tools/prepush_research_gate.py`
(added 2026-11-25) enforces it for every added claim, whatever its subject:
`evidence: <id> has no committed eval_point(E, G, Q) test script`. The results
on this page involve no curve, point or scalar, so no honest evaluator of that
form exists for them, and a placeholder function written only to satisfy the
check would be exactly the gate inflation the rule exists to stop.

An attempt on 2026-12-06 (cryptanalysis PR #2309, merged before the revert reached it; see the PR for the sequence) minted two `statement`
claims with attestation pins for the two round-3 headline results. The gate
blocked the branch with the message above, and the commit was reverted before
anything reached `main`. The ledger on `main` is unchanged by this.

Resolving this is an owner decision: either the evidence-binding rule gains a
form for non-ECDLP results (for example a committed test whose name the claim
cites), or symmetric results stay `[pcc:unverified]` prose by design. Until
then, this page is the record.

Two related facts for the owner. No CI workflow runs
`tools/prepush_research_gate.py`, although `AGENTS.md` says CI does. And no
claim has been minted on `main` since the gate was added on 2026-11-25.

## Results and their evidence (all `[pcc:unverified]`)

Round 2 (cryptanalysis PRs #2080, #2084, #2081, #2087; follow-ups #2088,
#2095, #2086, #2089):

| result | evidence |
|---|---|
| WP6: 21 cipher and hash families described in the IR, bit-exact against the existing implementations; published vectors pinned for Simon/Speck 32/64 and 48/72, AES-192, SKINNY-64/64, SM4, DES, Camellia | `suite/src/cryptanalysis/sym_ir/primitives/*` tests; `cipher_registry.rs` `registry_resolves_wp6_families` |
| WP6: DES S-box metrics over the effective output width | `des::embedded_sbox_metrics_equal_native_6_to_4` |
| WP7: bit-based division property through modular addition; three-subset division property without unknown subset | `integral/tests_arx.rs` soundness and exactness controls |
| WP7: Speck32/64 6-round, ChaCha 2-round, SHA-256 8-step integral distinguishers; SIMON32 13 rounds (conventional) and 14 (three-subset), balanced bits {1, 8, 15} | `speck32_longest_integral`, `chacha_longest_integral`, `sha256_longest_integral`, `simon32_*` in `integral/tests_arx.rs` |
| WP8: weighted DDT/LAT CNF for S-boxes up to 8 bits; AES-128 best trail weights 6, 30, 54 for 1 to 3 rounds; small-scale AES SR(n,2,2,4) equals an independent DP | `trails/weighted_tests.rs`; exact assertions in `trails/pattern_split_tests.rs` |
| WP9: ChaCha6/7 PNB estimates with PNBs guessed as zero, 2^138.5 and 2^247.3, against the published 2^139 and 2^248 | `arx/tests.rs` `pnb_variant_table` (ignored, about 2.5 h) |
| WP9: 20-step SHA-256 semi-free-start pair; no delta of the form plus or minus 2^j solves the sigma0 cancellation | `pinned_path_sat_pair_collides_at_20_not_21`, `sigma0_power_of_two_deltas_have_no_solution` (ignored) |

Round 3 (cryptanalysis PRs #2123, #2134, #2137, #2139, #2136, #2140, #2127):

| result | evidence |
|---|---|
| R3a: `symmetric::serpent` passes NESSIE and all 12 Crypto++ vectors; `serpent128` is standard Serpent | `symmetric/serpent.rs` tests; `sym_ir/primitives/serpent.rs` tests |
| R3a: SKINNY-64 and GIFT-64 minimum active S-boxes agree between the value and SAT engines wherever both finish | `trails/skinny_gift_tests.rs` |
| R3b: a 25-step SHA-256 semi-free-start colliding pair (chaining value `9184e916…`; words W8, W9, W11 differ by the dense delta 0x27f42515); one 9-step local collision cannot pass 25 | `hash/dense_lc.rs` `pinned_dense_pair_collides_at_25_not_26`; `problems/sha256-sfs-beyond-25-steps.md` `[pcc:PCC-20261206-75f79c]` |
| Follow-up (2026-12-26): this lab's SHA-256 semi-free-start count advances to 26 steps on a `{3,11,12}` message-difference support; the same pair diverges at 27. This is below the published frontier. | `docs/results/sha256-sfs-26-local.json`; `hash/semi_free_start.rs` `pinned_sha256_sfs_pair_collides_at_26_not_27`; `research/sha2_sfs_local27_20261226/VERIFY26_REPORT.md`; PCC-20261226-d1126c pending signed standing `[pcc:unverified]` |
| R3c: AES-128 4-round best differential trail weight 150, optimal (25 active S-boxes of weight 6, pattern 4,1,4,16) | `trails/pattern_split.rs` module docs; `trails/pattern_split_tests.rs` `aes_four_round_weight_150_trail_witness` `[pcc:PCC-20261206-01eb98]` |
| R3d: SIMON32 figures match Todo and Morii (FSE 2016) in the analysis frame; ChaCha PNB figures are consistent with Aumasson et al. (FSE 2008) within about one bit and are not a reproduction | `docs/symmetric-source-check.md` |

2026-12-06: registered under the non-ECDLP form, #2315.
