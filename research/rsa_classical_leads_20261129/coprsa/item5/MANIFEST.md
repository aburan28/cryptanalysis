# COPRSA frozen manifest v2: field guide

**Local development check, not a benchmark record, [pcc:unverified].** Written 2026-11-29. Companion to `seeds_v2.json` (sha256 in `seeds_v2.sha256`), `make_seeds_v2.py` (generator, no panel run) and `bounds_v2.md` (generated table). Card section: "Frozen manifest v2 (2026-11-29)" in `../../LEAD-3-COPRSA-coppersmith-at-scale.md`. Red-team findings addressed: 9 (negative control and garbage arm), 10 (H3 provenance, `compress_runner`), 12 (record fields and independent reducedness check), 14 (preregistration drift).

## What v2 does and does not change

- **v2 governs the next run only.** It is a new frozen manifest; it contains seeds and a design, no results, no run.
- **No threshold from the original card is changed retroactively.** The card text above its "Deviations and amendments" section, the H1/H2/H3 statements and the falsification clauses are untouched. Where v2 adopts a number from the card's disclosed amendments (H2 read against the finite (m, t) bound instead of N^(1/4); negative control at bound + 4 bits), it does so for the next run, and the original reading stays on record. v1 files (`../seeds.json`, `../results*.jsonl`, `../RESULTS.md`) are not modified and keep their v1 labels.
- The `expect` field on a cell is an analysis label, not a pass/fail threshold: `must_fail` (negative control, and every garbage arm) comes from the card's own control semantics; `recoverable_by_determinant_bound` (offsets -8..-2) is the determinant sufficient condition, not a preregistered success rate; offsets 0 and +2 (`edge_no_expectation`) and +6 (`beyond_bound_informational`) freeze nothing.

## Top-level fields of `seeds_v2.json`

| field | meaning |
|:--|:--|
| `policy`, `study_id`, `schema_version`, `manifest_version`, `frozen` | `isogeny-labs/experiment-seeds/v1`; `coprsa-lead3-v2-20261129`; schema 2; frozen 2026-11-29 |
| `label`, `governs` | the evidence label and the "next run only" statement |
| `v1_manifest` | pointer to the unchanged v1 manifest and its base seed `7a22e12366c44ae4` |
| `base_seed_hex` | `8ffb7edf46f2c2cf`, the first 16 hex of SHA-256 of `isogeny-labs/coprsa/lead3/v2/2026-11-29`; new, so v2 instances are held out from v1 |
| `prng` | ChaCha12 via rand 0.8.8 `StdRng::from_seed`; seed32 = SHA-256(utf8(policy + `\|` + base + `\|` + stream)); deterministic Miller-Rabin; synthetic p, q = two 256-bit primes (top and low bit forced), p < q: the v1 generator unchanged |
| `stream_templates` | the stream name patterns (cell, instance, garbage, h3, dump, arm order) and whether each is shared, paired or independent |
| `grid` | m in {3,4,5,6}, t = m, delta 0.99, offsets, replicates 8, the u rule, negative control and garbage arm definitions, arms |
| `bounds` | the finite-bound formula, its source, RSA-155's exact log2 values, and per m: dimension, B_m, floor, asymptote, gap, and the envelope of B over every synthetic modulus the generator can produce |
| `public_instance` | RSA-155 n and p (p * q = n and both 256-bit checked when the file was generated) |
| `record_fields_added_in_v2` | the per-record fields the next panel binary must add |
| `dump_sample` | the 2 % sample of reduced bases for the external fpylll check, with its selection rule, per-stratum coverage and the 41 selected `(cell_id, arm)` pairs |
| `h3` | the H3 timing rule, the inadmissibility of `compress_runner`, the unchanged card thresholds, and the 41 H3 cells |
| `preconditions_before_any_run` | what must exist before the first reduction |
| `cells` | 512 grid cells (below) |

## Per-cell fields (`cells[]`)

| field | meaning |
|:--|:--|
| `cell_id` | `<public\|synthetic>:<stream>`, unique |
| `instance_kind` | `public` (RSA-155) or `synthetic` (seeded 512-bit semiprime) |
| `bits`, `m`, `t`, `lattice_dim` | modulus size 512; m in {3,4,5,6}; t = m; D = 2m + 1 |
| `u`, `k_known`, `offset_from_floor_bound` | unknown bits u = floor(B_m) + offset; known high bits k = 256 - u; offset in -8..+6 step 2 |
| `role` | `negative_control` at offset +4 (u = floor(B_m) + 4, must fail), otherwise `reach_grid` |
| `expect` | analysis label, see above |
| `replicate` | 0..7: a distinct N per replicate for synthetic cells; repeated timings plus distinct garbage draws for RSA-155 |
| `stream`, `instance_stream` | `coprsa/v2/<bits>/<m>/<u>/<replicate>` (public: `512pub`); the instance stream is the cell stream, so each (m, u, replicate) has its own N and the arms of one cell are paired on it |
| `arm_order` | ABBA counterbalancing: even replicate `compress, lll_hp, lll_f64`, odd reversed |
| `cell_seed_hex`, `instance_seed_hex` | derived seeds, recomputable from the policy, base and stream; the public cells have no instance seed |
| `garbage_arm` | stream `<cell stream>/garbage`, its seed, arm `compress`, expect `must_fail`: random k-bit p_high with the top bit set, redrawn if it equals the true high bits |

## Per-record fields in the next panel binary

Inherited from v1: `success`, `verified_pq_eq_n`, `matches_true_p`, `lll_reduced_exact`, `volume_preserved`, `status`, timings, `theory_finite_bits`, `theory_asymptotic_bits`. Added by v2: `p` (decimal), `b0` (first reduced vector), `lattice_dim`, `max_entry_bits_before` and `_after`, `u_minus_instance_bound`, reduce wall and CPU ms, `/proc/loadavg` at the start and end of each timed run, `dump_ref` (path and sha256) for the dump sample, and `arm` extended with `compress_garbage`. Each p is checked by one multiplication, never by the lattice code's own report.

## Dump sample

2048 reduction records (512 cells x (3 arms + garbage)); 41 chosen now (ceil of 2 %): 2 lowest SHA-256 keys per (m, arm label) stratum, then the lowest remaining keys. Each dump is run through fpylll `LLL.is_reduced` (delta 0.99, eta 0.51) in a fresh process, float type and precision recorded. `lll_hp` and `lll_f64` outputs act as a control of the checker. A disagreement between the in-binary exact check and fpylll on any dumped basis is a blocking finding. Raw dumps go to the store by sha256; hashes only in Git (the local environment has no S3).

## H3 timing

41 cells in `h3.cells`; instances from manifest streams, never `random.Random(7)`. Arms `compress`, `fplll_F1`, `fplll_F2` (A/A), ABBA. `compress_runner` is not admissible (no source in the repository): H3 uses the panel binary's `h3` subcommand on the same integer lattice, or is not run. The m = 20 (dim 41) cell is optional (`optional: true`) and capped at 7200 s.

## Known limits of this manifest

- The grid is anchored to RSA-155's bound; for a synthetic N the bound differs by up to about 0.6 bits below and 0.1 bits above, and the negative control u = floor(B_m) + 4 sits 3.06 to 4.00 bits past B_m at RSA-155's values and, over the synthetic envelope, 2.97 to 4.56 bits past an instance's own bound (m = 3: 2.97..3.69; m = 4: 3.84..4.56; m = 5: 3.20..3.93; m = 6: 3.37..4.10). v1's edge scan (not preregistered) had u = B + 1.1 failing 0/8 at m = 3 and B + 2.3 failing 0/8 at m = 5, so a must-fail expectation at about +3 or more is consistent with it, but is an expectation, not a measured fact. Every record carries `u_minus_instance_bound` and the analysis reports by both.
- A distinct N per (m, u, replicate) removes pairing across u within an m; arms within a cell remain paired.
- 8 replicates of RSA-155 are repeated timings of one deterministic instance (v1 finding): they replicate time and garbage draws, not N.
- Distinctness of the synthetic N is implied by distinct seeds (all 512 cell seeds are distinct) and must be checked by the panel binary when it generates them; no N has been generated here.
- Nothing was run: no panel binary, no fpylll, no timing. Generation took 0.046 s wall (local development check, `/proc/loadavg` 3.49 1.61 0.68 at start and 3.49 1.61 0.68 at end).

## Correction after verification (coordinator, 2026-11-29; verifier B1 in [../VERIFY-item5.md](../VERIFY-item5.md))

The external reducedness check specified above is **not fit for purpose as written**: fpylll 0.6.4 `LLL.is_reduced(M, delta, eta)` takes no float type or precision, and it returned `True` on unreduced 9×9 bases with 1,100- and 3,000-bit entries (the GSO `double` variant too). Item 3 observed the same false positive on the dim-41 `lll_reduce_hp` outputs, whose non-reducedness is proved by a volume argument. The panel's entries are 1,536–3,072 bits at 512-bit N, so the check as specified would pass invalid bases.

Amendment for the v2 run (a precondition, like the other binary changes listed above): the external check is fpylll `GSO.Mat` with `float_type="mpfr"` at precision 2·(max entry bits) + 400, followed by explicit size-reduction and Lovász tests on the GSO coefficients; `long double` is acceptable only below 1,000-bit entries. Record float type and precision per dump. The in-binary exact integer check remains primary; the external check exists to catch a shared-code bug in it. No other field of the manifest changes; `seeds_v2.json` and its hash are unchanged.
