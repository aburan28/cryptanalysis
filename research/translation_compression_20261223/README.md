# Translation-by-G compression — exotic lane 10

Status: `KILL_FULL_RANK_AND_FULL_COST`; all outcomes are `[pcc:unverified]`. PR #3416.

## Question and frozen acceptance rule

Can exact translation by `G` on functions of `E(F_p)` use coordinate structure to locate the component associated with `Q=[d]G` with total work strictly below `sqrt(r)`? The function space is the full delta basis `delta_O` and `delta_(x,y)`, with affine points ordered lexicographically by `(x,y)`. The action is `T_G delta_P = delta_(P+G)`.

A candidate matters only if its complete on-the-fly construction, exact certificate, target eigencomponent evaluation, scalar extraction, and coordinate verification satisfy `charged_total^2 < r`. Full `r x r` materialization is a charged control. Generic cyclic Fourier diagonalization is also a control and is not presented as a new solver. The protocol and seeds were committed before any panel run:

- `PROTOCOL.json`, including one dated pre-outcome accounting amendment; SHA-256 \seqsplit{606a9b79cd756444ddca79440bd265cc9f3754946c63bc569f4ceb6a63f838ab}.
- `SEEDS.json`; SHA-256 \seqsplit{7b7bb6b6b752ba354bb9b0072a30d3f1092ec1963ac43437e1b1ccf398a82264}. The final documentation-only replay-wording correction leaves all frozen inputs and evidence unchanged; `panel.corrected.json` retains its original protocol binding \seqsplit{261987c4a8251243820a4c7973f5cfdb9dc7e1f792a2154e685404a6befb96dd} and seed binding \seqsplit{09ffb3dbcbcdfd0e31867030145e71400fd2e61f1c1f02c4863683609e7d33e6}.
- Public toys: `y^2=x^3+2` over `F_211`, `r=199`, `G=(4,53)`; and `y^2=x^3+3x+6` over `F_10007`, `r=10039`, `G=(5,4270)`.
- Evaluator custody: fixture scalars construct `Q` and compare expected outcomes. `PublicInstance` exposes only the curve, generator, target coordinates, and subgroup order. The small control evaluates every nonzero scalar; the large curve uses four frozen streams.
- Exact nulls: every target checks nonzero `d+1 mod r`; two seeded Fisher-Yates permutations are passed to a fallible extraction interface that recomputes translation-by-G and must return an error before spectral extraction.

## Implementations tested

1. **Coordinate on-the-fly action.** The group-law rule takes `E,G`; the complete certified representation also retains the full `r`-point coordinate basis, `r` image indices, and an `r`-entry public orbit/log table, with a transient orbit hash map. Storage is linear in `r`. The exact certificate checks every basis point, uniqueness, the repeated-addition orbit, and an `[orbit]G=P` scalar-multiplication cross-check.
2. **Exact low-rank screen.** At `r=199` only, materialize all `39,601` entries and compute exact rank over `F_211`. Rank at most eight was required to retain this representation. Dense writes, zero tests, arithmetic, setup, and the action certificate are charged.
3. **Algebraic spectral control.** For prime `ell=k*r+1`, choose an exact primitive `r`-th root `zeta`. The first character coefficient of `delta_Q` is `zeta^d`. Direct evaluation scans the entire coordinate basis. The component cross-check reads the target's public orbit-table entry, which directly exposes `d` before BSGS; thus the implementation demonstrates no coordinate-specific extractor. Exact multiplicative BSGS still extracts `d` from the spectral component, and `[d]G=Q` is the acceptance certificate. This is generic diagonalization plus generic DLP with fully disclosed table setup.

## Outcome

The pre-review panel ran at source commit `b209f42095` with `ca-icx` SHA-256 \seqsplit{479f043238b1002401d8fe7998efc3d670203f50362e37c13ff39da3a967c908}. It returned `KILL_FULL_RANK_AND_FULL_COST`, but its `work_squared` fields incorrectly serialized `total`; those fields are superseded by the corrected evidence below.

The corrected panel ran at source commit `245928d511` with `ca-icx` SHA-256 \seqsplit{2c2be9881837d0f5cf7af3586846dfbe6dd2310195dd2b8478ef36a4ade6f876}. It returned `KILL_FULL_RANK_AND_FULL_COST`; every one of the 202 `work_squared` fields equals `charged_total * charged_total`. Examples are `11113 -> 123498769`, `11182 -> 125037124`, and `893472 -> 798292214784`. `[pcc:unverified]`

`certified_sub_rho_construction_recovery = false`. `[pcc:unverified]`

| Exact quantity | `toy-199` | `toy-10039` |
| --- | ---: | ---: |
| Coordinate basis / subgroup order | 199 | 10,039 |
| Group-law rule inputs (`E,G`) | 2 | 2 |
| Complete certificate storage | linear: full basis, images, orbit/log table | linear: full basis, images, orbit/log table |
| Public orbit/log-table entries | 199 | 10,039 |
| Dense entries avoided by on-the-fly evaluation | 39,601 | 100,781,521 |
| Exact full-basis action-certificate work | 8,290 | 673,391 |
| Dense control entries / exact rank | 39,601 / 199 | not allocated |
| Dense writes / complete dense-control work | 39,800 / 77,338 | none |
| Spectral modulus `ell` | 797 | 100,391 |
| Targets recovered | 198/198 | 4/4 |
| Complete recovery work, minimum–maximum | 11,113–11,197 | 893,437–893,565 |
| `floor(sqrt(r))` | 14 | 100 |
| Minimum work divided by `floor(sqrt(r))` | 11,113/14 | 893,437/100 |
| Certified paths with `work^2 < r` | 0 | 0 |

The full translation permutation has rank 199, exceeding the frozen rank-eight screen. The group-law rule uses only `E,G`, but the complete certificate has linear storage and its full-basis work already exceeds the threshold before target extraction. The spectral control recovered every scalar, including large-curve `d = 5464, 8435, 4513, 5507`. Its component cross-check directly reads the public orbit/log table entry for the target, exposing `d` before BSGS; this is not a coordinate-specific recovery mechanism. Its complete charged path remains full-cost. `[pcc:unverified]`

All 202 wrong-d nulls were nonzero and rejected, with `d=198` wrapping to `1`. Both seeded random permutations were passed through the fallible extraction interface, which recomputed translation-by-G and returned an actual error before spectral extraction. No representation was escalated. `[pcc:unverified]`

The pre-review separate-process replay rebuilt from public coordinates with the same Rust implementation and matched canonical mathematical JSON exactly: canonical SHA-256 \seqsplit{1c2641bdd86c74e4066e0c291ab55827a868093520d5dedbd0a76ef2be20c6e8}. This is deterministic reproduction, not an independent verifier. Pre-review raw-file SHA-256 values are \seqsplit{78326cf8e1658d656369093b9ad0b91fa9b029019e201c164a4e107f04189ae7} for `panel.json` and \seqsplit{80b651fdd15a3a7671f45d12002a2fee6471bc92cde624e84dbdabdf91c750ee} for `replay.json`. `[pcc:unverified]`

Corrected separate-process replay used the same Rust implementation and matched canonical mathematical JSON SHA-256 \seqsplit{5be94d77647412b6342697c70d057244c9a04cfcf515febf2e74f808538348a2}. Its output explicitly records `same_implementation_deterministic_reproduction=true` and `independent_verifier=false`. Corrected raw-file SHA-256 values are \seqsplit{4273e502ba4f9c56cacc9559ee9d4231349d205d89d7def885221c69a6e0e5c5} for `panel.corrected.json` and \seqsplit{0717beda47d0891aae109ba384d73d958b56201fa5f726add227d2b973c3d89d} for `replay.corrected.json`. `[pcc:unverified]`

S3 artifact upload failed first for missing remote configuration and then with `NoCredentials`. Durable evidence is instead in Git checkpoint `snapshots/20261224T205357Z-b209f4209535/` at checkpoint commit \seqsplit{a1be32524fb1a85aedf1b139afa38c71a2cd918b}; its nested `untracked.tar.gz` was listed and contains both pre-review raw files and the retained invalid first panel/replay. Corrected checkpoint `20261224T215925Z-245928d51183` at commit `83f0290fa9f23b9fbe6b56acf0d8524a56aeb2ad` was listed after the Git fetch and contains all six raw files: corrected, pre-review, and invalid pairs. The invalid pair documents the wrong-d wrap defect and is not outcome evidence.

![Exact evaluator, charged controls, nulls, and escalation gate](translation-compression.png)

The canonical graph sources checked during this search had no translation-compression edge to update. This PR adds the experiment-specific SVG source, its PNG rendering, and the report PDF; no unrelated graph is changed. Rebuild from this directory with:

```sh
pandoc README.md --pdf-engine=pdflatex -V geometry:margin=0.7in \
  -V fontsize=10pt -V header-includes='\usepackage{seqsplit}' \
  -o translation-compression.pdf
gs -q -dNOPAUSE -dBATCH -dSAFER -sDEVICE=pdfwrite \
  -dPDFSETTINGS=/screen -sOutputFile=translation-compression.screen.pdf \
  translation-compression.pdf
qpdf --stream-data=compress --object-streams=generate \
  --recompress-flate --compression-level=9 \
  translation-compression.screen.pdf translation-compression.optimized.pdf
mv translation-compression.optimized.pdf translation-compression.pdf
rm translation-compression.screen.pdf
```

## Development and infrastructure history

- The first compile found a moved `points` vector in basis construction; ownership was fixed before tests ran. The first completed release run then rejected the generator because `lift_x` did not produce the declared numeric ordinate order; the basis now sorts explicitly with the same comparator used by binary search, and every ordering comparison is charged. The next run passed action/rank and spectral tests but found a literal mismatch in the small target-rule dispatcher; the full frozen string is now matched exactly. The following run rejected the initial 70-character master seed before producing targets; `SEEDS.json` now records the pre-outcome 256-bit repair and its new hash. The first CLI panel recovered its targets but inspection found that `d=198` emitted `wrong_d=199` (zero modulo `r`) instead of the frozen nonzero representative `1`; that panel/replay pair is retained as `*.invalid-wrong-d.json`, and the subsequently accepted pre-review panel correctly contains `wrong_d=1`.
- Source audit caught the scalar-multiplication cross-check using a lexicographic index where the orbit index was required, then caught the same distinction in the direct spectral sum. Both were corrected before any panel outcome; superseded builds were cancelled rather than cited as results.
- Per-target field-table setup, hash/seen-table accesses, primality trials, rank zero tests, and dense writes were added to the pre-outcome accounting amendment.
- An accidental `cargo fmt --all` with the active formatter touched unrelated files. All unrelated edits were reverted. Changed-file `rustfmt --config skip_children=true --check` passes; the all-suite check still reports pre-existing drift outside this lane.
- Early release builds hit the 15-minute harness ceiling or were explicitly superseded by the fixes above. Only completed test and CLI commands are cited as verification.
- Independent review found that `work_squared` serialized `total`, that complete certificate storage and direct table recovery were under-disclosed, and that random-permutation spectral refusal and replay independence were asserted without sufficient execution. Source `245928d511` fixes the field with tests, reports linear storage and direct table scalar exposure, executes both permutations through the fallible extractor, and labels replay as same-implementation deterministic reproduction. Corrected evidence was added without overwriting prior raw files.
- Final review found residual replay wording in `SEEDS.json`. The documentation-only correction now specifies same-implementation deterministic reproduction and full-document structural JSON equality, without deleting fields. Master seed, streams, PRNG, frozen inputs, evidence bytes, work counts, and outcomes are unchanged; current manifest hashes are listed above and old evidence bindings are retained explicitly.

## Verification commands and remaining gaps

- Pre-review `cargo test --release --lib translation_compression`: **4 passed, 0 failed**; review-fix source `245928d511`: again **4 passed, 0 failed**, including direct `work_squared` and fallible-extractor assertions; test execution 0.28s after a 12m16s release build.
- Review-fix `cargo build --release --bin ca-icx`: corrected binary built in 6m24s.
- The corrected frozen panel and replay commands below both completed; same-implementation deterministic reproduction matched canonical JSON exactly.

```sh
suite/target/release/ca-icx translation-compression \
  --protocol research/translation_compression_20261223/PROTOCOL.json \
  --seeds research/translation_compression_20261223/SEEDS.json \
  --output research/translation_compression_20261223/evidence/panel.corrected.json --json

suite/target/release/ca-icx translation-compression-replay \
  --protocol research/translation_compression_20261223/PROTOCOL.json \
  --seeds research/translation_compression_20261223/SEEDS.json \
  --input research/translation_compression_20261223/evidence/panel.corrected.json \
  --output research/translation_compression_20261223/evidence/replay.corrected.json --json
```

- `rustfmt --config skip_children=true --check` on the changed Rust files and `git diff --check`: passed.
- `python3 tools/pcc/pcc.py lint-prose ...` and `python3 tools/prepush_research_gate.py --base origin/main`: passed with zero touched ledger claims.
- `cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings`: pre-review active-toolchain run failed on 40 unrelated diagnostics; the review-fix run on clippy 0.1.101 failed on 42 unrelated diagnostics. No diagnostic names `translation_compression.rs`. Rust 1.87 clippy also failed on pre-existing diagnostics, including an old-toolchain unknown-lint error. These strict gates remain red and were not weakened.
- The all-suite `cargo fmt --all --check` reports pre-existing formatting drift outside this diff. Changed-file rustfmt passes.

The remaining mathematical gap is a coordinate-structure candidate whose complete certified recovery satisfies `charged_total^2 < r`. The next discriminating obligation, controls, and unblock conditions are in `problems/translation-compression-full-basis-cost.md`. No matched-rho speedup, asymptotic lower bound, production-curve result, or verified PCC standing is claimed. `[pcc:unverified]`

The shared atlas was read but not modified because this task is confined to its designated worktree. S3 artifact upload remains blocked by missing credentials; Git checkpoint custody is verified. `[pcc:unverified]` `T-948-reserved ACTIVE` remains untouched, and overlapping escalation is blocked until its owner releases it.

## Sources checked

- Newest session log: `docs/session-logs/2026-12-19.md`.
- `crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-coordinate-revealing-oracles.yaml`: coordinate access remains a time-bounded question; generic-model non-simulation is not a speedup. `[pcc:unverified]`
- `crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-coordinate-statistic-leakage.yaml`: earlier coordinate statistics had no stable above-random candidate in the recorded census.
- `crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-hashed-factor-base-tensor-ecdl.yaml`: tensor contraction remains conditional and lacks an admitted concrete advantage at deployed sizes.
- `crypto-autoresearcher:knowledge/leads/ecdlp/ic-engine/LEAD-ICE-semaev-tensor-rank-waring.yaml`: exact low rank alone does not supply a charged target evaluator.
- `suite/src/cryptanalysis/coordinate_search.rs` and `coordinate_quotients.rs`: existing exact toy field, curve, coordinate-chart, and translation machinery reused here.
- Retrieval limits: `scripts/research-kb` had no executable backend. `lead_atlas.py --match` failed because the external checkout lacked its `orchestration` Python package; the primary atlas rows above were read directly.

## Reservation and infrastructure records

`T-948-reserved ACTIVE` remains untouched. Any overlapping ownership change or escalation is blocked until its owner releases that reservation.

The initial S3 checkpoint upload returned HTTP 403. The supported Git transport succeeded; checkpoints before implementation and before the panel are recorded on the branch's checkpoint ref and in the snapshot metadata above. The pre-existing bench-record gate failure on `20261104T0352Z-descent-walks-k0n53.json` is unrelated to this non-benchmark operation-count diagnostic.

Host and tool versions are in `ENVIRONMENT.md`. No wall-time, memory, or production-curve claim is made.
