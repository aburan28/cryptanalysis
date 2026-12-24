# Translation-by-G compression — exotic lane 10

Status: `KILL_FULL_RANK_AND_FULL_COST`; all outcomes are `[pcc:unverified]`. PR #3416.

## Question and frozen acceptance rule

Can exact translation by `G` on functions of `E(F_p)` use coordinate structure to locate the component associated with `Q=[d]G` with total work strictly below `sqrt(r)`? The function space is the full delta basis `delta_O` and `delta_(x,y)`, with affine points ordered lexicographically by `(x,y)`. The action is `T_G delta_P = delta_(P+G)`.

A candidate matters only if its complete on-the-fly construction, exact certificate, target eigencomponent evaluation, scalar extraction, and coordinate verification satisfy `charged_total^2 < r`. Full `r x r` materialization is a charged control. Generic cyclic Fourier diagonalization is also a control and is not presented as a new solver. The protocol and seeds were committed before any panel run:

- `PROTOCOL.json`, including one dated pre-outcome accounting amendment; SHA-256 \seqsplit{37b6101fa21d9c446fdd381216e03a169905e929c0f89cb07dab82ec988c77ca}.
- `SEEDS.json`; SHA-256 \seqsplit{09ffb3dbcbcdfd0e31867030145e71400fd2e61f1c1f02c4863683609e7d33e6}.
- Public toys: `y^2=x^3+2` over `F_211`, `r=199`, `G=(4,53)`; and `y^2=x^3+3x+6` over `F_10007`, `r=10039`, `G=(5,4270)`.
- Evaluator custody: fixture scalars construct `Q` and compare expected outcomes. `PublicInstance` exposes only the curve, generator, target coordinates, and subgroup order. The small control evaluates every nonzero scalar; the large curve uses four frozen streams.
- Exact nulls: every target checks `d+1 mod r`; two seeded Fisher-Yates permutations must fail the translation certificate and refuse spectral extraction.

## Implementations tested

1. **Coordinate on-the-fly action.** Store `E` and `G`, evaluate `P+G` with the suite's exact affine group law, and locate images in the coordinate basis by binary search. The exact certificate checks every basis point, uniqueness, the repeated-addition orbit, and an independent `[orbit]G=P` scalar-multiplication replay.
2. **Exact low-rank screen.** At `r=199` only, materialize all `39,601` entries and compute exact rank over `F_211`. Rank at most eight was required to retain this representation. Dense writes, zero tests, arithmetic, setup, and the action certificate are charged.
3. **Algebraic spectral control.** For prime `ell=k*r+1`, choose an exact primitive `r`-th root `zeta`. The first character coefficient of `delta_Q` is `zeta^d`. Direct evaluation scans the entire coordinate basis. Exact multiplicative BSGS extracts `d`, and `[d]G=Q` is the only acceptance certificate. This is generic diagonalization plus generic DLP, fully charged and never promoted as a coordinate solver.

## Outcome

The accepted panel ran at source commit `b209f42095` with `ca-icx` SHA-256 \seqsplit{479f043238b1002401d8fe7998efc3d670203f50362e37c13ff39da3a967c908}. It returned `KILL_FULL_RANK_AND_FULL_COST`.

`certified_sub_rho_construction_recovery = false`. `[pcc:unverified]`

| Exact quantity | `toy-199` | `toy-10039` |
| --- | ---: | ---: |
| Coordinate basis / subgroup order | 199 | 10,039 |
| Points stored by the on-the-fly action (`E,G`) | 2 | 2 |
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

The full translation permutation has rank 199, exceeding the frozen rank-eight screen. The two-point on-the-fly formula is exact but its full action certificate already exceeds the threshold before target extraction. The spectral control recovered every scalar, including large-curve `d = 5464, 8435, 4513, 5507`, through exact `zeta^d` certificates and multiplicative BSGS; its complete charged path remains full-cost. `[pcc:unverified]`

All 202 wrong-d nulls were nonzero and rejected, with `d=198` wrapping to `1`. Both seeded random permutations failed the exact action certificate and refused spectral extraction. No representation was escalated. `[pcc:unverified]`

The separate-process replay rebuilt from public coordinates and matched canonical mathematical JSON exactly: canonical SHA-256 \seqsplit{1c2641bdd86c74e4066e0c291ab55827a868093520d5dedbd0a76ef2be20c6e8}. Raw accepted-file SHA-256 values are \seqsplit{78326cf8e1658d656369093b9ad0b91fa9b029019e201c164a4e107f04189ae7} for `panel.json` and \seqsplit{80b651fdd15a3a7671f45d12002a2fee6471bc92cde624e84dbdabdf91c750ee} for `replay.json`. `[pcc:unverified]`

S3 artifact upload failed first for missing remote configuration and then with `NoCredentials`. Durable evidence is instead in Git checkpoint `snapshots/20261224T205357Z-b209f4209535/` at checkpoint commit \seqsplit{a1be32524fb1a85aedf1b139afa38c71a2cd918b}; its nested `untracked.tar.gz` was listed and contains both accepted raw files and the retained invalid first panel/replay. The invalid pair documents the wrong-d wrap defect and is not outcome evidence.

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

- The first compile found a moved `points` vector in basis construction; ownership was fixed before tests ran. The first completed release run then rejected the generator because `lift_x` did not produce the declared numeric ordinate order; the basis now sorts explicitly with the same comparator used by binary search, and every ordering comparison is charged. The next run passed action/rank and spectral tests but found a literal mismatch in the small target-rule dispatcher; the full frozen string is now matched exactly. The following run rejected the initial 70-character master seed before producing targets; `SEEDS.json` now records the pre-outcome 256-bit repair and its new hash. The first CLI panel recovered its targets but inspection found that `d=198` used zero as the wrong-d null instead of the frozen nonzero wrap to one; that panel/replay pair is retained as `*.invalid-wrong-d.json`, and the corrected code is being revalidated before the accepted panel.
- Source audit caught independent scalar replay using a lexicographic index where the orbit index was required, then caught the same distinction in the direct spectral sum. Both were corrected before any panel outcome; superseded builds were cancelled rather than cited as results.
- Per-target field-table setup, hash/seen-table accesses, primality trials, rank zero tests, and dense writes were added to the pre-outcome accounting amendment.
- An accidental `cargo fmt --all` with the active formatter touched unrelated files. All unrelated edits were reverted. Changed-file `rustfmt --config skip_children=true --check` passes; the all-suite check still reports pre-existing drift outside this lane.
- Early release builds hit the 15-minute harness ceiling or were explicitly superseded by the fixes above. Only the final completed test and CLI commands will be cited as verification.

## Verification commands and remaining gaps

- `cargo test --release --lib translation_compression`: final corrected source, **4 passed, 0 failed**, 4,593 filtered out; test execution 0.17s after a 4m24s release build.
- `cargo build --release --bin ca-icx`: final corrected binary built in 2m31s.
- The actual frozen panel and replay commands below both completed; canonical replay matched exactly.

```sh
suite/target/release/ca-icx translation-compression \
  --protocol research/translation_compression_20261223/PROTOCOL.json \
  --seeds research/translation_compression_20261223/SEEDS.json \
  --output research/translation_compression_20261223/evidence/panel.json --json

suite/target/release/ca-icx translation-compression-replay \
  --protocol research/translation_compression_20261223/PROTOCOL.json \
  --seeds research/translation_compression_20261223/SEEDS.json \
  --input research/translation_compression_20261223/evidence/panel.json \
  --output research/translation_compression_20261223/evidence/replay.json --json
```

- `rustfmt --config skip_children=true --check` on the changed Rust files and `git diff --check`: passed.
- `python3 tools/pcc/pcc.py lint-prose ...` and `python3 tools/prepush_research_gate.py --base origin/main`: passed with zero touched ledger claims.
- `cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings`: failed on 40 pre-existing diagnostics in unrelated modules; no diagnostic names `translation_compression.rs`. Rust 1.87 clippy also failed on pre-existing diagnostics, including an old-toolchain unknown-lint error. These strict gates remain red and were not weakened.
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
