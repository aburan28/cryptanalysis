# `ic hec` on the JMS genus-31 curves: C62, C93, C124

Index calculus with `ca-ic hec run` on the genus-31 hyperelliptic curves
of Jacobson, Menezes and Stein, "Solving elliptic curve discrete logarithm
problems using Weil descent" (J. Ramanujan Math. Soc. 16, 2001, Table 1).
These are published research curves, so they are within the repository's
target scope. Each run plants its own `D₂ = k·D₁` (seed 1) in the subgroup
of prime order `r`. A run passes when the recovered `k` satisfies
`D₂ = k·D₁` in the Jacobian and equals the planted `k`. `[pcc:unverified]`.

These are single runs on one 4-core cloud container (no isolation), so they
are not benchmark records and the times are for orientation only. The
hyperelliptic DLP is solved on the published curve. The elliptic-curve
instance of the paper and the Weil-descent map to it are not reproduced.

## Files

- `jms_curves.py`: Table 1 as CLI arguments (`--shell C124` prints
  `FLD F H ORD R`); the transcription was checked term by term against the
  paper.
- `run.sh`: the command of each run, from `suite/`.
- `CHALLENGE.md`: the challenge labels and protocol, committed (`b7495c002`)
  before any challenge target was drawn.
- `verify_jms.py`: an independent check of a report, sharing no code with
  the Rust engine. It has its own `F_{2^k}` and Cantor arithmetic in
  Python, and checks the curve (monic model included), that `D₁` and `D₂`
  are valid reduced divisors, `r·D₁ = r·D₂ = 0`, `k·D₁ = D₂`, and the
  challenge seed digest:
  `python3 -I -B verify_jms.py C93 c93-run.json c93-challenge.json`.
- `cNN-run.json`: the planted run; `cNN-challenge.json`: the challenge run
  reusing its relations; `*.log`: stderr with the `[ic-fast]` progress
  lines (runs shorter than the progress interval have none).
- `cNN-challenge-rel.jsonl.gz`: the fresh relations of each challenge run.
  The file has an `ic.hec.relations/v1` header line, then one relation per
  line. Rerunning the same command with the uncompressed file resumes the
  run or replays its linear algebra.
- The planted runs' relation files are data files that the repository's
  policy keeps in the artifact store, not in Git, and this session had no
  store credentials. They are listed by SHA-256 of the uncompressed file
  (lines include the header) and are not uploaded yet:

  | file | lines | SHA-256 |
  |:--|--:|:--|
  | `c62.rel` | 1,672 | `3c6668d393d794099d4a0e5d30ee86419e15f45b9de5a166d57ac907be0a7243` |
  | `c93.rel` | 3,897 | `b6e19225b1878110f9b7df832ae24f3cdff6f5b80335b527862d93557c63a9aa` |

  The reports alone carry everything `verify_jms.py` needs to check a
  result: the curve, `D₁`, `D₂` and `k`.
- `c62-generic-run.json`: C62 on the generic single-threaded walk, from
  commit `ddc068838` before this work (clean tree), for comparison.
- `c93-wiedemann-run.json`: the C93 relations of `c93-rel.jsonl.gz`
  resumed (0 trials) with the Wiedemann finish forced
  (`HG_SPARSE_ITERATIVE_MIN=1000`). Elimination stops at 1,550 live
  columns (32,675 entries), and Wiedemann (4,651 products) recovers the
  same `k` in 2.5 s; a check of the solver path that C124 uses natively.

## Results

Unless noted, every run used one binary built from commit `318113d77`
(clean tree; binary BLAKE3 `57e41b5ace7fe3e7…`, the full hash is in each
report). The curve seed and run seed are 1, with 4 walk threads, on a
4-core x86-64 container with AVX2. Columns count `P` and `P̄` separately,
so they are twice the JMS factor-base size. Rows are the vertical relations
`div(π)` plus the walk ("anchored") relations.

| run | B | columns | walk relations | trials | trials / relation (JMS 2001) | relations s | LA s | total s | `k` |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|:--|
| C62 planted | 7 | 3,288 | 1,671 | 682,580 | 408 (400) | 2.4 | 0.06 | 6.6 | 1023424478648610255 |
| C62 challenge | 7 | 3,288 | 13 new + 1,671 reused | 5,120 | | 0.4 | 0.06 | 3.3 | 1745997294788408738 |
| C93 planted | 5 | 7,744 | 3,896 | 111,744,000 | 28,682 (28,050) | 237.7 | 1.12 | 247.2 | 2220330656356785980106905246 |
| C93 challenge | 5 | 7,744 | 8 new + 3,896 reused | 150,528 | | 1.2 | 1.01 | 7.9 | 3296473133471986008384207024 |
| C124 planted | 5 | 227,456 | in progress | | | | | | |

The measured smooth rates are 0.002448 (C62) and 3.487·10⁻⁵ (C93),
against the planner's 0.002458 and 3.633·10⁻⁵. Every run verified
`k·D₁ = D₂` in the group, with no replay failures. `verify_jms.py`
passes on every report. It fails a report whose `k` is off by one, and
one whose `D₂` has a corrupted coefficient (negative controls, run
2026-12-03).

For orientation only (single runs, not a benchmark record):
`c62-generic-run.json`, the same C62 instance on the generic engine before
this work, took 714,884 trials and 1,820.9 s of relation search on one
thread.

## C124 (in progress)

Relation collection started at 08:10 UTC with run seed 1 (`c124-part1.log`,
binary BLAKE3 `ca-ic-c124`, an uncommitted build of the code later
committed as `ecf4ee8b6`). It was stopped at about 2,250 s with 25,101
relations on file (the last progress line reads 624,797,696 trials and
23,880 relations at 2,160 s), so that the rest could run on the clean
binary. Part 2 resumes that relation file with run seed 2 (fresh walks, so
the part-1 walks are not repeated) on the `318113d77` binary.
