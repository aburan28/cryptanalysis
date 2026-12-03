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
  same `k` in 2.5 s. That check used the square-cut finish that later
  failed on C124 (see the C124 section).
- `c124-part1.log`, `c124-part2.log`: progress of the two C124 relation
  processes; `c124-squarecut-replay.json` and `.log`: the failed linear
  algebra replayed; `c124-run.log`: the Wiedemann progress of the C124
  solve (`HG_VERBOSE=1`).

## Results

The C62 and C93 runs used one binary built from commit `318113d77`
(clean tree; binary BLAKE3 `57e41b5ace7fe3e7…`, the full hash is in each
report). The curve seed and run seed are 1, with 4 walk threads, on a
4-core x86-64 container with AVX2. Columns count `P` and `P̄` separately,
so they are twice the JMS factor-base size. Rows are the vertical relations
`div(π)` plus the walk ("anchored") relations. The C124 runs and their
binaries are described in the C124 section.

| run | B | columns | walk relations | trials | trials / relation (JMS 2001) | relations s | LA s | total s | `k` |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|:--|
| C62 planted | 7 | 3,288 | 1,671 | 682,580 | 408 (400) | 2.4 | 0.06 | 6.6 | 1023424478648610255 |
| C62 challenge | 7 | 3,288 | 13 new + 1,671 reused | 5,120 | | 0.4 | 0.06 | 3.3 | 1745997294788408738 |
| C93 planted | 5 | 7,744 | 3,896 | 111,744,000 | 28,682 (28,050) | 237.7 | 1.12 | 247.2 | 2220330656356785980106905246 |
| C93 challenge | 5 | 7,744 | 8 new + 3,896 reused | 150,528 | | 1.2 | 1.01 | 7.9 | 3296473133471986008384207024 |
| C124 planted | 5 | 227,456 | 113,752 | about 2.92·10⁹ | about 25,700 (25,576) | about 7,700 | 1,694 | | 8859299800632541732647281140851563098 |
| C124 challenge | 5 | 227,456 | 8 new + 113,752 reused | 149,504 | | 8.1 | 1,712 | 1,875.4 | 430567588241348299261322187960722322 |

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

## C124

C124 has a 124-bit prime `r`, and its factor base at `B = 5` has 227,456
columns (113,728 pairs `P`, `P̄`, the JMS count). It took three processes
on one relation file, `c124.rel`. Every line was kept:

| file | lines | SHA-256 |
|:--|--:|:--|
| `c124.rel` | 113,753 | `0b4236b3a0e9394422cb4a699f533377f565b4e731501d929244385cbf7f3f53` |

1. **Part 1** (`c124-part1.log`): run seed 1, from 08:10 UTC, on an
   uncommitted build (SHA-256 of the binary
   `17d5feaa2110cc5a8a0db292b8242c3d55ddd9287b0f1c708511e2f2789840e5`)
   of the engine later committed as `ecf4ee8b6`. It was stopped at about
   2,250 s with 25,101 relations on file, so that the rest could run on a
   committed binary; for part of that time a build shared the CPU (the rate
   fell from 437k to 289k trials/s). Its last progress line reads
   624,797,696 trials and 23,880 relations at 2,160 s.
2. **Part 2** (`c124-part2.log`): the `318113d77` binary (clean tree),
   `--run-seed 2` (fresh walks), resuming the part-1 file. Round 1 collected
   the remaining 88,651 relations in about 5,460 s (2,238,968,832 trials and
   87,637 relations at the 5,400 s line, about 414k trials/s on 4 threads).
   Its linear algebra failed (below), and round 2 walked again from the same
   streams, so every smooth point it found was a duplicate (0 of 28,448 new
   relations after 960 s). The process was stopped at the session's 2 h
   limit with no report.
3. **Linear algebra** (`c124-run.json`, `c124-run.log`): the `f7178de03`
   binary (clean tree, BLAKE3 `4ebbd0d062ed094b…`), the same command as
   part 2 with the file complete: 0 trials, one round, 1,694 s.

The trial count of the relation phase comes from the progress lines,
because parts 1 and 2 were stopped before they wrote a report: about
6.57·10⁸ (part 1, at the 26,164 trials per relation of its last line)
plus about 2.265·10⁹ (part 2), so about 2.92·10⁹ trials for 113,752
relations. That is about 25,700 per relation and a smooth rate of about
3.9·10⁻⁵, against 3.935·10⁻⁵ from the planner and 25,576 trials per
relation in JMS 2001.

**The failed linear algebra.** `c124-squarecut-replay.json` replays the
complete file on the `318113d77` engine (binary BLAKE3 `57e41b5ace7fe3e7…`;
the report names HEAD `925aad81c`, which changed only evidence files) with
`--max-trials 1`. Structured elimination leaves 30,204 unknowns. That
version cut the live rows to a square system by dropping the longest
surplus rows (581,292 entries). The minimal polynomial Wiedemann found had
degree 30,194 of 30,204, so the square system was singular. Its solution
failed the dropped rows, and the solver reported the system inconsistent
(`consistent: false`). Commit `f7178de03` keeps all 37,143 live rows and
solves the normal equations `Aᵀ D A z = Aᵀ D b` with a random diagonal `D`
(1,329,377 entries). There the minimal polynomial has full degree 30,204,
and 90,613 products give `k` in one attempt. It also gives later rounds and
resumed runs fresh walk streams.

The recovered `k` satisfies `k·D₁ = D₂` in the group and equals the
planted `k`. The run replayed 24 sampled rows in the group with no
failures, and `verify_jms.py` passes the report. Its negative controls
fail: `k + 1`, and a `D₂` with one flipped coefficient bit.

**Challenge** (`c124-challenge.json`, `c124-challenge.log`,
`c124-challenge-rel.jsonl.gz`): the pre-registered label, the same binary
and a clean tree, with `--reuse-relations c124.rel --reuse-log` set to the
planted `k`. The 113,752 planted relations became rows in `D₁` alone, after
the run checked `k·D₁` against the file's `D₂`. Then 4 walks found 8 fresh
relations in 149,504 trials, and the linear algebra (38,124 live rows,
31,180 unknowns, minimal polynomial of full degree) gave
`k = 430567588241348299261322187960722322`. The run verified
`k·D₁ = D₂` and replayed 24 sampled rows in the group with no failures.
`verify_jms.py` passes the report. It also checks that the seed digest is
SHA-256 of the label committed in `b7495c002` and that `D₁` is the planted
base.

For context only (other hardware and software, 2001; not a comparison):
JMS report 379 CPU-days of relation search on about 200 processors and 3
days 17 hours of linear algebra for C124. Here the relation search took
about 7,700 s on 4 threads of one container, and the linear algebra
1,694 s.

## C155: projection only (not run)

C155 (155-bit `r`) is the one curve of Table 1 that JMS did not solve.
`c155-rate.json` and `c155-rate.log` record a 10⁸-trial walk on it with
the C124 binary (`--bound 4 --force --max-trials 100000000`; the report
reads `failed` because the trial budget ran out, as intended). The
factor base has 273,056 columns, so about 136,552 relations are needed.
Results:

- 482k trials/s on 4 threads;
- 73 smooth points, a smooth rate of 7.3·10⁻⁷ (95 % Poisson interval
  5.6–9.0·10⁻⁷), against the planner's 8.86·10⁻⁷.

That puts the relation search at 1.5–1.9·10¹¹ trials: about 3.7–4.5 days
on this 4-core container, or 355–431 thread-hours. The linear algebra
would run modulo a 155-bit prime, above the two-limb ring, so it is slower
per product than for C124, and it would cover a larger system (not
measured). Running it needs remote compute and an owner decision.
