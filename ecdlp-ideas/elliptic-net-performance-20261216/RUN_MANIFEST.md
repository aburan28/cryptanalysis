# Run manifest — exactly what was executed

Study `elliptic-net-performance-20261216`. Source commit
`278ba848c79000f472e4dfd30265305d6675a25b` (recorded in every record).
Binaries built once, before the first timed run:

```
cd /home/user/cryptanalysis/suite
cargo build --release --examples --bin ca-ic      # 4m 19s, exit 0
```

Host: one Claude Code cloud container, 4 CPUs, 15 GiB, shared tenancy; `perf`
not installed. Runs executed one at a time.

## Arm A — Zhang sphere search (`zhang_stage_a`, verbatim)

Primary panel (master seed), after Amendment 1:

```
./target/release/examples/zhang_stage_a \
  --seed-hex d60b4d1420fb1a69bb3f23dc8cab1343a02c66051b545cf5c8aefa65699a1754 \
  --koblitz 0:13:3,0:17:2,0:19:1 --fp 10:3,12:3,14:3,16:3 \
  --absence 0 --ecc2k130-spots 0 \
  --commit 278ba848c79000f472e4dfd30265305d6675a25b \
  --out results/arm_a_primary.jsonl            # 769.6 s, exit 0
```

Amendment 2 cell, appended to the same file:

```
./target/release/examples/zhang_stage_a \
  --seed-hex d60b4d1420fb1a69bb3f23dc8cab1343a02c66051b545cf5c8aefa65699a1754 \
  --koblitz 1:17:2 --fp '' --absence 0 --ecc2k130-spots 0 \
  --commit 278ba848c79000f472e4dfd30265305d6675a25b \
  --out results/arm_a_primary.jsonl            # 620.5 s, exit 0
```

A/A panel (second seed):

```
./target/release/examples/zhang_stage_a \
  --seed-hex d76c2fc72d3fbeeac750faa09cb8363cce7d80c97444e6dbae959d30d1e22a2d \
  --koblitz 0:13:1 --fp 10:3,12:3 --absence 0 --ecc2k130-spots 0 \
  --commit 278ba848c79000f472e4dfd30265305d6675a25b \
  --out results/arm_a_aa.jsonl
```

Per-cell seeding is `blake3::derive_key("isogeny-labs/zhang-stage-a/v1",
master || label)`, so a cell reproduces from its label alone — which is what
the replay control below exercises.

## Arm R — matched Pollard rho (`ca-ic rho`)

The `--seed` is the first 15 hex digits of the master seed,
`0x0d60b4d1420fb1a6 = 963969131106775462`.

```
./target/release/ca-ic rho --prime-bits 10,12,14,16 --koblitz-degrees 13,17,19 \
  --runs 3  --seed 963969131106775462 --out results/arm_r_rho.json
./target/release/ca-ic rho --prime-bits 10,12,14,16 --koblitz-degrees 13,17,19 \
  --runs 32 --seed 963969131106775462 --out results/arm_r_rho_runs32.json
```

The `--runs 32` report is the declared sensitivity run for P2 (section
"Predictions" of `REPORT.md`); both are kept.

## Arm B — structural EDS instrument (`eds_cost`, added by this study)

```
./target/release/examples/eds_cost \
  --primes 1009,2003,4001,8009,16001,32003 --repeats 3 --a 1 --b 1 \
  --commit 278ba848c79000f472e4dfd30265305d6675a25b > results/arm_b_eds.jsonl
```

## Analysis (no measurement; lays out recorded values only)

```
python3 analyze.py            # -> metrics.json, metrics_rho32.json
python3 tables.py             # -> TABLES.md
python3 replay_check.py       # -> replay/REPLAY.json
report-venv/bin/python -I figures/plot_perf.py   # -> figures/*.svg, *.png
```

## Replay control (PROTOCOL.md section 5)

```
./target/release/examples/zhang_stage_a --seed-hex d60b4d14…a1754 \
  --koblitz 0:13:1 --fp 10:1 --absence 0 --ecc2k130-spots 0 \
  --commit 278ba848… --out replay/arm_a_replay.jsonl        # 7.9 s
./target/release/examples/eds_cost --primes 1009 --repeats 1 \
  --commit 278ba848… > replay/arm_b_replay.jsonl
./target/release/ca-ic rho --prime-bits 10,12,14,16 --koblitz-degrees 13,17,19 \
  --runs 3 --seed 963969131106775462 --out replay/arm_r_replay.json
python3 replay_check.py
```

Verdict `replay/REPLAY.json`: `"pass": true` — four comparisons (arm A
`koblitz|a=0|m=13|rep=0` and `fp|bits=10|rep=0`, arm B `p=1009 rep=0`, and
arm R's whole `runs=3` report) are field-for-field identical to the primary
records once every wall-clock key is removed; zero differences.

## Post-run edit to `eds_cost.rs` (2026-12-16, after the run, disclosed)

The repository's clippy gate flagged one line of the new harness
(`n % d == 0` in its trial-division primality check → `n.is_multiple_of(d)`).
The line was changed after the run, so the committed source is one line
different from the binary that produced `results/arm_b_eds.jsonl`.

Materiality, checked rather than asserted: the helper runs once per prime
before any `Instant` is started, so it is outside every timed region. Arm B was
re-run in full with the fixed binary and its 18 records are **identical to the
recorded ones field for field**, timing fields excluded — order, rank of
apparition, `apparition_consistent`, `mult_law_holds`, periods and term counts
all unchanged. The re-run output was a materiality check only and is discarded;
the committed values are the original run's.
