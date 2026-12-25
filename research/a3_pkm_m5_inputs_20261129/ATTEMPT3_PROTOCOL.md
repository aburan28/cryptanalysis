# A3 PKM m=5 input freeze — attempt 3 protocol

Status before execution: **FROZEN / NOT YET RUN**. This is the single fresh attempt authorized on 2026-11-29 after retained INVALID attempts 1 and 2. There is no retry in this protocol.

## Scope and claim boundary

This attempt exports deterministic paired Kummer/isogeny systems and custody metadata only. It must not invoke F4 or any other solver, and it cannot produce a solving degree, degree slope, matrix size, timing comparison, PASS/FAIL for the A3 lead, or PCC claim. A successful attempt establishes only a validated input panel for a later admitted solve.

All new artifacts are confined to this research directory. The fixed attempt paths are:

- system directory: `attempt3/systems/`
- row stream: `attempt3/rows.jsonl`
- process log: `attempt3/process.log`
- watchdog receipt: `attempt3/watchdog.json`
- preflight receipt: `attempt3/preflight.json`
- validation receipt: `attempt3/validation.json`
- checksum manifest: `attempt3/SHA256SUMS`

## Frozen implementation custody

- repository HEAD at freeze: `a250e07c6c4258adcc7766196469f93901e72402`
- exporter source last-change commit: `c7828569cef235c693df750c55f5e7632d8b66ab`
- source: `suite/examples/pkm_tower_pilot.rs`
- source SHA-256: `d40c98ca130d9fbd7aad973d27370452ca3fe895c4c4a32d03542e255fa6c27e`
- lockfile: `suite/Cargo.lock`
- lockfile SHA-256: `6b70dc83b9bcd77f4d10171643fce9e66e1ce072a47b8fd9a7c0ee4e80bab6ab`
- executable: `suite/target/release/examples/pkm_tower_pilot`
- executable SHA-256: `3a3cfdeb44a10cf200110420605194b719216c1b7322a7d948b9303f671ff6a4`

The exact executable above is used directly; attempt 3 does not rebuild it.

## Frozen panel and command

- prime `p = 786433`
- seed `1347112276`
- `m = 5`
- tower levels `t = 3, 4, 5`
- kinds `kummer,isogeny`
- control `tower`
- targets per kind/level: 3 planted and 3 random
- expected data rows: `2 × 3 × 6 = 36`
- watchdog ceiling: 4 GiB resident memory and 1,800 seconds wall time

From `/workspace/cryptanalysis`, the one allowed payload command is:

```text
suite/target/release/examples/pkm_tower_pilot --engine f4 --kinds kummer,isogeny --m 5 --t-min 3 --max-t-m4 5 --controls tower --p 786433 --seed 1347112276 --planted 3 --random 3 --ladder-t none --export research/a3_pkm_m5_inputs_20261129/attempt3/systems --export-only --out research/a3_pkm_m5_inputs_20261129/attempt3/rows.jsonl
```

It is launched exactly once through:

```text
python3 /workspace/workspace-repo/tools/lead_sweep.py watch --mem-gib 4 --wall 1800 --log research/a3_pkm_m5_inputs_20261129/attempt3/process.log -- suite/target/release/examples/pkm_tower_pilot --engine f4 --kinds kummer,isogeny --m 5 --t-min 3 --max-t-m4 5 --controls tower --p 786433 --seed 1347112276 --planted 3 --random 3 --ladder-t none --export research/a3_pkm_m5_inputs_20261129/attempt3/systems --export-only --out research/a3_pkm_m5_inputs_20261129/attempt3/rows.jsonl
```

The wrapper's JSON stdout is captured as `attempt3/watchdog.json`. The `--engine f4` label fixes the eventual solver family for later custody, but `--export-only` must bypass the solver completely.

## Mandatory preflight

The payload is not launched unless every check below passes:

1. working directory is `/workspace/cryptanalysis`; repository HEAD and all three hashes equal the frozen values above; the exporter source last-change commit is the frozen commit; the binary exists and is executable;
2. `attempt3/` does not already exist before setup;
3. setup explicitly creates `attempt3/systems/`, then verifies `attempt3/` and `attempt3/systems/` exist and are writable;
4. the systems directory is empty and `rows.jsonl`, `process.log`, and `watchdog.json` do not exist;
5. host available memory exceeds the 4 GiB watchdog ceiling;
6. a passing receipt is written to `attempt3/preflight.json` before the payload launch.

Any failure means **no launch**. After a launch, success or failure is retained and there is **no retry**.

## Acceptance checks

Acceptance requires all of the following:

1. watchdog `status = "ok"`, exit code 0, and no memory/wall kill;
2. exactly 37 JSON objects in `rows.jsonl`: 36 `pkm-system-export/v1` data rows followed by one summary object;
3. every data row has `solver_invoked = false` and omits all solver-result fields, including `solving_degree_max`, `last_productive_degree`, `degree_reached`, `max_cols_to_solution`, `steps_to_solution`, `max_rows`, `max_cols`, `matrix_rows`, `matrix_cols`, `steps`, `ms`, `wall_s`, `timed_out`, `pairs_above_bound`, `staircase_at_stop`, `zero_dim`, `basis_len`, `linear_basis_elements`, and `inconsistent`;
4. exactly six rows for each `(kind, t)` in `{kummer,isogeny} × {3,4,5}`, comprising three planted and three random targets; totals are 18 planted and 18 random;
5. all 18 planted rows have `planted_ok = true`; random rows are not treated as planted checks;
6. exactly 72 files exist in `attempt3/systems/`: one `.ms` and one `.sol.json` sidecar for each data row, with no extra files;
7. every row's export identifier resolves to its two files, the row SHA-256 matches its `.ms` file, and each sidecar's recorded `.ms` SHA-256 matches the same file;
8. the summary records 36 rows, zero planted violations, the frozen panel parameters, and no solver invocation;
9. `attempt3/SHA256SUMS` records hashes for all 72 raw/sidecar files and the custody receipts.

Only if every check passes may attempt 3 be called an **accepted exported-input panel**. It is not a degree experiment and does not update the A3 standing.
