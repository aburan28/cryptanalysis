# A3 PKM m=5 input freeze — attempt 3 results

Result: **ACCEPTED EXPORTED-INPUT PANEL** `[pcc:unverified]`.

This acceptance is limited to deterministic input custody. Attempt 3 did not invoke a solver and produced no solving degree, degree slope, matrix measurement, A3 PASS/FAIL decision, speedup claim, or PCC claim.

## Execution identity

- repository HEAD: `a250e07c6c4258adcc7766196469f93901e72402`
- branch observed before and after execution: `codex/a3-m5-input-freeze-receipts-20261129`
- exporter source last-change commit: `c7828569cef235c693df750c55f5e7632d8b66ab`
- source SHA-256: `d40c98ca130d9fbd7aad973d27370452ca3fe895c4c4a32d03542e255fa6c27e`
- `suite/Cargo.lock` SHA-256: `6b70dc83b9bcd77f4d10171643fce9e66e1ce072a47b8fd9a7c0ee4e80bab6ab`
- executable SHA-256: `3a3cfdeb44a10cf200110420605194b719216c1b7322a7d948b9303f671ff6a4`
- prospective protocol SHA-256: `f8be9561d04704f2944a342006086e2ca576f3b88adb0c264043eb8f089ec859`
- panel: `p=786433`, seed `1347112276`, `m=5`, `t=3..5`, kinds `kummer,isogeny`, three planted plus three random targets per kind/level
- launches performed under this protocol: exactly 1
- retries performed: 0; no retry is authorized

The preflight passed before launch. It created and checked `attempt3/systems/`, found it empty and writable, found all fixed output paths absent, verified the frozen HEAD/source/lock/binary values, verified the binary executable, and observed `16102020` KiB available memory against the 4 GiB ceiling.

## Watchdog result

`attempt3/watchdog.json` records:

- status `ok`
- exit code `0`
- killed by `null`
- wall time `2.769` seconds
- peak RSS `0.0151` GiB
- memory ceiling `4.0` GiB
- wall budget `1800.0` seconds

The exporter summary separately contains `budget_seconds=60`, the executable's unused internal solver-budget default. It does not replace the 1,800-second outer watchdog budget, and no solver ran.

## Validation result

All frozen acceptance checks passed:

- 37 JSONL objects: 36 `pkm-system-export/v1` rows plus one summary object;
- all 36 rows have `solver_invoked=false`;
- zero rows contain the forbidden degree, matrix, solver-state, or solver-timing result fields;
- each of `kummer-t3`, `kummer-t4`, `kummer-t5`, `isogeny-t3`, `isogeny-t4`, and `isogeny-t5` has exactly six rows;
- target totals are exactly 18 planted and 18 random; all 18 planted rows have `planted_ok=true`;
- `attempt3/systems/` contains exactly 36 `.ms` files and 36 `.sol.json` sidecars, with no extra files;
- all 36 row-to-`.ms` hashes match and all 36 sidecar-to-`.ms` hashes match;
- all planted sidecars contain a witness of the declared variable count; all random sidecars have a null solution;
- the summary records 36 rows, `p=786433`, seed `1347112276`, three planted and three random targets per cell, and zero planted violations;
- the watchdog status, resource ceilings, and exit condition match the protocol.

The machine-readable validation receipt is `attempt3/validation.json` (SHA-256 `4e4541d82a6159522878c78e4a1032775f44cdad33caca6d802f102fc7faeedd`). It reports `accepted=true` and an empty error list.

## Artifact custody

- `attempt3/rows.jsonl`: `4369ab058be46d855b1407e7e3cc23e3071358e61c8fddc3a775e1e599f72993`
- `attempt3/process.log`: `c25aa50f46377270be2f2580efbb4ce0fdc265baca02736e539113db74d2a96d`
- `attempt3/watchdog.json`: `aa4becf1886e99da7f89ced8a6018a8c9119683a8710da1b4b556f517726a804`
- `attempt3/preflight.json`: `6af9ed49d1e77c655eab5cbce445ef86e9eed9fdddf013f87f5a5d7f97db4d3e`
- `attempt3/validation.json`: `4e4541d82a6159522878c78e4a1032775f44cdad33caca6d802f102fc7faeedd`
- `attempt3/SHA256SUMS`: `546e397105c98f70c3795d97ff5a74db383cf1d3bd8f4fe6ac065ee18f415b90`

`attempt3/SHA256SUMS` has 77 entries: all 72 raw/sidecar system files plus the row stream, process log, watchdog receipt, preflight receipt, and validation receipt. `sha256sum -c attempt3/SHA256SUMS` passed for all 77 entries.

## Standing

Attempt 3 repairs the attempt-2 parent-directory failure and freezes the paired raw m=5 Kummer/isogeny inputs needed for a later admitted degree-slope experiment. It does **not** execute that experiment. The A3 mathematical standing therefore remains open for `m >= 4`; the requested `m=4,5` degree slope still requires separately admitted high-memory solver runs under their own prospective protocol.
