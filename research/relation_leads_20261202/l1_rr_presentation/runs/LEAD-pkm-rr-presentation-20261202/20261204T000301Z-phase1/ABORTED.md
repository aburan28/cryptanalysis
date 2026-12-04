# Aborted run: no verdict, not evidence

Fourth A2 rerun of rr, phase 1, `--jobs 1` (PROTOCOL.md amendment A2),
started 2026-12-04T00:03:00Z under the hardened `run_phase1_jobs1.sh`
(launch receipt `../../launch-rr-presentation-20261204T000300Z.json`;
bench record `benchmarks/records/20261204T0003Z-pkm-rr-presentation-phase1-jobs1.json`).

- The session's container restarted again (fifth time overall; last sampler
  line 2026-12-04T04:08:39Z, container up ~40 s at 05:53Z) during
  pkm-m6/baseline (3 rows, no terminal status). The launcher (PID 484), the
  sweep, the pilot and the sampler were gone; the runner wrote no
  `verdict.json`.
- PR #2254 was merged by the owner at 2026-12-04T03:51Z, while this run was
  on pkm-m5/lead. The A2 `--jobs 1` reruns were not required for that merge;
  this launcher is not restarted again.
- Completed before the loss (status, wall s, peak GiB): pkm-m2 baseline ok
  1800.7 6.867, lead ok 726.9 2.238; pkm-m3 baseline timeout 3600.4 10.775,
  lead ok 1716.5 3.877; pkm-m4 baseline ok 2238.9 4.952, lead ok 1129.2
  2.534; pkm-m5 baseline ok 2199.7 4.553, lead ok 1100.2 5.802. pkm-m6
  baseline had 3 rows and no status; pkm-m6 lead onward not started.
- `cells.tar.xz` sha256 586b870b9383f06f8d50df08aaed645ffc3ce436cf8f2f9d05fcde6e97a69895 (deterministic archive). Launcher log
  `../../../run_phase1_jobs1.20261204T000300Z.log`; sampler log kept as its
  `.xz` copy.

Not read anywhere: `analyze.py`/`compare_a2.py` select only runs with a
verdict, and `custody.py` rejects this run (pkm-m6/baseline has output without
a terminal status). Cells from different runs are never combined. This
directory stays as the record of the attempt. `[pcc:unverified]`
