# Aborted run: no verdict, not evidence

Third A2 rerun of rr, phase 1, `--jobs 1` (PROTOCOL.md amendment A2),
started 2026-12-03T17:04:58Z under the hardened `run_phase1_jobs1.sh`
(launch receipt `../../launch-rr-presentation-20261203T170458Z.json`;
bench record `benchmarks/records/20261203T1704Z-pkm-rr-presentation-phase1-jobs1.json`).

- The session's container restarted at about 2026-12-04T00:01:16Z (uptime
  6.7 s at 00:01:23Z). The launcher (PID 594), the sweep, the pilot and the
  memory sampler were gone; the runner wrote no `verdict.json`.
- The session was active at the time: a 30 min watch on the run was armed
  (started 23:36Z) and the session had handled a GitHub notification at
  about 00:00Z. So this loss is not idle reclaim.
- The last sampler line (`../../../run_phase1_jobs1.mem.20261203T170501Z.log`, kept in Git
  as its `.log.xz` copy, decompressed sha256 ba4cb9fd…;
  fsync'd every 10 s) is `2026-12-04T00:01:11Z 11270 4.442 10.337 2.28`:
  pilot RSS 4.44 GiB, 10.34 GiB available, load 2.28. Memory was not short.
- The kernel build differs across the restart: `6.18.44-fc-v1157` was
  reported for the session's container earlier, `6.18.44-fc-v1252` after.
  That points to a platform restart or migration of the container, not to
  anything the sweep did. The cause is the platform's and is not observed
  directly.
- Completed before the loss (status, wall s, peak GiB): pkm-m2 baseline ok
  1856.36 6.8589, lead ok 764.489 2.2585; pkm-m3 baseline timeout 3600.325
  10.7937 (143 rows), lead ok 1760.461 3.8579; pkm-m4 baseline ok 2238.598
  3.8396, lead ok 1141.218 2.6921; pkm-m5 baseline ok 2198.654 4.4294, lead
  ok 1105.134 5.2702; pkm-m6 baseline ok 2194.995 6.4495, lead ok 1099.742
  5.773; pkm-m7 baseline ok 2197.896 5.994, lead ok 1118.03 3.7998; pkm-m8
  baseline ok 2197.195 6.3235, lead ok 1304.707 7.3993. pkm-m9 baseline had
  2 rows (last write 00:01:00.55Z) and no status; pkm-m9 lead not started.
- The launch log is `../../../run_phase1_jobs1.20261203T170458Z.log`.
- `cells.tar.xz` is the deterministic archive of what was on disk
  (`tar --sort=name --mtime='2026-12-03 00:00Z' --owner=0 --group=0
  --numeric-owner -C <run> -cf - cells | xz -9e -T1`), sha256
  74f64ace0a5b570957c841937a2b67d064cf73d4eada621f22fc9544a94cb4cd.

These cell results are not read anywhere: `analyze.py` and `compare_a2.py`
select only runs with a verdict, and `custody.py` rejects this run
(pkm-m9/baseline has output without a terminal status). Cells from different
runs are never combined (owner review of #2254). This directory stays as the
record of the attempt. `[pcc:unverified]`
