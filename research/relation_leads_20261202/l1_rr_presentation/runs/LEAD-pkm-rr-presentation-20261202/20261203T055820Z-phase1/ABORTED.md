# Aborted run: no verdict, not evidence

First A2 rerun of rr, phase 1, `--jobs 1` (PROTOCOL.md amendment A2),
started 2026-12-03T05:58:20Z under `run_phase1_jobs1.sh` as committed in
1f75fd448.

- The session's container was reclaimed while the session was idle. The last
  write to any cell file was 2026-12-03T08:13:02Z (`cells/pkm-m3/lead.jsonl`,
  70 rows, no closing summary line; no `lead.status.json`). The sweep
  process is gone; the runner wrote no `verdict.json`.
- Completed before the loss: pkm-m2 baseline (status ok) and lead (ok,
  805.54 s, peak 2.25 GiB); pkm-m3 baseline (timeout at 3600.5 s, peak
  8.31 GiB).
- The pkm-m2 raw arm ran while other CPU work ran on the host at times
  (about 05:59:40-06:01:55Z and 06:06:40-06:07:00Z; disclosed in the
  2026-12-03 session log).
- `cells.tar.xz` is the deterministic archive of what was on disk
  (`tar --sort=name --mtime='2026-12-03 00:00Z' --owner=0 --group=0
  --numeric-owner -C <run> -cf - cells | xz -9e -T1`), sha256
  8d39bae129c12f1ea68781c6fda12f11cd7368e71ad1512f6cbae9da7ceb2789.

`analyze.py` and `compare_a2.py` select only runs with a verdict, so this
run is never read as a result; `custody.py` rejects it anyway (pkm-m3/lead
has output without a terminal status). The rr rerun is restarted from
scratch under the hardened launcher; this directory stays as the record of
the attempt.
