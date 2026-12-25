# Aborted run: no verdict, not evidence

Second A2 rerun of rr, phase 1, `--jobs 1` (PROTOCOL.md amendment A2),
started 2026-12-03T13:43:23Z under the hardened `run_phase1_jobs1.sh`
(commit 4e2565276; launch receipt `../../launch-rr-presentation-20261203T134322Z.json`;
bench record `benchmarks/records/20261203T1343Z-pkm-rr-presentation-phase1-jobs1.json`).

- The session's container went away during pkm-m3/lead. The last write to
  any cell file was 2026-12-03T15:54:57.60Z (`cells/pkm-m3/lead.jsonl`,
  70 rows, no closing summary line, no `lead.status.json`). A new container
  booted at 2026-12-03T17:01:34Z; the launcher (PID 1282), the sweep and the
  pilot were gone; the runner wrote no `verdict.json`.
- Completed before the loss: pkm-m2 baseline (ok, 1878.131 s, peak
  6.8587 GiB) and lead (ok, 770.692 s, peak 2.2416 GiB); pkm-m3 baseline
  (timeout at the 3600 s cell wall budget, 3600.219 s, peak 8.2655 GiB,
  142 rows). No other process used CPU on the host during the run (checked
  at 15:42Z and 15:50Z: the pilot at about 3.4 cores, nothing else above
  1 %).
- The launch log is `../../../run_phase1_jobs1.20261203T134322Z.log`.
- `cells.tar.xz` is the deterministic archive of what was on disk
  (`tar --sort=name --mtime='2026-12-03 00:00Z' --owner=0 --group=0
  --numeric-owner -C <run> -cf - cells | xz -9e -T1`), sha256
  3aa50b2951d1c1a9c28b68b0bdc62cebb3688317e64fbdd6512af3c6e020f283.

## Cause: not established

The first rerun (`../20261203T055820Z-phase1/ABORTED.md`) died at the same
point: 70 rows in `cells/pkm-m3/lead.jsonl`, the 70th being isogeny tower
t = 5, random target index 3 (timed out at the 60 s budget), in both runs.
Two causes fit, and these records do not separate them:

1. Idle reclaim. The 2 h background wait that kept the session active
   expired at about 15:42Z and was not restarted; the session's last turn
   ended at about 15:50:30Z, about 4.5 min before the last write. In the first
   rerun the same 2 h wait had been started at launch.
2. A workload cause at row 71 (isogeny tower t = 5, random target index 4),
   for example memory use beyond what the sandbox really grants, before the
   runner's 12 GiB ceiling acts. The jobs-2 run of 2026-12-02 never reached
   isogeny t = 5 in this cell (every run at t = 4 timed out there).

The third launch runs with the session kept active throughout (a 30 min
watch re-armed on every expiry) and with an external sampler
(`../../../run_phase1_jobs1.mem.<stamp>.log`, one fsync'd line every 10 s:
pilot RSS, MemAvailable, load) to tell the two apart if it happens again.

`analyze.py` and `compare_a2.py` select only runs with a verdict, so this
run is never read as a result; `custody.py` rejects it anyway (pkm-m3/lead
has output without a terminal status). This directory stays as the record
of the attempt. `[pcc:unverified]`

## Update 2026-12-03T19:18Z: workload cause ruled out

The third launch (`../20261203T170458Z-phase1`, session kept active by a
re-armed 30 min watch) passed this point: rows 71 and 72 of
`cells/pkm-m3/lead.jsonl` (isogeny tower t = 5, random targets 4 and 5)
timed out at the 60 s budget like rows 67-70 (60.4 s each, 53962 cols),
and the cell closed ok (1760.461 s, peak 3.8579 GiB, 72 rows plus the
summary line). The sampler's highest reading during the cell was 2.395 GiB
of pilot RSS with 12.6 GiB available (19:14:54Z; 10 s sampling misses short
peaks, the runner's peak is the 3.8579 GiB above), and the host had held 10.79 GiB
of pilot RSS during pkm-m3/baseline (18:41Z) without loss. Cause 2 above is
therefore ruled out for this cell. Cause 1 (idle reclaim after the
keep-alive lapsed) remains, inferred and not observed.

## Update 2026-12-04T00:02Z: idle reclaim is not the only explanation

The third launch was itself lost at about 2026-12-04T00:01:16Z while the
session was active and memory was ample, across a change of the container's
kernel build (`../20261203T170458Z-phase1/ABORTED.md`). Container restarts
therefore also happen for platform reasons while a session is active. Cause 1
above (idle reclaim) remains possible for this run but is not established;
a platform restart fits as well.
