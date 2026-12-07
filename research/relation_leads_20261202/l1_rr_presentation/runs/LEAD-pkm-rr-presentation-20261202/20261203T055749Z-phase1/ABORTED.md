# Aborted launch: no verdict, not evidence

First launch of the A2 rr rerun (phase 1, `--jobs 1`), 2026-12-03T05:57:49Z.
The operator (this session) killed it about 16 s after launch, during the
pkm-m2 raw arm, because it had been started under a background shell that
the runtime caps at 2 h, too short for the sweep. The rerun was relaunched
detached at 05:58:20Z (`../20261203T055820Z-phase1`, itself lost with the
container; see its ABORTED.md).

The run directory and its bench record were first moved out of the
repository to the session scratch directory; they are restored here
(2026-12-03, after the owner's review of #2254) so that every launch is on
record. `cells.tar.xz` is the deterministic archive of the cells on disk,
sha256 6420b74cc693c66936d0101b2ccb0e93f3b2a7b73def91b77d1fc7326e8ccff0. No status file was written; `custody.py` and the analyzers do not
read this run.
