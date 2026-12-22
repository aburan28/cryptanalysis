# Protocol: SHA-256 round 6 — pin a modular schedule-kernel element at R = 19 (frozen before any run)

Study `sha256-r6-kernel-pin-20261222`; seed manifest `seed_manifest.json` (hash in `seed_manifest.sha256`).
Instrument: `ca-icx sha2-trail` (`suite/src/cryptanalysis/sha256_trail_cnf.rs`, cryptanalysis PR #3257),
CaDiCaL 1.9.5 via `--features cadical`. Public hash, reduced steps, toy parameters; no production target.

**Question.** Workspace rounds 4-5 showed the message expansion is the binding stage at R = 19 and that
requiring "all expanded words equal" as a side condition (`--zero-expanded`) does not help (0/3 at 1500 s).
Does handing the solver a *concrete* modular kernel element of the schedule — a pinned head difference —
make the R = 19 collision tractable?

**Stage 1 (schedule only).** `--expansion-only` at R = 19 for three element families (E1 unconstrained,
E2 `--diff-words 0,9`, E3 `--diff-words 0,1,9,10`), one seed each, 120 s cap. Each witness is re-expanded
independently; it must agree on W16..W18 and differ in an expansion-visible head word. Output: `delta_mod`.

**Stage 2 (full instance).** `--pin-diff <delta_mod>` on the two-copy collision instance.
Decisive: E2, `--dead-from 10`, replicates rep1..rep3, 1500 s each.
Exploratory (single seed, labelled so): E1/E2/E3 × `--dead-from` {10, 15}, 600 s.

**Prediction.** With a pinned kernel element and `dead-from <= 10`, R = 19 solves within 1500 s on a
majority of the 3 decisive replicates. **Falsification.** 0 of 3 decisive and no exploratory solve: pinning
is not sufficient on this budget; the obstacle is joint satisfaction of the pinned schedule difference and
the state cancellation.

**Controls.** C1 plumbing: take the pin string of a fresh R = 18 `--dead-from 8` collision and re-solve
R = 18 with it pinned; must be SAT and verified. C2: stage-1 re-expansion check. C3: the suite's R = 18
reproduction test.

**Retention.** Every cell, including timeouts, in `data/*.jsonl`; every launcher runs under
`tools/benchrec.py run`; cells not run are listed with the reason in `REPORT.md`.
