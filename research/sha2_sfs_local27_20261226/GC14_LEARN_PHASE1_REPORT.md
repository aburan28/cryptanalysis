# Bounded phase-1 refutation cache probe

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_LEARN_PHASE1_PROTOCOL.md), [manifest](GC14_LEARN_PHASE1_MANIFEST.json), source, focused test logs, seed and binary were committed before the search. No 14-step local pair or new SHA-256 semi-free-start record was found. The verified lab count remains 25 steps.

The selected-half no-good test passed, as did the two exact modular-difference projection tests. The strict-order 9-step positive control **did not return a pair**: it stopped `Budget` after 120.001 seconds, 229,207 decisions and 29,096 retained phase-1 refutations (512 maximum resident). It recorded zero no-good hits. Because the control failed, the target result is uncalibrated as a pair-search measurement.

The 14-step `{4,12,13}` target also stopped `Budget` with `exhausted=false` after 120.000 seconds and 273,103 decisions. It did not reach phase 2, so it made no phase-1 no-goods and had no cache hits. Its terminal primary-bit census was 281 open, 13 unsigned difference, 1,266 equal and 40 fixed. The exact carry-state checker confirms that the required W4, W12, W13, A5 and E9 modular differences remain individually compatible. This supplies no local pair and no infeasibility verdict.

The observed bottleneck is earlier than the learned-cache trigger on this target. Further strict-order runtime would be a budget extension without evidence of cache benefit. A next method must retain useful refutations during the eager-sign search or strengthen constraints before phase-1 branching; the current capped phase-1 cache is opt-in and has not shown a target benefit.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_learn_phase1/nogood_test.log.gz` | `29e6d078d744733214a04dee293db23c90d5dc20da378d7129db0eed488a6f18` |
| `runs/gc14_learn_phase1/modular_tests.log.gz` | `5ccf3c8fd54b7c92d07f285792c7ad3511c0e880a4f56e541a4ed17849c8afc6` |
| `runs/gc14_learn_phase1/stdout.jsonl` | `a4ee0289f19c6b40631d75b9ebe67f7d68160383d1f18beb80eba341b9c87bb3` |
| `runs/gc14_learn_phase1/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_learn_phase1/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14_learn_phase1/mod_compat.json` | `d0b9918b0d2c405651e974651802b9b948facead195eecdf386046261af9afff` |
