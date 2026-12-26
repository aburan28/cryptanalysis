# Shifted 13-step carry-aware path probe

Status: exploratory, `[pcc:unverified]`. The [protocol](GC13_SHIFT26_PROTOCOL.md), [manifest](GC13_SHIFT26_MANIFEST.json), source, seed and binary were committed before execution. No 13-step local pair or new SHA-256 semi-free-start record was found. The verified lab count remains 25 steps.

The 9-step positive control returned a direct and IR-verified `Pair` in 0.444 seconds. The shifted `{3,11,12}` target stopped `Budget` with `exhausted=false` at 120.000 seconds after 209,799 decisions, 103,972 contradictions and 13 restarts, reaching phase 2. Its terminal primary-bit census was 106 open, 2 unsigned difference, 1,245 equal and 151 fixed. The exact carry-state checker finds W3, W11, W12, A3, A4, E3 and E8 individually compatible with the required modular differences. This does not establish a jointly feasible characteristic or a 26-step pair. The earlier exact shifted CNF also returned `Unknown`; neither bounded result proves infeasibility.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc13_shift26/stdout.jsonl` | `16deed426f9b618acbe1e1dde4ca204eff8acbfd79c676826390e6755c3c4c48` |
| `runs/gc13_shift26/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc13_shift26/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc13_shift26/mod_compat.json` | `7a34d2e2e5ab235bc8df399eedfeefdbada59624d95a175b97e21debfbfe91be` |
