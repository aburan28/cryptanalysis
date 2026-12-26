# Necessary-bit characteristic probe

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_LSB_PROTOCOL.md) and [manifest](GC14_LSB_MANIFEST.json) were committed before execution. No 14-step local pair or new SHA-256 SFS record was found.

The 9-step positive control returned a direct and IR-verified `Pair` in 0.391 seconds and 949 decisions. The 14-step target with necessary bit-0 differences pinned at A5, E9, W12 and W13 stopped `Budget` at 120.000 seconds after 144,722 decisions, 71,378 contradictions and 12 restarts. It reached phase 2 and extracted no pair. Its terminal bit census was 71 open, 1 unsigned difference, 1,378 equal and 150 fully fixed. This is one unfinished search branch.

The exact carry-state compatibility checker found that this terminal branch still cannot satisfy `dA5=dE9=delta` or `dW13=-delta`: each first fails at bit 2. W4 and W12 remain compatible. The earlier branch first failed at bit 0. This paired observation motivates carry-aware modular-difference propagation during the search; it does not show the path is impossible.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14_lsb/stdout.jsonl` | `853c1a0b797241f74340bdd2ab665eeea01358b80e2f8bb72584889d1e7b1de2` |
| `runs/gc14_lsb/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14_lsb/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14_lsb/mod_compat.json` | `4281587705cff6874157744ca78256b394e9c8c3ea7365e8238fc6ad3a20cafb` |
