# Generalized-condition local-path probe

Status: exploratory, `[pcc:unverified]`. The [protocol](GC14_PROTOCOL.md) and exact [manifest](GC14_MANIFEST.json) were committed before execution. No 14-step target pair or new SHA-256 SFS record was found. The lab baseline remains 25 steps.

The 9-step positive control returned `Pair` in 0.362 seconds and 949 decisions. Its direct collision and crate IR verification were both true. The 14-step `{4,12,13}` target reached phase 3 but stopped `Budget` at 120.004 seconds, after 124,548 decisions, 61,285 contradictions and 12 restarts. No pair was extracted. Its terminal primary-bit census was 53 open, 0 unsigned-difference, 1,395 equal and 152 fully fixed. The terminal characteristic is a single unfinished search branch, not a proved differential path.

The exact modular-difference compatibility checker `check_gc_mod_diff.py` found that this branch's W13, A5 and E9 least-significant bits were equal in both members. The conditional 27-step route needs `dW13=-delta` and `dA5=dE9=delta`; `delta=0x27f42515` is odd, so each of those words must differ at bit 0. The checker reports `first_refuted_bit=0` for those three words, while W4 and W12 remain compatible at the word level. This refutes only the terminal branch's compatibility with the required modular differences. The follow-up [least-significant-bit protocol](GC14_LSB_PROTOCOL.md) pins these necessary bits at the start.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc14/stdout.jsonl` | `89d1ebf3644148414d532b951a7fbac6ed5c6474a46eecbe39d045661ebfabd1` |
| `runs/gc14/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc14/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
| `runs/gc14/mod_compat.json` | `d990a98fcdde43a920a297d022998fc26b1c2f3744886cdb89713c44da32d7d6` |
