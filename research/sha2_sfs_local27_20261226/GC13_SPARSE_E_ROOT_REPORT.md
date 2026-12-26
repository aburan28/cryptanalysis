# Sparse E-condition root ablation

Status: exploratory, `[pcc:unverified]`. The [protocol](GC13_SPARSE_E_ROOT_PROTOCOL.md), [manifest](GC13_SPARSE_E_ROOT_MANIFEST.json), source and binary were committed before execution. The deterministic 16-mask panel completed. Mask 0 reproduced the consistent unrestricted delta-one root with census `[300,6,1166,32]`; mask 15 reproduced the sparse-path contradiction.

The only minimal contradictory mask among these four conditions is mask 12: `E6` equality together with `dE7=2`. Each condition separately propagated. All masks containing both conditions (12–15) contradicted; every other mask propagated. This is a root-level refutation of that pair of added conditions within the fixed delta-one `{3,11,12}` template. The exact failing word and bit varied with other conditions (`E11` or `CH_11`, bit 1); the logical conclusion is the same. A consistent root does not establish a pair.

Mask 7 (`E4=E5=E6` equal, E7 difference unrestricted) propagated with census `[203,6,1259,36]`. It is the next restricted search candidate because it removes 97 open primary bits from the base root without the contradictory `dE7=2` condition. Root census is a pruning observation, not a success probability. The verified lab count remains 25 steps.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/gc13_sparse_e_root/stdout.jsonl` | `eb7274bcdc170997aca1ac2ed6dc87a35640ea81d07d3d22f190dfb7f20dd56f` |
| `runs/gc13_sparse_e_root/stderr.log` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/gc13_sparse_e_root/exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |
