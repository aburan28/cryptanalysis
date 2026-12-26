# First SHA-256 SFS local-path screen: no witness at the frozen limits

Status: exploratory, `[pcc:unverified]`. This is a bounded negative search result, not a proof of infeasibility. The lab record remains 25 steps.

## Question and instrument

Could permitting nonzero intermediate `E` differences make the `{4,12,13}` two-perturbation state path satisfiable? The [protocol](PROTOCOL.md) and [seed manifest](seed_manifest.json) were committed before any trial. The [run manifest](RUN_MANIFEST.json) pins the older `b1de2d6d3` instrument, the copied driver, binary SHA-256 `1610e7564155a5c750c5527fdaacfdf1ce737dfec832b6edc7cd4ac80a911ee1`, toolchain, and standalone checker. The current `main` suite could not compile because of unrelated modules; the three SHA-2 source files used here were byte-identical between the two checkouts.

One worker ran 12 trials, each with a 1,000,000-conflict limit, a 180-second wall cap, and a 4 GiB virtual-memory cap. Each arm reused the same four predeclared numeric seeds. Arm A was the old narrow state path; Arm B released two intermediate `E` equalities; Arm C released one more. All pinned `d4=0x27f42515` and `d13=-d4`.

## Controls

- The pinned Rust 25-step test passed and checked collision at 25 and divergence at 26 (`runs/control_pinned25.log.gz`).
- The path SAT control with the known register values was `Sat` in 212,649 conflicts and 16.0 seconds. Its unpinned variant was `Unknown` after 1,000,000 conflicts (`runs/control_sat25.log.gz`). The Rust test itself passed.
- The separate Python SHA-256 implementation, self-tested on standard SHA-256 vectors, confirmed the pinned messages collide at 25 and diverge at 26 (`runs/baseline_python.json`).

## Complete panel

| Arm | `Sat` | `Unknown` at conflict cap | 180 s timeout |
|---|---:|---:|---:|
| A | 0 | 4 | 0 |
| B | 0 | 0 | 4 |
| C | 0 | 3 | 1 |

Every individual row, including wall time, conflict count when available, command, seed, and binary hash, is retained in `runs/panel.jsonl`. No candidate existed for the independent witness checker to evaluate. The result does not imply that any of the three paths is unsatisfiable or that a 26/27-step SFS pair does not exist.

## Artifact digests

| Artifact | SHA-256 |
|---|---|
| `runs/panel.jsonl` | `60938f217b454ddc8f240882eb562afe546fa69b8144bd665a046b5076e522ae` |
| `runs/control_pinned25.log.gz` | `a96737638ea6b803a6dd0fdabc52b27b5a40e3c2755ec539fca4a92cfe7f8991` |
| `runs/control_sat25.log.gz` | `df2e8b7509e5779e1b356addabd094d8e5ec3b845a15cab1ac1ae453f0e4066a` |
| `runs/baseline_python.json` | `6ae1bbcbc85c4eeb8c5b3c54ada412f1a97fd3f2542e4dc6c59ccd4ac02f59fe` |

The gzip files preserve the exact captured logs; decompressed SHA-256 digests are `db265167d860c4dab30df7cec0da1a233a2c244d87ab9758eff15277ce47b912` and `1c9ce6cb5b770a91ccb3adcc0238d536dbe1a1d2d24caf836338366685540b75`, respectively.

## Next test

A standalone schedule calculation shows that `W4=0`, `d4=delta`, and `d12=d13=-delta` force `W16..W26` equal, with the difference returning at `W27`. A 14-step state collision under those message constraints would therefore extend to a 27-step semi-free-start compression collision. The next test will pin those values, export the local CNF, and use an independent SAT backend. It is adaptive to this panel and will be registered before execution.
