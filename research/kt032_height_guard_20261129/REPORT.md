# KT-032 amended C5 toy instrument check

**Local smoke status: exact controls passed; original registry-prime C5 remains `BLOCKED`.** All execution assertions in this report are `[pcc:unverified]`; this is a producer-run check, not an independently verified result. The prospective eight-case manifest is frozen in [workspace draft PR #228](https://github.com/isogeny-labs/workspace/pull/228), and the [original source blocker](https://github.com/isogeny-labs/workspace/pull/226) remains recorded. No original frozen command, paid host, collector or F4 cell was run.

## Source, binary and input receipt

- Source commit at execution: `98dd1580501913131eb8f604baaf6fc8d9b7fcb6`; `suite/examples/pkm_tower_pilot.rs` SHA-256 `7e7faad71d7eb57f07842ea138b4324ad8c6b3fb6028296bf4655c53d82cd261`.
- Release binary SHA-256: `10af531c8bd45a6aaaeda67b9f3ff628fe9b2d9c598887624cd4fb846bf54715`; Rust 1.100.1; `cargo build --release --example pkm_tower_pilot` from `suite/`.
- Prospective `commands.json` SHA-256: `b430c0d62b538b0b3e30e3d8e49eb08e210cd8a4462e387c9719099979cf29e0`. The [raw record](raw.json) retains every expanded argv, stdout, stderr, exit code, wall time and peak RSS for both identical repeats.
- Local cap per command: 20 seconds (`timeout -k 2s 20s`) and 1 GiB `RLIMIT_AS`; one process at a time. The recorded peak RSS was 6,736–6,780 KiB and the longest wrapper wall time was 0.005203 seconds. These are small toy construction checks, not solver timings or a speed claim.

## Exact control result

| Kind | At ceiling, two repeats | One above ceiling, two repeats |
|---|---|---|
| Kummer, `p=1009`, `t=4/5` | 2/2 exit 0, checked `|V|=16` | 2/2 exit 3, exact expected line |
| `Fp*` Dickson, `p=1009`, `t=4/5` | 2/2 exit 0, checked `|V|=16` | 2/2 exit 3, exact expected line |
| Torus, `p=1019`, `t=2/3` | 2/2 exit 0, checked `|V|=4` | 2/2 exit 3, exact expected line |
| Supersingular isogeny, `p=1019`, `t=2/3` | 2/2 exit 0, checked `|V|=4` | 2/2 exit 3, exact expected line |

Positive stdout is one JSON receipt with `tower_checked=true`, the fixed input fields and source commit; stderr is empty. Negative stdout is empty and stderr is the single prespecified `pkm_tower_pilot: unsupported: ...` line. Each repeated stdout/stderr/exit tuple is byte-identical. [render.py](render.py) independently checks the retained record and produces the [control grid](result.svg). The initial development binary, built from uncommitted source, also exercised the cases but was discarded as evidence; this report uses the release binary at the source commit above.

`cargo test --example pkm_tower_pilot` passed all 15 tests, including the new ceiling/coset unit test. The new pre-work height refusal is separate from the existing `p/16` resource gate. Random-auxiliary isogenies have no pre-work p-only ceiling and are outside this control. A construction receipt asserts the existing `Tower::check` passed; it is not an ECDLP relation, solve or cost comparison.

**Next gate:** Independent source review, then an admitted source/binary freeze and execution decision for the original registry-prime C5 requirement. This toy check alone cannot turn KT-032 into a full-card pass. The historical frozen positives still exceed the pilot's resource admission and need their own bounded construction-only path or a prospective full-card amendment.
