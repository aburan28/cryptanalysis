# A3 raw m=5 PKM input freeze

Frozen: 2026-11-29, before the complete-panel export. Every statement and
future result in this directory is `[pcc:unverified]`.

## Question

Can the merged solver-free PKM exporter deterministically generate and
planted-check the complete paired raw Kummer/isogeny `m=5,t=3..5` input panel
needed before the A3 high-memory msolve degree ladder?

This is input custody, not a solving-degree or performance experiment. No F4
engine may be invoked.

## Frozen source and command

- Repository revision before the run: `73f99ade4f40ad67c663cc227d35220f4569d614`.
- Export implementation: cryptanalysis PR #2150; source file
  `suite/examples/pkm_tower_pilot.rs`.
- Toolchain: Rust 1.98.0, locked dependencies, release build.
- Field and generator seed: `p=786433`, `seed=1347112276`.
- Panel: `m=5`, `t=3..5`, kinds Kummer and isogeny, three planted plus three
  random targets per kind/level, tower control only, raw `f4_fp` presentation.

```bash
suite/target/release/examples/pkm_tower_pilot \
  --engine f4 --kinds kummer,isogeny --m 5 \
  --t-min 3 --max-t-m4 5 --controls tower \
  --p 786433 --seed 1347112276 --planted 3 --random 3 \
  --ladder-t none --export systems --export-only
```

The command runs once under a 4-GiB process-tree RSS ceiling and 1,800-second
wall ceiling. No automatic retry is admitted. Retain stdout, stderr, watchdog
status, binary/source/lock hashes, every exported `.ms` and solution sidecar,
and a SHA-256 manifest.

## Acceptance and invalidation

Accept the panel only if:

1. exactly 36 `pkm-system-export/v1` rows are emitted: `2 kinds * 3 levels *
   6 targets`;
2. every row says `solver_invoked=false` and omits solving-degree and matrix
   fields;
3. every planted row says `planted_ok=true`;
4. every manifest file exists and matches its recorded SHA-256; and
5. the process exits zero without a watchdog resource event.

A wrong count, missing file, hash mismatch, planted failure, solver field, or
solver invocation is `INVALID`. OOM or timeout is `INCOMPLETE`. A passing
export only admits the later high-memory experiment; it supplies no degree.

## Next step after acceptance

Copy the accepted hashes into the A3 high-memory protocol, replay the sealed
`m=4,t=3` E2LOCMS45 controls, then run msolve 0.6.5 sequentially under the
58-GiB RSS and 36,000-second per-cell envelope. Resource kills remain lower
bounds only.
