# Result: no accepted m=5 input panel

Date: 2026-11-29. All statements are `[pcc:unverified]`.

Neither custody attempt passed the frozen acceptance rule. No solver ran and
no solving-degree claim follows.

| attempt | disposition | retained evidence |
|:--|:--|:--|
| 1 | `INVALID` | Generated 36 `.ms` files and 36 solution sidecars, but omitted the program's `--out` flag. `export.jsonl` contains only the process summary rather than 36 `pkm-system-export/v1` rows. |
| 2 | `INVALID` | Crashed before its first cell because the named `attempt2/rows.jsonl` parent directory did not exist. Exit 101; 0.021 seconds; 0.0151 GiB peak RSS. |

Attempt 1's process completed in 2.771 seconds at 0.0151 GiB peak RSS. Its 36
sidecars bind 36 raw-system SHA-256 values, but they do not replace the missing
per-cell custody rows. The files and `SHA256SUMS` are retained only as negative
provenance.

Build custody:

- source revision before the run:
  `73f99ade4f40ad67c663cc227d35220f4569d614`;
- `suite/examples/pkm_tower_pilot.rs` SHA-256:
  `d40c98ca130d9fbd7aad973d27370452ca3fe895c4c4a32d03542e255fa6c27e`;
- `suite/Cargo.lock` SHA-256:
  `6b70dc83b9bcd77f4d10171643fce9e66e1ce072a47b8fd9a7c0ee4e80bab6ab`;
- release binary SHA-256:
  `3a3cfdeb44a10cf200110420605194b719216c1b7322a7d948b9303f671ff6a4`;
- toolchain: Rust 1.98.0, locked release build.

The next admissible action is a newly reviewed input-freeze protocol that
creates every output parent before launch and performs a preflight write check.
It must use a fresh output tree and must not reinterpret either failed attempt.
