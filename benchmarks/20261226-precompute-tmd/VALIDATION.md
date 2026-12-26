# Validation

- `all_verified = true` in `data/results.json`: every planted target across all
  3 curves and all sweep rows was recovered and checked `[d]*G == Q` offline;
  the launcher exits non-zero otherwise.
- Launcher is deterministic: re-running produces a byte-identical
  `data/results.json` (frozen seeds, std-only splitmix64 RNG).
- Negative control: a same-size *sterile* table (fabricated DPs) leaves the
  online cost at the `sqrt(n)` floor at every `P` (`control/floor ~ 1.0`), so the
  measured speedup is genuine recovery via the real table, not hash-map
  accounting.
