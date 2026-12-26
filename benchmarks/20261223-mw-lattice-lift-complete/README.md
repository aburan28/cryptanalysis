# SA-23 explicit Mordell–Weil lattice lift — corrected complete-work panel

New record `20261223T0140Z-mw-lattice-lift-complete-v2`, issued after
independent review without changing the old closed record or raw files.

The corrected panel has 227 rows: 64 each of `aa`, `structured`, and
`structured_replay`, plus invalid-target, full-coverage-negative, and
mutated-section controls. It includes repeat labels, exact matching-section
lattice coordinates, and all protocol counters. `[pcc:unverified]`

Complete-cold OLS is 1.5928754981 with bootstrap 95% interval
[1.5924945156, 1.5934101353], so the gate is `COLD_SLOPE_AT_OR_ABOVE_1_2`.
The caps conversion 0.6636981242 is a three-cell fit proxy, not an asymptotic
exponent bound. U=17 full affine coverage also triggers the original literal
negative-control kill clause. `[pcc:unverified]`

- Raw: `results.json` (714,084 bytes, SHA-256
  `ae8f1517e9f2b3f374156c3b29b060c84a95aa3344b77ee5e9d7aaec7bf04420`).
- Hardware: `hardware.json`.
- Protocol: `research/mw_lattice_lift_20261222/AMENDMENT-20261222.md` and
  `seeds-complete-v2.json`.
- Checkpoint commands: `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push`
  and `... gate`; receipt snapshot `20261223T014012Z-94ccb34f9988`.
- Command: `cargo run --release --manifest-path suite/Cargo.toml --example
  mw_lattice_lift -- benchmarks/20261223-mw-lattice-lift-complete/results.json
  <exact-checkpoint-receipt>`.

No fresh same-target generic ratio, asymptotic exponent bound, ECDLP claim, or
sub-rho claim is made.
