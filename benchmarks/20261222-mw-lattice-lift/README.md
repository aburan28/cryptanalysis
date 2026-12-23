# SA-23 explicit Mordell–Weil lattice lift

Frozen three-cell public synthetic panel at U=7,12,17. Exact saturated-lattice
sphere enumeration recovered every planted section and certified every honest
result; 24 complete target enumerations had identical mathematical/counter
replays. Solver-only wall slope was 1.021518 bits/unknown, while the
archived-discovery-inclusive cold slope was 1.401260, so the frozen cold <1.2
reopening gate fails. `[pcc:unverified]`

- Protocol and report: `research/mw_lattice_lift_20261222/{PROTOCOL.md,REPORT.md}`.
- PDF/SVG: `research/mw_lattice_lift_20261222/{REPORT.pdf,figure.svg}`.
- Record: `benchmarks/records/20261223T0030Z-mw-lattice-lift.json`.
- Raw: `results.json` (24 solve rows plus three inapplicable-negative rows) and
  `hardware.json`; both are small and retained in Git. S3 upload was not marked.
- Command: `cargo run --release --manifest-path suite/Cargo.toml --example
  mw_lattice_lift -- benchmarks/20261222-mw-lattice-lift/results.json`.
- Generic reference: archived SA-23 msolve 0.10.1 only; no fresh msolve 0.11.0
  run and no same-target generic ratio.

No ECDLP or sub-rho claim is made. U=22/27 lack explicit committed lattices.
