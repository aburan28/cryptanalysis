# SA-23 explicit Mordell–Weil lattice lift — additive corrected controls

Record `20261223T0225Z-mw-lattice-lift-controls-v3` supplements the complete
cold-work record without changing its raw bytes or cold wall result.

The 27 evidence rows comprise 24 honest-derived invalid targets and three
certificate-counter witnesses. Every invalid row serializes its source honest
target and affine index, the derived invalid target and affine index, and a
successful off-curve rejection. Derivation starts at the selected honest index,
tries `y+1 mod p`, then scans subsequent affine points. `[pcc:unverified]`

The counter abstraction is exact `Poly::mul` calls: four `RatFn::mul` calls per
surface check times two polynomial products each gives 8. Setup counts are
64/272/1920 at U=7/12/17. Output-certificate operations total 14 per match: 8
polynomial multiplications, 2 degree checks, 2 fibre evaluations, 1 fibre
membership check, and 1 surface identity check. The v2 values 5 and 11 are a
diagnostic counter erratum only; cold wall measurements are unchanged.
`[pcc:unverified]`

- Raw: `results.json`, 14,915 bytes, SHA-256
  `aab1d3c749ea47cfa17d8ccdfdad5cffe56cf06402baa6fb6a84e8466652d011`.
- Amendment: `research/mw_lattice_lift_20261222/AMENDMENT-20261223-controls.md`.
- Git checkpoint receipt: `20261223T022505Z-648953c81308`.
- Command: `cargo run --release --manifest-path suite/Cargo.toml --example
  mw_lattice_lift_controls -- benchmarks/20261223-mw-lattice-lift-controls-v3/results.json
  <exact-checkpoint-receipt>`.

No new wall-time fit is introduced.
