# `ic hec` functional sweeps, 2026-12-01

Local development checks of the `ca-ic hec` command line while it was
written (isogeny-labs/cryptanalysis#2215). Not benchmark records: one
4-core cloud container, no CPU isolation, single runs, wall times for
orientation only. Every row is a planted known-answer instance whose
logarithm was verified by a scalar multiplication. `[pcc:unverified]`.

Each report's `software` block names the binary (BLAKE3) and the HEAD of
the build checkout read when the process started (observational: a commit
made during a run is not the code that ran; the binary hash identifies it).

| attempt | files | binary BLAKE3 | checkout at start | command | outcome |
|:--|:--|:--|:--|:--|:--|
| 1 | `attempt1-hyper-2-32.{json,log}` | `a86930e32584…` | `4e3200f75` + uncommitted work | `hec sweep --models hyperelliptic --genera 2..32` | 30/31 verified, 664.8 s. Genus 9 failed (random curve whose order had no prime factor of 8+ bits); genus 5 spent 20M trials on a base of 2 places (the Jacobi-sum curve `y² = x¹¹ + a` over `F_23`); genera 10, 14, 15 spent 100–200 s in exact point counting. All three fixed before attempt 2. |
| 2 | `attempt2-hyper-2-32.{json,log}` | `c038be50f43c…` | `4e3200f75` + uncommitted work | same | 31/31 verified, 108.5 s |
| 2 | `attempt2-quartic.{json,log}` | `c038be50f43c…` | `94062a704` | `hec sweep --models picard,quartic-y4 --genera 3 --rho` | 2/2 verified, rho verified |
| 2 | `attempt2-super-partial.log` | `c038be50f43c…` | `94062a704` | `hec sweep --models superelliptic,trigonal --genera 3..12` | stopped by hand after genus 7: `y³ = x⁸ + a` took 83.9 s on lines that ran out after 45 relations; led to the line-capacity plan (`01cfdcac5`/`dddba5782`) |
| 3 | `attempt3-quartic.{json,log}`, `attempt3-super-partial.log` | `e7b1d0b3d0ee…` | `94062a704` + uncommitted work | as attempt 2 | quartics 2/2; superelliptic genus 3–7 verified (genus 7 now 2.96 s), stopped by hand to rebuild after the lattice fix |
| final | `final-hyper.{json,log}` | `ebc67a35292f…` | `76ec12376` (clean) | `hec sweep --models hyperelliptic --genera 2..32` | **31/31 verified, 101.1 s** |
| final | `final-quartic.{json,log}` | `ebc67a35292f…` | `8ead7c582` (merge of `main`; same suite code) | `hec sweep --models picard,quartic-y4 --genera 3 --rho` | **2/2 verified, rho verified** |
| final | `final-super.{json,log}` | `ebc67a35292f…` | as above | `hec sweep --models superelliptic,trigonal --genera 3..12` | see below |
