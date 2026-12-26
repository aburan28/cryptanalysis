# `ic hec` functional sweeps, 2026-12-01

Local development checks of the `ca-ic hec` command line while it was
written (isogeny-labs/cryptanalysis#2215 and its follow-up). Not benchmark
records: one 4-core cloud container, no CPU isolation, single runs, wall
times for orientation only. Every cell is a planted known-answer instance
whose logarithm was verified by a scalar multiplication. `[pcc:unverified]`.

Each report's `software` block names the binary (BLAKE3) and the HEAD of the
build checkout read when the process started. That HEAD is observational: a
commit made while a run was going is not the code that ran; the binary hash
identifies it. Every attempt is kept, failures included.

## Final run

Binary BLAKE3 `7962114f942e451c…`, built from `c723779b8`; checkout clean at
start. Files `final-*.{json,log}`.

| sweep | command (`ca-ic hec sweep …`) | cells verified | s |
|:--|:--|--:|--:|
| `final-hyper` | `--models hyperelliptic --genera 2..32` | 31 / 31 | 104.0 |
| `final-quartic` | `--models picard,quartic-y4 --genera 3 --rho` | 2 / 2 (rho verified) | 1.9 |
| `final-super` | `--models superelliptic --genera 3..7,9,10,12` | 8 / 8 | 94.4 |
| `final-trigonal` | `--models trigonal --genera 3..12` | 10 / 10 | 87.8 |
| `final-three` | `--models three-point --genera 5` | 1 / 1 | 128.8 |

Superelliptic genera 8 and 11 are left out: their only coprime shapes are
`y¹⁷ = x² + a` and `y²³ = x² + a` (rank-17 and rank-23 ideal arithmetic,
minutes per operation batch); attempt 4 was stopped in genus 8. Three-point
genera 2 and 4 have no admissible exponent `b`, and genus 3 found no
instance with a subgroup in the default bit range (attempts 4 and 5).

## Earlier attempts

| attempt | files | binary BLAKE3 | checkout at start | outcome |
|:--|:--|:--|:--|:--|
| 1 | `attempt1-hyper-2-32.*` | `a86930e32584…` | `4e3200f75` + uncommitted work | 30/31. Genus 9 failed (a random curve whose order had no prime factor of 8+ bits); genus 5 spent 20M trials on a base of 2 places (the Jacobi-sum curve `y² = x¹¹ + a` over `F_23`); genera 10, 14, 15 spent 100–212 s in exact point counting. |
| 2 | `attempt2-hyper-2-32.*`, `attempt2-quartic.*`, `attempt2-super-partial.log` | `c038be50f43c…` | `4e3200f75` / `94062a704` + uncommitted work | hyperelliptic 31/31 (108.5 s); quartics 2/2 with rho; superelliptic stopped by hand after genus 7, which took 83.9 s on lines that ran out after 45 relations (led to the line-capacity plan). |
| 3 | `attempt3-quartic.*`, `attempt3-super-partial.log` | `e7b1d0b3d0ee…` | `94062a704` + uncommitted work | quartics 2/2; superelliptic genus 3–7 verified (genus 7 in 2.96 s); stopped to rebuild after the lattice fix. |
| 4 | `attempt4-*` | `ebc67a35292f…` | `76ec12376` (clean), then `8ead7c582` | hyperelliptic 31/31 (101.1 s); quartics 2/2 with rho; superelliptic 3–7 then stopped in genus 8 (`y¹⁷ = x² + a`), 9, 10, 12 in a second run (3/3); trigonal 9/10 (genus 5: no draw had a prime subgroup of 8+ bits, led to the best-draw fallback); three-point 0/3 (genera 2, 4: no admissible `b`; 3: no instance in range). |
| 5 | `attempt5-*` | `177f001ce028…` | `08c02e58d` / `db5a095af` (clean) | hyperelliptic 31/31 (103.4 s); quartics 2/2; superelliptic not run (`--genera 3..7,9,10,12` was not accepted, led to mixed list/range parsing); trigonal 10/10; three-point 1/2 (genus 3: no instance in range). |
