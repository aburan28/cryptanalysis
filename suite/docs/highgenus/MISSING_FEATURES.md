# Higher-genus module: missing features (audit of `main`, 2026-12-22)

Method: a read-only audit of `suite/src/highgenus/`, `suite/examples/highgenus_*.rs`
and the `ca-ic hec` CLI against `main` at `459465ca8`, by file and line, not
from the README (whose "Limits" section was written before several later
changes and is partly stale). Status: **a** implemented, **b** partly,
**c** missing. `[pcc:unverified]`: this is a code reading, no speed claim.
The "Landed" column is filled in as the items of this PR land; an item
without a commit is not done.

| id | gap | status | evidence | size | landed in this PR |
|:--|:--|:--|:--|:--|:--|
| G1 | Wide `N` (up to `2^256`) from the library solve and from `highgenus_order` | b | `sparse::solve_log_sparse` takes a `BigUint` and `ca-ic hec` uses it (`pipeline.rs:5535`); `ic::index_calculus_dlp*` still needs `N < 2^63` (`ic.rs:1531`) and `highgenus_order` caps `--n-bits` at 62 (`highgenus_order.rs:380`) | S | **landed**: `ic::solve_log_mod_n_wide`, `index_calculus_dlp_wide*` (`5 ≤ N < 2^256`), `highgenus_order --n-bits` to 255 with a clear refusal when the Jacobian has no such prime; tested on synthetic systems at `2^64+13`, `2^129+17`, `2^255-19`, `2^256-189`, and against the narrow solver below `2^63`; no real curve with a prime subgroup above `2^63` was run end to end |
| G2 | `highgenus_order` over extension and binary fields, with `h` | c | the driver builds `Fp::new(p)` and `HyperellipticCurve::new(fp, f)` (`h = 0`); `Fp::new_ext` and `with_h` exist unused | S | **landed**: `highgenus_order --field <p^k\|2^k\|p> --h ...`; relfile identity covers field and `h`; smoke runs over `F_{3^2}` and `F_{2^3}` (genus 5) recover the planted log, verified by scalar multiplication |
| G3 | Parallel Pollard rho | b | `rho.rs` has no threads (one RNG, one `HashMap`); only relation collection is parallel, and the generic walk is single-core (`pipeline.rs:5695`) | M | **landed**: `rho::pollard_rho_parallel(_with)`, one group clone per worker, stable per-worker streams (`SHA-256` derivation in the module doc), shared sharded distinguished-point table; 1 thread reproduces the old counts exactly; the automorphism-class walk stays serial; not wired into `ca-ic hec` (no `--threads` option yet) |
| G4 | Factor-base enumeration cap overridable | b | `ic::check_enumeration` refuses `Σ q^d > 1e8` with no override although the pipeline's `--force` raises its own cap to `1e9` (`ic.rs:105`, `pipeline.rs:4148`) | S | **landed**: `ic::build_factor_base_capped`, `check_enumeration_cap`, `highgenus_order --max-enumeration`, default unchanged (`1e8`); `C34Curve` and the quartic model still refuse a cap above the default |
| G5 | Superelliptic engine tested over odd `F_{p^k}` | b | the engine is reachable (`Fp::new_ext`, `pipeline.rs:1091`) but no unit test builds a `SuperellipticCurve` over an odd extension | S | **landed**: three tests over `F_{5^2}`, `F_{7^2}`, `F_{5^3}` (group axioms, place counts against `l_polynomial`, supersingular `y³ = x⁴ + a` order over `F_p` and `F_{p²}`) |
| G6 | The regression tests proposed in `ORDER_CERTIFICATION_AUDIT.md` | c | only repeated-rows and full-rank tests exist; the `Z/6`, `Z/2 × Z/2` and minors-gcd counter-examples do not | S | **landed**: `order_audit_tests.rs` (`Z/6` with `12P = 0` gives 12, not 6; `Z/2 × Z/2`; a minors-gcd counterexample: 3 sampled minors wrong in 120 of 300 seeds, 12 in 5); `lattice_index` and `OrderReport` docs now say candidate |
| G7 | A field-size matrix (tiny `p` to `2^256`, `F_{2^k}`, `F_{p^k}`) across the Cantor and ideal engines | c | separate pieces in `tests/ic_hec.rs` and `fq_tests.rs`; nothing iterates one list of fields over both engines | S to M | **landed**: `field_matrix_tests.rs`, 17 fields, 44 cells pass and 18 are refused with the asserted exact error |
| G8 | Resumable relation files in the generic odd-`p` walk | b | `relfile.rs` is used only by `highgenus_order`; the CLI refuses `--relations-file` without the fast `F_2^k` walk (`pipeline.rs:5316`) | M | not attempted |
| G9 | Certified `#Jac` from a lattice candidate | b | `order_bsgs.rs` and `zeta.rs` give exact orders under work caps; nothing converts a lattice index (a multiple of `⟨FB⟩`'s exponent) into `#Jac`, and there is no `L(T) mod ℓ` | XL | not attempted |
| G10 | Point counting for random curves beyond tiny fields (Kedlaya, Schoof–Pila, `ℓ`-adic) | c | `zeta.rs` is brute-force over `F_{q^d}`, `d ≤ g`, `q < 2^64` | XL | not attempted |
| G11 | Non-hyperelliptic families beyond superelliptic and genus-3 quartics: Miura `C_{a,b}`, plane curves of degree ≥ 5, trigonal curves outside `y³ = f₁f₂²` | c | `c34.rs` and `quartic.rs` are genus 3; `plane_trigonal.rs` (genus 4, 5) is referenced only from `mod.rs` | L | not attempted |
| G12 | `ca-ic hec` genus above 64 | b | the CLI range is `1..=64` (`pipeline.rs:486`); genus 65–131 is library-only | S to lift, but predicted costs refuse most cells | not attempted |
| G13 | Ideal engine at `m = 95, 263` (three-point family at genus 47, 131) | c | `O(m³)` polynomial operations per Hermite form, about 7 s per operation at `m = 47` | XL | not attempted |
| G14 | Refused combinations: `p ∣ m`, `gcd(m, deg F) ≠ 1`, trigonal in characteristic 3, quartic with no rational point or no free line | c | `kummer.rs:152`, `:185`, `:259`; `quartic.rs:441`, `:446` | M each | not attempted |

Stale statements in `README.md` and `mod.rs` (the module doc says `p < 2^32`,
"odd `p`", "`N < 2^63`", and the README says the Cantor path needs odd `p`):
the field can be `q < 2^256` (`fp.rs`, `fpext.rs`), `y² + hy = f` is
supported in characteristic 2 (`cantor.rs`), and the sparse and Wiedemann
solvers take `N < 2^256`. Corrected in this PR where noted above.

Not done and not attempted here, with the reason: G8 needs a restructure of
the generic walk's relation sink, G9 and G10 need a point-counting
algorithm (the ordinary route to a certified order), G11 to G14 are new
mathematics or engine work well past one session.
