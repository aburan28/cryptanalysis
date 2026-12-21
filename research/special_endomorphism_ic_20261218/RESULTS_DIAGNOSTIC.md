# Special-endomorphism implementation diagnostics

**Status:** small non-confirmatory diagnostics. All measurements are `[pcc:unverified]` pending Mythos outcome review. These runs are not the frozen 32-bit, Frobenius, rho/GLV, statistical-gate, or six-target confirmatory panel.

## Artifacts and replay

- Corrected driver commit: `364aefd61`.
- `run-a-corrected.jsonl`: replay root `3ad0e395ab648842112b13ca3a89e02c28289cb0c60ef23551d7cd7214d94a87`; verifier `verified=true` `[pcc:unverified]`, 5 pair certificates and 1 rank certificate.
- `run-b-corrected.jsonl`: replay root `3495a0ff95473aa4da1615aafc415f5ed211e07b4e9087a23932c4291a1e84e5`; verifier `verified=true` `[pcc:unverified]`, 5 pair certificates and 5 rank certificates.
- `run-b-invalid-old-table.jsonl` is retained only as the rejected 10-entry implementation record and is not evidence.

## A / j=0 diagnostic

At six negation-folded x classes, NF has 36 entries and OI has exactly 12, the required `N²/3` reduction. NF, OC, OI, and T are **key-saturated**, not merely rank-capped: at p=7 the one-relation-per-x-key lookup exhausts its stored entries while spanning less than full rank, so raising the cap cannot help. A multimap/collision-policy correction is required. The two-unknown Rnd arm reached rank 2 with reversed-pivot replay and verified its base logs `[pcc:unverified]`. Four natural draws yielded three distinct targets, all base points; S3 was therefore trivial, planted targets were absent, and the complete endpoint is 0/6.

## B / j=1728 diagnostic

At four x classes:

- NF has 16 entries; OI and T have exactly 8, the accepted `N²/2` reduction.
- `f_B=0`; there are two antipodal one-unknown rows.
- NF/OC have full native rank 4; OI/T have full native rank 2, all with reversed-pivot replay and verified base logs `[pcc:unverified]`.
- Transport rank increment is exactly 0.
- Four natural draws yielded three distinct targets, all base points; S3 was trivial, planted targets were absent, and the complete endpoint is 0/6.

This is positive implementation evidence for the corrected x-entry orbit construction and relation/rank certificates. It is not evidence for H_B1, an end-to-end advantage, or a scaling law. The small instance and complete natural rank make it unsuitable for a speedup ratio claim `[pcc:unverified]`.

## Outcome-review corrections

Mythos `OUTCOME_REVIEW.md` independently confirms B's counts, ranks, and zero transport increment, but rejects any H_A/H_B/end-to-end interpretation. It requires x-key multimaps and saturation certificates, nontrivial distinct out-of-base holdouts, domain-separated relation hashes, representative/fold certificates, and canonical deduplication. `W_status` is an outdated placeholder: W is computable with the frozen formula where probe counts exist, and missing probe logs—not a square-root coefficient—block any incomplete ledger. No speedup ratio is drawn from the tiny saturated walks `[pcc:unverified]`.

## v1.3 pilot-scale diagnostic (toy: true, 10-bit prime window)

All measurements below are `[pcc:unverified]` toy/pilot-scale diagnostics (`toy: true`, below the frozen 32-bit `[2^31, 2^32)` window), run with an OS-CSPRNG pilot-only planting key disclosed only after output freeze. Raw pilot JSONL dumps (~148 KiB each) exceed the 64 KiB Git data cap and are not committed; both bit-exact replays verified via `verify` `[pcc:unverified]`.

### Pilot A (`p=1009, a=0, b=466, n=991, h=1, lambda=877, N=18`)
- Replay root: `86b2e5b8e37c17caf1d30ea8295582c0cc71d6e559bd92a2a7515f1c97e83ce8` (42 events, `verified=true`, bit-exact replay) `[pcc:unverified]`.
- Holdouts: 4 distinct natural out-of-base + 2 secret-withheld planted = **6/6 E*** across `NF`, `OC`, `OI`, `T`, `Rnd`, `RHO-neg`, and `RHO-aut`; both planted reveals matched after freeze `[pcc:unverified]`.
- Common rank & fold agreement (`CA`, `[OC, OI, T]`): `U_fold=6`, `common_rank=6`, `status=agree`; `transport_new_rows=0` `[pcc:unverified]`.
- Pair table entries: `NF=324`, `OC=324`, `OI=108` (exact `N^2/3`), `T=108`, `Rnd=36` `[pcc:unverified]`.
- Cold `W60` (S0+S1+S2+S3, with `S2.incremental` + `S2.final` and in-place sqrt/Legendre): `NF=95,713.3` (`S2 M=8,733`), `OC=80,046.2`, `OI=70,890.5` (`S2 M=805`), `T=68,666.6`, `Rnd=64,764.8` `[pcc:unverified]`.
- Matched Pollard rho (same 6 targets): `RHO-neg` 176 iters, `W60=82,683.1`; `RHO-aut` (class 6) 42 iters, `W60=49,114.2` (`rho = W(RHO-aut)/W(OI) = 0.693`, scoped negative for IC beating rho at toy scale) `[pcc:unverified]`.
- GLV (200 scalars): 200/200 verified, doublings `1,583 -> 552` (2.868x), `W60` ratio `0.983` (10-bit affine precomputation inversion offsets doubling savings; honest toy-scale negative for total W60) `[pcc:unverified]`.

### Pilot B (`p=1021, a=294, b=0, n=541, h=2, lambda=52, N=16`)
- Replay root: `94981a18649b9de5404b192f8264ad7b13f8e88cb28bd9bf3de6def1a52b0bd6` (42 events, `verified=true`, bit-exact replay) `[pcc:unverified]`.
- Holdouts: 4 distinct natural + 2 planted = **6/6 E*** across all 5 IC arms + `RHO-neg` & `RHO-aut`; `fold_agreement` (`CB`, `[OC, OI, T]`): `U_fold=8`, `common_rank=8`, `status=agree` `[pcc:unverified]`.
- Pair table entries: `NF=256`, `OI=128` (exact `N^2/2`), `f_B=0`; `S2 M`: `NF=14,575`, `OI=288` `[pcc:unverified]`.
- Cold `W60`: `NF=93,091.8`, `OC=73,269.1`, `OI=59,532.3`, `T=58,098.9`, `Rnd=46,843.7` `[pcc:unverified]`.
- Matched Pollard rho (same 6 targets): `RHO-neg` 77 iters, `W60=60,174.3`; `RHO-aut` (class 4) 153 iters, `W60=57,197.0` (`rho = W(RHO-aut)/W(OI) = 0.961`, scoped negative) `[pcc:unverified]`.
- GLV (200 scalars): 200/200 verified, doublings `1,417 -> 883` (1.605x), `W60` ratio `0.839` `[pcc:unverified]`.

### Toy C (`F_{p^3}`, `p=19, a=2, b=14, c=2, omega=7, N_1=14, N_3=6986, n=499`)
- Replay root: `f971f4e38ce3d5fb26efc31a1467f256cbb349bf5a3d8fc9cc87eb166a9dfeb4` (`verified=true`) `[pcc:unverified]`.
- `gcd(N_1, n)=1`, `N_orb=6`, `orb_unknowns=2`, `f_C=0`, `orb_entries=12 == (N_orb^2 + 2 f_C)/3` (`burnside_exact_ok=true`), `N_raw=12`, `raw_entries=144` `[pcc:unverified]`.
- `W_fix`: 7 points, all killed by `[N_1]` (`W_fix_G_rank=0`, `N_C1` confirmed); `m=3` probe deduplication verified (3 probes counted); total `W60=31,290.5` `[pcc:unverified]`.

## Frozen 32-bit Cornacchia/CM instance certification (`p in [2^31, 2^32)`)

Certified via `certify-32bit` (replay root `1b80c4264799ea751d4350383c643afa9c35bb93dcd6aed3eb5decc40e5bc4fb`, `verified=true`, 0 ms, 2.8 MiB RSS) `[pcc:unverified]`:
- **`A-inst` (`j=0`):** `p=2,147,483,713`, `y^2=x^3+5`, Cornacchia `(L,M)=(47317, 15337)`, `n=2,147,436,397` (prime, `h=1`, `hasse_unique=true`), `lambda=978,203,460`, generator `(1, 923142848)` `[pcc:unverified]`.
- **`B-inst` (`j=1728`):** `p=2,147,483,777`, `y^2=x^3+3x`, Cornacchia `(A,B)=(34151, 31324)`, `n=1,073,773,213` (prime, `h=2`, `hasse_unique=true`), `mu=408,839,364`, generator `(1610612833, 268435473)` `[pcc:unverified]`.
- **`A-unavail` (`p=6n-1`):** `n=2,147,483,783`, `p=12,884,902,697`, `h=6`, `automorphism_refused=true` `[pcc:unverified]`.
- **`B-null` (`p=4n-1`):** `n=2,147,483,813`, `p=8,589,935,251`, `h=4`, `automorphism_refused=true` `[pcc:unverified]`.

## Growing-rung 12-replicate ladder (`10b -> 16b`, `ladder 12`, `toy: true`)

Executed 12 independent seeded Cornacchia curves per rung (4 distinct natural out-of-base targets per replicate, 0/96 censored or failed, 12/12 fold agreement, 12/12 exact table counts, 12/12 zero transport new rows, 44.0 s total wall time, 20.4 MiB peak RSS; all numbers and verdicts `[pcc:unverified]`):

| Rung | `H1_steps` (`NF/OI`, 95% CI, Holm p) | `H1W` (`NF/OI`, 95% CI, Holm p) | `H3_S2M` | `N1` (`NF/OC`) | `HD1` (`rho`) | `HD2` (`GLV dbl`) | `E = W(RHO-aut)/W(OI)` (95% CI) |
|---|---|---|---|---|---|---|---|
| A 10b (`N=18`) | 3.36 `[2.44, 4.63]` (`4.44e-6`, inc) | 1.42 `[1.32, 1.54]` (`1.57e-6`, kill) | 43.4 (inc) | 0.98 (inc) | 1.15 (inc) | 2.81 | 0.878 `[0.760, 1.014]` (`R0/NF=1.37`) |
| B 10b (`N=16`) | 2.10 `[1.50, 2.96]` (`5.39e-4`, inc) | 1.20 `[1.11, 1.29]` (`4.27e-4`, kill) | 10.6 (inc) | 0.96 (inc) | 1.32 (inc) | 1.89 | 1.040 `[0.847, 1.277]` (`R0/NF=1.68`) |
| A 12b (`N=30`) | 3.43 `[2.70, 4.36]` (`2.12e-7`, **sup**) | 1.80 `[1.65, 1.97]` (`3.36e-8`, kill) | 59.4 (**sup**) | 0.96 (inc) | 2.06 (inc) | 2.58 | 0.604 `[0.502, 0.728]` (inc) |
| B 12b (`N=28`) | 2.24 `[1.70, 2.96]` (`5.09e-5`, inc) | 1.50 `[1.36, 1.65]` (`2.91e-6`, inc) | 20.8 (**sup**) | 0.94 (inc) | 1.38 (inc) | 1.95 | 0.611 `[0.473, 0.791]` (inc) |
| A 14b (`N=48`) | 5.03 `[4.10, 6.18]` (`3.71e-9`, **sup**) | 2.58 `[2.33, 2.85]` (`7.61e-10`, **sup**) | 117.5 (**sup**) | 0.95 (inc) | 4.08 (**sup**) | 2.48 | 0.467 `[0.346, 0.629]` (inc) |
| B 14b (`N=44`) | 2.82 `[2.03, 3.91]` (`3.66e-5`, **sup**) | 1.88 `[1.54, 2.31]` (`3.66e-5`, inc) | 25.6 (**sup**) | 1.06 (inc) | 3.54 (**sup**) | 2.02 | 0.436 `[0.309, 0.615]` (inc) |
| A 16b (`N=72`) | 4.23 `[3.38, 5.29]` (`3.05e-8`, **sup**) | 3.01 `[2.55, 3.54]` (`2.52e-8`, **sup**) | 96.8 (**sup**) | 1.06 (inc) | 3.42 (**sup**) | 2.45 | 0.396 `[0.270, 0.582]` (inc) |
| B 16b (`N=64`) | 2.39 `[1.78, 3.22]` (`4.75e-5`, **sup**) | 1.91 `[1.56, 2.33]` (`2.89e-5`, inc) | 15.2 (**sup**) | 1.08 (inc) | 2.23 (inc) | 2.13 | 0.351 `[0.213, 0.578]` (inc) |

### End-to-end Arm C (`F_{p^3}`) IC vs matched `RHO-neg`/`RHO-pi`
- `p=37 (a=5, b=10, N_1=32, n=1597)`: `Orb` (`U=7, ent=147, f_C=0, t=25, S2 M=347, cold W60=290,879.4`) vs `Raw` (`U=18, ent=324, t=180, S2 M=13,152, cold W60=996,174.2`, 3.42x reduction) vs `RHO-neg` (`277 iters, W60=163,199.9`) vs `RHO-pi` (`73 iters, W60=97,431.5`, `E_C=0.335`); `Fix_rank=0` (`15 pts`) `[pcc:unverified]`.
- `p=61 (a=1, b=1, N_1=50, n=4549)`: `Orb` (`U=7, ent=147, f_C=0, t=195, S2 M=307, cold W60=1,871,403.5`) vs `Raw` (`U=27, ent=729, t=464, S2 M=96,333, cold W60=3,569,883.2`, 1.91x reduction) vs `RHO-neg` (`327 iters, W60=291,388.5`) vs `RHO-pi` (`166 iters, W60=168,783.0`, `E_C=0.090`); `Fix_rank=0` (`24 pts`) `[pcc:unverified]`.

**Evidence taxonomy:** positive component evidence for `OI` over `NF`/`OC` (`H_A1`, `H_A1W`, `H_A3`, `H_B1`, `H_B3`) and `Orb` over `Raw` on `F_{p^3}`, zero transport increment (`N_A3`/`T1`), structural zero rank for `W_fix` (`N_C1`), and negative/diverging end-to-end ratio against matched automorphism-aware Pollard rho (`E_A` drops `0.878 -> 0.396`, `E_B` drops `1.040 -> 0.351` from 10b to 16b) `[pcc:unverified]`.

## Blocked evidence

Executing the full 24..48-replicate confirmatory IC/rho runs at the certified 32-bit `N=1536` scale and persisting raw geometric relation replay remain `BLOCKED`. Censored/rank-capped arms cannot win, and no cryptographic-size or end-to-end speedup over Pollard rho is claimed `[pcc:unverified]`.
