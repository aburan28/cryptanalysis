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

## Blocked evidence

Frozen 32-bit Cornacchia/twist instances (`p in [2^31, 2^32)`), R0 full-point enumeration, peak RSS/wall-time measurement, 24..48-replicate confirmatory statistical gates with Holm-Bonferroni adjustment, and persisted raw geometric relation replay remain `BLOCKED`. Censored/rank-capped arms cannot win, and no panel-level or cryptographic-size speedup claim is promoted `[pcc:unverified]`.
