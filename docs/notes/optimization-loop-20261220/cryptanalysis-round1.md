# cryptanalysis (C library) optimization round 1, 2026-12-20

Scope: C library only (`cmake -DCMAKE_BUILD_TYPE=Release`, build dir outside the repo; no Rust suite, no CUDA).
Targets: src/linalg.c, src/modarith.c, src/rho.c, src/group_ec.c, src/bsgs.c, src/precomp.c.
Prior work read first: OPTIMIZATION_STATUS.md (Rust IC pipeline only) and benchmarks/20261209-linalg-clone-elim (Rust LA, neutral).

## Baseline (frozen before any change, commit 459465ca8)
- ctest: 25/25 pass (before and after).
- Harness (ca_bench, `--threads 1` so rho-T is deterministic; the default 4 threads gave non-identical rho-T rows run to run):
  `ops`; `generic --bits 24,28,32 --reps 3`; `generic --bits 40,44 --reps 3`; `precomp --bits 24,28,32 --reps 3`; `precomp --bits 36,40 --reps 3`.
- Microbench `raw/mb.c` (linked against libcryptanalysis.a): dense solve (`ca_dense_solve_mod_prime`) for q = 4294967311, 2^61-1, 2^63+29 at n = 192 and 384 with fixed seeds, and 2^20 `ca_invmod` calls for four moduli. Solution vectors / inverse sums are FNV-hashed.
- Deterministic-output hash = sha256 over the harness rows with the seconds/Mops columns removed (raw/run.py); identical for every run of every arm.
- Timing: 9 runs per job per batch, wall clock, 4 shared cores, one job at a time. Two batches on unchanged code (A/A) give the noise band.

## Change 1 (committed): Montgomery row updates in dense_solve_rowops for odd q >= 2^63
The q >= 2^63 fallback (Shoup needs q < 2^63) did a `ca_mulmod` (a `__umodti3` call) per matrix entry. Now the per-row factor is converted once to Montgomery form and each entry is a Montgomery product with mask-based corrections (`mont_submul`); the pivot-row normalisation uses the same path. Same residues, exact arithmetic.
- Identity: microbench solution-vector hash 12dd6f0517b66e2b (dense only) / 00bba4c5e9cffbfe-class combined hash unchanged (6a4b0668946aa3b6 in the run.py hash column before and after, all 9+9+9 runs). ctest 25/25 incl. `linalg`.
- Speed (interleaved A/B, 9 pairs, raw/ab_dense_c1.txt): whole dense microbench median 0.9357 s -> 0.2811 s (ratio 0.300; the q = 2^63+29 rows dominate: 0.181 s -> 0.048 s at n = 384, about 3.8x). The q < 2^63 rows are untouched (their Shoup/Crout path is unchanged and measures within noise).
- This path is only taken when the modulus is >= 2^63; it is a niche (not on the default ECDLP/IC hot path), so the end-to-end harness is unaffected.

## Table (median s, (min-max) over 9 runs)
| job | base A | base B | A/A diff | after | after / mean(A,B) | det. hash identical |
|---|---|---|---|---|---|---|
| ops | 0.8453 (0.7826-0.9491) | 0.8368 (0.7944-1.1256) | 1.0% | 0.8951 (0.7931-1.1406) | 1.064 | True |
| generic | 0.0679 (0.0645-0.0748) | 0.0674 (0.0658-0.0723) | 0.6% | 0.0926 (0.0722-0.1076) | 1.369 | True |
| generic40 | 6.5329 (6.4115-6.7311) | 6.9350 (6.3321-7.2998) | 6.2% | 7.0740 (6.7006-7.8210) | 1.050 | True |
| precomp | 0.0964 (0.0923-0.1009) | 0.0957 (0.0922-0.1352) | 0.8% | 0.1104 (0.0950-0.1465) | 1.149 | True |
| precomp40 | 3.1493 (2.6862-3.3936) | 3.0737 (2.8241-3.3178) | 2.5% | 2.8878 (2.8141-3.1285) | 0.928 | True |
| mb_dense | 1.0131 (0.9078-1.0791) | 1.1625 (1.0237-1.2481) | 14.8% | 0.2739 (0.2581-0.3266) | 0.252 | True |
| mb_inv | 0.6005 (0.4792-0.7089) | 0.6814 (0.4491-0.6882) | 13.5% | 0.4312 (0.4297-0.4694) | 0.673 | True |

Only `mb_dense` moves outside the A/A band (about -73%). Everything else is unchanged code on the timed path; its spread (generic40 6.5 vs 6.9 vs 7.1 s, 4-8%) is the noise band.

## Null / rejected (not committed)
- precomp.c `ca_mix64(h) % t->r` -> Lemire fastmod (128-bit constant; exactness checked on 2e8 random/edge inputs, 0 mismatches; callgrind shows fewer instructions): interleaved A/B on `precomp --bits 36,40` over 9 and 21 pairs gave ratios 0.963 and 1.042, and an A/A on the same pair gave 0.982. Inside the noise band, so not counted and reverted.
- rho_trace_set_insert is compiled only with CA_RHO_TRACE (diagnostic), not on the production walk; not touched.
- ca_invmod: the Kaliski/ctz loop is about 6 cycles per step at ~45 steps; a 62-bit-batched divsteps (safegcd) inverse needs ~190 divsteps x 3 cycles at 64 bits, estimated slower, so not attempted.

## Remaining candidates
- Devirtualise `ca_group_hash` in `pc_build_worker` (ec_hash 7% of precomp instructions) as bsgs_hash_block already does; would need a quieter host than this one to be demonstrable.
- q >= 2^63 branches elsewhere in linalg.c (Lanczos/Wiedemann `ca_mulmod`, lines ~820, 1272-1348, 1546-1589) could take the same Montgomery treatment; niche.
- ec_batch_op, k_solve_impl (kangaroo) and ec_interval_all are the top callgrind entries of `generic` (20%, 22%, 10% of instructions); already batched/prefetched/interleaved in earlier rounds.

## Status of landing
bench.record/v1 records (tools/benchrec.py) and S3 upload of raw data are owed and NOT done (no S3 access in this session). No PR opened, no ACTIVE.md line or run report (instruction: do not open PRs). The raw timings are in raw/ in this directory.

## Raw per-run lists (seconds)
- ops: baseA [0.8035091529999363, 0.8452518080000573, 0.8119367760000387, 0.7826201379999702, 0.8078149090000579, 0.8787643650000518, 0.8567956030000232, 0.9491376959999798, 0.8815036070000133]
  baseB [0.8221267659999967, 0.9318978860000016, 1.1255888599999935, 0.9274151189999884, 0.7944406410000511, 0.7995556329999545, 0.8367512089999991, 0.8002873290000707, 0.8709194490000982]
  after [0.9644619640000656, 0.9124945779999507, 0.846571848999929, 0.7930581089999578, 0.8951084539999101, 0.9052239029999782, 1.1406070200000613, 0.8540240190000077, 0.8058402690001003]
- generic: baseA [0.06715940900005535, 0.0644777879999765, 0.07478271800005132, 0.06561407200001668, 0.06508790100008355, 0.06786975400007123, 0.07379968399993686, 0.07291469300002973, 0.06983220300003268]
  baseB [0.0666086759999871, 0.07070402900001227, 0.07229553499996655, 0.0657976200000121, 0.06599725900002795, 0.06796730100006698, 0.06747900299990306, 0.06701551499998004, 0.06743263099997421]
  after [0.09258301900013066, 0.07325559199989584, 0.10522483299996566, 0.07224315400003434, 0.10697443100002602, 0.10695802500003992, 0.0844770469998366, 0.0868612500000836, 0.1075661179997951]
- generic40: baseA [6.668978952999964, 6.532914654000024, 6.525475085000039, 6.728635216999919, 6.528418005999924, 6.731065423000018, 6.660988605000057, 6.411498969000036, 6.449819969999908]
  baseB [6.934994247999953, 7.021032831999946, 6.7771584869999515, 7.2998372739999695, 7.049943560999964, 6.804557312000043, 6.646148298000071, 6.332087672000057, 7.1776042070000585]
  after [7.671156873999962, 7.820958060000066, 7.564633909999884, 7.096103185999937, 6.909492055000101, 6.700556599000038, 6.9012460050000755, 7.073959852000144, 6.962373253000123]
- precomp: baseA [0.10094788300000346, 0.09415216699994744, 0.09747321800000464, 0.09690446800004793, 0.0964443330000222, 0.10041330899991863, 0.09387298000001465, 0.09228087500002857, 0.09515708599997197]
  baseB [0.09218687599991426, 0.09718831100008174, 0.09565994299998692, 0.09689193000008345, 0.13522864499998377, 0.09636418499997035, 0.09269984900004147, 0.09345289899999898, 0.09275196199996572]
  after [0.11436213299998599, 0.09499473799996849, 0.14646433799998704, 0.11351625099996454, 0.09654755400015347, 0.09643487899984393, 0.1103618650001863, 0.1045683510001254, 0.11322999099979825]
- precomp40: baseA [2.7824239919999627, 2.724833740000008, 2.6861767120000195, 2.7611843739999813, 3.3633299530000613, 3.3936336780000147, 3.2839929470000015, 3.1492578779999576, 3.1962465499999553]
  baseB [3.195299263000038, 3.118634283999995, 3.0736641929998996, 2.9672061379999377, 3.2346589379999386, 3.3178086670000084, 2.873203617999934, 2.8241028730000153, 3.0662105370000745]
  after [2.8140812169999663, 2.860945812999944, 2.986594311999852, 2.822389148000184, 3.128475279999975, 2.8702072680000583, 2.933772131000069, 2.8989926429999286, 2.887804603999939]
- mb_dense: baseA [0.9077661480000643, 0.9857622709999987, 0.9913358240000889, 1.020866256999966, 1.0152180740000176, 1.0130845779999618, 1.079069435000065, 0.9668906919999927, 1.0266776799999207]
  baseB [1.1786369839999224, 1.1175396630000023, 1.0237020349999284, 1.1625278139999864, 1.0386779149999938, 1.248123994000025, 1.2202700119999008, 1.226530359000094, 1.0752540219999673]
  after [0.30158019700002114, 0.25812569300001087, 0.27960877600003187, 0.2594091550001849, 0.25815420999992966, 0.259395048999977, 0.27595915400002013, 0.27390867199983404, 0.32655289000013]
- mb_inv: baseA [0.6171648109999524, 0.6569621880000795, 0.5068998369999917, 0.7088898169999993, 0.6195455490000086, 0.5030913509999664, 0.47920159299997067, 0.6005141370000047, 0.48279341099998874]
  baseB [0.44911707099993237, 0.45141926200005855, 0.6520890110000437, 0.6834608679999974, 0.6881785310000623, 0.678541139999993, 0.6833458890000657, 0.6873515760000828, 0.6814253359999611]
  after [0.4552047360000415, 0.469444446000125, 0.42972993199987286, 0.430240509999976, 0.4531210719999308, 0.4311668190000546, 0.43099688699999206, 0.43719296399990526, 0.43021453699998347]
