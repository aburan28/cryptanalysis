# Batched Metal inverse panel

The mode-3 paired exact-x kernel and new mode-4/mode-5 kernels used the same
public M31 curve, B195 basis, five targets, three fresh walk seeds, collector,
elimination and first-witness rule. Mode 4 amortizes one inverse over four
ordinary pair entries; mode 5 does so over eight. Exceptional entries use the
original candidate path. `PROTOCOL.md` and the code were committed before the
timed panel. The fixed admission compared every flag in the first GPU round
with Rust affine arithmetic; all three modes matched complete certificate and
ordered flag digests, scalar, queries, relations and rank. The edge check
matched identity, vertical, tangent and final short-batch flags. [pcc:unverified]

All 45 fresh-process timed arms completed. `verify.py` independently checked
all 45 public answers by affine multiplication and matched all 15 blocks on
complete certificate digest, queries, relations, rank, positive flags and
exact lookups. There were no censored arms. `RAW.jsonl`, `MANIFEST.json`,
`ADMISSION.jsonl`, and `SUMMARY.json` retain each outcome and source/binary
hashes. [pcc:unverified]

| Metric | Paired control | Batch 4 | Batch 8 |
| --- | ---: | ---: | ---: |
| Median charged wall | 139.074 ms | 112.030 ms | 106.947 ms |
| Median child CPU | 59.130 ms | 59.692 ms | 59.201 ms |
| Median accumulated GPU screen | 57.311 ms | 31.124 ms | 25.012 ms |
| Median paired wall ratio | 1.000 | 1.258 | 1.306 |
| Median paired CPU ratio | 1.000 | 0.998 | 0.999 |
| Wall wins / 15 | — | 15 | 15 |
| CPU wins / 15 | — | 6 | 7 |

The frozen selection rule required at least 1.20 on **both** paired wall and
child CPU and at least 12/15 wins on both. Neither candidate passes that joint
rule. The wall gain is reproducible within this panel but cannot be promoted
under the declared gate. Child CPU measures host work and largely excludes GPU
arithmetic, which explains why the GPU screen reduction did not produce a CPU
gain; this interpretation does not change the gate after seeing results.
Median GPU-positive flags and Rust exact lookups were identical across arms,
at 1,480 and 201. This is local producer evidence, without independent PCC
standing or compiled shader refinement. [pcc:unverified]

The separately frozen same-target archived rho panel completed all 15 arms.
`verify_rho.py` independently checked each public scalar and matched the IC
answers. Median paired batch8/rho distance was 9.182 times wall and 6.225
times child CPU. The rho source/binary hashes, raw runs and protocol are in
`RHO_MANIFEST.json`, `RHO_RAW.jsonl`, and `RHO_PROTOCOL.md`. The batched
inverse improves this IC implementation's wall time, while the measured
single-target gap remains large. [pcc:unverified]

`m31-four-coverage/PairInversion.lean` proves the generic reverse-product
field identity used to recover individual reciprocals. It does not bind the
Metal implementation or prove any timing statement.
