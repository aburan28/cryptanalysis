# Pure Algebraic Index Calculus & Cube-Root (`O~(p^{1/3})`) Complexity Classification on Strictly Ordinary Prime-Field Curves (`j != 0, 1728`)

Companion trunk note & 30-theorem Lean 4.36.0 (`0 sorryAx`, `leanchecker --fresh`) formalization: `isogeny-labs/workspace#487` (`docs/notes/prime-ecdlp-cuberoot-pure-ic-42b-20261209/`). `[pcc:unverified]`

## Scope & Hygiene Invariants

1. **Strictly Ordinary Non-Special Curves Only (`j != 0, 1728`):** Every target curve and scaled prime-field instance (`26` certified curves from `16` to `42` bits up to `p = 4,398,046,511,093, n = 4,398,046,299,631` — a `67,484,714.1x` subgroup dynamic range — plus 224/255/256/384-bit cryptographic curves) programmatically asserts `Delta(E) != 0 mod p`, `j(E) != 0, 1728 mod p`, Cornacchia + Tate non-`F_p`-isogeny to `j in {0, 1728}`, non-supersingularity (`t_E != 0 mod p`), non-anomalousness (`#E != p`), and MOV embedding degree `k_emb > 500`. `[pcc:unverified]`
2. **100% Pure Algebraic Index Calculus (`IC-vs-IC`):** Explicit algebraic coordinate locus `|B u L| < 0.485 * sqrt(n) = o(n^{1/2})`, 64-bit Montgomery + 2D cross-probe (`64` probes x `256` lanes) batch-inverted Semaev `S_3` decomposition, zero-EC-addition `L(4O)` divided-difference parabola fourth-root sieving, `msolve 0.11.0` F4 Groebner elimination, zero-fill-in `SignedGainDSU` + incremental `F_n` echelon full-rank certification + Symmetrized Sparse Wiedemann over `Z/nZ`, and `1,789/1,789` scalar-blind `[x_rec]G == Q` on-curve verifications across `222` JSONL rows (zero BSGS, zero Pollard `rho`/kangaroo/DP walks, zero MITM/pair-tables). `[pcc:unverified]`

## Quick Build & Replay Commands

```bash
cd research/prime_ecdlp_cuberoot_ic_20261209
python3 src/generate_ordinary_curves_phase6.py
mkdir -p /tmp/pure_ic_bin
clang -O3 -Wall -Wextra -Werror -pthread src/phase6_42bit_montgomery_2lp_ic.c -o /tmp/pure_ic_bin/phase6_42bit_montgomery_2lp_ic -lm
/tmp/pure_ic_bin/phase6_42bit_montgomery_2lp_ic /tmp/smoke_27b.jsonl 27
python3 src/phase4_ordinary_certification_and_summary.py
python3 src/phase5_analysis_and_summary.py
python3 src/phase6_analysis_and_summary.py
```

Full technical monograph: [`REPORT.md`](REPORT.md). Frozen PRNG manifest: [`seed_manifest.json`](seed_manifest.json). `[pcc:unverified]`
