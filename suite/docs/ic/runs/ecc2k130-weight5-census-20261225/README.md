# ECC2K-130 projected weight-five census (2026-12-25)

This exploratory, exact-parameter census measures the Frobenius-invariant
factor base induced by normal-coordinate weight at most five. It is not a
relation-finding run or an ordinary-target yield measurement. Source baseline:
`404607df554b`; candidate is the source in this PR. Inputs are deterministic;
no random seed or blinded target is used.

## Reproduce and inspect

From the repository root, with Rust 1.88 and Python 3:

```sh
cd suite && cargo +1.88.0 build --release --example ecc2k130_weight5_census_shard && cd ..
python3 tools/ecc2k130_weight5_census.py batch 0 8
python3 tools/ecc2k130_weight5_census.py batch 8 8
python3 tools/ecc2k130_weight5_census.py batch 16 8
python3 tools/ecc2k130_weight5_census.py batch 24 8
python3 tools/ecc2k130_weight5_census.py batch 32 5
python3 tools/ecc2k130_weight5_census.py merge
python3 tools/ecc2k130_weight5_census.py audit
```

The script writes create-new raw shards under `.resume/weight5-census/` and
validates every record index, footer, batch and SHA-256. The five committed
`batch-*.json` manifests contain the 37 individual shard names, sizes,
counts and SHA-256s. The ordered-shard digest is
`7975d50972b7f8b5fc3e41004a2286d98dbc86baa508ef9a0fbebc01b959eb1d`.
The committed `summary.json` SHA-256 is
`3805f2ea32eb55bb513c26ce03e003769aadfb12d88767e24abb1423c5017ac1`;
`orbit-audit.json` SHA-256 is
`f17acb19cf93f5c23a57aa53b50c17f2bdd6b06d1bc538221ffb736bdae41ee4`.
Raw TSV shards (133,689,610 bytes) remain in the local `.resume` directory;
they are not in Git or the artifact store. The attempted repository artifact
upload failed because this environment has no `aws` executable or artifact
credentials. Regeneration from this PR and manifest verification is currently
the portable audit route.

## Result and cost

All 2,364,078 candidate x-orbits were visited once. There were 1,181,808
rational x-orbits, one projection to identity and 1,181,807 distinct projected
orbit keys. The independent audit found no projected key in `F₂`. Since 131 is
prime, all nonidentity projected orbits have length 131, each with two point
signs. The factor base has exactly 1,181,807 signed orbit columns and
309,633,434 signed points. The complete weight-three prefix reproduced the
independent 1,392-column reference census. No shard failed or was reused.

The 37 cold native shard runs took 546.910 s aggregate batch wall, 541.937 s
child user, 1.828 s child system, and 11,648 KB peak child RSS. Global dedup
merge took 2.461 s wall and 126,124 KB peak RSS; the final audit took about
0.958 s. The shard, manifest, summary and audit outputs total 133,704,268
bytes. A Rust 1.88 combined release build took 5m42s; the release reference
test compile took 7m54s, then passed in 1.104 s and 9,908 KB peak RSS.
Those builds and the separate 512-record pilot/prefix control are outside
the 546.910 s batch total. Child user/system figures exclude Python manifest
validation, whose time is included in batch wall.

The host exposed five x86-64 vCPUs of an AMD EPYC 9V74 under KVM (one visible
NUMA node, CPUs 0-4), Linux 6.18.64, CPU cgroup `400000 100000` (four CPUs)
and 16 GiB memory cgroup. No explicit CPU affinity or NUMA memory policy was
set. Physical memory technology and page placement were not exposed. Shards
were sequential and single-process. Reported RSS is maximum resident set size,
not a whole-system memory measurement.

For a uniform subgroup target, `|F|^5/N ≈ 4181.863` is the average ordered
five-tuple representation count. It does not establish target coverage,
relation yield or oracle cost. The 1,181,807 columns still need independent
relation rows and a feasible linear solve. There is no ordinary-target
relation, rank, rho comparison, public-target descent, scalar or asymptotic
breakthrough from this run. [pcc:unverified]
