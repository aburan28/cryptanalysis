# Prepared μ4 factor-base local diagnostic

This is an unisolated local diagnostic on a shared AMD Threadripper PRO
9975WX, using debug builds and one fixed public GF(2^9) target. It is not a
general scaling or NIST-size benchmark. The protocol and executable hashes
were frozen before measurement; the old and new executables have different
source revisions, so unrelated changes remain a confounder.

| Median over five rounds | Old native | Native A | Native B | Old word μ4 | Prepared word μ4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Relation collection, ms | 0.181 | 0.189 | 0.186 | 0.231 | 0.201 |
| Whole process, ms | 84.650 | 81.617 | 81.828 | 83.502 | 84.419 |
| Process CPU, ms | 43.519 | 43.180 | 42.034 | 43.655 | 42.594 |

[pcc:unverified] The old-word to prepared-word relation median ratio was
approximately 1.15; the prepared relation median was approximately 6–11%
above the native controls. These observations do not establish a general
or end-to-end speedup. Every process, including warmups, returned the expected
scalar and point, with three trials, three relations, 55 factor-base points,
three columns, and no inconsistent relations or verification failures. Each
prepared run recorded three fast-path attempts and zero fallback attempts.
The harness checked these values; a separate `jq` pass rechecked all 30 raw
reports. Neither is an independent signed validation.

Setup of the prepared factor base is included in the relation phase. The
record includes all raw stdout, stderr, exit codes, commands, hashes, CPU
and wall timings. Following the user's prior authorization, the raw files
are retained here and S3 uploads are marked unavailable. The isolated
benchmark-record check passed.
