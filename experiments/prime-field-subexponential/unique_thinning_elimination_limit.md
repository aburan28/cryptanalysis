# Signed uniqueness reduces one toy Buchberger trace

The [frozen protocol](unique_thinning_elimination_protocol.md) fixes the
genus-two curve over `F_31`, nine unramified split abscissae, the smaller
ordinate at each abscissa, and the first unique regular four-point target.
It compares the same target's unsigned factor condition `U|G` with the
signed condition that also forces the sampled ordinate at each selected
root. The [raw JSON](unique_thinning_elimination.json) pins the points,
target, equations' work counters, bases, and field zero sets.
[pcc:unverified]

| Exact observable | Unsigned | Signed |
| --- | ---: | ---: |
| Input equations | 4 | 13 |
| Input terms | 211 | 619 |
| Largest input total degree | 12 | 12 |
| Processed Buchberger S-pairs | 792 | 38 |
| Largest raw S-polynomial total degree | 369 | 13 |
| Largest raw S-polynomial term count | 618 | 59 |
| `F_31` chart solutions | 4 | 1 |

The signed solution is `(b,c)=(6,10)` and replays to the selected target
from indices `(0,1,2,4)`. The unsigned grid has three additional chart
solutions. The final signed reduced basis is linear, as expected for a
single reduced chart point; that output shape is not evidence of cheap
elimination. The frozen finite prediction passed: signed S-pairs are less
than half unsigned and the largest raw S-polynomial has fewer terms.
Both equation systems and their reduced bases agree on all `30*31` chart
pairs. A second run reproduced the JSON byte-for-byte; stderr was empty.
The JSON SHA-256 is
`6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f`.
[pcc:unverified]

This is one small panel with `binom(9,4)=126` candidate subsets versus
`#J=1253`, below the half-occupancy long-sum regime. The counters describe
SymPy 1.14's Buchberger S-polynomial calls and raw S-polynomial size;
they do not charge every internal reduction, memory use, or target setup.
They give no bound as `p`, base size, or section dimension grows. A denser
holdout near half occupancy was the next discriminating control. No
`p^{o(1)}` inverter or improved DLP exponent follows. [pcc:unverified]

The [frozen denser holdout](unique_thinning_elimination_holdout_protocol.md)
used the first twelve split points, so `binom(12,4)=495` candidates were
about `0.395#J`. Its single 120-second run exited `124` with empty stdout
and stderr. The [status record](unique_thinning_elimination_holdout.json)
preserves that censoring. Because the script printed only at completion,
the active elimination stage and the signed-versus-unsigned S-pair ratio
are unknown. The panel was not rerun or replaced. The positive nine-point
trace therefore has no supporting result at the denser occupancy scale;
the timeout is not a lower bound on any solver. [pcc:unverified]

~~~sh
timeout 120s python3 experiments/prime-field-subexponential/unique_thinning_elimination.py > /tmp/unique_thinning_elimination_replay.json
cmp experiments/prime-field-subexponential/unique_thinning_elimination.json /tmp/unique_thinning_elimination_replay.json
~~~
