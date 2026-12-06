# Table-free torus pair decomposition

Use the full-prime-order toy curve over F8191 with coefficients
a = 0 and b = 7, group order 8011, and generator (1, 256).
Fix the field cube root 90 and its subgroup eigenvalue 89.
The split-torus subgroup orders are 21, 42 and 126.

Compare four index-calculus arms at arity two. The quartic and
direct scan arms store no pair witnesses. The index arm uses
the exact folded pair table. These three use the same ordered
torus base, folded columns and signed orbit walk. The random
arm uses the folded pair table and the same walk on an equally
wide random orbit-closed base. Compare the C-library
negation-map rho and BSGS and the existing Rust orbit-BSGS
reference on the same targets.

Charge the action, base, decomposition preparation, walk,
certificate checking and final scalar check inside each cold
call. Use four IC lanes, the 100,000-target walk cap and the
262,144-pair preparation cap where applicable. Cap the C
references at 1,000,000 operations and use one thread. The
Rust reference uses its finite covering giant-step bound.
Record elapsed preparation and solve time separately, plus
pair additions, retained keys, active ratios and query counts.
Double each timing call in forward and reverse arm order with
a fixed case rotation. Give methods only the public input
point. Draw the targets and record their planted answers
outside the measured call.

The study ID is `implicit-ratio/v1`. Derive each seed from
the first eight bytes of SHA-256 over master bytes
`3eb944bc1beb0b362791c63a10f329fc`, a zero byte, then
ASCII `implicit-ratio/v1/<p>/<scope>/<panel>/<trial>/<stream>`.
Use big-endian conversion and SplitMix64 with rejection.
Scope is `all` for target and rho and the torus subgroup
order for walk and random. Share the target and rho settings
across sizes and share each walk seed within its cell.
Use two disjoint panels of 16 targets, independently selected
from the full nonzero subgroup. Repeat once with the same
inputs as a replay. Do not count replay as a new sample.

The primary cell is subgroup order 42. For each comparator,
compute the median paired ratio of its two-call average to
the quartic two-call average. Require a ratio over 1.10 and
at least 12 wins among 16 targets, with no incomplete calls,
in each panel of both launches. An end-to-end goal pass
requires clearing the width-matched random IC control and
the fastest generic reference. Separately report whether the
quartic improves over the exact torus index and direct scan
on the same factor-base columns. Retain all runs, output
certificates, and non-timing counters.
