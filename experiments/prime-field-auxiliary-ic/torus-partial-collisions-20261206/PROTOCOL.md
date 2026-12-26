# Table-free recovery by orbit-normalized partial collisions

Use two previously checked prime-order toy subgroups with coefficient
a = 0 and checked order-three action. Retain the same public generators
and curve parameters as the folded-index study.

| Field | b | Group order | Subgroup order | Generator | Split-torus orders |
| ---: | ---: | ---: | ---: | --- | --- |
| 8191 | 7 | 8011 | 8011 | (1, 256) | 21, 42 |
| 131071 | 5 | 130719 | 43573 | (107624, 23942) | 30, 102 |

Compare partial collection and exact folded pair lookup on the same
torus columns. Repeat both methods on the same seeded, width-matched
orbit-closed random base. The generic controls are negation-map rho,
ordinary BSGS and the orbit BSGS from the folded-index study.

In the partial collector, the lanes cover the anchor orbits with
fixed signed columns. They subtract those anchors from a shared
randomized public initial point and then take independent jumps.
The jump set contains the signed rotations of one public coefficient
combination with a nonzero target coefficient and of the generator.
A match at a normalized residual yields a checked signed two-column
row. Track identical-anchor hits separately and discard them. A
shared residual dictionary is capped at 2,048 keys. Drop new keys
above the cap while continuing to probe retained entries. Use one
lane per orbit and at most 8,192 processed queries in both IC methods.
The indexed control uses the existing six-jump sampler and a pair
budget of 262,144.

Charge action validation, base construction, preparation, search,
replay and final scalar multiplication in each cold call. Give C
references at most 1,000,000 operations on one thread. The Rust
orbit BSGS uses its fixed giant-step covering bound. The harness
generates the public points outside the timed call. Run two calls
per arm, using rotated order and a reversed repeat. Count retained
partial rows, useful collisions, identical-anchor hits, discarded
keys and assembled rows separately from timings.

Study ID `partial-collisions/v1` uses the master seed
`7235cd590eeaf1a508976a4c51e4be91` as bytes. Derive each seed from
the first eight bytes of SHA-256 over the master, a zero byte, and
ASCII `partial-collisions/v1/<p>/<scope>/<panel>/<trial>/<stream>`.
Interpret these bytes as big-endian. Use scope `all` for target and
rho and the numeric torus order for walk and random. Draw with
SplitMix64 and rejection, share targets across sizes, and pass
matched walk seeds and random bases to the respective arms. A
zero C rho seed is mapped to one. The two panels each contain 16
distinct nonzero toy targets. Repeat once with the same inputs to
check public inputs, certificates and counters byte for byte.

The primary cell is p = 8191 and torus order 42. For each comparison
take the median ratio of comparator time to partial-torus time,
using paired two-call means. Require all calls to complete, the
median ratio to exceed 1.10, and at least 12 wins among 16 targets
in each panel in both launches. The broader crossover requires
passing against the matched random partial control and the fastest
generic control. Report the other cells descriptively and retain
all incomplete outcomes.
