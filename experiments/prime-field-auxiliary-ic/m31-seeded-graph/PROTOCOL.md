# Cold M31 seeded graph relation screen

Test a target-independent factor base that groups points by known generator
shifts. For each group take an x-lifted point P with unknown scalar, then add
R_j = [2^(j-1)]G − P. The solver checks and inserts P + R_j =
[2^(j-1)]G as b=0 relations before collecting target-dependent rows. All
seed rows are retained in the final certificate. Construction uses public G
and factor-base points only, never the target scalar.

Use the five frozen public Q coordinates in
`../m31-integrated-local-screen/fresh-public.json`. For each target take
three seeds from the first eight SHA-256 bytes of
`m31-seeded-graph/v1:<target>:<replicate>`. Compare six fresh-process arms:
interval B384 m2 with 22-bit bitmap; grouped B384 m2 at group sizes 16, 64,
384 with the same bitmap; archived C++ rho; and the archived batched BSGS
source from `../m31-knownlog-mitm/bsgs.rs`. Use 64 walk lanes, chunk 64,
four-million-query and five-second online caps. Shuffle blocks with
`random.Random(312829)` and rotate arm order by `(target+replicate) mod 6`.
Compile once before the timing panel.

Wall and child CPU clocks begin before each launch and end after exit, JSON
parse and independent Python generator multiplication. Rho input-file
construction is charged. The IC clock includes basis construction, pair
index, checked seed rows, relation collection, elimination and complete
certificate replay. BSGS charges its complete baby/giant table construction
and final scalar verification. Compilation and frozen fixture loading are
outside the clocks. Cap each arm at 12 seconds. Keep failures, timeouts and
incomplete outcomes without retry or replacement. Host scheduling and OS
caches are uncontrolled.

For each grouped arm independently replay every seed row in Python affine
arithmetic, and check its final scalar. Report pair-key counts, seed and
collected relation counts, queries, phase timings, all arm medians, paired
ratios and per-target variation. A substantial local result requires all
15 blocks verified, grouped384/interval CPU and wall ratios at most 0.667
with at least 12/15 wins, and matched rho/grouped384 and BSGS/grouped384
ratios at least 1.20 on both clocks with at least 12/15 wins. If these gates
pass, repeat on fresh seeds and prove the seed-row algebra in Lean before a
broader claim. The strong BSGS control is necessary because generator shifts
can turn a structured basis into a classical meet-in-the-middle variant.
