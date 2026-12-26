# Cold M31 m2 x-bitmap width screen

Use the five frozen public targets in
`../m31-integrated-local-screen/fresh-public.json`,
with three fresh seeds per target derived from the first eight SHA-256 bytes
of `m31-m2-bitmap22/v1:<target>:<replicate>`. Compare 20- and 22-bit x
bitmaps at B384, m2, interval basis, 64 walk lanes and chunk 64. Include the
archived C++ rho on the same public Q and numeric seed. Randomize block order
with `random.Random(312028)` and rotate the three arm labels by
`(target+replicate) mod 3`. Compile once before timing.

Each fresh-process clock starts before launch and ends after process exit,
JSON parsing and independent generator multiplication. Rho input-file
construction is charged. IC setup includes basis generation, pair-index
construction, relation collection, elimination and certificate replay.
Compilation and frozen fixture loading are excluded. Limit each arm to 12 s;
keep failures and timeouts without replacement. OS caches and host load are
uncontrolled. Record source and binary hashes, raw stdout digest, signed
pair counts, query and relation counts, wall and child CPU time.

Require the same basis list, complete certificate, answer and work counts
within each 20/22 pair. The 22-bit candidate is selected only if all 15
matched pairs verify, it wins at least 12/15 wall and CPU pairs, and median
paired 20/22 ratios reach 1.15 on both clocks. Report the matched rho
distance. This is a local screen, not a general performance claim.
