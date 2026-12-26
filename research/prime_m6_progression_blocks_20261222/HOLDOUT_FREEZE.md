# Final holdout output freeze before controls

The untouched final holdout ran after the committed development decision. Its raw candidate output is `candidate-holdout.json`, SHA-256 `643217acdc806b2d81d3dc0ba13546f9b73e1ffd9107469cb9ad4535a5ebd214`; the source SHA-256 is `2243c035e9011fe4e2a94e757086d3e976844176d0babef929843d57c5835129`, and the pre-probe selection SHA-256 is `a4c836b97c3f82fa51d186730fd15f134adb9bd5df2914b54767252cf6245cfc`. Controls and independent audit have not run as of this freeze. [pcc:unverified]

The frozen `p=768013, r=769007, L=5, N=15` arm yielded `T=130`, exact `S=700`, one hit among 1,024 natural-target probes, and an optimistic one-hit proxy of 1,954,326 counted Fp primitives. The paired random known-log arm yielded `T=680`, `S=38036`, 45 hits, and 166,892 Fp primitives. The one block hit is target 2, mask index 145, candidate logarithm 179992, whose point equality the producer checked. These are toy-only component observations, not an ECDLP speed claim. [pcc:unverified]

No source, arm, target, mask or output can be revised after this freeze without a dated invalid/correction record. Next: cold same-Q BSGS and negation-aware rho on all 16 targets, then an independent replay that recomputes group points and probe hits without importing the producer arithmetic. [pcc:unverified]
