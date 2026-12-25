# Exact eight-torsion Elligator image control

The [frozen protocol](TORSION_IMAGE_PROTOCOL.md), original arithmetic
module, Rust enumerator, and exact command amendment were pushed at
`f1cf52f664` before execution. The Git checkpoint gate passed and pushed
snapshot `20261225T164618Z-f1cf52f66453` before the run. The release
example build passed; all six targeted `klepto_asa` release tests passed
`6/6` `[pcc:unverified]`.

The exact example command exited zero and printed:

```json
{"count":3,"in_image":[false,false,true,false,true,false,true,false],"schema":"klepto-elligator-torsion-image-v1"}
```

The SHA-256 of that line including its newline is
`abc71ec4f5a295292cd0063ef739fdeb4e392d52f5cef7186248b51c55076dc4`.
Relative to the module's deterministic order-eight generator, precisely
indices `2,4,6` map back to canonical Elligator representatives; the image
contains three of the eight torsion points. The enumeration is exhaustive
for this finite subgroup and checks direct/inverse round-trip on every
accepted point. It is still one self-authored Rust backend, not a global
map certificate or independent PCC verification `[pcc:unverified]`.

With `R=2^254-9`, the integrated arm's `e=0` rejection removes these three
image points. **Conditional** on ideal uniform scalar/torsion draws and the
global Elligator inverse bijection argued in `FULLGROUP_RESULT.md`, the
accepted representative law is uniform on `R-3` values, two-bit padding
has support size `4(R-3)=2^256-48`, and its exact total variation distance
from a uniform 256-bit auxiliary field is `48/2^256`. The ideal full-group
point acceptance probability becomes `(R-3)/(8l)` for the integrated
nonzero-`e` sampler. These are output-support identities, not a real RNG,
timing, DH secrecy, signature-selection, or SETUP finding
`[pcc:unverified]`.

FactorDB was checked before and after the run. Between
2026-12-25T16:46:59Z and 2026-12-25T16:47:00Z it again returned `P` for
Curve25519 field modulus
[fid 1100000000294462680](https://factordb.com/index.php?id=1100000000294462680)
and subgroup order
[fid 1100000001059905418](https://factordb.com/index.php?id=1100000001059905418).
