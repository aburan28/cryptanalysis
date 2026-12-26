# Short known-log Abel orbits provide few degree-one atoms on toy curves

The frozen [protocol](known_log_abel_orbit_protocol.md) inventories the first
`p` positive scalar multiples of every affine rational point on the retained
genus-two quintic. The [raw rows](known_log_abel_orbit.json) include every
starting point and first scalar of each unique affine Abel hit. A second run
of the frozen script compared byte-for-byte with the committed JSON.

| `p` | `#J` | affine Abel points | group additions | max unique affine hits | max distinct `x` | max distinct-`x` four-words | generators with four distinct `x` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 11 | 233 | 18 | 198 | 2 | 2 | 0 | 0 |
| 31 | 1,253 | 38 | 1,178 | 4 | 4 | 1 | 2 |
| 53 | 2,719 | 50 | 2,650 | 3 | 3 | 0 | 0 |
| 61 | 4,166 | 67 | 4,087 | 3 | 3 | 0 | 0 |

The registered finite survival criterion required one generator in each of
the two larger fields to yield four different abscissae and at least `#J/10`
four-words. Both fields fail at the first condition. The single four-word
available for each of two starts at `p=31` is only a potential source tuple;
the control does not assert it is a relation for a requested target.

This restricts the direct short additive-orbit realization of the abstract
known-log group progression in PR #3198. It does not bound arbitrary orbit
lengths, chosen sparse scalar labels, other curves, other genera, or target
inversion. The earlier [fiber-sourcing note](known_log_fiber_sourcing_limit.md)
already proves a fixed-genus obstruction for consecutive doubling and gives
a uniform-scalar density bound. This census adds a finite additive-prefix
control, not an asymptotic lower bound. In particular, no `p^{o(1)}` DLP
algorithm or end-to-end exponent improvement has been established.
[pcc:unverified]
