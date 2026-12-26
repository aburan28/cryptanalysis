# A2 / G2.3 — pricing the μ_B construction: closed negative

Closes G2.3 with arithmetic (`g2_build_cost.py`), on top of the certified budget
(2^64.92 group ops = 73,435.3 core-years, `run-rho5` C2).

| instance | B = p^{1/3} | build field ops (random search) | over budget | CM expected successes |
|---|---:|---:|---:|---:|
| ECCp-131 | 1.40e13 | 1.01e23 | **2891x** | 0.535 |
| 256-bit | 4.87e25 | 8.99e46 | **2.6e25x** | ~0 |

Build cost equals the budget at **p ≈ 111 bits** — i.e. the construction alone,
before any tower work, consumes the entire rho-parity budget at 111 bits and
exceeds it by three orders of magnitude at 131.

The ENC-0.2 tower is measured at **29–94x rho at w=0**; the build cost is charged
on top of that. So the construction, not the tower, is what kills A2.

## The one opening

At 131 bits the CM route has expected successes ≈ 0.535 — about a coin flip that
some candidate t ≡ p+1 (mod B) has 4p − t² = D f² with D ≤ 10^6. At 256 bits that
probability per candidate is 1.5e-33 against 2e17 candidates, i.e. hopeless.

**So A2 is closed negative for 256-bit sizes, and conditionally open at 131 bits
via CM.** If a small-D curve exists there, the build is affordable and the tower
cost (29–94x rho at w=0) becomes the binding constraint again.

## Caveats

- SEA cost per curve order is modelled as p^{1/4} field ops (heuristic, not
  measured). A slower or faster model scales the build cost linearly.
- The CM probability treats squarefree parts as uniform, which is crude; it gives
  the order of magnitude, not an exact rate.
- No measurement was run: this is desk arithmetic on cited numbers.
