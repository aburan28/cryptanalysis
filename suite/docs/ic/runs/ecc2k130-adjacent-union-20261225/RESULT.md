# Exact ECC2K-130 adjacent-Frobenius union census

The prospective [protocol](PROTOCOL.md) and pre-outcome
[launch amendment](AMENDMENT-01.md) were committed before the run. The
source baseline was `fcd89c51b`; the candidate implementation was frozen
at `d5e876ef0`, with the launch amendment at `556357f3f`. There were no
random seeds or target queries. The input was every one of the 37
hash-bound projected normal-weight-at-most-five shards from the preceding
[census](../ecc2k130-weight5-census-20261225/README.md), totaling
133,689,610 bytes. Every input SHA-256 and record index/footer was checked.

## Mathematical control

For `P=(x,y)` on `y²+xy=x³+1`, `Frob(P)=(x²,y²)`. If `x≠0,1`, the addition
slope simplifies to `y/x+x+1+1/x`; using `y²+xy=x³+1` gives
`x(P+Frob(P))=x+1/x`. At `x=1`, direct doubling gives the same abscissa;
`x=0` is excluded. The baseline projected base has no abscissa in `F₂`, so
all of its points use the nonexceptional formula. In the prime subgroup,
`P+Frob(P)=[1+lambda]P`. The exact-field Rust release control passed on
the published generator and target, projected weight-two rational lifts,
and the `x=0,1` edge cases (0.02 s test execution). The census also replayed
12 spaced points by exact group addition and the scalar coefficient.

Since `1+lambda` is nonzero modulo the prime subgroup order, this map is
injective on subgroup points. It preserves Frobenius orbits. Thus each
transformed source orbit has one transformed orbit; the run independently
checked this, along with the absence of transformed `F₂` keys. A transformed
key landing back in the original base would have given an exactly replayed
relation row between the two signed orbit columns.

## Complete outcome and costs

| Measure | Result |
| --- | ---: |
| Candidate x-orbits traversed | 2,364,078 |
| Original projected orbits | 1,181,807 |
| Transformed input / distinct orbits | 1,181,807 / 1,181,807 |
| Transformed-orbit collisions | 0 |
| Intersection with original base | **0** |
| Union orbits / signed points | **2,363,614 / 619,266,868** |
| Independent factor-log columns | 1,181,807 |
| Exact group spot checks | 12 passed |
| Full run wall / child user / child system | 450.555 / 448.384 / 1.554 s |
| Peak child RSS / address-space cap | 280,488 KB / 2 GiB |

The native process reported 450.141 s internal wall, excluding process
launch and wrapper close; the wrapper's 450.555 s is the complete invocation.
The output [result.json](result.json) has SHA-256
`239ca682f87ddc3823c156463361e113aaae67f9dc855d14087f0e69c21db28d`;
the [receipt](attempt-02.receipt.json) has SHA-256
`3608b607b09a8bc579ae3ff069de2b2809a76329a6ae1601bff29cf0f3913c58`.
The 37 native progress lines remain at
`.resume/adjacent-union/attempt-02.stderr.txt` (SHA-256
`0454888a8c68e9910b24f1b23408287e17f7853d9856f43830d3ddc3a7c382a6`).
The first launch's `/usr/bin/time` failure is separately retained in
`.resume/adjacent-union/stderr.txt` (SHA-256
`5fdf03370ed63b1b2dedd0118d4951d5f133b8c2c8d7070fb8769d90bf137a26`);
it started no census work. The Rust1.88 release control build took 6m59s;
the example release build took another 5m09s. A mistaken initial `--exact`
test filter executed zero tests; the corrected exact-law test passed. Build
and failed-launch costs are outside the 450.555 s successful invocation.

The host exposed five x86-64 vCPUs of an AMD EPYC 9V74 under KVM, Linux
6.18.64, a four-CPU cgroup quota, and 16 GiB memory cgroup. No affinity or
NUMA policy was set. Physical memory technology was not exposed. The run was
one sequential Rust process. RSS is the kernel peak child measure.

The exact uniform-subgroup *average ordered five-tuple count* for the union
is `619266868^5/N ≈ 133819.618`, compared with `4181.863` for the original
base. This 32-fold arithmetic increase is **not** a measured target hit
probability or a faster oracle: no decomposition query was run. The complete
intersection was empty, so there are zero direct overlap relation rows.
No ordinary-target relation, independent rank, matched rho comparison,
target descent, scalar, or `p^{o(1)}` breakthrough follows. [pcc:unverified]

## Decision

The adjacent-Frobenius image is an exact, succinct second base arm using the
same log columns. It merits an exact two-arm decomposition circuit/control,
then a separately frozen blinded ordinary-target yield gate with cold setup,
query and verification costs. If the extra arm makes search more expensive
than its coverage gain, reject it as a relation oracle despite the larger
base. The zero-overlap result closes only the direct-collision relation
avenue for this fixed source. [pcc:unverified]
