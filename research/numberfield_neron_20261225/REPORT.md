# Order-13 Néron degeneration over a quadratic field

Status: an explicit map certificate has been constructed. Every mathematical and execution statement in this report is
`[pcc:unverified]`. This is a public deterministic toy construction; it makes no ECDLP speedup, benchmark, PCC-ledger,
or production-target claim.

## Literature and the frozen family

Mazur's rational torsion theorem obstructs the old rational-section approach at order 13. Kenku--Momose/Kamienny's
quadratic classification permits cyclic order 13 and excludes prime order 53 over every quadratic field. Najman's
explicit `X_1(13)` formulas give, for `s^2=t^6-2t^5+t^4-2t^3+6t^2-4t+1`,

`E_t: y^2+a*x*y+c*y=x^3+b*x^2`, with `P~=(0,0)` of order 13.

The protocol froze all reduced `t=m/n` with `|m|,n<=4`, split good-ordinary source primes through 97, and split nodal
`I_1` auxiliary primes through 199 before implementation outcomes. Selection is lexicographic. The first parameter,
`t=-4`, already qualifies, so the positive certificate is selected without inspecting later parameters. This proves
neither uniqueness nor optimality `[pcc:unverified]`.

## Exact global model

At `t=-4`, `s=sqrt(6641)` and `K=Q(s)`. The selected curve is

`E/K: y^2 + (21477/2 + 275/2*s)*x*y + (-1714124800 - 31180800*s)*y`
`     = x^3 + (1673950 + 30450*s)*x^2`,

with `P~=(0,0)`. Exact quadratic-field chord/tangent arithmetic certifies that `[1]P~,...,[12]P~` are nonidentity and
`[13]P~=O`. The invariants are

`Delta = -9873068673648836766180130283520000000000000`
`        -121153347330592378840626176000000000000000*s`,

`c4 = 250410059058151377/2 + 3072355237813575/2*s`.

The complete global section coordinates are retained in `CERTIFICATE.json`.

## Source and auxiliary prime ideals

The source prime is `mathfrak p=(31,s-10)`, with residue map `s |-> 10` and `10^2=6641 mod 31`. The source fibre is
good, complete enumeration gives `#E(F_31)=26`, and the trace is `31+1-26=6`, which is nonzero modulo 31. Thus the
source is ordinary. The 13 global sections have 13 distinct source images.

The distinct auxiliary prime is `mathfrak l=(131,s-22)`, with `22^2=6641 mod 131`. Exact reduction certifies
`Delta=0 mod mathfrak l`, `Delta!=0 mod mathfrak l^2`, and `c4!=0 mod mathfrak l`, hence the certified model has
multiplicative `I_1` reduction. Its unique node is `N=(106,32)` over `F_131`, and its tangent cone has distinct
rational slopes `s1=10` and `s2=47`. All 13 sections reduce to smooth points.

For `X=x-106`, `Y=y-32` and `t=Y/X`, the forward and inverse torus formulas are

`u=(t-10)/(t-47)`, `u(O)=1`, and `t=(10-47u)/(1-u)` for `u!=1`,

followed by the residual line-cubic intersection. Exact computation gives `u(P~ mod mathfrak l)=113`. Since
`113^13=1`, `113!=1`, and `13 | 131-1`, the subgroup-preserving map is

**`Phi([d]P)=113^d` in `F_131^*` for every `d mod 13`.** `[pcc:unverified]`

| `d` | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `113^d mod 131` | 1 | 113 | 62 | 63 | 45 | 107 | 39 | 84 | 60 | 99 | 52 | 112 | 80 |

The certificate checks all 169 global/source/special reduction pairs, all 169 nodal chord/tangent-versus-torus pairs,
and 13 inverse-parametrization round trips.

## Coordinate-only transfer and independent return

For each evaluator-held `d=1,...,12`, the evaluator constructs `Q=[d]P` but supplies only its source coordinates.
Transport scans the public unlabeled section-reduction table, requires a unique match, discards the section index,
and emits only `u(Q)`. Destination receives `(113,u(Q),13,131)`, performs an ordinary bounded exhaustive finite-field
DLP with power replay, and returns a candidate scalar. Return independently computes `[d]P` on the source and checks
coordinate equality with `Q`. All 12 recoveries pass.

This is an explicit Néron-induced map and coordinate-only replay, not merely literature torsion existence. The linear
section scan and ordinary destination DLP remain fully charged. No sublinear selector or charged destination gain is
present, so no performance or sub-rho claim follows.

## Negative controls

The executable rejects a source point outside the global section images, a duplicate/wrong section lift, a non-split
prime, a wrong torus target, a singular node input, a nonsplit nodal fibre, a cuspidal fibre, and a wrong return
scalar. The non-split control is `p=3`, where `6641=2 mod 3` is a nonresidue.

The non-torsion control is `E/Q(sqrt(2)):y^2=x^3+x+1`, `R=(0,1)`. At the certified good split reductions
`p=7` and `p=17`, its reduction orders are respectively 5 and 18. Suppose `R` had finite order `N`. The kernels of
good reduction at these unramified odd primes are pro-`p`, so the first reduction gives `N=5*7^a` and the second gives
`N=18*17^b` for some nonnegative integers `a,b`. The first expression is odd and the second is even, so a nonidentity
`R` cannot satisfy both. Since `R != O`, this fixture has infinite order. The argument uses these two particular
reduction orders together with their reduction kernels. The malformed and wrong-section controls are separate.

## Charged work

The four exclusive ledgers include deterministic candidate selection, global arithmetic, all source enumeration,
node/tangent certificates, section comparisons, torus homomorphism/inverse work, controls, destination DLP and source
return. Search/root/Hensel work is included in model construction. Setup is included in the cold total; no omitted
phase is treated as free.

The actual deterministic ledgers are below. `KGrp/KMul/KInv` are quadratic-field group operations,
multiplications and inversions; `FGrp` is finite-group operations; `RMul/RInv` are residue-field operations; `TMul`
is torus multiplication; `Eq/Cert` are equality and certificate checks. The search row is a breakdown already included
in model construction, not an additional term.

| Phase | KGrp | KMul | KInv | FGrp | RMul | RInv | TMul | Eq | Cert |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Search breakdown (included below) | 19 | 605 | 15 | 0 | 1,262,813 | 1,360 | 0 | 14 | 118,281 |
| Model construction | 208 | 6,010 | 162 | 363 | 1,561,896 | 3,071 | 0 | 396 | 136,967 |
| Transport | 0 | 0 | 0 | 171 | 11,715 | 481 | 182 | 376 | 223 |
| Destination solving | 0 | 0 | 0 | 0 | 125 | 0 | 78 | 102 | 0 |
| Return | 0 | 0 | 0 | 47 | 1,428 | 35 | 0 | 12 | 0 |
| **Cold total** | **208** | **6,010** | **162** | **581** | **1,575,164** | **3,587** | **260** | **886** | **137,190** |

The 12 target transports perform 144 coordinate equality checks. Destination performs 78 enumerated torus
multiplications and 125 residue multiplications including power replay. Counts are deterministic operation
diagnostics, not timings. `[pcc:unverified]`

## Qualification and reproducibility

At code commit `4e0a8492bb4262495d115fba93dc0c32b778e5f7`, Rust 1.101.0,
`cargo test --release --lib numberfield_neron` passed 4/4 tests, and the unchanged rational
`cargo test --release --lib neron_degeneration` passed 8/8. Two complete release invocations produced
byte-identical 25,750-byte JSON files with SHA-256
`b5f61ca36127975a947889bcffb10e8697e9a0f192fbb0cb8ea8c0008f26bee9`. Frozen input hashes are
`f74ed7109825f7948df899212c4b067593a9eb457ff81df401c6def957a691ba` (`INPUTS.json`),
`b6d6301afc5672c04d007e78e4b284927e15d5488edffe6e54ac5de95b617fcc` (`SEEDS.json`), and
`4b158d7cf531f279e7c1f26ff4db58d7575969a62fbba01f858a23d62526541b` (`PROTOCOL.md`). The supported Git checkpoint
before this run was `20261225T180239Z-4e0a8492bb42` `[pcc:unverified]`.

`tools/prepush_research_gate.py` returns `STATUS: OK` against both the parent branch and `origin/main`, with zero
claims touched. Strict `cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings` stops on 42 inherited
findings and has no finding in `numberfield_neron.rs`; the touched Rust files pass `rustfmt`. PCC ledger verification
stops on the inherited `pcc/keyring.json` parity difference. `benchrec.py gate` stops on the pre-existing
`20261104T0352Z-descent-walks-k0n53.json` integrity-exclusion finding; this change
adds no benchmark. Current GitHub jobs did not start because of the repository Actions budget, as stated in their
annotations. Exact commands, the resolved rustup-shim failure, and executable hashes are in `BUILD-RECEIPT.md` `[pcc:unverified]`.

## Lean proof map

`NumberfieldCertificates.lean` uses Lean 4.35.0 and crypto-lean revision
`cc9cb0eac8164967dc12990d29cf51578a02e7ff`.

| Result | Lean declaration | Scope/status |
| --- | --- | --- |
| Split residue roots | `NumberfieldNeron.split_roots` | proved |
| Complete 13-element image homomorphism table | `NumberfieldNeron.homomorphism` | all 169 pairs proved |
| Exact image order | `NumberfieldNeron.exact_order`, `generator_order` | proved |
| Generic inverse slope identity | `NumberfieldNeron.inverse_roundtrip` | proved for `u!=1` |
| Every subgroup inverse round trip | `NumberfieldNeron.subgroup_roundtrips` | proved |

`#print axioms` reports only `propext`, `Classical.choice`, and `Quot.sound`; standalone `leanchecker` exits 0. Global
quadratic point arithmetic, exact global order, discriminant valuation, source point enumeration, and node discovery
remain certified by Rust rather than formalized in Lean. This is a partial proof map for the complete certificate.

## Sources checked and graph disposition

- [Kamienny--Najman, *Torsion groups of elliptic curves over quadratic fields*](https://arxiv.org/html/1103.5906v5),
  Theorems 1 and 3 and the explicit quadratic order-13 example.
- [Najman, *Tamagawa Numbers of elliptic curves with C_13 torsion over quadratic fields*](https://arxiv.org/html/1605.05512v2),
  equations (1)--(3), Lemma 2.4 and Theorem 4.1.
- [Kamienny--Newman, *Points of Order 13 on Elliptic Curves*](https://arxiv.org/html/1608.08672v3).
- `crypto-autoresearcher:knowledge/literature/KN-LIT-7627.md`, Bosch--Lutkebohmert--Raynaud, *Néron Models*.
- `cryptanalysis:research/neron_degeneration_20261223/{PROTOCOL.md,REPORT.md}` and source at `8e73e2859b`.

The research-kb wrapper has no executable/catalog. The atlas invocation reaches
`tools/build_frontier_map.py` but fails on missing `orchestration`; primary rows were read directly. No novelty or
absence claim rests on these failures. The canonical rational Néron graph/report remains unchanged. This PR adds a new
order-13 certificate and its own `REPORT.svg`; it does not alter an existing disposition or baseline graph `[pcc:unverified]`.

## Remaining gaps

The positive certificate covers one frozen toy model. A scalable route still needs a coordinate-only section selector
below linear subgroup enumeration and a destination mechanism with a separately charged gain. Higher `I_n` component
maps, nonsplit tori and degree-one residue arithmetic beyond split rational primes are outside this implementation.
The order-53 quadratic case is exactly excluded by the quadratic torsion classification; no higher-degree 53-torsion
search is claimed.
