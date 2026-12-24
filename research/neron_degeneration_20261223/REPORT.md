# Degeneration to a nodal cubic through a Néron model

Status: Lean qualification, the final `59149c7913` release tests, and the same-head CLI replay pair pass.
Strict Clippy stops on 40 inherited findings with none in the new module. Every research statement is `[pcc:unverified]`. Public toy/synthetic instances only;
no production target, PCC claim, benchmark row, or sub-rho assertion is made.

## Exact global model and hypotheses

The positive control is

`E/Q: y^2 - y = x^3 - x^2`, `P~=(0,0)`, `r=5`, with source prime `p=5` and auxiliary prime `ell=11`.

Exact arithmetic gives `Delta=-11` and `c4=16`. Thus the model has good reduction at `5`. At `11`, the
discriminant has valuation one and `c4` is a unit, so the minimal model has multiplicative type `I_1`. The
original good fibre is retained; nodal reduction occurs only at the distinct auxiliary prime.

The global multiples are exactly

| `d` | `[d]P~` | source point | node-centred slope `t` | torus image |
| ---: | --- | --- | ---: | ---: |
| 0 | `O` | `O` | infinity | 1 |
| 1 | `(0,0)` | `(0,0)` | 9 | 3 |
| 2 | `(1,1)` | `(1,1)` | 7 | 9 |
| 3 | `(1,0)` | `(1,0)` | 4 | 5 |
| 4 | `(0,1)` | `(0,1)` | 2 | 4 |

The source has exactly these five points. Since `5P~=O` and `P~ != O`, the global generator and its source and
auxiliary images have exact order five. The source and auxiliary reduction maps are homomorphisms on the entire
global subgroup.

## Nodal cubic and exact forward/inverse maps

At `11`, the unique node is `N=(8,6)`. Put `X=x-8`, `Y=y-6`. The translated equation is

`Y^2 - X^3 - 23X^2 - 176X + 11Y - 418 = 0`.

Its quadratic tangent cone at the node is `Y^2-23X^2`, with distinct rational slopes `s1=1` and `s2=10` modulo
11; this certifies split nodal reduction. For a smooth affine point, let `t=Y/X`; for the identity, use `u=1`.
The forward torus coordinate is

`u = (t-s1)/(t-s2) = (t-1)/(t-10)`.

The inverse/return parametrization is

`t = (s1-u*s2)/(1-u) = (1-10u)/(1-u)`, `X=t^2-23`, `Y=tX`,

with `u=1` mapped to `O`. All torus values and coordinates are in `F_11`. In particular, `u(P~ mod 11)=3`,
`3^5=1`, and `3 != 1`, so the subgroup-preserving map is exactly

`Phi([d]P) = 3^d` in `F_11^*`, for every `d mod 5`.

The destination torus has order `10`, so `r=5` divides `ell-1` as required. The inverse formula is the dual
certificate used here. Degeneration is not an elliptic-curve isogeny, and no Velu-style dual is claimed.

## Coordinate-only target transfer and return

For each evaluator-held `d=1,2,3,4`, the evaluator constructs `Q=[d]P` but supplies only its source coordinates.
The transport scans the public section reductions, selects the unique matching global section, discards its
index, and emits only `u(Q)`. The destination receives `(3,u(Q),5,11)` and returns a candidate scalar after a
bounded finite-field logarithm and power replay. The return map independently computes `[d]P` on the source
curve and requires equality with `Q`.

This certifies coordinate-only target transfer and exact recovery on the frozen five-element subgroup. It does
not establish a complexity improvement `[pcc:unverified]`: the section scan already enumerates the subgroup, and destination
solving is ordinary finite-field DLP. Neither is omitted from the accounting or promoted to a new attack.

## Certificates

The Rust module `suite/src/cryptanalysis/neron_degeneration.rs` implements:

- exact rational and finite generalized-Weierstrass addition, negation, scalar multiplication and invariants;
- complete source point counts and exact global/source/special order and reduction certificates;
- node and tangent-cone certification, smooth-input rejection, forward and inverse torus parametrization;
- all 25 ordered-pair nodal chord/tangent-versus-torus homomorphism checks and five inverse round trips;
- four coordinate-only recoveries, destination power replay and independent source scalar replay;
- malformed-coordinate, wrong-torus-target, zero-torus-value and singular-node negative controls;
- exact point-count, primality and generator-order checks on the two obstruction fixtures.

The first executable version failed five dependent tests because its tangent cone omitted the node-abscissa
term. The corrected coefficient is `-3h-a2`; the subsequent core build passed 6/6 focused release tests. The
failed implementation result is retained in `docs/session-logs/2026-12-23.md` and is not a mathematical null.

`NodalCertificates.lean` proves `[pcc:unverified]` the four source images, the finite homomorphism table, exact order, the generic
inverse-slope identity away from `u=1`, and every subgroup round trip. Its `#print axioms` receipt contains only
`propext`, `Classical.choice`, and `Quot.sound`, with no `sorryAx`, custom axiom, or native evaluation. A
standalone olean build followed by `leanchecker NodalCertificates` exited 0. Global
rational point arithmetic and Mazur's theorem are not formalized in this module; the former is checked by exact
Rust arithmetic and the latter remains an external theorem citation.

## Charged work

The deterministic JSON certificate separates model construction, transport, destination solving and return.
Field multiplications/inversions, group operations, torus multiplications and equality/certificate checks are
reported in their actual phase. Model setup is included in `cold_total`. One `certificate_check` is the charged
high-level unit for each exact invariant, on-curve, node, tangent or divisibility test; it includes any raw
arithmetic inside that test and is not converted into a field operation or timing estimate.

| Phase | Rational group | Finite group | Field mul. | Field inv. | Torus mul. | Equality | Certificate checks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Model construction | 42 | 65 | 321 | 43 | 0 | 69 | 4,713 |
| Transport | 0 | 25 | 197 | 68 | 25 | 50 | 29 |
| Destination solving | 0 | 0 | 20 | 0 | 20 | 18 | 0 |
| Return | 0 | 9 | 57 | 5 | 0 | 4 | 0 |
| **Cold total** | **42** | **99** | **595** | **116** | **45** | **141** | **4,742** |

The four target transports perform16 equality checks in total. Destination solving performs20 torus
multiplications and18 equality checks including power replay; return performs9 finite group operations and4
source equality checks. These are the exact deterministic ledgers in `CERTIFICATE.json`.

No wall time is reported as a benchmark. A missing timing or operation category is not interpreted as zero.

## Bounded obstruction for the tested rational-section family

The additional exact source controls are `E/F_7:y^2=x^3+3`, `r=13`, `P=(1,2)`, and
`E/F_67:y^2=x^3+3x+5`, `r=53`, `P=(1,3)`. Their point counts and generator orders are checked directly.

A Néron-induced route of the form used above requires a global elliptic curve over `Q` with a rational cyclic
torsion subgroup of order `r` whose sections reduce compatibly at both primes. Mazur's rational torsion
classification permits cyclic orders `1..10` and `12`, and excludes `13` and `53`. Therefore no compatible
global rational-`r`-torsion model exists for these two controls `[pcc:unverified]`.

This obstruction is exact for that global rational-section family. It does not exclude number-field or
function-field sections, non-Weierstrass global constructions, nonsplit tori, `I_n` component maps, or abstract
homomorphisms not induced by compatible global geometry.

## Qualification and reproducibility

Frozen files and hashes:

- `INPUTS.json`: `e8f1037d66bcc316fd25704b036ccbcd4b929572d727324133807b51ab686687`.
- `SEEDS.json`: `523ca54cb287f69303a4d0cb313ce434b0403f951a4a52305db54f2ad6e2fa6a`.
- `PROTOCOL.md`: `3f681dbaca8142d9e4f0a6ba8a4127c4b391f127627a6ef540006ea45dd5d9f7` (only prose-lint tags
  changed after the initial freeze; no mathematical input or decision rule changed).
- Source commit: `59149c7913bb2231b85cce4e87f8fb53d0543919`.

Commands:

```sh
cd suite
cargo test --release --lib neron_degeneration
cargo clippy --release --lib --bin ca-icx --test icx -- -D warnings
cargo run --release --example neron_degeneration
cd /home/adamburan/work/crypto-lean
lake env lean /home/adamburan/work/wt-neron-degeneration-20261223/research/neron_degeneration_20261223/NodalCertificates.lean
```

At `59149c7913`, `cargo test --release --lib neron_degeneration` passed 6/6 tests on Rust 1.99.1. Git checkpoint
`20261223T070809Z-59149c7913bb` admitted the run. `tools/prepush_research_gate.py --base origin/main` returned
`STATUS: OK` with zero touched/unverified claims. `pcc ledger verify` remains blocked by the inherited keyring
parity difference. Final strict Clippy stops on 40 inherited findings and has no finding in the new module.
The final same-head CLI pair `CERTIFICATE.json` and `CERTIFICATE.replay.json` is byte-identical with SHA-256
`fa3b1bede3b36150a4d4fbd6c2f5c94db750849609b33ac450b8520c04f75547`; the corrected-head executable SHA-256 is
`47918d187fe3e2e2064159db3bab1058803d233d7fa7466fef36baba9275339d`. The earlier-head identical payload is
preserved as `CERTIFICATE-8a2456c713.json`.

The full-crate format check is red on inherited files; touched Rust files pass `rustfmt --check`. Current GitHub
checks did not start because of the repository Actions budget, as confirmed by their annotations. `docs/ACTIVE.md`
is reserved by T-948 and is untouched; PR #3415 and the session log carry that blocker.

## Sources checked and graph disposition

- `crypto-autoresearcher:knowledge/literature/KN-LIT-7627.md`, Bosch–Lutkebohmert–Raynaud, *Néron Models*.
- `crypto-autoresearcher:knowledge/techniques/KN-TECH-6a2ef9.md` and `KN-TECH-6ead00.md`.
- `crypto-autoresearcher:knowledge/leads/ecdlp/transfer/LEAD-TRF-padic-canonical-section.yaml` and
  `crypto-autoresearcher:knowledge/leads/ecdlp/exotic/LEAD-EXO-padic-jet-canonical-lift.yaml`.
- `cryptanalysis:docs/ecdlp-surfaces/LEAD-neron-tate-modular-residues-20261216.md`,
  `research/prime_lifting_e2e_20261220/REPORT.md`, and `docs/session-logs/2026-12-22.md`.
- Mazur, *Rational isogenies of prime degree*, Inventiones 45 (1978), rational torsion classification.

The atlas wrapper lacks its `orchestration` dependency and research-kb has no executable; primary rows were read
directly and no novelty claim rests on a failed query. Existing lead-atlas and result graphs were checked for a
nodal/Néron transfer row. No canonical graph is changed: this is a new exact toy certificate with an explicit
bounded scope, not a verified improvement `[pcc:unverified]` or a change to an existing disposition. The source-linked schematic
is `REPORT.svg`, and `REPORT.pdf` contains this report and the visual.

## Remaining gaps

The positive construction is specific to rational order-five torsion. A scalable route needs compatible global
sections beyond the Mazur range, a coordinate-only section selector below linear subgroup enumeration, and a
destination mechanism other than ordinary exhaustive finite-field DLP. Nonsplit tori and nontrivial `I_n` components remain
unimplemented. The next admitted escalation is a coordinate-only construction with exact recovery and derived
total `o(sqrt(r))`, followed by a separate same-target Pollard-rho protocol; the present certificate does not
meet that gate.
