# Exact two-arm ECC2K-130 SAT control

The [protocol](PROTOCOL.md), [launch](LAUNCH.md), and three pre-outcome
[amendments](AMENDMENT-01.md) ([02](AMENDMENT-02.md),
[03](AMENDMENT-03.md)) define successive bounded controls. This is a
constructed-witness circuit check, not a natural relation-yield experiment.
The full five-arm source and controls were frozen at `457e2042b`; the
mixed-XOR remedy at `832dc0b5b`; the masked two-arm source at `65da47efa`;
the separately declared 4-GiB control at `450f64190`. No random seed or
ordinary target was used.

The native Rust circuit gives each allowed adjacent branch the exact field
equation `x*z=x²+1` and a Boolean selector. Five selected leaves feed four
binary S3 links. Any model is only a candidate until rational lifts,
cofactor projection, `P+Frob(P)`, direct five-point group addition, S6 and
the signed Frobenius row on **original** factor-log columns all replay.
The direct verifier control passed, including two transformed leaves and an
altered-target nonmatch.

| Frozen cell | Circuit variables / CNF clauses / XOR rows | Outcome | Whole test wall | Peak child RSS |
| --- | ---: | --- | ---: | ---: |
| Direct group/S6 verifier, 2 GiB | no SAT circuit | pass | 0.151 s | 10,008 KB |
| Full five-arm native XOR, 2 GiB | 478,130 / 1,365,555 / 10,218 | allocation failure before verdict | 9.463 s | 1,800,680 KB |
| Full five-arm mixed XOR, 2 GiB | 478,130 / 1,383,533 / 5,965 | allocation failure before verdict | 7.874 s | 1,776,768 KB |
| Masked two-arm native XOR, 2 GiB | 425,072 / 1,209,534 / 9,039 | allocation failure before verdict | 7.628 s | 1,782,208 KB |
| Same masked two-arm binary, 4 GiB | 425,072 / 1,209,534 / 9,039 | **fixed SAT witness and altered-target UNSAT passed** | 11.617 s | 2,470,128 KB |

The 4-GiB test's internal wall was 11.215 s, including 2.967 s circuit
construction; wrapper wall includes launch and exit. Its child user/system
times were 2.899/8.705 s. The native-XOR full-arm build before failure
took 4.108 s; mixed-XOR lowering moved 4,253 rows to 17,978 clauses and
build/lowering took 3.618 s. The masked 2-GiB build took 2.561 s. The
first, second and third SAT failures exited `-6` after attempting to allocate
12, 4,096 and 84,624 bytes, respectively; the process address-space cap was
2 GiB, while reported RSS excludes reserved address space. None is a solver
UNSAT result. The 4-GiB cell used the identical test binary as the masked
2-GiB cell, SHA-256
`d8f626812d59e98166f9ddc0e08687afcf67f59e04a7ed08feb3d97db250f05b`.

The five small committed `*.receipt.json` files record exact commands,
return codes, caps, full wall, child user/system and peak RSS. The raw
stdout/stderr streams remain under `.resume/union-sat-control/` locally;
artifact-store upload is unavailable in this environment. Their SHA-256s
for the passing 4-GiB cell are
`511ff4bb7be60d6330a0ca012b7b731169630ac21301947279403ce5c5459980`
(stdout) and
`9507e4da625f4422c0bcf096694477ffd4eaf7ec8a6e6642f4a48a33402fb115`
(stderr). Failure stdout SHA-256 was
`daf071121a9ffe32bbce44190e37a068c96d08bff63fd7b660dd95b77d786dca`
for all three cells; their stderr hashes, in order, were
`141af89a453690aa6eee6dce013eaf820500342ee9f4682fd305eb233850b693`,
`8b3bed6d6d8a2e1a50bcc8b679ea895b6ac60ed2662a89eff68ea2cf1a35d564`,
and `0d4c2e62ab5f50d05e785a9204419ce252056871724eb183cc035497b5309b0b`.
The passing direct-verifier stdout SHA-256 was
`d99a50e13a497d329921a9c71a938795d39062fc0930d73f23eab45187e2fbc6`.

Rust1.88 release test builds took 7m17s (initial full-arm), 7m38s
(mixed-XOR) and 7m36s (masked two-arm). These cold rebuilds are separate
setup costs, not included in the process walls. The host exposed five
x86-64 AMD EPYC 9V74 vCPUs under KVM, a four-CPU cgroup quota and 16 GiB
memory cgroup. No affinity or NUMA policy was set. The test process was
single-threaded except for runtime/compiler effects; the cap applied to the
test child, not the build.
The required release `ca-icx` build passed in 5m38s; a final 5m06s rebuild
after making test-inspection fields test-only and applying an equivalent
Clippy style fix also passed. Required whole-suite release Clippy still
fails on 167 existing diagnostics, none naming the changed modules after
the style fix. Touched-file rustfmt, diff, research and artifact policy
gates passed. [pcc:unverified]

The masked circuit searches only the family allowed by its mask. Because
summands can be permuted, slots 1 and 3 can represent any pattern with at
most two adjacent-image points, but the current test checks one constructed
pattern only. The full five-arm encoding has not completed even a planted
control within 2 GiB. No blinded ordinary-target query, relation yield,
independent rank, matched rho comparison, public-target descent, scalar or
`p^{o(1)}` oracle follows from this result. [pcc:unverified]

Next, freeze a coordinate-only blinded ordinary-target panel and a resumable
native Rust query runner for the masked family. Its budget must include
cold construction, solver timeouts, witness replay and storage. A separate
inverse-image arm would be needed to cover the remaining branch patterns;
its arithmetic and resource costs have not been established. If the masked
family cannot return ordinary-target relations within the frozen budget,
record that bounded negative and redirect decomposition design.
