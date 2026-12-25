# Exact bounds for grouped pair exclusions

[Read the report](report.md) · [PDF](report.pdf) · [Lean](MultiPair.lean) · [PR #2931](https://github.com/isogeny-labs/cryptanalysis/pull/2931)

![Cover construction](cover.svg)

**Outcome.** The [preregistered](PROTOCOL.md) guard count is exact when every guard uses distinct pairs of residues. At B27 this requires 16 guards. The same capacity of 16 pairs per guard allows 11 guards if residues may repeat. Any explicit cover still lists at least 169 pair entries, counting multiplicity. The entry bound concerns total list length. Peak memory and implicit verification remain open. [pcc:unverified]

The [size-only check](report.md#why-a-size-limit-alone-gives-a-different-answer) was added after the frozen panels. It reuses B13, B19 and B27. [Capacity.lean](Capacity.lean) imports the original definitions without changing them. These are three finite results. The general size-only optimum remains open here. [pcc:unverified]

## Proof map

Each batch chooses one projection and lists at most the indicated number of
pairs. The definition `Capacity.minimum` requires a construction and a lower
bound over every list satisfying `MultiPair.paid`, allowing repetitions and
overlaps. It imposes no residue condition.

| Indices | Capacity | Minimum | Lean declaration | Lower bound |
|---:|---:|---:|---|---|
| 13 | 4 | 10 | `Capacity.thirteen` | `saturated` and `noNine` |
| 19 | 9 | 9 | `Capacity.nineteen` | `MultiPair.expanded` and `budget` |
| 27 | 16 | 11 | `Capacity.twentySeven` | `MultiPair.expanded` and `budget` |

All three upper bounds use `construction`. The [proof log](capacity-proof/stdout.bin)
and [command record](capacity-proof/record.json) cover only this follow-up.
The [checker](verify_capacity.py) pins both Lean sources, builds in an empty
directory, audits all 22 declarations, then checks each module with
`leanchecker --fresh`. It prints the ten new audit lines for the repository
gate. Only `propext`, `Classical.choice` and `Quot.sound` are allowed.
The checker initially assumed declaration order matched print order. It now
requires each name exactly once. An early draft also failed to compile
because a helper appeared after its use.

## Replay

The [second capacity check](capacity.mjs) runs with `node capacity.mjs` alone.
It reconstructs all 4,180 strict triples without reading the frozen rows or
the Python implementation. For B13 it checks all 4,096 choices of rows and
columns on the middle layer. Each case also rejects a missing group, a
duplicated group and a reduced capacity. Requiring exactly one hit checks
the displayed partitions only. The lower bounds allow overlapping covers.
This is a separate implementation in the same project, with no new samples.

Run from this directory with GNU Make, Python 3, Node, Graphviz, pandoc, XeLaTeX, pdfinfo and Lean 4.34.1 on PATH. The proof uses only Init. The root lean-toolchain selects the release.

```sh
make check
make proof
```

The [finite replay log](audit-output.txt) gives the cumulative peak child RSS on Linux in KiB, which varies between runs. The check compares deterministic JSON byte for byte and reruns the independent audit. The measured counts cover the operations specified in the report. The setup input is all index triples, with exhaustive small-field evaluation only on the separate F7 control. Neither verifier accepts a witness-free assertion by sampling.

| Evidence | Revision or artifact |
|---|---|
| Prior scoped negative and packing argument | [#2749](https://github.com/isogeny-labs/cryptanalysis/pull/2749), [#7752](https://github.com/isogeny-labs/crypto/pull/7752) |
| Protocol and deterministic inputs | aca72739b |
| First proof and fresh replay, ten declarations | 92c336642, [log](lean-replay/stdout.bin) |
| Frozen producer and independent checker | c832ad581 |
| Tiny then fresh evidence | 0da60031a, b07907005 |
| Final proof including explicit lists, twelve declarations | cdee5e2ac, [record](lean-final/record.json), [log](lean-final/stdout.bin) |

The early proof drafts had arithmetic tactic errors and deprecated simplification names. Those drafts did not pass. The first attempt to launch the kernel check via /usr/bin/time failed before execution because that program was absent. Both subsequent focused registry runs exited zero. The 600-second outer timeout wrapped the registry checker, whose internal timeout is 900 seconds. The Lean RSS setting is advisory on Linux. A hard peak memory ceiling for the full kernel replay was not independently verified. No experimental row timed out. The finite panels use a 120-second timeout per child and check peak RSS against 512 MiB. No external storage service or older study holdout was used.

The finite audit and the kernel replay are independent of the producer's optimality assertion. They do not constitute independent third-party replication. The proof assumes cover semantics, so it gives no lower bound on general SAT, tensor contraction, or index calculus.
