# Exact bounds for grouped pair exclusions

[Read the report](report.md) · [PDF](report.pdf) · [Lean](MultiPair.lean) · [PR #2931](https://github.com/isogeny-labs/cryptanalysis/pull/2931)

![Cover construction](cover.svg)

**Outcome.** The [preregistered](PROTOCOL.md) guard count is exact. The follow-up explicit-entry theorem also has matching lower and upper bounds. At fixed residue width the guard count is quadratic. Unrestricted grouping reduces the number of guards to one, while explicitly listing pairs still requires quadratic space in entries. Implicit verification remains open. [pcc:unverified]

## Replay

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
