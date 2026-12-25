# Pre-registered challenge targets (2026-12-03)

These labels were committed and pushed before any of their targets was
drawn or solved. Each one fixes an unknown-logarithm target on its curve
through `ca-ic hec run --challenge LABEL`:

| curve | label |
|:--|:--|
| C62 | `isogeny-labs/cryptanalysis ic hec JMS-C62 challenge 2026-12-03` |
| C93 | `isogeny-labs/cryptanalysis ic hec JMS-C93 challenge 2026-12-03` |
| C124 | `isogeny-labs/cryptanalysis ic hec JMS-C124 challenge 2026-12-03` |
| C155 | `isogeny-labs/cryptanalysis ic hec JMS-C155 challenge 2026-12-06` |

The C62/C93/C124 labels were registered 2026-12-03 (commit `b7495c002`). The
**C155** label is registered here on **2026-12-06**, before its target is drawn
or the C155 relation search is run, so its `D₂` is likewise an unknown logarithm
fixed in advance. C155 (155-bit prime `r`) is the one curve of JMS 2001 Table 1
that the authors did not solve; its planted + challenge solve is tracked in
`docs/ACTIVE.md` and runs on remote compute (owner decision, 2026-12-04).

The rule is that of `--challenge`, as of commit `9834daddd`:

- `D₁` is the seed-1 base of the planted runs.
- `D₂ = (2r / r)·R = 2R`, where `R` is the first nontrivial class drawn by
  the CLI's `random_class` from `StdRng::from_seed(SHA-256("ic.hec.challenge/v1\n" + label))`.
- `#Jac = 2r` with `r` prime, so `D₂ ∈ ⟨D₁⟩` and nobody knows `log_{D₁} D₂`
  in advance.

## Protocol

1. **Planted run** (`run.sh`): the curve seed and run seed are both 1. It
   collects the relation file, recovers the planted `k` and checks
   `D₂ = k·D₁` in the group.
2. **Challenge run**: the same curve, seed and bound, with
   `--challenge LABEL --reuse-relations <planted relation file> --reuse-log
   <recovered k>`. The planted relations become rows in `D₁` alone, after
   `k·D₁` is checked against that file's `D₂`, and a few fresh walk
   relations tie in the challenge `D₂`.
3. **Pass:** the reported `k` satisfies `k·D₁ = D₂` in the Jacobian
   (`index_calculus.verified`) with no replay failures, and the report's
   `instance.challenge.seed_sha256` equals SHA-256 of
   `"ic.hec.challenge/v1\n" + label`.

`[pcc:unverified]`. Every outcome is kept, failures included.
