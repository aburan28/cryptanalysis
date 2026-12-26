# `ic hec` in ecbench: feasibility (2026-12-03)

Workspace goal item 18: can `ca-ic hec` runs reach ecbench (counted units,
matched rho, exact replay, sealed records) and so the leaderboard? Checked
against the `ecbench-extend` skill (trunk
`.agents/skills/ecbench-extend/SKILL.md`) and `crypto:docs/ecbench/README.md`
§7, §7a, §9, §10 at crypto `4b1646b4e7`. `research-kb` was not reachable from
this session (`scripts/research-kb`: no executable), so no novelty or
literature claim is made here. `[pcc:unverified]`

**Answer.** Technically feasible, as a change in the `crypto` repository
that vendors the highgenus engine and adds ecbench methods around it.
The engine already satisfies the hardest ecbench requirement: counters that
replay exactly. Two things stop a row from reaching the leaderboard, and
neither is code in this repository:

1. **S3 credentials (owner).** The `gate` and `records` checks fail with
   `InvalidAccessKeyId` on `main` and on every PR. The AWS credentials in
   this session's container are rejected too: STS `GetCallerIdentity` gave
   `InvalidClientTokenId` on 2026-12-03. Without S3, a benchmark record
   cannot store its raw data and a row cannot pass the validation gate
   (replay certificate, validator report, matched rho).
2. **Cross-repository decision (owner).** Which repository owns the engine
   that ecbench runs (options below). The decision changes the IC1
   candidate identity of every ecbench method that it touches.

## What ecbench requires, and what `ic hec` has

| ecbench requirement | `ic hec` today |
|:--|:--|
| Deterministic in (workload, seed); replays reproduce every counter bit for bit; no wall-clock decisions | **Met (measured below)**: the counters, the recovered logarithm and the linear-algebra work are identical across repeated runs and across 1, 2 and 4 rayon threads, the Wiedemann path included |
| The method never sees the planted scalar; the runner verifies `[k]D₁ = D₂` | The engine has the path: `Planted { k: None }` for supplied targets (`--d1/--d2`): Mumford pairs on hyperelliptic curves and `(u, y − v)` ideals on the superelliptic-family and C3,4 engines (item 20); on general plane quartics the class `[D − deg u·P₀]` of `(u, y − v)` on the curve as given, with the base point `P₀` part of the target (`--base-point`, printed as `shape.base_point`; item 21). Curves whose order comes only from the relation lattice hold the targets until the run has its multiple `h`, then check `h·D₁ = 0` (item 22). Every source takes them, and `ca-ic hec verify --k` checks an answer without solving (item 23). An ecbench spec for a plane quartic pins the base point with the curve |
| Unit on a Jacobian: one group operation = 1 GAE; compare with rho on the **same** Jacobian (README §7a) | Every run counts Jacobian group operations per phase: factor base, relations, descent, and rho's set-up and walk on the same counter. `--rho` runs the matched reference on the same instance |
| Generic methods (`rho.plain`, `bsgs.textbook`) run on a `CountedGroup` whose element is `Copy` | **Not met.** Elements are heap-allocated (genus up to 32, `q < 2^256`), so ecbench's generic methods cannot run on these Jacobians unchanged. Use the engine's own rho as the reference, as `ecbench::hec` does for `hec.rho_full_width` |
| Native work counted (`*_uncharged`), listed in `unpriced`, priced at 0, 0.1 and 1 GAE per operation (§5a band) | Counted: relation trials, linear-algebra multiplications mod `N`, Wiedemann matrix-vector products, Frobenius applications, order-finding group operations, and (item 19) every `F_q` product and inversion per phase, smoothness tests and line-norm factorizations included, with `c_J` measured in the run. See the pricing problem below |
| Own `Instance` variant, element encoding, slug namespace (`jcv1-…`, never ICV1) | Element JSON exists (Mumford `(u, v)`, ideal HNF, conic echelon bases); a hex encoding and a `jcv1-hg-…` slug would be new |
| Phase-lane admission (`hyperelliptic_jacobian`): exact phase-matched Jacobian subgroup and a same-Jacobian rho reference | Exact `#Jac` (point counts, BSGS, Jacobi sums, supersingular closed forms (the C3,4 and plane-quartic engines too since item 24, up to `p < 2^256`), lifted L-polynomials) and a prime `N` planted in it; the lattice-order source (a multiple of the exponent) would be refused for admission |

### Determinism (local, 2026-12-03, binary built from this branch)

| command | threads | IC group ops | trials | recovered | LA mulmods | rho ops |
|:--|:--|--:|--:|--:|--:|--:|
| `run --genus 3 --n-bits 30,40 --rho` | 1, 2, 4 (and 3 repeats) | 21 543 | 5 872 | 71225122 | 4 294 161 | 63 104 |
| `run --genus 3 --n-bits 40,48 --relations walk --fb-cap 20000` (Wiedemann core 2016 columns, outcome `certificate`) | 1, 4 | 184 599 | 49 070 | 3499807073223 | 4 585 553 735 | — |
| `run --model plane-quartic --field 103 --quartic 9,78,…,27` | default, 2 repeats | 1 664 | 311 | 98267 | 11 165 | — |

Not benchmark records: a shared 4-core container, single runs.

### The pricing problem

On the Wiedemann run above, the linear algebra did 4.6·10⁹ multiplications
mod `N` against 1.8·10⁵ Jacobian operations. A band of 0.1 to 1 GAE per
mulmod makes the linear algebra 2,500 to 25,000 times the group work, so no
ranking against rho would hold across the band. The band is right to be
wide, because a mulmod mod a 43-bit `N` is far cheaper than a genus-3
Jacobian addition, and nothing pins the ratio. The fix is the one the
transfer methods use (§7a, `c_E`): count field multiplications in the
engine (one counter in `Fp`/`FpExt`), measure `c_J`, the multiplications of
one Jacobian addition, in the same run, and charge relation tests and
linear algebra at their counted multiplications divided by `c_J`. That is
the precondition for any claim against rho.

**Done since (workspace goal item 19):** `report.field_ops`
([`IC_HEC_CLI.md`](IC_HEC_CLI.md), "Field operations") counts `F_q`
products and inversions per phase with a per-thread counter in `fp.rs`,
measures `c_J` in the run, and gives the index calculus and rho in
additions-equivalent. The counts are identical across thread counts. The
linear algebra stays in `Z/N` (`mulmods`); pricing a mulmod mod `N`
against an `F_q` product is left to the ecbench method, like `c_E` for the
transfers.

## Where the code would live

- **A. Vendor the engine into `crypto` (recommended).**
  `suite/src/highgenus` is 25,392 lines. It uses only `num-bigint`, `rand`,
  `rayon` and `serde_json`, and its only other crate path
  (`crate::prime_hyperelliptic`) is in tests. This repository already pins
  a hash-checked snapshot of `crypto` code
  (`suite/vendor/crypto-analysis-core`, verified by
  `tools/bootstrap_crypto_analysis_core.sh`). The same pattern in the other
  direction gives `crypto` a `vendor/highgenus` crate with an
  `UPSTREAM.sha256`. Then add `ecbench::highgenus`:
  - a workload kind `highgenus_search {model, genus, field, n_bits, seed}`
    with an explicit variant;
  - methods `hec.ic_lines`, `hec.ic_walk` and `hec.rho_engine`, each
    returning a `SolveReport` with one phase per engine phase, as
    `ecbench::hec` does;
  - `unpriced` naming the counters above.

  Rough size: 1.5k–2.5k lines in `crypto`, plus the snapshot.
- **B. A path or git dependency on `cryptanalysis-suite`.** Not
  recommended: `crypto` would build the whole suite crate (the `libca` C
  library, CUDA-gated modules, vendored snapshots) for one module.
- **C. Stay in this repository with `bench.record/v1` only**
  (`tools/benchrec.py`). This gives progress-report rows without an ecbench
  session, replay audit or validation certificate, so the rows cannot reach
  the leaderboard. It still needs S3 for the raw data.

## If the owner approves A

1. ~~Add the field-multiplication counter and `c_J` calibration to the
   engine here.~~ Done (item 19): the counts are identical across thread
   counts, and `c_J` is reported per run.
2. Vendor the snapshot into `crypto` with its hash check. Add the workload
   kind, the three methods and a scratch spec. Acceptance: `ecbench run
   --cpus none` verifies every run, and `verify --replay` reports every
   replay `identical` (ecbench-extend step 4).
3. Document the charge in `crypto:docs/ecbench/README.md` §7/§7a.
4. With S3 working: a preregistered session on panel Jacobians (genus 3
   plane quartic and hyperelliptic, IC against `hec.rho_engine`), audited
   replays, a benchmark record, and a validation directory. Only then a
   leaderboard row.
