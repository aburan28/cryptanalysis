# Genus-3 automorphism folding — paired A/B evidence (2026-12-03)

Automorphism folding for `ic hec` ([`fold.rs`](../../../src/highgenus/fold.rs)):
fold a one-point model's automorphism `σ` into the index-calculus factor
base. On the prime-order subgroup `σ(D₁) = [λ]D₁` with `λ` an `m`-th root
of unity, so each place orbit `{σ^i P}` folds to one column (`σ^i P` with
coefficient `c` contributes `c·λ^i mod N`). Hyperelliptic involution
`λ = −1` (`×2`); Picard `y³=f₄` cover map `y↦ζ₃y` (`×3`); `y⁴=f₃` (`×4`).

## Protocol (frozen)

- Harness: [`evidence.py`](evidence.py), binary `ca-ic` at commit
  `ce6b523` (`git_commit` field inside each JSON run).
- Models / instances (jacobi-sum planted, known answer, verified by
  scalar multiplication every run): picard & quartic-y4 at `--n-bits
  21,56`; hyperelliptic g=3 at `--n-bits 37,56` and `38,56`.
- Arms: FOLD (default) vs `--no-fold`, **interleaved** per repetition,
  8 repetitions per arm, 3 seeds each.
- Metric: engine `seconds_total` (internal timer); `mulmods` (field
  multiplications in the solve, deterministic); IC and matched-rho
  `group_ops`.
- Noise floor: **A/A** = ratio of medians of the two halves of the
  NOFOLD arm (same code, same instance → should be ≈ 1.0).
- Isolation: shared cloud container (not an isolated host); single host;
  no independent replay. So this is a within-engine A/B, **not** a
  headline speed claim under the lab's isolation+replay protocol.
  `[pcc:unverified]`.

## Result

| model (genus 3) | fold | cols | wall speedup NOFOLD/FOLD (3 seeds) | A/A noise | mulmod ratio N/F |
|:--|:--|:--|:--|:--|:--|
| picard `y³=f₄`    | on (×3)  | 1884→628 | **1.157, 1.199, 1.247** | 0.92–1.05 | 10.7–12.7 |
| quartic-y4 `y⁴=f₃`| on (×4)  | 1392→348 | 1.036, 1.046, 1.067 | 0.90–1.00 | 25–40 |
| hyperelliptic     | off (gated) | — | 0.93–1.01 (≈ noise) | 0.98–1.11 | 1.0 |

### Reading

- **Picard: a verified ~1.2× total-wall speed-up** (median 1.199×),
  consistent across seeds and well above the A/A noise floor. Picard is
  relation-collection-bound (line relations, sparse solve, `≈0.01 s`
  linear algebra); folding needs only `fb/3` representative columns, so
  ~1/3 fewer relations are collected. This is a measured improvement over
  the current index-calculus baseline.
- **quartic-y4: within the noise floor** (~1.05×). The column reduction
  (`×4`) and mulmod reduction (25–40×) are real, but the wall is
  dominated by instance generation and relation search, not the already
  negligible linear algebra, so the end-to-end gain is marginal.
- **hyperelliptic: folding gated off** (walk relations). The cost there
  is the irreducible dense-core tangle, a roughly fixed ~8.5 % of the
  factor base at all reachable `q` (confirmed at a forced `q≈16 600`:
  dense-column fraction 0.083 folded vs 0.085 unfolded, mulmod ratio
  1.00). The involution's `±1` relabelling does not shrink that tangle,
  so folding is null-to-mixed on walk models; the default leaves it off
  and the arms here are identical (mulmod ratio 1.0), confirming **no
  regression**.

### Gap to matched rho (distance remaining, not a gate)

IC (fold) vs matched-rho **group operations** at these sizes:

| model | IC/rho group-ops (3 seeds) |
|:--|:--|
| picard N≈22 bit | 0.54, 1.08, 0.58 |
| quartic-y4 N≈22 bit | 0.76, 0.34, 0.61 |
| hyperelliptic N≈40 bit | 0.04–0.15 |

Caveat: `group_ops` does not include the linear-algebra field
multiplications, so this ratio is context for the toy regime, not a
rho-beating claim. The lab's long-term goal (beat rho) is reached
iteratively; this records the genus-3 index-calculus baseline moving for
Picard.

## Reproduce

```sh
cargo build --release --bin ca-ic
python3 suite/docs/highgenus/evidence/fold-genus3-20261203/evidence.py out.json 8
# or a single pair:
ca-ic hec run --model picard     --source jacobi --n-bits 21,56 --seed 1 --json   # fold on
ca-ic hec run --model picard     --source jacobi --n-bits 21,56 --seed 1 --no-fold --json
```
