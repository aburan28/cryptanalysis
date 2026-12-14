# matched-|V| presentation sweep of the F4 wall — flat, tower, QRS quotient-ring, aux-curve kernel, unstructured random (closes IDEA-20261109-42f44f and LEAD-SYN-S2/B5)

Status: in progress. The draft PR was opened as the task's first step (owner rule, 2026-11-16).
Branch `research/prime-presentation-sweep-20261214` · PR #2827 · Conductor `T-736`.

## Question
At matched factor-base size and arity, does the structure of the base (tower coset, auxiliary-curve torsion kernel, or none) change the F4 solving degree, Macaulay width or msolve cost, or is the wall a function of size and arity only?

## Mechanism

A factor base is two separable things: the **set** `V` and the **presentation**, the
polynomial system that says `x in V`. Prior work in this lab varied both together.
This study crosses them.

* **Sets** (`|V| = N` matched): `flat` (smallest on-curve abscissae), `kummer`
  (`mu_N`), `kernel` (abscissae of the kernel of a rational degree-`(2N+1)`
  isogeny on an auxiliary curve), `random` (unstructured null).
* **Presentations**: `dense`, one expanded degree-`N` equation `f_V(x_i) = 0`; and
  `qrs`, the **quotient-ring squaring chain** `y_1 = x^2, ..., y_{t-1} = y_{t-2}^2`
  plus one closing equation of total degree at most `max(t, 2)`.

The chain is faithful for **every** `V`, and on `V = mu_N` it collapses to
`y_{t-1}^2 - 1 = 0`, i.e. it *is* the Petit–Kosters–Messeng Kummer tower. So the
tower is a special case of a presentation available to any base, and the decisive
contrast is `random-qrs` against `kummer-qrs` at matched `(N, m)`.

## Layout

| path | what it is |
| --- | --- |
| [`PROTOCOL.md`](PROTOCOL.md) | the frozen protocol: hypotheses, instances, arms, controls, cost boundary, falsifiers. Frozen before any measurement. |
| [`SEEDS.json`](SEEDS.json) | the frozen seed manifest (`experiment-seeds/v1`): root, PRNG, child-stream rules, the two prime instances and their auxiliary curves. |
| [`native/presentation-wall/`](native/presentation-wall/) | the zero-dependency Rust instrument: field and curve arithmetic with charged counters, Semaev `S_3`, the four bases, the two presentations, the exact oracle, the msolve driver, the matched negation-map Pollard rho arm, and the SVG renderer. |
| `lean/PresentationWall.lean` | the Lean 4 proof of chain faithfulness and the Kummer collapse. |
| `REPORT.md`, `REPORT.svg` | the report and its figure. |
| `results-summary.json`, `cells.csv` | the raw receipts, one row per cell including every failure and censored cell. |

## Reproduce

```sh
cd native/presentation-wall
cargo test --release && cargo clippy --all-targets -- -D warnings
cargo build --release
./target/release/presentation-wall selftest
./target/release/presentation-wall freeze \
  --root 999ddd52659b9de7aed405cb0f9f69f450f46ae49c16cc0e0d95b51759be1855 \
  --out ../../SEEDS.json          # must reproduce the committed file byte for byte
taskset -c 15 ./target/release/presentation-wall run \
  --seeds ../../SEEDS.json --out ../.. --timeout 300 --mem-kb 3500000
./target/release/presentation-wall svg --results ../../results-summary.json --out ../../REPORT.svg
```

## Standing
Public synthetic toy instances only. Every number in this directory is an unverified assertion tagged `[pcc:unverified]` until a signed verdict exists. No `PCC-*` id is minted unless the commit carries a coordinate-input evaluator. No sub-rho, ECDLP-breakthrough or NIST-size claim is made or implied.
