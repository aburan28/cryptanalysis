# large-prime residual relations at m=3 and m=4 with full cost and linear-algebra accounting (runs L9)

Prime-field index-calculus lead `prime_field_large_prime_residual_20261214`.
Branch `research/prime-large-prime-residual-20261214`, PR
isogeny-labs/cryptanalysis#2828, Conductor task `T-737`.

## Question
Do single- and double-large-prime partial relations raise the rank gained per
charged operation of prime-field index calculus above the full-relation
baseline once cycle finding and linear-algebra fill are charged?

## Mechanism
A partial relation is a decomposition `R = sum eps_t P_t` in which one or two
legs lie outside the base block, in a window `kappa` times wider. It is stored
as the pivot of that large prime's column; a later row touching that column is
reduced against it, which is the subtraction that merges two partials, and a
cycle in the large-prime graph is the case where the reduction annihilates
every auxiliary column at once and the row drops into the base block. The whole
mechanism is the column ordering "auxiliary before base"; the fill those merges
create is charged where it falls.

## Layout
- [`PROTOCOL.md`](PROTOCOL.md) — frozen before any measured cell: hypotheses,
  arms, instances, budgets, cost-accounting boundary, reference arms, the
  independent checks, and the pre-registered outcome map.
- [`SEEDS.json`](SEEDS.json) — `experiment-seeds/v1`: splitmix64 root, every
  child-stream derivation rule, all eight literal instances, `instances_digest`.
- [`native/lpresidual/`](native/lpresidual) — the zero-dependency Rust harness.
  Every multiplication, inversion, addition and group operation is charged
  through one counted module.
- [`REPORT.md`](REPORT.md) — the question, inputs and source hashes, raw
  successes and failures, independent checks, measured costs, claim limits and
  the decision.
- [`lean/`](lean) — Lean 4 (core only, `leanprover/lean4:v4.35.0`) proof of the
  elimination identities the pipeline relies on, with its axiom receipt.
- `cells.csv`, `results-summary.json`, `rank-per-op-m3.svg`,
  `rank-per-op-m4.svg` — the receipts.

## Standing
Public synthetic toy instances only. Every number in this directory is an
unverified assertion tagged `[pcc:unverified]` until a signed verdict exists.
**No `PCC-*` id is minted by this work**: the commit carries no coordinate-input
evaluator `f(E, G, x(Q), y(Q))`, so under the repository's Coordinate-Input Gate
it earns zero claims. No sub-rho, end-to-end, ECDLP-breakthrough or NIST-size
claim is made or implied.

## Reproduce
```sh
cd native/lpresidual && cargo test --release && cargo clippy --release --all-targets -- -D warnings
taskset -c 11 ./target/release/lpresidual selftest
taskset -c 11 ./target/release/lpresidual run \
  --root 08a9308ec2f9d94efec90f2f19023546a6925907323418a2f6a8e448dc31d620 \
  --seeds ../../SEEDS.json --out ../..
cd ../../lean && lake build
```
Every cell is deterministic from `SEEDS.json`; rerunning reproduces `cells.csv`
byte for byte.
