# Source regression: the `ic hec` CLI was dropped from `main` by a bad merge

> **RESOLVED 2026-12-21.** This blocker is closed. The `ic hec` CLI was
> restored and extended by subsequent work on `main`. Verified 2026-12-21
> on `main`: `cargo build --release --bin ca-ic` succeeds, `ca-ic hec run
> --order-from auto` solves and verifies, and `cargo test --release --test
> ic_hec` is 38 passed / 0 failed (including the item-10 deficit-walk test);
> `--order-from`, the refusal gate and the deficit walk are all present
> again. The record below is kept as the forensic history of the original
> break; its "owner decision" ask is no longer open.

**Status (historical): blocker, needs an owner decision (solver architecture).** Found
2026-12-04 while finishing workspace goal item 31 (the functional matrix).
This is not about the matrix evidence in this directory, which is real: it
is about the committed source, which can no longer build the binary the
matrix ran on, and whose `ic hec` test suite is red on `main`.

## What is wrong

`origin/main`'s `suite/tests/ic_hec.rs` still exercises the item-1..10
`ic hec` CLI work — `--order-from` is used 27 times, and three item-10
tests assert on `group.order_phase.deficit_walk_relations` — but
`origin/main`'s source emits none of it:

- `suite/src/cli/tools/ic/hec.rs`: `--order-from` is gone (0 occurrences);
  the file is 843 lines, down from 1143 at commit `370ced6ca`.
- `suite/src/highgenus/pipeline.rs`: `deficit_walk_relations` and
  `rank_deficits` are gone (0 occurrences); 4218 lines, down from 6339 at
  commit `ff0efbcb6`.

So `cargo test --test ic_hec` on `main` fails: the binary rejects
`--order-from` at argument parsing (`error: unexpected argument
'--order-from' found`), and the deficit-walk assertions have no field to
read. The whole `ic hec` command line regressed to roughly its item-16
state: no `--order-from`, no refusal-with-predicted-cost gate, no
field-product BSGS cap, no supplied-target `verify`, no counted places or
trial budget, no coupon-collector line family, no deficit walk.

## How it happened

Merge commit `a8633ee79` ("Merge origin/main into pr-2252 (resolve
highgenus conflicts; keep PH bsgs-bits plus fold)") resolved a real
conflict in `suite/src/highgenus/{pipeline.rs,sparse.rs}` and
`suite/src/cli/tools/ic/hec.rs` by taking `main`'s side (the fold /
fast-walk work) and dropping the `pr-2252` side (the `ic hec` CLI, items
1–30 and item 10) for those files — but it kept the `ic_hec.rs` tests that
depend on the dropped code. That merge then reached `main` through PR #2252
(`ce7545679`). The branch here was later restarted from `origin/main`, so
it carries the same broken source; the item-31 evidence commits on top do
not touch the source.

Parents of the clobbering merge and the clean three-way base:

| role | commit | `hec.rs` | `pipeline.rs` | `--order-from` |
|:--|:--|--:|--:|:--|
| ic-hec tip (`pr-2252`) | `ff0efbcb6` | 1148 | 6339 | yes |
| main side (fold/fast) | `c70b4a8d0` | 766 | 3736 | no |
| merge base | `db6d06dcb` | 761 | 3675 | no |
| result on `main` now | `origin/main` | 843 | 4218 | **no** |

## Why it is not a mechanical merge

A clean three-way `git merge-file` (base `db6d06dcb`, ours `origin/main`,
theirs `ff0efbcb6`) leaves 17 conflicts in `pipeline.rs`, 12 in
`sparse.rs`, 3 in `hec.rs`. The `hec.rs` ones are additive (both sides
added CLI flags at the same spots — resolvable by keeping both). The
`sparse.rs` ones are not: `main` and the `ic hec` line **independently
rewrote the sparse linear-algebra solver core** in incompatible ways.

- `main`: a `dense` / `iterative_finish` path, `solve_core(ring, rows, fb,
  bool) -> Vec<Row<..>>`.
- `ic hec` (item 16): a Wiedemann path with `CoreChoice`,
  `solve_core(ring, relations, fb, &SolveConfig) -> (Option<..>,
  SparseStats)`, plus the item-16 lazy-dot-product `u64` ring (≈331 lines).

These are two different solver architectures with different `solve_core`
signatures and different control flow. Reconciling them is an
engineering/architecture decision, and a silent error there produces
**wrong discrete-logarithm results** — exactly what the lab's
"sabotage is assumed" rule says not to risk on an unverifiable merge. This
session did not attempt the reconciliation.

## The decision the owner needs to make

Which linear-algebra solver core is canonical going forward?

1. **Keep `main`'s solver** (`iterative_finish` / dense, with fold and the
   fast byte-walk) and re-port only the dropped `ic hec` CLI features onto
   it: `--order-from` and the order-method selection, the
   refusal-with-predicted-cost gate and field-product BSGS cap, supplied
   targets + `verify`, counted places and the trial budget, the
   coupon-collector line family and the deficit walk (items 1–10). The
   solver core (`sparse.rs`) is left untouched. Recommended: it is the
   smaller, lower-risk change and keeps the newer fold/fast-walk line.
2. **Restore the `ic hec` Wiedemann solver** (item 16) and re-integrate
   `main`'s fold / fast-walk onto it. Larger, and re-ports fold/fast-walk.

Either way the result must pass the full `suite` test set and clippy,
including `main`'s fold/fast-walk tests (`walk_streams_are_fresh_after_round_one`,
`monic_model_maps_curve_and_divisors`) and the `ic hec` tests
(`a_rank_deficient_relation_lattice_is_closed_with_walk_relations` and the
other 40-odd), before any binary is trusted again. The matrix in this
directory was produced by the pre-regression binary `ca-ic-Z`
(`aedf20b1ea87e1be…`, built from the `ff0efbcb6` working tree); once the
chosen core lands, re-running `matrix.sh FINAL=1` on the rebuilt binary
confirms the cells still hold.

`[pcc:unverified]` — this is a forensic record of git and source state,
not a benchmark.
