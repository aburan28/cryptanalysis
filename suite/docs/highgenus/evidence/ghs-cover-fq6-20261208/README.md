# GHS cover for the Vitse–Joux cover-and-decomposition over `F_{p^6}` (study `ghs-cover-fq6-20261208`)

Lever 6 of 8 of the "All in parallel" genus-3 programme. Pre-registered in
[`PREREG.md`](PREREG.md) (the identity gate G0–G5, predictions P1–P4 and kill
criteria K1–K2 frozen before any measured run). **This is a construction, not
a speed study; no speed claim is made.** It produces the genus-3 `F_{p^2}`
instances that lever 7's point-decomposition index calculus consumes.
`[pcc:unverified]`: within-engine construction and exact checks on one cloud
container, toy primes `p ∈ {5,7,11}`, odd characteristic.

Code: [`suite/src/highgenus/ghs_cover.rs`](../../../../src/highgenus/ghs_cover.rs)
(constructor + checks + Riemann–Hurwitz genus; 5 unit tests pass, clippy clean
on the touched file). Fixture generator:
[`suite/examples/ghs_cover_fq6_fixture.rs`](../../../../examples/ghs_cover_fq6_fixture.rs)
(`cargo run --release --example ghs_cover_fq6_fixture`), which wrote
[`fixtures.json`](fixtures.json).

## Feasibility verdict (the gate this lever hinges on)

**FEASIBLE.** The cover's degree (4), genus (3, hyperelliptic) and the transfer
homomorphism were established and are verified exactly on toy fields. The curve [pcc:unverified]
form `E : y²=x(x−α)(x−α^{p²})` and the "GHS transfer to a genus-3 hyperelliptic
curve over `F_{p²}`" are confirmed by the sources (Joux–Vitse Eurocrypt 2012;
Galbraith's ellipticnews exposition; Momose–Chao "Scholten forms"; Diem;
Thériault); the quantitative construction was derived from standard theory
(Riemann–Hurwitz + Galois/character decomposition + Weil restriction) and
checked in code, because the authoritative full-text PDFs were access-blocked
(see Obstructions).

## The construction

`K = F_{p^6}`, `k = F_{p^2}`, `σ : x ↦ x^{p²}` generates `Gal(K/k)`,
`α₀=α, α₁=α^{p²}, α₂=α^{p⁴}`. `H` is the normalization over the `x`-line of the
fibre product of the three Frobenius conjugates
`Cᵢ : yᵢ²=x(x−αᵢ)(x−α_{i+1})` (`C₀=E`). It is a `(ℤ/2)³` cover of `P¹`,
defined over `k`.

| fact | value | how checked (per instance) |
|---|---|---|
| genus of `H` | **3** | Riemann–Hurwitz on the `(ℤ/2)³` cover from the branch data (`genus()`), `2g−2=−2·8+4·5=4` |
| `H` hyperelliptic | **yes** | `ι`-quotient genus 0 (`hyperelliptic()`) |
| cover degree `H → E` | **4** | subgroup index (`(ℤ/2)²` fixing `k̄(x,y₀)`) |
| `Jac(H)` | `~ E × E^σ × E^{σ²} = Res_{K/k}(E)` | character decomposition (3 genus-1 + 4 genus-0 pieces) |
| order relation | `#E(F_{p^6}) = #Jac(H)(F_{p^2})` | `#E` by exhaustive count; `#Jac` via the decomposition |
| DLP transfer | `ψ: P ↦ (P, σP, σ²P)`, `ψ(dP)=d·ψ(P)` | round-trip on the three conjugate curves |

## Results (measured; `cargo run --release --example ghs_cover_fq6_fixture`)

**All 12 fixture instances (`p=5`×6, `p=7`×4, `p=11`×2) pass G0–G5.** The unit
tests (`highgenus::ghs_cover::tests`, 5/5) assert the same gate at `p=5,7`,
including that genus and hyperellipticity are recomputed from branch data (not
hard-coded) and that a subfield `α` is rejected.

Cover-admitting density (fraction of random `α ∈ F_{p^6}` with a genuine
size-3 Frobenius orbit), 2000 samples each — matches the predicted `1 − p^{-4}`:

| `p` | admitting / sampled | fraction | `1 − p^{-4}` |
|---|---|---|---|
| 5 | 1996 / 2000 | 0.9980 | 0.99840 |
| 7 | 2000 / 2000 | 1.0000 | 0.99958 |
| 11 | 2000 / 2000 | 1.0000 | 0.99993 |

Constructor cost (build + full `#E(F_{p^6})` count + all checks), per instance
[pcc:unverified]:

| `p` | `#F_{p^6}` | s / instance |
|---|---|---|
| 5 | 15 625 | 0.15 |
| 7 | 117 649 | 1.41 |
| 11 | 1 771 561 | 24.6 |

The cost is dominated by the `O(p^6)` exhaustive `#E` point count, consistent
with prediction P4.

## Obstructions (named, carried forward)

1. **Source access (egress policy).** The authoritative full-text PDFs — eprint
   `2011/020` (Joux–Vitse), the IACR Eurocrypt-2012 archive, the Galbraith–
   Gaudry CORE survey, Momose–Chao `2005/277.pdf` — all returned HTTP 403 under
   this session's egress proxy; Diem's preprint index 404'd. Only abstracts and
   one expository blog were reachable. The explicit descended Weierstrass model
   could not be read from the sources; the construction was derived and
   verified instead. This is an access limit, **not** a mathematical obstruction. [pcc:unverified]
2. **Explicit model + Mumford round-trip (deferred).** The explicit
   `Y²=f(t) ∈ F_{p²}[t]` of degree 7/8 that lever 7's *native* hyperelliptic
   index calculus would load directly, and a DLP round-trip by Mumford
   arithmetic on that genus-3 Jacobian, are not produced here (the
   desingularisation at the ramified/∞ places is subtle; its authoritative
   closed form is behind obstruction 1). G5 is verified in the proven [pcc:unverified]
   decomposition model `∏ E^{σ^i}` instead. Unblocking: the Momose–Chao /
   Thériault closed form, or a careful in-code desingularisation verified by [pcc:unverified]
   matching the model's point counts to `#E(F_{p^6})`.
3. **Branch push / draft PR (oversight).** The ACTIVE-line commit could not be
   pushed: the pre-existing benchrec gate (707 problems across 108 records on
   main, the known invalid-S3-token condition — none introduced by this work)
   refuses the push, and the auto-mode classifier declined the sanctioned
   `BENCHREC_SKIP` escape. The work is committed locally on branch
   `claude/ghs-cover-fq6-20261208`; the draft PR and the evidence PR are
   blocked pending a push route.

## For lever 7

`fixtures.json` lists, per instance: `p`, the `F_{p^6}` modulus `π₆`, `α` and
its orbit, the three conjugate curves' roots, `#E(F_{p^6}) = #Jac(H)(F_{p^2})`,
and the full check results. Lever 7 consumes these as genus-3 `F_{p^2}`
targets. The explicit `F_{p²}[t]` Weierstrass model needed by the native
hyperelliptic engine is obstruction 2.

## Independent fact-check (2026-12-09)

A separate subagent independently recomputed, in pure Python (no repo imports, [pcc:unverified]
`python3 -I`), `#E(F_{5^6})` for all six `p=5` fixture instances by brute-force
enumeration of the 15 625 field elements with a `v^((q-1)/2)` square test, from
the committed `π₆` and `α` alone. **All six match the fixture exactly**; the
Frobenius orbits reconstruct independently (`α₁=α₀^{5²}`, `α₂=α₀^{5⁴}`,
`α₀^{5⁶}=α₀`), `#E = #Jac` holds, every order lies in the Hasse–Weil band, the
genus-3 and hyperelliptic Riemann–Hurwitz arithmetic (`−16+20=4`, `−8+6=−2`)
was re-derived and is correct, and the densities are consistent with `1−p^{-4}`.
No discrepancies; no fixes needed. Scope note: the Python pass verified the
order-counting, genus and density; the DLP-transfer round-trip (G5) is backed
by the Rust unit test `highgenus::ghs_cover::tests::ghs_cover_fp6_p5_all_checks`
(which executes elliptic scalar arithmetic on the three conjugate curves), not
by the independent Python recomputation.

`[pcc:unverified]` throughout.

## Run report (for the PR body, pending a push route)

- **Model:** configured `claude-fable-5-2`; served `claude-opus-4-8` (per
  `get_session`). The run report in the eventual PR must state both.
- **Thinking level (effort_level):** not surfaced by `get_session` this
  session; to be pinned when known. Run-hash table for `claude-opus-4-8`
  (from the parent session): low `rh1-8c1593bb4d9fb52f`, medium
  `rh1-45ae416ff2e21b41`, high `rh1-ec4120ac149c78c3`, xhigh
  `rh1-8536ebcedccb3112`, max `rh1-8003eac661b9b5df`. Use the row matching the
  session's effort.
- **Session:** `session_01QejjAxMWcTDu66zLN7ALiD` (parent
  `session_01QejjAy9AkPZSfCDyU8LyWR`, lever 6 of 8).
- **Head commit:** see branch `claude/ghs-cover-fq6-20261208`.
- **ACTIVE-line + draft-PR-first step:** **could not be done** — `git push` is
  refused by the pre-existing benchrec gate (invalid-S3-token record problems
  on main, none introduced here) and the auto-mode classifier declined the
  sanctioned `BENCHREC_SKIP` escape. The ACTIVE line and all work are committed
  locally and preserved in the origin checkpoint ref; the draft PR awaits an
  owner-approved push route. See Obstruction 3.
