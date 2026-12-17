# GHS cover for the Vitse–Joux cover-and-decomposition over `F_{p^6}` (study `ghs-cover-fq6-20261208`)

Lever 6 of 8 of the "All in parallel" genus-3 programme. Pre-registered in
[`PREREG.md`](PREREG.md) (the identity gate G0–G5, predictions P1–P4 and kill
criteria K1–K2 frozen before any measured run). **This is a construction, not
a speed study; no speed claim is made.** It produces the genus-3 `F_{p^2}`
instances that lever 7's point-decomposition index calculus consumes.
`[pcc:unverified]`: within-engine construction and exact checks on one cloud
container, toy primes `p ∈ {5,7,11}`, odd characteristic.

**Net state.** The cover is **FEASIBLE**: cover degree 4, genus 3,
hyperelliptic, `Jac(H) ~ Res_{F_{p^6}/F_{p^2}}(E)`, `#E(F_{p^6}) = #Jac(H)(F_{p^2})`,
and the explicit `F_{p^2}`-rational symmetric model with the E-independent
`#H(F_{p^2}) = p^2` check — all pass on 12 toy instances. **Open:** the
native-engine `Y^2=f(t) ∈ F_{p^2}[t]` model and the Mumford DLP round-trip (7
of 8 Weierstrass points at infinity ⇒ a general genus-0 / Riemann–Roch
parametrisation of the quotient `Q`, or the access-blocked closed form, is
needed; concrete path in
[`problems/ghs-fq6-explicit-genus3-model.md`](../../../../../problems/ghs-fq6-explicit-genus3-model.md)).
The PR body is drafted in [`PR_BODY_DRAFT.md`](PR_BODY_DRAFT.md) (branch push
owner-gated; see Obstruction 3).

Code: [`suite/src/highgenus/ghs_cover.rs`](../../../../src/highgenus/ghs_cover.rs)
(constructor + checks + Riemann–Hurwitz genus; 6 unit tests pass, clippy clean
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

### Explicit `F_{p²}`-rational model and its point count (2026-12-09)

The R1–R3 elimination gives the explicit **`F_{p²}`-rational** symmetric model
(`suite/src/highgenus/ghs_cover.rs::explicit_model_fp2`): with
`gᵢ(x)=x(x−αᵢ)(x−α_{i+1})`, `G₂=Σgᵢ`, `G₂b=Σ_{i<j}gᵢgⱼ`, `N=∏(x−αᵢ)` — all
coefficients independently confirmed to lie in `F_{p²}` on every instance — and
the plane model `Φ(x,Y)=(((Y²−G₂)/2)²−G₂b)²−4Y²x³N²`. The finite
`#H(F_{p²})` (over the `x`-line, via the Weil-restriction `σ`-cycle:
`y₀∈F_{p^6}, y₀²=g₀(x)`, `x∈F_{p²}`) is **measured = `p²` on all 12 instances**,
matching the prediction (`#H(F_{p²})=p²+1`: `Frob_{p²}` permutes the three
conjugate blocks of `Jac(H)~Res(E)`, trace 0; one `F_{p²}`-point above `x=∞`).
Unit test `explicit_model_fp2_point_count_matches` (p=5,7). This is an
E-independent check of the explicit model. `[pcc:unverified]`

**Still not native-engine-ready:** the `Y²=f(t)` hyperelliptic Weierstrass form
needs the rational parametrisation of the genus-0 quotient
`Q: ((e₂²−G₂b)/2)² = (G₂+2e₂)x³N²` (`e₂=(Y²−G₂)/2`) plus exact ∞/singular
corrections, both to be count-checked, and then a Mumford-arithmetic DLP
round-trip — see Obstruction 2.

## Obstructions (named, carried forward)

1. **Source access (egress policy).** The authoritative full-text PDFs — eprint
   `2011/020` (Joux–Vitse), the IACR Eurocrypt-2012 archive, the Galbraith–
   Gaudry CORE survey, Momose–Chao `2005/277.pdf` — all returned HTTP 403 under
   this session's egress proxy; Diem's preprint index 404'd. Only abstracts and
   one expository blog were reachable. The explicit descended Weierstrass model
   could not be read from the sources; the construction was derived and
   verified instead. This is an access limit, **not** a mathematical obstruction. [pcc:unverified]
2. **`Y²=f(t)` Weierstrass reduction + Mumford round-trip (partially closed).**
   The explicit `F_{p²}`-rational model (R1–R3 symmetric form) **is now
   produced and its finite `#H(F_{p²})=p²` check passes** (see above). What
   remains for lever 7's *native* hyperelliptic engine, which loads a
   `Y²=f(t) ∈ F_{p²}[t]` of degree 7/8, is the rational parametrisation of the
   genus-0 quotient `Q` plus exact ∞/singular corrections (both count-checked),
   then a Mumford-arithmetic DLP round-trip. The round-trip (G5) is for now
   verified in the proven decomposition model `∏ E^{σ^i}`. Unblocking: the [pcc:unverified]
   Momose–Chao / Thériault closed form, or the in-code `Q`-parametrisation
   verified by matching point counts.
3. **Branch push / draft PR (oversight).** The ACTIVE-line commit could not be
   pushed: the pre-existing benchrec gate (707 problems across 108 records on
   main, whose raw files are not in Git, a `.artifacts.json` manifest, or marked
   uploaded — none introduced by this work; the underlying cause (an expired
   artifact-store credential, or uploads that simply never ran) was **not**
   verified here) [pcc:unverified]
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
  refused by the pre-existing benchrec gate (pre-existing record problems on
  `main` whose raw files are unuploaded, none introduced here) and the auto-mode classifier declined the
  sanctioned `BENCHREC_SKIP` escape. The ACTIVE line and all work are committed
  locally and preserved in the origin checkpoint ref; the draft PR awaits an
  owner-approved push route. See Obstruction 3.
