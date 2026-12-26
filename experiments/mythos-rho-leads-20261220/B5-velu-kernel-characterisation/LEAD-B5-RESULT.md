# B5 — Vélu isogeny tower: representable, but its F_p alphabet collapses

Status: step 1 and step 2 run. **No LFD comparison claim is made** — the two arms cannot be
weight-matched with this construction, for a structural reason.

## 1. Representability (verified numerically)

The 2-isogeny with kernel at (0,0) on E: y² = x³ + A x² + B x has the x-map

    x' = x + B/x + A

(image curve A' = −2A, B' = A² − 4B). Checked on 20/20 points at p=1009; the `+A` term is the
one that is easy to omit and silently produces a translation instead of an isogeny.

Rearranged, the tower step is

    y_j² = y_j y_{j+1} − A_j y_j − B_j,

which is exactly the engine's `SquareRule` with `a=1, b=0, c=−A_j, d=−B_j`. So **the Vélu tower
is representable by the radix-2 engine**, contrary to the barrier map's assumption that only
Kummer fits.

Leading form: `y_j² − y_j y_{j+1} = y_j (y_j − y_{j+1})`, reducible, against Kummer's irreducible
`y_j²`. That is the "graded algebra differs" statement made exact.

## 2. The alphabet collapses (the blocking finding)

Closed with the same top rule `y_top² = 1` at p = 1,000,193 (p ≡ 1 mod 64), levels = 6:

| arm | alphabet size | D | muladds |
|---|---:|---:|---:|
| Kummer | **64** | 5 | 65,210,530 |
| Vélu | **4** | 5 | 53,160,452 |

Kummer's alphabet is the full 2^6 root-of-unity coset (64 elements) because 2^6 | p−1. The Vélu
alphabet is the set of F_p-preimages of ±1 under the chain, and each inverse step
`y² − (y′ − A_j)y + B_j = 0` splits with probability ~1/2, so the expected size stays O(1).

**Consequence.** The isogeny tower over F_p does not by itself supply a size-2^k factor base. That
is exactly why ENC-0.2 uses the torsion coset `V = x(R′+⟨Q⟩)` rather than tower preimages, and why
a weight-matched LFD comparison needs that membership encoding — a larger construction than a
tower smoke test.

**Therefore:** D = 5 vs 5 at |V| = 64 vs 4 is not a comparison and is not reported as one. B5's
LFD question remains open, now with the precise blocker identified.

## Next step (defined)

Build the ENC-0.2 membership system: V = x(R′+⟨Q⟩) for Q of order 2^k, membership polynomial
L(x) = ∏_{x∈V}(x − x_i), and the tower presentation of L; then the same S_3 system on both arms at
equal |V|. Repo machinery: `two_sylow_search::{build_tower, tower_eval}` plus the
`p192_isogeny_tower` artifact format.

## Artifacts

- `b5_velu_representable.py` — algebraic verification of the rearrangement and factorisation
- `crypto/examples/b5_velu_d.rs` — the two-arm instrument (Kummer vs Vélu, planted target,
  alphabet computed from the tower)

## 3. Torsion-coset matched comparison — blocked by kernel rationality

Attempted at p=1000193, `y^2 = x^3 + 5x + 1000187`, root x0=1, #E = 1001088 = 2^7·3^2·11·79,
order-64 point Q verified, |V| = x(R'+⟨Q⟩) = 64 (after fixing the `x(P)=x(−P)` collapse by
choosing R' with 2R' ∉ ⟨Q⟩).

The isogeny chain in shifted coordinates is `x' = x + B_j/x + A_j` with
`A_{j+1} = −2A_j`, `B_{j+1} = A_j^2 − 4B_j` (A_0 = 3x_0, B_0 = 3x_0^2 + a). Verified: the
x-map lands on the predicted image curve 40/40 for three different (p, A, B).

**The blocker.** A point P is in ker(φ_6) iff some intermediate image has x-coordinate 0.
Scanning all x ∈ F_p finds only **5 kernel x-values → 7 affine points + O = 8 rational kernel
points**, not 64. The chain's F_p-rational kernel has order 8, so the tower's alphabet is at
most 8 and cannot be matched against the Kummer arm at |V| = 64.

The reason is that the 2-isogeny fibres do not split over F_p: ker(φ_6) has order 64 as a group
scheme, but only 8 of its points are rational. `2^k | #E` is therefore **not** the right
condition for a size-2^k tower alphabet; the kernel must split completely over F_p.

## Status

B5 remains open. Step 1 (representability) and step 2 (alphabet collapse) stand. Step 3 needs a
curve whose isogeny kernel splits completely over F_p — a search criterion, not a formula.

## Next step

Search prime curves for one where the 6-step chain's rational kernel has order 64, i.e. every
2-isogeny fibre in the chain splits. Equivalent practical test: run the kernel scan above and
require 32 kernel x-values. Only then is the |V| = 64 matched comparison possible.

## Correction log

Two bugs were mine, not the repo's: the point counter added 1 per nonzero square instead of ±1
(fixed, verified against ecdb's recorded orders on four curves), and the chain recursion updated
A before computing B' (fixed; the Rust in the repo computes both from the old pair).

## 3 (continued). Kernel characterisation — unresolved

Retried on a curve chosen by an explicit search for a fully rational kernel:
`p = 131713`, `y^2 = x^3 + 5391x + 126321`, root `x0 = 1`, `#E = 131776`,
`A0 = 3`, `B0 = 5394`.

What was fixed along the way (all were my bugs, not the repo's):

1. wrong `b` hardcoded (root condition gives `b = -(x0^3 + a x0) = 126321`);
2. `u128` underflow in the chain recursion (`A^2 + p - 4B` wrapped when `4B > A^2 + p`);
3. square root via `x^((p+1)/4)`, invalid because `p = 1 mod 64` forces `p = 1 mod 4`;
   now uses the repo's `curve.lifts`;
4. off-by-one in the kernel scan (checked `cx_0..cx_6` instead of `cx_0..cx_5`).

What still does not work. Two characterisations of `ker(phi_6) ∩ E(F_p)` disagree:

- **orbit scan**: `P ∈ ker` iff some intermediate image has x-coordinate 0. Gives a
  subgroup of order 64 (closure verified, 0 violations) on the p=131713 curve.
- **pullback recursion**: `K_{j+1} = K_j ∪ preimages of K_j under step j`. Gives a
  different set (12 vs 9 x-values on the p=1009 test curve).

They agree at k=2 (both 4 points) and diverge from k=3 on. The orbit scan's order-64
subgroup is **not** the chain's kernel: the coset `R' + H` maps to 64 distinct
6-step images, not one.

So the matched |V| = 64 comparison still cannot be run. The blocker is now precise:
**the chain's kernel must be characterised correctly**, and the orbit-hit condition is
not it beyond k=2.

## Next step

Characterise `ker(phi_6) ∩ E(F_p)` against a reference. Two options:

1. implement the isogeny with explicit y-maps and verify `phi_6(P) = O` point by point
   on a small prime, then read off the kernel;
2. use the repo's `two_sylow_search` tower machinery (auxiliary curve + `build_tower`),
   which already produces `V = x(R' + <Q>)` without a hand-rolled chain.

Option 2 is the shorter path and matches how ENC-0.2 is actually built.
