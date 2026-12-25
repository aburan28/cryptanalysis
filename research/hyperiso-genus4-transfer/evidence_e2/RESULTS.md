# Evidence E2: (2,2)-isogeny graph connectivity for genus-2 curves over F_3 and F_5

Scripts: `richlib.py` (core library), `taskA_validate.sage` (+ `taskA_scan*.py`, `taskA_derive.py`,
`taskA_symbolic.sage` — formula derivation), `taskB_graph.py`, `taskC_stats.py`.
Logs: `taskA_validation.log`, `taskB_log.txt`, `taskA_results.json`, `taskB_q{3,5}.json`.
Date: 2026-11-29. SageMath 10.10.rc0.

## Task A — Richelot isogenies [C][V]

**Formula (derived from the Richelot correspondence identity, solved symbolically in Sage over
Q(a_i,b_i,c_i), then validated):** for `C: y^2 = f1 f2 f3` with `f_i = a_i x^2 + b_i x + c_i`
(including degenerate/linear factors for quintic models), `delta = det(a_i,b_i,c_i)`, the
codomain of the isogeny with kernel `<[P1-P2],[P3-P4]>` (pairs = root pairs of f1, f2) is

```
C' : y^2 = Bez(f2,f3) * Bez(f1,f3) * Bez(f1,f2) / delta
Bez(u,v) = (u_a v_b - u_b v_a,  2(u_a v_c - u_c v_a),  u_b v_c - u_c v_b)
```

This is the standard literature formula `G_i = delta^{-1}(F_j' F_k - F_k' F_j)`
(Cosset; Kunzweiler; "An atlas of the Richelot isogeny graph", arXiv:2101.00917) — verified
coefficient-by-coefficient against that reference. The correspondence identity
`f3 g3 + delta (x-x')^2 = f1 g1 + f2 g2` and `det(g-rows) = -2 delta^2` were derived symbolically.

Validation (all PASS; `taskA_validate.sage`, Sage's own `count_points`, independent of our
brute-force counter which was also cross-checked):
* **(i)** 60/60 random splittings (q in {3,5,7,11,13}; 8 sextic + 4 quintic per q; irreducible
  quadratic factors and {r,infinity} pairs included) have identical point counts
  `#C(F_{q^i}) = #C'(F_{q^i})`, i = 1..4 (same Weil polynomial).
* **(ii)** 40/40 dual round trips: applying the construction to the dual splitting
  `(g_i/delta)` returns `(2/delta)^2 * F` *exactly* — explicit isomorphism
  `(x,y) -> (x, (delta/2) y)`. Also 40/40 for the `det(g-rows) = -2 delta^2` identity.
* **(iii) failing controls:** the "raw cross-product" codomain (the natural wrong guess,
  and several published-looking conventions we tried first) fails 19/20 (14 singular
  "codomains", 5 explicit point-count mismatches, e.g. `#C=[8,118]` vs `#C'=[12,150]` over F_11);
  the wrong constant `y^2 = 2 g1 g2 g3 / delta` fails 13/16 at q=5,11 (2 is a nonsquare there);
  it *passes* where 2 is a square (q=7,17) — a built-in convention control.

Note: the formula determines the codomain *up to quadratic twist*; the correct twist is
selected by the same-Weil-class constraint (an F_q-rational kernel forces the codomain into
the same isogeny class). `delta = 0` splittings give codomains that are **not Jacobians**
(product of elliptic curves or Weil restriction of an elliptic curve over F_{q^2} — Magma
handbook, "Richelot isogenies"; their example `y^2=x^5+x` exhibits all three codomain types);
they carry no edge and are excluded.

## Task B — the (2,2)-isogeny graphs over F_3 and F_5 [C][V]

Complete enumeration of all F_q-isomorphism classes of genus-2 curves (all squarefree
quintics/sextics up to the PGL_2(F_q) x squares action; both odd and even degree models
handled uniformly; ~1944 polys at q=3, ~75000 at q=5).

**[V] LMFDB cross-check: per-class curve counts match EXACTLY** — 69 curves in 50 classes
over F_3 and 285 curves in 115 classes over F_5, identical to `avfq_smallq.tsv`
(`jacobian_count` per Weil polynomial; the table is twist-symmetric, so both signs match).

Edges = F_q-rational Richelot (2,2)-isogenies: kernels = Frobenius-stable Lagrangians
(synthemes) among the 15; tier 1 = rational splitting (all pairs stable, arithmetic over F_q),
tier 2 = stable syntheme with Frobenius-permuted pairs (arithmetic over GF(q^L), L<=3; codomain
sextic has F_q coefficients; twist resolved by the Weil class). Internal consistency:
reverse-edge consistency 35/35 (q=3) and 195/199 (q=5; the 4 misses and the accounting
artifacts are confined to twist-ambiguous a1=0 classes, quantified below); 0 anomalies
(every delta!=0 codomain is squarefree and in the right Weil class).

**Headline numbers (undirected graph on curve classes within each isogeny class):**

| q | classes | connected by (2,2) alone | worst class |
|---|---------|--------------------------|-------------|
| 3 | 50      | **39/50 = 78.0%** (74.0% under the opposite twist policy) | **2 components** (Weil [-2,6]: 2 curves, 0 edges) |
| 5 | 115     | **53/115 = 46.1%** (45.2% opposite policy)               | **5 components** (Weil [-1,3]: 5 curves, all isolated) |

Connected fraction by class size: q=3: size 1: 31/31; size 2-3: 8/19 (42%).
q=5: size 1: 34/34; 2-3: 15/55 (27%); 4-8: 4/26 (15%). (No class has >6 curves.)

Edge structure: q=3: 35 directed kernel-edges (tier 1: 5, tier 2: 30), 15 self-loops,
36 delta=0 (non-Jacobian) kernels; q=5: 199 directed edges (tier 1: 29, tier 2: 170),
47 self-loops, 88 delta=0 kernels. **Most edges (85%) come from tier-2 kernels —
Frobenius-stable Lagrangians that are NOT rational splittings** — a classical
"splittings-only" Richelot walk would see a much sparser graph.

## Task C — rational-kernel statistics [C][V]

* Mean #Frobenius-stable Lagrangians per curve: **1.029 (F_3), 1.007 (F_5)** — the theory
  mass formula predicts *exactly 1* (Sec. 15 note; also verified via Burnside: sum over
  conjugacy classes = 720). [V]
* P(curve has >= 1 rational kernel): **41/69 = 0.594 (F_3), 165/285 = 0.579 (F_5)** vs
  the exact q->inf probability **416/720 = 0.5778** (RESEARCH_NOTE Sec. 15; we reproduce
  this constant independently from the syntheme-cycle-type table). [V]
* Odd-model subset (curve has a rational Weierstrass point): **14/42 = 0.333 (F_3),
  62/182 = 0.341 (F_5)** vs theory 56/120 = **0.4667**. Deviation explained by finite-q
  branch-point constraints: at q=3,5, P^1(F_q) has only 4/6 points, so conditioning on one
  rational branch point forces the remaining points toward types like (3,1,1,1)/(2,2,1,1)
  with few or no stable synthemes; the q->inf model (random permutation of the remaining 5
  points) does not apply. Tag: [C] measured, deviation understood qualitatively.
* Distribution of #stable synthemes per curve: F_3: {0:28, 1:30, 3:9, 7:2};
  F_5: {0:120, 1:120, 3:39, 7:5, 15:1}. #(2,2)-neighbours per curve (excl. self-loops):
  F_3: {0:53, 1:16}; F_5: {0:178, 1:90, 2:7, 3:10} — the "thin path" picture of Sec. 15:
  most curves have 0 or 1 rational (2,2)-neighbour.
* **Disconnected classes vs 2-torsion structure:** F_3: all 11 disconnected classes have
  *zero edges*; 6/11 contain no curve with any rational kernel (Frobenius types
  (3,1,1,1),(3,2,1),(5,1) have none), the other 5 have kernels but *all* of them are
  delta=0 (non-Jacobian codomains: Weil restrictions/products). F_5: 62 disconnected
  classes; 44 with zero edges (38 = no rational kernel anywhere in the class, 6 =
  only delta=0 kernels), 18 have some edges but >1 component.
  So at F_3 disconnection is *entirely* a 2-torsion phenomenon; at F_5 it predominantly is
  (44/62), and the residual 18 classes are genuinely fragmented graphs (multiple components
  despite available edges) — the small-q analogue of the 35-component F_9 class of
  Costa-Dupuy-Marseglia-Roe-Vincent (arXiv:2601.20979, Thm 4.6), though at much smaller scale
  (worst 5 components, class of 5 curves).

## Caveats

* Twist-ambiguity: for kernels whose codomain class has a1 = 0, the codomain and its
  quadratic twist lie in the same Weil class and no point-count/Weil test distinguishes
  them. We report the connectivity range under both resolution policies:
  F_3: 74.0-78.0%, F_5: 45.2-46.1%. Headlines use the connect-most policy.
* The kernel-accounting identity confirms no missed Jacobian-codomain edges: every kernel
  is either recorded, recovered from the dual side, or delta=0 (non-Jacobian codomain).

## Conclusion for assumption (A2)

At the smallest fields the (2,2)-Richelot graph does **not** connect isogeny classes:
22-70% of classes (F_3/F_5) are disconnected, and disconnection is mostly forced by
2-torsion (absence of Frobenius-stable Lagrangians with Jacobian codomain), not by
"unlucky" graph fragmentation. Walks that can also use odd-l isogenies (or higher l)
remain necessary for mixing at small q; the measured neighbour distribution
(mostly 0-1 rational (2,2)-neighbours) quantifies how thin the (2,2)-walk starts.
