# Translated seed-coset six-summand gate

**Classification:** exact identity, toy-only natural support diagnostic, and scoped negative for the collision-free translated seed-coset mechanism. No end-to-end ECDLP gain is claimed. The [frozen protocol](PROTOCOL.md), [panel](PANEL.json), [seed manifest](SEEDS.json), [raw census](raw.csv), [independent Rust replay](audit.rs), [audit output](audit.csv), [benchmark record](../../benchmarks/records/20261222T0151Z-prime-m6-coset-multirow-gate.json), and [harness](../../suite/examples/prime_m6_coset_multirow.rs) identify the evidence. The starting conditional six-summand oracle is [workspace PR #354](https://github.com/isogeny-labs/workspace/pull/354); the prior explicit-table gate is [cryptanalysis PR #3243](https://github.com/isogeny-labs/cryptanalysis/pull/3243). [pcc:unverified]

## Mechanism and row semantics

```text
coordinate seed H_j + public offset [i]G -> N=HL full-point labels
  3 labels -> distinct A3 points plus retained disjointness masks
  6 labels -> source R, canonical (seed counts n_j, offset sum k)
                                   -> one equation per distinct (n,k)
```

For \(R=\alpha G+Q\), a six-word signature gives \(\sum_j n_j h_j-d=\alpha-k\) in the prime-order subgroup. The row vector is \((n_1,\ldots,n_H,1)\); \(k\) is known right-hand-side data. Distinct label subsets with the same \((n,k)\) are duplicate equations. The harness retains all three-label masks to check six-distinct decompositions, then canonicalizes six-label rows. A rank of this coefficient matrix is **not** a verified logarithm or certified end-to-end solver rank. The flat control has \(N+1\) native columns and is never compared as common rank with the coset arm. [pcc:unverified]

## Collision-free conditional complexity

In a formal group with independent seed and offset coordinates, the number of distinct triple signatures lies between \(\binom H3(3L-2)\) and \(\binom{H+2}3(3L-2)\): all-distinct seed choices attain every offset sum from 0 to \(3(L-1)\). Similarly six signatures lie between \(\binom H6(6L-5)\) and \(\binom{H+5}6(6L-5)\). Thus, when \(H,L\to\infty\), their sizes are \(\Theta(H^3L)\) and \(\Theta(H^6L)\). This direct restricted-label argument does not import an unrestricted-sum Plünnecke bound; [MIT's additive-combinatorics notes](https://ocw.mit.edu/courses/18-225-graph-theory-and-additive-combinatorics-fall-2023/mit18_225_f23_lec_full.pdf) use unrestricted \(kA\). [pcc:unverified]

Suppose these formal signatures inject into \(E(\mathbb F_p)\). Let \(N=HL=\Theta(r^{1/6})\) and \(L=N^\lambda\), \(0\le\lambda<1\). Then \(|A_3|=\Theta(r^{1/2-\lambda/3})\), \(|S_6|=\Theta(r/L^5)\), and a uniform \(Q+\alpha G\) source hits with \(p_{\rm rel}=\Theta(L^{-5})\). A complete materialized table needs at least \(|A_3|\) point words, and even one target descent needs at least \(1/p_{\rm rel}\) source trials. The best exponent of their maximum is \(5/14\) at \(\lambda=3/7\). If \(q=H+1\) native rows are needed and each source gives at most one canonical row, the rank-collection trial floor \(q/p_{\rm rel}\) moves the best maximum to exponent \(7/18\) at \(\lambda=1/3\). Both exceed \(1/3\). These are optimistic word-operation floors and **conditional on injectivity**. The literal harness additionally retains \(\binom N3=\Theta(r^{1/2})\) mask words. Neither bound asserts a universal ECDLP lower bound or rules out an implicit index. [pcc:unverified]

## Exact toy census and charged component costs

The four public ordinary full-group prime-order curves reuse the frozen panel from PR #3243. FactorDB returned status P for each p/r fid in [PANEL.json](PANEL.json) on 2026-12-22 UTC. Bases are coordinate-defined, except for public scalar offsets of the coset. Exact full-group support, not the deterministic 32-target panel frequency, defines \(p_{\rm rel}\). [pcc:unverified]

| r | H×L | arm | A3 points | S6 points | raw six subsets | max raw/source | max canonical/source | rank>1 sources | p_rel | query Fp, rank weighted |
| ---: | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,073 | 3×3 | coset | 40 | 40 | 84 | 7 | 1 | 0 | 0.009821 | 374,716 |
| 4,073 | 3×3 | flat | 84 | 84 | 84 | 1 | 1 | 0 | 0.020624 | 924,971 |
| 65,831 | 4×4 | coset | 152 | 644 | 8,008 | 92 | 1 | 0 | 0.009783 | 2,952,173 |
| 65,831 | 4×4 | flat | 559 | 7,682 | 8,008 | 3 | 3 | 321 | 0.116693 | 2,968,427 |
| 131,009 | 4×4 | coset | 152 | 644 | 8,008 | 92 | 1 | 0 | 0.004916 | 6,338,883 |
| 131,009 | 4×4 | flat | 560 | 7,851 | 8,008 | 3 | 3 | 156 | 0.059927 | 6,385,561 |
| 524,497 | 5×4 | coset | 280 | 1,965 | 38,760 | 230 | 1 | 0 | 0.003746 | 20,179,121 |
| 524,497 | 5×4 | flat | 1,137 | 36,340 | 38,760 | 4 | 4 | 2,267 | 0.069285 | 14,539,169 |

In every coset arm, actual \(A_3\) and \(S_6\) counts equal formal signature counts: no distinct signatures collided as group points. The 20-label coset has 36,795 repeated raw six-subset rows, but one canonical row per source. Its native rank sum is 1,965 across the \(r=524{,}497\) uniform source law. The flat arm's larger per-source rank occurs in an incompatible \(N+1\)-column space. The two-panel [SVG](cost_and_rows.svg) and [PNG](cost_and_rows.png) show the rank-weighted query cost and the raw/canonical row gap. These four reused toy sizes support no empirical exponent fit. [pcc:unverified]

The [raw CSV](raw.csv) separately records base and target construction, rejected x candidates, Legendre tests, square roots, Fp M/S/A/I, point additions, triple-table pair and triple work, six-support diagnostic work, 32 complete query scans, hash probes, mask tests, native scalar-field rank diagnostics, and retained point/mask/signature records. Inversion exponentiation is already included in Fp M/S and is not charged again. The `signature_words` column counts signature **vectors**; each vector contains (H+1) byte entries in the coset arm or (N+1) in the flat arm, before hashmap overhead. The diagnostic `rank_mod_ops` counter counts elimination updates and pivots but omits scalar-field exponentiation, so it is never used as a solver cost. The largest coset table setup used 58,995 Fp operations, the 32 scans 403,200 Fp operations, and it retained 280 point words plus 1,140 three-label masks before hashmap overhead. The generic mask table is **not** an optimized coset builder; the conditional lower bound allows perfect compression and free arithmetic except one word per point/trial. Cold setup, failed sources, sparse linear algebra, target descent and verification remain in any eventual solver boundary. [pcc:unverified]

The separate [Rust verifier](audit.rs) uses Euclidean inversion and independently enumerates distinct-label sums and canonical signatures. Its eight support/class/rank rows agree with the harness; its 256 coordinate-only target flags check exact six-sum membership. The selected targets are implementation controls, not independent uniform performance samples. Point and mask controls include infinity, repeated abscissae, 2-torsion, wrong signs and overlapping labels. The full exceptional algebraic-solver list is outside this group-sum mechanism, and no natural-target performance inference rests on exceptions. [pcc:unverified]

## Decision and outstanding work

The observed raw multirow yield is duplicate work in the coset arms, while the collision-free conditional cost floor exceeds cube root. The evidence rejects this translated seed-coset mechanism as an explicit cold cube-root oracle **under the pinned source law and injective signature model**. It does not reject coordinate families with useful cross-signature group collisions, an implicit sparse 3SUM method, or multirow extraction with demonstrably independent canonical rows. No held-out arbitrary-target log was recovered, and no matched Pollard-rho/direct-resultant/IC attack comparison is claimed. [pcc:unverified]

Checked canonical graph sources: `experiments/ic-candidate-catalog/curves.yaml`, `experiments/ic-candidate-catalog/isogeny_routes.json`, and `experiments/volcano-ic/figures/`; this component mechanism adds no curve or route result, so they remain current. Lean formalization of the restricted-signature counting and minimax exponent is open: the sparse checkout has no pinned local Lean toolchain, and no checked theorem is claimed. [pcc:unverified]
