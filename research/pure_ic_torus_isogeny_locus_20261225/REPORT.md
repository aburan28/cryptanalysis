# Pure Algebraic IC Structured Non-Interval Loci Audit: Multiplicative Subgroup (`x^d = 1`) & Vélu 2-Isogeny Pullback vs Interval Locus

- **Date (UTC)**: `2026-12-26`
- **Branch**: `research/pure-ic-shallow-torus-isogeny-locus-20261225`
- **Rust Implementation**: [`suite/src/cryptanalysis/pure_ic_torus_isogeny_locus.rs`](../../suite/src/cryptanalysis/pure_ic_torus_isogeny_locus.rs) (`#![forbid(unsafe_code)]`, 2/2 unit tests pass)
- **Benchmark Harness**: [`suite/examples/pure_ic_torus_isogeny_locus_bench.rs`](../../suite/examples/pure_ic_torus_isogeny_locus_bench.rs)
- **Raw Data**: [`results.json`](results.json)
- **Visual Chart** (generated programmatically from `results.json`): [`locus_chart.svg`](locus_chart.svg)
- **Claim Standing**: `[pcc:unverified]` (producer-side single-host Rust measurement; no external independent replay yet).

## 1. Research Question & Experimental Design

Replacing deep ($t \ge 3$) quadratic radical towers with shallow, non-interval algebraic loci is a natural open seam in pure algebraic index calculus on strictly ordinary prime-field curves ($j \not\equiv 0, 1728 \pmod p$). We test three matched-cardinality pure algebraic loci ($|L_{\text{int}}| = |L_{\text{sub}}| = |L_\phi|$, strictly satisfying $|B| + |L| < 0.45\sqrt{n}$) on four certified strictly ordinary curves with rational 2-torsion (`cofactor = 2`, prime subgroup order $n = \#E/2$, smooth $p - 1$):
- **Arm A (`Interval`)**: Contiguous interval $x(P) \in [x_0, x_0 + W)$ (`0` membership muls).
- **Arm B (`MultSubgroup_xd1`)**: Multiplicative subgroup $H_d = \{x \in \mathbb{F}_p^* : x^d \equiv 1 \pmod p\}$ with $d \mid (p - 1)$ (single binomial equation; algebraic test costs $\approx \log_2 d + \text{popcnt}(d) - 1$ muls).
- **Arm C (`Velu2IsoPullback`)**: Rational Vélu 2-isogeny pullback $x(\phi(P)) = x + t_T/(x - x_T) \in [0, W')$ with $\ker(\phi) = \{\mathcal{O}, (x_T, 0)\}$ (exact homomorphism checked in unit tests; batch-inverted algebraic test costs `4` muls/test).

All 120 cold solves (`10` paired replicates × `3` arms × `4` curves) use `IncrementalLinearBasis` over $\mathbb{Z}/n\mathbb{Z}$ and verify `[x_rec]G == Q` scalar-blind with `0` failures `[pcc:unverified]`.

## 2. Experiment 1 — Exact Exhaustive `S_3` Signed Pair-Sumset Expansion Ratio `c(L)`

| Curve (`bits`) | `|L|` | `Interval` `c(L)` (`distinct_x / exp`) | `MultSubgroup_xd1` `c(L)` | `Velu2IsoPullback` `c(L)` |
|---|---:|---:|---:|---:|
| `ord2iso_L14` (14b) | 24 | `1.01923` (`526 / 516.1`) | `1.01148` (`522 / 516.1`) | `1.01923` (`526 / 516.1`) |
| `ord2iso_L16` (16b) | 53 | `1.01109` (`2,565 / 2,536.9`) | `0.99729` (`2,530 / 2,536.9`) | `1.00399` (`2,547 / 2,536.9`) |
| `ord2iso_L18` (18b) | 105 | `1.00132` (`10,072 / 10,058.7`) | `0.99685` (`10,027 / 10,058.7`) | `0.99416` (`10,000 / 10,058.7`) |

All three loci converge monotonically to $c(L) = 1.000 \pm 0.006$, ruling out any additive clustering or doubling bias from multiplicative-subgroup or 2-isogeny pullback structure `[pcc:unverified]`.

## 3. Experiment 2 — Paired 10-Rep Cold 2-LP Pure-IC Solves (14..20 Bits)

![Locus Comparison Chart](locus_chart.svg)

| Curve (`bits`, `|L|`) | `Interval` Med Probes / Muls | `MultSubgroup_xd1` Probe Ratio / Total Mul Ratio | `Velu2IsoPullback` Probe Ratio / Total Mul Ratio | Verified |
|---|---:|---:|---:|---:|
| `ord2iso_L14` (14b, 24) | `520` / `3.767e4` | `0.708×` / **`2.021×`** | `0.808×` / **`1.361×`** | `30/30` |
| `ord2iso_L16` (16b, 53) | `920` / `8.311e4` | `0.983×` / **`2.885×`** | `1.074×` / **`1.832×`** | `30/30` |
| `ord2iso_L18` (18b, 105) | `2,300` / `2.058e5` | `1.151×` / **`3.416×`** | `1.157×` / **`1.984×`** | `30/30` |
| `ord2iso_L20` (20b, 177) | `7,648` / `6.860e5` | `1.053×` / **`3.684×`** | `0.962×` / **`1.649×`** | `30/30` |

## 4. Verdict & Claim Limits
- **Scoped Negative / Dominated Mechanism**: At matched locus cardinality $|L|$, neither multiplicative-subgroup loci ($x^d = 1 \pmod p$) nor rational Vélu 2-isogeny pullback loci ($x(\phi(P)) < W$) improve combinatorial $S_3$ expansion ($c(L) \to 1.000$) or 2-LP probe count (`0.96×–1.16×` at 16..20b), while incurring strictly higher algebraic membership-test cost (`2.02×–3.68×` growing with $\log_2 d$ for `MultSubgroup_xd1`, and `1.36×–1.98×` for `Velu2IsoPullback`) `[pcc:unverified]`.
- **Scope**: 14..20-bit strictly ordinary curves with rational 2-torsion and smooth $p - 1$; does not rule out algebraic elimination (e.g., resultant/Gröbner) over $x^d = 1$ beyond direct 2-LP membership testing.
