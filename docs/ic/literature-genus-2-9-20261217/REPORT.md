# Published index calculus for curve genera 2–9

17 December 2026. Literature review for defensive selection of Jacobian groups over finite fields.

[Download the illustrated PDF](REPORT.pdf).

## Question and scope

What published index calculus bounds apply to discrete logarithms in the degree-zero class group of a curve of genus 2 through 9 over `F_q`, and what should a defender check before selecting parameters?

The main comparison fixes the genus while `q` grows. A curve means a smooth, projective, geometrically irreducible curve. A plane model used by an algorithm may be singular while remaining birational to that curve. The table gives **published algorithmic upper bounds**, up to logarithmic factors, and their hypotheses. It gives neither a lower bound on attack cost nor certified security bits for a particular curve. No curve, subgroup, experiment, or new algorithm was evaluated in this review.

## Evidence and interpretation

Diem proved an expected-time `Õ(q^(2−2/g))` index calculus for the degree-zero class group of **every fixed genus `g ≥ 2`** [D11]. It generalizes the double-large-prime hyperelliptic line of work [G00, T03, GTTD07, N07]. The expectation is over the algorithm's random choices. Diem's general theorem is the source of the second column below, including its applicability to non-hyperelliptic curves.

A plane presentation can give a lower upper bound. For every non-hyperelliptic genus-3 curve, the canonical plane quartic gives an expected-time `Õ(q)` algorithm [D12, Theorem 1]. For a plane model of fixed degree `d ≥ 4` with a line whose divisor consists of `d` **distinct `F_q`-rational points**, Diem proved `Õ(q^(2−2/(d−2)))` [D12, Theorem 2]. The paper also proves this bound for reflexive plane models [D12, Theorem 4]. Its earlier plane-model algorithm was heuristic [D06]. The genus-3 study [DT08] supplied experimental evidence before the proof [D12, pp. 644–645]. The plane-model entries below are conditional except for the non-hyperelliptic genus-3 result.

Pollard rho takes order `√r` group operations for a subgroup of order `r` [P78]. The rho exponents below assume only the illustrative case `r` on the order of `q^g`. Defenders must replace this with the **actual subgroup order**. The exponents compare growth in `q`, not real-world running time. Unknown constants, memory, relation collection, linear algebra, preprocessing, and the chosen subgroup all affect a concrete estimate.

![Diagram of the theorem scopes and plot of derived exponents for genera 2–9. The plane-model marks require the stated model hypotheses.](scope-and-exponents.svg)

The [editable figure source](scope-and-exponents.py) generates the [vector figure](scope-and-exponents.svg) and its [print version](scope-and-exponents.pdf). Every plotted exponent is derived by substituting the shown genus or degree into the published formulas [D11, D12] or into `√r` with `r ≈ q^g` [P78]. The points are not measured costs. The left panel shows which hypothesis selects each published theorem.

| Genus `g` | General `q` exponent [D11] | Rho `q` exponent if `r ≈ q^g` [P78] | Plane-model `q` exponent [D12] |
| ---: | ---: | ---: | :--- |
| 2 | 1 | 1 | No stronger degree-4 entry |
| 3 | 4/3 | 3/2 | 1 for every non-hyperelliptic curve |
| 4 | 3/2 | 2 | 4/3 if degree 5 is suitable |
| 5 | 8/5 | 5/2 | 4/3 if degree 5 is suitable |
| 6 | 5/3 | 3 | 4/3 if degree 5 is suitable |
| 7 | 12/7 | 7/2 | 3/2 if degree 6 is suitable |
| 8 | 7/4 | 4 | 3/2 if degree 6 is suitable |
| 9 | 16/9 | 9/2 | 3/2 if degree 6 is suitable |

“Suitable” in the table means the explicit split-line hypothesis of [D12, Theorem 2] or the reflexivity hypothesis of [D12, Theorem 4]. Degree 5 is only a **possible** plane-model degree for genera 4–6, and degree 6 is only a **possible** degree for genera 7–9. The arithmetic genus of a degree-`d` plane curve is `(d−1)(d−2)/2`, so a model in these rows may need singularities. Its existence and the theorem's hypotheses require a check for the candidate curve. Characteristic 2 requires care because [D12, p. 641] notes that no plane model is reflexive there. The explicit split-line theorem remains a separate condition.

## Defensive recommendations by genus

These are screening steps inferred from the published bounds, not approved parameters. In every row, compute and factor the actual Jacobian order, select and verify a large-prime subgroup, account for the cost of computing its discrete logarithms, and check for maps or decompositions that transfer the target to a smaller group. Compare a concrete rho estimate with concrete index-calculus relation and linear-algebra costs. The field size or the total Jacobian order alone does not establish the cost of a discrete logarithm in the selected subgroup.

### Genus 2

Use `Õ(q)` as the general index-calculus screening bound and compare it with `√r`. The exponents tie when `r ≈ q²`, so a claim that genus 2 automatically gains security from the Jacobian's roughly `q²` size is unsupported [D11, P78]. Include double-large-prime variants in concrete costing [GTTD07, N07]. Test the candidate's Jacobian for a decomposition or transfer to lower-dimensional groups before relying on a large subgroup. Gaudry and Thériault provide the hyperelliptic algorithmic background [G00, T03].

### Genus 3

Record whether the curve is hyperelliptic. The general `Õ(q^(4/3))` bound applies to both types [D11]. A **non-hyperelliptic** genus-3 curve additionally has the proved `Õ(q)` plane-quartic bound [D12]. Treat that distinction as a parameter-selection input, and cost double-large-prime collection and linear algebra for a hyperelliptic candidate [GTTD07]. The earlier non-hyperelliptic study [DT08] is evidence about that model family, while [D12] supplies the general theorem.

### Genus 4

Screen against `Õ(q^(3/2))` [D11]. Search the candidate's known presentations for a degree-5 plane model, then verify the split-line or reflexivity condition before applying the conditional `Õ(q^(4/3))` bound [D06, D12]. For a hyperelliptic candidate, retain the historical hyperelliptic index-calculus line as relevant implementation context [G00]. Do the cost comparison in the selected prime-order subgroup.

### Genus 5

Screen against `Õ(q^(8/5))` [D11]. Check whether a birational degree-5 plane model satisfies [D12]'s condition, which would change the exponent used in the screen to `4/3`. The earlier plane algorithm [D06] explains why model degree matters, and [G00] covers the hyperelliptic branch. Require a separate concrete estimate for preprocessing and matrix solving.

### Genus 6

Screen against `Õ(q^(5/3))` [D11]. In particular, identify smooth plane quintics and verify the condition behind the `Õ(q^(4/3))` plane bound before choosing `q` [D06, D12]. Other genus-6 models still need their own presentation check. For hyperelliptic models, include the index-calculus lineage beginning with [G00] in the concrete comparison.

### Genus 7

Screen against `Õ(q^(12/7))` [D11]. A suitable degree-6 plane model would supply a conditional `Õ(q^(3/2))` bound [D06, D12]. Verify the model, its line or reflexivity condition, and the subgroup actually used. The hyperelliptic line [G00] remains relevant when that is the candidate's curve type.

### Genus 8

Screen against `Õ(q^(7/4))` [D11]. Check for a suitable degree-6 plane model and, if present, include `Õ(q^(3/2))` in the concrete comparison [D06, D12]. Evaluate the factor-base and linear-algebra memory requirements for the proposed field and subgroup, especially when precomputation could be shared across targets. Include [G00] for a hyperelliptic candidate.

### Genus 9

Screen against `Õ(q^(16/9))` [D11]. If a suitable degree-6 plane model exists, use the conditional `Õ(q^(3/2))` bound as another attack estimate [D06, D12]. Verify subgroup order and transfer structure, then price relation collection, storage, and linear algebra at the candidate's actual `q`. Hyperelliptic presentations retain the historical context of [G00].

## Limits of this review

Large-genus subexponential results do not automatically supply a fixed-genus asymptotic for any single row. Enge's proved high-genus hyperelliptic result assumes `g ≥ θ log q` for a positive constant `θ` [E02]. The older large-genus result [ADH94] is also contextual. As `q` grows with any fixed `g` from 2 to 9, that condition eventually fails. Both papers matter when studying a family where genus grows with the field.

No numerical security level follows from the exponent table. The review does not certify a standard curve or claim a new index-calculus method. The repository's [index-calculus baseline](../BASELINES.md) and [higher-genus results](../../../suite/docs/highgenus/RESULTS.md) describe laboratory measurements on specified instances. This review adds no measured row or new curve edge, so their existing graphs and records were checked and left unchanged.

## Source checks and references

The full text of [D12] was checked at its published PDF, including Theorems 1–4 and its discussion of [D06] and [DT08] on pp. 640–645. The publisher abstracts for [D11], [GTTD07], and [E02] were checked through their DOI metadata, including their stated complexity and scope. The bibliographic metadata and titles of [G00], [T03], [N07], [D06], [DT08], [ADH94], and [P78] were checked through Crossref, and [D12]'s reference list was used to corroborate the earlier works. Full text for those latter works was unavailable from this workspace, so no detailed theorem claim here rests on those titles alone. The repository's `research-kb` executable and catalog were unavailable in this workspace. That absence was not treated as evidence that prior work is absent.

The editable figure and PDF can be rebuilt from this directory with `python3 scope-and-exponents.py` and `pandoc REPORT.md --from=gfm --lua-filter=pdf-figure.lua --pdf-engine=xelatex -V geometry:margin=0.7in -V fontsize=10pt -V mainfont='DejaVu Sans' -V monofont='DejaVu Sans Mono' -o REPORT.pdf`. The checked build used Python 3, Matplotlib 3.10.8, Pandoc 3.1.11.1, and XeLaTeX.

- **P78**. J. M. Pollard, “Monte Carlo methods for index computation (mod p),” *Mathematics of Computation* 32 (1978), 918–924. [DOI](https://doi.org/10.1090/S0025-5718-1978-0491431-9).
- **ADH94**. L. M. Adleman, J. DeMarrais, and M.-D. Huang, “A subexponential algorithm for discrete logarithms over the rational subgroup of the Jacobians of large genus hyperelliptic curves over finite fields,” *EUROCRYPT 1994*, 28–40. [DOI](https://doi.org/10.1007/3-540-58691-1_39).
- **G00**. P. Gaudry, “An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves,” *EUROCRYPT 2000*, 19–34. [DOI](https://doi.org/10.1007/3-540-45539-6_2).
- **E02**. A. Enge, “Computing discrete logarithms in high-genus hyperelliptic Jacobians in provably subexponential time,” *Mathematics of Computation* 71 (2002), 729–742. [DOI](https://doi.org/10.1090/S0025-5718-01-01363-1).
- **T03**. N. Thériault, “Index Calculus Attack for Hyperelliptic Curves of Small Genus,” *ASIACRYPT 2003*, 75–92. [DOI](https://doi.org/10.1007/978-3-540-40061-5_5).
- **D06**. C. Diem, “An Index Calculus Algorithm for Plane Curves of Small Degree,” *ANTS VII* (2006), 543–557. [DOI](https://doi.org/10.1007/11792086_38).
- **GTTD07**. P. Gaudry, E. Thomé, N. Thériault, and C. Diem, “A double large prime variation for small genus hyperelliptic index calculus,” *Mathematics of Computation* 76 (2007), 475–492. [DOI](https://doi.org/10.1090/S0025-5718-06-01900-4).
- **N07**. K. Nagao, “Index calculus attack for Jacobian of hyperelliptic curves of small genus using two large primes,” *Japan Journal of Industrial and Applied Mathematics* 24 (2007), 289–305. [DOI](https://doi.org/10.1007/BF03167541).
- **DT08**. C. Diem and E. Thomé, “Index Calculus in Class Groups of Non-hyperelliptic Curves of Genus Three,” *Journal of Cryptology* 21 (2008), 593–611. [DOI](https://doi.org/10.1007/S00145-007-9014-6).
- **D11**. C. Diem, “On the discrete logarithm problem in class groups of curves,” *Mathematics of Computation* 80 (2011), 443–475. [DOI](https://doi.org/10.1090/S0025-5718-2010-02281-1).
- **D12**. C. Diem, “On the discrete logarithm problem for plane curves,” *Journal de Théorie des Nombres de Bordeaux* 24 (2012), 639–667. [DOI](https://doi.org/10.5802/JTNB.815). [Full text](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.815.pdf).
