> **Provenance.** Written by a sub-agent (read-only on the repo) on
> 2026-12-04. It was requested as a Fable 5.2 agent, but its transcript shows every
> request served by claude-opus-4-8, so treat it as Opus 4.8 work while pre-registering the genus-3 point-decomposition A/B, relayed
> by the orchestrator. The orchestrator re-checked one engine-side claim (that
> `mulmods` in the weight-cap A/B is `linear_algebra.stats.mulmods`, i.e.
> LA-only; see the erratum in `../hec-weightcap-20261204/README.md`) and found
> it correct. The literature verdicts were **not** independently re-verified by
> the orchestrator; items the agent marked UNVERIFIED stay unverified. The c_J
> and C_dec constants and every predicted number are estimates, not
> measurements. `[pcc:unverified]` throughout.

# Theory / prior-art verification + quantitative pre-registration

Genus-3 hyperelliptic index calculus — true point decomposition lever.
READ-ONLY on `/home/user/cryptanalysis`. Everything engine-side is
`[pcc:unverified]` until a `bench.record/v1` says otherwise. Literature
claims below are tied to primary sources with URLs; anything I could not pull
from a primary PDF is marked UNVERIFIED.

---

## (A) Claim-by-claim verdict table

### C1 — Gaudry 2000 (Eurocrypt), original index calculus: **CONFIRMED**
- Paper: P. Gaudry, "An Algorithm for Solving the Discrete Log Problem on
  Hyperelliptic Curves", EUROCRYPT 2000, LNCS 1807, pp. 19–34.
  <https://link.springer.com/doi/10.1007/3-540-45539-6_2>
- Factor base = all degree-1 places (≈ q; Thériault states it as "P = C(F_q)",
  the rational points). Cost Õ(q²): Õ(q) relation search + Õ(q²) linear
  algebra (as restated by GTTD and the survey below).
- Beats rho (q^{g/2}) only for **g > 4 (i.e. g ≥ 5)**; the paper's own
  threshold is "faster than Rho for genus greater than 4". At **g = 3**:
  q² vs q^{3/2} → **does NOT beat rho**. Confirmed.
- The 1/g! smoothness factor: a random reduced divisor is 1-smooth (splits
  fully into degree-1 places) with prob ≈ 1/g! = 1/6 at g=3. Confirmed
  conceptually and matched empirically in-engine (§B).
- Survey corroboration (general exponent Õ(q^{2−2/g}) attributed to Gaudry):
  "Curves, Jacobians, and Cryptography" <https://arxiv.org/pdf/1807.05270>.
- Confidence: high. (Exact theorem text not pulled from the 2000 Springer PDF;
  the q² / "g>4" statements are corroborated across ≥3 secondary primaries.)

### C2 — Thériault 2003 (Asiacrypt) single large prime: **PARTLY (headline REFUTED)**
- Paper: N. Thériault, "Index Calculus Attack for Hyperelliptic Curves of Small
  Genus", ASIACRYPT 2003, LNCS 2894, pp. 75–92.
  <https://link.springer.com/doi/10.1007/978-3-540-40061-5_5>
- From Thériault's **own talk slides** (primary, IACR archive, slide "p.26"),
  the g=3 comparison row reads:
  `q^2   q^{12/7}   q^{10/7}` against rho `q^{3/2}`.
  <https://www.iacr.org/conferences/asiacrypt2003/presentation/02_02_Nicolas.pdf>
- So there are **two** variants:
  - **single large prime** = **q^{12/7} ≈ q^{1.714}** (= 2 − 2/(2g+1), g=3).
    This is **worse** than rho (q^{1.5}). → the C2 *number* is CONFIRMED.
  - **reduced factor base + large prime** (the paper's headline result):
    running time `O(g^5 · q^{2−4/(2g+1)+ε})` = **q^{10/7} ≈ q^{1.429}** at g=3,
    which **BEATS rho at g=3**.
- Therefore C2's conclusion "Thériault is still worse than rho at g=3" is
  **REFUTED**: Thériault's main result already beats rho at genus 3 (the paper
  states it "is better than the original index calculus and Rho for genus ≥ 3").
- Mechanism confirmed from slides: the smoothness test is literally "check if
  a(x) splits completely in F_q[x] … completely factor a(x)" — identical to the
  engine's `decompose(e, bound=1)`.
- Confidence: high (exponents read directly off the author's slides).

### C3 — Gaudry–Thomé–Thériault–Diem double large prime (Math. Comp. 2007): **CONFIRMED (one sub-part UNVERIFIED)**
- Paper: eprint 2004/153 <https://eprint.iacr.org/2004/153>; Math. Comp. 76
  (2007) 475–492; cyclic-class-group companion: Diem, arXiv math/0606607.
- Exponent **Õ(q^{2−2/g})**; g=3 → **q^{4/3} ≈ q^{1.333} < q^{3/2}** → genus 3
  attacked faster than rho. CONFIRMED.
- Storage **Õ(q^{1−1/g+1/g²})**. CONFIRMED (abstract).
- **Factor-base size ≈ q^{1−1/g}** (g=3 → **q^{2/3}**); relations are divisors
  with all but **at most two** places in the factor base; the two large primes
  are stored in a **graph** and recombined into full-factor-base relations by
  **cycles/trees** (difficulty = controlling tree size/depth, easier for
  imaginary Weierstraß models). CONFIRMED.
- Experiments: "for hyperelliptic curves of genus three, our first algorithm
  surpasses Pollard's Rho method even for rather small field sizes"
  (abstract). CONFIRMED qualitatively.
- **UNVERIFIED:** the *exact numeric* crossover field size / genus-3 and genus-4
  timing table — the eprint landing page exposes only the abstract and the full
  PDF did not render through the proxy. Recommend the parent pull
  eprint.iacr.org/2004/153.pdf for the exact Table.
- Confidence: high on exponent/storage/factor-base; the specific crossover q is
  UNVERIFIED.

### C4 — Diem / Diem–Thomé plane quartics (non-hyperelliptic genus 3): **CONFIRMED, and C4's exponent CORRECTED**
- Diem, "Index calculus in class groups of non-hyperelliptic curves of genus
  three" (plane quartics), 2006/2008; Diem–Thomé, J. Cryptology (2008).
  <https://eprint.iacr.org/2005/119/20050421:174335>
- **The exponent is Õ(q), NOT q^{2−2/g}=q^{4/3}.** General plane curve of degree
  d ≥ 4: **Õ(q^{2−2/(d−2)})**; a quartic has d=4 → **q^{2−2/2}=q¹**. (Survey
  <https://arxiv.org/pdf/1807.05270>.) So C4's "q^{2−2/g}-type cost" claim for
  quartics is **wrong — the true cost is better (Õ(q))**.
- Confirmed independently by Smith's ECC-2007 slide (primary):
  "Genus three / Hyperelliptic → Index calculus: Õ(q^{4/3}) [GTTD]; Non-
  hyperelliptic → Index calculus: Õ(q) [Diem]".
  <https://maths.ucd.ie/~gmg/ECC2007Talks/Smith-ECC.pdf>
- Relation construction: factor base = points of C on a line / places; relations
  from **lines through two factor-base points** (and conics), each meeting the
  quartic in d=4 points — the extra points beyond the two are the "large
  primes". (Nagao's decomposition is the hyperelliptic-side analogue.)
- **Which engine does which apply to:**
  - our **hyperelliptic genus-3** engine (`HyperellipticCurve`, `y²=f`,
    `--source jacobi`): GTTD's Õ(q^{4/3}) is the relevant ceiling; the *walk*
    and the *plain degree-1 decomposition* are the **Gaudry-original Õ(q²)**
    regime (see §B — this is the key correction to the plan).
  - our **plane-quartic** engine (`SuperellipticCurve`/`quartic.rs`,
    `shape.plane_quartic=true`, Diem line relations in `lines.rs`): Diem's Õ(q)
    is the relevant ceiling.
- Confidence: high.

### C5 — later genus-3 results: **CONFIRMED (one numeric UNVERIFIED)**
- **Smith (Eurocrypt 2008 / J. Cryptology 2009), "Isogenies and the DLP in
  genus 3":** a positive fraction of **hyperelliptic** genus-3 Jacobians are
  isogenous/mapped to **non-hyperelliptic** genus-3 curves, so Diem's **Õ(q)**
  attack transfers — dropping those hyperelliptic genus-3 instances from
  q^{4/3} toward **Õ(q)**, well under rho q^{3/2}.
  <https://link.springer.com/article/10.1007/s00145-009-9038-1>,
  <https://maths.ucd.ie/~gmg/ECC2007Talks/Smith-ECC.pdf>.
  **UNVERIFIED numeric:** the exact fraction (I recall ≈ 18.57% over F_q with q
  odd) — could not extract the number from the PDF text layer.
- **Lauter et al. time–memory trade-offs for index calculus in genus 3**
  (Microsoft Research): reduces cost further at a moderate memory increase.
  <https://www.microsoft.com/en-us/research/?p=238105>. Confirmed existence.
- **Nagao 2004** (eprint 2004/161): decomposed-divisor relation generation for
  hyperelliptic; related complexity. <https://eprint.iacr.org/2004/161>.
- **Diem (Math. Comp. 2011, arXiv math/0606607):** extends Õ(q^{2−2/g}) to all
  curves of genus g (not only hyperelliptic). Confirmed.
- Confidence: high on existence/direction; the Smith fraction is UNVERIFIED.

**Net ordering at g=3 (asymptotic exponent of q), all CONFIRMED from primaries:**
```
Gaudry-orig  q^2      (= walk + plain degree-1 decomposition regime)
Thériault-1LP  q^{12/7}=1.714
rho          q^{3/2}=1.5
Thériault reduced+LP  q^{10/7}=1.429   < rho
GTTD 2-LP    q^{4/3}=1.333             < rho
Diem quartic / Smith-isogeny  q^1      << rho
```

---

## (B) Derivations and prediction table (engine)

### Metric and baseline (what the headline number actually is)
The weight-cap evidence "mulmods" column is **LA mulmods only**
(`linear_algebra.stats.mulmods`; see `cap_ab.sh` — the printed field is
`st['mulmods']`, not a total). Relation-collection work is reported as
`group_ops`, in a different unit, and is **not** in that number. I therefore
pre-register two metrics: **(i) LA mulmods** (engine headline, apples-to-apples
with the baseline) and **(ii) estimated total mulmods** (LA + collection, with
stated c_J uncertainty).

Walk (cap=0) baseline LA mulmods, from
`suite/docs/highgenus/evidence/hec-weightcap-20261204/README.md`:
nb34 **3.06e7**, nb36 **1.05e8**, nb38 **3.54e8**. Dense-core columns 0 / 611 /
936 (the core, hence the cubic blow-up, only switches on at nb≥36).

### Engine constants (read from code + a tiny JSON, not re-derived)
- Factor base, `bound=1` degree-1 places ≈ q. Measured q=4397 → **4214**
  (0.958 q). Use F₁ ≈ q.
- 1-smoothness yield p_dec: predicted **1/g! = 1/6 = 0.167**; measured
  `walk.smooth_rate` 0.144 / 0.194 (two instances). Use **0.15 ± 0.02**.
  Trials/relation ≈ 1/p_dec ≈ **6.7**.
- Wiedemann cost (`sparse.rs`): the over-determined (slack) path uses normal
  equations `AᵀDA`, `per = 2·nnz + live` per apply; sequence does 2·dim applies,
  evaluation ≈ dim applies → **≈ 6·(g+2)·n²** mulmods, n = fb rows, nnz/row =
  g+2 = 5. g=3 → **30 n²**. (Square path would be ≈ 3·(g+2)·n² = 15 n².)
- Decompose per trial: factor the cubic u(x) over F_q (DDF: x^q mod u costs
  ≈ log₂q poly-mults of deg<3, each ~ (2g)²; plus EDF). **C_dec ≈ 4·10²–10³
  mulmods**, call it 430 ± 300. Drawing R: with the plan's incremental sampling
  ≈ **1 group add/trial** (c_J mulmods); naïve fresh a·D₁+b·D₂ would be
  ~2·log₂N group adds/trial and is a cost risk (flagged).
- c_J (mulmods per genus-3 Cantor add): **UNVERIFIED — not reported in JSON.**
  Estimate **150 ± 80** (generic Cantor g=3). Recommend the parent instrument it.
- q = 2^{nb/3}: nb34→2580, nb36→4096, nb38→6502.

### Arm 1 — plain degree-1 decomposition (FB ≈ q)
LA = 30 q². Collection ≈ 6.7 q·(c_J + C_dec) ≈ 6.7 q·580 ≈ 3.9e3·q.
Full-rank requires ≈ q + slack relations (fb ≈ q distinct columns).
**Key theory point (corrects the plan):** a ~q-sized factor base is the
**Gaudry-original Õ(q²)** regime, *not* the Õ(q^{4/3}) regime. The plan's line
"this is where Gaudry's Õ(q^{2−2/g})=Õ(q^{4/3}) lives" is **incorrect**:
q^{4/3} requires the GTTD **double-large-prime** method with the **smaller
q^{2/3}** factor base. So Arm 1 can at best beat the in-engine *walk*; it
**cannot beat rho at g=3** at any size (both are q²-class vs q^{1.5}).

### Arm 2 — double-large-prime (FB = q^{2/3} subset, ≤2 large primes, cycles)
The engine already supports this: `ic.rs` LargePrimes "covers the single and
double large-prime variations without a cycle search" (extra columns + sparse
elimination of singletons). F = q^{2/3}: nb34→188, nb36→256, nb38→345.
LA ≈ 30 F² = 30 q^{4/3}. Collection ≈ (raw relations) ≈ Õ(q^{2−2/g}) = Õ(q^{4/3})
trials × ~580 mulmods ⇒ collection-dominated, total ≈ **Õ(q^{4/3})** — the real
sub-rho regime.

### Matched rho (engine model, `rho_expected_ops`)
rho_ops = √(πN/2)/√m, N≈q³, m=1 here. In mulmods ×c_J(=150):
nb34 1.64e5→**2.5e7**; nb36 3.29e5→**4.9e7**; nb38 6.57e5→**9.9e7**.
(Note: the walk LA already *exceeds* matched rho at nb36/38 — consistent with
q² > q^{1.5}.)

### Prediction table (mulmods; ranges from c_J 70–230, C_dec 130–730, p_dec ±0.02)

| nb | q | **walk LA** (measured) | matched rho | **Arm1 LA** =30q² | Arm1 total | **Arm2 LA** =30q^{4/3} | Arm2 total ≈ coll |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 34 | 2580 | 3.06e7 | 2.5e7 (1.2–3.8e7) | 2.0e8 | 2.1e8 (2.0–2.4e8) | 1.1e6 | 2.0e7 (0.9–3.5e7) |
| 36 | 4096 | 1.05e8 | 4.9e7 | 5.0e8 | 5.2e8 | 2.0e6 | 4.0e7 |
| 38 | 6502 | 3.54e8 | 9.9e7 | 1.3e9 | 1.33e9 | 3.6e6 | 7.0e7 |
| 40 | 10321 | ~1.2e9 (extrap) | 2.0e8 | 3.2e9 | — | 6.3e6 | 1.3e8 |
| 42 | 16384 | ~4.0e9 (extrap) | 3.9e8 | 8.1e9 | — | 1.1e7 | 2.3e8 |

### Predicted crossovers (falsifiable)
1. **Arm1 LA vs walk LA:** Arm1 is 6.5× / 4.8× / 3.6× *worse* at nb34/36/38.
   Ratio shrinks ≈ 0.47 per +2 nb (walk dense-core cubic grows ~3.4×/2nb;
   30q² grows ~1.6×/2nb). **Predicted Arm1-beats-walk crossover ≈ nb 41–42**
   (q≈13k–16k). Below that, Arm1 is a **measured negative vs the walk**.
   *Refuted if:* measured Arm1 LA at nb38 < 3.54e8, or Arm1 beats walk at ≤nb38.
2. **Arm1 vs rho:** **never at g=3** (q²-class). Report the gap (Arm1/rho ≈ 8×,
   10×, 13× and growing) as distance remaining.
   *Refuted if:* measured Arm1 total < matched rho at any nb — would overturn the
   q² scaling and is not expected.
3. **Arm2 vs rho:** Arm2 total ≈ Õ(q^{4/3}) sits at ~0.8× / 0.8× / 0.7× of rho
   at nb34/36/38 in the central estimate, i.e. **near parity, possibly just
   under**, with wide bands. **Predicted sustained Arm2-beats-rho crossover
   ≈ nb 38–44** once the q^{4/3} vs q^{3/2} gap overcomes the collection
   constant. *Refuted if:* measured Arm2 total > matched rho and the
   total/rho ratio is flat or rising across nb34→nb42 (would indicate the
   constant, not the exponent, dominates at reachable q).
4. **Honesty flag:** at these tiny q the asymptotic ordering is only ~1 decade
   of range; the central estimate for Arm2 depends on C_dec and c_J, which are
   UNVERIFIED. The likeliest honest outcome of a plain-Arm1 A/B is a **measured
   negative vs the walk below nb40**; Arm2 is the only arm with a real shot at
   rho and is where measurement effort should go.

---

## (C) Recommended A/B design

Common: `--source jacobi` (known-answer), `--no-fold`, g=3 hyperelliptic,
median of ≥3 seeds per cell, every relation + planted log verified, seeds frozen
per `docs/experiment-seeds.md`, report mean row weight, collection mulmods,
collection group_ops, LA mulmods, total, wall, **and gap to matched rho**.

- **Arm A = walk baseline** (cap=0), the current IC.
- **Arm B1 = plain decomposition:** FB = all degree-1 (`bound=1`); slack =
  max(32, 0.01·|FB|); Wiedemann solver (force the iterative path, *no* dense
  core); trial cap = 30·|FB|/p_dec with kill-on-OOM. **Sizes nb = 34, 36, 38,
  40, 42** to straddle the predicted nb41–42 walk crossover. Expect B1 < walk
  only at nb≥41.
- **Arm B2 = double-large-prime (priority):** FB restricted to a q^{2/3}-sized
  degree-1 subset, remaining degree-1 places admitted as large primes (≤2/row)
  via the existing `LargePrimes` column mechanism; Wiedemann on the reduced
  matrix. **Sizes nb = 34 … 44.** This is the arm that can reach sub-rho; design
  the A/B so B2, not B1, is the headline comparison.
- Parameter knobs to pre-register: FB fraction α (B2: start α=2/3; also try 0.6,
  0.7 to find the empirical optimum since the q^{4/3} optimum assumes asymptotic
  constants), large-prime bound = 1 (degree, i.e. degree-1 off-base places),
  trial slack 1–2%, Wiedemann seed sweep (3).

---

## (D) Everything UNVERIFIED (do not quote as fact)
1. GTTD exact numeric genus-3/4 crossover field size and timing table (only the
   qualitative "even for rather small field sizes" confirmed; pull
   eprint.iacr.org/2004/153.pdf).
2. Smith's exact fraction of hyperelliptic genus-3 curves reachable by the
   isogeny (≈18.57% is memory, not confirmed from the PDF text).
3. Gaudry 2000 exact theorem statement incl. the explicit g! constant (q² and
   "g>4" corroborated via secondaries only).
4. Engine **c_J** (mulmods per Jacobian add) — not in JSON; estimated 150±80.
   All matched-rho-in-mulmods and Arm totals scale linearly with it.
5. Engine **C_dec** (mulmods per decompose trial) — estimated 430±300 from the
   DDF cost model, not measured.
6. The prediction-table rho values depend on #4; Arm2 totals depend on #4,#5.
7. Whether the engine's `LargePrimes` singleton-elimination genuinely realises
   the GTTD q^{2/3} / q^{4/3} scaling (code comment claims it; unmeasured).
8. nb40/42 walk LA are **extrapolations** (3.4×/2nb), not measured.
