# Lead — modular Néron–Tate residues for surface-lifting ECDLP (unverified)

- **Date:** 2026-12-16
- **Standing:** `[pcc:unverified]` throughout. This note mints **no** `PCC-*`
  claims. It captures a theoretical assessment handed to the session as an
  *assertion to evaluate*, not a lab-produced result. Nothing here is on the
  leaderboard, in `benchmarks/`, or in the results index, and none of it is an
  improvement over the index-calculus baseline (a reformulation is not an
  improvement).
- **Scope:** public standard curves (P-256, Curve25519) and toy/synthetic
  surfaces only. No non-public target.
- **Lane:** surface-lifting / Xedni-family theory (cf. live T-13992,
  `research/xedni_rank_controlled_relations_20261210/`; tooling in
  `docs/ecdlp-surfaces/` and `suite/src/cryptanalysis/xedni_lift.rs`).

Schematic: [`lead-neron-tate-residues-20261216.svg`](lead-neron-tate-residues-20261216.svg)
(the identity and the point at which it is blocked). PDF/PNG renders were not
produced — no `dot`/`rsvg-convert`/`pdflatex` in this session; the static SVG
stands in, consistent with the cheap-capture scope of an unverified lead.

## 1. What was handed in

An assessment of elliptic-surface lifting attacks on prime-field ECDLP,
centred on a "Zhang–Peng–Xu" (ZPX) construction and a proposed sharpening via
Néron–Tate heights taken modulo the target order. In the lab's existing
vocabulary this is the **Xedni-calculus lifting mechanism**
(`DEF-XEDNI-CALCULUS`, `crypto:docs/ecdlp-hardness-corpus/corpus-extension.json`):
lift combinations of `P` and `Q` from `E(F_p)` to global points on a curve/surface
reducing to `E`, then read a Mordell–Weil linear dependence whose reduction
reveals the discrete log.

The common identity it uses: for a generic rank-one section `W` with
`E(Q(t)) ≃ Z·W`, if arbitrary targets had global lifts `S = aW`, `T = bW`
reducing to `P̄, Q̄ = m·P̄` of prime order `n`, then under reduction-kernel /
torsion hypotheses `b − m·a ≡ 0 (mod n)`, so `m ≡ b/a (mod n)` when `a` is
invertible mod `n`.

The handed-in headline, which this note endorses `[pcc:unverified]`: the ZPX
256-bit "example" **plants** the log (it fixes `S = 5P`, `T = 13P`, so
`m = 13/5` is chosen, not recovered), and **no arbitrary-target attack on
P-256 or Curve25519 and no sub-rho asymptotic improvement is established**.

## 2. Independent numeric verification

Reproduced with an isolated interpreter (`python3 -I`) on public curve
constants; the exact script is in the appendix. **11 of 12 checkable claims
reproduced exactly; one is wrong.** `[pcc:unverified]`

| Quantity | Assessment | Reproduced | |
|---|---|---|---|
| P-256 `p mod 12` | 7 | 7 | ✓ |
| P-256 `v₂(p+1)` | 96 | 96 | ✓ |
| P-256 `p+1` smooth part `M = 2⁹⁶·7·274177·67280421310721` | — | divides `p+1` | ✓ |
| P-256 residual cofactor | 94-bit prime | 94-bit, prime (MR) | ✓ |
| P-256 `log₂ M` | 162.807 | 162.807 | ✓ |
| P-256 balanced recon. bound `log₂√(M/2)` | 80.9 | 80.9 | ✓ |
| P-256 single-fibre coverage `(2A)/n` | `2^-174` | `2^-174.1` | ✓ |
| Curve25519 `p mod 12` | 1 | 1 | ✓ |
| Curve25519 `v₂(p+1)` | 1 | 1 | ✓ |
| Curve25519 `log₂ M'` | 65.473 | 65.473 | ✓ |
| Curve25519 balanced bound | 32.2 | 32.2 | ✓ |
| **Curve25519 `p+1` residual cofactor** | **190-bit prime** | **190-bit, COMPOSITE** | **✗** |

**The error that matters `[pcc:unverified]`:** the assessment calls the
Curve25519 `p+1` leftover "`q₁₉₀`, a 190-bit prime." A Miller–Rabin
**compositeness** witness is a proof (a composite witness cannot be wrong), so
that cofactor is definitely composite. This undercuts the assessment's Lead-C
conclusion that "P-256 is substantially more favourable than Curve25519": that
comparison treats the 25519 leftover as one hard 190-bit prime. If it factors
further, the exploitable smooth modulus on the 25519 side could exceed the
stated `2^65`, narrowing the claimed gap. (`M'` itself is unaffected — it uses
only the small factors — but the "single 190-bit prime" characterisation and
the comparative verdict are overstated.) The full split was not completed this
session (Pollard rho did not crack it in the time allotted, consistent with a
product of two ~95-bit primes), so the exact factorisation remains open.

One supporting structural fact the assessment omits but which is correct and
is *why* P-256's `p+1` is unusually smooth: `274177` and `67280421310721` are
exactly the two prime factors of the sixth Fermat number `2⁶⁴+1`.

## 3. The "modular Néron–Tate residue" idea is a known obstruction, not progress

With a bilinear height pairing `B`, `B(aW,bW) = ab·c` and `B(aW,aW) = a²·c`, so
`B(S,T)/B(S,S) = b/a ≡ m (mod n)` — algebraically trivial. The proposal is to
evaluate these height residues modulo `n` from the target fibre (via a
Shioda–Tate intersection decomposition) **without** constructing the enormous
lifts or using `a, b`.

This is **circular unless that evaluation can be done without the lifts**, and
that is precisely the lab's already-catalogued obstruction `[pcc:unverified]`:

- `OBSTRUCTION-XEDNI-HEIGHT` — *canonical-height obstruction to Xedni*
  (`crypto:docs/ecdlp-hardness-corpus/corpus-extension.json`,
  refs `S-JKSST-XEDNI-2000`, `S-JKSST-LEAN-AUDIT-2026`): under the full chain
  of height/discriminant, Lang, selected-lift, scalar-reduction,
  useful-relation, subgroup/cofactor and repeated-trial hypotheses, classic
  Xedni is asymptotically *worse* than square-root attacks.
- `GAP-XEDNI-END-TO-END` — the open obligations still include "a **specified
  lift-selection algorithm**" and "a selected-point height / minimal-discriminant
  theorem". "Evaluate height residues without constructing the lifts" is one of
  these unmet obligations restated, not a discharge of it.

So Lead A is a reformulation of a known gap. It may still be worth stating as a
clean equivalence (height-residue evaluability ⇔ ECDLP, on this family), but it
is not an attack and not a measured improvement `[pcc:unverified]`.

## 4. The weaker leads (B/C/D), in brief

- **Lead B (multi-prime weak-fibre CRT + rational reconstruction):** exact and
  usable *for explicit sections*, but it does not remove the arbitrary-target
  lifting bottleneck (the weak-fibre images of unknown lifts are themselves
  unknown), and same-prime supersingular fibres cannot amplify the modulus
  beyond `p+1` `[pcc:unverified]`.
- **Lead C (same-prime supersingular specialisation):** the arithmetic is
  concrete (P-256's `p+1` smooth part is ~163 bits, giving balanced
  reconstruction to ~`2^81`), but a single fibre covers at most `(2A+1)/n ≈
  2^-174` of P-256 targets, so it is confined to planted / exceptionally
  low-height relations. The "P-256 ≫ Curve25519" ordering rests partly on the
  mis-stated 25519 factor (§2) `[pcc:unverified]`.
- **Lead D (cross-fibre diffusion as a search):** speculative; density/existence,
  not a polynomial-time algorithm, and the inter-fibre maps are not
  automatically group homomorphisms `[pcc:unverified]`.

This matches the lab's standing position that no general subexponential ECDLP
attack via index/Xedni calculus is established
(`crypto:docs/ecdlp-hardness-corpus/GALBRAITH_BOOK_AUDIT.md`, §15.9.3) and the
open bridge `GAP-XEDNI-END-TO-END` `[pcc:unverified]`.

## 5. What would turn any of this into evidence (not done here)

Only Lead A could; the decisive test is the one the assessment itself names:
on **small explicit** surfaces, implement the height-residue evaluator with its
permitted inputs restricted to the surface, `W`, and the target points — and
**audit it for circularity** (it must not internally compute `a, b`, form
`[a]W`, build the full lifted sections, or call an ECDLP oracle), determining
which Shioda–Tate terms are genuinely target-computable. Per the repository's
"Rust first" rule this belongs in `suite/src/cryptanalysis/` with the clippy
gate, a controlled-experiment preregistration, a resume checkpoint and a
benchmark record — none of which this capture performs. Rank-two and
nontrivial-torsion curves are the negative controls.

## Sources checked

- `crypto:docs/ecdlp-hardness-corpus/corpus-extension.json` —
  `DEF-XEDNI-CALCULUS`, `OBSTRUCTION-XEDNI-HEIGHT`, `GAP-XEDNI-END-TO-END`,
  `S-SILVERMAN-XEDNI-2000`, `S-JKSST-XEDNI-2000`, `S-XEDNI-EXACT-2026`.
- `crypto:docs/ecdlp-hardness-corpus/GALBRAITH_BOOK_AUDIT.md` — §15.9.3,
  no theorem of a general subexponential index/Xedni attack.
- `cryptanalysis:docs/ecdlp-surfaces/{PROTOCOL.md,REPORT.md}` — the existing
  surface-tooling lane (correctness-only, no production-curve experiment).
- `cryptanalysis:docs/audits/2026-11-19-xedni-historical-source-context.json`,
  `suite/src/cryptanalysis/xedni_lift.rs` — the committed Xedni lift tooling.

**Blocker (recorded, not worked around):** the shared `research-kb` MCP server
is not connected this session, its CLI catalog
(`research-kb/data/catalog.sqlite`) and the `crypto-autoresearcher` sibling
checkout are absent, and `crypto-autoresearcher` is out of this session's
GitHub scope, so the shared knowledge base and the ECDLP lead atlas could not
be queried. Prior art above is from the in-scope corpus only. Three literature
attributions — the specific ZPX paper, the "George" rank-one surface-lifting
equivalence, and the Bröker CM construction — were **not** corroborated in the
in-scope corpus ("George" and a surface-lifting Bröker citation have no in-scope
hit) and remain `[pcc:unverified]` pending the papers and a research-kb query.

## Appendix — reproduction

```python
# python3 -I  (public curve constants only)
def v2(n):
    k = 0
    while n % 2 == 0:
        n //= 2; k += 1
    return k
# P-256 field prime
p = 2**256 - 2**224 + 2**192 + 2**96 - 1
assert p % 12 == 7 and v2(p + 1) == 96
cof = (p + 1) >> 96
for f in (7, 274177, 67280421310721):
    assert cof % f == 0; cof //= f
assert cof.bit_length() == 94            # and Miller–Rabin: prime
# Curve25519 field prime
q = 2**255 - 19
assert q % 12 == 1 and v2(q + 1) == 1
leftover = q + 1
for f in (2, 5, 5, 79, 60824497, 213156431):
    assert leftover % f == 0; leftover //= f
assert leftover.bit_length() == 190      # Miller–Rabin: COMPOSITE (not prime)
```
