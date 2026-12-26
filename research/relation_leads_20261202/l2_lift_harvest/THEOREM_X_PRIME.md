# Theorem X′: lifts cannot add factor-base relations beyond the short ones that already hold

Status: paper proof, **not machine-checked**, `[pcc:unverified]`. This
extends Theorem X of crypto
`research/prime_leads_chase_20261113/L4-lifting/PROOF.md` (cited below as
"PROOF"). Its remark (b) covers relations that must involve a masked point,
but not relations among fixed factor-base points alone. This note closes
that gap. It reuses PROOF's notation, its hypothesis H1, and its Lemmas 1–3.

## Setting

- **Group.** G_q ⊂ E(F_p) is cyclic of prime order q with generator P.
- **Factor base.** F = {F_1, …, F_r} ⊂ G_q is fixed, with unknown logs
  u_j = log_P F_j. For the averaged statement below, the u_j are i.i.d.
  uniform on Z/q. This is the usual heuristic for a structured base such as
  small abscissae.
- **Lifts.** A lift is (K, 𝔭, E'/K, ι) as in PROOF §0, with H1:
  q ∤ #E'(K)_tors. It comes with points P'_i ∈ E'(K), i ∈ J ⊂ {1..r}, and
  red P'_i = ι F_i. Several lifted points may share one factor-base index;
  the argument is unchanged.
- **Bounds.** A lift is *(S, ρ₀)-bounded* when rank⟨P'_i⟩ ≤ S and
  ρ = max ĥ(P'_i)/λ(⟨P'_i⟩) ≤ ρ₀. Set C = (γ_S ρ₀)^{S/2} and assume C < q.
- **Relations.**
  - A *lift relation* is n ∈ Z^J with Σ n_i P'_i ∈ E'(K)_tors.
  - Its reduction is the vector m ∈ Z^r (zero off J).
  - V ⊂ F_q^r is the F_q-span of the reductions mod q of all lift relations,
    over every lift in an arbitrary (finite) family 𝓛 of (S, ρ₀)-bounded
    lifts.
- **Short relations.** R_F(C, S) = { m ∈ Z^r \ {0} : |m|_∞ ≤ C,
  |supp m| ≤ S + 1, Σ m_j u_j ≡ 0 (mod q) } / ±. These are the short
  relations that hold in G_q.

## Statement

**Theorem X′.** Under H1 and C < q:

(a) V ⊆ span_{F_q} R_F(C, S), for every family 𝓛, however many lifts it
holds and however they were chosen, including adaptively.

(b) If the u_j are i.i.d. uniform, then E[dim V] ≤ E|R_F(C,S)| = |M_r(C,S)|/q,
where |M_r(C,S)| = Σ_{s=0}^{S} C(r, s+1)((2C+1)^{s+1} − 1)/2.

(c) Hence Pr[dim V ≥ r − 1] ≤ |M_r(C,S)| / (q(r − 1)). An index calculus
on F needs dim V ≥ r − 1 relations among the factor-base columns, plus one
involving the target.

## Proof

Fix one lift with points P'_i, i ∈ J, |J| = k, and let s = rank⟨P'_i⟩ ≤ S.
Let Λ = {n ∈ Z^k : Σ n_i P'_i ∈ tors}, a lattice of rank k − s.

1. **A basis.** Choose I ⊂ J, |I| = s, with the P'_i (i ∈ I) independent
   modulo torsion. Write A for the s × k coordinate matrix of the P'_i in a
   Z-basis of the span modulo torsion, as in PROOF Lemma 3.
2. **Short Cramer vectors.** For each j ∈ J \ I, PROOF Lemma 3 on I ∪ {j}
   gives m^(j) ∈ Λ. It is supported on I ∪ {j}, its j-coordinate is
   ±det A_I ≠ 0, and |m^(j)|_∞ ≤ C.
3. **Every relation is a combination of them, up to the factor det A_I.**
   Take any n ∈ Λ. The vector det(A_I)·n − Σ_{j∉I} (±n_j) m^(j) lies in Λ
   and vanishes off I. The points in I are independent modulo torsion, so
   it is 0. Hence det(A_I)·Λ ⊆ ⟨m^(j) : j ∉ I⟩_Z.
4. **The factor is a unit mod q.** By Hadamard and Minkowski, as in PROOF
   Lemma 3, 0 < |det A_I| = vol/covol ≤ C < q. So det A_I is a unit mod q,
   and Λ ⊗ F_q = span_{F_q}{m^(j) mod q}.
5. **The Cramer vectors are short relations that hold.** By PROOF Lemma 2
   (which uses H1), each m^(j), read as a vector on the factor-base indices,
   satisfies Σ m^(j)_i u_i ≡ 0 (mod q). It has |m^(j)|_∞ ≤ C and support
   ≤ s + 1 ≤ S + 1. If some indices of J coincide, add the coefficients;
   the sum is still short in ∞-norm up to the multiplicity, which only
   enlarges C by that factor. So m^(j) ∈ R_F(C, S).
6. **All lifts together.** Taking the union over the lifts in 𝓛 gives (a).

For (b): dim V ≤ |R_F(C, S)|. Each nonzero m with |m|_∞ ≤ C < q is
≢ 0 (mod q). So PROOF Lemma 1 (with uniform u) gives
Pr[Σ m_j u_j ≡ 0] = 1/q. Summing over the |M_r(C,S)| vectors, taken
up to ±, gives the bound.

(c) is Markov's inequality. ∎

## What it means for "lifting to find relations"

- **Lifting only decodes relations that already hold.** Lifting cannot
  manufacture factor-base relations. Everything a bounded family of lifts
  can ever supply, in any number, lies in the span of the short relations
  that already hold in G_q. So lifting is at best a *decoder* for short
  relations, which is the same situation as PROOF Remark F2 for targets.
  The decoding rate per lift is an arithmetic question that this theorem
  does not answer; the L2 experiment measures it.
- **The counting threshold.** dim V ≥ r − 1 requires
  C(r, S+1)(2C+1)^{S+1} ≳ 2q(r − 1), that is r^S (2C+1)^{S+1} ≳ q (S+1)!.
  - **Rank-1 lifts (S = 1):** r ≳ q/C². This is more than √q unless
    C ≳ q^{1/4}, i.e. points of height ~ √q·λ, which have exponentially
    many digits. Linear algebra on r > √q columns already costs more than
    rho.
  - **Rank-2 lifts (S = 2):** r ≳ √(6q/(2C+1)^3), which is √q up to
    polylogarithmic factors when ρ₀ is polylogarithmic. Sparse linear algebra
    on r columns then costs about r² ≈ q/polylog, far above rho's √q. So
    lifts of rank at most 2 cannot feed an index calculus that beats rho,
    even if the relations cost nothing.
  - **S ≥ 3:** counting alone no longer excludes it (r ~ q^{1/S}). As in
    PROOF §4, the exclusion then rests on how often lifts *realise* the
    existing short relations, and that rate is the measured quantity.
- **The relevant lift shape.** The two-point Weierstrass lifts of the L2
  experiment have a harvest span of rank at most |T|, and |T| ≤ 4 was the
  largest harvest observed. Rank deficiency there is exactly a short
  relation of support at most 4. These are the relations Theorem X′ says
  are the only ones available.
