# Compatible torsion-lift / p-adic Miller-cocycle protocol

Protocol `EXP-PRIME-TORSION-MILLER-GAUGE-20261220-V1`, frozen before candidate outcomes. This is the
non-additive successor to the Coleman–Lie gauge screen. It tests the real Miller-cocycle primitive from
`IDEA-20261017-e3a6f1`, including the previously unrun K1/K2 identities, on compatible prime-to-`p` torsion
lifts. It does not reopen local formal-log ratios or the owner-excluded tensor paper.

## Prior-art boundary

The lab atlas already records the following results; this experiment does not claim them as new:

- `LEAD-EXO-padic-jet-canonical-lift` and `LEAD-TRF-padic-canonical-section`: prime-to-`p` torsion lifts
  are unique and homomorphic, and additive formal-log/Smart functionals vanish on them.
- `crypto:research/prime_ic_leads_20261110/jet_exit/README.md`: a CRT scalar constructs the torsion section;
  its higher coordinate digits were generic on the tested Kummer/Dickson bases.
- `crypto:research/prime_field_transfer_goal_20261116/round-02/RESULT.md`: an independent Newton/division-
  polynomial implementation certified local torsion lifts and their scalar compatibility.
- `LEAD-TRF-mov-small-embedding-degree` and `LEAD-TRF-second-torsion-direction`: extraction with an
  independent torsion point and a reduced Weil/Tate pairing is MOV/Frey–Rück; the required second torsion
  direction has the same embedding-degree boundary.
- `LEAD-EXO-miller-pairing-cocycle` and `LEAD-TRF-miller-cocycle-nonhom-transfer`: earlier screens used
  assumed or different Miller values and explicitly did **not** test K1/K2. That is the gap tested here.

The KB executable and catalog are unavailable in this runtime. Sources checked directly are the atlas rows
above, `IDEA-20261017-e3a6f1`, the cited primary lab reports, `suite/src/cryptanalysis/eds_tate.rs`, and
`weak_curves/{mov,fpk}.rs`. No novelty or absence claim rests on a failed KB query.

## Mathematical question

Let `E/F_p` have good reduction, let `P` have odd prime order `r`, with `p != r`, and use the integer lift
of the short-Weierstrass coefficients to `Z/p^nZ`. For every `Q in <P>`, construct the unique `r`-torsion
lift `Q~`. Set `phi_n = p^(n-1)(p-1)` and require `gcd(r, phi_n)=1`. For a normalized Miller function
`f_{r,P~}` with divisor `r(P~)-r(O)`, define at nonsupport points `R~`

`T_n(R~) = f_{r,P~}(R~)` and `U_n(R~) = T_n(R~)^e`, where `e*r = 1 mod phi_n`.

The `r`-th root is unique in `(Z/p^nZ)^*`. Reduction modulo `p` gives the finite-field primitive in the
original proposal. The question is whether compatible lifts and their higher `p`-adic digits turn this
non-additive value into a charged scalar extractor without constructing an embedding-degree extension.

Test the two proposed identities exactly:

1. **K1 cocycle:** away from the frozen support exclusions,
   `U_n(R)U_n(S)/U_n(R+S) = +/- g_{R,S}(P~)`, where `g` is the line-through-`R,S` divided by the vertical
   line at `R+S`. One global sign is selected from the first valid development pair and must then remain
   fixed for every pair and precision.
2. **K2 EDS form:** let `W_k` be the normalized elliptic divisibility sequence at `P~`, and
   `rho_k = W_(k-1)/W_k`. The proposal's constants are reparameterized without approximation as
   `D = (U_3*rho_2)/(U_2*rho_3)` and `c = U_2/(rho_2*D^2)`. The test is
   `U_k = c*rho_k*D^k` for every `k=2,...,r-1`, first modulo `p` and then modulo `p^n`.
   This is exactly the proposed `c*rho_k*C^(k/r)` form under `D=C^(1/r)`.

A passing identity is a structural certificate, not an ECDLP recovery. The scalar-extraction gate is an
explicit evaluator for `rho_d` from `(P,Q=[d]P)` with no scalar input and total cost `o(sqrt(r))`. Supplying
`rho_d` from evaluator custody is an oracle control only.

## Fixed inputs and coordinate custody

Development fixture, separate from the frozen panel:

- `E/F_7: y^2=x^3+3`, `#E=r=13`, `P=(1,2)`, precisions `n=1,4`.

Frozen panel:

- `E/F_67: y^2=x^3+3x+5`, `#E=r=53`, `P=(1,3)`, precisions `n=1,6`.
- The evaluator generates every `d=1,...,52`, retains `(d,Q)` in evaluator custody, and passes only curve
  coordinates to the lift/Miller routine. Every reported recovery claim would require independent `[d]P=Q`
  replay. This protocol expects certificates and gauge outcomes, not a scalar-recovery claim.
- `d=1` is a declared Miller-support degeneracy because `f_{r,P}(P)=0`; it is retained as such and is not
  counted as an arithmetic failure. K2 evaluates `d=2,...,52`.
- K1 enumerates every ordered `a,b in 2,...,r-2` with `c=a+b mod r` in `2,...,r-2`. All other pairs are
  reported as support exclusions. No outcome-dependent pair filtering is allowed.
- The public formal compatibility control is `d=5`; its scalar may be used only by the auditor, never as a
  coordinate-only recovery input.

There is no randomized target, curve, pairing point, or solver choice. The alternative-lift control uses the
deterministic perturbation `delta=(x+y+1) mod p`; no PRNG is consulted. `TORSION-MILLER-SEEDS.json` records
this no-randomness design.

## Torsion-section construction and certificates

For precision `n`, let `q=p^(n-1)` and `u=q*(q^(-1) mod r)`. Start with an affine Hensel lift `X` and compute
`s(X)=[u]X` with complete Renes–Costello–Batina projective formulas over `Z/p^nZ`. Certify all of the
following independently of the Miller routine:

1. the normalized section point reduces to the input coordinates modulo `p`;
2. it satisfies the lifted curve equation modulo `p^n`;
3. `[r]s(X)` is the identity modulo `p^n`;
4. the section from the deterministic alternative affine Hensel lift is projectively identical;
5. for the public `d=5` control, `s([5]P)=[5]s(P)` exactly;
6. malformed coordinates and the amended fixed non-`r`-torsion control `E/F_11:y^2=x^3+x+1`,
   `R=(1,5)`, declared order `r=7`, are rejected by the reduction/order certificate rather than
   silently normalized. Amendment 01 records why `(1,5)` replaces the original order-7 point `(0,1)`.

For the compatible torsion lift, the old saturated formal logarithm is `log([r]Q~)=log(O)=0`; the abelian
`1/r` normalization is also zero. No `0/0` ratio may be emitted as a candidate. This control supersedes the
previously considered Newton implementation: the lab's CRT and Newton constructions already establish the
same local section, so this experiment spends its new work on the non-additive Miller stage.

## Exact work accounting and limits

Use native Rust and arbitrary-precision integers modulo `p^n`. Count ring additions/subtractions,
multiplications, inversions, complete-group doublings/additions, Miller line steps, root-exponentiation
multiplications, and EDS recurrence steps. Keep setup, all-target Miller evaluation, K1, K2, and auditor-only
EDS work separate. Do not report wall time as a benchmark.

The direct EDS recurrence computes `rho_d` with `d` as input. Its presence in K2 is therefore a charged
known-index control. Testing every candidate index costs at least `r-2` candidate evaluations and is above
the `sqrt(r)` target before Miller/root work. A fast net evaluation still requires the index `d`; it is not a
coordinate-only selector.

If an oracle supplies `rho_d`, K2 leaves a multiplicative-group DLP after division by `c*rho_d`. Charge that
DLP separately and include its bounded-exponent verification. A generic solver remains `Theta(sqrt(r))`; a
finite-field subexponential solver does not discharge the missing `rho_d` construction. Increasing `n`
increases root-exponent work and is not free preprocessing.

Resource ceiling for the frozen invocation: 52 targets, two precisions, at most 200,000,000 counted ring
operations and 120 seconds per invocation on the local CPU. Exceeding either limit is a retained failed run,
not a null mathematical result. No paid compute, external pod, GPU measurement, or benchmark record is used.

## Outputs and decision rules

Emit a deterministic JSON report containing the exact input identity, every target coordinate, section
certificates and failures, zero-log status, Miller support exclusions, K1 counts/sign/failures, K2
fit/validation counts/failures, higher-precision mismatches, free-EDS wrong-candidate gauge counts, and the
work counters above. Two complete invocations must be byte-identical.

- **Implementation unresolved:** any required section certificate or independent arithmetic control fails.
- **K2 refuted:** after K1 and the arithmetic controls pass, any nondegenerate K2 row mismatches. Report all
  mismatches; the proposed closed form cannot explain higher `p`-adic digits.
- **Bounded structural null:** K1/K2 hold exactly, all additive logs are zero, and no coordinate-only
  `rho_d` evaluator is supplied. The free-EDS gauge fits every wrong candidate by definition; this identifies
  the remaining obstruction and is not an absence proof for other non-additive maps.
- **Mechanism signal:** in addition to the identities, an explicit coordinate-only evaluator recovers and
  replays every target with complete setup/query work `o(sqrt(r))`. This requires a successor protocol and
  matched same-target rho before any performance claim.

Raw reports go to `raw/torsion-miller-p67/` on `/mnt/nas-data`; development and qualification logs go to
`raw/torsion-miller-qualification/`. Update the combined report/SVG/PDF and the existing lifting obstruction
record. Every empirical statement remains `[pcc:unverified]` unless independently signed through PCC.
