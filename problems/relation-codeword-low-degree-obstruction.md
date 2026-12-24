# ECDLP scalar-to-x relation words lack the required local quadratic witness

- **Status:** `open`
- **Kind:** empirical bottleneck; proof gap
- **Affected work:** [`research/relation_local_decoder_20261223/PROTOCOL.md`](../research/relation_local_decoder_20261223/PROTOCOL.md), PR #3421
- **Next action owner:** relation-local-decoder research lane
- **Last updated:** 2026-12-22

## Problem

Sub-enumeration recovery in RLD-20261223-v1 requires the base word `chi(s)=enc([s]G)` to equal a quadratic polynomial over the prime scalar field. The frozen actual-curve panel did not supply that witness, so local root/list recovery cannot begin and the larger escalation panel is not admitted. All statements here are `[pcc:unverified]`.

The accepted relation codeword is `F(a,b)=chi(a+bd)`, with coordinate-only `Q=[d]G` and an `x`/sign-orbit-plus-infinity encoding into `F_r`, `p<r`. The encoding identifies `P` and `-P`; final full-coordinate replay resolves sign. The candidate may use only five base-line points and one target-line point, quadratic interpolation and algebraic roots, followed by exact independent group replay. It has no enumeration fallback.

## Evidence and uncertainty

- **Observed:** all 18 actual coordinate-only cases on six public synthetic curves `(p,r)=(3,7),(5,7),(7,13),(11,13),(19,23),(31,43)` returned `high_degree_or_non_polynomial` after four queries (three interpolation points and the first held-out point). Candidate cost was 481 units in each rejected case. Direct join recovered all 18 targets, with direct units ranging from 606 to 3094 as `r` and sign-replay work increased. All 12 synthetic quadratic controls recovered exactly with six queries and passed their synthetic query/work gate. All 18 wrong-`d` and 18 random-permutation nulls rejected at the first held-out base-word mismatch; they provide no target-dependent null coverage. Escalation was not admitted. Raw run and byte-identical replay: `research/relation_local_decoder_20261223/{results.jsonl,replay.jsonl}`, SHA-256 `64854f2a265a204b260d816ac15c8b867552ceee7c4a3be24e1f3cebf753e8a7`; summary in `summary.json` [pcc:unverified].
- **Derived or proved:** a valid quadratic witness and a correct scalar candidate would make the implemented root/list intersection and certificate exact by elementary polynomial evaluation. The frozen panel supplies no general degree lower bound for ECDLP `x`-coordinate words.
- **Suspected explanation:** ordinary scalar-to-`x` words behave like high-degree functions rather than quadratic evaluation words. This is an interpretation of the controls, not a proved pseudorandomness theorem.
- **Missing capability:** a construction of a nontrivial prime-order ECDLP family with a certified low-degree scalar-to-`x` word, or a general theorem that bounds the minimal polynomial degree of such words.
- **What this evidence does not establish:** no impossibility result, no lower bound for all curves, no asymptotic query exponent and no sub-rho conclusion. The six instances are small and deliberately selected only by the frozen public rule.

## What would unblock it

- [ ] Supply a nontrivial public curve/generator family for which the complete scalar-to-`x` word has a degree-two certificate, then recover coordinate-only targets with exact independent group replay and every frozen query/scalar/work comparison below direct join on all diagnostic sizes. `[pcc:unverified]`
- [ ] Alternatively, prove a minimal-degree lower bound covering a stated curve family and sufficiently large `r`; identify any exceptional small curves separately. `[pcc:unverified]`

The first condition would admit the frozen larger panel, still without establishing an asymptotic result. The second would close the quadratic local-decoding route for the covered family. Neither condition alone establishes a different local decoder or a sub-rho attack.

## Next discriminating step

- **Action or proof obligation:** determine whether a nontrivial curve/generator can carry a certified quadratic scalar-to-`x` word without enumerating it inside the candidate. If such a word exists, freeze fresh public instances before recovery; otherwise formulate the smallest general degree-bound lemma suggested by the negation and group structure. `[pcc:unverified]`
- **Inputs and controls:** retain the 12 planted quadratic positives, wrong-`d` root-stage null, random-permutation null, direct join and independent BigUint/affine replay. Do not weaken the query/work gate or use known scalars as solver inputs.
- **Execution limits and stop condition:** use the existing RLD accounting and no-enumeration kill rules. A new family requires its own pre-outcome seed/panel freeze.
- **Outcomes and next actions:** a certified quadratic family would rerun the unchanged decoder; a proved high-degree bound would close this mechanism on that family; an inconclusive search would leave this record open without a security claim.
- **Recheck trigger:** a new low-degree construction, a general degree-bound lemma, or an independent certificate replay that contradicts the frozen rows.

## Resolution and history

Unresolved. The initial 85-row frozen run and byte-identical replay are preserved in PR #3421. Recording this obstruction does not prove that every local-query approach fails. `[pcc:unverified]`
