# Normalized elliptic-net norm is not a checked Semaev evaluator

- **Status:** open
- **Kind:** implementation gap and proof-reading gap
- **Affected work:** [elliptic-net and EDS summation study](../research/notes/elliptic-net-summation-20261225.md), PR #3459
- **Next action owner:** future net-evaluator research session
- **Last updated:** 2026-12-25

## Problem

We cannot establish a value-level, coordinate-only elliptic-net evaluator for Semaev's `S3` because the normalized rank-3 net expression, its sign-dependent gauge, and the complete norm prefactor have not been implemented and checked together. Published work relates the net sign norm to `S_m` with extra torsion and coincidence factors; the present suite evaluates only rank-2 nets and direct summation polynomials. A bare product of signed net values is not a verified equality to `S3` [pcc:unverified].

This blocks a faithful net-versus-direct operation count, any component speed comparison, and a point-decomposition performance claim. The separate addition-law product control covers distinct affine abscissae, repeated-abscissa limits, and small 2-torsion examples; it is not a normalized rank-3 net circuit [pcc:unverified].

## Evidence and uncertainty

- **Observed:** Six focused `eds_net` tests pass on toy fields, including zero and nonzero `S3` values and excluded rational charts. They compare an independently formulated group-law product with the direct polynomial, not net values; see the [study](../research/notes/elliptic-net-summation-20261225.md) for inputs and commands [pcc:unverified].
- **Source-backed:** Stange gives the normalized net and zero-locus semantics; Saito et al. relate its sign norm to Semaev's polynomial. The available text extraction of Saito's PDF interleaves columns, so its exact exponent pattern was not transcribed into code ([Stange](https://msp.org/ant/2011/5-2/ant-v5-n2-p03-p.pdf), [Saito et al.](https://catalog.lib.kyushu-u.ac.jp/opac_download_md/19584/JMI2011A-9.pdf)) [pcc:unverified].
- **Suspected explanation:** No speed mechanism is asserted. Net recurrences may simply reencode the direct resultant with more lift, gauge, and pole work; that possibility has not been measured [pcc:unverified].
- **Missing capability:** A typed rank-3 evaluator distinguishing `TrueZero`, `Pole`, `Uncomputed`, and nonzero `Value`, plus a readable exact prefactor and independently checked sign norm [pcc:unverified].
- **Not established:** A universal formula across singular charts, a rational-factor-base relation from an extension-field root, a component gain, an end-to-end gain, or security impact [pcc:unverified].

## What would unblock it

- [ ] Derive the normalized rank-3 net from published seeds and record the full sign norm with every gauge, torsion, and pairwise-difference factor in a legible checked derivation.
- [ ] Implement a typed evaluator independent of the direct `S3` code; on pinned toy curves compare nonzero values as well as zeros across all sign lifts and chart exclusions, with independent replay.
- [ ] If a speed claim is pursued, accept coordinate-only arbitrary targets and charge every lift, rejected candidate, root, inversion, pole, matching, memory, and verification step against the direct `S3` evaluator, existing IC pipeline, and same-target automorphism-aware rho.

The first two conditions would establish a correct representation on an explicit domain. They would not establish faster decomposition or an ECDLP gain; the third condition is separate [pcc:unverified].

## Next discriminating step

- **Action:** Read a legible image of Saito et al. Theorem 4, derive its exact `m=3` specialization, then implement a rank-3 net evaluator from Stange's normalized seeds.
- **Inputs and controls:** Use the toy affine zero/nonzero tuples and exceptional branches in the [study](../research/notes/elliptic-net-summation-20261225.md); compare against direct `S3` values without using `S3` to produce the net value.
- **Execution limits and stop condition:** This is a correctness stage only. Stop before timing if any prefactor, pole, or degree-drop branch is unresolved.
- **Outcomes:** Exact value agreement permits a charged circuit comparison; disagreement requires correcting normalization or domain; inaccessible source or undefined charts remain explicit blockers.
- **Recheck trigger:** A legible exact theorem, independently derived prefactor, or a new typed net evaluator.

## Resolution and history

Unresolved. The 2026-12-25 study added the separate addition-law control but did not build the net norm [pcc:unverified].
