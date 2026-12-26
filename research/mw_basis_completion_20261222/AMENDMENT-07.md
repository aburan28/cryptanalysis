# Amendment 07 — independent-review corrections

Frozen before any post-review outcome. All earlier raw reports remain preserved as corrected history. New evidence
uses `raw/development-p7-review-07/` and `raw/frozen-p67-review-07/`. `[pcc:unverified]`

1. **Repeated-point geometry.** Add exact `3P=O` and signed `2P+R=O` relations to the tautology basis. Direct line
   classification uses total absolute degree three, including multiplicities; effective conics retain degree-six
   multiplicities. The observed F7 `2G+R=O` rows at `d=3,8` are tangent closure, and their former residual count is
   withdrawn.
2. **Representative custody.** Do not deduplicate residual relations by normalized quotient. Preserve every
   certified representative, its original coefficients, target coefficient and right-hand side before modular RREF.
   A quotient may classify but cannot select which modular equation survives.
3. **CM admission.** Narrow honest admission: a target-dependent curve with `a_Q=0` (`j=0`) or `b_Q=0` (`j=1728`)
   is rejected as an unhandled-CM row before relation search. Such a row cannot produce an honest residual
   recovery. This supersedes V1's unimplemented CM-classification requirement with an explicit admission gate.
4. **Strict resource receipts.** Start the 300-second timer before source parsing/setup. Check the 200,000,000
   operation and elapsed ceilings inside rational-point enumeration, height duplication/completion, tautology
   construction and modular-kernel/LLL work, including aggregate work from earlier targets. Retain partial work on
   a resource stop and mark the invocation unresolved. Store elapsed milliseconds, binary BLAKE3, source commit and
   exact invocation in every report. Finalize every per-row `total_charged_ops`, including forced rows.
5. **Reproduction.** The exact F67 invocation is:

   ```sh
   suite/target/release/ca-icx mw-basis-completion \
     --input research/mw_basis_completion_20261222/mw_basis_p67.json --json
   ```

   Run it twice after `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push` and `... gate`, with fresh output
   paths. Run 2 is repeatability, not an independent sample. Retain elapsed/binary/source/invocation receipts and
   incomplete/resource-limited status exactly as observed.

The mathematical inputs, height precision, search bounds, coordinate-custody and full auxiliary-log recovery rules
are unchanged. New unit controls cover tangent closure, repeated-support conics, same-quotient/different-target
representatives, CM refusal, and setup-inclusive resource interruption. `[pcc:unverified]`
