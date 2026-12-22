# Resume: split-line RR pencil ECDLP screen

## Goal
Test whether an explicit classical degree-three Riemann–Roch pencil on general ordinary prime-field curves can turn six-summand point decomposition into a cold single-target O(r^(1/3+o(1))) ECDLP routine. Keep full preprocessing, root, failed-line, field, memory, linear-algebra and descent costs; no positive claim without natural target recovery and matched rho.

## Lead / hypothesis
The pencil L(3O)=span(1,y) gives a rational zero-sum triple from each fully split horizontal line y=c on y²=x³+Ax+B. Disjoint split fibers yield K certified short rows in an N=3K factor base. This follows the single-prescribed-divisor negative in PR #3338, whose one row could not create six-sum equalities for N>12. Screen whether K short rows compress triple keys or improve useful relation yield enough to change the cold exponent. Analytical square-root lookup or N-row collection floors falsify the explicit route.

## Spec
Frozen protocol: research/prime_m6_split_line_pencil_20261222/PROTOCOL.md at commit de09b48d58. Draft PR #3344, Conductor T-14153. Fields p=10007,40009,160001 are development and p=640007 is untouched holdout; all returned FactorDB P with fids equal to p on 2026-12-22. Deterministic first-full-prime-order curve scan, K=ceil(r^(1/6)/3), first K split-line fibers, paired random N-point base, four coordinate-only natural Q and 256 SHA-256 scalar masks per Q are fixed there. No candidate probes yet. Strongest direct evaluator and same-Q BSGS/rho are controls.

## State
Tracking line and draft PR #3344 opened first. Protocol committed and pushed to isogeny-labs/cryptanalysis at de09b48d58. Selector source select.py was committed at 0ef332b136. Its first run exited 1 before any selection because the name shadowed Python stdlib select. The byte-identical renamed select_fibers.py and dated amendment, invalid first record and progress report were committed/pushed at 153266f7bf. The first corrected selector found four curves and split fibers but mislabeled macOS RSS by 1024; its raw selection is preserved in selection-r2-raw.json and invalid benchmark record 20261222T1943Z. Platform-dependent RSS correction committed/pushed at b426c54cef. Corrected selection.json is frozen at SHA-256 4fdb6e0785f795ffa53d1ba2e1d0bf184036ec401c0af92daaaac7289af233bd; curve orders are 9851, 39901, 159977, 639311 (all FactorDB P), N=6,6,9,12. Its source and direct screen source probe.py were committed and pushed at 497c0cb81a before candidate probes. The valid selection benchrec is open pending final report PDF. Development 3072 natural-source paired probes completed under benchrec 20261222T1950Z. Structured T/S/hits were 55/406/47, 55/404/15, 163/2674/18; random 56/441/41, 56/461/13, 165/3000/14. Favorable structured one-row proxies 80336,324765,1085590 Fp ops all failed the screen; no candidate solver is being built. DEV_DECISION.md and candidate-dev.json were committed/pushed at 7c91f24378 before holdout. Untouched holdout 1024 paired probes finished: structured T=361,S=11278,hits=29 versus random T=364,S=12235,hits=22; favorable cold one-row Fp proxies 4083956 versus 868563. HOLDOUT_FREEZE.md and raw candidate-holdout.json committed/pushed at 1b9999eb15 before control source. Cold BSGS/rho source committed/pushed at 44d1e29931. All 16 natural target logs were recovered by cold BSGS and matched rho in controls.json, committed/pushed at 1a9a6e614e. Mean BSGS/rho Fp ops by field: 1823.5/57961.5, 3557/87526.5, 5842/331773.75, 12121/3066335.25. Independent audit and directed exceptional source committed/pushed at 4c5a54c0e0; audit not run yet. The worktree is /Users/adamburan/.codex/worktrees/prime-m6-split-line-pencil/cryptanalysis. Conductor .conductor/WORKFLOW.md is absent in this checkout and upstream/main; task card T-14153 was read and claimed. FactorDB quick API confirmed the four field primes before protocol.

## Next steps
1. Checkpoint, then run `python3 tools/benchrec.py run <dev-record> -- python3 research/prime_m6_split_line_pencil_20261222/probe.py --phase dev` after opening a dev record. Preserve failure if any.
2. Commit development output and decision before running the untouched holdout with `probe.py --phase holdout` in a separate record.
3. Run cold same-Q controls and independent replay; close benchmark records, write report/PDF/SVG and persistent negative ledger, run local gates, update PR #3344, and track exact-head CI.

## Runs in flight
None.

## Stop and success conditions
Stop candidate solver plumbing if the frozen cost/yield screen or analytic bound stays at or above square-root exponent. A genuine success would require an explicit classical O(r^(1/3+o(1))) total cold single-target routine on general ordinary Fp curves with complete proof and growing-family natural-target recovery beating same-Q rho; this component alone does not establish that. Record a scoped negative with the exact failure term if screened out. No token or wall budget was specified.

## Open questions
Whether split fibers reduce the leading triple-key count rather than only duplicate a lower-order number of entries; whether independent natural masked rows add rank beyond the known K divisor rows; whether a non-materialized implicit query can exploit the fiber partition (outside this direct-table screen).
