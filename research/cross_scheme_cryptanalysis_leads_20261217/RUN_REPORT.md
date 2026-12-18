# Run report

- **Task:** cross-scheme state-of-the-art assessment and Mythos research leads; Conductor `T-14012`; tracking PR `#2992`.
- **Started:** 2026-12-17; this report initialized at `2026-12-17T18:44:30Z`.
- **Coordinator:** OpenCode `openrouter/moonshotai/kimi-k3.1-pro`, harness-default thinking, session `ses_d7abe1fd4ffertqXA0OGqGOKZC`.
- **Research workers:** Anthropic `claude-mythos-5-1`, `effort=max`, 64,000 maximum output tokens, through Delphi WIF and the Anthropic Batch API.
- **Run hash:** `34a4e75c9e105e59` — first 16 hexadecimal digits of SHA-256 over `openrouter/moonshotai/kimi-k3.1-pro|harness-default|ses_d7abe1fd4ffertqXA0OGqGOKZC|opencode/cross-scheme-mythos-leads-20261217|claude-mythos-5-1:max`. This follows the repository’s documented fallback run-hash construction, not a trusted execution receipt.

## Commands and durable inputs

1. Created branch `opencode/cross-scheme-mythos-leads-20261217` from `origin/main` at `6c664ddcc4760de110a395999dcefc38dc15bf10`.
2. Opened draft PR `isogeny-labs/cryptanalysis#2992` after the `docs/ACTIVE.md` tracking commit.
3. Ran `scripts/research-kb status`; it failed with `research-kb: no executable found; set RESEARCH_KB_BIN or put research-kb on PATH`. The configured Claude MCP path under `/Volumes/SSD990-2/` is also absent. This is an access limitation, not evidence of missing prior art.
4. Queued request IDs `cross-scheme-20261217-{legacy,sha2,sha3,rlwe-mlkem,mldsa,hqc,xmss,smt-sat}` with `/Users/adamburan/bin/delphi ask -profile mythos51 -effort max -max-tokens 64000`. The frozen prompts are committed under `prompts/`.
5. Anthropic batch `msgbatch_01SHjpb4LUbHVRREdDfJsWeS` contains the smoke request and all eight research requests. Collection is pending at this report revision.
6. Independent read-only retrieval workers supplied current hash, post-quantum, solver, and repository evidence maps. Their literature packs and the coordinator’s direct primary checks are committed under `source_packs/`.
7. The WIF smoke request succeeded with `claude-mythos-5-1` at `2026-12-17T18:48:10Z`. All eight revision-1 research responses then finished with `stop_reason=max_tokens`: HQC, ML-DSA, SHA-3 and XMSS emitted no visible text; legacy, RLWE/ML-KEM, SHA-2 and SMT/SAT emitted incomplete text. Raw truncated records are retained in Delphi’s result store and the coordinator’s external raw-output directory, not promoted as reports.
8. Revision 2 was queued for every lane with IDs `cross-scheme-20261217-<lane>-r2`, `max_tokens=128000`, and a frozen output-budget amendment requiring a complete visible report before internal analysis exhausts the cap. This is a diagnosed token-limit retry, not a repeated infrastructure failure.
9. All revision-2 responses completed with `status=succeeded` and `stop_reason=end_turn`. Visible report sizes are 48,465–67,800 characters per lane. Independent review workers are reconciling them against the committed source packs before any lane PR is opened; the unreviewed originals are not yet promoted by the tracking PR.
10. Independent source reviews completed for all eight lanes. Mechanical prose-lint remediation added `[pcc:unverified]` only to lint-flagged lines; final `pcc lint-prose` over all lane reports and reviews returned zero findings.
11. Standalone reviewed PRs were opened and marked ready with auto-merge requested: RLWE/ML-KEM #2998, ML-DSA #2999, MD5/SHA-1 #3000, SHA-2 #3001, SHA-3/Keccak #3002, XMSS/hash-based signatures #3003, HQC/code-based #3004, and SMT/SAT/CP/MaxSAT #3005. All eight subsequently merged. Merge commits are respectively `2a97cca3535e`, `30037b32fa6c`, `aeb3340ed051`, `17cd77d5b6ee`, `ea7396c8fd53`, `b4efa05f1b66`, `eacf1ee1ba68`, and `77a41d54589b`.
12. CI caveats retained: #2998 and #2999 each have a failed `research-gate` job caused by the coordinator's initial branch-packaging error. The first pushed head omitted the lane files and was marked ready before the corrected cherry-pick; CI's ready-time freeze then flagged the corrected lane files as added after ready. This was a procedural failure, not a base failure. Their remaining checks passed and GitHub merged them. #3004 has one ARM Release failure in `tests/test_coord.c:1993` (`ratio < 8.0`); the PR is Markdown-only and does not change that C test or arithmetic, so it is external to this research diff.
13. `python3 tools/benchrec.py gate` returned `benchrec: OK` before pushes. The Git pre-push research hook returned `STATUS: OK` with zero touched PCC claims.

## Scope and evidence limits

- No cryptanalytic experiment, benchmark, profiler session, or new PCC claim has been run.
- Source-pack numbers are author-reported until independently checked. Direct web/PDF checks establish source existence and abstract/table scope, not attack correctness.
- Mythos outputs are pending; no result is represented as completed.
- This file will be updated with collection, review, and final-check outcomes before the PR leaves draft.
