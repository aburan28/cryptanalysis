# Knowledge-base receipt (research-kb): attempt of 2026-11-29

**Local development check, not a benchmark record, [pcc:unverified].** This file is a receipt of an attempt. The knowledge base was **not reachable**, so no `source_id` below exists; nothing here is a prior-art result and no "not tried" claim may rest on it (red-team finding 15 stays open).

Attempt time: 2026-11-29T06:34Z to 06:41Z, checkout `/home/user/cryptanalysis` at HEAD `bb3c2220f06a4dd77596d4250fa1693865e4d9e0`, branch `claude/rsa-cryptanalysis-breakthroughs-snocmm`.

## What was tried and the exact result

| step | command or call | result |
|:--|:--|:--|
| MCP tool lookup 1 | ToolSearch `research-kb kb_status search_knowledge` | `No matching deferred tools found.` The runtime listed two MCP servers as failed to connect, `plugin:engineering:github` and `plugin:engineering:asana`; neither is research-kb. |
| MCP tool lookup 2 | ToolSearch `research-kb` | same message, no match |
| MCP tool lookup 3 | ToolSearch `kb_status` | same message, no match |
| MCP tool lookup 4 | ToolSearch `search_knowledge` | same message, no match |
| CLI fallback | `scripts/research-kb status` (in `/home/user/cryptanalysis`) | stderr `research-kb: no executable found; set RESEARCH_KB_BIN or put research-kb on PATH`, **exit 127** |
| Executable search | `ls /home/user/crypto-autoresearcher/research-kb/.venv/bin/research-kb`; `which research-kb`; `ls /home/user/research-kb/data` | all absent (`No such file or directory`; `which` printed nothing). `/home/user` holds only `crypto`, `cryptanalysis`, `workspace`. |
| Server configuration | `/home/user/workspace/.mcp.json` entry `research-kb` | type `http`, URL `https://kb.${TUNNEL_DOMAIN:-tunnel.invalid}/mcp`, bearer `${RESEARCH_KB_TOKEN:-}`. In this shell `TUNNEL_DOMAIN`, `RESEARCH_KB_TOKEN`, `RESEARCH_KB_HOME`, `RESEARCH_KB_CONFIG` are all **unset** (checked set/unset only), so the URL resolves to the `.invalid` placeholder host. `/home/user/cryptanalysis/.mcp.json` lists only `ecdb`. No call to the URL was attempted. |

Cause, as far as it can be read from the above: the `research-kb` server is an HTTP MCP server declared only in the workspace checkout's `.mcp.json`, this session was started in `/home/user/cryptanalysis` whose `.mcp.json` does not declare it, and neither the tunnel domain, the token nor a local catalogue is present. That is a diagnosis from configuration, not a verified cause.

## `kb_status`

Not run (no tool). **No `kb_status` output exists.**

## Queries not run

Each of the four topics was to be queried four ways (positive, negative, plus two variants). None was run; there are **zero** `source_id`s and **zero** `get_source`/`get_context` reads.

| topic | queries planned (not run) |
|:--|:--|
| Coppersmith RSA partial key exposure | "Coppersmith partial key exposure RSA small roots lattice"; "Boneh-Durfee Howgrave-Graham bound partial key exposure"; negative: "partial key exposure attack fails beyond N^(1/4) bound"; "Coppersmith lattice reduction scaling dimension 40-200 failed" |
| flatter / iterated compression | "flatter lattice reduction iterated compression"; "LLL compress fixed-point Gram-Schmidt large entries"; negative: "lll_reduce_hp returns unreduced basis"; "flatter slower than fplll small dimension" |
| Bleichenbacher / Marvin timing oracle | "Bleichenbacher oracle timing RSA PKCS#1 v1.5"; "Marvin attack RSA decryption timing side channel"; negative: "timing oracle not detectable below microsecond"; "constant-time RSA decryption implicit rejection Marvin fixed" |
| classical factoring sub-exponential claim | "classical factoring sub-exponential complexity claim"; "GNFS L[1/3] exponent improvement claim"; negative: "factoring claim refuted gap in proof"; "claimed polynomial or faster-than-GNFS classical factoring failed replication" |

`search_theorems` for Lean claims: not run (no tool); the existing README statement stands that no Coppersmith, LLL approximation-factor or RSA declaration is known from local grep only.

## Fallback remains the local grep

The fallback is unchanged from `README.md`, section "Prior-art check (knowledge base first)": `rg` over the three checkouts (`crypto`, `cryptanalysis`, `workspace`) for `Coppersmith`, `flatter`, `Howgrave`, `Boneh-Durfee`, `partial key exposure`, `Bleichenbacher`, `Marvin`, `padding oracle`, `RSA`, `GNFS`. A miss in a grep is not proof of absence. The "Sources checked (repo:path)" table in `README.md` is the only provenance record there is; it carries no `source_id`.

## To close this receipt

1. Start a session from the workspace checkout (or add the `research-kb` server to this checkout's MCP configuration) with `TUNNEL_DOMAIN` and `RESEARCH_KB_TOKEN` exported, or set `RESEARCH_KB_BIN`, `RESEARCH_KB_HOME` and `RESEARCH_KB_CONFIG` for `scripts/research-kb`.
2. Run `kb_status`; run the 16 queries above; `get_source`/`get_context` on the best hit per topic; record `source_id` and `repo:path` here.
3. Rerun the README's "Sources checked" table against the hits and amend any row the KB contradicts.
