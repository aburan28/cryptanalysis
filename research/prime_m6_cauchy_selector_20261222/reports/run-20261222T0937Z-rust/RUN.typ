#set page(paper: "a4", margin: 23mm)
#set text(size: 11pt)
= Rust selector screen, measured
*Record:* `20261222T0937Z-prime-m6-cauchy-rust-gate`\
*Started UTC:* `2026-12-22T09:37:28Z`\
*Host:* Adams-MacBook-Pro-4.local · macOS ARM · 14 online CPUs · isolation unstated.

*Command:* `/tmp/prime_m6_cauchy_selector research/prime_m6_cauchy_selector_20261222/rust_results.jsonl research/prime_m6_cauchy_selector_20261222/rust_targets.csv`

#image("../../score_hits.svg", width: 100%)

*Outcome.* Exit 0 after 0.247 s. Four ordinary prime-order toy rungs × 256 matched coordinate-only targets. Supported-pin hits, score versus SHA: 22/22, 14/14, 10/13, 16/14. The separate Rust replay checked all four curve orders, 638 pair identities, four support maps, 1,024 selections, exceptional branches and planted controls. This is component evidence only, with no recovered logarithm. [pcc:unverified]

Protocol, frozen streams, dated amendment, raw files and limits are linked from `RUN.md` and the study `REPORT.md`. This run alone makes no ECDLP performance claim. [pcc:unverified]
