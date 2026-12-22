#set page(paper: "a4", margin: 23mm)
#set text(size: 11pt)
= Pole replay, invalid
*Record:* `20261222T0926Z-prime-m6-cauchy-pole-invalid`\
*Started UTC:* `2026-12-22T09:27:05Z`\
*Host:* Adams-MacBook-Pro-4.local · macOS ARM · 14 online CPUs · isolation unstated.

*Command:* `python3 research/prime_m6_cauchy_selector_20261222/harness_v0.py`

#image("../../invalid_flow.svg", width: 100%)

*Outcome.* Exit 1 after 0.052 s; zero output rows. A natural target was the inverse of a base point, making a score denominator zero. Source commit 61ce476c1f; dated amendment fixes this branch. No result count is admitted. [pcc:unverified]

Protocol, frozen streams, dated amendment, raw files and limits are linked from `RUN.md` and the study `REPORT.md`. This run alone makes no ECDLP performance claim. [pcc:unverified]
