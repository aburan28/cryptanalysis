# 20261217-zhang-stage-b-crt

Bench record for stage B run 2 (growth regime). Study:
`ecdlp-ideas/zhang-l-half-sphere-sums-20261216/stage-b/` (REPORT-CRT.md,
crt-results.jsonl). Modular + CRT + continued-fraction rational
reconstruction of the Lemma 6.1 common-weight table on thirteen cells
(A even 2-12, h 1-3, B up to 145): every solution verifies on every
orbit-multiset row; the denominators grow with B at h >= 2 (up to 64
bits at B = 145) and are integers at h = 1. The metrics are counts of
denominator bits and verification pass/fail; no running time or cost of
the paper's algorithm is measured here, and no ECDLP improvement is
claimed. [pcc:unverified]
