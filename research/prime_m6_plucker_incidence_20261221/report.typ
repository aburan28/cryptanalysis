#set page(paper: "us-letter", margin: 0.7in)
#set text(font: "Helvetica", size: 10pt)
#text(size: 17pt, weight: "bold", fill: rgb("172a40"))[Six-summand Plucker incidence]
#text(size: 11pt, fill: rgb("3d79a7"))[Fresh ordinary prime-field toy panel · 2026-12-21]

#v(0.35em)
*Decision.* Precomputed triple minors and target-contracted hyperplanes give an exact seven-point divisor test. The explicit six-subset scan uses more Fp arithmetic than a direct group matcher on all four frozen rungs. Its expected relation cost is $Omega(N r)$ for $N+1$ independent rows, before elimination and verification. No cube-root ECDLP algorithm results. [pcc:unverified]

#image("cost.svg", width: 100%)

*Matched controls.* Four deterministically selected prime-order ordinary curves, one coordinate-only target and 128 identical uniform sources per rung. Exact full-point support equals independent scalar replay; 256 sampled contractions equal direct determinants. Both arms have identical hit flags. The largest rung found 5/128 relations, common rank 5 of 20 columns. [pcc:unverified]

*Complete boundary.* Charge factor-base roots, triple features, target contraction, failed dots, exceptional fallback, witness checks, memory, and modular-r elimination separately. The optimistic cost at the largest rung is 866.6 million Fp operations and still lacks full rank. An implicit sublinear incidence index remains untested; no end-to-end ECDLP speed or security claim is made. [pcc:unverified]

#text(size: 8pt, fill: rgb("58697a"))[Replay: PROTOCOL.md, SEEDS.json, PANEL.json, Rust harness, raw.csv, raw_rows.csv, analysis.csv, rank_cost.csv, cost_ledger.csv, and benchrec record.]
