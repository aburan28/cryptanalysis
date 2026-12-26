#set page(paper: "us-letter", margin: 0.7in)
#set text(font: "Helvetica", size: 10pt)
#text(size: 17pt, weight: "bold", fill: rgb("172a40"))[Weighted six-summand factor base]
#text(size: 11pt, fill: rgb("3e78a8"))[Toy component screen · 2026-12-21]

#v(0.3em)
*Decision.* Scalar weights increase exact full-point support and first-hit rank on four frozen ordinary prime-order toy curves. The explicit cold three-plus-three matcher still costs at least $Omega(N^3 + r/N^2)$, minimized at $Omega(r^(3/5))$. It does not supply the cube-root oracle. No ECDLP speed claim is made. [pcc:unverified]

#image("cost.svg", width: 100%)

*Frozen setup.* One coordinate-only upper-x target per curve; common low-x factor base; 128 paired uniform sources per curve. Unweighted control uses canonical triples. Weighted lists use scalar factors 1, 2, 4, 8, 16, 32. Every found relation is verified by group addition and an independent verifier-only log table. Exact support is replayed with scalar six-tuple enumeration. [pcc:unverified]

*Why it fails.* Binary weights make the formal coefficient rows distinct, but group sums collide. A three-sum table needs $Theta(N^3)$ build work and memory. Uniform-source right probes require $Omega(min(N^3, r/N^3))$ attempts, and success probability is at most $min(1,N^6/r)$. At least $N+1$ independent rows imply $Omega(N^3+r/N^2)$ work before linear algebra, descent, or target verification. The full counted ledger and limits are in `REPORT.md`. [pcc:unverified]

#text(size: 8pt, fill: rgb("576574"))[Source: frozen PROTOCOL.md, raw.csv, raw_rows.csv, analysis.csv, Rust harness, benchrec record. The displayed costs are optimistic lower diagnostics, not cold log-recovery measurements.]
