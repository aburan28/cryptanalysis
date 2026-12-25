#set page(paper: "us-letter", margin: 0.75in)
#set text(size: 9pt, font: "Helvetica")
#set par(justify: true)
= Quadratic-character six-summand screen
2026-12-21 UTC | scoped toy component result | PR #3216

*Question.* Can character bits of $x(P)-c_i$ screen five-summand residuals before full group additions while retaining useful six-summand relations? The controls are published ordinary prime-order curves, eight coordinate-only targets per curve, and a fixed sign-invariant x-hash label with the same output width.

#table(columns: (0.9fr, 0.7fr, 1.2fr, 1.2fr, 1.3fr), inset: 4pt,
  [Order $r$], [$B$], [Full hits], [Character hits], [Cold $B$-hit proxy M+S],
  [2621], [14], [7688], [1672], [143006],
  [33547], [33], [811], [64], [4401700],
  [63647], [40], [521], [35], [10216011],
)

Each row used 800000 deterministic five-tuples. The character accepted 185333, 65476, and 61549 tuples. The x-hash null retained 1392, 45, and 26 true hits. The exact group order was counted for every curve, and every retained relation was re-summed. These are dependent or duplicate *hits*, not rank-certified rows or recovered logs [pcc:unverified].

*Failure term.* This implementation computes five XORs and one label lookup per tuple even when the filter skips group arithmetic. Under a uniform-residual model with true-hit probability $approx B/r$ and retention $tau <= 1$, collecting $B$ hits needs $T approx r/tau = Omega(r)$ tuple checks. The measured probes per $B$ retained hits are approximately 6699, 412500, and 914286; all exceed $sqrt(r)$. The M+S proxy charges base construction, Legendre-label setup, accepted group additions and relation verification, but linear algebra, target descent and final logarithm verification remain positive unmeasured costs. No matched rho run or end-to-end ECDLP performance claim is made [pcc:unverified].

The character bits retained slightly more hits than the fixed x-hash on these three toy cases, without a powered inference or a general-curve extrapolation. This kills the explicit five-tuple postfilter at the requested cost boundary; it does not rule out an implicit sublinear preimage generator. See `PROTOCOL.md`, `NEGATIVE_RESULTS.md`, `screen.rs` and `raw.txt` for the complete ledger and replay [pcc:unverified].

FactorDB: fids 2579, 2621, 33647, 33547, 63211, 63647, all status P, fetched 2026-12-21 UTC before and after measurement.
