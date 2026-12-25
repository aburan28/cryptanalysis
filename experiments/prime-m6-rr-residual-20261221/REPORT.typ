#set page(paper: "us-letter", margin: (x: 0.7in, y: 0.62in))
#set text(font: "Libertinus Serif", size: 10pt)
#set par(justify: true)

#align(center)[
  #text(size: 18pt, weight: "bold")[Riemann–Roch residual roots]
  #linebreak()
  A cold six-summand component screen · 2026-12-21 UTC
]

= Mechanism
Given five factor-base points and an arbitrary coordinate-only target $Q$, interpolate a function in $L(7O)$ vanishing at those five points and $-Q$. Its norm polynomial has six known abscissa factors; divide them and recover the last zero from a linear cofactor. That zero is exactly $Q - sum_(i=1)^5 P_i$. The direct control computes the same residual by group subtraction [pcc:unverified].

= Frozen results
The three ordinary prime-order toy curves used $B=ceil(r^(1/3))$, 32 targets each, and 256 distinct five-tuples per target. Independent arithmetic replay reproduced all 24,576 norm roots and transcript hashes [pcc:unverified].

#set table(stroke: 0.5pt, inset: 3pt, align: center)
#table(
  columns: (auto,auto,auto,auto,auto,auto),
  [r], [B], [direct / RR hits], [direct M+S / probe], [RR M+S / probe], [direct / RR B-hit proxy],
  [2,621], [14], [43 / 43], [89.96], [363.11], [237,941 / 953,938],
  [33,547], [33], [9 / 9], [130.00], [427.02], [4,368,328 / 14,332,722],
  [63,647], [40], [11 / 11], [145.00], [451.01], [9,237,300 / 28,714,309],
)

The exact uniform-target fixed-tuple yield is $p_"rel"=B/r$, not the sampled hit fraction. An optimistic $B$ accepted relations require $B/(B/r)=r$ explicit probes. Thus even a constant-work root routine has an $Omega(r)$ relation term before linear algebra, descent, and verification. The measured algebraic routine costs 3.1–4.0 times the direct baseline in the same $FF_p$ M+S units [pcc:unverified].

= Accounting and limits
Cold setup includes base construction, rejected x values, Legendre tests, square roots, and one target; the algebraic arm also prepares evaluation rows. Each test includes a 6-by-7 nullspace, norm products, six exact linear divisions, root and sign recovery, and charged fallback. Inversion exponentiation is included once in M+S. Accepted hits are re-summed. The panel had 31 ambiguous signs routed to direct fallback and six infinity roots. Peak process RSS was 23,756,800 bytes. Unit controls exercised duplicate points, inverse abscissae, all-equal inputs, coincident residuals, wrong signs, and infinity [pcc:unverified].

This is a proof-backed scoped negative for explicit five-tuple enumeration. It does not exclude another non-enumerative six-summand oracle, and it supplies no cold ECDLP or matched-rho performance claim. Full costs and hashes are in `NEGATIVE_RESULTS.md` [pcc:unverified].
