# Purpose and scope (read first)

This is academic computational-complexity research on the elliptic-curve discrete
logarithm problem (ECDLP), the same genre as the published literature on index
calculus for elliptic curves (Gaudry–Schrijver, Semaev, Lange–Winterhof, the
genus-2 JXP line, etc.). Every instance named below is a public benchmark or a
toy/synthetic curve: ECCp-131, ECC2K-130, and small-prime toy curves from the
lab's own catalogue. No production keys, wallets, accounts or third-party systems
are involved anywhere. The defensive motivation is the ordinary one: measuring
how fast the best classical algorithms solve the problem tells us which curve
parameters are safe and where the security margin actually lives.

The research question: find algorithmic mechanisms that improve the asymptotic
complexity of the index-calculus pipeline for prime-field ECDLP below the cost of
Pollard-rho — i.e., an exponent improvement in the L-notation — and design the
cheapest experiment that decides whether each mechanism has that property. We are
looking for leads that MIX IDEAS ACROSS BRANCHES OF MATHEMATICS: every lead must
import a specific idea from at least two distinct branches. Generic "apply AI /
apply lattice reduction" suggestions are rejected.

# Lab state you must respect

1. Complexity budget. On ECCp-131 (131-bit prime field), rho parity is certified
   at STEP RATE: our measured arm runs 1.46x the ECC2K-130 client reference
   (pv131, 15.056e6 steps/s). SOLVE-LEVEL parity (a completed solve at the same
   budget: ~73,435 core-years, 2^64.92 group-operation equivalents) is NOT
   established; no lane has closed it. The root goal is closed-negative for all
   current lanes.
2. Refuted classes — do NOT propose these as new:
   - Low-degree algebraic-locus factor bases: a counting argument (a fixed
     degree-f polynomial has at most f roots per line) kills yield beats; measured
     yield ratio 1.000 vs a random base.
   - Plain F4/Kummer tower solving at the current fall-degree slope (~0.125/bit),
     above the 0.017-0.066/bit band needed for subexponential.
   - The heatmap corpus has 304 records: 178 refuted, 69 out-of-scope, 21
     unexamined, 13 engineering, 13 open, 10 blocked. Re-deriving any refuted or
     out-of-scope class is wasted. The live (open/unexamined/blocked) labels are
     listed below so you can build on, merge or subsume them.
3. Live leads you may build on, merge or subsume (labels only):
   xedni function-field sections; function-field xedni lift (alpha=3 linear);
   weak-class instrument calibration; lifting with growing rank (CH-L4); S3 no-wrap
   closedness screen; F1 unsupervised U2 character learning (MOON-8);
   shared-coefficient membership circuits; construction normal forms / instruments;
   quasi-quadratic p-adic height (EDS); root number of a lift as a bit of k;
   Gowers U3 of the log image; Sherali-Adams level / MILP nodes; Cartier defect vs
   zeta; bilinear section presentation; chained x-doubling base; Coleman = E^nat
   coordinates; Lange-Winterhof interpolation; A7 equation-budget attempt;
   phantom points of Sha[2]; torsor/deck period; correlated targets for sub-quadratic
   linear algebra; Macaulay span as CDCL propagator; Semaev special-j IC; isogenous
   model with cheapest IC; rho on E/Aut.
4. Infrastructure available to run experiments here:
   - ecdb: a curated catalogue of elliptic curves, genus-2/3 cover curves,
     Jacobians, isogenies, covers and PRICED DLP transfers (MCP, HTTP and SQL
     interfaces). Curve facts are queried, not recomputed; transfers carry formula
     cost estimates.
   - A Rust cryptanalysis library: F4 tower + radix-Kummer solvers, PKM towers,
     Kummer cosets, two_sylow_search isogeny towers, fall-degree slope tracking,
     HornerQuad/QuotDiv solvers, rho and blocked-BSGS harnesses with a parity gate.
   - Lean 4 proof frontier with a microfact store; an active algebraic-geometry
     project on the polarization / theta-multiplier endpoint for genus-four isogeny
     products (product and translation laws proved; endpoint open).
   - LLM batch APIs at 50% price (delphi ask, judge panels), mathbench with
     deterministic checkers, a technique library of learned methods.
   - Hardware: 64-thread Threadripper PRO, 91 GB RAM, cgroup caps (build 20 GB /
     compute 44 GB / GPU 8 GB), durable checkpointed jobs that survive reboots.

# Task

Generate 6-10 leads for the complexity improvement. Each lead must MIX ideas from
at least two different branches of mathematics — that is the point of this
exercise. Examples of the KIND of mixing we mean (do not copy these): tropical
geometry x theta divisors; p-adic Hodge theory x Coleman integration x lattice
reduction; class field theory x isogeny covers; Gowers norms x equidistribution of
relation finding; commutative algebra (Macaulay2) x CDCL/SAT propagation;
additive combinatorics x factor-base design; Frobenius representation theory x
linear algebra; spectral graph theory x relation-graph rank.

For EACH lead give exactly these fields:

- **Name**: a short handle.
- **Fields mixed**: which 2-4 branches, and the specific idea imported from each.
- **Mechanism**: the new relation source, structure or reduction it yields, and
  which barrier it attacks (slope barrier, factor-base yield, linear-algebra cost,
  setup cost, memory wall).
- **First experiment**: concrete, runnable on THIS machine (small primes p < 2^32,
  toy curves from ecdb, <= 44 GB), with a claimed cost and the expected
  discriminating signal.
- **Pre-registered falsifier**: the single cheapest test that kills the lead if it
  fails.
- **Merge map**: which live lead(s) above it subsumes, merges with, or is
  independent of.
- **Honesty flags**: what is a theorem candidate, what is heuristic, what is pure
  speculation.

Then finish with:
1. A ranking of all leads by (probability of a genuine complexity improvement) x
   (cheapness of the first test).
2. The single cheapest discriminating experiment across the whole set.
3. The one lead you would bet one month of this lab's compute on, and why.

Format: Markdown, one section per lead, no preamble. Be specific: name the
theorem, the invariant, the equation, the algorithm. Vague leads are rejected.
# Output discipline (required)

Emit the complete report after a short plan — do not exhaust the budget on hidden
analysis. At most 6 leads (fewer excellent ones beat padding). Hard visible-length
limit: 5,000-6,000 words total. Keep each lead section tight; the required fields
above, nothing more.
