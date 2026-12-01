# Genus-4 hyperelliptic (2,2,2,2)-isogeny transfer — certified machinery, corrected census, one-step obstruction

This directory contains the research record, code and evidence for the project on weak DLP transfers
from hyperelliptic genus-4 Jacobians to non-hyperelliptic Jacobians (the `q^{3/2} -> q^{4/3}` route),
as of 2026-12-01.  Main documents:

- `RESEARCH_NOTE.md` — the full research record (Sections 0–31).  Sections 30(g)–(p) and 31 contain the
  corrected, final state; the reader should start there.
- `PAPER_DRAFT.md` — paper-style write-up (Proposition 5, Proposition 8, Theorem 6, the implementation
  section 6b, and the status tables).
- `IMPLEMENTATION_MANIFEST.md` — specification of the machinery and its validation status (§10 lists the
  corrections).

## Headline results (corrected)

1. A full Schottky census of the (2,2,2,2)-quotients of four hyperelliptic genus-4 Jacobians
   (integer branch points), over primes 19/31/59, race-free and with the corrected word->kernel
   bookkeeping: 22 950 (kernel, prime) pairs.  **No genuine non-hyperelliptic Jacobian quotient exists**
   in this census; the Schottky zeros at a single prime are accidental zeros of a nonzero value
   (rate ~0.6–0.8/p; multi-prime hits are refuted by a third prime).
2. **Exactly one genuine Jacobian quotient**: curve 1, Richelot-type kernel (a perfect matching),
   J = 0 with 126 nonzero constants at q = 19, 31 and 59.  It is a genuinely different hyperelliptic
   Jacobian, confirmed independently over C by an explicit lattice quotient (period matrix, J = 5.5e-39
   relative).  This is an explicit (2,2,2,2)-isogeny between hyperelliptic genus-4 Jacobians.
3. The random walk over F_19/F_31/F_59 reaches hyperelliptic Jacobians at steps 2 and 4 (prime-independent,
   relation-certified), and a non-Jacobian ppav one step away has ~13 % hyperelliptic-Jacobian quotients.
   The (2,…,2)-graph does not over-represent non-hyperelliptic Jacobians at the hyperelliptic start.
4. The one-step transfer to a non-hyperelliptic Jacobian does not exist (codimension count: for each fixed
   kernel type the condition is a hypersurface in the 9-dimensional hyperelliptic moduli).  The q^{4/3}
   exponent remains the heuristic walk of Theorem 6 (density assumption (A1): average case proved in
   Proposition 8, concentration open) plus Diem's q^{-1} Frey–Kani subfamily.

## Code layout

- `impl_fq/core/` — scalar-agnostic core (finite fields, theta maps, level-4 step, Schottky form,
  Riemann relations, Thomae, structure changes); `tests.py`, 33/33 passing.
- `impl_fq/` — finite-field machinery and the corrected census:
  `transport_start.py` (start by transport from C), `walk_rand3.sage` (certified random walk),
  `walk_random2.py` (Lagrangian BFS; the word tables), `build_rev_words.py` (corrected word->kernel
  table), `kernel_types2.py` (linear characteristic->2-torsion dictionary, kernel types),
  `full_count*.sage` / `full_countR*.sage` (censuses; R = corrected/reversed words),
  `verify_kernel.py` + `verify_J.sage` (independent checks against explicit lattice quotients),
  `certify_hits*.sage`, `census_compare.py`, `jprofile.sage`.
- `impl_m3/`–`impl_m6/` — the complex-analytic validations (Thomae dictionary, Schottky–Igusa form,
  level-4 duplication/anchors, arbitrary-kernel structure changes).
- `theory_t1/`–`theory_t5/`, `evidence_e2/` — the theory (Proposition 5, (A1)/Proposition 8) and the
  independent LMFDB/enumeration evidence.

## Excluded (regenerable) large artifacts

- `lagrangian_words_py.pkl` / `lagrangian_words_rev.pkl` (147 MB each): the word tables; regenerate with
  `python3 walk_random2.py` and `python3 build_rev_words.py` (requires the core modules and Sage for the
  census scripts).
- `evidence_e1/*.json` sample tables (25 MB) and the `*.tsv` curve lists (AVFQ data, up to 51 MB).
- Logs, `.sage.py` preparsed files, the 147 MB word pickles, and the raw GF(p^k) pickles.

Scripts assume they are run from `impl_fq/` and access `../impl_m3/` data files (included).
Sage 10.x and Python 3.12 with numpy are required.
