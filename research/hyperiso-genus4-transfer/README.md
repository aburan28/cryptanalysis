# Genus-4 hyperelliptic (2,2,2,2)-isogeny transfer — certified machinery, corrected census, one-step obstruction

Research record, code and evidence for the project on weak DLP transfers from hyperelliptic genus-4
Jacobians (the `q^{3/2} -> q^{4/3}` route), final state 2026-12-01.  Main documents:

- `RESEARCH_NOTE.md` — the full record (Sections 0–31).  Read 30(g)–(q) and 31 first: they contain the
  corrected, final state.
- `PAPER_DRAFT.md` — paper-style write-up (Proposition 5, Proposition 8, Theorem 6, implementation §6b).
- `IMPLEMENTATION_MANIFEST.md` — machinery specification and validation status (§10 = corrections).

## Final results

1. **Full corrected Schottky census** (4 hyperelliptic genus-4 curves, integer branch points; primes
   19/31/59; all ten runs complete: 2295 kernels each, 22 950 kernel-prime pairs), race-free and with the
   corrected word->kernel bookkeeping (the structure-change rules compose as psi_g = gamma_g^T; the BFS
   had recorded the forward fold, so the earlier "2295 kernels" were 538 distinct kernels).
2. **No genuine Jacobian quotient**: 509 hits (2.2 %), per-prime rates 3.1/2.6/1.4 % ~ 0.6–0.8/p.  Every
   hit is a genuine level-4 null point (one 1024-pattern anchor coset, 0 violations in ~190 fresh instances)
   whose nonzero Schottky value is divisible by the chosen prime — an accidental zero.  Re-certified hits at
   a second prime have J != 0; the single triple hit is a ~3 % coincidence of the same law (its
   scale-invariant ratio |J|/max|pi|^2 is 1.71 vs 1e-24 for a genuine Jacobian, and inverse-Thomae does not
   converge for it).
3. **The one-step transfer does not exist** (codimension count: for each fixed kernel type the condition is
   a hypersurface in the 9-dimensional hyperelliptic moduli).  The q^{4/3} exponent remains the heuristic walk
   of Theorem 6 ((A1): average case proved, concentration open) and Diem's q^{-1} Frey–Kani subfamily.
4. **Certified machinery**: starts (0 relation violations in ~190 instances at 11 curve/prime/basis
   combinations), steps validated against direct theta series and explicit lattice quotients, linear
   characteristic->2-torsion dictionary (all 2295 Lagrangians isotropic; basis-change consistent), kernel
   types 945 Richelot + 1350 one-pair.
5. **Reconstruction**: inverse Thomae (`impl_fq/reconstruct.py`, `reconstruct3.py`) recovers the branch
   points of a hyperelliptic genus-4 curve from its theta constants to 1e-11 (validated on two curves,
   PGL2-equivalence verified exactly).  The non-hyperelliptic HPS port remains open.
6. **Genuine structure**: the same random walk (same seeds) reaches hyperelliptic Jacobians at steps 2 and 4
   for q = 19, 31, 59; a non-Jacobian ppav one step away has ~13 % hyperelliptic-Jacobian quotients.

## Code layout

- `impl_fq/core/` — scalar-agnostic core (finite fields, theta maps, level-4 step, Schottky, Riemann
  relations, Thomae, structure changes); `tests.py`, 33/33 passing.
- `impl_fq/` — finite-field machinery and censuses: `transport_start.py`, `walk_rand3.sage`,
  `walk_random2.py` (Lagrangian BFS), `build_rev_words.py` (corrected word table), `kernel_types2.py`
  (dictionary, kernel types), `full_count*.sage`/`full_countR*.sage`, `verify_kernel.py`, `verify_J.sage`,
  `certify_hits*.sage`, `census_compare.py`, `jprofile*.sage`, `reconstruct*.py`, `jdiag.py`.
- `impl_m3/`–`impl_m6/` — complex-analytic validations; `theory_t1`–`theory_t5`, `evidence_e2` — theory and
  independent evidence.

## Excluded (regenerable) large artifacts

`lagrangian_words_py.pkl`/`lagrangian_words_rev.pkl` (147 MB each; regenerate with `walk_random2.py` +
`build_rev_words.py`), `evidence_e1/*.json` (25 MB), the `*.tsv` curve lists, logs and `.sage.py` preparsed
files.  Scripts run from `impl_fq/` and read `../impl_m3/` data (included).  Sage 10.x, Python 3.12 + numpy
(and scipy for reconstruction).
