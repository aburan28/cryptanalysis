# G33-005: local two-chord bit circuit for an s=5 IR

This specifies a CNF construction from the three archived Lead 2B s=5
canonical IR fixtures. It avoids a case split over the 4,096 choices of
the first two signed points. It is a different encoding from both the
dynamic CDCL(Fp) solver and the previously exported static full-theory
closure. No survey-propagation interpretation follows from this note.

## Algebraic predicate

Each window has 32 rational abscissae and two lift signs, selected by
five index bits and one sign bit. For an affine point pair
\(U=(x,y), V=(v,w)\) with \(d=v-x\ne0\), set, in \(\mathbb F_p\),
\[
d=v-x,\quad n=w-y,\quad D=d^2,\quad T=dD,\quad
A=n^2-(x+v)D,\quad B=n(xD-A)-yT.
\]
The chord law gives \(U+V=(A/D,B/T)\); inverses are used only in this
mathematical explanation, not in the proposed circuit.

For selected \(P_0,P_1,P_2\) and public target \(Q\), calculate
\((A,B,d)\) for \((P_0,P_1)\) and \((C,E,f)\) for
\((Q,-P_2)\). The exact target predicate is
\[
A f^2=C d^2,\qquad B f^3=E d^3\pmod p. \tag{1}
\]
It is equivalent to \(P_0+P_1+P_2=Q\) whenever \(d,f\ne0\).
Those preconditions hold for **every** assignment in each archived
fixture: windows 0 and 1 have disjoint abscissae, and all three
target abscissae (112778, 125160, 505590) lie outside window 2.
The finite replay in `tests/compact_chord_equivalence.rs` independently
compares (1) with the repository's affine group law for all
\(64^3=2^{18}=262144\) signed selections per fixture. Model counts
are planted 1, natural 0, exact-UNSAT 0. This validates the algebraic
predicate for these exact fixtures.

## Deterministic Tseitin expansion

Use a 20-bit unsigned word for each canonical residue, since
\(p=884981<2^{20}\). Build two 64-entry multiplexer trees per window,
one for each coordinate. The six selector bits address the 64
precomputed signed rational points. Their DIMACS variable order
matches `CompactBinarySelector`: window index bits occupy variables
1–5, 6–10 and 11–15, followed by window sign bits 16–18.
A binary 2:1 mux uses four
three-literal clauses for `z = (not s and a) or (s and b)`;
constant propagation may simplify them. The unsimplified selection
network has \(3\cdot2\cdot20\cdot63=7560\) bit muxes. It reads
only the three 64-point windows and does not inspect any pair table.

Construct the field circuit for (1) with canonical-residue wires:

* For \(R=U+V\bmod p\), assert \(U+V=R+c p\) as a 21-bit
  binary equality, where \(c\) is one carry bit, and assert \(R<p\).
* For \(R=U-V\bmod p\), assert \(U+c p=V+R\) similarly.
* For \(R=UV\bmod p\), assert \(UV=pK+R\) as a **41-bit**
  binary equality, with a 20-bit quotient \(K\), and assert \(R<p\).
  The 41st bit rules out wraparound. Since \(0\le U,V<p\), the
  unique true quotient is less than \(p\) and fits 20 bits.

Use ordinary schoolbook shifted partial products and ripple full
adders to form the exact binary sums; constant multiplication by
\(p\) is a shifted-add network (\(p\) has ten set bits). For every
Boolean gate add its equivalence clauses: AND has three clauses,
XOR four, NOT two, and the mux four; a full adder is built from
two XORs, two ANDs and one OR. Compare \(R<p\) by a 20-bit
unsigned comparator. Gate equivalences give each auxiliary wire a
unique value for fixed selectors and quotient bits. The range and
41-bit equality force each quotient and remainder uniquely, so
existential projection onto the 18 selectors equals (1). Assert
both equalities in (1) bitwise.

The two chords and cross-products require 18 modular multiplications,
plus 13 modular additions or subtractions (counting negation of the
selected third ordinate as a subtraction). A direct, unshared
schoolbook implementation therefore uses
\(O(18\cdot20^2+3\cdot64\cdot20)\) Boolean gates and clauses,
independent of the 4,096 first-pair combinations. This is a locality
and construction-cost claim, **not** a lower clause count: a naive
bit blast is substantially larger than the existing 4,101-clause
planted full-theory closure. The emitted counts from
`tools/m3_compact_cnf.py` are:

| Archived IR | Variables | Clauses | DIMACS bytes | SHA-256 |
| --- | ---: | ---: | ---: | --- |
| planted | 61,735 | 207,958 | 3,834,601 | `ef323feecb049a41c71e13c8e515e31242cf8eb3a81e775ce5d21b55db8d49e5` |
| natural | 61,732 | 207,923 | 3,833,531 | `89407cdd6ef3ae16bf9759984201ee438c76e3eea36e01e731103a7d9baae083` |
| exact-UNSAT | 62,308 | 209,888 | 3,871,585 | `a823382f02271c9ff25f46a51da40f329f5f431a6dc06e2634854b30d5e1ada8` |

The differing counts arise from public target constants and Boolean
constant propagation. Construction uses the fixed three 64-point
tables and the circuit, not a first-pair lookup. DIMACS generation
time and downstream solve time are separate costs; the counts alone
establish no solver advantage.

To reproduce one emitted file without overwriting an existing path:

```sh
python3 crates/prime-field-m3-cdclt/tools/m3_compact_cnf.py \
  crates/prime-field-m3-cdclt/fixtures/s5/lead2b-s5-planted.ir \
  /tmp/lead2b-s5-planted-compact.cnf
PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover \
  -s crates/prime-field-m3-cdclt/tests -p test_m3_compact_cnf.py
CARGO_TARGET_DIR=/tmp/g33-compact-cargo-target cargo test \
  --manifest-path crates/prime-field-m3-cdclt/Cargo.toml \
  --test compact_chord_equivalence
```

## Controls and unresolved validation

The emitter hashes the exact canonical IR bytes and preserves the 18
selector variables, followed by its auxiliary variables. The
independent DIMACS parser in `tests/test_m3_compact_cnf.py` checks a
complete satisfying auxiliary assignment for the planted fixture,
checks that a changed selector fails at least one clause, and checks
rejected sample assignments for both null fixtures. It also checks
header counts, input digest, literal bounds, clause terminators and
collision refusal. Focused tests cover all primitive-gate input truth
tables and all 25 ordered input pairs for modular addition,
subtraction and multiplication over \(\mathbb F_5\), including
checks that flipping a result bit invalidates the generated witness.
The gate equivalences and exact integer-width
constraints give the semantic argument for existential projection;
the Rust test exhaustively checks the underlying group predicate.
There has **not** been an independent SAT-level enumeration of every
selector's auxiliary completions, so the parser test alone must not
be described as such a check. The natural and exact-UNSAT cases stay
null under the algebraic predicate; their emitted CNFs have not been
separately solved to completion. `[pcc:unverified]`

A later SP cohort needs matched SAT and UNSAT cases, identical
encoding and solver settings, declared preprocessing, and setup
versus solve cost. The checkpoint gate remains a prerequisite to
that screen. No screen or SP run is performed here.

## Solver admission update (2026-12-20)

The frozen CaDiCaL 2.1.3 comparison did not complete. The full-theory planted baseline returned SAT; native
`m3-cnf-replay` checked all 4,101 clauses and exact signed group addition for selector `0x2eddf`, and the
blocked-selector continuation returned UNSAT with independent DRAT verification. Baseline decisions,
conflicts and propagations were 403, 1,070 and 781. `[pcc:unverified]`

Both compact two-chord planted invocations returned UNKNOWN at 300 seconds. Run 1/2 recorded 8,215,419 /
8,160,310 decisions, 2,526,635 / 2,474,377 conflicts and 1,254,444,688 / 1,227,726,963 propagations. The
outcomes repeat but exact counters do not, and neither invocation reaches the other SAT/UNSAT cases. These
are unresolved solver-admission results, not nonexistence or complete practical-comparison evidence.
Incomplete DRAT files are retained only as timeout artifacts. `[pcc:unverified]`

## Functional modular-reduction ablation (2026-12-20)

`m3-functional-cnf` is a native alternative to the existential quotient/remainder encoding. Its only
independent production inputs are the 18 selector bits. Ripple add/subtract and 41-step MSB-to-LSB modular
reduction determine every arithmetic wire; every production auxiliary is a gate output with defining clauses.
The planted CNF has 101,381 variables and 358,310 clauses, SHA-256
`20ba269b5dd0febc8a80ff00b00b61f2a3ce437867cebfb0eabaa22d85aafcf1`.

Pre-solver controls pass all 25 ordered F_5 pairs for each modular operation, gate/output mutations, complete
planted clause/group replay and corrupted-auxiliary rejection. CNF bytes are independent of the witness
assignment. All 17 native crate tests and four existing emitter tests pass. `[pcc:unverified]` These controls
establish the finite encoding semantics; solver admission is evaluated separately under
`FUNCTIONAL-CNF-PROTOCOL.md`.

### Functional solver outcome

Planted SAT returned UNKNOWN at 300 seconds with 5,145,163 decisions, 1,771,407 conflicts and 1,909,254,003
propagations. Relative to existential CaDiCaL run 1, decisions and conflicts fell but propagations rose, and
no witness was found. The frozen protocol therefore stops before uniqueness and null cases. This is an
unresolved ablation result, not a failure of the independently replayed planted arithmetic. `[pcc:unverified]`
The compressed incomplete DRAT and all generated CNFs/logs are NAS-backed.

## Selector-prioritized native propagation (2026-12-20)

`SELECTOR-PROPAGATION-PROTOCOL.md` froze a native successor before implementation:
`m3-two-chord-prop` searches only the 18 selector variables (chord-1 windows
first) with a `TwoChordTheory` `F_p` propagator. Once one chord is determined,
it enumerates completions of the other chord consistent with the current
assignment (64 for chord 2, 4096 for chord 1) and emits a theory clause
negating the assigned selectors when none satisfies the chord-coefficient
condition `a*f2 == c*d2` and `b*f3 == e*d3`. SAT models are replayed by the
independent group law `P0 + P1 + P2 == Q`.

`[pcc:unverified]` Pre-solver controls pass: exhaustive `2^18` chord-vs-group-law
agreement on the planted IR with unique model `0x2eddf`, planted/mutated
selector controls, and exhaustive model counts 1/0/0 matching
`expected_models` for planted/natural/exact-UNSAT. All eight frozen solves
decide inside the 120-second cap and repeat byte-identically: planted SAT
(2,728 decisions, 2,716 conflicts), blocked-planted UNSAT (4,107 decisions),
natural and exact-UNSAT UNSAT (4,102 decisions each). `theory_propagations`
is 0 in every run: pruning is conflict-time chord-completion exhaustion,
not unit propagation. This is native solver admission at s=5 only; no
comparison with the 101,381-variable CNF counters and no exponent claim
follows. Binary SHA-256
`8812aaf49e9a2259684d0d9a11f3af0dfafaff15729f84b04f4d8a536cb8c094`.
