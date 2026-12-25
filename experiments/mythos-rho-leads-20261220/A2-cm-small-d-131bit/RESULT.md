# A2 result — CM small-D search at the ECCp-131 prime: NO HIT

**Experiment**: `A2-cm-small-d-131bit` (batch `mythos-rho-leads-20261220`)
**Run date**: 2026-12-20
**Question** (pre-registered in `PROTOCOL.md`, from `mythos-run-rho/LEAD-A2-COST.md`):
is there a candidate trace `t = p+1 (mod B)`, `|t| <= 2*sqrt(p)`, at the ECCp-131 prime
`p = 0x48e1d43f293469e33194c43186b3abc0b` with `4p - t^2 = D*f^2` for squarefree
`D <= 10^6` (or `D = 1`)?

## Verdict

**NO HIT — A2 stays closed at every size.** [pcc:unverified]

- 13,607,659 candidate traces scanned (the full Hasse window), B = 11573024410699
  (largest prime below p^(1/3) = 11573024410711).
- 607,925 squarefree D <= 10^6 scanned, plus the D = 1 pass.
- 89,047,161 (k, D) candidates checked; 0 divisibility violations (the construction
  guarantees D | N_k; a nonzero count would have been a bug signal).
- 0 hits. The falsifier fires: **no CM representation exists below 10^6 at 131 bits**,
  so the mu_B splitter construction is not affordable at 131 bits either, and A2's
  "one opening" (LEAD-A2-COST.md, expected successes ~0.535 — "about a coin flip")
  is refuted: the true expectation is of order 10^-7. [pcc:unverified]

Consequences:

- A2's applicability result stands (the splitter does remove the p−1 obstruction;
  TRANCHE-A §A2), but the cost lead closes at every size tested, not only at 256 bits.
- G0's reopen path 2 ("a new construction of E′ with B | #E′(F_p) at 256-bit p whose
  cost is below the tower saving") is the only remaining A2-related route; this search
  does not open it (it tests CM small-D at 131 bits, not 256-bit constructions).
- No curve construction follow-up is needed (nothing to construct).

## Runs and receipts

| run | implementation | window | candidates | violations | hits | status |
|---|---|---|---:|---:|---:|---|
| v1 | `search_cm131.py` | **wrong** (k centred at 0) | 75,439,268 | 0 | 0 | INVALID — preserved, not cited |
| v2 | `search_cm131.py` (fixed) | correct | 89,047,161 | 0 | 0 | receipt: `hits.json`, `search.stderr.log`, `search.stdout.json` |
| rust | `suite/src/cryptanalysis/cm_small_d_search.rs` | correct | (cross-check target: 89,047,161 / 0 / 0) | — | — | see below |

- v1 is retained as `hits.v1-INVALID-window.json` (+ `.stderr.log`, `.stdout.json`):
  every sampled trace had `|t| ≈ p` outside the Hasse window, so every `N = 4p - t^2`
  was negative and skipped. A vacuous scan; the "NO HIT" it printed was not evidence.
- v2 receipt: `exp compute --name mythos-a2-cm131-v2 -- python3 search_cm131.py
  --out hits.json`, 27.5 s, `hits.json` verdict field quoted above.

## Correction history (what was wrong, and how it was caught)

1. **Hasse-window bug (v1)**: `t = p+1 - kB` puts the window `|t| <= 2*sqrt(p)` at
   `k ≈ (p+1)/B ≈ 1.34e26`, not at `k = 0`. v1 enumerated `k ∈ [-K, K]`.
   Caught by cross-checking the toy panel p = 100043, B = 47 against TRANCHE-A's
   recorded toy hits (D = 7, 43, 59 region): the buggy code found 0 hits where the
   reference finds some. Fix: `k_lo = ceil((p+1-2√p)/B)`, `k_hi = floor((p+1+2√p)/B)`.
2. **k-residue-class bug (intermediate)**: the first fix enumerated `k ≡ k_lo (mod D)`
   instead of `k ≡ r0 (mod D)`, producing spurious hits from floor division without a
   divisibility check. Caught by the same panel; fix: `k = k_lo + ((r0 - k_lo) mod D)`
   plus an explicit `N % D == 0` assertion counter (v2's 0 violations).
3. **D = 1 gap**: both implementations initially started at D = 2; the toy panel
   p = 65537, B = 41 has a hit at D = 1 (4p − t² = 1·2², discriminant −4). Fix: a
   full-window perfect-square pass for D = 1, with `valid_discriminant = (f even)`.

## Independent verification

- Exhaustive brute force (all k in window × all D ≤ Dmax, no congruence machinery)
  agrees exactly with the inverted enumeration on five toy panels
  (p = 10007/65537/100043/1000003/99991), restricted to the D = 1 + squarefree set
  (non-squarefree D hits are rescalings of the same representation: D = s²D′,
  N = D′(sf)², so the squarefree scan is complete for the minimal representation).
- TRANCHE-A ground truth reproduced: p = 100043, B = 47 yields D = 43 (k = 2116,
  t = 592, f = 34) and the D = 11/818 family; p = 10007, B = 23 yields D = 43.
- Rust port `suite/src/cryptanalysis/cm_small_d_search.rs` (module `cm_small_d_search`,
  bin `ca-cm-small-d`): same algorithm, independent 192-bit-limb implementation; unit
  tests pin the five toy panels and the full-run receipt (candidates_checked =
  89,047,161, violations = 0, hits = 0, squarefree_D_scanned = 607,925).
  Executed 2026-12-20: standalone `rustc --test` build, 8/8 tests pass; the ignored
  full-run test reproduces the Python receipt exactly in 15.36 s.
  Test command: `cargo test --release --lib cm_small_d_search` (toy panels) and
  `cargo test --release --lib cm_small_d_search -- --ignored` (full run).
  Two Rust bugs were found by the toy panels and fixed before the receipt was pinned:
  the bit-by-bit isqrt recurrence (`x*(4*root+x)`, not `x*(2*root+x)`) and the
  Tonelli–Shanks update (Cohen form `c = b^2; t = t*c`, preserving the invariant
  `r^2 = a*t`; the wrong update looped forever at l = 97, which the original test prime
  list did not include — 97 is now in it).

## Scope limits

- This tests CM small-D representations only (the CM route of LEAD-A2-COST.md). A
  non-CM construction cheaper than p^{1/3} curve orderings would still reopen A2 —
  none is known.
- The SEA cost model per curve order (p^{1/4} field ops, heuristic) is not re-tested
  here; it only affects the 256-bit pricing, not this verdict.
- B was fixed to the largest prime below p^{1/3}. A non-prime or smaller B changes the
  congruence classes; since the search covered the full Hasse window for this B and the
  representation question is about (t, D, f) triples with t ≡ p+1 (mod B), a hit for a
  different B′ would need its own window — the recorded cost model uses B = p^{1/3}
  within a factor 1 + O(10^-12) of this B, so the window is the relevant one.

## Visual-report note (repo rule)

No graphable change: the result is a bounded exhaustive search (a verdict, not a
spectrum). Graphs checked and why they stay current: the rho-parity barrier map and
the prime-IC lead heatmap describe mechanisms, not this search's output; no curve,
isogeny, or tower graph enters. The two receipts (`hits.json`, the Rust test output)
are the complete evidence; a plot would add nothing to a zero-hit exhaustive scan.

## Next action

None for A2 itself (closed at every size). The batch continues with the other
experiments; G42 (atlas KEY) and A1/A3/A4 (hardware-blocked cells) remain the open
routes named in `../INDEX.md`.