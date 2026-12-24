# Sparse Fourier/Radon tomography on the x-line

**Outcome: negative for this protocol; H1 is killed and no escalation is
warranted.** Exact coordinate-only recovery works equally well on actual curves
and matched random permutations, spectral concentration does not separate them,
and the charged extraction is linear in the group order while direct BSGS/rho
are much cheaper at every measured order. `[pcc:unverified]`

Protocol and seeds were committed before outcomes. The corrected implementation
is commit `97d3ccc0eb`; PR #3419 is the review record. All inputs are public
fixed or deterministically generated toy curves. All empirical statements here
are `[pcc:unverified]`.

## Implemented method

The Rust module `suite/src/cryptanalysis/radon_tomography.rs` implements:

- exact enumeration of `phi[k]=x([k]G)` with an infinity sentinel;
- exact target samples `F(a,b)=x([a]G+[b]Q)` on three 12-point lines;
- full complex DFTs with the largest four non-DC bins, energy and Parseval
  checks (this is sparse selection, not a claimed sublinear sparse FFT);
- exact integer finite-Radon projections on a tiny prime grid and independent
  2D Fourier-slice checks;
- a coordinate-only extractor computing the DFT residual for every candidate
  direction `e`, followed by independent `[e]G=Q` winner and runner-up replays;
- direct counted BSGS and deterministic counted Pollard-rho references on the
  identical target.

By Parseval's identity, zero spectral residual is equivalent to an exact
sampled-line equality. The implementation therefore charges all `r` candidate
DFT scans and the complete public x-line; no candidate enumeration is hidden as
precomputation. The CLI wiring is in `suite/src/cli/tools/icx.rs`, and the
module export is in `suite/src/cryptanalysis/mod.rs`.

![Frozen experiment and accounting pipeline](pipeline.png)

Editable sources and standalone renderings are `pipeline.dot`, `pipeline.svg`
and `pipeline.pdf`. The PDF version of this report embeds the same visual.

## Controls and instrument validity

All nine focused release tests passed, with zero failures. The direct sampling
control checks all 36 actual EC samples against the public x-line.
`[pcc:unverified]`

The serialized planted controls also all pass: the bin-aligned cosine recovers
candidate 37 with top-4 non-DC energy ratio `1.0` and Parseval error
`3.814506540297985e-16`; the permutation control `k -> 17k+9 mod 120` recovers
37; the order-5 finite-Radon control has six directions, 150 charged projection
additions and maximum Fourier-slice error `4.687428401686771e-13`; the 2D tone
recovers `(2,3)` with peak magnitude `25.0`, second magnitude
`3.9983445677392e-15`, and 625 charged complex multiplications.
`[pcc:unverified]`

The earlier Radon modular-offset and non-bin-aligned cosine control failures,
stale-build cancellations, and the invalid first full panel are preserved in
`AMENDMENT-20261222.md` and the compact logs. The invalid first panel omitted
`d*v` in reference indexing and supplies no evidence for this report's
conclusions. `[pcc:unverified]`

## Natural-curve spectral outcomes

Every actual and null arm has a unique best candidate, true rank 1, zero true
score, and a successful winner replay. Every runner-up replay mismatches.
Actual recovery is exact in 8/8 cases, and random-permutation recovery is exact
in 32/32 cases: 16/16 unconstrained and 16/16 negation-matched. Across all 40
arms, the maximum Parseval error is `4.144068069880106e-16`. Actual best-wrong
scores range from `40568.666666666664` to `1915237357.6666667`, so no wrong
winner was accepted. `[pcc:unverified]`

Spectral ratios below are rounded to six decimals for layout; the raw JSON retains full output values. `[pcc:unverified]`

| Case | `r` | Planted `d` | Actual recovery | Null exact | Actual top-4 | Wrong-direction median | Maximum null top-4 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| dev179 | 191 | 62 | 62 | 4/4 | 0.703365 | 0.698974 | 0.718403 |
| dev739 | 719 | 215 | 215 | 4/4 | 0.663101 | 0.698349 | 0.736795 |
| hold10 | 719 | 128 | 128 | 4/4 | 0.733522 | 0.695877 | 0.716795 |
| dev2749 | 2749 | 2161 | 2161 | 4/4 | 0.591328 | 0.694918 | 0.739789 |
| hold12 | 3301 | 1307 | 1307 | 4/4 | 0.748066 | 0.694657 | 0.732370 |
| hold14 | 9539 | 6430 | 6430 | 4/4 | 0.644476 | 0.696821 | 0.701114 |
| dev10177 | 10321 | 4684 | 4684 | 4/4 | 0.661866 | 0.696167 | 0.819142 |
| hold16 | 53569 | 10391 | 10391 | 4/4 | 0.739121 | 0.696271 | 0.828614 |

The held-out generated curve identities are `(p,r)` = `(769,719)`,
`(3307,3301)`, `(9391,9539)` and `(53591,53569)` for hold10/12/14/16,
respectively. Exact field coefficients, generators, targets and child seeds are
in the raw JSON. `[pcc:unverified]`

There is no spectral separation satisfying E3. Actual top-4 concentration is
below the maximum null on six cases and only slightly above it on hold10 and
hold12; no actual value approaches the required factor of two over both null
and wrong-direction controls. The exact null recoveries also directly refute
E2 and show that direction alignment is generic permutation structure, not
curve-specific `d` leakage. `[pcc:unverified]`

## Counted-subset cost comparison

EC work below is group additions plus doublings, including public x-line setup,
line sampling and winner/runner-up replays. Each actual arm has 36 total and 36
unique target queries, 14 scalar multiplications, `r` candidates,
`3(r+1)` DFT calls and `432(r+1)` complex multiplications. BSGS and rho have
2 and 3 scalar multiplications respectively. All eight BSGS and all eight rho
runs recover and replay the same target; rho needs zero restarts.
`[pcc:unverified]`

This is an exact counted subset, not complete spectral work. It excludes root
generation, DFT additions, residual subtraction/norm/accumulation, sparse-peak
square roots and sorting, candidate sorting, allocation and hashing. The
subset already exceeds the frozen E4 threshold everywhere, so these omissions
cannot reverse the decision. No total-operation or wall-time comparison is
claimed. See amendment items 10-12.

| Case | EC work | DFT calls | Complex multiplications | BSGS EC work / giant steps | Rho EC work / walk steps |
| --- | ---: | ---: | ---: | ---: | ---: |
| dev179 | 260 | 576 | 82944 | 32 / 4 | 91 / 81 |
| dev739 | 796 | 2160 | 311040 | 53 / 7 | 67 / 54 |
| hold10 | 794 | 2160 | 311040 | 45 / 4 | 83 / 75 |
| dev2749 | 2832 | 8250 | 1188000 | 116 / 40 | 340 / 324 |
| hold12 | 3387 | 9906 | 1426464 | 103 / 22 | 364 / 348 |
| hold14 | 9627 | 28620 | 4121280 | 189 / 65 | 328 / 309 |
| dev10177 | 10407 | 30966 | 4459104 | 172 / 45 | 617 / 600 |
| hold16 | 53664 | 160710 | 23142240 | 305 / 44 | 1400 / 1380 |

E4 fails on every case for both EC work and the counted spectral subset.
Candidate DFT work is exactly linear in `r`, and the public x-line alone costs
`r` additions. The measured gap grows into the largest order, where extraction
uses 53,664 EC operations and 23,142,240 complex multiplications against 305
BSGS or 1400 rho EC operations. These are operation counts, not a wall-time
speed comparison. `[pcc:unverified]`

For this frozen full-x-line design specifically, materializing `phi` requires
`r` successive EC additions and the all-candidate scan requires `Omega(r)`
candidate work. Parseval permits replacing every spectral residual with direct
sampled-vector equality, eliminating the DFT without changing the selected
candidate. This scoped `Omega(r)` materialization/scan observation is not a
lower bound for arbitrary coordinate-only ECDLP methods; the generic-group
`Omega(sqrt(r))` bound does not cover algorithms exploiting coordinate
representations. `[pcc:unverified]`

The raw record additionally carries per-arm incremental/inherited setup,
adds/doubles/scalar-multiplication splits, unique queries, candidate count,
true rank/score, winner/runner-up identities/scores, best-wrong score, median
wrong score, minimum-score ties, replay splits, BSGS table entries and rho
restart counts. It does not retain full candidate score vectors and cannot
independently reconstruct every candidate ranking; amendment item 11 narrows
the frozen evidence promise accordingly. Null arms explicitly charge the
inherited public x-line in their full cost while reporting zero incremental EC
sampling work for their synthetic permuted oracle. `[pcc:unverified]`

## Replay and evidence locations

The valid full panel and the repeated full panel (including `hold12`) are
byte-identical. `results.json` and `replay.json` are each 93,517 bytes with
SHA-256 `3604e55c57447cc24f9c290124a26a7b76c6cb807cb7df07822a558e6301cad2`.
Their stdout files each have SHA-256
`3ce1b500e539c3768d40d0c5f04caf98322f299087f0f8f643f3dbd464fc56f6`.
The measured `ca-icx` executable has SHA-256
`c0c4249af1d5791efc89b6092139e3e4cc5aa472e701d9f652c24ef1a9e7fc21`.
`[pcc:unverified]`

`RUN_MANIFEST.md` pins the protocol, seeds, source, hardware, commands, invalid
run and local gates. Raw JSON and the 444,792-byte format log exceed the Git
data threshold. S3 artifact upload failed with `NoCredentials`, so those files
are gitignored and retained in the append-only Git checkpoint ref named in the
manifest; compact reports, controls, visuals and Clippy output are committed.
`[pcc:unverified]`

## Checks and limits

- Focused release tests: 9/9 pass; release CLI panel and replay exit 0.
  `[pcc:unverified]`
- The new module passes direct `rustfmt --check`. Standard `cargo fmt --check`
  fails on pre-existing suite-wide formatting; the raw log is hash-pinned.
- Strict Clippy (`--release --lib --bin ca-icx --test icx -- -D warnings`)
  fails on 40 pre-existing library lints. No error location references the new
  Radon module. The complete 25,174-byte log is `clippy-strict.log`.
- Local research, skills/shared-code parity and PCC ledger checks pass. GitHub
  parity jobs failed during runner startup with no executed steps; remaining
  CI is tracked in PR #3419.
- The pre-existing benchrec gate failure and the non-benchmark push opt-out are
  documented in `RUN_MANIFEST.md`.

This bounded toy panel does not prove generic ECDLP security. It kills the
frozen concentration/sub-rho claim for these exact DFT/Radon instruments and
query model. No larger run is justified by E1-E4. `[pcc:unverified]`

The canonical IC scoreboard, progress panels and curve-transport graphs were
reviewed through the newest log and current goal brief. This negative toy
diagnostic adds no score, new attack-performance result or transport edge, so
those canonical panels remain current. The atlas/KB tooling gaps and the direct
primary sources read are recorded in `PROTOCOL.md`; no source ID is invented.
