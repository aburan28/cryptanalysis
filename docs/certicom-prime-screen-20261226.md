# Certicom prime-challenge structural screen: ECCp-79 + ECCp-131

**Date:** 2026-12-26 · **Tier:** toy / reference · `[pcc:unverified]`
**Driver:** `research/certicom_prime_screen_20261226/screen.py` → `evidence.json`
**Tool:** `crax ecc-safety` (`suite/src/ecc_safety.rs`, merged #3099)
**Extends:** #3768 (corpus validation + ECCp-131)

## Scope

Of the nine Certicom ECCp prime-field challenge curves, exactly **two** carry
authoritative parameters in the attached repos, and both are screened here:

| curve | parameter source (provenance in `evidence.json`) |
|:--|:--|
| ECCp-79 | `isogeny-labs/crypto:examples/eccp79_rho.rs` @ `e16a40df`, sha256 `2bcd976d…` |
| ECCp-131 | `isogeny-labs/crypto:docs/curves/sources/certicom-prime-models.json` (record `ECCp-131`; `src/ecc/curve_zoo.rs`), sha256 `b6caa933…` |

Parameters are transcribed verbatim from those files; `crax`'s
`generator_on_curve` and `non_singular` checks independently validate the
transcription (both pass). The driver computes no cryptographic quantity
itself (AGENTS.md exception 3).

The remaining seven — **ECCp-89, ECCp-97, ECCp-109, ECCp-163, ECCp-191,
ECCp-239, ECCp-359** — are **not parameterized** anywhere in the attached
repos, and `ecdb` (which holds them) has **no token** in this environment.
They are recorded as sourcing-blocked in `evidence.json`, not invented
(AGENTS.md §4, §5). Supplying an `ECDB_TOKEN` or the seven parameter sets
completes the full nine-curve sweep.

This is a **screening** report. It makes **no** claim about breaking any curve.

## Result — both structurally clean, √2 the only lever

Every `crax ecc-safety` check passes on both curves (full JSON in
`evidence.json`):

| curve | anomalous | supersingular / MOV (`k≤6`) | singular | gen on curve | Weil descent | order smoothness | j-invariant | rho fold |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| ECCp-79 | pass | pass | pass | pass | pass | pass | `36124310540984600638317` (generic) | **√2** (×1.4142) |
| ECCp-131 | pass | pass | pass | pass | pass | pass | `424712279079156405453899315082070930793` (generic) | **√2** (×1.4142) |

Both curves have cofactor 1 (prime order), no anomalous / supersingular /
MOV / Weil-descent / smooth-order structure, and a generic j-invariant whose
automorphism group is `{±1}`. The sole structural lever is the order-2
negation map, giving the standard **√2 ≈ 1.414×** Pollard-rho speedup and
nothing more — after which only generic collision search and the
precomputation economics remain (companion: #3778, and the economics page
isogeny-labs/isogeny-labs#330).

## Reproduce

```bash
python3 research/certicom_prime_screen_20261226/screen.py
# both: all_pass=True, generator_on_curve=pass, fold=2; transcription self-check PASS
```

## Scope and limits

- Toy / reference tier; validates no attack and establishes no new fact about
  breaking either curve.
- Two of nine curves; the other seven are sourcing-blocked (above), not screened.
- `crax` must be pre-built (`suite/target/release/crax`); the suite lib does
  not build on `main` as of this writing (unrelated modules — see issue #3780),
  but the `ecc-safety` binary predates that breakage and runs.
