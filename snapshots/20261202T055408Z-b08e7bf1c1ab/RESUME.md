# Resume: three prime-field relation-finding leads (REL-LEADS-20261202)

## Goal

The owner asked, on 2026-12-02, to chase three relation-finding leads for
index calculus on prime-field elliptic curves:

- **L1: principal-divisor relations.** Use f in L(nO) whose norm splits
  over the factor base.
- **L2: Xedni-style lifting used to find relations.** The ECDLP is not
  solved in one shot.
- **L3: rho-style parallel walks that harvest relations.**

Each lead is decided at a frozen gate, with exact counts and every
log/relation verified. Toy sizes only, no speed claim, `[pcc:unverified]`.

## Lead / hypothesis

The lab surveys are summarised in `research/relation_leads_20261202/PROTOCOL.md`
§0. Most direct forms are already measured. This study targets the untested
pieces:

- **H-L1.** The Riemann–Roch norm parametrisation, used as a PKM
  presentation (`rr`), needs narrower F4 matrices (`max_cols`) than raw on
  the lead-sweep registry, and reaches m >= 5, where sym cannot build
  S~_{m+1}.
- **H-L2.** Lifts harvest factor-base relations beyond the mod-p line
  relations. Predicted: none at b >= 12.
- **H-L3.** Factor-base-step walks (steps of unknown log) beat rho.
  Predicted: cost grows as sqrt(r+1).

## Spec

- **Frozen protocol:** `research/relation_leads_20261202/PROTOCOL.md`
  (committed before any run at ed9241bf4).
- **Seeds:** `research/relation_leads_20261202/seed_manifest.json`
  (sha256 da714a77df613bae94fd8dddcffc51db3e809d69b83c2fd026c24c972e10f784).
- **L1 lead specs:** `research/relation_leads_20261202/l1_rr_presentation/lead-rr-presentation.json`
  and `lead-sym-reference.json`.
- **Registry:** workspace `docs/lead-testing/registry.json`, sha256 e840213ad5cf….

## State

- **Branch and PRs.** Branch `aburan28/practical-einstein-ly6kso` in
  isogeny-labs/cryptanalysis. Tracking PR #2226 is merged; work PR #2227 is
  a draft. The head includes the `rr` presentation in
  `suite/examples/pkm_tower_pilot.rs`: `rr_system`, `rr_norm_cofactor`,
  `sym_tower_levels`, and `--tower-presentation`.
- **Tests.** 4 new tests pass (rr and rrsub; amendment A1 added rrsub before any measurement): `cargo test --release --example
  pkm_tower_pilot -- rr_ tower_presentation`.
- **Smoke test** (scratch only, not data): one m = 5, t = 3 Kummer cell.
  Raw timed out at 30 s on both targets.
- **No measurement run has started yet.**

## Next steps

1. **L1 sweep.** From the workspace checkout:
   `python3 tools/lead_sweep.py run /home/user/cryptanalysis/research/relation_leads_20261202/l1_rr_presentation/lead-rr-presentation.json --phase auto --jobs 2 --cryptanalysis /home/user/cryptanalysis --out-root /home/user/cryptanalysis/research/relation_leads_20261202/l1_rr_presentation/runs`
   Then run the same with `lead-sym-reference.json` (the descriptive sym
   arm, whose raw arm is the replay check).
2. **L2:** `python3 research/relation_leads_20261202/l2_lift_harvest/harvest.py`
   (cypari2; panel b = 10..20, 2,000 lifts each).
3. **L3:** `python3 research/relation_leads_20261202/l3_fb_walk/fbwalk.py`
   (q = 2^20..2^26, r = 0, 1, 3, 7, 15, 31, 24 targets).
4. Write `README.md` with results, figures and PDF; add a `problems/`
   record for each obstruction; add the workspace `docs/results/index.json`
   record; tick the ACTIVE line; mark #2227 ready and enable auto-merge.

## Runs in flight

None yet. When the L1 sweep starts, record its pid and output directory
here. Its output goes to
`research/relation_leads_20261202/l1_rr_presentation/runs/<lead-id>/<stamp>-phase<N>/`.

## Stop and success conditions

- Each hypothesis is decided at its frozen gate (PROTOCOL.md §§1–3).
- A failed lead gets its obstruction named in `problems/`.
- A resource kill is recorded as a limit, never as a negative.
- No speed or rho claim is made.

## Open questions

- research-kb and the lead atlas were unreachable in this session. That
  prior-art gap is recorded in PROTOCOL.md §0.
- The workspace sym lead spec uses `--presentation sym`, which the current
  pilot rejects. This study selects sym through `--tower-presentation sym`.
  The old spec needs updating separately.
