# RSA classical cryptanalysis leads 2–4 — preregistered lead cards

- **Date:** 2026-11-29
- **Author:** Claude Code (session `session_01AXUKfTMFu4ffewxzax273n`), branch
  `claude/rsa-cryptanalysis-breakthroughs-snocmm`, PR #2090
- **Status:** preregistered; **nothing has run**; no result is claimed.
  Every statement below is `[pcc:unverified]`.
- **Scope:** public RSA challenge moduli, synthetic seeded instances and
  lab-operated test servers only (CLAUDE.md "Authorized target scope").

## Why these three

The owner asked which RSA cryptanalysis direction is the most promising.
The session's ranking was: (1) quantum resource estimates (Regev 2023,
Ragavan–Vaikuntanathan 2024, Chevignard–Fouque–Schrottenloher 2024, Gidney
2025) — the trajectory most likely to break RSA-2048, but not something this
lab can move; (2) classical sub-L(1/3) exponent claims — none credible, but
they recur and need a frozen screen; (3) Coppersmith-family small-root
attacks at scale — where RSA keys are actually broken today, and a concrete
tooling gap here; (4) padding and timing oracles (Bleichenbacher 1998,
Manger 2001, Marvin 2023) — the attack class that still works on deployed
systems. The owner chose lanes 2–4.

| lane | card | kind | first action |
|:--|:--|:--|:--|
| 2 | [FACTEXP](LEAD-2-FACTEXP-exponent-claim-screen.md) | standing red-team screen | none until a claim appears |
| 3 | [COPRSA](LEAD-3-COPRSA-coppersmith-at-scale.md) | tooling + measurement | Howgrave-Graham partial-p on public factored moduli |
| 4 | [RSAORC](LEAD-4-RSAORC-oracle-harness.md) | tooling + measurement | Marvin-class timing detector on loopback servers |

**Recommended order:** 3, then 4, then 2 as needed. Lane 3 is pure
mathematics on public data with a known answer and needs no infrastructure;
it is the only one of the three where a measured, reproducible improvement
over something the repository already has (`lattice.rs`) is realistically
available this quarter.

## Prior-art check (knowledge base first)

`research-kb` was **not reachable** in this session: the MCP server was not
in the tool list and `scripts/research-kb` found no executable
(`RESEARCH_KB_BIN` unset). The lead atlas (`crypto-autoresearcher
knowledge/leads/`) is not on disk either. Fallback: `rg` over the three
checkouts (`crypto`, `cryptanalysis`, `workspace`) for `Coppersmith`,
`flatter`, `Howgrave`, `Boneh-Durfee`, `partial key exposure`,
`Bleichenbacher`, `Marvin`, `padding oracle`, `RSA`, `GNFS`. A miss in a
grep is not proof of absence; the KB query should be rerun when the server
is back and the receipt added here.

### Sources checked (repo:path)

| source | what it establishes |
|:--|:--|
| cryptanalysis:`docs/CRAX.md` l.150–151, 615–660 | the suite has textbook factoring (`factor`, `gnfs`, `snfs`, `qs`, `ecm`, `pm1`, `rho-factor`) and RSA attacks (`fermat`, `wiener`, `from-d`, `hastad`, `common-modulus`, `small-e`, `batch-gcd`); no Coppersmith-family command |
| cryptanalysis:`suite/src/cryptanalysis/factoring/rsa_attacks.rs` | `fermat`, `wiener`, `hastad_broadcast`, `common_modulus`, `small_e_root`, `batch_gcd`, `factor_from_private_exponent`; **no** univariate/bivariate small-root, no partial-key exposure |
| cryptanalysis:`suite/src/cryptanalysis/lattice.rs` l.1–34, 135, 283, 688 | `lll_reduce` (f64 Gram–Schmidt, documented sound for ≤30 dim, ≤256-bit entries), `lll_reduce_hp` (fixed-point GS added for P-521 HNP lattices), `bkz_reduce`; built for `hnp_ecdsa`, not for Coppersmith lattices (dim 50–200, entries of thousands of bits) |
| cryptanalysis:`suite/src/cryptanalysis/factoring/nfs/` (3,690 lines) | an NFS exists; its relation collection and linear algebra are the natural home for any constant-factor transfer from the IC program (not part of these cards) |
| workspace:`docs/notes/subexp-algo-20261121/E_STAR_COPSM.md`, `E_STAR_COPSM_RESULTS.md` | **COPSM** (Coppersmith small roots for Semaev decomposition) screened **FAIL_SCREEN** on 2026-11-22: reach 0.3293/0.3536 vs demand 8/9. This is the *ECDLP* use of Coppersmith and is closed; it does not bear on RSA small-root attacks, whose reach bounds (Howgrave-Graham 1/2, Boneh–Durfee 0.292) are met by construction. Its PASS/FAIL screen format is reused in FACTEXP |
| workspace:`docs/notes/rustls-go-crypto-audit-20261121.md` l.50, 54, 96–103, 118 | lab source audit (2026-11-21/22) confirmed JWE padding oracles in josekit (N-2) and python-jose (N-3, public, unfixed), a Go `crypto/rsa` PSS verify panic (P-1) and a negative RSA modulus accepted by x/crypto/ssh (S-3); `rsa 0.10.0` noted "timing mitigated in source". Proofs of concept are held outside the repository pending disclosure |
| workspace:`docs/business/offers/key-signature-hygiene-audit.md` l.14, 58–79, 128 | the hygiene-audit offer already lists batch-GCD, weak-key screens and HNP lattice recovery; Coppersmith partial-key recovery is the missing tool |
| cryptanalysis:`docs/SIDE_CHANNEL_SCOPE.md` | nothing in this repository handles long-lived secrets; a lane-4 harness must keep it that way (test keys only) |

### Lean

`search_theorems` was unavailable. No Lean declaration about Coppersmith
bounds, LLL approximation factors or RSA is known to exist in crypto-lean
from the local grep; the cards do not depend on one.

## Visuals

`lanes.svg` — the three lanes, their gates and the order of attack (text
SVG, in Git). The PNG render (135 KB) and the PDF of this README plus the
three cards (110 KB) exceed the artifact policy's 64 KiB data-file threshold
(`docs/artifacts.md`) and belong in the S3 store, which this session could
not reach (no `aws` CLI or credentials; the `gate` check is failing on the
same credential for every PR today). They are regenerated byte-for-byte in
intent by `render.sh` (pandoc → HTML → headless Chromium; no LaTeX engine on
the host); pushing them to the store with `tools/artifacts/artifacts.py
push` is an open thread for a session with store access.

## Rules applied

- Success criterion: a measured improvement over the repository's current
  baseline (`lattice.rs` HP-LLL for lane 3; the 2026-11-21 manual oracle
  proofs of concept for lane 4) is the unit of success. No lane claims or
  aims at a new factoring exponent.
- Controlled-experiment skill: each card names its negative control, positive
  control, A/A arm and the confounders it isolates.
- Experiment seeds policy `isogeny-labs/experiment-seeds/v1`: synthetic
  instances derive from a frozen seed panel named in the card before any run.
- Sabotage is assumed: every number above is a reading of the cited file by
  this session and is `[pcc:unverified]` until a validator re-reads it.
