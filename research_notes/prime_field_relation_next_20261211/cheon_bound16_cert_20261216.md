# Research notes: Cheon bound-16 certification-prime interaction study

Date: 2026-12-16. Thread: `prime_field_relation_next_20261211` (lane 9a
cost-polish successor), cryptanalysis repo, conductor T-927, branch
`research/cheon-bound16-cert-20261216`.

## Lead and provenance

The singleton-cert study (`CHEON-SINGLETON-CERT-20261216`, PR #2966,
merge `96268ebd5`) closed with an exact mechanism at p=43: the two
singleton screens `{1009}` and `{1013}` reject the same count of cells
(152) but different sets, and the certification screen amplifies the
difference — arm G's four inconclusive survivors (a Mazur order
annihilates the reduction at the cert prime) each pay rational
certification instead of skipping it, +400 = 4 x 100 rational ops (the
100-op constant reproducing on the inconclusive path). The REPORT named
the next step: freeze the H stack as the cost-polish recommendation and
test the cert-prime x survivor-set interaction at bound 16, because the
p=43 mechanism is one data point.

The code reading that makes bound 16 a genuine new measurement: the
frozen `screen_cell` scans `ai in 1..=relation_bound`,
`bi in -relation_bound..=relation_bound` for a relation-box witness at
each prime (`suite/src/cryptanalysis/cheon_tail_screen.rs`). At bound 16
the scanned box is 33 x 33 per prime instead of 17 x 17, so:

1. **Bound monotonicity of rejections (theorem).** A cell rejected at
   the wider bound found no witness in the wider box at every prime;
   the narrower box is contained in the wider box, so the cell is also
   rejected at the narrower bound: `rejections(bound 16) ⊆
   rejections(bound 8)` per arm, count-wise.
2. **Box-containment monotonicity of relation counts.** The bound-8
   relation search enumerates a box contained in the bound-16 box; with
   the frozen instrument's exhaustive enumeration, every bound-8
   certified relation is re-found at bound 16, so the count is
   non-decreasing. The widening-regime study's P2 established the same
   monotonicity shape on its corpus.

A violation of either is an implementation finding, never a mathematical
result — the frozen protocol catches it either way.

## Sources checked

- research-kb `search_knowledge` 2026-12-16 (catalog revision
  `60cbb2d67f504d5689d28ad66770ed53`): two queries — relation-bound /
  witness-box widening monotonicity, and certification-screen
  inconclusive amplification — all hits are internal notes from other
  threads (H-XEDN-2945b2, H-ECRANK-ee6e0e); no prior art on the
  box-width x certification-screen interaction; a miss is not evidence
  of absence.
- Lead atlas: VLT1 ciphertext in this checkout; matcher not runnable
  (disclosed, as in every predecessor study).
- Frozen predecessor evidence (read-only):
  `cheon_singleton_cert_20261216/results.json` (SHA-256
  `ecaab157...2f4`) — the bound-8 reference for the monotonicity
  checks; `cheon_screen_set_20261215/results.json` (`fb8c9e7e...c616`);
  certification-screen REPORT.

## Design decisions (frozen in PROTOCOL.md / PREDICTIONS.json)

- Arms: A (frozen pair, control), F (`{1009}`+cert@1009), G
  (`{1013}`+cert@1009), H (`{1013}`+cert@1013, the adopted stack). The
  bound-16 cell domain is a new held-out input set, frozen here before
  any run (owner rule: protocol before held-out inputs).
- Targets at bound 16 on arms A and H (control arm + adopted stack).
- P1/P2 carry the two theorem-backed monotonicities (arm-level
  losslessness; bound monotonicity of relation counts and rejection
  counts against the frozen bound-8 evidence). P3/P4 are the tail shape
  and the stack bet (the P4 shape held for F and G at bound 8). P5 the
  target equality.
- The interaction itself (tail(G) versus tail(F), inconclusive counts at
  bound 16) carries **no frozen bet**: the survivor-set composition at
  the wider box has no frozen direction, so it is recorded as a
  measurement either way.
- The driver gates `relation_coefficient_bound == 16` (the frozen
  parameter gate of the study); the underlying instruments are
  parameterized by the bound already (the widening-regime study ran
  bounds {16, 32} through them).