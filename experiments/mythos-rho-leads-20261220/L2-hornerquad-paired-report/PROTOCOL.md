# LEDGER open item — paired HornerQuad/QuotDiv report + cube-root threshold

**Lead**: `LEDGER.md` Open items, second bullet (IC side)
(`mythos-run-rho/LEDGER.md` §Open items)
**Program**: mythos rho-parity (`mythos-run-rho/`)
**Converted**: 2026-12-20
**Status**: `open`

## Claim

The missing item is an independently checked paired HornerQuad/QuotDiv report on the same
preserved inputs with equal projected base-field outputs and explicit exceptional-case scope
(`prime_field_evidence_status_20261211`). The cube-root threshold stays unverified.

## Cheapest discriminating test

Produce the paired report: same preserved inputs, equal projected base-field outputs,
exceptional cases explicit; independent checker (not the producing session).

## Pre-registered falsifier

None stated upstream; a pair that fails equality of projected outputs under the checker is
the refutation. Report verdict pass/fail per pair.

## Cost and hardware

Small; desk + native checks.

## Launch

Locate the preserved inputs under `prime_field_evidence_status_20261211` in the crypto repo;
build the paired harness; run an independent verifier over it.

## Artifacts and evidence

- `mythos-run-rho/LEDGER.md` §Open items; referenced status note
  `crypto:research/prime_field_evidence_status_20261211`.
