# Tiered support search controls

The [prospective protocol](PROTOCOL.md) was committed at `5f6d99fd7` before the opt-in Rust implementation `635cec13f` or any control outcome. The solver now has four branch classes (tier 3 last support, tier 2 first three, tier 1 fourth, tier 0 auxiliaries) in the new target-root mode; the existing Boolean priority API still maps to tier 1. The encoded curve equations and accepted relation verifier did not change. These are producer observations [pcc:unverified].

The Rust 1.88 release [test build](build.receipt.json) passed in 497.208 s wall, 1,227.508 s child user, 50.474 s child system and 5,267,192 KB peak RSS. Binary SHA-256: `94fb59ce9542f58e0872350d4f2c8aeb2e896a4ab5e48bf2d8da47cac67e57c6`. Build receipt SHA-256: `cc1bed78250b3a8dc778aec1daa8365e9eb283f72e02e633a5788a2200379256`.

The fresh-process [priority and CNF/XOR answer control](tier_order.receipt.json) passed in 0.190 s wall and 7,504 KB peak under 120 s/4 GiB. It directly observed tier 3 before tiers 2, 1 and 0, and matched Boolean-priority SAT/UNSAT answers on a deterministic XOR instance. This does not establish full solver equivalence on arbitrary instances. [pcc:unverified]

The [constructed positive](constructed_positive.receipt.json) passed in 7.766 s wall, 4.248 s child user, 3.357 s child system and 809,188 KB peak. Full five-point group, S6 and signed Frobenius row replay passed. Target-root activated first with two roots and 194 guarded clauses, then three-leaf theory with four roots and 516 clauses. The circuit had 214,464 variables, 608,528 CNF clauses and 11,836 XOR rows, identical to the untiered target-root circuit. [pcc:unverified]

The separate [altered-target negative](altered_negative.receipt.json) returned UNSAT in 8.487 s wall, 5.214 s child user, 3.142 s child system and 1,284,056 KB peak. Target-root activated before three-leaf again. Both constructed controls fixed all support bits at level zero, so they cannot measure the proposed ordinary-target search-order benefit. [pcc:unverified]

Build plus three controls cost 513.652 s sequential wall, 1,236.982 s child user and 57.007 s child system. The twelve original receipts and streams occupy 6,777 bytes in `.resume/tiered-bridge-controls/`; nonempty stdout streams remain there, pinned by the committed receipts. The clause, positive and negative receipt SHA-256s are `73f961672423280f4666429ced87bb30cbc37dbcb89d73c58cf54455b0b242b2`, `9829e8abe214250aa79856eeaa032597f61970946b10248bf310917f0f852905` and `39762665145eef01b7c25c8dd2beb4694c2ca8ef9099d3b05a564b1e91155638`.

These gates admit the separately frozen [ordinary panel](../ecc2k130-tiered-ordinary-20261225/PROTOCOL.md). No ordinary-target yield, independent rank, rho comparison, scalar or asymptotic relation oracle is established by the controls. [pcc:unverified]
