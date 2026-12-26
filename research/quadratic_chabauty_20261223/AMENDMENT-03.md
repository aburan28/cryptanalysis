# Amendment 03 — inverse reduction is not inverse global point

Date: 2026-12-22. Pre-outcome correction after development tests and before any frozen panel.

The amended construction and independent replay passed all 16 targets, but the inverse-target development control
incorrectly required the rational lift of `-P mod 11` to equal the rational point `-P`. The certified constructor
selects `[16]P`, whose reduction is `-P mod 11`; `[16]P` and `-P` are distinct over `Q`. The control now checks the
order-complement coefficient 16 and the modular inverse relation without equating the global points. The protocol
wording is clarified accordingly. No construction, certificate, target, seed, or admission rule changes.
`[pcc:unverified]`
