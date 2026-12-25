# Frozen fresh weight-four coordinate panel

The native Rust collector generated [panel.json](panel.json) from the previously committed seed manifest. Its SHA-256 is `cbd6940a97694260d034ac260a34562f398d80eb161baf92bc2495b18055a2d9`; blind-0 accepted counter 7 and blind-1 accepted counter 4. Both exact prime-subgroup coordinates and the [generation receipt](panel.receipt.json) are committed before any ordinary query. The query receives coordinates, not a target scalar. [pcc:unverified]

Run blind-0 branch 0 once at the frozen 60s wall, 4 GiB address-space and 1,000,000-conflict caps. Continue the seven other branches only if the first logs a finite first-pair root, a target-root activation and at least 100 completed telemetry conflicts, or returns an independently replayed ordinary witness. Timeout without a model is censored. [pcc:unverified]
