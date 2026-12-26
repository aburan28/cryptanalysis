# Launch receipt correction before any build

The first cold-build launch attempted to use `/usr/bin/time`, which is absent on this host. It exited 127 immediately before invoking Cargo; stderr is retained at `.resume/six-pullback/cold-build.stderr`. No compiler or test ran and no circuit outcome exists. The committed create-new runner `tools/ecc2k130_six_pullback_runner.py` now freezes a cold Rust1.88 release libtest build receipt and one 120-second/4-GiB exact-control invocation. This changes only process metering, not the six-source algebra or target protocol. [pcc:unverified]
