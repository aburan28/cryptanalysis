# Synthetic augmented-session output-root freeze

At 2026-12-25T16:06:59Z, the single evaluator command frozen in
[FULLTRANSCRIPT_PROTOCOL.md](FULLTRANSCRIPT_PROTOCOL.md) exited zero on
source commit `6aa5609b26`. It wrote 44,160 bytes of canonical JSON to the
local, untracked path `/tmp/klepto_fulltranscript_output_20261225.json`.
The runner printed SHA-256
`3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a`;
an independent `shasum -a 256` invocation on that file returned the same
root. The planting seed remains withheld. This commit freezes the root
before reveal; no population, timing, stealth, exclusivity, or SETUP claim
is made `[pcc:unverified]`.

The raw JSON is not committed because repository data files belong in the
artifact store, which currently returns 403. This is a fixed correctness
control with source-and-seed replay after reveal, not a raw-custodied
benchmark `[pcc:unverified]`.
