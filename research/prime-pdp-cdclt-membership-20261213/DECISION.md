# Membership CDCL(T) decision

Status: `TINY_CONTROLS_PASS; DEVELOPMENT_NOT_RUN`

The frozen 48-query tiny panel passed exact projected-model parity across
`F_{p^2}` brute force, strict-pair direct enumeration, filtered Sinz one-hot,
and all four compact CDCL(T) schedules. SAT witness mutations, an explicitly
unsound semantic clause, truncated/corrupted proof transcripts, and removal
of a comparator output unit were all detected. Artifact:
`results/tiny.json`, SHA-256
`068222c21c7fb4a0ecbc4bf823959a324dcc804f40c802d7de4b5874e17bd39c`.

No development or held-out scaling outcome has been opened. The immutable
development and holdout gates remain in `PROTOCOL.md`. `[pcc:unverified]`

