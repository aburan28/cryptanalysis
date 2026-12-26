# Build fixture type correction

The first cold Rust 1.88 release libtest build failed with `E0284` after 216.733 s wall and 3,315,316 KiB peak child RSS. The compiler could not infer the length of the four-wire array in the new test fixture. The [receipt](build.receipt.json) and [stderr](build.stderr) are retained. The test now declares `[u32; 4]`; the S4 circuit and prospective controls are unchanged. The original target directory is reused for an incremental `rebuild` stage, with separate costs. No exact control or ordinary-target query ran before this correction. [pcc:unverified]
