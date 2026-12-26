# Independent check of the 26-step SHA-256 SFS pair

Status: independent checks passed, PCC claim `PCC-20261226-d1126c` remains `[pcc:unverified]` until a signed verdict. The [verification protocol](VERIFY26_PROTOCOL.md), [manifest](VERIFY26_MANIFEST.json), Python and Rust verifier sources and binaries were frozen before verification. The candidate is retained exactly in the [lab result](../../docs/results/sha256-sfs-26-local.json) and in the raw search output.

The standalone Python SHA-256 self-test passed against the published `abc` and empty-message digests. It confirmed identical 256-bit chaining values, distinct message blocks with support `{3,11,12}`, `W3=(0,1)`, `dW11=-0x02004000`, `dW12=-1`, equal expanded W13..W25, and differing W26 (`62e67d0a` versus `55d2790a`). Its independent feed-forward compression outputs match after 13 and 26 steps; the 26-step output is `61d7a2f26ddc792d5053835a08b1775fa599e8ef7c755f97f8ddd99fc5d3ec6e`. The two 27-step outputs differ. The crate's direct `u32` evaluator and symbolic IR independently agree at 13, 26 and 27. The pinned `semi_free_start.rs` regression test passed in the isolated study checkout (one selected test). The main working branch's full library-test build hit unrelated missing modules and fixtures; this does not affect the independent candidate verification.

The result raises this lab's locally checked SHA-256 semi-free-start count from 25 to 26. It is a local count, not a published-world-record claim. The 27-step paths remain open.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/verify26/python_stdout.jsonl` | `54aa3ac7ccd90f2865431aedbbe1e6c51fedf94d30412137d68c07658076e3f1` |
| `runs/verify26/rust_stdout.jsonl` | `961d79e5dcf7ce989fb240cff26c455d18b0afc35232070b8c57de6f0ca81335` |
| `runs/verify26/pinned_test_final_stdout.log.gz` | `622012db167003875011e5e3a8fba8d50314f49e649bf498633337dd74d496d9` |
| `runs/verify26/pinned_test_final_stderr.log` | `4a28d0e78d60d3880ba1d5a4c5304150bfd87beb7bdd251585031f6e6ac9ffda` |
| `suite/src/cryptanalysis/sym_techniques/hash/semi_free_start.rs` | `ff8ce9b46b0fcff2744520d327def19f4a4e0b9bc9da10503a4bcb3c46018c84` |
