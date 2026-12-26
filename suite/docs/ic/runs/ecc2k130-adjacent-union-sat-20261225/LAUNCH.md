# Frozen release-control launch

The Rust1.88 release library test executable was compiled in 7m17s before
test outcomes. Its SHA-256 is
`b72b9beeb7944e147da5a9de8d12b14748ab0fc5c0237b77e862baa5f8f731c5`.
The two exact libtest names were confirmed with `--list`.

Run the committed process-control wrapper once for `verifier`, then once for
`fixed`:

```sh
python3 tools/ecc2k130_union_sat_control_runner.py verifier
python3 tools/ecc2k130_union_sat_control_runner.py fixed
```

Each command uses the same binary, `timeout 120s`, a 2-GiB address-space
limit, create-new stdout/stderr, and a create-new receipt with wall,
user/system and peak child RSS. A nonzero exit, timeout, assertion or solver
unknown is retained as its own outcome. The wrapper supplies only process
control; all field/group arithmetic is in frozen Rust source. [pcc:unverified]
