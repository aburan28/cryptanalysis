# Full Karatsuba two-arm circuit control

The [prospective protocol](PROTOCOL.md), optional product-backend plumbing
and constructed-control test were committed at `9e32c9bdd` before outcome.
The schoolbook encoder remains the default. The opt-in candidate replaces
every variable-variable field product in the masked two-arm five-S3
system with the [exact standalone Karatsuba gadget](../ecc2k130-karatsuba-gadget-20261225/RESULT.md).
The normal-weight-five source, adjacent mask, target, branch priority and
group/S6/signed-row verifier were not changed.

The Rust1.88 release test [build](build.receipt.json) passed: 486.198 s
wall, 1,200.476 s aggregate child user, 48.610 s aggregate child system,
5,316,016 KB peak child RSS. The resulting test binary SHA-256 was
`8853162a79d27d85e68db226789234d36e8afee7f57aee400d1a907362723eec`.
Build receipt SHA-256 was
`8dfd78b424398ebf4e79460ecf7c038440fe430e3f40945ade7019da3c9fe62b`.

The one fresh [fixed-control attempt](two_arm_fixed.receipt.json) exited
`-6` after **29.400 s** whole wall, 14.833 s child user, 14.368 s child
system and 3,463,324 KB peak child RSS under the declared 120-second wall
and 4-GiB address-space caps. Its stderr reports
`memory allocation of 43040 bytes failed`. The process aborted during
circuit construction, before the circuit-size line, SAT/UNSAT verdict,
group witness replay or altered-target negative. The test harness stdout
shows failure, not a completed control. The receipt SHA-256 is
`65c408951cccc90eee86ec1514f95051c9754eb097726df78c4a95e7029a1b4d`;
raw stderr/stdout SHA-256s are
`5b538979b3a469f68e89c1466baedc8d68ba9b44aacf8d107e7cf214070e9850`
and `daf071121a9ffe32bbce44190e37a068c96d08bff63fd7b660dd95b77d786dca`.
Raw streams remain under `.resume/karatsuba-union/`; artifact-store upload
was unavailable. RSS is below 4 GiB because the address-space limit also
includes reserved and mapped virtual memory.

The prior schoolbook masked circuit completed a constructed positive and
altered-target UNSAT control at 4 GiB, with 389,964 variables, 1,140,759
stored clauses and 8,384 XOR rows. The all-Karatsuba candidate's **full
circuit size is unmeasured** because its construction aborted. Its smaller
standalone CNF and larger XOR count did not translate into a usable full
encoding at this cap. No ordinary-target query was launched, as the
protocol required. Thus there is no relation yield, rank, matched rho
comparison, scalar or `p^{o(1)}` result from this variant. A later hybrid
product backend would need its own prospective circuit and cost gate;
repeating this exact all-Karatsuba run unchanged is not justified.
[pcc:unverified]

## Default-path recheck

The separately frozen [amendment](AMENDMENT-01.md) ran the unchanged
schoolbook test on the **same binary**. Its constructed positive and
altered-target UNSAT negative both passed, including exact group/S6 and
signed-row replay. The measured circuit remained exactly
389,964 variables / 1,140,759 clauses / 8,384 XOR rows. Its
[receipt](schoolbook_control.receipt.json) records 11.761 s complete wall,
2.827 s child user, 8.744 s child system and 2,166,100 KB peak child RSS
under the same 120-second/4-GiB caps. Receipt SHA-256:
`ae75d0b8cd32a6aa3e027a4a63df4c5f893019067e8586d65f2108904f576b4d`.
This verifies that the opt-in plumbing preserved the default control;
the failed all-Karatsuba cell remains failed. [pcc:unverified]

The final Rust1.88 release `ca-icx` build passed in 6m03s. Touched-file
rustfmt, Python syntax, diff, research, artifact and checkpoint gates
passed. Required whole-suite release Clippy still exits on 167 existing
library diagnostics; none names a changed module. Its retained log is
`.resume/karatsuba-union/clippy.stderr.txt`. The command connection
briefly dropped during Clippy; inspection confirmed the original process
continued and completed, so it was not rerun.
