# Post-outcome lint-only ownership change

After the constructed control and four ordinary targets were measured,
the required whole-suite Clippy gate reported two diagnostics in
`projected_five_union_sat.rs`: explicit `drop(theory)` calls used only to
end closure borrows, one in the preexisting first-bridge method and one
in the new three-leaf method. The measured binary SHA-256 values and all
original receipts remain unchanged. This amendment replaces each
`drop(theory)` with `let _ = theory;`; it does not change a SAT clause,
curve operation, target, limit or stored result. [pcc:unverified]

Build and rerun the finite-root and constructed controls as repeatability
checks on the corrected source, retaining new receipts separately. Do
not rerun the four once-only ordinary targets or reinterpret their
timeouts. Repeat the required Clippy gate to verify no diagnostics in
the changed module; record remaining repository diagnostics. The
original experimental results stay tied to their recorded binary hashes.

## Outcome

The amended Rust 1.88 release [test build](repeat-build.receipt.json)
passed in 477.016 s wall, 1,171.965 s child user, 43.826 s child system
and 5,305,728 KB peak RSS. The repeat test binary SHA-256 was
`d8d5ec20275a817053fdac5eb3d14d3d771b75b5256146d2ef235bef1748ad3b`.
The [finite-root unit](finite_roots_repeat.receipt.json) passed in
0.125 s wall/8,048 KB peak, and the
[constructed positive/altered-target control](two_arm_fixed_repeat.receipt.json)
passed in 14.032 s wall/1,793,144 KB peak. Its positive again replayed
group/S6/signed row; the negative again returned UNSAT. These are
repeatability checks, not new ordinary attempts. Their receipt SHA-256s,
in build/unit/control order, are
`76d232fe4f825bb4980964c0826ed885ed8e3496c66c8d9efec779a6bb108711`,
`fb1e42c1fd54a50194f4cd9560ca67b7e1d79763253a45095fe0c8972af8f21c`,
and `308ac5082f6c6a45e911b4c476e8cc7ad0d274e895fd1db9a3dae3a35a9c27f8`.
[pcc:unverified]

The required whole-suite release Clippy command
[first](clippy.receipt.json) exited 101 on 169 library diagnostics,
including the two changed-module drops. After the amendment it
[again](clippy-repeat.receipt.json) exited 101 on 167 diagnostics, with **no diagnostic
in the changed module**; the library fails before the changed example
is linted. The two complete logs remain under
`.resume/three-leaf-ordinary/` with SHA-256
`15ea7f32120ebf24ba6e8a3e8ca4c972f5cc5d4eae13a61abf4ff85d5bd53e1e`
and `c0ef27bad9803b85e2c69a17871422ca05da2b781a59888a8cf2b44657075b2e`.
This is an existing whole-suite gate failure, not an ECC2K-130 relation
result. [pcc:unverified]
[pcc:unverified]
