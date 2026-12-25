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
[pcc:unverified]
