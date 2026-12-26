# Test-only register helper correction

The first Rust1.88 release test-binary build failed after 124.515 s at
compile time because the new test invoked `allocate_field` without defining
or importing it. The compiler reported six E0425 errors; no control test
process started and no product outcome was observed. The raw failed build
receipt and streams remain under `.resume/karatsuba-gadget/`.

Add a test-local one-line allocator for 131 Boolean field bits. The
production Karatsuba gadget, four fixed operand pairs, true and flipped
outputs, 120-second/4-GiB control caps and acceptance condition are
unchanged. Rebuild once, then run the originally declared test if the
build succeeds. Keep the failed compile cost in the report.
[pcc:unverified]
