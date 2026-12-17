export SOURCE_DATE_EPOCH := 1797292800

.PHONY: check audit proof

audit:
	python3 replay.py
	node capacity.mjs

proof:
	timeout 600 python3 verify_lean.py
	timeout 600 python3 verify_capacity.py

report.pdf: report.md cover.pdf
	pandoc report.md --from gfm --pdf-engine=xelatex -V geometry:margin=18mm -V colorlinks=true -V fontsize=10pt -o $@

cover.pdf: cover.dot
	dot -Tpdf $< -o $@

cover.svg: cover.dot
	dot -Tsvg $< -o $@

check: audit report.pdf cover.svg
	pdfinfo report.pdf
	sha256sum -c SHA256SUMS
