#!/bin/sh
set -eu
mkdir "$1"
for source in preparation.tex report.tex run-*/*.tex; do
    name=$(basename "$source" .tex)
    for pass in 1 2; do
        pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$1" "$source" > "$1/$name-$pass.txt"
    done
    if grep -E 'Overfull|Missing character|undefined references' "$1/$name.log"; then exit 1; fi
    cp "$1/$name.pdf" "${source%.tex}.pdf"
    pdftoppm -scale-to 1100 -png "$1/$name.pdf" "$1/$name"
done
