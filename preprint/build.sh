#!/bin/sh
set -eu

cd "$(dirname "$0")"

xelatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
xelatex -interaction=nonstopmode -halt-on-error main.tex
xelatex -interaction=nonstopmode -halt-on-error main.tex

echo "Build succeeded: $(pwd)/main.pdf"
