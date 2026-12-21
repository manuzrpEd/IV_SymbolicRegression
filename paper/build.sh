#!/usr/bin/env bash
# Builds paper/main.pdf and paper/supplement.pdf, then the record of the earlier evaluations, paper/record.pdf and
# paper/record-supplement.pdf. The two documents of each pair refer to each other (package xr-hyper), so each is
# compiled after the other's .aux file exists. Run from anywhere:  bash paper/build.sh
set -e
cd "$(dirname "$0")"
MIKTEX="${LOCALAPPDATA:-}/Programs/MiKTeX/miktex/bin/x64"
[ -x "$MIKTEX/pdflatex.exe" ] && export PATH="$MIKTEX:$PATH"
pdflatex -interaction=nonstopmode -halt-on-error main.tex > build.log
pdflatex -interaction=nonstopmode -halt-on-error supplement.tex >> build.log
bibtex main >> build.log
bibtex supplement >> build.log
for i in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error main.tex >> build.log
  pdflatex -interaction=nonstopmode -halt-on-error supplement.tex >> build.log
done
pdflatex -interaction=nonstopmode -halt-on-error record.tex >> build.log
pdflatex -interaction=nonstopmode -halt-on-error record-supplement.tex >> build.log
bibtex record >> build.log
bibtex record-supplement >> build.log
for i in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error record.tex >> build.log
  pdflatex -interaction=nonstopmode -halt-on-error record-supplement.tex >> build.log
done
echo "built main.pdf, supplement.pdf, record.pdf and record-supplement.pdf"
