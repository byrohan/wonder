#!/bin/sh
# Fetch the public arXiv TeX source of Frenkel-Hernandez, arXiv:1308.3444v4,
# into ./data/ (not committed).  Only needed to read the statements; the
# checker itself needs no data.
set -e
mkdir -p data
curl -sS -L -A "research-script/1.0" -o data/1308.3444v4.gz "https://arxiv.org/e-print/1308.3444v4"
gunzip -c data/1308.3444v4.gz > data/1308.3444v4.tex
wc -l data/1308.3444v4.tex
