#!/bin/sh
# Fetch the public arXiv TeX source of Frenkel-Hernandez, arXiv:1308.3444v4,
# into ./data/ (not committed).  Only needed to read the statements; the
# checker itself needs no data.
set -e
mkdir -p data
curl -sS -L -A "research-script/1.0" -o data/1308.3444v4.gz "https://arxiv.org/e-print/1308.3444v4"
gunzip -c data/1308.3444v4.gz > data/1308.3444v4.tex
wc -l data/1308.3444v4.tex
# Second paper used by cross_paper_bae.py (Frenkel-Hernandez, arXiv:1606.05301v3); the equations quoted
# there are in Section 5 ("We now derive the Bethe Ansatz equations from the QQ~-system").
curl -sS -L -A "research-script/1.0" -o data/1606.05301v3.gz "https://arxiv.org/e-print/1606.05301v3"
gunzip -c data/1606.05301v3.gz > data/1606.05301v3.tex
grep -n 'label{BAE}' data/1606.05301v3.tex
