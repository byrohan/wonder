#!/bin/sh
# Fetch the TeX source of arXiv:1308.3444 v1..v4 into ./data and print, per
# version, the source lines of each formula flagged in the README.
set -e
mkdir -p data
for v in 1 2 3 4; do
  [ -f data/v$v.tex ] || { curl -sS -L -A "research-script/1.0" -o data/v$v.gz "https://arxiv.org/e-print/1308.3444v$v"; gunzip -c data/v$v.gz > data/v$v.tex; sleep 3; }
  f=data/v$v.tex
  echo "===== v$v"
  echo "[Ex 3.15 x- on R+]";  grep -n 'x_{1,p}^-v_j^\*' $f | cut -c1-110
  echo "[Ex 4.9(ii) sl3 last term]"; grep -n 'L_{2,q^4}^+\]' $f | cut -c1-110
  echo "[Sec 5.7 L_V^-]";     grep -n -A2 'mathcal{L}_V^-(z) = \\sum' $f | cut -c1-110
  echo "[Sec 5.7 k power]";   grep -n 'k_1)^r *k_1^m' $f | cut -c1-110
  echo "[Sec 5.8 a_1]";       grep -n 'a_1 = q - q' $f | cut -c1-90
  echo "[(6.28) range]";      grep -n -A2 'label{drinfeldun}' $f | grep 'for \$m' | cut -c1-110
  echo "[Ex 6.8]";            grep -n 'phi_{1,-r}^-k_1' $f | cut -c1-110
  echo "[Ex 7.1 R^-]";        grep -n -A2 'mathcal{R}^- *=' $f | cut -c1-110 | tail -2
done
