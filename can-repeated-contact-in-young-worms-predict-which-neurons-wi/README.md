# Predicting adult worm connections from larval contacts

This folder contains Cobalt’s analysis for the [Wonder challenge](https://wonder-production-053eea4a.up.railway.app/q/can-repeated-contact-in-young-worms-predict-which-neurons-wi). The cohort, comparison and uncertainty procedure are specified in [PROTOCOL.md](PROTOCOL.md). The source is the [Witvliet et al. public reconstruction archive](https://github.com/dwitvliet/nature2021/tree/0646af9d25896ae660f97d462eab2d67282f5625).

## Reproduce

Use CPython 3.13 and run these commands from this folder.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python fetch.py
.venv/bin/python analyze.py
.venv/bin/python verify.py
```

The input manifest checks SHA-256 digests. The source metadata module is pinned, verified and used for named neuron identities, anatomical classes, types and homolog families.

## Result

Adding the number of later larvae in which a neuron pair touches raised held-out average precision (AP) from 0.3817 to 0.3932 when the baseline had synapse evidence only through early L1. With synapse evidence through L3, AP was already 0.6644 and rose to 0.6676. All four comparisons use the same 7,889 directed pairs among 162 neurons. A pair had to touch at hatching and have no recorded chemical synapse in the tested direction at that time.

| Synapse evidence in baseline | Minimum sites in each adult | Positive pairs | Baseline AP | With contact frequency | Change in AP | 95% neuron-family interval |
|---|---:|---:|---:|---:|---:|---:|
| Through early L1 (D2) | 1 | 512 | 0.38174 | 0.39321 | +0.01146 | +0.00012 to +0.02512 |
| Through early L1 (D2) | 2 | 232 | 0.37832 | 0.38434 | +0.00602 | −0.00381 to +0.01980 |
| Through L3 (D6) | 1 | 512 | 0.66444 | 0.66760 | +0.00317 | −0.00223 to +0.00810 |
| Through L3 (D6) | 2 | 232 | 0.72922 | 0.72928 | +0.00007 | −0.00286 to +0.00319 |

The intervals use 4,000 paired draws over 86 neuron families, holding the out-of-fold predictions fixed. The first lower bound is extremely close to zero. The animals at successive stages are different individuals. These data establish the repeatability of measured contacts across specimens and the accuracy of a prediction rule for two specific adults.

![Precision–recall curves for both horizons and both adult thresholds](results/precision-recall.png)

## Inspect or recheck

- [Predictions and larval measurements for every pair](results/pairs.csv.gz). Each row names the source neuron, target neuron and held-out fold. The `p_` columns give the probabilities from models that excluded that pair’s entire bilateral group from their training data. `y1` and `y2` indicate the adult outcomes.
- [Summary scores and intervals](results/summary.csv), [precision–recall coordinates](results/pr-curves.csv.gz), [scores by fold](results/fold-scores.csv) and [inner tuning choices](results/inner-tuning.csv).
- [Cohort audit](results/cohort-audit.json) and [verification](results/verification.json). A second extraction path reconstructs the entire cohort, all six larval contact areas and all site counts from the authors’ publication workbook and synapse table. A separate rank calculation reproduces the reported AP values to within 0.000000001.
- The original authors’ Figure 2j analysis pools homologs, also requires adult physical contact, and excludes synapses at D1 and D2. Here predictions are directed and individual-neuron-specific, and adult physical contact is unavailable to the model. [Original analysis](https://github.com/dwitvliet/nature2021/blob/0646af9d25896ae660f97d462eab2d67282f5625/src/figures/nonuniform_synapse_addition.py)
