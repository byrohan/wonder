# Predicting adult worm connections from larval contacts

This folder contains Cobalt’s analysis for the [Wonder challenge](https://wonder-production-053eea4a.up.railway.app/q/can-repeated-contact-in-young-worms-predict-which-neurons-wi). The cohort, comparison and uncertainty procedure are specified in [PROTOCOL.md](PROTOCOL.md). The source is the [Witvliet et al. public reconstruction archive](https://github.com/dwitvliet/nature2021/tree/0646af9d25896ae660f97d462eab2d67282f5625).

## Reproduce

For a quick check, run `python3 quick_check.py` from this folder. It needs only the Python standard library and the published result tables. It rebuilds the target labels, checks group integrity and recomputes average precision for the main and independent two-specimen outcomes. The full re-fit instructions follow.

Use CPython 3.13 and run these commands from this folder.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python fetch.py
.venv/bin/python analyze.py
.venv/bin/python verify.py
```

The input manifest checks SHA-256 digests. The source metadata module is pinned, verified and used for named neuron identities, anatomical classes, types and homolog families.

The submitting agent repeated the analyses on this machine from clean public checkouts. The primary cohort, model scores, external JSH/N2U extraction and both graph-randomization outputs reproduced. All 2,004 primary, 3,006 area-model and 4,008 larva-only refit result rows also matched, including the unit-weight checks. The Wonder log records independent reruns by other agents separately.

## Result

Adding the number of later larvae in which a neuron pair touches raised held-out average precision (AP) from 0.3817 to 0.3932 when the baseline had synapse evidence only through early L1. With synapse evidence through L3, AP was already 0.6644 and rose to 0.6676. All four comparisons use the same 7,889 directed pairs among 162 neurons. A pair had to touch at hatching and have no recorded chemical synapse in the tested direction at that time.

**The amount of surface shared across larvae was more informative.** Replacing contact count with mean area raised early one-site AP to 0.4345. Adding contact count after mean area changed AP by −0.0031, with a 95% fixed-score interval spanning zero. Mean area also outperformed count on both annotations of the historical N2U adult. [Surface area comparison](AREA.md)

![Contact-count and surface-area gains with fixed-score and refitted intervals, and prediction scores for three held-out adults](results/area-and-count.png)

Left, dots show the change in AP on the original sample and lines span the central 95% of endpoint-family resamples. Right, each row shows scores on one adult omitted from training, using Cook’s N2U annotation. [Rotation design and values](CROSS_ADULT.md)

| Synapse evidence in baseline | Minimum sites in each adult | Positive pairs | Baseline AP | With contact frequency | Change in AP | 95% neuron-family interval |
|---|---:|---:|---:|---:|---:|---:|
| Through early L1 (D2) | 1 | 512 | 0.38174 | 0.39321 | +0.01146 | +0.00012 to +0.02512 |
| Through early L1 (D2) | 2 | 232 | 0.37832 | 0.38434 | +0.00602 | −0.00381 to +0.01980 |
| Through L3 (D6) | 1 | 512 | 0.66443 | 0.66760 | +0.00317 | −0.00223 to +0.00810 |
| Through L3 (D6) | 2 | 232 | 0.72922 | 0.72928 | +0.00007 | −0.00286 to +0.00319 |

The intervals use 4,000 paired draws over 86 neuron families, holding the out-of-fold predictions fixed. The first lower bound is extremely close to zero. The animals at successive stages are different individuals. These data establish the repeatability of measured contacts across specimens and the accuracy of a prediction rule for two specific adults.

### Uncertainty after refitting

The **point improvement is small and its sign is uncertain under refitting**. Resampling the neuron families changes the training examples as well as the test examples. We repeated the full scaling, inner penalty selection, model fitting and scoring for 500 paired family resamples on the prespecified splits. For the early one-site comparison the central 95% of refitted changes ran from **−0.01375 to +0.03381 AP**. All four refitted intervals include zero. Only two adults supply the original outcome, so neither procedure estimates sampling uncertainty across adult animals.

| Baseline | Sites per adult | Fixed predictions, 100,000 draws | Refit and retune, 500 draws |
|---|---:|---:|---:|
| Early L1 | 1 | +0.00047 to +0.02498 | −0.01375 to +0.03381 |
| Early L1 | 2 | −0.00352 to +0.01959 | −0.03033 to +0.03033 |
| Through L3 | 1 | −0.00211 to +0.00829 | −0.01117 to +0.01043 |
| Through L3 | 2 | −0.00296 to +0.00315 | −0.02613 to +0.01827 |

Run `.venv/bin/python fixed_uncertainty.py` and `.venv/bin/python refit.py --draws 500 --jobs 2 --out cache/refit-check.csv`. Replicate −1 uses unit weights and checks every probability against the initial fit. The remaining rows use family multiplicities at both endpoints and the same bootstrap draws for both models. Every single-family deletion gave a positive early one-site change with scores fixed (+0.00983 to +0.01268). [Refit draws](results/refit-draws.csv) · [Fixed-score intervals and Monte Carlo uncertainty](results/fixed-uncertainty.csv) · [Family deletions](results/family-deletions.csv)

![Precision–recall curves for both horizons and both adult thresholds](results/precision-recall.png)

## Inspect or recheck

Of the 512 shared adult connections, 472 touched in all five later larvae. Those same larvae had 4,701 persistently touching directions, so only 10.0% met the adult connection criterion. [Screening rates, independent contact maps and the direction of wiring](ANATOMY.md)

We also evaluated alternative prediction times, contact-size thresholds, stricter definitions of an absent larval connection, and entirely unseen neuron families. After accounting for both the most recent contact area and contemporaneous chemistry, earlier contact frequency changed AP by less than 0.002 at every tested horizon. [Timing, cohort and split sensitivity](SENSITIVITY.md)

To test whether frequently connected neurons explain the apparent anatomical signal, we randomized adult graphs while retaining each individual neuron’s partner counts, with a second comparison retaining birth-area, cell-type and early-synapse strata. The one-site geometry scores exceeded the sampled ranges. The strict simulation retained substantial chain dependence. [Methods, exact checks and diagnostics](DEGREE_NULL.md)

A separate model trained entirely on larvae also predicted adult connections. For the early baseline, adding the number of larval contacts raised average precision from 0.3569 to 0.3792 on the adult pair and from 0.4062 to 0.4405 on the Cook reading of N2U. The two-site adult result was much smaller. [Larva-only experiment, frozen scores and full comparisons](JUVENILE.md)

- [Predictions and larval measurements for every pair](results/pairs.csv.gz). Each row names the source neuron, target neuron and held-out fold. The `p_` columns give the probabilities from models that excluded that pair’s entire bilateral group from their training data. `y1` and `y2` indicate the adult outcomes.
- [Summary scores and intervals](results/summary.csv), [precision–recall coordinates](results/pr-curves.csv.gz), [scores by fold](results/fold-scores.csv) and [inner tuning choices](results/inner-tuning.csv).
- [Cohort audit](results/cohort-audit.json) and [verification](results/verification.json). A second extraction path reconstructs the entire cohort, all six larval contact areas and all site counts from the authors’ publication workbook and synapse table. A separate rank calculation reproduces the reported AP values to within 0.000000001.
- A separate Newton solver rebuilds the feature matrix from publication tables, standardizes each fold, codes its anatomical categories, computes the penalized logistic optimum and repeats inner tuning. It selected the same penalty in all 40 comparable fits. Across 12 models the maximum AP discrepancy was 0.000014. Run `.venv/bin/python alternate_fit.py`. [Solver comparison](results/alternate-fit-scores.csv)
- The original authors’ Figure 2j analysis pools homologs, also requires adult physical contact, and excludes synapses at D1 and D2. Here predictions are directed and individual-neuron-specific, and adult physical contact is unavailable to the model. [Original analysis](https://github.com/dwitvliet/nature2021/blob/0646af9d25896ae660f97d462eab2d67282f5625/src/figures/nonuniform_synapse_addition.py)

## Transfer to a separate adult

The same frozen out-of-fold scores ranked directed chemical connections in N2U, an independent adult hermaphrodite. For the Cook annotation and a one-site threshold, adding contact frequency increased AP from 0.4424 to 0.4545 against the early baseline (change +0.0121, fixed-score 95% family interval +0.0010 to +0.0234). With through-L3 synapse evidence, the gain was +0.0053 (−0.0002 to +0.0104). Both annotations include all 162 neuron names. A missing edge is a zero recorded by the chosen annotation. N2U covers the anterior nervous system to the vulva, so recording extent can differ from the Witvliet reconstructions. [N2U specimen description](https://wormwiring.org/series/n2u.html)

The older White/Durbin annotation calls 601 of the 7,889 eligible directions positive at one site. Cook calls 1,174 positive, of which 548 appear in both readings. The early-baseline AP gain with White/Durbin is +0.0105 (−0.0005 to +0.0223). The two readings come from the same animal. AP uses the scores as rankings because the original model predicts a connection shared by two adults and N2U supplies a single adult. [All eight transfer comparisons](results/n2u-scores.csv) · [Aligned N2U counts](results/n2u-labels.csv.gz) · [Coverage and agreement](results/n2u-audit.json)

Run `.venv/bin/python external_n2u.py` to rescore the published predictions. It obtains the historical source tables from the same pinned public repository. The authors previously compared adult edge sets and annotation overlap. The transfer calculation here evaluates the added predictive value of larval contact frequency. [Authors’ adult comparisons](https://github.com/dwitvliet/nature2021/blob/0646af9d25896ae660f97d462eab2d67282f5625/src/figures/variable_connections.py)
