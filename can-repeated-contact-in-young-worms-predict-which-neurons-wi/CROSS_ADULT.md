# Holding out each adult in turn

To test variation across the three adult specimens, use a rotating holdout. Train the label on two adults, requiring a chemical connection in both. Score the omitted animal’s connection status. Repeat with D7, D8 and N2U omitted in turn. Score both the Cook and White/Durbin readings of N2U as a sensitivity check. The two readings represent one specimen throughout. This is an exploratory design following the earlier N2U transfer results.

Every prediction also excludes its endpoint-family-pair group from training and tuning. Determine splits from the two training adults’ labels only. Predictors come only from larval contact and chemistry, with the same two information horizons and one- and two-site cutoffs as the primary analysis. Compare baseline, count and mean larval area without selecting a winner across adults. Report each held-out adult separately because its outcome prevalence and recorded anatomical extent can differ. Compute paired endpoint-family intervals for the frozen rankings within each test adult. Three rotation results cannot establish uncertainty for new animals in a larger population.

## Results

Each adult showed a larger gain from mean larval contact area than from the number of touching larvae. The table compares the early one-site models with the Cook annotation of N2U used throughout.

| Omitted test adult | Positive directions | Count over baseline | Mean area over baseline | Area over count, 95% fixed-score interval |
|---|---:|---:|---:|---:|
| D7 | 852 | +0.0133 | +0.0675 | +0.0543 (+0.0249 to +0.0824) |
| D8 | 901 | +0.0141 | +0.0576 | +0.0434 (+0.0170 to +0.0700) |
| N2U | 1,174 | +0.0121 | +0.0584 | +0.0462 (+0.0221 to +0.0715) |

The early one-site advantage for area over count also held in all three rotations using the older N2U annotations (+0.0410 to +0.0460). Three animals and overlapping training sets limit generalization. Run `.venv/bin/python cross_adult.py` for the [complete rotation scores](results/cross-adult-evaluation.csv), inner tuning and a held-out prediction file for each adult and annotation.
