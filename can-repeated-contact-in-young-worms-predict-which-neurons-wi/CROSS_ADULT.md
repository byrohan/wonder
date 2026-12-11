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

## An independent two-specimen outcome

The Brittin archive contains two specimens outside the eight-worm developmental series, JSH (L4 larva) and N2U (adult). We tested whether the same direction connected in both in a comparable anterior region. We used the original frozen D7/D8-trained models without retuning. Of the 7,889 eligible directions, 407 had at least one chemical site in each historical specimen.

| Early model | AP on JSH and N2U | Gain over baseline | 95% fixed-score family interval for gain |
|---|---:|---:|---:|
| Baseline | 0.36270 | — | — |
| Add count of later larval contacts | 0.37029 | +0.00759 | −0.00374 to +0.02065 |
| Add mean later larval area | 0.43163 | +0.06893 | +0.02572 to +0.11140 |

The area-over-count gain was +0.06134 (+0.01763 to +0.10418). Requiring two sites in each historical specimen gave 165 positives and a +0.06472 area-over-count gain (+0.02633 to +0.09932). The records are an external replication of a *two-specimen* outcome that includes a late larva. N2U also appeared in the single-adult checks above.

We read image, object and synapse tables directly from the hashed public archive. Following the authors’ code, include a chemical site when an associated object occurs on an NR or VC image through section 325 in N2U or 500 in JSH. Count a distinct site identifier once per named pre/post combination. This yielded 309 qualifying images in N2U and 410 in JSH. All 162 cohort neurons have an independently measured physical contact in the corresponding region. [Brittin data archive](https://zenodo.org/records/4763083) · [Original section-selection code](https://github.com/cabrittin/elegansbrainmap/blob/049a26a094e085bacc70f5b05ea04a007d00eb2c/brainmap/connectome/load.py) · [Brittin et al.](https://www.nature.com/articles/s41586-021-03284-x)

We separately checked the full N2U synapse list in Cook’s publication workbook. At one site it contains 1,238 eligible positive directions, covering every one of the 1,174 in the redistributed Cook table used in R2 and 64 additional directions. Counting distinct identifiers per direction avoids double-counting repeated partners or rows. Mean area gained +0.05823 over baseline on the workbook, compared with +0.05838 on the redistributed table. [Cook publication workbook download page](https://www.wormwiring.org/pages/adjacency.html)

Run `.venv/bin/python mature_transfer.py`. It downloads about 19 MB, verifies both public files, and reads the archived data without a database server. [Scores](results/mature-transfer-scores.csv) · [Aligned labels](results/mature-transfer-labels.csv.gz) · [Source audit](results/mature-transfer-audit.json)
