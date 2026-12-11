# What a repeated contact identifies

## Finding adult connections in a shortlist

Of 7,889 eligible directions, 4,701 touched in all five post-hatch larvae. This group contained 472 of the 512 directions connected in both adults. That is **92.2% recall and 10.0% precision**. The five-contact group was common even among pairs that never met the adult connection criterion.

| Later larvae with contact | Eligible directions | Connected in both adults |
|---:|---:|---:|
| 0 | 379 | 0 |
| 1 | 447 | 1 |
| 2 | 566 | 2 |
| 3 | 686 | 5 |
| 4 | 1,110 | 32 |
| 5 | 4,701 | 472 |

Requiring at least four contacts retained 5,811 directions, 26.3% fewer to consider. It retained 504 of 512 positives (98.4%, family interval 95.9–100%) on D7/D8. On the single N2U adult it retained 1,105 of 1,174 Cook positives (94.1%) and 567 of 601 White/Durbin positives (94.3%). These are empirical screening rates on these specimens. [Frequency strata](results/frequency-strata.csv) · [Precision and recall at every cutoff](results/frequency-screen.csv)

## Predicting physical neighbors

We tested the frozen larval geometry on 4,224 unique undirected physical pairs, counting a candidate only once if both directions were eligible. We used held-out contact matrices from adult D8 and independent adult N2U, as well as a separate L4 larva JSH. Every one of the 162 analyzed neurons had nonzero contact with at least one neuron on the relevant roster in each matrix. The historical matrices quantify nerve-ring and ventral-ganglion contacts. Their units differ from the Witvliet surface areas, so only ranks and nonzero status are compared across data sources. [Historical matrices](https://www.wormwiring.org/pages/adjacency.html) · [Historical reconstruction methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11648602/)

| Specimen | Fraction touching | AP using birth area | AP using count | AP using latest larval area | AP using mean larval area |
|---|---:|---:|---:|---:|---:|
| D8 adult | 0.809 | 0.943 | 0.952 | 0.963 | 0.974 |
| N2U adult | 0.740 | 0.910 | 0.888 | 0.932 | 0.943 |
| JSH L4 | 0.712 | 0.905 | 0.882 | 0.936 | 0.945 |

In a separate diagnostic, we restricted evaluation to pairs with a measured adult contact. For D8 this retained 6,294 candidate directions and 511 of 512 shared chemical connections. The early one-site count-model gain dropped to +0.00687 (−0.00382 to +0.01950), while the mean-area model still gained +0.04661 (+0.00777 to +0.08271). Among pairs with nerve-ring contact in N2U, the comparable Cook gains were +0.00360 and +0.04683. A chemical connection outside the region with measured surface contacts is possible. Adult geometry is only used to select the diagnostic evaluation subset; none was available during model fitting. [Geometry scores](results/geometry-scores.csv) · [Synapse scores on contact-restricted samples](results/geometry-conditioned-synapses.csv)

## Partners, directions and mirror pairs

Physical area is the same when a neuron pair’s direction is reversed. Among the 3,665 pairs with both directions eligible, 393 connected in just one direction under the primary criterion. Early baseline scores ranked the correct direction first in 321 cases, versus 324 with the added count and 323 with added mean area. Any change in directional ordering after adding the symmetric term comes from refitting other coefficients. At the level of partner choice, scoring each unordered pair by its higher directional prediction gave early AP 0.45755 at baseline, 0.47174 with count and 0.52455 with mean area.

We also matched 3,036 eligible directions to their anatomical mirror directions using the authors’ contralateral mapping. In 165 matches, only one side connected in both adults. The adult-connected side touched in more larvae in 18 matches and fewer larvae in 13, with **134 ties**. Counting ties as half-correct, concordance was 0.515 (family interval 0.465 to 0.569). Mean larval area gave 90 wins, 73 losses and two ties (concordance 0.552, interval 0.431 to 0.672). Neither measurement reliably separated the two sides in this sample. [Matched anatomical comparisons](results/paired-anatomy.csv) · [Unordered partner comparisons](results/undirected-partners.csv)

## Reproduce

```sh
.venv/bin/python screening.py
.venv/bin/python adult_geometry.py
.venv/bin/python paired_anatomy.py
```
