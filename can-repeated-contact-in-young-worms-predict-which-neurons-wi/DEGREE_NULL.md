# Could the signal be explained by each neuron’s number of adult partners?

We will compare the observed adult graph with randomized graphs on the same eligible candidate directions. Every graph will have exactly the original in-degree and out-degree for every named neuron. A second null will also preserve the numbers of adult edges in strata formed from quintiles of birth contact area, directed functional-type pair, and the presence of a forward D2 chemical connection. Quintiles are computed using eligible candidate directions without adult outcomes.

The ranking variables are fixed before simulation: birth area, the number of D2–D6 larvae with measured contact, and the mean D2–D6 contact area. These raw rankings use no adult labels for training. For both site thresholds, report the observed average precision against each null’s distribution. Use the shared D7/D8 graph and both readings of N2U. Preserve candidate support, exclude loops and duplicate edges, and retain rejected proposals when measuring time in the chain.

Use multiple seeded chains and report successful swaps, edge overlap with the observed graph, between-chain consistency and autocorrelation. A degree-preserving chain on constrained support may not explore every admissible graph. Summaries describe the sampled reference distribution. They cannot establish a biological mechanism or uncertainty across animals.

## What the simulations showed

For the one-site D7/D8 outcome, the raw touch count scored 0.09916 AP and raw mean area scored 0.19216 AP, against prevalence 0.06490. With only the two sets of neuron degrees held fixed, the median raw-area AP was about 0.069. We then held the birth-area, cell-type and early-synapse strata fixed as well.

| Ranking | Observed AP | Constrained two-edge swaps, central 95% | Constrained row/column trades, central 95% |
|---|---:|---:|---:|
| Birth area | 0.15826 | 0.13987 to 0.15424 | 0.13837 to 0.15258 |
| Later contact count | 0.09916 | 0.08708 to 0.09209 | 0.08631 to 0.09127 |
| Mean later area | 0.19216 | 0.15018 to 0.16902 | 0.14634 to 0.16333 |

No one-site sampled graph in either simulation reached the observed count or mean-area AP. The two-site case was different: observed count AP 0.04638 lay inside the constrained reference range. For that sparse outcome most original edges remained after the constrained randomization. Null distributions describe the rearrangements possible under these specific restrictions.

The two samplers give different constrained medians and show residual chain dependence. The largest split R-hat over constrained metrics was 1.119 for two-edge swaps and 1.071 for the longer trades. An exact tail probability would require stronger mixing evidence. The unconstrained-degree checks had maximum split R-hat about 1.002. We retain the full chain diagnostics and counts of tied scores for interpretation.

### Computation

Both samplers preserve structural zeros, directed in- and out-degrees, and optional joint-stratum totals. The first proposes uniformly selected pairs of occupied edges. The second picks two sources or two targets and redistributes their eligible, differently assigned partners uniformly over valid assignments, including the current assignment. At most ten randomly chosen mobile partners form a block. Candidate blocks are symmetric under the reverse move. At each recorded draw, the sampler explicitly checks the constraints. A four-by-four example with 24 unconstrained or four constrained states also checks sampled AP against exact enumeration.

Run the following with a C++17 compiler on the path. Both commands use four chains of 1,000 samples per condition and compile the local sampler.

The C++ standard-library implementation can change which random proposals a seed generates. Compare the distributions and exact small-graph test when running on a different platform. The published draws allow a direct check of each reported quantile without recompiling.

```sh
.venv/bin/python degree_null.py --kernel swap
.venv/bin/python degree_null.py --kernel trade
```

[Two-edge results](results/degree-null-summary.csv) · [Two-edge mixing diagnostics](results/degree-null-diagnostics.csv) · [Trade results](results/degree-trade-summary.csv) · [Trade mixing diagnostics](results/degree-trade-diagnostics.csv) · [Exact-enumeration check](results/degree-trade-small-graph.json)
