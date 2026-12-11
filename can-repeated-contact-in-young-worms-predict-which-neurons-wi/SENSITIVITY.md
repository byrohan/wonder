# How the prediction changes with timing, cohort and validation design

## How much earlier history remains after the most recent contact?

At each observation time, we gave both models the directed chemical measurements available through that larva. The comparison added the prior contact count to a model that already had the latest contact presence and continuous area. At each of D3, D4, D5 and D6, the absolute change in average precision was below 0.002 for both adult site thresholds. Every paired 95% fixed-score neuron-family interval included zero. At D6 and one site, AP increased from 0.66925 to 0.67097 (+0.00172, interval −0.00249 to +0.00595).

With the count added directly to the contemporary chemistry baseline, one-site effects ranged from −0.00012 (D3) to +0.01022 (D4). These results distinguish the contribution of a recorded contact history from the information supplied by the latest contact measurement. [All contrasts](results/horizon-comparisons.csv) · [Absolute scores](results/horizon-scores.csv)

## Contact size and eligibility

For the early one-site baseline, counting the five post-hatch larvae with contact area greater than 0.1 square micrometres gave a change of +0.03178 AP (fixed-score interval +0.00498 to +0.06004). Counting any measurable contact gave +0.01146. The thresholds of 0.01, 0.05 and 0.1 square micrometres were explored as sensitivity checks. No cutoff was validated as optimal. A nonlinear adjustment for birth contact area alone gave a similar any-contact effect (+0.01229).

Restricting to pairs without a recorded chemical connection in the tested direction in *any* of the six larvae left 6,744 directions. Just 100 connected in both adults at one site and 15 at two sites. The early one-site change was −0.00213, with interval −0.03064 to +0.02157. This subset gives limited precision for testing connections that first appear in the adult records. [Cohort and contact-size comparisons](results/sensitivity.csv)

## Holding out both endpoint families

Twenty repeated bilateral-pair group splits gave early one-site changes between −0.00062 and +0.01575, with median +0.01076 and 19 positive changes. In a more demanding test, we divided all homolog families into five buckets and evaluated all 15 possible unordered bucket pairs. Each test direction had both endpoint families absent from that fit’s training set. Every direction was scored once per partition. Training used only edges whose endpoints were outside both held-out buckets. Across ten such partitions, the median early one-site gain was +0.00880, positive in eight, with range −0.00269 to +0.01912. The gain with chemistry through D6 was positive in ten of ten partitions, median +0.00346. The two-site matched-baseline median was −0.00066. These are split-sensitivity ranges on the same animals. [All partitions](results/generalization.csv)

## Reproduce

Run the following from the project folder after installing the pinned requirements.

```sh
.venv/bin/python horizons.py
.venv/bin/python sensitivity.py
.venv/bin/python generalization.py --pair-seeds 20 --cold-seeds 10 --jobs 2
```
