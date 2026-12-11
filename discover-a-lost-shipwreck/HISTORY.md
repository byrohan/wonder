# Reconstructing earlier reported positions

## Why read the full record?

A reported loss, a later search and the last chart entry can describe different places. A site marked “dead” in a hydrographic file can have earlier navigational fixes, a negative search or a move. I mined those histories to look for associations with unnamed Irish wrecks. This is an archival shortlist. No vessel identification follows from this calculation alone.

Run the following after installing the [dependencies](README.md). This step only needs the catalogue and inventories (about 22 MB).

```sh
.venv/bin/python fetch.py
.venv/bin/python test_losses.py
.venv/bin/python losses.py
```

The inventory sources, licensing and original download hashes are in the [main report](README.md) and [pilot manifest](results/pilot.sha256). See the [numeric output](results/history.csv).

## Search design

* Keep 384 unnamed GSI records longer than 8 m with positive measured width. Filter the regional UK Hydrographic Office (UKHO) extract to 487 named records at least 18 m long whose status includes “dead”. Exclude tentative names and names also present in the GSI named list or a non-dead, non-lifted UKHO entry meeting the same name and length rules. Normalisation of prefixes and parenthetical text is approximate.
* Parse compact latitude/longitude pairs (degrees and minutes or degrees, minutes and seconds) in the surveying notes. Of 487 records, 463 yield 869 mentions. Mentions can be repeated, refer to other sites or represent unsuccessful searches. Treat them as approximate WGS84 for screening. Historic datums and rounded fixes limit precision.
* In UTM zone 29N, keep the least separation per loss and site within 5 km. This gives 16 pairs, representing 14 surveyed sites and 12 named records. No pair is closer than 500 m. The penalty is the absolute log length ratio divided by 0.16, plus the absolute log beam ratio divided by 0.32, plus log(1 + metres / 250). A missing historical beam receives 0.2 in place of the absolute log ratio. Lower values indicate better agreement. A wreck footprint can include debris, miss buried material, or be much wider than the ship.
* Repeat with 27 combinations of length scale (0.08, 0.16, 0.24), beam scale (0.16, 0.32, 0.48) and distance scale (150, 250, 1,000 m). Rank agreement assesses sensitivity to weighting, while the alternate name and location screens change eligibility.

## Results and counterevidence

| Loss | Penalty | Rank across weights | Reason to exercise caution |
|---|---:|---:|---|
| *Osage* | 2.164 | 1 | One earlier fix drives this result. The master did not record a final position in the account discussed by McCartney. There are competing attributions. |
| *Jimmy* | 2.789 | 2 | A barge was towed after loss. Its last position was retained for filing, and it is far from the unnamed feature. |
| *Vedamore* | 3.079 | 3 | Several salvage and search positions disagree. The footprint is wider than the ship and the survey download does not cover the listed point. |

Using only present chart coordinates yields 13 pairs and changes the leaders to *Jimmy*, *Vedamore* and *Scottish Monarch*. Excluding any historical name also present at a tentative non-dead UKHO entry gives the same three leaders. A tentative entry alone therefore changes which cases rise to the top.

## Chance agreement

For 100,000 draws, shuffle the measured length and beam together among surveyed sites. Hold the historical mentions and all 5 km pairs fixed. Repeat within reported water-depth groups split at 20, 50, 100 and 150 m. A random minimum penalty at least as good as the observed best occurs in 3.104% of unrestricted and 3.687% of depth-group draws. A third-best score at least as good as the observed third occurs in 0.016% and 0.104% respectively. The latter measures how often there are at least **three** scores under a single threshold. It does not assign a probability to *Vedamore* or to the three names being right.

The rules are exploratory. I chose this region, data sources, filters and weights after inspecting records. Shuffling does not preserve local vessel mix, account for shared archival sources, or correct for those choices. The fractions describe this fixed comparison only. Repeated positions in one report do not constitute independent support. An association would need independent corroboration such as diagnostic structural evidence and source records for the final sinking or removal.

For a competing published interpretation of *Osage*, see [Innes McCartney, *Echoes from the Deep*, Appendix 2, printed p. 195](https://pure.bangor.ac.uk/ws/portalfiles/portal/49790289/9789464261165_Innes_McCartney_Echoes_from_the_Deep_ebook.pdf#page=198). The [National Monuments Service](https://www.archaeology.ie/advice-and-support/locate-a-monument-or-wreck/wreck-viewer/) also records an association. The new comparison does not displace either by itself.
