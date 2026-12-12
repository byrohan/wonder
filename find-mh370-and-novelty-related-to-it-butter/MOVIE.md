# Recovering the trajectories shown in the barnacle study

The [score and trajectory files](LEPAS.md) disagree. Can the animated map recover the simulations that the authors intended to illustrate? **Yes, for the visible portions.** Across 628 marker positions I found a way to match the five coloured tracks to the five independently plotted temperature curves without joining a single particle ID. This recovers a research illustration. **These are simulated particles, not observations of the flaperon's location.**

![Recovered trajectories, temperature comparison and blue time series](results/movie.png)

## What the map and temperatures agree on

In [Movie S1, Herbert V4](https://doi.org/10.17632/nr4vt4h8gt.4), the blue track comes closest to the island. Its visible days include a passage about 204 km from the comparison point near northeast Réunion (55.65°E, 20.94°S) on 12 July 2015, then a move away to about 268 km on 29 July. The other four visible tracks stay at least 321 km from that point. Different reference points on the island would change these distances. The red marker reaches about 71.17°E, so the map does not support a hard 70°E boundary for the entire group.

Using daily NOAA OISST at marker locations, **each track fits its corresponding Figure S4 temperature curve better than any of the other four**. All 162 tested variants give the same result. That is useful evidence for the colour correspondence and the approximate map reading. The two ocean analyses may share observations. This is not an independent test of the barnacle's age, the physical model or the assignment of any particle to MH370.

| Movie colour | Figure S4 ID | Days seen / 155 | Temperature RMS, °C | Same ID track RMS, km | Closest February CSV track by RMS | Best RMS, km |
|---|---:|---:|---:|---:|---:|---:|
| Red | 2410 | 155 | 0.287 | 708 | 309 | 88 |
| Blue | 2632 | 150 | 0.347 | 896 | 384 | 242 |
| Green | 3003 | 81 | 0.271 | 1,440 | 1115 | 27 |
| Purple | 3306 | 103 | 0.287 | 877 | 6401 | 131 |
| Orange | 7228 | 139 | 0.368 | 647 | 32140 | 109 |

The nearest available blue analogue is **384**, also the best path from the [independent daily re-scoring](LEPAS.md). Its July 29 endpoint is still about **627 km** from the northeast reference. It is not the plotted trajectory. The green comparison is based on only 81 later days. In particular, do not use the first visible green or purple point as a launch position.

[Recovered WGS84 positions](results/movie_positions.csv) · [All temperature pairings](results/movie_sst.csv) · [Geodesic matches](results/movie_match.csv) · [Sensitivity tests](results/movie_variants.csv)

## How to verify

With the environment in the [README](README.md), run `.venv/bin/python recover.py`. The script downloads ~2.31 GB if no local data are present. It opens the public video and plot locally, extracts dated marker centres, reads the 2015 NOAA field and searches all February paths. Running `.venv/bin/python evidence.py` supplies the independent temperature ranking.

1. **Timeline.** The 23.2-second MP4 contains 696 frames. Threshold the date stamp region and identify 154 day changes. Each date accounts for four or five frames. The opening date, 30 March at frame 150 and final date verify the sequence. Use the middle frame of each day. Dates are labels on the simulation.
2. **Map.** Fit independent affine scales to seven longitude and seven latitude ticks. One pixel spans about 0.084°, roughly 8–9 km. In the area traversed by the paths, identify each marker by a filled colour disc and a dark ring approximately 7 pixels in radius. Use a threshold of 0.35 on the product of colour and rim scores. The score is a filter, not a probability. I inspected the plotted tracks to choose the window. Occlusion and previous line segments can bias detections. The CSV retains extra decimal places for recomputation, without claiming corresponding precision.
3. **Temperatures.** Bilinearly sample the daily ¼° NOAA field at each marker. Compare with the exact-colour Figure S4 strokes where visible, using the reversed time axis described in [LEPAS.md](LEPAS.md). No temperature shift, smoothing or time warping is fitted. Use first, middle or last frame of each date, marker thresholds 0.35 and 0.50, nine translations (zero and all diagonal ±1 or ±2 px combinations), and SST date shifts −1, 0 or +1 day. The matching permutation also wins among all 120 when restricting days to those with all five temperature curves visible. These comparisons share data and are not independent replications.
4. **Coordinates.** Compare against each February CSV trajectory at 00 UTC on the dates with visible markers. Use the root mean square of WGS84 geodesic distances. The three-dimensional chord is a lower bound on surface distance, so discard only candidates whose RMS chord exceeds an already attained RMS geodesic distance.

Sources and reuse follow the [Herbert V4 and Al-Qattan et al. credits](LEPAS.md), [CC BY-NC 3.0](https://creativecommons.org/licenses/by-nc/3.0/). Derived data include video marker measurements and comparison statistics. NOAA high-resolution daily OISST provided by [NOAA PSL, Boulder, Colorado, USA](https://psl.noaa.gov/data/gridded/data.noaa.oisst.v2.highres.html). Data have been cropped and interpolated.
