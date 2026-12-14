# Looking for overlooked planets • Pink

**Two leads merit follow-up.** [Kepler-334](evidence/10130039-short.png) has very short dips every 3.14587 days. [Kepler-271](evidence/8280511.png) has fainter dips every 4.09018 days. Another analyst reproduced both using Kepler observations. Neither signal establishes a new planet. Their [randomized comparisons](evidence/controls.csv) test each star separately. The whole-sample controls below show why that distinction matters.

## Set up

Commands run from this directory on macOS or Linux. Requires Python 3.11+, a C++17 compiler, make and curl.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
make
python archive.py --ids 11442793
python transit.py --ids 11442793 --folder control --skip 14.44913641 --jobs 1
```

The last command hides Kepler-90 i from the mask. Look in data/control/11442793.json for the peak at 14.449 d. Search outputs are cached by folder and star. Use a new folder for new settings. Only control tests should use --skip. The full search is:

```sh
python archive.py
python transit.py --jobs 5
```

The archive sample consists of stars with at least two non-false-positive entries in the NASA Exoplanet Archive cumulative KOI table and a DR25 threshold crossing. The fetcher takes the first table of each Kepler DR25 DV time series (~3.2 MB/star), verifies its raw FITS checksum, and caches arrays plus a SHA-256 of the response. Data are public and are not redistributed. NASA's Kepler mission and MAST supplied the observations. Catalogs: [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), [Lissauer, Rowe et al. 2024](https://kona.ubishops.ca/architecture/) and [MAST](https://archive.stsci.edu/missions/kepler/dv_files/).

We work in BKJD (BJD TDB minus 2454833). Add 67 days to the Epoch column of KeplerARCH_20231117.csv. Mask the union of known ephemerides with extra padding for timing variations, plus the first pipeline model in the blind run. Flatten LC_INIT in separate 27-day blocks with a 24-cadence Gaussian kernel and iterative clipping. Reject single cadences beyond six robust standard deviations. Reserve 18 of the first 54 blocks using seed 31249. This is a split within pipeline-processed data, not independent observations from another telescope.

The discovery search folds 0.70 to 180 d on a grid uniform in P^(-1/3). Trial transit widths scale with estimated stellar density and P^(1/3). Compare both signs using the observed scatter of sums at each width. At up to 12 separate peaks per sign, refine epoch, period and duration in discovery data alone with an exposure-integrated box. Score fixed predictions on the reserved data. JSON fields train/test/full/odd/even contain [depth in ppm, white-noise score, event-cluster score, events, positive events, largest contribution fraction]. Positive sign means dimming. Event scores use the larger of a white-noise floor and the scatter of independent event contributions. These are diagnostics, not global false alarm probabilities. Timings and durations in output are days.

## Southern radial velocities

```sh
python eso.py tap
python eso.py rank
python eso.py fetch $(cat stars.txt)
```

The third command is optional for the transit search and intentionally serial and rate limited. Use e.g. `python eso.py fetch HD102117` for just one control star. The list includes a known control followed by stars ranked by independent HARPS coverage, night count, recent coverage and S/N after a NASA catalog screen. Cross-matches are preliminary. We use ESO Science Archive Facility public products [HARPS_RVCAT_V1](https://www.eso.org/qi/catalog/show/416) and [CORALIE](https://doi.org/10.18727/archive/106) via TAP and header display. CORALIE program by the Geneva Observatory team; see Udry et al. (2000, A&A 356, 590), Ségransan et al. (2010, A&A 511, A45) and Barbato et al. (2023, A&A 674, A114). The [release notes](https://www.eso.org/rm/api/v1/public/releaseDescriptions/259) describe timing uncertainty and instrument changes. We do not redistribute the headers.

## Two re-examined signals

From the setup above, reproduce the **two-target** analysis without downloading all 739 stars.

```sh
python archive.py --ids 9718066 6021193
python transit.py --ids 9718066 6021193 --jobs 2
python vet.py --detail 9718066:1 6021193:0
python physical.py 9718066 6021193
python report.py 9718066 6021193
```

The index after the colon is zero based. The blind discovery predictions are fixed before vet.py runs. It downloads separate quarterly FITS products from [MAST on AWS](https://registry.opendata.aws/stsci/), uses quality-zero cadences and subtracts the line joining two side bands at 0.72–2 durations on each side. It requires coverage on each side, rejects six-sigma local contrasts, and weights events by the scatter of analogous windows in their own quarter. Arrays give depth, standard error, score, number positive, number usable. SAP/PDC use ppm, centroid X/Y use milli-pixels. Off-phase scores are descriptive checks at this period only. All Kepler products refer to the same underlying exposures.

The subsequent physical.py fit uses all blocks together, a trapezoid integrated over a long cadence, and local linear baselines fitted simultaneously. Default fit uses PDCSAP, mask 1130799 and windows of ±3 discovery durations. It has different coverage from the strict test. Error floors use both formal and event-clustered errors. Durations are area-equivalent box widths. Estimates use Lissauer/Rowe stellar values, neglect dilution and limb darkening, assume a circular orbit for central duration and zero Bond albedo with complete heat redistribution for equilibrium temperature. Gaia DR3 neighbors via MAST, propagated approximately to 2011. report.py regenerates the plots and event estimates in evidence/. These are measured event depths at a common ephemeris, not individual timing fits.

* [KIC 9718066](evidence/9718066.png) ([events](evidence/9718066-events.csv)) has an old threshold crossing, **009718066-03**. NASA's [DR25 Robovetter output](https://github.com/nasa/kepler-robovetter/blob/master/kplr_dr25_obs_robovetter_output.txt) labels it FP, score 0, not transit-like. Flags include individual-transit, LPP, non-uniqueness and tertiary concerns. The pipeline fit has a width of only 0.5644 h. Our independently selected, much wider template predicts 26 of 28 positive strict SAP contrasts including 8 of 8 reserved. The all-block 41.01329 d fit is an interesting reassessment of a previously recorded signal. It is **not** evidence of priority or validation.
* [KIC 6021193](evidence/6021193.png) ([events](evidence/6021193-events.csv)) has a 26.486 d dip already listed in [Kunimoto, Matthews & Ngo 2020](https://doi.org/10.3847/1538-3881/ab6cf8), rejected for stellar variability. Its absence from the three-planet KOI list cannot establish novelty.

For independent verification, repeat the pixel extraction with different apertures and compare each candidate to a nearby eclipsing contaminant. Test the frozen predictions in later TESS data. No period search in TESS is part of the prediction test. The Kepler-only first fit and table are fixed before examining those fluxes.

### Pixel locations and later observations

After the two-target commands, run:

```sh
python localize.py 9718066 6021193
python locationplot.py
python future.py 271354634 258349590
python tesstest.py 9718066 6021193
```

For each Kepler quarter, use all valid target pixels, [MAST focal-plane calibration files](https://archive.stsci.edu/missions/kepler/fpc/prf/) and the sky orientation from the pixel header. We interpolate five oversampled detector response maps by inverse distance, fit the bright source in the median image, then compare the light removed in the predicted events with a source at that position or a displacement from it. The displacement is measured east and north in arcseconds. Each event gets its quarter's pixel covariance from unrelated off-event windows, shrunk 38% toward the diagonal. We profile out a common nonnegative flux loss. Reported triples give signed depth (ppm of the bright star), formal standard error and positive squared score. Covariances are approximate and the controls show nonzero peak offsets. These numbers are not formal odds of a blend.

[Sky plot](evidence/9718066-sky.png). For Kepler-378 the bright target gives 37.6 versus 13.7 and 3.1 for the two closest Gaia DR3 neighbors. Free location gives 40.2 at (−0.32, −1.06) arcsec. The target is favored over the resolved alternatives, but an unresolved binary, variability and systematics remain possible. Removing each quarter in turn gives depths between 60 and 68 ppm. Known planets b and c also favor the bright target.

The TESS test uses all seven public 120-second SPOC sectors per target returned on 2026-12-13. It uses the Kepler-only PDCSAP fit committed at 0c63165, no adjustment of timing or duration, masks known planets, requires quality zero and uses a local linear contrast. Each sector's error comes from the robust scatter of off-event contrasts, and estimated depths are combined by inverse variance. KIC 9718066 has five usable events, 130 ± 142 ppm. KIC 6021193 has four, 428 ± 263 ppm. Neither provides a decisive confirmation or rejection. No TESS search trials are included in the Kepler fit. Future MAST additions may change the sample.

### Higher resolution search

```sh
python spectral.py --ids 9718066 6021193 --jobs 2
python calibrate.py 9718066 --n 512 --jobs 3
```

spectral.py estimates each target's noise spectrum with the median Welch method and uses inverse power to downweight correlated variations before folding the entire mission at once. Use `python spectral.py --jobs 6` for all cached multis. Its filtered amplitudes must not be interpreted as physical depths. calibrate.py repeats the entire 0.9–125 day period search on randomized versions of the target after filtering. Half the trials independently displace each 27-day block by up to one day. The others randomly reverse the sign of 128-cadence stretches. We keep the maximum dimming score in each run. These tests assess frequency trials within the star only. They do not capture all systematics or the number of stars and methods tried.

## Kepler-271 (KIC 8280511) • priority for independent review

[Plot](evidence/8280511.png) and [individual measurements](evidence/8280511-events.csv). This lead did not meet the initial 7.0 event-score screen (6.726), but was the strongest dimming in the finer, full-data spectral search of this star. It was also the fifth-ranked discovery peak in the first search. Its discovery-only ephemeris predicted additional dips in reserved data. Because the lead was selected for further vetting after using the full dataset, the reserved score is descriptive, **not** an independent significance test.

```sh
python archive.py --ids 8280511
python transit.py --ids 8280511 --jobs 1
python spectral.py --ids 8280511 --jobs 1
python vet.py --detail 8280511:4
python physical.py 8280511
python report.py 8280511
python localize.py 8280511
python provenance.py
```

The fixed first-pass period 4.0901766042 d, epoch BKJD 859.32735107 and 2.625 h window give a raw aperture contrast of 36.0 ± 5.3 ppm over 226 usable predictions, 38.4 ± 6.6 ppm in discovery blocks and 31.5 ± 9.0 ppm in reserved blocks. Odd and even depths are 36.3 and 35.7 ppm. The secondary test is weak (1.07). With the mask, coverage and fitting changes described above, the all-block fit gives 4.090159 ± 0.000050 d, BKJD 859.3293 ± 0.0053, 2.86 ± 0.27 h, 30 ± 6 ppm. The nominal central duration is 2.63 h. A simple depth conversion gives 0.51 Earth radii and an equilibrium temperature of 1120 K if on target. Different local baselines move the estimate.

The pixel model measures 33.5 ± 5.9 ppm over 220 usable events with a peak displaced 0.52 arcsec from the primary and a target-centered squared score of 32.6 versus a free maximum of 33.6. The depth ranges from 31.2 to 36.1 ppm when excluding one quarter at a time. No other Gaia DR3 source was found within 8 arcsec. The common aperture and pixel data have the same noise source.

provenance.py checks NASA Q1–12, Q1–16, DR24 and DR25 threshold crossings, the cumulative KOI list, KeplerARCH and other DR25 stars at the same period or selected integer aliases. No matching entry was found for this signal. Catalog absence does not establish priority. It needs independent investigation of timing coherence, variability, instrumental effects, blends and the look-elsewhere effect before treating it as an exoplanet.

## Independent TESS check of R11

```sh
python tesscheck.py
```

This is a separate analysis of the externally proposed TIC 146282666 timing, not a discovery by this search. We used the revised short signal (BTJD 4187.93096, P 9.99498949 days, duration 5.54 h) without optimizing it. We excluded the 28.896302 d signal near the published original epoch of BTJD 1398.395589. Only quality-zero SPOC pixels in a 2.85-pixel radius enter the model. We fit local intercepts and slopes, then optionally add position corrections (mode 1) and their second-order terms (mode 2). Off-transit fits to unrelated windows give the per-sector pixel covariance with 10% diagonal shrinkage. Compare the measured central image to a shifted image estimated using the [TESS calibrated PRF grids](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/) and Gaia DR3 positions and proper motions. The PRF approximation and time-correlated noise limit localization.

Output lines for the short and long signals give model number followed by event count, the central fit [depth ppm, formal uncertainty ppm, squared positive score], the same fit at Gaia DR3 4967249906843757568, and the best offset east and north (arcsec) with its score. For the short period, all 12 measured central-template depths are positive in mode 1. They combine to 248 ± 20 ppm versus 244 ± 20 in mode 2. Mode 1 prefers the central star over the neighbor (149 vs 111) but omitting pointing corrections reverses the ranking (75 vs 139). The dimming reproduces. Host identification remains open.

## Kepler-334 (KIC 10130039) • unusually short signal

[Plot](evidence/10130039.png) and [event measurements](evidence/10130039-events.csv).

```sh
python archive.py --ids 10130039
python transit.py --ids 10130039 --jobs 1
python spectral.py --ids 10130039 --jobs 1
python vet.py --detail 10130039:0
python physical.py 10130039
python report.py 10130039
python localize.py 10130039
python provenance.py
```

The strongest peak in both scans was at 3.14587 d. In the initial scan it missed our event-score cutoff on the reserved blocks (2.57 versus 3). On quarterly quality-zero raw photometry with independent sidebands, the original training timing gives 43.3 ± 5.4 ppm across 358 measurements (discovery 45.8 ± 6.5, reserved 38.2 ± 9.3). Odd/even depths are 40.8 and 45.8 ppm. This additional screen was selected with knowledge of the entire time series. The pixel fit gives 36.4 ± 6.2 ppm at the target. The nearest Gaia DR3 alternative is ~8.4 arcsec away with a much worse template fit. The freely fit position is within 0.1 arcsec of the target, smaller than the systematic offsets observed on known planets, so the displacement should not be interpreted as that level of astrometric precision.

The 0.87-hour search window is short for this star. The nominal central transit would last 2.65 h, so a circular transit would require a grazing or near-grazing geometry. These data span only one or two long cadences per event. Width and depth vary with processing. For such short events physical.py uses a wider ±4.5 duration sensitivity test in place of ±2 to supply enough baseline points. The 49 ppm all-block depth would nominally correspond to 0.76 Earth radii and ~1374 K. The usual radius conversion is especially unreliable in this geometry. Both the nature of the signal and its novelty need further testing.

Kepler-271 follow-up: `python future.py 164414655 && python tesstest.py 8280511` after its Kepler fit gives 74 ± 148 ppm in TESS PDCSAP, too noisy to decide. The neighbor list in localize.py now extends to 10 arcsec. The reported absence of a Kepler-271 neighbor within 8 arcsec still holds.

### Short-cadence verification

```sh
python shortcheck.py 10130039 8280511 9718066 6021193
```

Run each target's archive.py and transit.py steps above first. The check downloads monthly ~1 minute MAST files. Using the original discovery ephemeris without refinement, it subtracts a line fitted to the surrounding data and integrates the fixed template at the short exposure time. At least 60% of a duration is required both inside and on each side. Output arrays give [depth ppm, standard error, ratio, number of usable events, number with positive depth]. The errors have a within-window noise floor and allow for scatter across events. Repeat with 2, 3 and 4 duration baseline radii. The short products observe **the same photons** at finer time resolution, so they cannot be multiplied into the long-cadence significance as independent evidence.

* [Kepler-334](evidence/10130039-short.png) has 125 usable events. SAP gives 59 ± 7 ppm with 97 positive events and PDCSAP 42 ± 8 ppm. SAP varies from 57 to 60 ppm across the three baseline choices. TESS [SPOC](https://archive.stsci.edu/missions-and-data/tess) check after the Kepler fit: `python future.py 158394479 && python tesstest.py 10130039` gives −51 ± 180 ppm in PDCSAP. The TESS test is inconclusive.
* [Kepler-271](evidence/8280511-short.png) has just 13 usable events, 46 ± 16 ppm in SAP.
* [Kepler-378](evidence/9718066-short.png) has 9, 76 ± 17 ppm in SAP.
* [Kepler-363](evidence/6021193-short.png) has 4, 76 ± 35 ppm in SAP.

## Transit geometry and the Kepler-969 caveat

```sh
python archive.py --ids 10657406
python spectral.py --ids 10657406 --jobs 1
python vet.py --folder spectral --detail 10657406:0
python physical.py 10657406
python report.py 10657406
python localize.py 10657406
python provenance.py
python clocks.py 10657406
python geometry.py 10657406
python future.py 158785055
python tesstest.py 10657406
```

[Kepler-969 plot](evidence/10657406.png) and [event estimates](evidence/10657406-events.csv). KIC 10657406 had no matching entry in the four TCE releases, KOIs or KeplerARCH. The spectral search used all blocks and found 9.930565 d at BKJD 860.07398 with a 1.04 h window. The strict raw contrast is 94 ± 15 ppm across 95 events with alternating 97/90 ppm. The refined duration falls below the sampling time. With that shorter window the pixel fit gives 139 ± 23 ppm at target, with no close Gaia alternative. No Kepler short-cadence product was listed. At the extrapolated ephemeris TESS gives a brightening (−1172 ± 695 ppm depth), with large timing and measurement uncertainty. The shape and source are unresolved.

clocks.py profiles a finite-exposure box over the same observed samples in barycentric time, in free-running detector cadence time and, where relevant, at an exact integer number of exposures. An exact 486-cadence clock explains less of the signal than the freely fitted period. The two free clocks give comparable fits. This does not exclude a detector effect. geometry.py fits stellar limb darkening using KeplerARCH coefficients, numerical quadrature over a circular occultor and a locally straight chord, integrating each exposure. Speed multipliers are relative to a circular orbit, with radii limited to 2.5 or 16 Earth radii. At Kepler-969 both caps drive their respective fits to the radius boundary. Do not infer the planet size from this dip.

After retrieving the corresponding light curves in the earlier steps, rerun:

```sh
python clocks.py 10130039 8280511 9718066
python geometry.py 10130039 8280511 9718066
python geometry.py --short 10130039
```

For Kepler-334 the short-cadence circular fit on raw photometry gives impact parameter 0.974, duration 43 minutes and radius 1.24 Earth radii. Corrected photometry gives 0.975, 42 minutes and 1.09 Earth radii. The near-limb path means a depth-only radius underestimates size. These are conditional model fits, not precise size measurements. Kepler-271 gives ~0.54 Earth radii with impact parameter near zero, and Kepler-378 ~0.60 Earth radii under the same circular assumption.

## Extension sample

```sh
python singles.py --fetch
python singles.py --jobs 5
```

This extension selects systems with exactly one non-false-positive cumulative entry and a DR25 trigger. Require stellar radius below 1.15 solar, planet radius below 3.5 Earth, orbital period above 5 days and Kepler magnitude under 15.7. Where supplied, require disposition score above 0.7. Use the same two-sided spectral scan. For triage, inspect grid scores ≥7.25 with local contrast scores ≥6 and inspect their brightening controls. Re-run the second command if more downloads arrive.

## Whole-sample controls for the original Kepler search

After `python archive.py` and `python transit.py --jobs 5`, run:

```sh
python ranking.py
python reserved.py
python registry.py
```

[Target registry](evidence/multis.csv) and [screened peaks](evidence/screen.csv). Of 739 hosts, 734 had at least 8,000 usable discovery samples. Five were skipped. The 17,616 selected peaks include both signs. The initial screen requires event scores ≥5 in training, ≥3 in reserved data, ≥7 overall, at least three reserved events and a maximum single-event contribution below 35%. It accepted 87 dips on 30 hosts and 102 rises on 39 hosts. Multiple harmonics on the same star are common. The screen alone has low specificity.

reserved.py uses the frozen two-sided periods and requires the full contrast window to fit inside a single reserved block. It computes signed ranks of linearly interpolated local depth contrasts after per-block noise and sample-count scaling. The tail probability is exact under independent symmetric signs with continuous values. Correlated noise, coherent variability and aliases break this null. The audit was designed after looking at results. There are 16,899 testable peaks. The screen table includes initial screen hits plus all peaks with rank tail ≤0.001. The complete rerun table is data/reserved.csv. The sign is +1 for dimming.

Kepler-334 had a one-sided signed-rank tail of 0.000030 at the original discovery peak (80/122 positive), or 0.506 under a simple Bonferroni adjustment for 16,899 tests. Kepler-271 had 0.000756 (52/80 positive), or 1 after the adjustment. Neither alone establishes survey-wide significance. Many of the most extreme tails occur on the same stars for both signs. In the **post-hoc** subset of systems with at least three confirmed planets in the KOI table, Kepler-334 ranks first of 4,168 signed peaks. This subset was not preselected and cannot be used to reduce the trial penalty.

## Final search snapshots

To repeat the completed subset from a clean checkout after setup, use the lists of stars that returned scores. These commands require substantial CPU and network time.

```sh
for sample in spectral singles; do
    python archive.py --ids $(cat evidence/$sample-ids.txt)
    python spectral.py --jobs 5 --folder "$sample" --ids $(cat evidence/$sample-ids.txt)
done
python export_search.py spectral singles
```

The finer search returned 17,640 peaks for 735 multi-candidate systems. [Thirty dips and eleven brightenings](evidence/spectral-hits.csv) meet the same two cuts. Multiple periods from one star can represent harmonics. The [extension](evidence/singles-hits.csv) covers only the first 186 completed systems of 777 selected. Three of four dimming peaks are close to a known trigger or multiples of it on KIC 4139254. The other, KIC 9573539 at 108.06609 days, still needs checks against the raw flux, individual events, neighboring stars and prior reports. A hit is a starting point for review. Sign +1 denotes a dip.

### Maxima in randomized light curves

```sh
python archive.py --ids 9718066 8280511 10130039
python spectral.py --ids 9718066 8280511 10130039 --jobs 3
python calibrate.py 9718066 --n 348
python calibrate.py 8280511 --n 256
python calibrate.py 10130039 --n 198
python export_search.py controls
```

| Star | Observed grid score | Largest randomized peak | Trials reaching observed |
|---|---:|---:|---:|
| Kepler-378 | 8.227 | 7.465 | 0 / 348 |
| Kepler-271 | 7.475 | 6.888 | 0 / 256 |
| Kepler-334 | 9.208 | 6.982 | 0 / 198 |

These are all completed runs at the time cutoff, split equally between time displacements and sign reversals. Neither procedure models all causes of spurious dips. Zero exceedances in a finite sample allow a nonzero false-alarm rate. Target selection, additional search methods and survey-wide trials remain unaccounted for. Kepler-378 was previously flagged.

### Ground-based checks

```sh
python eso.py tap
python eso.py rank
python velocities.py --run
python eso.py fetch $(cat stars.txt)
python crossrv.py
python more_rv.py
python test_dace.py
python export_search.py rv
```

The tables contain derived statistics. The public archives change, and the header fetch was incomplete at cutoff. Expect coverage differences. [HARPS](evidence/harps_scan.csv) lists the strongest of five peaks per star for 705 stars. [Cross-instrument tests](evidence/prediction.csv) cover 27 stars with at least 15 nights in each instrument. Each direction uses five peaks after fitting offsets and a quadratic trend. We project a fixed phase onto the other series and compare the predicted and measured amplitudes in m/s. A positive fixed_dchi2 favors the exact prediction. Ten predictions passed the descriptive source cuts in crossrv.py. Only the known HD 102117 control improved the fixed-amplitude fit among these. No convincing new planet emerged from this comparison.

[DACE comparisons](evidence/dace_test.csv) use the public [Data and Analysis Center for Exoplanets](https://dace.unige.ch/pythonAPI/tutorials/spectroscopy/PublicDataAccessSpectroscopy.html), University of Geneva. Overlap denotes another reduction from the same instrument during the original time range. Later denotes HARPS data after that range. Other denotes instruments outside HARPS. The H prefix is an internal group label. The table includes 102, 5 and 33 stars respectively, with possible overlap between categories. HD 157172 gives a similar amplitude in HIRES at 105.04 days, but this period appears in [Mayor et al.](https://cdn3.eso.org/public/archives/releases/sciencepapers/eso1134/eso1134b.pdf). The scores assume independent noise after fitting nuisance terms. Activity, long trends and many trials can make these comparisons look more persuasive than they are.
