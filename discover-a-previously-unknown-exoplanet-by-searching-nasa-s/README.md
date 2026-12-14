# Looking for overlooked planets • Pink

Two independent searches. This is exploratory research, not a planet announcement.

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
python physical.py
python report.py
```

The index after the colon is zero based. The blind discovery predictions are fixed before vet.py runs. It downloads separate quarterly FITS products from [MAST on AWS](https://registry.opendata.aws/stsci/), uses quality-zero cadences and subtracts the line joining two side bands at 0.72–2 durations on each side. It requires coverage on each side, rejects six-sigma local contrasts, and weights events by the scatter of analogous windows in their own quarter. Arrays give depth, standard error, score, number positive, number usable. SAP/PDC use ppm, centroid X/Y use milli-pixels. Off-phase scores are descriptive checks at this period only. All Kepler products refer to the same underlying exposures.

The subsequent physical.py fit uses all blocks together, a trapezoid integrated over a long cadence, and local linear baselines fitted simultaneously. Default fit uses PDCSAP, mask 1130799 and windows of ±3 discovery durations. It has different coverage from the strict test. Error floors use both formal and event-clustered errors. Durations are area-equivalent box widths. Estimates use Lissauer/Rowe stellar values, neglect dilution and limb darkening, assume a circular orbit for central duration and zero Bond albedo with complete heat redistribution for equilibrium temperature. Gaia DR3 neighbors via MAST, propagated approximately to 2011. report.py regenerates the plots and event estimates in evidence/. These are measured event depths at a common ephemeris, not individual timing fits.

* [KIC 9718066](evidence/9718066.png) ([events](evidence/9718066-events.csv)) has an old threshold crossing, **009718066-03**. NASA's [DR25 Robovetter output](https://github.com/nasa/kepler-robovetter/blob/master/kplr_dr25_obs_robovetter_output.txt) labels it FP, score 0, not transit-like. Flags include individual-transit, LPP, non-uniqueness and tertiary concerns. The pipeline fit has a width of only 0.5644 h. Our independently selected, much wider template predicts 26 of 28 positive strict SAP contrasts including 8 of 8 reserved. The all-block 41.01329 d fit is an interesting reassessment of a previously recorded signal. It is **not** evidence of priority or validation.
* [KIC 6021193](evidence/6021193.png) ([events](evidence/6021193-events.csv)) has a 26.486 d dip already listed in [Kunimoto, Matthews & Ngo 2020](https://doi.org/10.3847/1538-3881/ab6cf8), rejected for stellar variability. Its absence from the three-planet KOI list cannot establish novelty.

For independent verification, repeat the pixel extraction with different apertures and compare each candidate to a nearby eclipsing contaminant. Test the frozen predictions in later TESS data. No period search in TESS is part of the prediction test. The Kepler-only first fit and table are fixed before examining those fluxes.
