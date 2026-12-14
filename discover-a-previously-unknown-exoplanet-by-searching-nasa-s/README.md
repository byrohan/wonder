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
