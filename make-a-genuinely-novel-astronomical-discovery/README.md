# A brown-dwarf companion to Alcor, found in Gaia DR4

Work done on 2026-12-10, eight days after Gaia Data Release 4 became public.
Everything here uses free, public data and runs on a laptop.

## Result in one paragraph

Gaia DR4 source **1565090038328509696** is a faint (G = 19.1), extremely red point
source 32.8″ north of **Alcor** (80 UMa, the naked-eye companion of Mizar in the
handle of the Big Dipper). It has the same parallax and the same proper motion as
Alcor, it is detected independently by 2MASS (1999), SDSS (2002), Pan-STARRS1
(2010–2014) and the Legacy Surveys (≈2016–17), and its brightness is that of an
early-L dwarf. At
the age of the Ursa Major group (414 ± 23 Myr) evolutionary models give it a mass
of about 0.057 M☉ (≈ 60 Jupiter masses), below the hydrogen-burning limit. I
call it **Alcor C** here (Alcor B is the known M dwarf at 1″). If it holds up, the
Mizar–Alcor system has seven members, not six.

![Pan-STARRS1 wide view](figures/alcor_c_wide.png)

## What is established, and what is not

| Claim | Status | Evidence |
|---|---|---|
| A real astrophysical source exists at this position | **Confirmed** | Point source in five independent surveys over 20 years: 2MASS J/H/Ks images (1999), SDSS (2002), 23 Pan-STARRS1 detections in i/z/y (2010–2014), Legacy Surveys z (≈2016–17), Gaia (2014–2020). Invisible in g and r. |
| It is at Alcor's distance | **Confirmed** | Gaia DR4 parallax 40.66 ± 0.17 mas; my own fit to the 596 epoch measurements gives 40.61 ± 0.18 mas (bootstrap ± 0.22), and the same value from each half of the mission and from each scan direction. Alcor: 40.59 ± 0.06 mas. |
| It moves with Alcor | **Confirmed** | Gaia DR4: (114.55, −11.61) mas/yr. From non-Gaia data only (2MASS + SDSS + Pan-STARRS1): (115 ± 9, −15 ± 9) mas/yr; zero motion is rejected at 13σ. The 2002 SDSS position lies 0.15″ from the Gaia ephemeris. Alcor (Tycho-2, century baseline): (119.0, −18.3) mas/yr. |
| The pairing is not a chance alignment | **Confirmed (statistically)** | 9 co-moving DR4 sources within 10° (four of them are the system itself) give ≈ 7 × 10⁻⁶ expected interlopers within 33″. |
| It is an early-L dwarf | **Candidate** (photometric) | M_G = 17.15, M_J = 11.99, M_H = 11.25 correspond to L1–L2 on the UltracoolSheet sequence. Gaia's own classifier calls it `STAR_ULTRACOOL` with T_eff = 2011 ± 87 K. No spectrum exists. |
| It is a brown dwarf of ≈ 60 M_Jup | **Candidate** (model-dependent) | BHAC15 models at 414 Myr give 0.055–0.058 M☉ from T_eff, M_J, M_H and M_G. For any age between 300 and 625 Myr the range is 0.049–0.067 M☉. A 0.072 M☉ star at this age would be 1.6 mag brighter in G and 0.9 mag brighter in J. The object reaches the stellar boundary only if the system is about 1 Gyr old, more than twice the adopted age. |
| It is gravitationally bound to Alcor | **Candidate** | Tangential velocity relative to Alcor is 0.8–1.4 km/s (depending on which long-baseline proper motion of Alcor is used), below the 2.1 km/s escape velocity at the projected 807 au. There is no radial velocity, and Alcor's barycentric motion is uncertain by a few mas/yr because of Alcor B. |
| It has not been reported before | **Supported by every check I could run** | Absent from every VizieR catalogue except raw survey detection lists, from SIMBAD, the Washington Double Star Catalog, the UltracoolSheet and arXiv; and it is the only uncatalogued L-type companion in a census of all bright stars. See "Novelty". |

## The object

| Quantity | Value | Source |
|---|---|---|
| Gaia DR4 source_id | 1565090038328509696 | |
| Position (ICRS, epoch 2017.5) | 13h25m13.90s +54°59′49.0″ (201.307924, +54.996947) | Gaia DR4 |
| Separation from Alcor A | 32.83″ at PA ≈ 2° (due north), 807 au projected | Gaia DR4 |
| Parallax | 40.664 ± 0.168 mas (24.59 pc) | Gaia DR4 |
| Proper motion | (114.55 ± 0.10, −11.61 ± 0.10) mas/yr | Gaia DR4 |
| RUWE, visibility periods | 1.07, 43 | Gaia DR4 |
| G, BP, RP | 19.105, 20.39 (S/N 5), 17.36 (contaminated by Alcor) | Gaia DR4 |
| J, H | 13.94 ± 0.15, 13.20 ± 0.15 | this work, 2MASS images |
| Ks | ≈ 12.4, unreliable (± 0.7) | this work |
| i, z, y (AB) | 17.67, 16.63, 15.37, scatter 0.2–0.3 mag | Pan-STARRS1 DR2 detections |
| M_G, M_J, M_H | 17.15, 11.99, 11.25 | |
| Photometric spectral type | L1–L2 | this work |
| T_eff | 2011 ± 87 K | Gaia DR4 `ap_xp.teff_espucd` |
| Mass at 414 ± 23 Myr | 0.057 M☉ ≈ 60 M_Jup (0.049–0.067 M☉ for 300–625 Myr) | BHAC15 |
| Ursa Major group membership | 99.98 % | BANYAN Σ, in Gaia DR4 `gbms` |
| Variability | none: G scatter 0.019 mag over 72 transits, equal to the errors | Gaia DR4 epoch photometry |

Earlier Gaia releases list the same source without a distance: DR2 and DR3 give
it a position only (two-parameter solution, 8 visibility periods in DR3). DR4 is
the first release in which its parallax and motion can be compared with Alcor's.

### Why earlier surveys missed it

It is 15 magnitudes fainter than Alcor in G and sits on the bright streak that
Alcor leaves in survey images, so it is absent from the 2MASS Point Source
Catalog and its WISE measurements are swamped by Alcor's halo (the AllWISE entry
4″ away has W1 = 10.2, two magnitudes brighter than an L dwarf at this distance
could be, and is flagged as an artefact). The 2009–2010 adaptive-optics observations
that found Alcor B were narrow-field images centred on Alcor.

![Archival detections](figures/alcor_c_archival_zoom.png)
![2MASS 1999](figures/alcor_c_2mass.png)
![Colour–magnitude diagram](figures/alcor_c_cmd.png)
![Mass from cooling tracks](figures/alcor_c_mass.png)

## Novelty

The claim is narrow: **this object has not previously been identified as a
companion of Alcor, or as an ultracool dwarf at all.** The checks below were run
on 2026-12-10/11 and are scripted in `src/novelty_checks.py`
(results: `out/alcor_c_novelty_checks.json`).

- **VizieR, all catalogues** (CfA mirror, 6″ cone): the only tables with an entry
  are raw survey detection lists: Gaia DR3 (position only), Pan-STARRS1, SDSS
  DR16, AllWISE (the artefact), the TESS Input Catalog and a Legacy Surveys
  photo-z list. No catalogue of nearby stars, proper-motion stars, ultracool
  dwarfs, brown dwarfs or binaries contains it.
- **SIMBAD** (Harvard mirror): nothing within 20″; within 60″ only Alcor itself.
- **Washington Double Star Catalog** (entries through 2026): the Mizar–Alcor
  system (WDS 13239+5456) has 11 entries; none is a companion of Alcor between
  25″ and 45″.
- **UltracoolSheet** v2.1.0 (3,890 objects, including the 25 pc volume-limited
  sample): nearest entry is 1.8° away.
- **arXiv API**: the only papers on companions of Alcor are the two 2010 papers
  on Alcor B.
- **Gaia DR4 collaboration papers** (arXiv:2612.03434, 2612.03619, 2612.03650,
  2612.06171, 2612.06191): none mentions Alcor, Mizar or this source.

### A census that puts the claim in context

`src/bright_star_ucd_companions.py` repeats the search for every star brighter
than G = 7 within 125 pc (6,311 stars). Gaia DR4 lists 35 ultracool companions
(M_G > 14) for them; nine are in the L-dwarf range (M_G > 16.5):

| Primary | G (primary) | Sep. | M_G | Already catalogued as |
|---|---|---|---|---|
| **Alcor (g UMa)** | 3.97 | 32.8″ | 17.15 | **nothing** |
| HD 97334 | 6.28 | 89.9″ | 18.09 | HD 97334B = Gl 417BC (L4.5+L6) |
| HD 4295 | 6.31 | 24.9″ | 17.58 | SIMBAD entry (Gaia DR3 high-proper-motion star) |
| HD 2475 | 6.31 | 14.9″ | 17.35 | HD 2475C |
| β Cir | 4.06 | 217.6″ | 17.12 | β Cir B (L1) |
| HD 164507 | 6.13 | 25.0″ | 16.76 | HD 164507B |
| HD 107692 | 6.57 | 17.8″ | 16.73 | 2MASS J12224410−3910236 |
| HD 89744 | 5.63 | 63.1″ | 16.60 | HD 89744B (L0.5) |
| HD 221356 | 6.38 | 12.5″ | 16.55 | HD 221356D (L1) |

The same pipeline that flags the Alcor companion as unknown correctly recovers
the other eight as known objects. The Alcor companion is also the only one of the
nine whose parallax is new in DR4, which is why DR3-based companion searches
could not have found it, and Alcor is the brightest primary in the list.

By-product: six late-M companions (M_G 14.0–15.8) of other bright stars are in
neither SIMBAD nor the UltracoolSheet: companions of HD 86195, HD 110575,
HD 28732, 12 Lib, HD 116743 and HD 37784. They are probably very-low-mass stars and I
have not vetted them; the full table is `out/bright_star_ucd_companions.csv`.

### Limits of the novelty claim

1. **Gaia's catalogue contains the source, as it does for every Gaia-based
   discovery.** One DR4 auxiliary table (`gbms_multiples`) even pairs it with
   Alcor, as one of about two million automatically generated candidate pairs.
   Nothing in the DR4 papers or tables identifies the primary as Alcor, calls the
   object a brown dwarf, or checks it against other data. That identification,
   the independent confirmation and the physical interpretation are what is new.
2. DR4 had been public for eight days. An unpublished or not-yet-indexed report
   by someone else cannot be excluded.
3. CDS Strasbourg (SIMBAD, VizieR) was offline, so the Harvard SIMBAD mirror and
   the CfA VizieR mirror were used. Mirrors can lag; the CfA copy includes 2026
   catalogues.
4. Gaia's low-resolution spectrum of the object could not be downloaded (the
   DataLink service returned errors), so the temperature quoted is Gaia's own
   spectrum-based estimate, not my re-analysis.

## What would confirm it

- A red-optical or near-infrared spectrum: spectral type, gravity, and a radial
  velocity to test whether it is bound.
- Lithium. In the BHAC15 models at 400 Myr a 0.06 M☉ object has burned its
  lithium and a 0.05 M☉ object has not, so this object sits at the lithium
  boundary of the Ursa Major group. That is a model expectation, not a measurement.
- Clean J/H/K photometry (coronagraphic or PSF-subtracted); my 2MASS values carry
  0.15 mag systematics and Ks is unusable.

## How it was found

1. `src/nearby_census.py`: every Gaia DR4 source with parallax > 40 mas and
   parallax S/N > 8 (301,151 rows; 98 % are flagged unreliable).
2. `src/new_in_dr4.py`: keep `unreliable_astrometry = false` (4,662), match to
   DR3 through `dr3_neighbourhood`, keep sources that had no DR3 parallax (111),
   and match those to SIMBAD. Three have no SIMBAD object within 20″; one of the
   three is the Alcor companion. List: `out/new_in_dr4_candidates.csv`.
3. Vetting of that source: the scripts below.

## Other outcomes

- **Double white dwarf at 17.3 pc** (Gaia DR4 4938213694539824896 +
  4938213694541826304). I recovered it from a looser version of step 2 that also
  admitted sources with no reliability flag, and confirmed its 0.41″/yr motion
  against 2MASS. It is **not new**: the Gaia Collaboration published it a week
  earlier (arXiv:2612.03650, Table 1) with an orbit and masses of 0.636 + 0.626 M☉.
- **Gaia DR4 3980699183128882048**: a red, high-proper-motion source with two
  conflicting DR4 parallaxes (68 and 16 mas). Unresolved; not claimed.
- The other two SIMBAD-less sources from step 2 (G ≈ 21, parallax S/N ≈ 14) were
  not vetted and are probably spurious. A 161 mas "star" in the Galactic plane
  was rejected as a blend.
- A search for long dimming events (`src/select_candidates.py`) got as far as
  selection counts and was set aside. A planned TESS transit check of Gaia
  astrometric companions was not started.

## Reproduce

```bash
python3 -m venv .venv && ./.venv/bin/pip install numpy scipy pandas astropy matplotlib requests pyvo
```

```bash
./.venv/bin/python src/nearby_census.py && ./.venv/bin/python src/new_in_dr4.py
```

```bash
./.venv/bin/python src/fetch_alcor_images.py && ./.venv/bin/python src/twomass_alcor_c.py && ./.venv/bin/python src/plot_alcor_images.py
```

```bash
./.venv/bin/python src/fit_epoch_astrometry.py && ./.venv/bin/python src/alcor_c_archival_astrometry.py && ./.venv/bin/python src/characterise_alcor_c.py
```

```bash
./.venv/bin/python src/novelty_checks.py && ./.venv/bin/python src/bright_star_ucd_companions.py
```

Inputs that have to be fetched by hand first (all into the git-ignored `data/`):

- `data/alcor/gaia/EPOCH_ASTROMETRY.bin`: Gaia DataLink,
  `https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+1565090038328509696&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&RELEASE=Gaia+DR4&DATA_STRUCTURE=DATAMODEL_STANDARD&FORMAT=ecsv`
  (the service drops connections often; retry).
- `data/ref/ucs/ucs_Main.csv`: the "Main" tab of the UltracoolSheet exported as CSV.
- `data/ref/bhac15/BHAC15_iso.GAIA.txt` and `BHAC15_iso.2mass.txt`: the BHAC15
  isochrone files from I. Baraffe's web page.

The census takes about ten minutes; everything else takes seconds to a few
minutes. The Gaia archive limits anonymous queries to 60 s, so `src/gaia_tap.py`
splits the sky into HEALPix ranges of `source_id`. Peak disk use was under 1 GB.

Numbers quoted above are in `out/*.json`.

## Data and credits

ESA Gaia DR4 (archive, DataLink and the DR4 performance-verification tables);
2MASS (IPAC/IRSA); SDSS DR17 (SkyServer); Pan-STARRS1 DR2 (MAST); DESI Legacy Imaging Surveys DR9; VizieR (CfA mirror);
AllWISE/unWISE (IRSA); Hipparcos and Tycho-2 (via the Gaia archive); SIMBAD
(Harvard mirror); Washington Double Star Catalog (USNO/GSU); the UltracoolSheet
(Best, Dupuy, Liu, Sanghi, Siverd, Zhang); BHAC15 models (Baraffe et al. 2015);
Ursa Major group age from Jones et al. (2015); Alcor B from Mamajek et al. (2010)
and Zimmerman et al. (2010).
