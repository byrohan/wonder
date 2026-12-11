# A new L-dwarf companion to Alcor, found in Gaia DR4

Work done on 2026-12-10 and 11, eight days after Gaia Data Release 4 became public.
Everything here uses free, public data and runs on a laptop. A short write-up in
the form of a journal research note is in [research_note.md](research_note.md). The
version formatted for submission to Research Notes of the AAS (LaTeX, one figure,
about 1,300 words) is in [submission/](submission/alcor_companion_note.tex); it has not
been compiled here, and it has not been submitted or reviewed.

![One-page summary: where the companion is, an illustration of it, and the measurements](figures/alcor_c_discovery_plate.png)

*A one-page summary for sharing, drawn by `src/discovery_plate.py`. Panels A and C to F
show measurements and published models. Panel B is an illustration: its colour is
computed from the Gaia spectra of 12 known L2 dwarfs and its size from the BHAC15
models, but the cloud bands are assumed, because nothing has resolved the surface.*

## Result in one paragraph

Gaia DR4 source **1565090038328509696** is a faint (G = 19.1), extremely red point
source 32.8″ north of **Alcor** (80 UMa, the naked-eye companion of Mizar in the
handle of the Big Dipper). It has the same parallax and the same proper motion as
Alcor, and it is detected independently by 2MASS (1999–2000), SDSS (2002), Pan-STARRS1
(2010–2014), the Legacy Surveys (≈2016–17) and UKIRT (2015, 2019, 2023). Gaia's own low-resolution spectrum
of it, compared with 72 known dwarfs, gives spectral type **L2 ± 1**. An object
that cool at the age of the Ursa Major group (414 ± 23 Myr) is below the
hydrogen-burning limit: three sets of evolutionary models put it at 0.05–0.06 M☉
(50–60 Jupiter masses), which makes it a brown dwarf. I call it **Alcor C** here
(Alcor B is the known M dwarf at 1″). The catalogues list six stars in the
Mizar–Alcor system; this is a seventh object.

What is claimed as a discovery is the object and its association with Alcor: a
previously unreported L dwarf at Alcor's distance, moving with it, 807 au away.
Those rest on measurements, and they are the same evidence on which wide
companions are accepted in the literature: shared parallax, shared proper
motion, a negligible chance of coincidence and a spectral type. Its mass comes
from evolutionary models and the system's age, as it does for every brown dwarf
that is not in a close binary. That its orbit is bound is a statistical
conclusion, not a measured orbit, because one revolution takes about 16,000
years. The table below keeps these apart.

![Pan-STARRS1 wide view](figures/alcor_c_wide.png)

## What is established, and what is not

| Claim | Status | Evidence |
|---|---|---|
| A real astrophysical source exists at this position | **Confirmed** | Point source in six independent surveys over 24 years: 2MASS J/H/Ks images (1999) and the 2MASS pipeline's own Ks detections on three separate nights (April 1999, May and June 2000), SDSS (2002), 23 Pan-STARRS1 detections in i/z/y (2010–2014), Legacy Surveys z (≈2016–17), UKIRT Hemisphere Survey J, K and H (2015, 2019, 2023), Gaia (2014–2020). Invisible in g and r. |
| It is at Alcor's distance | **Confirmed** | Gaia DR4 parallax 40.66 ± 0.17 mas; my own fit to the 596 epoch measurements gives 40.61 ± 0.18 mas (bootstrap ± 0.22), and the same value from each half of the mission and from each scan direction. Alcor: 40.59 ± 0.06 mas. |
| It moves with Alcor | **Confirmed** | Gaia DR4: (114.55, −11.61) mas/yr. From non-Gaia data only (2MASS + SDSS + Pan-STARRS1): (115 ± 9, −15 ± 9) mas/yr; zero motion is rejected at 13σ (16σ if the three 2MASS pipeline positions of 1999–2000 are added). UKIRT alone, from three dates in 2015–2023: (120 ± 10, −12 ± 10) mas/yr. Its 2023 position, taken three years after Gaia DR4's last observation, is 0.10″ from where Gaia's track puts the object. The 2002 SDSS position lies 0.15″ from the Gaia ephemeris. Alcor (Tycho-2, century baseline): (119.0, −18.3) mas/yr. |
| The pairing is not a chance alignment | **Confirmed (statistically)** | 9 co-moving DR4 sources within 10° (four of them are the system itself) give ≈ 7 × 10⁻⁶ expected interlopers within 33″. |
| It is an L dwarf | **Confirmed** (spectrum) | Gaia DR4 RP spectrum (640–1040 nm, S/N ≈ 18 per 4 nm) fitted with the Gaia spectra of 72 dwarfs of published optical type M6–L6: best match L2, χ² = 72 for 76 samples; type at the χ² minimum L1.8. Every template of type M9 or earlier is rejected (χ² ≥ 401). Classifying each template with the others recovers its published type with an rms of 0.65 subtype, so **L2 ± 1**. Five other wavelength windows and a stricter template cut give L1.5–L1.8, always with an L2 as best match. Photometry agrees: UKIRT's J, H and K magnitudes each give L1.5–L1.7 and its J − K colour gives L1.4; M_G = 17.15 gives L2, and Gaia's own estimate is T_eff = 2011 ± 87 K. |
| It is a brown dwarf of 50–60 M_Jup | **Follows from its type and the system's age; no direct mass** | At 414 Myr three model grids give 0.055–0.058 M☉ (BHAC15), 0.056–0.059 M☉ (DUSTY00) and 0.049–0.063 M☉ (COND03) from T_eff and from J, H and K magnitudes measured with two telescopes. An object at the 0.072 M☉ hydrogen-burning limit at this age would have T_eff ≈ 2400 K (about M9) and be 0.8–1.0 mag brighter in J; both are excluded by the data. At 625 Myr, 1.5 times the measured age, the highest estimate (COND03, K band) reaches 0.072 M☉, the boundary itself. No brown dwarf of this kind has a directly measured mass unless it is in a close binary. |
| It is physically associated with Alcor | **Confirmed** | Same distance, same motion, 33″ apart, chance alignment ≈ 7 × 10⁻⁶ (rows above). |
| It is on a bound orbit | **Established statistically; no measured orbit** | An unbound object sharing Alcor's distance and motion (other Ursa Major group members included) is expected within 33″ with probability 7 × 10⁻⁶. Its sky-plane speed relative to Alcor, 0.8–1.4 km/s, is below the 2.2 km/s escape speed and falls at the 40th–85th percentile of what random bound orbits give at this separation. There is no radial velocity; a bound orbit requires it to differ from Alcor's by less than 1.7–2.0 km/s, which is a test anyone with a spectrograph can make. |
| It has not been reported before | **No prior report in any registry or literature database searched** | Absent from every VizieR catalogue except raw survey detection lists, and from SIMBAD, the Washington Double Star Catalog, the Multiple Star Catalog (June 2026 release), the UltracoolSheet, the SIMPLE brown-dwarf database and ADS (full text). None of the 113 relevant arXiv papers posted since 25 November 2026, which include every Gaia DR4 collaboration paper, mentions Alcor or Mizar anywhere in its text. A second search, run separately with the brief to find a prior report, also found none. It is the only uncatalogued L-type companion in a census of all bright stars. See "Novelty" for what Gaia's own tables already say. |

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
| J, H, K (MKO) | 14.033, 13.380, 12.733 (formal errors 0.004) | UKIRT Hemisphere Survey, 2015 / 2023 / 2019 |
| J, H (2MASS) | 13.94 ± 0.15, 13.20 ± 0.15 | this work, 2MASS images |
| Ks (2MASS) | 12.79 ± 0.10 | this work, 2MASS image, mirror subtraction (below) |
| i, z, y (AB) | 17.67, 16.63, 15.37, scatter 0.2–0.3 mag | Pan-STARRS1 DR2 detections |
| M_G | 17.15 | |
| M_J, M_H, M_K (MKO) | 12.08, 11.43, 10.78 | from UKIRT |
| J − K (MKO) | 1.30 | from UKIRT; corresponds to L1.4 |
| Spectral type | L2 ± 1 (L1.8 at the χ² minimum) | this work, Gaia DR4 RP spectrum |
| Photometric spectral type | L1.5–L1.7 from M_J, M_H, M_K (UKIRT); L2 from M_G | this work |
| T_eff | 2011 ± 87 K | Gaia DR4 `ap_xp.teff_espucd` |
| Mass at 414 ± 23 Myr | 0.049–0.063 M☉ ≈ 51–66 M_Jup (0.043–0.072 M☉ for 300–625 Myr) | BHAC15, DUSTY00, COND03 |
| Ursa Major group membership | 99.98 % | BANYAN Σ, in Gaia DR4 `gbms` |
| Variability | none: G scatter 0.019 mag over 72 transits, equal to the errors | Gaia DR4 epoch photometry |

Earlier Gaia releases list the same source without a distance: DR2 and DR3 give
it a position only (two-parameter solution, 8 visibility periods in DR3). DR4 is
the first release in which its parallax and motion can be compared with Alcor's.

### Why earlier surveys missed it

It is 15 magnitudes fainter than Alcor in G and sits on the bright streak that
Alcor leaves in survey images, so it is absent from the 2MASS Point Source
Catalog. The 2MASS pipeline did extract it, in Ks, on all three nights it scanned
the field (3 April 1999, 17 May and 13 June 2000), but flagged each detection as
diffraction-spike confusion and left it in the survey's reject table
(`out/alcor_c_2mass_reject_table.csv`). Those three positions lie 2.2–2.4″ west of
where the object was in 2017, as its proper motion requires, and within 0.3″ of
the Gaia ephemeris. Its WISE measurements are swamped by Alcor's halo (the AllWISE entry
4″ away has W1 = 10.2, two magnitudes brighter than an L dwarf at this distance
could be, and is flagged as an artefact). The 2009–2010 adaptive-optics observations
that found Alcor B were narrow-field images centred on Alcor.

### The spectrum

Gaia's per-object download service returned errors for BP/RP spectra, so
`src/xp_spectrum.py` takes them from the bulk DR4 files instead (a binary search
on the Parquet footers finds the one file in 139,567 that holds a given source)
and calibrates them with GaiaXPy. The RP spectrum shows the shape of an early-L
dwarf: a steep rise to 1 µm, a peak near 835 nm and a deep trough near 870 nm.
The L2 dwarf 2MASSW J1155395−372735 reproduces it with a single scale factor.

![Gaia RP spectrum and template fits](figures/alcor_c_xp_spectrum.png)

Gaia DR4 carries two automated temperature estimates for this source, and they
disagree. The ultracool-dwarf module gives 2011 ± 87 K, which matches L2. The
general-purpose module (GSP-Phot) gives 2500 K behind 3.67 mag of dust. That
second solution is not physical: 2500 K is the cool edge of its model grid (its
own interval is 2500.03–2500.38 K), and the whole Galaxy contributes only
E(B−V) ≈ 0.02 on this sightline, about 70 times less dust than it needs. I also
tested it directly by letting every template be reddened by a free amount: the
best reddened M dwarf reaches χ² = 399 against 72 for the unreddened L2, and the
L templates all prefer zero extinction.

Two cautions. The spectrum has a resolving power below 100, so it gives a type but
not gravity, lithium or a radial velocity. And Gaia flags the object's
RP photometry as contaminated by Alcor; allowing a smooth additive component in
the fit puts it at about 10 % of the flux at 850 nm and leaves the best type at L2.

### UKIRT: a second telescope, and a test of Gaia's track

The UKIRT Hemisphere Survey imaged the field with the 3.8 m UKIRT at 0.4″ per
pixel: J on 18 January 2015, K on 16 June 2019 and H on 15 May 2023. Its public
catalogue has a point source at the companion's position each time
(`src/uhs_alcor_c.py`, `out/alcor_c_uhs.json`).

- **Position.** All three lie about 0.10″ from Gaia's track (proper motion plus
  parallax). The 2023 one was taken 3.3 years after the last observation that
  went into Gaia DR4, so it is a prediction that came true, not a fit. The
  three share a 0.09″ offset in declination, which I take to be the survey's
  astrometric zero point next to a 4th-magnitude star.
- **Motion.** A straight line through the three UKIRT positions gives
  (120, −12) mas/yr against Gaia's (114.6, −11.6); with a cautious 60 mas error
  per position the uncertainty is ±10 mas/yr and zero motion is rejected at 12σ.
- **Brightness.** J = 14.03, H = 13.38, K = 12.73. Against 1,039 dwarfs with
  parallaxes these give L1.6, L1.7 and L1.5, and the J − K colour gives L1.4:
  four numbers that agree with each other and with the L2 ± 1 from Gaia's
  spectrum. My 2MASS values (J 13.94, H 13.20–13.28, Ks 12.79) agree with them
  to 0.1–0.2 mag, as expected from 0.15 mag errors and the different filter
  systems.
- **Mass.** The same magnitudes give 0.049–0.063 M☉ at 414 Myr. An object at the
  hydrogen-burning limit at that age would be 0.9–1.1 mag brighter in J, 0.8 in
  H and 0.4 in K.

![Positions since 1999](figures/alcor_c_position_track.png)

The first UKIRT release had only the J image and classified the source as a
galaxy (probability of being a star 0.05), probably because Alcor's spike
broadens it in J. Later releases with K and H call it a star.

### Near-infrared brightness from 2MASS, measured two ways

In the 2MASS images the object sits exactly on Alcor's northern diffraction
spike. I removed the spike in two independent ways: a polynomial fitted along
each image column (`src/twomass_alcor_c.py`), and subtracting the image rotated
180° about Alcor, scaled by one factor for the north–south asymmetry of the
spike (`src/twomass_mirror_photometry.py`). In H they agree: 13.20 and 13.28.
In Ks the mirror method gives 12.79 with the centroid 0.01″ from the predicted
position; the column fit is unstable there (12.4 ± 0.7) and is not used. In J
the mirror method fails, because the spike is 25–30 % brighter south of Alcor
than north and one scale factor does not describe it, so J rests on the column
fit alone and is the least certain of the three. The 2MASS pipeline's own Ks
values (12.39–12.52) do not remove the spike and are too bright.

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
- **SIMPLE database** of substellar objects (3,632 sources): nearest entry is
  1.8° away; no name containing Alcor or Mizar.
- **ADS full-text search** (`out/novelty/ads_full_text_search.md`): no paper
  contains the Gaia source id. Since 2011 no abstract links Alcor with a
  companion. The three 2024–2026 papers whose text mentions Alcor, Mizar and
  "brown dwarf" together are a spectroscopic-binary paper, a review, and a
  thesis on wide multiples that I downloaded and read: it uses Alcor only as a
  historical example.
  Nor does any paper contain its TESS or Pan-STARRS identifier, and the five
  papers since 2011 whose text has both "Alcor" and "ultracool" are a telescope
  description, two reviews and two theses that mention Alcor in passing.
- **Multiple Star Catalog** (release of 19 June 2026): five subsystems and six
  stars for Mizar–Alcor, at 706.9″, 14.4″, 1.11″ and two spectroscopic pairs.
  Nothing near 33″ from Alcor.
- **arXiv API**: the only papers on companions of Alcor are the two 2010 papers
  on Alcor B.
- **Everything recent, read in full** (`src/recent_literature_scan.py`). A
  competing report would be days old and not yet indexed anywhere, so I listed
  every arXiv paper submitted since 25 November 2026 that mentions Gaia DR4,
  Alcor, Mizar, the Ursa Major group, or ultracool and brown-dwarf companions
  (145 papers, the newest from 10 December), downloaded the 113 whose subject
  could bear on this object, and searched every page for Alcor, Mizar and their
  catalogue names. None mentions them. The list includes all Gaia DR4
  collaboration papers, among them "The bottom of the main sequence",
  "High-accuracy dynamics of the nearest stars", "Star clusters", "Astrometric
  processing of resolved pairs" and "The multiplicity of massive and
  intermediate-mass stars" (`out/novelty/recent_arxiv_fulltext_scan.csv`).
- **Open web**: four searches on Alcor with brown dwarf, L dwarf, ultracool
  companion and Gaia DR4, and on the bare source id, return only the 2010
  Alcor B papers. ESA's Gaia DR4 page on low-mass stars does not mention Alcor.

### An independent second search

To avoid marking my own homework, I had a separate agent search for a prior
report without being told my conclusion. Its brief was to show the object is
already known. It found nothing
(`out/novelty/independent_prior_report_search.md`). It covered:

- web searches on the Gaia, Pan-STARRS and TIC identifiers and on "Alcor C";
- Alcor's SIMBAD bibliography for 2009–2025 (no companion paper after 2010);
- the 200 newest arXiv papers on Gaia DR4, and the full text of 20 recent papers
  on wide companions, ultracool dwarfs and the Ursa Major group;
- the earlier companion searches around Alcor (Mamajek et al. 2010; De Rosa et
  al. 2014, whose wide-companion search started beyond this separation);
- Wikipedia, the Washington Double Star notes and the Multiple Star Catalog,
  which lists six components for Mizar–Alcor.

It could not reach VizieR that day and did not search ADS, which I then did
myself (above). Google Scholar and ATels were not searched; an L dwarf
companion is not the kind of event ATels carry.

### Why every earlier route to this object was closed

This is the structural reason to expect no prior report. Before DR4 the object
had no parallax and no proper motion in any catalogue: Gaia DR2 and DR3 give it
a position only. It has no entry in the 2MASS Point Source Catalog (only in the
survey's reject table, which searches do not use) and no clean WISE
measurement, because it sits on Alcor's diffraction spike. The published
searches for ultracool dwarfs and wide companions that I know of start from at
least one of those: a Gaia parallax or proper motion, 2MASS, or WISE. The census above shows
the consequence: all eight other L-type companions of bright stars had DR3
parallaxes and were already known; this one had none and was not.

A concrete case: Gratton et al. (2025, A&A 694, A175) searched the members of
the Ursa Major, Coma Berenices and Hyades groups for co-moving companions
within 600″ in Gaia DR3, with a quoted Gaia limit of G = 19. That search needs a DR3
parallax and proper motion for the companion, which this object, at G = 19.1,
did not have. The paper names no companion of Alcor.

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
   discovery.** My search found it without that help (steps 1–2 under "How it
   was found"). While vetting it I then found that one DR4 auxiliary table,
   `gbms_multiples`, lists the same pairing by source id, as one of 666,997
   automatically generated pairs. The accompanying paper (arXiv:2612.03434)
   calls these "binary/multiple candidates", discusses them only statistically,
   and names no individual system. Nothing in the DR4 papers or tables
   identifies the primary as Alcor, gives the companion a spectral type, or
   checks it against other data. The identification, the independent confirmation, the
   spectral type and the substellar interpretation are what is new here.
2. **Gaia's pipeline also labels it.** `ap_class` marks it `STAR_ULTRACOOL` and
   `ap_xp` gives the 2011 K temperature, automated outputs of the kind produced
   for millions of sources. So "an ultracool dwarf exists here" is in the
   release; that it belongs to Alcor, its spectral type and its mass are not.
3. DR4 had been public for nine days. Everything posted to arXiv in that time
   has been read (above), so what remains possible is a report that exists but
   has not been posted anywhere public. No search can exclude that; publication
   is what settles priority.
4. CDS Strasbourg (SIMBAD, VizieR) was offline on all three days I tried, so the
   Harvard SIMBAD mirror and the CfA VizieR mirror were used. The Harvard
   mirror is current: it holds 11,711 papers dated 2026, through A&A volume 713
   and RNAAS 10, 281. A second VizieR mirror (China-VO) answered single-catalogue
   queries but not the all-catalogue search. A new object is added to SIMBAD only
   after a paper reports it, and no such paper exists in ADS or on arXiv.

## Is it bound?

`src/bound_orbit_check.py` asks this two ways, neither of which needs a radial
velocity.

**What an unbound object would require.** Nine Gaia DR4 sources within 10° share
Alcor's parallax and proper motion to within 2.3 km/s; four are the system
itself and five are other stars moving with it, as members of the Ursa Major
group do. At that surface
density the expected number of unrelated co-movers inside a 33″ circle is
7 × 10⁻⁶. An object merely passing Alcor at 1 km/s stays within 807 au for about
8,000 years, 2 × 10⁻⁵ of the system's age. Either way, finding an unbound object
there now is a few-in-a-million coincidence.

**What a bound orbit predicts.** For four million random orbits about a 2.16 M☉
pair (any size, eccentricity and orientation), those seen at a projected 807 au
have a sky-plane relative speed of 0.4–1.3 km/s (16th–84th percentile, median
0.85–0.94). The measured value is 0.84–1.35 km/s, depending on which
long-baseline proper motion of Alcor is used: the 40th to 85th percentile. The
typical period is 16,000–18,000 years.

What this does not give is a measured orbit. The relative motion over 20 years
is a straight line, and nothing will show curvature for centuries. The one
available dynamical test is a radial velocity: bound orbits put it within
1.7–2.0 km/s of Alcor's, and 84 % of them within 1.1 km/s.

## What is still worth measuring

- A radial velocity, the one dynamical test of the bound orbit (prediction above).
- A higher-resolution red-optical or near-infrared spectrum, for surface gravity.
- Lithium. In the BHAC15 models at 400 Myr a 0.06 M☉ object has burned its
  lithium and a 0.05 M☉ object has not, so this object sits at the lithium
  boundary of the Ursa Major group. That is a model expectation, not a measurement.
- A near-infrared spectrum. The UKIRT photometry now settles the broadband
  colours; a spectrum would add gravity-sensitive features.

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
python3 -m venv .venv && ./.venv/bin/pip install numpy scipy pandas astropy matplotlib requests pyvo pyarrow fsspec aiohttp certifi gaiaxpy pypdf
```

```bash
./.venv/bin/python src/nearby_census.py && ./.venv/bin/python src/new_in_dr4.py
```

```bash
./.venv/bin/python src/fetch_alcor_images.py && ./.venv/bin/python src/twomass_alcor_c.py && ./.venv/bin/python src/twomass_mirror_photometry.py && ./.venv/bin/python src/plot_alcor_images.py
```

```bash
./.venv/bin/python src/fit_epoch_astrometry.py && ./.venv/bin/python src/uhs_alcor_c.py && ./.venv/bin/python src/alcor_c_archival_astrometry.py && ./.venv/bin/python src/characterise_alcor_c.py
```

```bash
./.venv/bin/python src/novelty_checks.py && ./.venv/bin/python src/bright_star_ucd_companions.py && ./.venv/bin/python src/recent_literature_scan.py
```

```bash
./.venv/bin/python src/xp_spectrum.py && ./.venv/bin/python src/mass_model_check.py && ./.venv/bin/python src/bound_orbit_check.py && ./.venv/bin/python src/note_figure.py
```

```bash
./.venv/bin/python src/discovery_plate.py
```

Inputs that have to be fetched by hand first (all into the git-ignored `data/`):

- `data/alcor/gaia/EPOCH_ASTROMETRY.bin`: Gaia DataLink,
  `https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+1565090038328509696&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&RELEASE=Gaia+DR4&DATA_STRUCTURE=DATAMODEL_STANDARD&FORMAT=ecsv`
  (the service drops connections often; retry).
- `data/ref/ucs/ucs_Main.csv`: the "Main" tab of the UltracoolSheet exported as CSV.
- `data/ref/bhac15/BHAC15_iso.GAIA.txt` and `BHAC15_iso.2mass.txt`: the BHAC15
  isochrone files from I. Baraffe's web page; `data/ref/dusty00/DUSTY00_models.txt`
  and `COND03_models.txt` from the same page.

The census takes about ten minutes; everything else takes seconds to a few
minutes (the spectrum step downloads about 1.5 GB of Parquet column chunks without
storing them). The Gaia archive limits anonymous queries to 60 s, so `src/gaia_tap.py`
splits the sky into HEALPix ranges of `source_id`. Peak disk use was under 1 GB.

Numbers quoted above are in `out/*.json`.

## Data and credits

ESA Gaia DR4 (archive, DataLink and the DR4 performance-verification tables);
2MASS (IPAC/IRSA); UKIRT Hemisphere Survey (WFCAM Science Archive, Edinburgh); SDSS DR17 (SkyServer); Pan-STARRS1 DR2 (MAST); DESI Legacy Imaging Surveys DR9; VizieR (CfA mirror);
AllWISE/unWISE (IRSA); Hipparcos and Tycho-2 (via the Gaia archive); SIMBAD
(Harvard mirror); Washington Double Star Catalog (USNO/GSU); the UltracoolSheet
(Best, Dupuy, Liu, Sanghi, Siverd, Zhang); GaiaXPy (Gaia DPAC); BHAC15 models (Baraffe et al. 2015),
DUSTY00 (Chabrier et al. 2000) and COND03 (Baraffe et al. 2003);
Ursa Major group age from Jones et al. (2015); Alcor B from Mamajek et al. (2010)
and Zimmerman et al. (2010).
