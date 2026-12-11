# ADS / SciX literature search (2026-12-11)

Run by hand in a browser on the NASA Astrophysics Data System (the
`ui.adsabs.harvard.edu` search now redirects to `scixplorer.org`), astrophysics
collection, sorted by date. `full:` searches the full text of papers, `abs:`
the title, abstract and keywords.

| Query | Results | What they are |
|---|---|---|
| `full:"1565090038328509696"` | 0 | No paper mentions the Gaia source id. |
| `abs:"Alcor" abs:"companion" year:2011-2026` | 2 | Two January 2011 AAS meeting abstracts (Project 1640 high-contrast imaging; "Very Wide Binaries"), both from the Alcor B era. Nothing since. |
| `full:"Alcor C" year:2011-2026` | 3 | All about the ALCOR C-band radar (orbital debris, radar history). None astronomical. |
| `full:"Alcor" full:"brown dwarf" full:"Mizar" year:2024-2026` | 3 | Jaros et al. 2026 (A&A 714, A163; spectroscopic binaries among planet-search targets); González-Payo 2025 (PhD thesis, arXiv:2511.05248); Boffin & Jones 2025 (review of binary stars). |
| `full:"Alcor" full:"Gaia DR4" full:"Ursa Major"` | 2 | González-Payo 2025 again, and a thesis on M dwarfs with exoplanets. Both written before DR4 was released. |
| `abs:"Alcor" year:2011-2026` | 76 | Dominated by instruments named ALCOR (a readout chip, CubeSat hardware). First page checked only. |
| `full:"Alcor" full:"ultracool" year:2023-2026` | 2 | González-Payo 2025 and Cifuentes 2023 (PhD thesis, arXiv:2305.08893, on M dwarfs with exoplanets). |
| `full:"Alcor" full:"ultracool" year:2011-2022` | 3 | Burdanov et al. 2022 (SPECULOOS Northern Observatory), Hinkley 2012 (adaptive-optics review), Fuhrmann 2011 (nearby stars). All from before the object had a parallax. |
| `full:"Alcor" full:"L dwarf" year:2023-2026` | 2 | The same two theses. |
| `full:"1001232861" year:2019-2026` | 0 | No paper contains the object's TESS Input Catalog number. |
| `full:"173992013075297044" year:2016-2026` | 0 | No paper contains its Pan-STARRS1 object id. |

The one result that studies wide multiple systems, the González-Payo thesis
(366 pages, Gaia DR3 based), was downloaded and searched: Alcor appears on six
pages (22, 29, 30, 42, 92, 359), each time as a historical example of a
naked-eye pair or in a figure list. It reports no companion of Alcor. The
Cifuentes thesis was read the same way: four mentions (pages 97, 98, 360), all
in a historical introduction that calls Mizar–Alcor a "sextuple system".

## Not completed

- `full:"J201.3076+54.9969"` (the Pan-STARRS coordinate name): the service
  timed out twice at its 30 s limit. The numeric Pan-STARRS id, the TESS number
  and the Gaia id all returned zero.

Queries on a bare identifier time out unless a year range is given; with one
they complete in a few seconds.

## Other registries checked the same day

- SIMPLE database of substellar objects (3,632 sources): nearest entry 1.8°
  away; no name containing Alcor, Mizar or the source id
  (`src/novelty_checks.py`, `simple_database` block of the JSON).
- CDS Strasbourg (SIMBAD and VizieR main sites) was still offline on a third
  check late on 11 December, as were the VizieR mirrors in Japan, India, China,
  Russia and South Africa. The Harvard SIMBAD mirror answered. The CfA VizieR
  mirror answered single-catalogue queries but returned "database not currently
  reachable" for the all-catalogue search, so the complete response of
  10 December (`vizier_allcat_6arcsec_2026-12-10.tsv`) remains the record.
- Multiple Star Catalog, release of 19 June 2026: five subsystems (six stars)
  for WDS 13239+5456, at 706.9″, 14.4″, 1.11″ and two spectroscopic pairs.
  Nothing near 33″ from Alcor.
- Four web searches on 11 December (Alcor with brown dwarf / L dwarf / Gaia DR4;
  Alcor with wide ultracool companion; Gaia DR4 ultracool companion catalogues;
  the bare Gaia source id): no report. ESA's Gaia DR4 story page on low-mass
  stars does not mention Alcor.
- Every arXiv paper since 25 November 2026 that could bear on it, searched in
  full: see `recent_arxiv_fulltext_scan.csv`.
