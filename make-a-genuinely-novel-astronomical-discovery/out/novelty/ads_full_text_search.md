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

The one result that studies wide multiple systems, the González-Payo thesis
(366 pages, Gaia DR3 based), was downloaded and searched: Alcor appears on six
pages (22, 29, 30, 42, 92, 359), each time as a historical example of a
naked-eye pair or in a figure list. It reports no companion of Alcor.

## Not completed

- `full:"Alcor" full:"ultracool" full:"Mizar" year:2015-2026`: the service
  timed out (30 s limit).
- Full-text searches on the Pan-STARRS and TIC identifiers: the browser tab was
  closed before they returned. A web search on those strings had found nothing
  (see `independent_prior_report_search.md`).

## Other registries checked the same day

- SIMPLE database of substellar objects (3,632 sources): nearest entry 1.8°
  away; no name containing Alcor, Mizar or the source id
  (`src/novelty_checks.py`, `simple_database` block of the JSON).
- CDS Strasbourg (SIMBAD and VizieR main sites) was still offline, so the
  Harvard and CfA mirrors remain the only copies checked.
