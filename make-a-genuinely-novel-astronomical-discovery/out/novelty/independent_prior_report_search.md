# Independent search for a prior report (2026-12-11)

A second search was run by a separate agent that was told to try to show the
object is already known, and was not given my conclusion. This file records
what it reported. It is that agent's report, summarised; I did not repeat every
query myself.

**Verdict: no prior report found** of Gaia DR4 1565090038328509696 as
(a) a companion of Alcor or member of the Mizar–Alcor system, (b) an ultracool
dwarf in any paper or curated catalogue, (c) a member of the Ursa Major group,
or (d) a nearby or high-proper-motion star.

## Checked, all negative

- Web searches for the Gaia source id, the Pan-STARRS and TIC identifiers,
  "Alcor C", and Alcor with brown dwarf / L dwarf / ultracool / Gaia DR4 /
  Backyard Worlds; substellar members of the Ursa Major group.
- SIMBAD (Harvard mirror): 40″ and 3′ cones return only Alcor (and a quasar at
  166″). No entry under the Gaia, TIC or PSO identifiers. Alcor's bibliography
  for 2009–2025 has no companion paper after Mamajek et al. and Zimmerman et al.
  (2010).
- arXiv API: the 200 newest "Gaia DR4" papers, and searches on Alcor, Mizar,
  Ursa Major moving group, ultracool, L dwarf, brown-dwarf companion, common
  proper motion, wide companion, co-moving (since mid-November 2026).
- Full-text search of 20 recent papers (arXiv 2612.04293, .05719, .04247,
  .03738, .07386, .04623, .02390, .08216, .00379, .17138, .03167, .02808,
  2611.28343, 2601.08985, 2501.04692, and the five Gaia DR4 collaboration
  papers): no mention of Alcor, Mizar, HIP 65477, HD 116842 or the source id.
- Older papers: Mamajek et al. 2010; De Rosa et al. 2014 (VAST III; lists only
  Alcor Ca,Cb, and its wide-companion search began at separations of several
  thousand au, beyond the 807 au of this object); Deacon et al. 2014;
  Ammler-von Eiff et al. 2016; Bannister & Jameson 2007; Jameson et al. 2008.
- Wikipedia (Alcor; Mizar and Alcor; Mizar; Ursa Major moving group; list of
  stars at 80–85 ly): only Alcor A and B.
- Washington Double Star Catalog summary and notes: 11 pairs, none about 33″
  from Alcor. Multiple Star Catalog web entry: six components.

## Not checked

- VizieR catalogue tables (the CfA mirror was unreachable during this search;
  my own all-catalogue cone search had succeeded the day before, see
  `vizier_allcat_6arcsec_2026-12-10.tsv`).
- ADS full text, Google Scholar, RNAAS / AAS abstracts and ATels directly;
  papers available only as PDF; the June 2026 Multiple Star Catalog tarball.

## What Gaia DR4 itself already says about the source

These are automated pipeline outputs in the release, not reports:

- `ap_class.classlabel_uca = STAR_ULTRACOOL`.
- `ap_xp.teff_espucd = 2011 ± 87 K` (the ultracool-dwarf module).
- `ap_xp.teff_gspphot = 2500 K` with `A0 = 3.67 mag` (the general-purpose
  module; see the README for why this solution is not physical at 25 pc).
- `gbms`: BANYAN Σ best hypothesis UMA, probability 0.9998.
- `gbms_multiples`: paired with Alcor's source id (and Mizar A, B) as a
  candidate multiple.

## Doubts the search raised, and where they are addressed

- No clean 2MASS or WISE catalogue entry (the object sits on Alcor's
  diffraction spike): handled by measuring the 2MASS images directly
  (`src/twomass_alcor_c.py`); WISE is not used.
- Its proper motion differs from Alcor A's Gaia DR4 value by 19.7 mas/yr but
  from Alcor's Hipparcos value by 7.2 mas/yr: Alcor A's short-baseline Gaia
  motion includes its orbit around Alcor B; see the bound-orbit row of the
  README table.

## Covered afterwards

The sources this search did not reach were checked later and are recorded in
`ads_full_text_search.md`: ADS full text, the June 2026 Multiple Star Catalog,
a fresh arXiv listing read in full (`recent_arxiv_fulltext_scan.csv`), and
further web searches. None shows a prior report.
