# A co-moving L dwarf 33″ from Alcor in Gaia DR4

*Draft research note, 11 December 2026, in the format of a short journal note
(about 1,000 words, one table, one figure). To complete before submitting: the
author list and affiliation, and the journal's disclosure of AI-assisted
analysis. Full analysis, code and outputs: [README.md](README.md).*

## Abstract

Gaia DR4 source 1565090038328509696 (G = 19.1) lies 32.8″ north of Alcor
(80 UMa) and has the same parallax and proper motion. Gaia DR2 and DR3 gave it a
position only. The source is recovered in 2MASS, SDSS, Pan-STARRS1, the Legacy
Surveys and the UKIRT Hemisphere Survey between 1999 and 2023, and those
positions alone give a proper motion equal to Alcor's. Its Gaia RP spectrum
matches spectral type L2 ± 1, and UKIRT J, H and K photometry gives L1.5–L1.7.
At the age of the Ursa Major group, evolutionary models put its mass at
0.049–0.063 M☉. We find no earlier report of the object. If it is bound, as its
relative velocity allows, it is a brown dwarf at a projected 807 au from Alcor
and a seventh member of the Mizar–Alcor system.

## 1. Background

Mizar and Alcor form the best-known naked-eye pair in the sky. Mizar is a
quadruple, and Alcor (A5 V, V = 4.0) has an M-dwarf companion at 1″ (Mamajek et
al. 2010; Zimmerman et al. 2010). The six stars belong to the nucleus of the
Ursa Major group, with an age of 414 ± 23 Myr (Jones et al. 2015). Alcor's glare
and diffraction spikes hide faint sources within about an arcminute in
wide-field surveys, and the adaptive-optics observations that found Alcor B
were narrow-field images centred on the star.

## 2. Identification

We selected Gaia DR4 sources with parallax above 40 mas, parallax S/N above 8
and reliable astrometry, kept those that had no parallax in DR3 (111 sources),
and matched them to SIMBAD. Three had no SIMBAD object within 20″. One of them is
the source in Table 1. Its parallax and proper motion equal Alcor's (40.59 ±
0.06 mas; Tycho-2 proper motion 119.0, −18.3 mas/yr). A fit of our own to its
596 epoch measurements gives 40.61 ± 0.18 mas. Nine DR4 sources within 10° share
this distance and motion, four of them in the system itself, which gives about
7 × 10⁻⁶ expected chance companions within 33″.

## 3. Earlier detections

The source lies on Alcor's northern diffraction spike in survey images and is
absent from the 2MASS Point Source Catalog. It is nevertheless present in:

- 2MASS J, H and Ks images (1999), and the 2MASS reject table, where the
  pipeline extracted it in Ks on three nights (1999–2000) and flagged it as
  spike confusion;
- SDSS (2002), 23 Pan-STARRS1 i, z, y detections (2010–2014) and the Legacy
  Surveys z band;
- the UKIRT Hemisphere Survey (Dye et al. 2018) in J (2015), K (2019) and H
  (2023), as a point source each time.

It is undetected in g and r. The 2MASS, SDSS and Pan-STARRS1 positions, with no
Gaia data, give a proper motion of (115 ± 9, −15 ± 9) mas/yr and reject zero
motion at 13σ. The three UKIRT positions alone give (120 ± 10, −12 ± 10) mas/yr.
The 2023 UKIRT position, taken 3.3 years after the last observation used in
DR4, lies 0.10″ from the DR4 track (Figure 1).

![Figure 1](figures/alcor_c_position_track.png)

*Figure 1. Offsets of the ground-based positions from the Gaia DR4 position at
2017.5. The line is the Gaia DR4 proper motion; the shaded band is the interval
of the DR4 observations.*

## 4. Spectral type

We compared the source's Gaia DR4 RP spectrum (640–1040 nm) with the Gaia
spectra of 72 dwarfs of published optical type M6–L6. The best match is an L2
(χ² = 72 for 76 samples); every template of type M9 or earlier is rejected
(χ² ≥ 401). Classifying each template against the others recovers its published
type with an rms of 0.65 subtype, so we adopt L2 ± 1. A reddened M dwarf does
not fit (χ² = 399). The UKIRT magnitudes give M_J = 12.08, M_H = 11.43 and
M_K = 10.78, which correspond to L1.6, L1.7 and L1.5 on the sequence of 1,039
ultracool dwarfs with parallaxes in the UltracoolSheet; J − K = 1.30 corresponds
to L1.4. Gaia's ultracool-dwarf module gives T_eff = 2011 ± 87 K.

## 5. Mass and orbit

At 414 Myr the BHAC15, DUSTY00 and COND03 models (Baraffe et al. 2015; Chabrier
et al. 2000; Baraffe et al. 2003) give 0.049–0.063 M☉ from T_eff and from the J,
H and K magnitudes, below the 0.072 M☉ hydrogen-burning limit. An object at that
limit at this age would be 0.9–1.1 mag brighter in J. For ages of 300–625 Myr
the range is 0.043–0.072 M☉. The mass is a model result; there is no dynamical
measurement.

The projected separation is 807 au. The sky-plane velocity relative to Alcor is
0.8–1.4 km/s, below the 2.2 km/s escape speed for a total mass of 2.16 M☉, and
typical of bound orbits at this separation, whose periods are typically
16,000–18,000 yr.
The companion has no measured radial velocity. A bound orbit requires it to lie
within 1.7–2.0 km/s of Alcor's, which a single spectrum can test.

## 6. Search for earlier reports

On 10–11 December 2026 the object was absent from SIMBAD (Harvard mirror), from
every VizieR catalogue other than survey detection lists, from the Washington
Double Star Catalog, the Multiple Star Catalog (June 2026), the UltracoolSheet
and the SIMPLE database, and from full-text searches of ADS. None of the 113
relevant arXiv papers posted since 25 November 2026, the Gaia DR4 collaboration
papers among them, mentions Alcor or Mizar anywhere in its text. The companion search of
Gratton et al. (2025) in the Ursa Major group used DR3 parallaxes, which this
source lacked.

Two qualifications. The main CDS site was offline on those dates, so mirrors
were used. And Gaia DR4 itself contains the source: its ultracool-dwarf module
assigns it a temperature, and the auxiliary table `gbms_multiples` lists the
pair among 666,997 automatically generated candidate pairs (Gaia Collaboration
2026). No DR4 paper or table names the primary as Alcor, gives the companion a
spectral type or compares it with other data.

## 7. What remains

A near-infrared spectrum would refine the type and test for low gravity, and
would give the radial velocity needed for the bound-orbit test above.

**Table 1. Gaia DR4 1565090038328509696**

| Quantity | Value |
|---|---|
| Position (ICRS, epoch 2017.5) | 13h25m13.90s +54°59′49.0″ |
| Separation from Alcor | 32.83″, PA ≈ 2°; 807 au projected |
| Parallax | 40.664 ± 0.168 mas |
| Proper motion | (114.55 ± 0.10, −11.61 ± 0.10) mas/yr |
| G | 19.105 |
| J, H, K (MKO, UKIRT) | 14.033, 13.380, 12.733 |
| Spectral type | L2 ± 1 (Gaia RP spectrum) |
| T_eff | 2011 ± 87 K (Gaia DR4) |
| Mass at 414 ± 23 Myr | 0.049–0.063 M☉ (models) |
| Ursa Major group membership | 99.98 % (BANYAN Σ, Gagné et al. 2018, as listed in Gaia DR4) |

## References

- Baraffe, I., Chabrier, G., Barman, T. S., Allard, F., & Hauschildt, P. H. 2003, A&A, 402, 701
- Baraffe, I., Homeier, D., Allard, F., & Chabrier, G. 2015, A&A, 577, A42
- Chabrier, G., Baraffe, I., Allard, F., & Hauschildt, P. 2000, ApJ, 542, 464
- Dye, S., et al. 2018, MNRAS, 473, 5113
- Gagné, J., et al. 2018, ApJ, 856, 23
- Gaia Collaboration 2026, arXiv:2612.03434
- Gratton, R., et al. 2025, A&A, 694, A175
- Jones, J., et al. 2015, ApJ, 813, 58
- Mamajek, E. E., Kenworthy, M. A., Hinz, P. M., & Meyer, M. R. 2010, AJ, 139, 919
- Zimmerman, N., et al. 2010, ApJ, 709, 733
