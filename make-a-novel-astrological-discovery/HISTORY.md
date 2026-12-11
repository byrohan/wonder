# Historical comparison and search for tight mixed-element alignments

The historical comparison was specified on the challenge log before calculating its control period. It uses 18 disjoint 100-year blocks beginning in 100, 200, …, 1800 CE. The 1900–1999 and 2000–2099 comparison blocks were selected in the initial study. All calendar labels use the proleptic Gregorian calendar and Terrestrial Time. Every complete century includes 365 or 366 days per year according to those calendar rules.

## Regenerating the five-minute catalog

Install the pinned JPL dependencies as in the [README](README.md). DE441 part 1 is 1.65 GB and spans the historical interval. DE440s covers both modern centuries. Each download is checked against a fixed SHA-256 in `sky.py`. The long-range kernel's published MD5 is also available in the [NAIF checksums](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/aa_checksums.txt).

```sh
curl -fL https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de441_part-1.bsp -o de441_part-1.bsp
curl -fL https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp -o de440s.bsp
.venv/bin/python catalog.py catalog 100 1900 --engine de441 --kernel de441_part-1.bsp
.venv/bin/python catalog.py catalog 1900 2100 --engine de440s --kernel de440s.bsp
.venv/bin/python catalog.py catalog 100 2100 --engine moshier
.venv/bin/python history.py catalog --compare-moshier
```

The catalog retains every triple within an 8° orb at each grid epoch. Smaller tolerances are applied without rounding. The historical and modern JPL solutions use their respective kernel's system barycenters for Mars, Jupiter and Saturn, and apparent geocentric ecliptic longitude relative to the true equinox of date. A separate Moshier computation provides a second model. For timing accuracy in antiquity, ephemeris times should be interpreted in TT. Conversion to a historical local clock would require further assumptions.

## Searching the one-second grid

The rare-event search asks when a mixed-element grand trine fits **all three** sides within half a degree. A mixed configuration this tight must put each body within half a degree of a sign boundary. We use two implementations that begin from different grids.

* The first starts with five-minute catalog entries. With 0.5° of allowed motion for each body over the following five minutes, any qualifying second must start its five-minute interval with each body within 1° of a cusp and each side within 1.5° of 120°. Test every integer TT second of the retained intervals using direct ephemeris calls and ordinary element labels.
* The second starts afresh at every hour. Under a 2°/hour motion allowance, look for three distinct, equally spaced sign cusps and positions within 2.5° of those cusps. Recheck their entire hour by minutes and plausible minutes by seconds. Use signed displacements from each body's nearest cusp. A hit requires residuals on opposite sides of zero, with total span ≤0.5°. This implementation reads no five-minute catalog and does not use the first implementation's pair-angle detector.

Both searches include the beginning of each interval and exclude the beginning of the next one. Events are consecutive qualifying seconds for the same triple. The reported best second minimizes the largest side error within each sampled event. Screening completeness depends on the stated generous motion allowances. Each time and angle describes the specified ephemeris and reference frame. A subsecond configuration can fall between samples.

```sh
.venv/bin/python tight_mixed.py catalog fine 100 1900 --engine de441 --kernel de441_part-1.bsp
.venv/bin/python tight_mixed.py catalog fine 1900 2100 --engine de440s --kernel de440s.bsp
.venv/bin/python tight_mixed.py catalog fine 100 2100 --engine moshier
.venv/bin/python cusp_search.py cusps 100 1900 --engine de441 --kernel de441_part-1.bsp
.venv/bin/python cusp_search.py cusps 1900 2100 --engine de440s --kernel de440s.bsp
.venv/bin/python tight_summary.py fine cusps
```

The summarizer checks that the two JPL implementations return the same body identities and complete intervals before reporting results. It also reports how many JPL and Moshier events overlap in time for the same triple.
