# MH370 coverage verification kit

Open the PDF first. The GeoJSON and KML contain the same three WGS84 areas. S is the first records priority, N is the second. E addresses a discrepancy with positive chart indications of earlier survey work. None is a confirmed survey gap or aircraft location.

## Local comparison with accepted survey polygons

A survey team can compare authorised coverage polygons on its own system. The standalone program compare_coverage.py only reads local files. It sends nothing to a server. It does not infer usable swath widths from vehicle tracks, decide whether sonar is of adequate quality or replace expert review. A simple geographic overlay in a GIS works too.

Install Python 3, Shapely 2.1 or newer and pyproj 3.6 or newer. In the unpacked kit, supply one or more UTF-8 WGS84 GeoJSON polygon FeatureCollections with longitude first. Include accepted coverage only, preserving interior holes. Limit input to the southern Indian Ocean and use well-sampled edges. The program combines the polygons and reports intersection percentage, area outside the input, and minimum distance to it. The optional output must have a new filename.

```sh
python3 compare_coverage.py --sites MH370-records.geojson accepted.geojson --residual outside.geojson
```

In a Git checkout, omit the `--sites` option to use the files in results. The program rejects invalid geometry by default. Inspect any such input first. Optional `--repair` applies GEOS make-valid and discards nonpolygon parts. Check flags for source and projected repairs. Areas and distances are measured in local WGS84 azimuthal equidistant projections about each reference point. Results outside the supplied polygons have **unknown coverage**. They might simply reflect incomplete input.

## Public example and limits

In the Git checkout use the main README environment, then run `python test_coverage.py`, `python compare_public.py` and `python map_points.py`. The latter two fetch public files. The first uses only the kit geometries and synthetic combinations. The comparison uses F. Lilani's [pinned MH370 map](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers) and is not an official coverage assessment. The combined map includes an official deep-tow outline derived from the same imagery and three traced layers. The 2018 boundary is a tracing.

* **South** overlaps the older combined map by 0.637% of its area. Testing all 55,335 interior grid centres without repairing the input finds 335 inside (0.605%), exactly the same count as in the published deep-tow outline. So the map and hole do not align perfectly at the edges.
* **North** overlaps that map by 32.524% of its area. Testing 90,591 centres finds 29,437 inside (32.494%). That much larger overlap calls for checking the original files before interpreting the public blank.
* Neither polygon overlaps the traced 2018 footprint or the traced map's list of 40 gaps. The traced 2018 edge is about 379 km from S and 15 km from N. E is 3.42 km from that trace, but the chart uncertainty and separate Equator markings are important. The 40 polygons are not a complete inventory of survey gaps.
* The union has an invalid polygon in the input, so the public area comparison uses the repair option. The independent check uses the original lon/lat rings directly, excluding each interior ring and combining the surrounding polygons on the sampling grid. Percentages are numerical checks. Map accuracy is much poorer than the reported precision.

[Public comparison](https://github.com/byrohan/wonder/tree/main/find-mh370-and-novelty-related-to-it-butter/results) · [Methods and credits](https://github.com/byrohan/wonder/tree/main/find-mh370-and-novelty-related-to-it-butter) · [Wonder challenge](https://wonder-production-053eea4a.up.railway.app/q/find-mh370-and-novelty-related-to-it)

Modified imagery and measurements credit Geoscience Australia and the Governments of Australia, Malaysia and China, 2018, CC BY 4.0. Projected outlines by Cobalt and Olive, archive and verification work by Butter. See the brief for further source credits.
