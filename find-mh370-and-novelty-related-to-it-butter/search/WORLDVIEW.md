# A second-look experiment with two WorldView‑2 passes

[Image lookup windows](../results/search/wv_windows.geojson) · [Catalogue footprints](../results/search/worldview.geojson) · [Exact timestamps, parts and source links](../results/search/worldview_parts.csv)

**A conditional way to inspect two dates. No identified object.** If licensed source images are available, begin with WorldView‑2 acquisition **103001002FB46800**, 29 March 2014, part P001 near 27.4135°S, 95.8755°E. Test comparable water in the same image as a control. Only after finding a distinct large floating object would it make sense to seek a second appearance in acquisition **103001002EA71D00**, 1 April, P003–P005. The image windows mark coordinates on the sea surface on specific dates. They do not mark a flight endpoint or a suggested underwater search.

![Satellite strips and alternate models](../results/search/worldview.png)

## What the catalogue actually contains

* Search 8 March through 5 April over 84–99°E and 41–30°S. USGS Landsat Collection 2 Level 1 and Planetary Computer Level 2 both returned zero scenes, versus 28 each in a Western Australia control at 114–117°E and 33–30°S. The 92 Alaska Satellite Facility matches were all RTC-STATIC reference products with no acquisition start time. One DLR request failed SSL verification, so nothing is inferred from that request. Many [NASA CMR collection queries](../results/search/metadata.csv) return no usable granule index even worldwide. In particular the known Pléiades imagery is absent in those queries. Absence from these catalogues has no force as an observation of the sea.
* Eight commercial collections with positive global controls for those dates returned no granules in the first box. [Widening to 75–110°E, 52–24°S](../results/search/metadata_wide.csv) yielded two WorldView‑2 strips in both panchromatic and multispectral products, ten overlapping parts per strip. Count the two products as the same acquisitions. Geographic queries and catalogue availability can change. [NASA collection](https://cmr.earthdata.nasa.gov/search/concepts/C2497398128-CSDA.html) · [First acquisition P001](https://cmr.earthdata.nasa.gov/search/concepts/G3210144732-CSDA.umm_json) · [Second acquisition P004](https://cmr.earthdata.nasa.gov/search/concepts/G3210150847-CSDA.umm_json). Full-resolution imagery requires the applicable permissions. No original commercial scenes or previews are redistributed.
* Union each strip separately in a WGS84 azimuthal equidistant projection about 28°S, 96.1°E and intersect. [Panchromatic results](../results/search/worldview_areas.csv) give 3,890.1 and 3,410.7 km² with 2,136.24 km² in common. Ellipsoidal area of the inverse projection of the intersection is 2,136.23 km². Average source samples are [0.702 to 0.802 m](../results/search/wv_details.csv). Public JPEG browse products have approximately 30 m effective spacing. The two dates are distinct from the [23 March Pléiades imagery](https://www.atsb.gov.au/summary-imagery-analyses-non-natural-objects-support-search-flight-mh370).
* As a check on preview orientation, adjacent part textures [peak at 149–150 shared rows](../results/search/wv_browse_orientation.csv). Parts increase southward on the first date and northward on the second. Approximate browse positions using bilinear projection of metadata corners and try both left/right orientations and four half-kilometre displacements. Within the first 6.55 km² query, at most 0.073% of [sampled positions](../results/search/wv_preview.csv) exceed or equal a smoothed display value of 150/255. The preview gives no clear evidence that a large bright cloud covers the whole window. This arbitrary screen cannot identify debris, diagnose haze or establish clear-water coverage. The two passes have very different visual stretch and sun glint.

## Carry water between the two views

For the roughly 72-hour interval, start at 04:31:35 UTC on 29 March and stop at 04:22:40 on 1 April. Within-strip acquisition offsets of seconds are ignored. Sample start positions every 250 m. Integrate on WGS84 with one-hour midpoint steps, bilinear velocities and linear interpolation between times, with daily means placed at 12 UTC. For each product use shallow and near-15 m currents alone, the deeper field plus 1%, 2% or 3% of wind, the shallow field plus 1% or 2%, and 2% turned 20° left or right for the deeper field. Use winds at 10 m. These nine cases are sensitivity tests. Added wind can count motion already present in the current estimates. Unknown debris buoyancy, waves and wind response are important omissions.

1. [Motion-adjusted overlap](../results/search/wv_retention.csv) varies from zero to 2.31% of the first strip for GlobCurrent, against 19.88–27.68% for GLORYS12. The 3-hour step changes these shares by at most 0.06 percentage points. Shifting daily means to midnight changes some by over five points. Signed reverse trials are available in [the initial coarse sweep](../results/search/wv_reverse.csv).
2. [Instrument comparison](../results/search/wv_validation.csv) uses 15 regional NOAA drifters whose recorded drogue loss was after the end. Start inside 71–107°E and 36.75–17°S at 06 UTC 29 March, compare the 15 m currents to fixes at 06 UTC 1 April 2014. Median errors were 18.65 km for GlobCurrent and 32.89 km for GLORYS12. Stationary control 45.18 km. The closest starting buoy was 216 km from 28°S, 96.1°E. Three-week median errors on 14 instruments were 85 and 209 km. These are regional diagnostics with different objects and potentially shared inputs. Applying the observed endpoint residuals as uniform displacements [greatly changes the overlap](../results/search/wv_shift.csv). They do not define a probability distribution for debris.
3. On the first date, require an individual particle to reach the second strip in **both** products under the same setting. For each product also reverse from the first date to 00:25 UTC 8 March and check proximity to both the Lilani trace and the smoothed GA arc. Use 25 nautical miles as a broad screening distance. The location, uncertainty and timing of a real endpoint are unknown. A 125 m grid leaves **286 of 248,988** samples in only the shallow-plus-2% case. None pass with 10 NM. The 250 m version disappears with the alternative midnight convention. Keep this [first sensitivity window](../results/search/image_windows.geojson) separate from the follow-up. [Intersections](../results/search/wv_intersection.csv)
4. [Extended test](../results/search/wv_more.csv) uses 2 depths × 9 wind fractions from 1% to 3% × 5 angles −20 to +20° × 2 time conventions. Use a 500 m grid and three-hour steps. In 19 of 180 cases at least one point passes both dates, models and 25 NM tests. Only five have such points at least 2 km inside every image boundary. All five use wind additions of 2.25–3% turned 10° or 20° to the right. Those parameters were **selected from the outcomes**. They are uncalibrated and the 2 km buffer is much smaller than observed model errors.
5. Re-evaluate just those five on the northern part of the first footprint, at least 15 km north of the projection origin, at one-hour steps on 250/125/50 m grids. The [common area](../results/search/wv_guard.csv) satisfying all five becomes 6.06, 6.63, then **6.55 km²**. The last figure is 2,621 sampled cells. The first [window](../results/search/wv_windows.geojson) is their union. The following two windows are separate convex envelopes of the second-date positions under the two models and include unsampled interior. Forward round-trip errors were under three metres for the 50 m test, a numerical check only. [Conditional origins](../results/search/wv_conditional.csv) near 29.6–29.8°S are consequences of a highly selective filter. No candidate was observed and nothing about aircraft location can be inferred from an acquisition opportunity alone.

## Sources and running the test

NASA [Common Metadata Repository](https://cmr.earthdata.nasa.gov/search/site/docs/search/api.html), [CSDA imagery access](https://csdap.earthdata.nasa.gov/), [USGS STAC](https://www.usgs.gov/landsat-missions/spatiotemporal-asset-catalog-stac), [NOAA Global Drifter Program](https://doi.org/10.25921/7ntx-z961), [NCEP/DOE Reanalysis 2](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis2.html). Contains modified Copernicus Marine Service information from [GlobCurrent](https://data.marine.copernicus.eu/product/MULTIOBS_GLO_PHY_MYNRT_015_003/description) and [GLORYS12](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description). Cobalt's R17 ocean.py supplied the GLORYS12 public store address. This is a new bounded extractor and kinematic calculation. See [survey references](../LINES.md) and [earlier experiments](../FLEET.md) for previous input provenance.

From the parent directory with the regular Python 3.13 environment and a C++17 compiler. Each network command is cache-aware. The inventory is optional. Skip directly to worldview and target metadata for source identifiers. The forcing commands load the existing broader regional inputs including additional years for buoy checks. No sonar imagery is needed.

```sh
python -m search.sat_index
python -m search.orbit
python -m search.wider
python -m search.worldview
python -m search.target metadata
python forcing.py 0 15
python -c "from atmos import clip; [clip(v,y) for y in range(2012,2017) for v in ('uwnd','vwnd')]"
python -m search.second_current
python -m search.transport
python -m search.short_drift
python -m search.buoy_check
python -m search.target
python -m search.common_views
python -m search.window
python -m search.frame
python -m search.browse
python -m search.wv_plot
python -m search.verify_wv
```
