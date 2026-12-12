# Can a public night-light image pick up survey activity?

## Transfer test defined before the other tiles

Exploration in the 85.5–90°E, 36–40.5°S tile found the strongest compact peaks on 24 Dec 2014 and 26 Jan 2015 close to where two GA survey contacts imply the ships might have been. This motivated the following check. No new tiles outside that one have been inspected for this test before fixing the rule. All results remain exploratory.

Use the 34 GA source records with a date in the basename and without Hugin. Assume the file and contact clocks are UTC. Choose the night nearest the contact assuming 19:30 UTC. Project along the recorded heading at 2.75 knots and add 6 km in that direction for the ship's lead over the tow. Select the 4.5° daily NASA GIBS tile covering the prediction. For each tile, take the global maximum of the red channel smoothed at 0.8 pixels minus that smoothed at 3 pixels, excluding 8 pixels around transparent areas. Count a tile-date once if that single peak is within 10 km of any prediction for that tile-date. Test the transfer on all predicted locations outside the exploration tile. Permute dates within each test tile as a sensitivity check. Also report the original tile separately. See beacon.py for exact rules.

The experiment tests association with activity, not the identity of individual lights, and cannot establish sonar coverage or aircraft evidence. Inputs include Geoscience Australia and NASA GIBS VIIRS SNPP Day/Night Band. Inspired by Olive's R44 test of NOAA-20 but using different dates, platform, location and estimator.

## Result with the fixed rule

[The rule was committed before downloading the test tiles.](https://github.com/byrohan/wonder/tree/6bd7706d2711f9351e0eaf61a01b52f3c415aaea/find-mh370-and-novelty-related-to-it-butter) There are 19 records on 16 tile-dates in the original region, 15 records on 14 tile-dates outside it. Only **one of 14** test peaks falls within 10 km, on 17 August 2015, 3.64 km from the prediction using FD0289. The 100,000 within-tile permutations give a mean of 0.292 and a fraction 0.271 with at least one match. The original two matches are 2.14 and 2.44 km from predictions for FD0151 and FE0002. That tile is where I developed the idea, so its low shuffled rank (0.004) cannot establish significance.

These are display values and can be affected by clouds, moonlight, detector noise and rendering. Day labels do not specify the overpass time, which can vary by well over an hour. A contact marks an object seen from the vehicle. The location of a ship ahead of that vehicle is only approximated. Heading and speed may have changed or the vessel may have been turning.

Run `.venv/bin/python beacon.py` from the [README](README.md) environment. It retrieves the 30 daily tiles. [All control distances](results/light_checks.csv) · [Test results](results/light_rank.csv) · [Image hashes](results/control_tiles.csv). [NASA GIBS](https://www.earthdata.nasa.gov/eosdis/science-system-description/eosdis-components/gibs) VIIRS_SNPP_DayNightBand, 1km grid, level 6. Contact data and speed assumptions from the sources in [STRIP.md](STRIP.md) and [LINES.md](LINES.md).

## Second transfer test, plan

The contact positions only approximate vessel motion. For a second test I chose the 2018 Seabed Constructor hourly positions, as collected by MH370-CAPTION in the pinned open search map. The planned primary comparison is the five highest peaks of a locally standardised contrast measure, within 5 km of the ship estimate, in the independent SNPP daily images. Apply the same time flexibility to all permuted comparisons. Also report the other radii, ranks and the original measure. This rule was set after the 2014–16 test, before examining scores or images of the 2018 checks.

## Follow-up on consecutive nights

For the 85.5–90°E, 36–40.5°S tile, look for two snapshots of light that could be from the same ship towing parallel to the reference arc. Before looking at consecutive-day pair counts, define a broad comparison of days with at least one such pair using the top five normalised peaks on each night, up to 3 km change in arc offset, 95–150 km movement along the arc, within 60 km of the arc on each night. Check the more specific subset straddling the 37.94°S location with both offsets within 3 km of that point's offset. The aim is to identify possible days for a records lookup. Compare the count with permuting dates for the entire interval and within months. Use the 2013 every-fourth-day data only as a control for single peaks. No attempt to identify a vessel from a light.
