# Can a public night-light image pick up survey activity?

## Transfer test defined before the other tiles

Exploration in the 85.5–90°E, 36–40.5°S tile found the strongest compact peaks on 24 Dec 2014 and 26 Jan 2015 close to where two GA survey contacts imply the ships might have been. This motivated the following check. No new tiles outside that one have been inspected for this test before fixing the rule. All results remain exploratory.

Use the 34 GA source records with a date in the basename and without Hugin. Assume the file and contact clocks are UTC. Choose the night nearest the contact assuming 19:30 UTC. Project along the recorded heading at 2.75 knots and add 6 km in that direction for the ship's lead over the tow. Select the 4.5° daily NASA GIBS tile covering the prediction. For each tile, take the global maximum of the red channel smoothed at 0.8 pixels minus that smoothed at 3 pixels, excluding 8 pixels around transparent areas. Count a tile-date once if that single peak is within 10 km of any prediction for that tile-date. Test the transfer on all predicted locations outside the exploration tile. Permute dates within each test tile as a sensitivity check. Also report the original tile separately. See beacon.py for exact rules.

The experiment tests association with activity, not the identity of individual lights, and cannot establish sonar coverage or aircraft evidence. Inputs include Geoscience Australia and NASA GIBS VIIRS SNPP Day/Night Band. Inspired by Olive's R44 test of NOAA-20 but using different dates, platform, location and estimator.
