# What sets the balance between the northwest and Baker?

**About 15 NM of uncertainty across the line** puts two particular 20 × 20 NM windows level in one approach model. The necessary degree of uncertainty is itself poorly known. The prior distribution of flight time also makes a large difference to what the subsequent radio silence tells us.

## Reproduction

From this folder, Python 3.11 or later, with curl and internet access, run these commands. Initial NOAA server response times may vary considerably. The approach integrations take several minutes locally. All files are cached in sources. The test here uses 12 repeats, with 192,000 flight draws in each. For a small test use 2 throughout. Keep the same count for all three scripts.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy pillow pyproj pymupdf shapely
python3 arrive.py
python3 pairflight.py --runs 12
python3 window_test.py --paired 12
python3 isolate.py --runs 12
```

### Source and model

* I copied and shortened the approach and wind functions in [Pink's R87 folder](https://github.com/byrohan/wonder/tree/2051e209d09281539879a4c424b3758314be6e01/find-amelia-earhart) into airbase.py. The original NOAA PSL queries and array checksums are included. See [Pink's method](https://github.com/byrohan/wonder/blob/2051e209d09281539879a4c424b3758314be6e01/find-amelia-earhart/TRANSFER.md) for the moving weather discrepancies used to represent uncertain winds. The archive does not measure Earhart's actual winds.
* I adapted Rose's public [Wonder](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) code blocks R154, R156, R245–246, R251–254 and R261. These join arrival time, position, later airspeed and modeled endurance from a [power table](https://tighar.org/Projects/Earhart/Archives/Documents/Report_487/Report487.pdf#page=29). The first seed yields 7.142% at 0–44 full minutes remaining at 20:13, with median airspeed 155.1 kt vs 133.2 kt at 150+ minutes. The narrow compact simulation reproduces 71.319% passing the early radio ordering and survival screen, with a median 60.77 NM endpoint radius before grey or sighting weights.
* Each of the 12 runs regenerates the moving-wind approach with a new seed, then draws equal numbers from each of two forecast cases × two chart cases × two ship hypotheses. Use a gamma distribution of leg lengths in time, mean drawn between 15 and 45 minutes per flight and shape four. The default residual velocity across the line has zero mean and standard deviation 4 kt. Use the R284 glare, sonar and silence settings described in [REPEATS.md](REPEATS.md), with continuous closest approach to each island, 87 NM at all three strong calls, whole minutes from 20:13 and motion until modeled exhaustion. The final call occurs 61 minutes after 19:12. Apply the filters jointly. Use a 2 NM stride over 20 NM windows.
* Approach times, wind errors, burn rates, reception and calibration are uncertain. Compact flights have abrupt turns, a straight final inbound segment, constant final airspeed and no early emergency ditching. The low consumption case hits the 259 minute censoring limit in about 5.5% of weight after applying radio silence. The no-correction and partial-correction cases use −13.855 kt and a uniform value between −13.855 kt and zero across the line. The forecast case uses +6.145 ± 3.54 kt. The noon test imposes the later ESE 15 kt observation (R285), with 15 kt assumed ENE correction and residual scatter, throughout the final legs. It is an extreme scenario.

## Separate the fuel distribution from speed coupling

A comparison with R284 could conflate assumptions about airspeed, arrival position, fuel distribution and the correlation between those quantities. Vary one part on the same approach samples, keeping the random turn draws aligned. Below are arithmetic means across independent random seeds. The first column already applies the three strong calls and island visibility. The last three apply the same assumed 90% detection discount on the grey mosaic.

| Flight variables | Early before silence | Early after silence | Early after chart | NW 20 NM | South 20 NM |
| --- | ---: | ---: | ---: | ---: | ---: |
| Paired | 11.95% | 49.59% | 46.85% | 4.106% | 4.467% |
| Shuffle time left within each of eight groups | 14.82% | 54.86% | 52.24% | 4.274% | 4.220% |
| Shuffle across all draws | 14.97% | 55.02% | 52.25% | 4.300% | 4.260% |
| Replace time left with R284 endurance law | 23.45% | 81.43% | 78.73% | 4.644% | 4.781% |
| Also replace final airspeed with R284 distribution | 23.43% | 81.42% | 78.63% | 4.894% | 4.647% |

Early means before 21:15. Shuffling whole remaining times also severs their link to arrival position and time. The larger change comes from the time distribution itself. With all variables paired, applying a uniform +8% or −8% to fuel flow changes the second column to 95.34% or 2.99%. These are sensitivities. None determines the actual fuel remaining.

## Vary the error across the 157/337 line

Use the R284 spread of 18 NM as the proposal. Reweight each simulated cross-line offset relative to its own chart centre by the ratio of a normal density of the desired width to the proposal density. This holds the other draws fixed. Pooled weight after all screens gives the table below. The northwest window is fixed at s88 b−12 and the southern one at s−48 b−20, slightly west of the R297 comparison. A direct 10 NM simulation gives 6.359% for the northwest window against 6.431% by reweighting.

| Standard deviation | Northwest | Southern | Best centre on 2 NM grid |
| --- | ---: | ---: | --- |
| 10 NM | 6.431% | 5.083% | 88, −12 |
| 12 NM | 5.717% | 5.055% | 88, −12 |
| 15 NM | 4.810% | 4.810% | 88, −16 |
| 16 NM | 4.554% | 4.701% | −48, −20 |
| 18 NM | 4.105% | 4.468% | −48, −20 |
| 20 NM | 3.731% | 4.234% | −48, −22 |

The two fixed windows tie at 15.00 NM on the pooled draws. The per-seed crossings run from 12.22 to 19.15 NM. Against the R297 southern centre the pooled crossing is at 17.82 NM. Even these comparisons depend on steering. At 18 NM spread and partial correction, the leading 20 NM window moves to s56 b−36, with 4.99% of surviving weight. With no correction it moves to s12 b−46 (6.30%). Do not infer a measurement of the real cross-line uncertainty or a single search location from these curves.
