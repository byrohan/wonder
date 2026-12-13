# Could the fixed light on Nauru have prompted a turn?

A pilot can plan to aim toward a light long before seeing it. [Wonder R36](https://wonder-production-053eea4a.up.railway.app/q/find-amelia-earhart) proposes that a bend toward Nauru could reconcile the reported ship sighting with the timing near Howland. That need not require a visual cue. This calculation tests only a narrower possibility, that **seeing the fixed light while still on a direct course** prompted the detour.

The [Chater report, PDF p.4](https://tighar.org/Publications/Books/Finding_Amelia_I/FindingAmeliaNotes/Reports/ChaterReport.pdf#page=4) and [MSG7 p.80](https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/RADIOMES/MSG7.PDF#page=80) mention a 5,000 candlepower fixed light and a ship sighting range of 34 miles. The same message also describes mining illumination, without an intensity. It has problematic coordinates and height. I use the island proxy 00°32′S 166°55′E from R36, not the printed 16.55 E, and do not need the height to set a photometric limit.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy scipy
python3 beacon.py
```

Approximate 5,000 candlepower by 5,000 cd in the direction of the aircraft. Use Allard's law and the night reference illuminance of 0.2 microlux from [IALA R0202, pp.3–5](https://www.iala.int/product/r0202/?download=true). At range D metres in uniform meteorological visibility V metres, received illuminance is I × 0.05^(D/V) / D². In transparent air this gives a reference range of 85.37 NM. This is a modern standard for comparison, **not a universal threshold of vision**. Use surface distance as a proxy for slant range. Ignore curvature screening for the photometric test, also ignore refraction, focusing, spectral effects, clouds, competing lights, beam shape and aircraft windows. The program separately gives geometric horizons on a sphere for various heights. Stronger lighting, greater sensitivity and a pilot steering toward a known waypoint all change the question.

| Course to Howland from 04°33′S 159°07′E | Added distance (NM) | Closest to Nauru (NM) | Visibility needed (NM) |
|---|---:|---:|---:|
| Direct | 0 | 137.38 | Beyond transparent reference range |
| Via 90 NM south | 3.66 | 88.79 | Beyond transparent reference range |
| Via 75 NM south | 6.12 | 74.17 | 789 |
| Via 60 NM south | 9.20 | 59.46 | 246 |
| Via 30 NM south | 17.15 | 29.84 | 43 |

These are nominal segments, not wind-driven tracks. Each leg follows a great circle on a mean sphere, with closest approach checked by scalar minimization. The straight Lae–Howland and two other start variants have minima of 131–139 NM. On the degree-minute route, at least **52 NM of departure from the direct track must precede** acquisition of this light even in transparent air at the reference threshold. This follows by the triangle inequality, regardless of how the deviation arose. At V = 40 NM the nominal light range is 28.91 NM and the required prior departure grows to 108 NM. This is a sensitivity value, not inferred Nauru visibility. The message's 34 miles could be an operating range rather than a threshold measurement.

The result is sensitive to the observer. At one quarter of the IALA threshold the 60 NM distance calls for V ≈ 86 NM and the direct track for V ≈ 946 NM. At 1/20 of the threshold the direct track requires V ≈ 201 NM before geometric constraints. No contemporaneous measurement establishes the actual conditions along those rays, the observer's sensitivity or the intensity of diffuse island lights. No conclusion here identifies the vessel or establishes whether the crew saw the island.
