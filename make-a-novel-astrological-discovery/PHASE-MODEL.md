# From time spent in a grand trine to episodes seen by a sampling clock

A five-minute grid and a single daily chart answer different questions. An episode can last several days or fall entirely between two daily observations. Here is an exact reference calculation for the effect of cadence. It assigns a fixed random longitude offset to each independently shifted body and keeps its entire trajectory intact.

## Unequal side tolerances

In one labeled orientation of a grand trine let the two relative errors be x and y. The three conditions are |x|≤a, |y|≤b and |x−y|≤c. Re-anchoring the triangle permutes the side limits with unit Jacobian, so choose a≤b≤c. The allowed area is

```text
A(a,b,c) = 4ab − max(a+b−c,0)²
```

The rectangle has dimensions 2a by 2b. The diagonal constraint cuts off two isosceles right triangles, each with leg max(a+b−c,0). A zero or negative limit has zero area. For limits strictly between 0° and 30°, the two orientations are disjoint. Their combined probability for independent uniform longitudes is 2A/360². To find the distribution of the worst error M inside this region, clip each limit at m and divide the new area by the original one. Its mean divided by 30 is the expected mixed-element fraction. For edge orbs (3°,6°,9°), this fraction is 3.875/30 or 12.92%. The equal-orb 6° result is 13.33%.

## Two nearby epochs

Write d₁, d₂ and d₃ for signed longitude changes between two snapshots, unwrapped across 0°. With a common orb w, being accepted in **both** snapshots requires the initial error of each side to meet two constraints separated by dᵢ−dⱼ. Center the coordinates halfway between the epochs. The three effective limits are

```text
w − |d₁−d₂|/2,   w − |d₁−d₃|/2,   w − |d₂−d₃|/2.
```

The centering is consistent on all three edges because the directed changes close around the triangle. The intersection therefore has area A evaluated at these limits. Denote it by B. If max(d)−min(d) < 120−2w, a pair cannot move between the two possible trine orientations in one step. The probability that a sampled run **starts** at the second epoch is then exactly 2(3w²−B)/360². This holds for any known displacement over the step, including curved or retrograde motion. An event that turns on and off between the two samples is invisible to this sampled statistic.

The expected number of sampled runs over any finite series follows by summing those step probabilities and adding the probability of an active first sample. The same random offsets apply to every epoch. Summing expectations requires no independence across times.

## Continuous linear motion

For constant angular speeds vᵢ, let R=max(v)−min(v). For small steps h, sort the three speeds, and let u and v be the gaps between adjacent sorted speeds (u+v=R). When h max(u,v)≤w, expanding the intersection-area formula gives

```text
3w²−B = 2wRh − uvh².
```

Consequently, under independent uniform phases, the continuous entry rate for a labeled triple is **4wR/360²** per time unit. Its phase-averaged occupancy is 6w²/360². Dividing those two ensemble quantities gives an entry-weighted mean episode duration of **3w/(2R)** for R>0. In this linear, short-step regime, the fraction of episodes missed by regular sampling is **uvh/(2wR)**. It is greatest, for fixed R and h, when the middle speed lies halfway between the other two. These equalities describe an ensemble over random origins. Individual trajectories can sample very different relative phases.

## Reproduce the geometry

```sh
python3 exposure_flux.py
```

The standard-library program integrates three unequal-orb examples over a 250×250 midpoint grid and checks the two-epoch overlap by direct membership tests on 250,000 seeded draws. For w=6°, speeds (1,2,−3)°/day and daily sampling it gives 1.8 days per episode and a detected fraction of 14/15. The shorter small-step expression above also applies to this example.

## Two centuries of measured angular speeds

Our five-group reference assigns separate uniform, constant rotations to Moon, Mars, Jupiter and Saturn, and one shared rotation to Sun, Mercury and Venus. This preserves the changing separations within the inner group and every body's entire speed history. In both centuries all three inner-pair separations remained below 74° on the five-minute grid. Any triple with two inner bodies remains ineligible at the tested orbs. That leaves 22 of 35 triples with independent group offsets, each governed by the overlap formula.

| Century | Sampling interval | Actual 6° sampled runs | Exact expectation under the five-group model |
|---|---:|---:|---:|
| 1900–1999 | 5 minutes | 950 | 1,132.07 |
| | 6 hours | 941 | 1,115.97 |
| | 1 day (noon) | 663 | 800.52 |
| 2000–2099 | 5 minutes | 954 | 1,131.97 |
| | 6 hours | 940 | 1,115.87 |
| | 1 day (noon) | 652 | 800.52 |

A direct simulation independently tests the predicted means. We generated 16,384 independent five-offset sets with a published seed, held each set fixed across both centuries, rotated the longitudes, tested every eligible triple, and counted mixed triple-times and sampled runs. Transit-to-transit dependence stays intact. Simulated mean six-hour run counts were 1,116.16 and 1,116.39. The respective Monte Carlo standard errors were 0.60 and 0.61. All six mean checks (memberships, mixed memberships and runs in each century) agreed with the analytic model within 1.16 Monte Carlo standard errors.

On this six-hour grid the real second-minus-first change in the mixed fraction is −5.019 percentage points. Of the five-group rotations 773/16,384 (4.718%, Monte Carlo SE 0.166 percentage points) yielded a change at least as negative. For the same samples, rotating **all bodies together** leaves their triangles intact and puts 15.757% of origins at or below that change. These are two reference experiments with different preserved relationships. Their tail areas describe the chosen geometries and the directional comparison.

```sh
.venv/bin/python sample_sky.py cache 1900 2100 --jpl de440s.bsp
.venv/bin/python phase_null.py cache
.venv/bin/python phase_ensemble.py cache
```

[Expected counts at five cadences and four orbs](reference/cadence-phase-model.json) · [Direct rotation simulation](reference/phase-ensemble.json)
