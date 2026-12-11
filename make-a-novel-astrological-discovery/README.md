# How often does a grand trine cross zodiac elements?

A grand trine here consists of three ecliptic longitudes with all three shorter pairwise angles within a common tolerance (the **orb** w) of 120°. Tropical signs are twelve consecutive 30° divisions. Their element repeats every four signs. We count a triple as **mixed** if it spans elements. Angles and tolerances are in degrees. The results concern chart geometry.

## The boundary rule

For any accepted triple with 0 ≤ w < 30°, let M be the greatest absolute error of its three sides from 120°. Move the zero of the zodiac uniformly through one 30° sign. The fraction of origins at which the triple is mixed is **M/30**.

For example, 29°, 151° and 270° have pairwise angles of 122°, 119° and 119°. The fixed tropical chart is mixed. Moving all sign boundaries together through 30° gives mixed elements over exactly 2° of that sweep, or 1/15.

**Derivation.** Order the three longitudes cyclically. Each consecutive gap must be in [120−w,120+w]. Indeed a gap of at least 180° leaves at most 180° for the other two, each of which must exceed 90°. Subtract 0°, 120° and 240° from the ordered longitudes. The three residuals now lie together. Their three signed pair differences, up to sign, are the errors of the cyclic gaps from 120°. Their span (maximum minus minimum) is therefore M. Subtracting multiples of 120° preserves the element. The residual interval is shorter than one sign and the elements differ exactly when a sign boundary cuts that interval. Such origins occupy M degrees out of 30. Individual boundary points have zero continuous measure.

## A baseline for three independent uniform longitudes

Fix the first longitude by rotation. One labeled orientation places the other two near +120° and +240°, with residuals a and b relative to those ideals. Acceptance requires |a| ≤ w, |b| ≤ w, |a−b| ≤ w. This hexagon is a 2w by 2w square with two right triangles of area w²/2 removed, so its area is 3w². The reverse orientation contributes the same area and is disjoint.

* The probability of a grand trine per labeled triple is 6w²/360² = **w²/21600**.
* Conditional on acceptance at w, the probability M ≤ m is (m/w)² for 0 ≤ m ≤ w (w > 0). The mean M is 2w/3.
* Rotational invariance makes the absolute orientation uniform at every shape. The mixed fraction among accepted triples is consequently **w/45**. At 6° this is **2/15** (13⅓%). A single observed triangle instead has its own exposure M/30. Real planetary longitudes have dependent orbits, so their measured fraction can differ.

## Reproduce the exact check

Run with Python 3, using the standard library.

```sh
python3 geometry.py
```

The program fixes one point at zero, tries every pair of integer longitudes for the two others (360² possibilities), measures all shorter angles directly and checks the element labels in each of 30 open one-degree origin intervals. Every boundary for these integer shapes is at an integer origin, so this integration is exact for each shape. The discrete baseline differs from the continuous baseline because an inclusive integer grid puts positive mass exactly at the orb. A radius-k hexagon shell has 6k lattice points in either orientation for k > 0. The code separately checks the closed-form count and mixed-origin sum.

Grand trines and out-of-sign cases are familiar. The contribution here is the derivation, verification and reproducible measurement of their boundary exposure. Priority for this mathematical observation is unestablished. Existing empirical work includes [Natal Junction's census](https://www.nataljunction.com/birth-chart/patterns/grand-trine) and [Numyra's aspect-pattern study](https://mynumyra.com/blog/astrology-aspect-patterns/). Their body sets, counting units and date samples matter when comparing rates.
