# A pair's chance of completing a mixed-element grand trine is flat across its orb

Start with two bodies already in trine, with angular distance 120°±d, where 0≤d≤w<30°. Draw a third longitude uniformly around the circle and rotate the whole configuration uniformly relative to the sign grid. These are two separate random choices. Then

| Probability | Exact value |
|---|---:|
| Third body completes a grand trine | (2w−d)/360 |
| Third body completes a mixed-element grand trine | **w²/(360 × 30)** |
| Completed grand trine is mixed | w²/[30(2w−d)] |

At w=6° the chance of completing **any** trine falls from 1/30 for an exact initial pair to 1/60 at the 6° edge. The chance of completing a **mixed** trine is **1/300 at both extremes and everywhere between**. Conditional on successful completion, the mixed fraction thus rises from 10% to 20%. For a fixed pair's absolute orientation in the tropical zodiac these probabilities need not hold. A fixed pair deep in its signs can have zero chance of a mixed completion.

**Proof.** Reflect and relabel the coordinates so the accepted triangle has residuals 0,d,z after subtracting its ideal 120° offsets. The interval for z is [d−w,w], with length 2w−d. On the middle interval [0,d] the span is d. On either outer interval, the span varies linearly from d to w. Integrating the span over the three pieces gives d² + 2(w²−d²)/2 = w². By the boundary rule, dividing this integral by 30 gives the rotation-averaged mixed length, then dividing by 360 gives the probability per draw. For a pair with d>w, both completion probabilities are zero.

```sh
python3 pair_completion.py
```

The program directly checks all angular separations and element labels with rational arithmetic. Its 84 cases include exact initial pairs, either sign of error, all half-degree errors up to the cutoff, and pairs outside the cutoff. It integrates all zodiac origins and uses a mesh whose midpoint quadrature is exact on each linear segment.

## An accounting of the real sky

The fixed-pair result splits the observed number of grand trines into terms under a reference model of independent, uniform longitudes. For a triple let p be the uniform probability, and let pᵢⱼ be the probability of completion when the measured separation of pair ij is fixed and the third longitude is random. Each pair contributes pᵢⱼ−p. The three-body remainder is the actual rotationally averaged response minus the baseline and the three pair terms. It measures what is left after those pair contributions under this reference model. The mixed response also has a final term from choosing the tropical origin instead of averaging all origins. For the mixed response, pᵢⱼ only needs to know whether the two bodies are within orb.

The table counts triple-times per 10,000 five-minute chart epochs at w=6°. A chart can contribute multiple triples. Components add within each column.

| Contribution | All, 1900–1999 | All, 2000–2099 | Mixed, 1900–1999 | Mixed, 2000–2099 |
|---|---:|---:|---:|---:|
| Independent uniform baseline | 583.33 | 583.33 | 77.78 | 77.78 |
| Sum of pair departures | −392.08 | −389.83 | −52.37 | −52.19 |
| Three-body remainder | +65.97 | +91.80 | +8.19 | +12.43 |
| Fixed tropical origin | 0.00 | 0.00 | +2.48 | −11.81 |
| **Observed** | **257.22** | **285.31** | **36.07** | **26.20** |

The all-trine rate rose across the two centuries, while the mixed rate fell. Under the rotation average the mixed rate also rose, from about 33.59 to 38.01 per 10,000 epochs. The sign-origin term changes by −14.29 per 10,000, enough to reverse that ordering. This is a geometric decomposition. The terms depend on the chosen uniform reference and carry no causal interpretation.

To reproduce the empirical columns, install the JPL requirements, download DE440s as in the README, and run:

```sh
.venv/bin/python sample_sky.py cache 1900 2100 --jpl de440s.bsp
.venv/bin/python catalog.py catalog 1900 2100 --engine de440s --cache cache
.venv/bin/python decompose.py cache catalog
```

[Full table and pair-specific contributions](reference/pair-decomposition.json)
