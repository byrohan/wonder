# How much can unverified nights change the comparison?

Across the 260 CSD alerts, the target-only calendar and cue-adjusted model selected the same single date 254 times. For once-per-alert success defined as at least one target release on the planned date, the cue model could have achieved between **three fewer and six more hits**. That is −1.15 to +2.31 percentage points across all issued alerts. This range includes the 156 alerts with unrecorded targets. It does not require estimating how frequently any unobserved date actually had spawning.

For the models' issued central intervals, the windows were identical on 252 alerts. Known releases in overlapping windows fixed another six comparisons as ties. Across all 260 alerts the adjusted interval could therefore have yielded between **one fewer and one more successful watch**. The bounds apply to these two specific policies and these issued alerts.

For the 18 subsequent Taiwan alerts, four adjusted point dates had a reported target release, three were marked survey visits without a reported target and 11 lacked a visit mark. The compatible fraction with a detection on the predicted date under a comparable visit ranges from 4/18 to 15/18. The cue-adjusted and target-only point dates were identical on 17 of the 18. Their difference is bounded by one hit either way. The identity-informed lunar and cue-timing models issued identical point dates on all 18.

A positive on any scheduled day verifies a watch, including a repeat release. A listed Taiwan visit with no target entry is a nondetection over the surveyed route and hours. Unmarked dates are unknown. For CSD, every date without a positive target record is treated as unknown. For each pair of watches, the code enumerates the four possible pairs of binary watch outcomes and rules out any incompatible with known observations or shared dates. Each target/reef/cycle has one alert, so the feasible differences can be summed. The bounds describe missing observations and are not sampling confidence intervals.

```sh
python verification_bounds.py
python -m unittest -v test_bounds
git diff --exit-code -- results/verification
```

The runner reads the released CSD and Taiwan forecast ledgers, checks the original Taiwan species and visit files, and publishes the evidence for every issued watch. The test compares the paired bound estimator with exhaustive enumeration of all data completions in a three-date problem.
