# Can a different ranking save review time?

**Neither method improved recovery on the 59 regional surveys.** We compare how many known wrecks a person could find by reviewing the first ten proposals from each survey. Keep all proposals fixed before trying new ways to order them. This evaluates prioritisation only.

## Tree ensemble

Train on the four pilot and twelve extension legs. For each GSI record credited to exactly that survey, mark the highest original score within 50 m as positive, if one exists. Deduplicate components. This yields 110 positives. Draw 38,478 comparison components over 200 m from every inventory, up to 1,000 highest scoring and 3,000 randomly selected from the remainder per survey. Unlisted wrecks can occur in this set. The labels also favour the original detector.

Use three seeds of 256 extremely randomised trees, minimum two samples per leaf, balanced class weights, and the square root rule for feature subsampling. Average the three vote fractions. Features describe height, shape, roughness, coverage, original score and local component counts. No coordinates, inventory distances or survey names enter the fit. These votes are unsuitable as probabilities of a wreck.

Keep a GSI record for testing when there is any proposal within 50 m, even if the recorded centre has no valid sounding. Thus 110 regional records are eligible here, compared with **108 covered and detected** in the [original benchmark](REGIONAL.md). These conditional denominators exclude misses. Resample entire survey groups with at least one eligible target 50,000 times with replacement, recomputing the difference in pooled percentages each time.

| Test | Eligible | Original | Trees | Gained / lost | Central 95% of resampled change, percentage points |
|---|---:|---:|---:|---:|---:|
| [16 legs, leave one leg out](results/cross-comparison.csv) | 110 | 73 | 74 | 5 / 4 | −4.95 to +7.92 |
| [59 separate regional legs](results/regional-comparison.csv) | 110 | 92 | 91 | 4 / 5 | −7.14 to +4.84 |

When requiring 100 m between reviewed centres, the original and learned rankings recover 73 and 75 in the first group, 92 and 89 in the second. A survey split leaves some spatial overlap. The resampling describes sensitivity to the mix of surveys and cannot capture all regional dependence.

## Two-sided relief

Try a separate geometric test on up to 40 original proposals per survey. For each, evaluate **7,776 profiles** using 36 orientations, eight lengths from 20 to 190 m, three length-to-width ratios and nine offsets. Sample 15 cross-sections at nine positions each. Score positive, sustained relief above both flanks, with penalties for variation along the axis and for a rough background. Use the best fit. Also test a combination of this score and the original score divided by one plus the local median gradient in units of 0.1 m per pixel.

Only targets represented in the first 40 can be recovered. Each method still reviews at most ten components.

| Test | Profiles fitted to proposals | Eligible | Original | Two-sided | Combined |
|---|---:|---:|---:|---:|---:|
| [12 extension legs](results/extension-shortlist.csv) | 480 | 72 | 62 | 37 | 48 |
| [59 regional legs](results/regional-shortlist.csv) | 2,226 | 98 | 92 | 68 | 84 |

The profile score loses 24 regional targets without gaining any. A long symmetrical ridge can meet the shape test, whereas fragmented wrecks may show only one high point. Both methods are exploratory. Better recovery on known sites alone would still leave the precision for genuinely unlisted sites unknown.

## Run

Use the [main environment](README.md), plus scikit-learn for the tree comparison. With a fresh cache, the first command after installation processes the original 75 surveys serially. Allow over 75 minutes. The remaining steps reuse local files.

```sh
.venv/bin/python -m pip install --no-cache-dir -r requirements-ml.txt
.venv/bin/python rebuild.py initial
.venv/bin/python likeness.py cross
.venv/bin/python likeness.py regional
.venv/bin/python profiles.py regional
.venv/bin/python test_profiles.py initial
```
