# Comparison specified before fitting

Use eight *C. elegans* reconstructions in Witvliet et al. Dataset 1 is hatching, datasets 2–4 are later L1, dataset 5 is L2, dataset 6 is L3, and datasets 7 and 8 are different adults. Each reconstruction is a different worm.

## Population and outcome

Use the authors’ named, in-brain neurons. Intersect the six larval contact-matrix rosters with the nonzero-length skeleton rosters of both adults. Require positive physical contact in dataset 1, exclude self-connections, and require zero directed chemical synapses from the source to the target in dataset 1. The reverse direction may already be connected. A missing matrix endpoint is unobserved. A zero entry for two observed endpoints means zero measured contact. Count each distinct presynaptic site once per distinct postsynaptic neuron. Release a row for every eligible ordered pair. The primary outcome requires a directed connection in both adults. Repeat with two distinct sites required in each adult.

## Models and evaluation

The early baseline includes birth contact area, anatomical classes of source and target, ordered functional types, directed and reverse site counts in dataset 2, reverse sites at birth, and neuronal output and input totals at birth. The matched-horizon baseline additionally includes the number of datasets 3–6 with a directed or reverse synapse and the corresponding total counts. Add one variable to each baseline: the number of larvae in datasets 2–6 with any measured contact. Use regularized logistic regression, standardized numeric features and one-hot classes. Tune regularization on mean inner-fold average precision only. Keep both directions and all combinations of left/right members of an unordered homolog-family pair in one group. Use five outer and four inner folds. Pool out-of-fold probabilities for precision–recall curves and average precision. Compare models on identical folds and rows.

The incremental difference for the one-site adult label against the early baseline is the main comparison. The matched-horizon baseline asks whether contact adds information when later larval synapses are known. Both comparisons at both thresholds are reported regardless of sign. Resample endpoint homolog families with replacement, applying the same draws to both models. Report paired 95% percentile intervals and state whether fits are fixed or refitted. A fixed-prediction interval conditions on these specimens and estimated scores. It cannot quantify adult-to-adult sampling variability.

Additional model families, split seeds, birth-absence definitions, size adjustment, longitudinal horizons and external validation are sensitivity analyses. All estimates apply to anatomical connectivity in the reconstructed nerve ring and ventral ganglion. A measured zero does not establish anatomical absence everywhere in a worm.
