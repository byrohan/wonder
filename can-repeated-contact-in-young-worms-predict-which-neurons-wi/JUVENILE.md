# Training with larval outcomes only

Can an agent predict adult wiring without using any adult record to train or tune its models? We froze out-of-fold scores trained exclusively on D1–D6 before running the adult evaluation script. The [separate input manifest](juvenile-sha256.json) lists the only files required by the training script. The adult outcomes of this cohort were already known from the original study here. This is an exploratory holdout from model fitting.

Predictors come from D1–D4. Each training label requires a directed chemical connection in both D5 and D6, at one or two sites per specimen. The baseline includes the same anatomical terms, birth contact area and early synapse features as the main experiment. The matched baseline uses chemical measurements through D4. Two separate models add the count of D2–D4 specimens with positive contact area or area exceeding 0.1 square micrometres. The larger threshold was suggested by the original adult-trained sensitivity comparison.

Nested splits group both directions of a neuron pair and its bilateral homologs. Only larval outcomes determine the strata, regularization and fits. Every score assigned to a pair comes from training without its homolog-pair group. The [frozen file](results/juvenile-only-predictions.csv.gz) has SHA-256 `aff3fa35e4ddb4d82ad20739e323138f80664c8f1bea27378c18294854ca47cb`.

Run `.venv/bin/python juvenile_predict.py` to train and freeze predictions. Run `.venv/bin/python juvenile_score.py` separately to score the file against D5/D6, D7/D8 and two annotations of N2U. The latter uses the published outcome tables in this folder. The rankings have different training and evaluation targets, so average precision evaluates their ordering.
