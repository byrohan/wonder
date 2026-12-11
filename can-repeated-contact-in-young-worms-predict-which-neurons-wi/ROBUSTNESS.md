# Follow-up analysis plan

The initial one-site, early-baseline lower confidence limit is close to zero. The following checks will quantify sources of uncertainty that the first four fixed-prediction intervals leave open.

- Repeat the fixed-score endpoint-family bootstrap with 100,000 draws. Report Monte Carlo order-statistic uncertainty for the percentile limits.
- Refit the complete analysis after resampling endpoint families. Hold the original nested group splits fixed, repeat scaling and penalty selection in each training fold, and recompute held-out AP on the sampled families. Report all four comparisons. Use 500 prespecified replicates, with a unit-weight test against the original predictions.
- Test sensitivity to fold choice, availability of synaptic evidence, nonlinear relationships with birth area, the strictness of the birth-absence rule, and how large a contact must be to count.
- Evaluate generalization with entire endpoint families excluded from training. Apply frozen internal scores to a separate adult reconstruction when the release provides interpretable directed chemical annotations and a roster check.

All follow-ups are descriptive sensitivity analyses for the same published cohort. Report gains and losses, denominators, sampling units and limits of each comparison.
