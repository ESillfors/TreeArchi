# TreeArchi 0.2.0

* Use backward BIC with independent term deletion, keeping only the size control fixed.
* Report local effects with conditional confidence intervals, cell counts and original reference values. Save optional model audits separately.
* Review distributions, correlations, PCA and mathematical constraints in Decision 1. Record size controls in Decision 2.
* Compare groups and trimming scenarios using selected terms. Explore optional interactive PCA views and local effect or prediction surfaces.
* Assess selection stability with repeated subsampling and matched-sample BIC comparisons.
* Set random_effect_var to NULL for ordinary linear models in fitting, group comparisons, sensitivity analysis and subsampling. Genus remains the default random intercept.
* Choose log_vars explicitly in all four workflows. The console lists the logged and unlogged model variables.
* Use run_treearchi_bootstrap() to estimate 95% and 99% intervals from the same 2,000 resamples with the selected terms held fixed.
* Report continuous correlations and mark declared dependencies without correlation cutoffs.
* Add the illustrated three-stage guide to the README and Getting Started vignette.
