# Article name (tba)

This repository contains R code for preparing spatio-temporal birding sampling event data, covariates, fitting Bayesian models (with *inlabru*), and generating outputs for the article project.

The article, together with this repository, is based on the author's master thesis project. 

## Structure

- 'R/': reusable R functions
- 'scripts/': ordered analysis scripts
- 'data/': raw, interim, and processed data folders, for license reasons now it is empty. See README files within each folder for details.
- 'outputs/': generated figures, tables, and fitted model related outputs

## Reproducibility

Package versions will be recorded with 'renv'.

There exists one minor problem in reproducibility in this project. Due to the thread assignment used by INLA, even if the model is structured in the same way and fitted with the same dataset, the results (summary of DIC/WAIC can be one aspect to observe this) of each model can be different. 
**[My understanding]** Each time the model is fitted, the sequence for threads finishing their computation can be different. In the floating point calculation the associative law of addition will fail, which lead to this problem in reproducibility.

