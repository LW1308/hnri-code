# An indicator for human-nature relationship constructed from public bird-watching reporting events

This repository contains R code for preparing spatio-temporal bird observation event data and covariates (bias), fitting Bayesian spatio-temporal models using INLA/inlabru, and producing indicators, figures, and tables for an associated manuscript.

The study concerns bird observation activity in Sweden and its potential use in developing indicators related to human-nature relationships. 

## Repository structure

- `R/`: Reusable R functions
- `scripts/`: Analysis scripts for data preparation, modelling and comparison, and post-processing
- `data/`: Directories for raw, interim, and processed data; data files are not currently included
- `outputs/`: **NOT INCLUDED YET**
- `renv/`: **NOT COMPLETED YET** Information of environments for computation

## Analysis workflow
The scripts written in `scripts/` should be run in numerical order from 00xx to 04xx. This process will produce the results shown in the manuscript. 

## Data and saved outputs
### Data files
**Data files are not currently included in `data/` yet.** The README.md file within its subdirectories provides additional information.

**An inventory of data sources, versions or extraction dates, access procedures, and dataset-specific redistribution conditions remains to be completed.**
### Saved outputs
**NOT INCLUDED YET, WILL BE INCLUDED IF NECESSARY.**

## Computational environment and reproducibility
### Original computation
The analyses underlying the manuscript were performed on a Linux server. *For some unknown reasons, the used (experimental) INLA package could not be properly used on authors' Windows platform.(will lead to errors) But this won't affect other scripts on Windows.* 

**LUHAO WILL LATER RECORD THE IMPORTED ENVIRONMENT BOTH ON THE SERVER AND WINDOWS LOCALLY**
### Numerical reproducibility
Floating-point arithmetic and parallel numerical computation can produce differences between repeated model fits. Exact numerical identity(for example WAIC) across runs or computing environments is therefore not guaranteed. However, differences in model summaries or model-comparison criteria should not automatically/simply be attributed to threading. *`R/utils_io.R` helps to save results within one same workflow run to keep reproducibility, in case one wants to go back while one operates in a workflow run.*

## Documentation to complete before public release
- Double check the comments in the scripts
- Document data sources, access arrangements, and redistribution conditions
- check OUTPUTS(if, which) and renv(Linux, Windows)
- Fill in all readme files
- ADD Licenses.

