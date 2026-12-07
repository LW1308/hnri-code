# An indicator for human-nature relationship constructed from public bird-watching reporting events

This repository contains R code for preparing spatio-temporal bird observation event data and covariates (bias), fitting Bayesian spatio-temporal models using INLA/inlabru, and producing indicators, figures, and tables for an associated manuscript.

The study concerns bird observation activity in Sweden and its potential use in developing indicators related to human-nature relationships. 

## Repository structure

- `R/`: Reusable R functions
- `scripts/`: Analysis scripts for data preparation, modelling and comparison, and post-processing
- `data/`: Directories for raw, interim, and processed data; data files are not currently included
- `renv/`: Information of environments for computation(local, not including installed package files)

## Analysis workflow
The scripts written in `scripts/` should be run in numerical order from 00xx to 04xx. This process will produce the results shown in the manuscript. 

## Data files
Data files are not currently included in `data/` due to different reasons. The README.md file within its subdirectories provides additional information.

## Computational environment and reproducibility
### Original computation
The analyses underlying the manuscript were performed on a Linux server. *For some unknown reasons, the used (experimental) INLA package could not be properly used on authors' Windows platform.(will lead to errors) But this won't affect other scripts on Windows.*  

The same codebase was used in two environments:

- Linux server: all computational analyses and some figure generation.
- Local Windows computer: additional figure generation.

The root `renv.lock` records the local R package environment. The lockfile copied from the Linux server is preserved separately as `docs/environment/linux-renv.lock`. 

Server and local environment records are provided in [`docs/environment/`](docs/environment/):
- `linux-renv.lock`: the lockfile copied from the server project
- `linux-session-info.txt`: server system and R session information recorded when the environment information was collected.
- `linux-installed-packages.csv`: packages installed in the server environment at the time of collection.
- `local-session-info.txt`: local Windows R session information.

The collected server records have not been independently verified against the environment actually used for the original analyses. Not every package collected is necessarily used in the analyses.

### Numerical reproducibility
Floating-point arithmetic and parallel numerical computation can produce differences between repeated model fits. Exact numerical identity(for example WAIC) across runs or computing environments is therefore not guaranteed. However, differences in model summaries or model-comparison criteria should not automatically/simply be attributed to threading. *`R/utils_io.R` helps to save results within one same workflow run to keep reproducibility, in case one wants to go back while one operates in a workflow run.*

## Documentation to complete before public release
- Double check the comments in the scripts
- ADD Licenses.

