# About scripts

The scripts are labeled in a specific sequence. The folders' names begin with (left pad) numbers, which show the sequence naturally. They indicate the sequence of running scripts to reproduce the results in the article.

Here is a *[planned]* directory list of numbers in names. 
- 00; Everything about data wrangling, preparation of data for model fitting. 
- 01; Preliminary experiments of model fitting, in order to choose the specification of spatial random effect and temporal random effect. It is based on the 'reduced' covariate set and ZINB distribution family.
- 02; Model fitting, at this stage the model fitting is for future analysis and comparison. The models fitted at this step will be saved into 'outputs/models/'.
- 03; Analysis and comparison, the scripts recorded in this folder are used to generate figure and table outputs. This contains comparison, validation, and other analysis.
- 04; This folder contains miscellaneous results displayed in the model. **This folder does not really need the result of model fitting, it is generally used to make data description. However, 00 is still needed.**
- E; This folder contains experiments/tests along the way. They do not directly generate results used in the paper. *Hopefully* it is deleted eventually before repo becomes public. 

## Issues left
0004 began using a dynamic directory, this should be propagated to other scripts at a proper time.