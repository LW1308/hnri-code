############################################
# 0304_residual_evaluation.R
# 
# This does not rely on 0301 
# inlabru::generate() will be called again here
# 
# This is to realize the residual test suggested.
# Pearson residuals. Here specifically some points need clarifying.
#
# \hat{\mu}_{s,t} is here interpreted as the approximation
# of posterior mean value of counts at unit (s,t) under
# family = 0nbinomial. Technically the approximation here is calculated by averaging 
# samples of posterior mean value \mu_{s,t}, each of which is formed, 
# with respect to the corresponding theoretical formula of 0nbinomial, by
# one set of (hyper)parameter samples drawn from the joint posterior   
# distribution approximated from the selected fitted model.
#
# The same principle (making use of one set of (hyper)parameter samples to evaluate 
# the theoretical formula to obtain the targeted value's one sample, then averaging across these
# samples of target) is also applied to
# the denominator of the residual. Var(Y_{s,t}|\hat{\mu}_{s,t}) to be specific.
#
# Plots are generated and saved.
# Some valuable (interim) results are saved for possible future/reproducing the result. 
###########################################




































