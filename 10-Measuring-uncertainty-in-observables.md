## Bootstrapping
In bootstrapping a percentage (for example 90%) of trajectories are selected with replacement (so you can pick the same trajectory two or more times) then constructing an MSM   
This is repeated some number of times (for example 100)
This gives 100 transition matrices that all could have created the raw trajectories
the standard deviation for a property of interest can then be calculated extracting that property from the 100 transition matrices

## Bayesian MSM

 Sparse prior - centers the posterior around the maximum likelihood estimator   
ie. if in the count matrix C<sub>ij</sub> is 0 then in the prior P<sub>ij</sub> will be 0