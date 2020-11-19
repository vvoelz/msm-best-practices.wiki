## Bootstrapping
In bootstrapping a percentage (for example 90%) of trajectories are selected with replacement (so you can pick the same trajectory two or more times) then constructing an MSM   
This is repeated some number of times (for example 100)
This gives 100 transition matrices that all could have created the raw trajectories
the standard deviation for a property of interest can then be calculated extracting that property from the 100 transition matrices

## Bayesian MSM
Gives Transition Matrices that could have created the raw data by:   

sampling the posterior using a Metropolis within Gibbs MCMC algorithm with adapted proposal probabilities for each Gibbs sampling step while enforcing reversibility. For efficiency reasons, transition matrix elements (i, j) for which no forward or backward transition counts have been observed can be neglected in
the sampling algorithm. 

Sparse prior - centers the posterior around the maximum likelihood estimator   
ie. if in the count matrix C<sub>ij</sub> is 0 then in the prior P<sub>ij</sub> will be 0

Philipp Metzner, Frank Noé, and Christof Schütte. Estimating the sampling error: Distribution of transition matrices and functions of transition
matrices for given trajectory data. Phys. Rev. E 80, 021106 (2009). https://doi.org/10.1103/PhysRevE.80.021106

Benjamin Trendelkamp-Schroer, Hao Wu, Fabian Paul, and Frank Noé. Estimation and uncertainty of reversible Markov models. J. Chem. Phys. 143, 174101 (2015); https://doi.org/10.1063/1.4934536