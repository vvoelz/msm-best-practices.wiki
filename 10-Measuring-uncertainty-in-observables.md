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

using this:
```python
import pyemma.msm as msm

bmm = msm.bayesian_markov_model(dtrajs, lag, reversible=True, count_mode='effective', nsamples=200, conf=0.95, dt_traj='10 ps', show_progress=True)

## or for implied timescale plot

its = msm.its(dtrajs, lags=50, nits=7, reversible=True, connected=True, weights='empirical', errors='bayes', nsamples=200)

from pyemma.plots import plot_implied_timescales

fig, ax = plt.subplots()
plot_implied_timescales(its, ax=ax, show_mle=True, show_mean=True, xlog=False, ylog=True, confidence=0.95, units='us', dt=0.00001)
fig.savefig(f'implied_timescale_50.pdf')
```

![Bayesian error](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/msm/baysian_error.png)
