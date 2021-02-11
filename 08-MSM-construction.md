## What do you get from an MSM
![four well](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/msm/four_well_text.png)

## Counting transition with a Sliding window
sliding window - A trajectory of length T will have 𝑇−𝜏 counts at time indexes   
(0→𝜏),(1→𝜏+1),...,(𝑇−𝜏−1→𝑇−1)   
- maximizing the number of transitions which minimizes statistical error   
- maximizes the change of a fully connected MSM
- autocorrelations can cause systematic error
- recommended when making final MSM

sample - A trajectory of length T will have 𝑇/𝜏 counts at time indexes   
(0→𝜏),(𝜏→2𝜏),...,(((𝑇/𝜏)−1)𝜏→𝑇)
- minimizes the number of transitions which maximizes statistical error
- minimizes the change of a fully connected MSM
- greatly reduces autocorrelations can cause systematic error
- recommended when calculating error or uncertainty

effective counts - Uses a sliding window but reduces the weights of each Count by the Statistical inefficiency (1 + 2*Damped autocorrelation time)   
http://publications.imp.fu-berlin.de/1699/1/autocorrelation_counts.pdf   
- best of both worlds
- maximizes the change of a fully connected MSM
- greatly reduces autocorrelations can cause systematic error
- recommended when making Bayesian MSMs

## Estimators
### Maximum liklihood

![max like](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/msm/max_like.png)

introduced in:   
Prinz et al. Markov models of molecular kinetics: Generation and validation. The Journal of Chemical Physics 134, 174105 (2011); https://doi.org/10.1063/1.3565032

### Row normalized counts

Bowman GR Zimmerman MI, Porter JR, Sun X, Silva RR. Choice of Adaptive Sampling Strategy Impacts State Discovery, Transition Probabilities, and the Apparent Mechanism of Conformational Changes. J Chem Theory Comput. 2018. https://doi.org/10.1021/acs.jctc.8b00500

JR Porter, Maxwell I Zimmerman, Gregory R Bowman. Enspara: Modeling molecular ensembles with scalable data structures and parallel computing. The Journal of Chemical Physics. 2019. https://doi.org/10.1063/1.5063794

often used in conjunction with:    
 1/N_clusters pseudo-count, no detail balance, no ergodic trimming

Is like starting with a flat landscape where everything is connected, each count digs down in the energy landscape

has shown more accurate and less noisy populations and kinetics on a model system

### Transpose

Uses a direct symmetrization of the expected number of counts

### Bayesian estimator

estimates a distribution of transition matrices instead of a single transition matrix using Metropolis Markov chain Monte Carlo

## OOM Theory
OOM reweighing uses observable operator model (OOM) theory to derive an unbiased estimator for the MSM transition matrix that corrects for the
effect of starting out of equilibrium, even when short lag times are used

Feliks Nüske, Hao Wu, Jan-Hendrik Prinz,  Christoph Wehmeyer, Cecilia Clementi, and  Frank Noé. Markov state models from short non-equilibrium simulations—Analysis and correction of estimation bias. J. Chem. Phys. 146, 094104 (2017); https://doi.org/10.1063/1.4976518

