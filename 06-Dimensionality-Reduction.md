# Dimensionality Reduction

## TICA
Uses a covariance matrix and a time-lagged covariance matrix to find the most slowly de-correlating degrees of freedom   

papers:   
Schwantes, C. R., & Pande, V. S. (2013). Improvements in Markov State Model Construction Reveal Many Non-Native Interactions in the Folding of NTL9. Journal of Chemical Theory and Computation, 9(4), 2000–2009. http://doi.org/10.1021/ct300878a

Perez-Hernandez, G., Paul, F., Giorgino, T., De Fabritiis, G., & Noé, F. (2013). Identification of slow molecular order parameters for Markov model construction. The Journal of Chemical Physics, 139(1), 015102. http://doi.org/10.1063/1.4811489   

![tica vs pca](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/tica/tica_vs_pca.png)

### How much better is my model when I use tica?
<p align="center">
   <img src="https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/tica_better_on_gmrq.png" width="650">   
</p>

On folding, Sometimes it's much better, sometimes it's similar to PCA or no dimensionality reduction, but it's never worse

Brooke E. Husic, Robert T. McGibbon, Mohammad M. Sultan, and Vijay S. Pande. Optimized parameter selection reveals trends in Markov state models for protein folding. The Journal of Chemical Physics 145, 194103 (2016). http://dx.doi.org/10.1063/1.4967809

### Problems with TICA
<p align="center">
   <img src="https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/tica_reversibly.png" width="650">   
</p>

Short non equilibrium trajectories can cause TICA to miss slow degrees of freedom that do not contain transitions in both directions   

Hao Wu, Feliks Nüske, Fabian Paul, Stefan Klus,  Péter Koltai, and  Frank Noé. Variational Koopman models: Slow collective variables and molecular kinetics from short off-equilibrium simulations. J. Chem. Phys. 146, 154104 (2017); https://doi.org/10.1063/1.4979344

## VAMP
Variational approach for learning Markov processes (VAMP) dimensionality reduction   
Uses a covariance matrix and a time-lagged covariance matrix but uses a single value decomposition instead of an eigenvalue and eigenvector decomposition   
allows for identification of equilibrium and non-equilibrium motions

pyEmma manual has a great summary of the math: http://www.emma-project.org/latest/api/generated/pyemma.coordinates.vamp.html#pyemma.coordinates.vamp

Noe lab says VAMP should be a complete replacement for TICA   
I have had mixed results. Great if you have binding trajectories without unbinding. But it might pull out noise as rare events (JGP)   

theory paper:   
Wu, H. and Noe, F. 2017. Variational approach for learning Markov processes from time series data. https://arxiv.org/abs/1707.04659

example on non-equilibrium system:   
Fabian Paul, Hao Wu, Maximilian Vossel,  Bert L. de Groot, and  Frank Noé. Identification of kinetic order parameters for non-equilibrium dynamics. J. Chem. Phys. 150, 164120 (2019); https://doi.org/10.1063/1.5083627

example for feature selection:   
Martin K. Scherer,  Brooke E. Husic1,  Moritz Hoffmann,  Fabian Paul,  Hao Wu, and  Frank Noé. Variational selection of features for molecular kinetics. J. Chem. Phys. 150, 194108 (2019); https://doi.org/10.1063/1.5083040

## Other options
Principal component analysis (PCA)
   - Finds the highest variance degrees of freedom
   - Will find large variance loop motions over slow motions in structurally ordered regions   

Spectral Gap optimization of Order Parameters (SGOOP)   
   - estimates the best combination of features, as quantified by a maximum path entropy estimate of the spectral gap for dynamics viewed as a function of that CV
   - fallows the variational principal
   - works on reweighted metadynamics data
   - works on non-equilibrium data (like Tiwary method (one directional) metadyanimacs
   - original derivation (and currently available code) only gives back one CV   

paper: Pratyush Tiwary and B. J. Berne. Spectral gap optimization of order parameters for sampling complex molecular systems. PNAS. 2016 https://doi.org/10.1073/pnas.1600917113   
Zachary Smith, Debabrata Pramanik, Sun-Ting Tsai, and Pratyush Tiwary. Multi-dimensional spectral gap optimization of order parameters (SGOOP) through conditional probability factorization. J. Chem. Phys. 149, 234105 (2018); https://doi.org/10.1063/1.5064856   
code: https://github.com/tiwarylab/SGOOP

VAC-Metadyanmics
   - rescale the accelerated time from a metadynamics simulation back to equilibrium in order to perform TICA

paper:   
James McCarty and Michele Parrinello. A variational conformational dynamics approach to the selection of collective variables in metadynamics. J. Chem. Phys. 147, 204109 (2017); https://doi.org/10.1063/1.4998598

binding example:   
Z. Faidon Brotzakis and Michele Parrinello. Enhanced Sampling of Protein Conformational Transitions via Dynamically Optimized Collective Variables. J. Chem. Theory Comput. 2019, 15, 2, 1393–1398. https://doi.org/10.1021/acs.jctc.8b00827

Some non-linear and  machine learning dimensionality reduction techniques like:   

DMD, TICA, AMUSE, Ulam's method, EDMD, kernel EDMD, generator EDMD, SINDy, kernel PCA, kernel CCA, CMD, SEBA   

can be found here: https://github.com/sklus/d3s
maintained by Stefan Klus

## Eigenvector scaling
scaling the eigenvectors output by tica weights the importance of each dimension
### Kinetic Map
kinetic distance metric for irreducible Markov processes that quantifies how slowly molecular conformations interconvert   
The eigenvectors are scaled by the eigenvalues:   
![km scaling](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/km_scaling.png)

The kinetic map is a new set of coordinates in which data points x have been transformed such that their Euclidean distance corresponds to their diffusion distance   
Defined as:   
![kinetic map eq](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/kinetic_map_eq.png)

using kinetic map increases the accuracy of clustering which allows using shorter MSM lag times and improves model quality

<p align="center">
   <img src="https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/improves_timescales.png" width="450">   
</p>

downside: it is sensitive to choice of tica lag time

paper:   
Frank Noé and Cecilia Clementi. Kinetic Distance and Kinetic Maps from Molecular Dynamics Simulation. J. Chem. Theory Comput. 2015, 11, 10, 5002–5011. https://doi.org/10.1021/acs.jctc.5b00553

### Commute map
the commute time, or round-trip time between pairs of states   

<p align="center">
   <img src="https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/commute_map_image.png" width="450">   
</p>

similar to kinetic map except   
- calculate forward and reverse times separately then average
- integrate over lag time, decreasing the dependency on a good choice of tica lag time

![commute map is better](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/commute_map_is_better.png)
 
commute map
- increases the kinetic variance captured by the same number of tica components
- increases the implied timescale meaning it improved the quality of the model
- works well with a larger range of tica lag times

when running tica, use commute map   

paper:   
Frank Noe, Ralf Banisch, and Cecilia Clementi. Commute Maps: Separating Slowly Mixing Molecular Configurations for Kinetic Modeling. J. Chem. Theory Comput. 2016, 12, 11, 5620–5630. https://doi.org/10.1021/acs.jctc.6b00762

using commute map:
```python
tica = coor.tica(data=data, lag=10, kinetic_map=False, commute_map=True, var_cutoff=0.9)
```
commute map does not currently work with vamp   
when using vamp use kinetic map(km)
```python
vamp = coor.vamp(data=data, lag=10, scaling='km', dim=0.9)
```
## What tica lag time should I use?
When using commute map, tica lag time makes very little impact on VAMP2 score

<p align="center">
   <img src="https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/lag_dihedrals.png" width="450">   
</p>

<p align="center">
   <img src="https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/lag_distances.png" width="450">   
</p>

model selection for 1 millisecond of STED8 dynamics shows
- Commute map does better than kinetic map
- when using commute map tica lag time makes very little difference

Shi Chen, Rafal P Wiewiora, et al. The dynamic conformational landscape of the protein methyltransferase SETD8. eLife 2019;8:e45403. https://doi.org/10.7554/eLife.45403

if using vamp with kinetic map, select vamp lag time by using VAMP2 score on MSM

## How many tica components should I use
The Noe lab preferred method is to use the number of tica components that capture 95% of the kinetic variance   
This should be thought of as the amount of kinetic information that a tica component, vamp component, or MSM component describes

The total kinetic variance of a system can be calculated as: (from kinetic map paper)   
![tot kin var](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/total_kinetic_variance.png)

Next the cumulative kinetic variance of the first k components can be calculated as:
![cum var](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/cumlative_kinetic_variance.png)

this can be calculated and plotted in pyemma by using tica.cumvar:
```python
tica = coor.tica(data=data, lag=10, kinetic_map=False, commute_map=True)
cumlative_kinitic_variance = tica.cumvar

#or with vamp
cumlative_kinitic_variance = vamp.cumvar
```

<p align="center">
   <img src="https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/dimentionality_reduction/fdiskinetic_variance_plot.png" width="450">   
</p>


example from tica on Sars-Cov-2 main protease filtered Ca distances   
red line 85% orange line 90% yellow line 95%   
The elbow here is closer to 90%
I have found using fewer tica components reduces noise (JGP)

to use this in pyemma   
with tica use var_cuttof:   
```python
tica = coor.tica(data=data, lag=10, kinetic_map=False, commute_map=True, var_cutoff=0.9)
```
with vamp use dim set to less than one (interprets as a percentage)
```python
vamp = coor.vamp(data=data, lag=10, scaling='km', dim=0.9)
```

## Sparse TICA
Can help make your TICA components easier to interpret but, has not been used much recently

Litzinger, F., Boninsegna, L., Wu, H., Nüske, F., Patel, R., Baraniuk, R., et al. (2018). Rapid Calculation of Molecular Kinetics Using Compressed Sensing. Journal of Chemical Theory and Computation, 14(5), 2771–2783. [http://doi.org/10.1021/acs.jctc.8b00089](http://doi.org/10.1021/acs.jctc.8b00089)

McGibbon, R. T., Husic, B. E., & Pande, V. S. (2017). Identification of simple reaction coordinates from complex dynamics. The Journal of Chemical Physics, 146(4), 044109–16. [http://doi.org/10.1063/1.4974306](http://doi.org/10.1063/1.4974306)

### Nystrom Tica
very similar to sparce tica, implemented in pyEmma but left out of docs    
 Nystrom tica is an approximation for the generalized eigenvalue problem the covariance matrix is made in pieces and therefor doesn't require the same amount of RAM as regular tica and can also reduce the number of features used in the output   
   * totorial: https://github.com/vvoelz/msm-best-practices/blob/main/Nystrom_tica_tutorial.ipynb      

Florian Litzinger, Lorenzo Boninsegna, Hao Wu, Feliks Nüske, Raajen Patel, Richard Baraniuk, Frank Noé, and Cecilia Clementi Journal of Chemical Theory and Computation (2018) 14 (5), 2771-2783 [http://doi.org/10.1021/acs.jctc.8b00089](http://doi.org/10.1021/acs.jctc.8b00089)

## Plotting

My tica plot examples:   
https://github.com/jgpattis/Desres-sars-cov-2-apo-mpro/blob/master/tica_plot_06.py

https://github.com/jgpattis/Desres-sars-cov-2-apo-mpro/blob/master/pull_out_structure_08.py

## What motion is this tica component I'm looking at??

```python
def print_corr(tica, feat, ic=0, num=20, save=False, outname=None):
  ''' helpful printing function for finding correlations between features and tICs
  .. math::
  \mathbf{Corr}(X_i - \mu_i, \mathbf{\theta}_j) = \frac{1}{\sigma_{X_i - \mu_i}}\sum_l \sigma_{(X_i - \mu_i)(X_l - \mu_l} \mathbf{U}_{li}
  INPUTs
  tica: a pyemma tica object
  feat: a pyemma featurizer object with a featurizer.describe() method
  ic: Independent component index to find correlations to
  num: number of top features to print
  save: save to file or just print. Boolean
  outname: name of output file
  OUTPUT
  Feature label
  correlation value from correlation matrix
  feature index
  '''
  top = np.argsort(np.absolute(tica.feature_TIC_correlation[:,ic]))[::-1]
  out = [(feat.describe()[top[i]], tica.feature_TIC_correlation[:,ic][top[i]], top[i]) for i in range(num)]
  if save==True:
    np.savetxt(f'{outname}.txt', out)
  print('Feature Label    Correlation   Feature index')
  for line in out: print(line)
```