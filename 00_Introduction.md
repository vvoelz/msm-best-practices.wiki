# Introduction
## Markov State Models: what are they?
   * A model for dynamics of a system using probabilistic jumps between a set of conformational states, where each jump only depends on where you are now and not where you have been   
   
![msm network](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/intro/ntl9_network_voelz.png)   
*Kinetic network of NTL9 folding, Voelz et al. JACS. 2010.*

## Markov State Models: what are the benefits?
   * Allows you to combine large numbers of simulations into one model (large numbers of trajectories are a more efficient way to sample compared to a single trajectory)   
   * Gives you both thermodynamics and kinetics   
   * Kinetic network can show you pathways, barriers, and bottlenecks   
   * They are easy to interpret: eigenvectors show you the slowest motions ranked in order and the corresponding eigenvalues give the implied timescales of these motions   

## Typical Steps:
1. Featurize
2. Dimensionality reduction
3. Cluster
4. Form MSM
   * Count transitions between states
   * Form transition probability matrix
   * Determine eigenvalues and eigenvectors of transition matrix
5. Lumping
6. Observables, transition pathways, metastable sets

![steps](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/featurization/steps_traj_to_msm_husic.png)   
*Going from trajectories to observables, Husic and Pande. JACS. 2018*   

![funnel](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/featurization/steps_funnel.png)   
*Typical steps of determining a MSM state; which in general should help you funnel down to one state label, reducing the descriptors used to quantify the conformational change at each step, Harrigon et al. Biophysical Journal. 2017*

## Python basics and tricks to make things easier

### Loading folding@home trajectories into python

### Using dictionaries to label trajectories 
