# Welcome to the msm-best-practices wiki!
## MSM Construction: Theory and best practices

This will complement the pyEMMA tutorials and some things covered there will not be covered here  
Before starting please look at the pyEMMA tutorials at:  
[http://emma-project.org/latest/tutorial.html](http://emma-project.org/latest/tutorial.html)

opinions which are not yet strongly supported by the literature or antidotal evidence will be marked by initials  
JGP - Jason G. Pattis

# Outline
1. Introduction
   - MSM's What are they?
   - MSM's What are the benefits
   - MSM construction: an overview
   - python basics and tricks to make things easier
2. Featurization
   * Common choices for folding or conformational change
   * Common choices for binding
   * Finding and counting binding events  
3. Feature reduction
4. Feature Selection
5. Dimensionality reduction
   * How many tica components should I use?
   * Eigenvector scaling
   * Other options
6. Clustering
   * Statistical error vs discretion error
7. MSM construction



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

## python basics and tricks to make things easier

### loading folding@home trajectories into python

### Using dictionaries to label trajectories 

# Featurization
   * Definition - Internal coordinates used to measure conformational change of interest
   * Why not use raw Cartesian coordinates?
      * Large errors can be caused by poor alignment of raw coordinates
      * It’s extremely difficult to capture both a global and local conformational change at the same time; you must align to one or the other
         * Especially true on larger conformational changes like folding

```python
import pyemma.coordinates as coor

feat = coor.featurizer(pdb)
CA_CB = feat.select(f'name == CA or name == CB')
feat.add_distances(feat.pairs(CA_CB, excluded_neighbors=3))
dist_data = coor.source(files, features=feat)
```

## Featurization: Common choices for folding or conformational change
   * Pairwise distances between alpha and beta carbons
      * Including beta carbons captures parallel to antiparallel beta sheet transitions
      * Downside – pairwise distances gives an unusably large number of features on larger proteins


