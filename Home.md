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
   * TICA
   * VAMP
   * Other options
   * How many tica components should I use?
   * Eigenvector scaling
   * What tica lag time should I use?
6. Clustering
   * Statistical error vs discretion error
7. MSM construction
8. lumping
9. Measuring uncertainty in observables
   * bootstrapping
   * Bayesian MSMs
10. Advanced topics
   * Hidden Markov models
   * TRAM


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

# Featurization
   * Definition - Internal coordinates used to measure conformational change of interest
   * Why not use raw Cartesian coordinates?
      * Large errors can be caused by poor alignment of raw coordinates
      * It’s extremely difficult to capture both a global and local conformational change at the same time; you must align to one or the other
         * Especially true on larger conformational changes like folding

## Featurization: Common choices for folding or conformational change
   * Pairwise distances between alpha carbons
   * Pairwise distances between alpha and beta carbons
      * Including beta carbons captures parallel to antiparallel beta sheet transitions
      * Downside – pairwise distances gives an unusably large number of features on larger proteins

example of Pairwise distances between alpha and beta carbons
```python
import pyemma.coordinates as coor

pdb = 'my_starting_frame.pdb' # can also be .gro or anything else mdtraj will read
feat = coor.featurizer(pdb)
CA_CB = feat.select(f'name == CA or name == CB')
feat.add_distances(feat.pairs(CA_CB, excluded_neighbors=3))
dist_data = coor.source(files, features=feat)
```

   * Filtering out pairs of residues who never come close to each other or that never change can reduce the number of features

```python
dis_cutoff = 1.2 # 1.2 nm
std_cutoff = 0.03 # nm

data_cat = np.concatenate(dist_data)

min_dist = traj_cat_pair.min(axis=0)
std_dist = traj_cat_pair.std(axis=0)

new_dists = np.where((min_dist < dis_cutoff) & (std_dist > std_cutoff))[0]
print('new distances size:', new_dists.shape)

out = np.zeros((len(new_dists), 2), dtype=np.int16)
label = feat.describe()
for i,j in enumerate(new_dists):
    tmp = label[j].split()
    out[i,0] = int(tmp[4])
    out[i,1] = int(tmp[10])

with open(outfile +'.npy','wb') as handle:
    np.save(handle, out)
    
dist_inds = np.load(open("outfile.npy","rb"))
feat1 = coor.featurizer(pdb)
feat1.add_distances(dist_inds)
```

More folding featurizations defined here [https://github.com/jgpattis/Desres-sars-cov-2-apo-mpro/blob/master/featurize_02.py
](https://github.com/jgpattis/Desres-sars-cov-2-apo-mpro/blob/master/featurize_02.py
)

## Featurization: Common choices for Binding
   * Distance between every 3rd ligand heavy atom and every 5th alpha carbons and pairwise every 5th alpha carbon distance
      * Captures global protein motions
      * Will capture off target binding

```python
ligand_res_name = 'CAR'
feat = coor.featurizer(bound_gro)
ligand_indices = [ a.index for a in feat.topology.atoms if a.element.symbol != 'H' and
                  a.residue.name == ligand_res_name]

feat = coor.featurizer(bound_gro)
ligand_indices3 = ligand_indices[::3]
ca_skip5 = feat.select_Ca()[::5]

feat_skip5 = coor.featurizer(bound_gro)
feat_skip5.add_distances(ca_skip5)
feat_skip5.add_distances(ca_skip5, indices2=ligand_indices3)
print(f'skip5 has {len(feat_skip5.describe())} distances')

skip5_trj = coor.source(files, features=feat_skip5, stride=2)
```

   * Distance between every 3rd ligand heavy atom and all alpha carbons within X nm of ligand bound pose
      * captures motions in binding site with higher resolution
      * may miss conformational changes far from binding site

```python
import mdtraj as md
cuttoff=1.0 # nm
bound_gro = 'RUN21/run21_frame0_nw.gro'
b_gro = md.load(bound_gro)

binding_site_neighbors = md.compute_neighbors(b_gro, cuttoff, ligand_indices,
                                              feat.select_Ca())[0]
feat_bs = coor.featurizer(bound_gro)
feat_bs.add_distances(binding_site_neighbors)
feat_bs.add_distances(binding_site_neighbors, indices2=ligand_indices3)
print('number of features is ', len(feat_bs.describe())
bs_trj = coor.source(files, features=feat_bs, stride=2)
```
![caro near binding site](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/featurization/folD_near_binding_site.png)

### metrics for finding binding events
   * Aligning all frames to the protein backbone then taking the RMSD of the ligand heavy atoms compared to the bound state (what I’m calling external RMSD of the ligand)
      * Captures both rotational and translational movement where center of mass would only capture translational
      * Is a great quick and dirty way to count the number of binding/unbinding events
      * Is a great way to see if a tica component is correlated with binding/unbinding
      * Is a poor choice to make a MSM with, as it does not describe the unbound state well and make not be able to distinguish between multiple unbinding pathways

```python
def rmsd_try2(a,b):
    result = np.ndarray((a.shape[0],1), dtype='float32')
    N = b.shape[1]
    for i in range(a.shape[0]):
        result[i] = np.sqrt(np.sum((a[i] - b[0]) ** 2) / N)
    return result

def external_rmsd(traj, ref, ref_frame=0, atom_indices=None, alignment_indices=None):
    traj.superpose(ref, frame=ref_frame, atom_indices=alignment_indices, parallel=True)
    small_traj = traj.atom_slice(atom_indices)
    small_ref = ref.atom_slice(atom_indices)
    f = rmsd_try2(small_traj.xyz, small_ref.xyz)
    return f

exrmsd_feat1 = coor.featurizer(bound_gro)
exrmsd_feat1.add_custom_func(external_rmsd, 1, b_gro, atom_indices=ligand_indices,
                             alignment_indices=exrmsd_feat1.select_Backbone())
exrmsd_trj = coor.load(files, features=exrmsd_feat1, stride=10)
```
# Feature Reduction
The number of pairwise distances grows rapidly with larger proteins   
The memory requirement for TICA scales with N_features^3 causing diminishing returns when adding more RAM   
On a workstation with 128 GB of RAM I will crash due to lack of memory at ~ 9000 features (JGP)   
Using a large number of features is also harder to interpret   
Reducing the number of features before TICA may be necessary
but how should we do it?
   * Using a distance cutoff
      * eg. distances that at no point in the trajectory come within 10 Å are filtered out (shown in Featurization: Common choices for folding or conformational change)   
         * This has worked really well for me (JGP)
         * 10 - 12 Å is really conservative, things that even come close to being a contact are included
   * Zooming in on a specific area of interest on your protein
      * eg. distances from ligand to residues near binding site (shown in Featurization: Common choices for Binding)
         * you can capture your process of interest in high resolution   
         * you can potentially filter out noise from distant regions on your protein uninvolved in your process of interest
         * you may miss global conformational changes
         * you may miss alosteric connections between your area of interest and distant areas of the protein
   * Laplacian score
      * Laplacian score and genetic algorithm may be a better method for filtering distances
      * code uses msmbuilder and gmrq score on MSM, could be updated to pyemma with vamp-2 score on VAMP dimensionality reduction
      * paper: Anu George, Madhura Purnaprajna, Prashanth Athri​. "Laplacian score and genetic algorithm based automatic feature selection for Markov State Models in adaptive sampling based molecular dynamics" PeerJ Physical Chemistry. 2020. [https://peerj.com/articles/pchem-9/](https://peerj.com/articles/pchem-9/)
      * code: [https://github.com/anuginu/MSM_latest](https://github.com/anuginu/MSM_latest)
   * AMINO
      * The idea here is that not all features carry significantly different information, and with an appropriate distance function, we can identify groups of features carrying similar information, then select a single feature from each cluster
      * I tested this on pentapeptide and it worked well to capture the top tica component but the information from the other tica components was lost (measured by VAMP score) (JGP)
      * Paper: Pavan Ravindra, Zachary Smith, and  Pratyush Tiwary. "Automatic mutual information noise omission (AMINO): generating order parameters for molecular systems" Molecular Systems Design & Engineering. 2020. [https://pubs.rsc.org/en/content/articlelanding/2020/ME/C9ME00115H#!divAbstract](https://pubs.rsc.org/en/content/articlelanding/2020/ME/C9ME00115H#!divAbstract)
      * Code: [https://github.com/tiwarylab/amino](https://github.com/tiwarylab/amino)
<p align="center">
   <img src="https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/feature_reduction/amino_on_but.png" width="350">   
</p>

   * Hierarchical TICA   
      * splitting your protein into domains or regions, doing tica separately on the features of each individual domain and on the features connecting domains, then do tica on the top tica components from these tica calculations
      * Has been shown to retain a very high percentage of kinitic variance
      * interpreting the motion represented by layers of tica will be very difficult (this is a large disadvantage in my opinion JGP)
      * Paper: Guillermo Pérez-Hernández and Frank Noé. "Hierarchical Time-Lagged Independent Component Analysis: Computing Slow Modes and Reaction Coordinates for Large Molecular Systems" JCTC. 2016 [https://pubs.acs.org/doi/10.1021/acs.jctc.6b00738](https://pubs.acs.org/doi/10.1021/acs.jctc.6b00738)
![htica image](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/feature_reduction/hTICA.png)

# Feature Selection
## Theory
The variational principal found that when accounting for noise using cross validation there was an upper bound to the timescales predicted by tica, vamp dimensionality reduction, and MSMs. This means that choices predicting slower timescales better approximate the true processes

Frank Noé and Feliks Nüske "A Variational Approach to Modeling Slow Processes in Stochastic Dynamical Systems" Multiscale Model. Simul. 2013. [https://doi.org/10.1137/110858616](https://doi.org/10.1137/110858616)

Feliks Nüske, Bettina G. Keller*, Guillermo Pérez-Hernández, Antonia S. J. S. Mey, and Frank Noé. "Variational Approach to Molecular Kinetics" J. Chem. Theory Comput. 2014. [https://pubs.acs.org/doi/abs/10.1021/ct4009156](https://pubs.acs.org/doi/abs/10.1021/ct4009156)

![upper bound](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/feature_selection/upper_bound.png)

This has lead to the GMRQ score and the VAMP-2 score   
The GMRQ compares two eigenvector and eigenvalue decompositions   
the VAMP-2 score compares two single value decompositions   
VAMP-2 score will work better on noisy data

GMRQ score paper: McGibbon, Robert T., and Vijay S. Pande. Variational cross-validation of slow dynamical modes in molecular kinetics [J. Chem. Phys.](https://aip.scitation.org/doi/10.1063/1.4916292) 142, 124105 (2015)

VAMP score paper: Wu, H., Noé, F. Variational Approach for Learning Markov Processes from Time Series Data. J Nonlinear Sci 30, 23–66 (2020). [https://doi.org/10.1007/s00332-019-09567-y](https://doi.org/10.1007/s00332-019-09567-y)

## Cross validation Theory
### 50:50 shuffle split
50:50 shuffle split is the best cross validation technique for 50 or fewer observations of your process of interest   
randomly selection 50% of trajectories without replacement (trajectories of roughly equal length) to be part of the test set, and the other half is part of the validation set. This is repeated 5 or more times  

### K-fold cross validation   
eg. 5-fold - trajectories are split into 5 equal size groups   
groups should be mixed eg. all trajectories starting from the folded state are in fold 1 and 2 would be bad   
four folds are placed in the test group and one fold is placed in the validation group, rotate through the folds

### why shuffle split over 5-fold
In a dataset with 10 folding events(or other process of interest)   
shuffle split would give on average 5 folding events in the test set and 5 folding events in the validation set   
k-fold would give on average 8 folding events in the test set and 2 folding events in the validation set    
   - having only 2 folding events in the validation set is going to be very noisy and leaves a high chance that some folds may have 0 folding events where a good description of folding will be scored as noise
   - if one folding event is an outlier there is a chance in shuffle split that it will always be in the training set or always in the validation set
      - this can be minimized by doing 15 or more iterations of shuffle split
   - having a disconnected MSM is usually a bigger issue that an outlier process of interest

## Summary of best practices
# Dimensionality Reduction

## Tica

## VAMP

## Other options

## How many tica components should I use

## Eigenvector scaling

## What tica lag time should I use?

## Sparse TICA

# Clustering
