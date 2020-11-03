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
2.  [[02 Mathematical concepts behind MSMs]] 
3. Featurization
   * Common choices for folding or conformational change
   * Common choices for binding
   * Finding and counting binding events  
4. Feature reduction
5. Feature Selection
6. Dimensionality reduction
   * TICA
   * VAMP
   * Other options
   * How many tica components should I use?
   * Eigenvector scaling
   * What tica lag time should I use?
7. Clustering
   * Statistical error vs discretion error
8. MSM construction
9. lumping
10. Measuring uncertainty in observables
   * bootstrapping
   * Bayesian MSMs
11. Advanced topics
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
This paper is a really great tutorial/example of feature selection   
   * The Noe lab argues that feature selection should be done on the dimensionality reduction step to minimize the hyper-parameters later
   * Use shuffle split cross validation. I've found 15 iterations works well (JGP)
   * use the VAMP-2 score on the VAMP dimensionality reduction
   * score on top 5 to 10 singular values (reduce for noisy data)
   * don't put as much faith in VAMP score on under-sampled datasets
   * continuous features like distances will have their score increase when binned more finely and scored on the MSM
   * binary features like contacts will have their score stay the same on the MSM because there is no more information to be extracted   
Martin K. Scherer,  Brooke E. Husic,  Moritz Hoffmann,  Fabian Paul,  Hao Wu, and  Frank Noé. Variational selection of features for molecular kinetics. J. Chem. Phys. 150, 194108 (2019); [https://doi.org/10.1063/1.5083040](https://doi.org/10.1063/1.5083040)   
code: [https://github.com/markovmodel/feature_selection](https://github.com/markovmodel/feature_selection)   
<p align="center">
   <img src="https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/feature_selection/feature_selection_workflow.png" width="350">   
</p>  
*Scoring features early on reduces the hyperparameter search space down the road)

# Dimensionality Reduction

## Tica
Uses a covariance matrix and a time-lagged covariance matrix to find the most slowly de-correlating degrees of freedom   
papers:   
Schwantes, C. R., & Pande, V. S. (2013). Improvements in Markov State Model Construction Reveal Many Non-Native Interactions in the Folding of NTL9. Journal of Chemical Theory and Computation, 9(4), 2000–2009. http://doi.org/10.1021/ct300878a

Perez-Hernandez, G., Paul, F., Giorgino, T., De Fabritiis, G., & Noé, F. (2013). Identification of slow molecular order parameters for Markov model construction. The Journal of Chemical Physics, 139(1), 015102. http://doi.org/10.1063/1.4811489   

![tica vs pca](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/tica/tica_vs_pca.png)

## VAMP

## Other options

## How many tica components should I use

## Eigenvector scaling

## What tica lag time should I use?

## Sparse TICA
Litzinger, F., Boninsegna, L., Wu, H., Nüske, F., Patel, R., Baraniuk, R., et al. (2018). Rapid Calculation of Molecular Kinetics Using Compressed Sensing. Journal of Chemical Theory and Computation, 14(5), 2771–2783. [http://doi.org/10.1021/acs.jctc.8b00089](http://doi.org/10.1021/acs.jctc.8b00089)

McGibbon, R. T., Husic, B. E., & Pande, V. S. (2017). Identification of simple reaction coordinates from complex dynamics. The Journal of Chemical Physics, 146(4), 044109–16. [http://doi.org/10.1063/1.4974306](http://doi.org/10.1063/1.4974306)

Nyström TICA - very similar to sparce tica, implemented in pyEmma but left out of docs
Florian Litzinger, Lorenzo Boninsegna, Hao Wu, Feliks Nüske, Raajen Patel, Richard Baraniuk, Frank Noé, and Cecilia Clementi Journal of Chemical Theory and Computation (2018) 14 (5), 2771-2783 [http://doi.org/10.1021/acs.jctc.8b00089](http://doi.org/10.1021/acs.jctc.8b00089)

# Clustering
MSMs are made using discrete states, so the conformational space must be clustered into states
![cluster to descrete](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/clustering/cluster_to_descrete.png)
*The high demential trajectory is clustered into discrete states and can not be represented in 1 dimension (cluster state) Prinz et al. J Chem Phys. 2011*

## picking a number of clusters
### pyemma's msm.score_cv() function is shuffle split under the hood
it also cuts trajectories into really small pieces   

```python
# TODO: this could me moved to msmtools.dtraj
def blocksplit_dtrajs(dtrajs, lag=1, sliding=True, shift=None):
    """ Splits the discrete trajectories into approximately uncorrelated fragments
    Will split trajectories into fragments of lengths lag or longer. These fragments
    are overlapping in order to conserve the transition counts at given lag.
    If sliding=True, the resulting trajectories will lead to exactly the same count
    matrix as when counted from dtrajs. If sliding=False (sampling at lag), the
    count matrices are only equal when also setting shift=0.
    Parameters
    ----------
    dtrajs : list of ndarray(int)
        Discrete trajectories
    lag : int
        Lag time at which counting will be done. If sh
    sliding : bool
        True for splitting trajectories for sliding count, False if lag-sampling will be applied
    shift : None or int
        Start of first full tau-window. If None, shift will be randomly generated
    """
    dtrajs_new = []
    for dtraj in dtrajs:
        if len(dtraj) <= lag:
            continue
        if shift is None:
            s = np.random.randint(min(lag, dtraj.size-lag))
        else:
            s = shift
        if sliding:
            if s > 0:
                dtrajs_new.append(dtraj[0:lag+s])
            for t0 in range(s, dtraj.size-lag, lag):
                dtrajs_new.append(dtraj[t0:t0+2*lag])
        else:
            for t0 in range(s, dtraj.size-lag, lag):
                dtrajs_new.append(dtraj[t0:t0+lag+1])
    return dtrajs_new


# TODO: this could me moved to msmtools.dtraj
def cvsplit_dtrajs(dtrajs):
    """ Splits the trajectories into a training and test set with approximately equal number of trajectories
    Parameters
    ----------
    dtrajs : list of ndarray(int)
        Discrete trajectories
    """
    if len(dtrajs) == 1:
        raise ValueError('Only have a single trajectory. Cannot be split into train and test set')
    I0 = np.random.choice(len(dtrajs), int(len(dtrajs)/2), replace=False)
    I1 = np.array(list(set(list(np.arange(len(dtrajs)))) - set(list(I0))))
    dtrajs_train = [dtrajs[i] for i in I0]
    dtrajs_test = [dtrajs[i] for i in I1]
    return dtrajs_train, dtrajs_test

        # score
        from pyemma.util.metrics import vamp_score
        return vamp_score(K, C00_train, C0t_train, Ctt_train, C00_test, C0t_test, Ctt_test,
                          k=self.score_k, score=self.score_method)

    def _blocksplit_dtrajs(self, dtrajs, sliding):
        from pyemma.msm.estimators._dtraj_stats import blocksplit_dtrajs
        return blocksplit_dtrajs(dtrajs, lag=self.lag, sliding=sliding)

    def score_cv(self, dtrajs, n=10, score_method=None, score_k=None):
        """ Scores the MSM using the variational approach for Markov processes [1]_ [2]_ and crossvalidation [3]_ .
        Divides the data into training and test data, fits a MSM using the training
        data using the parameters of this estimator, and scores is using the test
        data.
        Currently only one way of splitting is implemented, where for each n,
        the data is randomly divided into two approximately equally large sets of
        discrete trajectory fragments with lengths of at least the lagtime.
        Currently only implemented using dense matrices - will be slow for large state spaces.
        Parameters
        ----------
        dtrajs : list of arrays
            Test data (discrete trajectories).
        n : number of samples
            Number of repetitions of the cross-validation. Use large n to get solid
            means of the score.
        score_method : str, optional, default='VAMP2'
            Overwrite scoring method to be used if desired. If `None`, the estimators scoring
            method will be used.
            Available scores are based on the variational approach for Markov processes [1]_ [2]_ :
            *  'VAMP1'  Sum of singular values of the symmetrized transition matrix [2]_ .
                        If the MSM is reversible, this is equal to the sum of transition
                        matrix eigenvalues, also called Rayleigh quotient [1]_ [3]_ .
            *  'VAMP2'  Sum of squared singular values of the symmetrized transition matrix [2]_ .
                        If the MSM is reversible, this is equal to the kinetic variance [4]_ .
        score_k : int or None
            The maximum number of eigenvalues or singular values used in the
            score. If set to None, all available eigenvalues will be used.
        References
        ----------
        .. [1] Noe, F. and F. Nueske: A variational approach to modeling slow processes
            in stochastic dynamical systems. SIAM Multiscale Model. Simul. 11, 635-655 (2013).
        .. [2] Wu, H and F. Noe: Variational approach for learning Markov processes
            from time series data (in preparation).
        .. [3] McGibbon, R and V. S. Pande: Variational cross-validation of slow
            dynamical modes in molecular kinetics, J. Chem. Phys. 142, 124105 (2015).
        .. [4] Noe, F. and C. Clementi: Kinetic distance and kinetic maps from molecular
            dynamics simulation. J. Chem. Theory Comput. 11, 5002-5011 (2015).
        """
        dtrajs = ensure_dtraj_list(dtrajs)  # ensure format

        from pyemma.msm.estimators._dtraj_stats import cvsplit_dtrajs
        if self.count_mode not in ('sliding', 'sample'):
            raise ValueError('score_cv currently only supports count modes "sliding" and "sample"')
        sliding = self.count_mode == 'sliding'
        scores = []
        from pyemma._ext.sklearn.base import clone
        estimator = clone(self)
        for i in range(n):
            dtrajs_split = self._blocksplit_dtrajs(dtrajs, sliding)
            dtrajs_train, dtrajs_test = cvsplit_dtrajs(dtrajs_split)
            estimator.fit(dtrajs_train)
            s = estimator.score(dtrajs_test, score_method=score_method, score_k=score_k)
            scores.append(s)
        return _np.array(scores)
```