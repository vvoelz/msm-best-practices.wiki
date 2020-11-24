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

My code example of feature selection:   
https://github.com/jgpattis/Desres-sars-cov-2-apo-mpro/blob/master/feature_selection_03.py

## Cross validation Theory
### 50:50 shuffle split
50:50 shuffle split is the best cross validation technique for 50 or fewer observations of your process of interest   
randomly selection 50% of trajectories without replacement (trajectories of roughly equal length) to be part of the train set, and the other half is part of the validation set. This is repeated 5 or more times  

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
Scoring features early on reduces the hyperparameter search space down the road   
   
   
Noe Lab has suggested:   
Combined distance transformation and flexible torsions. where they concatenate the transformed distance feature e
−d with the flexible torsions

![feature comparison](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/featurization/feature_selection_ffproteins.png) 