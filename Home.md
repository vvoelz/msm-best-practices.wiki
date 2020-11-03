# Welcome to the msm-best-practices wiki!
## MSM Construction: Theory and best practices

This will complement the pyEMMA tutorials and some things covered there will not be covered here  
Before starting please look at the pyEMMA tutorials at:  
[http://emma-project.org/latest/tutorial.html](http://emma-project.org/latest/tutorial.html)

opinions which are not yet strongly supported by the literature or antidotal evidence will be marked by initials  
JGP - Jason G. Pattis

# Outline
1. [[01 Introduction]]
   - MSM's What are they?
   - MSM's What are the benefits
   - MSM construction: an overview
   - python basics and tricks to make things easier
2. [[02 Mathematical concepts behind MSMs]] 
3. [[03 Featurization]]
   * Common choices for folding or conformational change
   * Common choices for binding
   * Finding and counting binding events  
4. [[04 Feature reduction]]
5. [[05 Feature Selection]]
6. [[06 Dimensionality reduction]]
   * TICA
   * VAMP
   * Other options
   * How many tica components should I use?
   * Eigenvector scaling
   * What tica lag time should I use?
7. [[07 Clustering]]
   * Statistical error vs discretion error
8. [[08 MSM construction]]
9. [[09 lumping]]
10. [[10 Measuring uncertainty in observables]]
   * bootstrapping
   * Bayesian MSMs
11. [[11 Advanced topics]]
   * Hidden Markov models
   * TRAM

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