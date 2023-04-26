# Welcome to the msm-best-practices wiki

## Purpose 

This wiki is designed to orient newcomers to the theory and practice of constructing Markov models of molecular dynamics.
We hope it will serve as a store of collected wisdom, and provide concrete examples of specific topics to supplement existing tutorials and articles.  

## Where to Start

* Read some good [[Review Papers]] on Markov Model approaches
* Check out several existing [[Tutorials]]


opinions which are not yet strongly supported by the literature or antidotal evidence will be marked by initials  
JGP - Jason G. Pattis


# Outline
1. [[01 Introduction]]
   - MSM's What are they?
   - MSM's What are the benefits
   - MSM construction: an overview
   - python basics and tricks to make things easier
2. [[02 Mathematical concepts behind MSMs]] 
    * [Discrete-time Markov processes](02-Mathematical-concepts-behind-MSMs#Discrete-time-Markov-processes)
    * [The continuous-time master equation](02-Mathematical-concepts-behind-MSMs#the-continuous-time-master-equation)
    * [Variational Approach to Conformational Dynamics](02-Mathematical-concepts-behind-MSMs#the-Variational-Approach-to-Conformational-Dynamics) 
3. [[03 Featurization]]
   * Common choices for folding or conformational change
   * Common choices for binding
   * Finding and counting binding events  
4. [[04 Feature reduction]]
5. [[05 Feature Selection]]
6. [[06 Dimensionality reduction]]
   * [TICA](06-Dimensionality-Reduction#TICA)
   * VAMP
   * Other options
   * How many tica components should I use?
   * Eigenvector scaling
   * What tica lag time should I use?
7. [[07 Clustering]]
   * Statistical error vs discretion error
8. [[08 MSM construction]]
9. [[09 MSM validation]]
    * Implied timescale test
    * CK test
    * percent retained after ergodic cutoff
9. [[10 lumping]]
10. [[11 Measuring uncertainty in observables]]
   * bootstrapping
   * Bayesian MSMs
11. [[12 Advanced topics]]
   * Hidden Markov models
   * TRAM
