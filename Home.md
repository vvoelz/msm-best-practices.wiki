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
