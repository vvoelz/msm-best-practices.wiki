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
