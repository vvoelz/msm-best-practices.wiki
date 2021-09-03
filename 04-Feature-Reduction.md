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
         * you may miss allosteric connections between your area of interest and distant areas of the protein
   * Nystrom tica
      * Nystrom tica is an approximation for the generalized eigenvalue problem the covariance matrix is made in pieces and therefor doesn't require the same amount of RAM as regular tica and can also reduce the number of features used in the output
      * theory paper: https://pubs.acs.org/doi/10.1021/acs.jctc.8b00089
      * totorial: https://github.com/vvoelz/msm-best-practices/blob/main/Nystrom_tica_tutorial.ipynb
   * Laplacian score
      * Laplacian score and genetic algorithm may be a better method for filtering distances
      * code uses msmbuilder and gmrq score on MSM, could be updated to pyemma with vamp-2 score on VAMP dimensionality reduction
      * paper: Anu George, Madhura Purnaprajna, Prashanth Athri​. "Laplacian score and genetic algorithm based automatic feature selection for Markov State Models in adaptive sampling based molecular dynamics" PeerJ Physical Chemistry. 2020. [https://peerj.com/articles/pchem-9/](https://peerj.com/articles/pchem-9/)
      * code: [https://github.com/anuginu/MSM_latest](https://github.com/anuginu/MSM_latest)
   * Using cooperative motions
      * In enzymes (and potentially other binding problems) the "interesting" parts of the protein are the active site and any other parts of the protein that has cooperative motions with the binding site (as they could allostericly regulate the active site)
       * Pairwise residues with cooperative motions could be found using mutual information using:
          * MDEntropy: [https://github.com/msmbuilder/mdentropy](https://github.com/msmbuilder/mdentropy)
          * CARDS: calculate holistic MI, then lump to residues: [https://github.com/bowman-lab/enspara/tree/master/enspara/cards](https://github.com/bowman-lab/enspara/tree/master/enspara/cards)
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
