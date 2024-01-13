## Early papers on Markov State Model approaches

MSMs came to prominence in the late 2000s -- early 2010's, where the main idea was to use a kinetic network model to describe molecular dynamics as (Markovian) transitions between metastable states.  [[The Continuous time Master Equation]] provides a framework to analyzing and interpreting these models

> Noé, Frank, and Stefan Fischer. “Transition Networks for Modeling the Kinetics of Conformational Change in Macromolecules.” Current Opinion in Structural Biology 18, no. 2 (April 2008): 154–62. https://doi.org/10.1016/j.sbi.2008.01.008.

> Noé, Frank, Christof Schütte, Eric Vanden-Eijnden, Lothar Reich, and Thomas R. Weikl. “Constructing the Equilibrium Ensemble of Folding Pathways from Short Off-Equilibrium Simulations.” Proceedings of the National Academy of Sciences 106, no. 45 (November 10, 2009): 19011–16. https://doi.org/10.1073/pnas.0905466106.

> Voelz, Vincent A., Gregory R. Bowman, Kyle Beauchamp, and Vijay S. Pande. “Molecular Simulation of Ab Initio Protein Folding for a Millisecond Folder NTL9(1−39).” Journal of the American Chemical Society 132, no. 5 (February 10, 2010): 1526–28. https://doi.org/10.1021/ja9090353.

> Pande, Vijay S., Kyle Beauchamp, and Gregory R. Bowman. “Everything You Wanted to Know about Markov State Models but Were Afraid to Ask.” Methods 52, no. 1 (September 2010): 99–105. https://doi.org/10.1016/j.ymeth.2010.06.002.

> Prinz, Jan-Hendrik, Hao Wu, Marco Sarich, Bettina Keller, Martin Senne, Martin Held, John D. Chodera, Christof Schütte, and Frank Noé. “Markov Models of Molecular Kinetics: Generation and Validation.” The Journal of Chemical Physics 134, no. 17 (May 7, 2011): 174105. https://doi.org/10.1063/1.3565032.

This last paper by Prinz et al. is an excellent description of what MSMs *are*: discrete-state approximations to the (true) dynamical propagator.  Unsupervised learning methods (like clustering) can be used to find the definitions of the states.  As with any approximation, however, there is some informational lost (namely, coarse-graining a continuous conformational space into discrete states will lead to an acceleration of dynamic timescales.

If you have a hard time reading the papers above (especially Noe's one), I highly recommend you to start from Bowman's book. Since they have similar content, also I think the book has a better explanation of all the basic concepts in MSM:

> Bowman, G. R., Pande, V. S., & Noé, F. (2014). An introduction to Markov state models and their application to long timescale molecular simulation. Springer Netherlands. https://link.springer.com/book/10.1007/978-94-007-7606-7

Here is Starwing's recommended reading sequence: 
1. Chapter 2 (concise and clear about all the parts of the MSM)
2. Chapter 6 (you can learn more about how eigenvector and eigenvalue, however, I think the TPT part is a bit confusing)
3. Chapters 3 & 4 ( the Markov Model Theory and Estimation and validation of Markov Models)
4. Chapter 7 (It provides a better Transition Part Theory than Chapter 6 I think)
5. Chapter 8 (The application of MSM on protein folding) 
For another chapter, Chapter 1 can help you to understand what each chapter is about, it can be optional. Chapter 5 is a hard-core very-math estimation, that can be saved for the future, chapter 9 & 10 are about other applications that is not related to Voelz's lab research. 

Be noticed, this book doesn't include the variational approach, TICA, or VAMPnet. 

## The variational approach to MSMs

In the later 2010s, MSM construction was placed on a firmer theoretical foundation by the development of a **variational principle** that could be used to choose optimal models.   An excellent (and very dense) overview of these developments is described in Brooke Husic's paper:

> Husic, Brooke E., and Vijay S. Pande. “Markov State Models: From an Art to a Science.” Journal of the American Chemical Society 140, no. 7 (February 21, 2018): 2386–96. https://doi.org/10.1021/jacs.7b12191.

While many different methods were developed in this period, a unifying idea is *dimensionality reduction* to transform trajectory data to a smaller-dimensional space that best captures the essential motions and preserves as much dynamical information as possible. Optimal transformations can be selected by the variational principle.  At first, the variational approach to conformational dynamics (VAC) was used to model reversible dynamics (assuming the data is sampled at equilibrium), but later the more general variational approach to Markov Processes (VAMP) was used to build nonreservable models without this restriction.

This paper is a good explanation of the VAMP score, and how it can be used to select optimal models:

> Scherer, Martin K., Brooke E. Husic, Moritz Hoffmann, Fabian Paul, Hao Wu, and Frank Noé. “Variational Selection of Features for Molecular Kinetics.” The Journal of Chemical Physics 150, no. 19 (May 21, 2019): 194108. https://doi.org/10.1063/1.5083040.

With this in mind, the entire pipeline of building MSMs can be thought of as a process by which an unsupervised transformation of the input of the data is learned, so as to optimize some objective function (i.e. the VAMP score).   Thus, neural network and deep learning methods became a natural fit for learning these transformations:

> Mardt, Andreas, Luca Pasquali, Hao Wu, and Frank Noé. “VAMPnets for Deep Learning of Molecular Kinetics.” Nature Communications 9, no. 1 (December 2018): 5. https://doi.org/10.1038/s41467-017-02388-1.





