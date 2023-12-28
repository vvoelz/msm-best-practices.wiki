## Early papers on Markov State Model approaches

MSMs came to prominence in the late 2000s -- early 2010's, where the main idea was to use a kinetic network model to describe molecular dynamics as (Markovian) transitions between metastable states.

> Noé, Frank, and Stefan Fischer. “Transition Networks for Modeling the Kinetics of Conformational Change in Macromolecules.” Current Opinion in Structural Biology 18, no. 2 (April 2008): 154–62. https://doi.org/10.1016/j.sbi.2008.01.008.

> Noé, Frank, Christof Schütte, Eric Vanden-Eijnden, Lothar Reich, and Thomas R. Weikl. “Constructing the Equilibrium Ensemble of Folding Pathways from Short Off-Equilibrium Simulations.” Proceedings of the National Academy of Sciences 106, no. 45 (November 10, 2009): 19011–16. https://doi.org/10.1073/pnas.0905466106.

> Voelz, Vincent A., Gregory R. Bowman, Kyle Beauchamp, and Vijay S. Pande. “Molecular Simulation of Ab Initio Protein Folding for a Millisecond Folder NTL9(1−39).” Journal of the American Chemical Society 132, no. 5 (February 10, 2010): 1526–28. https://doi.org/10.1021/ja9090353.

> Pande, Vijay S., Kyle Beauchamp, and Gregory R. Bowman. “Everything You Wanted to Know about Markov State Models but Were Afraid to Ask.” Methods 52, no. 1 (September 2010): 99–105. https://doi.org/10.1016/j.ymeth.2010.06.002.

> Prinz, Jan-Hendrik, Hao Wu, Marco Sarich, Bettina Keller, Martin Senne, Martin Held, John D. Chodera, Christof Schütte, and Frank Noé. “Markov Models of Molecular Kinetics: Generation and Validation.” The Journal of Chemical Physics 134, no. 17 (May 7, 2011): 174105. https://doi.org/10.1063/1.3565032.

This last paper by Prinz et al. is an excellent description of what MSMs *are*: discrete-state approximations to the (true) dynamical propagator.  Unsupervised learning methods (like clustering) can be used to find the definitions of the states.  As with any approximation, however, there is some informational lost (namely, coarse-graining a continuous conformational space into discrete states will lead to an acceleration of dynamic timescales.


## The variational approach to MSMs

In the later 2010s, MSM construction was placed on a firmer theoretical foundation by the development of a **variational principle** that could be used to choose optimal models.     

## Deep learning approaches and MSMs




