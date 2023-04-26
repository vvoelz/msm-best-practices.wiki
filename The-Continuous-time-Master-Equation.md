* [The Chemical Master Equation](#The-chemical-master-equation)
    * [A two-state master equation](A-two-state-master-equation)
    * [A many-state master equation](A-many-state-master-equation)
    * [Solving the chemical master equation](#solving-the-chemical-master-equation)
* [Reconciling experimental and theoretical kinetic models](#reconciling-experimental-and-theoretical-kinetic-models)
* [Relation between Discrete-time Markov models and the master equation](#relation-between-discrete-time-markov-models-and-the-master-equation)
    * [Discrete-time Markov models](#discrete-time-markov-models)
    * [The relationship between the transition matrix and rate matrix](#the-relationship-between-the-transition-matrix-and-rate-matrix) 
* [References](#References)
* [Appendix](#Appendix)
    * [Left and Right Eigenvectors](#left-and-right-eigenvectors)
    * [Using left and right eigenvectors in the master equation solution](#using-left-and-right-eigenvectors-in-the-master-equation-solution)



***


# The Chemical Master Equation

The **chemical master equation** describes the time evolution of the populations of multiple chemical species, based on their rates of interconversion:

$$ \frac{d}{dt} \mathbf{p} = \mathbf{K} \mathbf{p} $$

Here, $\mathbf{p} = (p_1, p_2, ..., p_n)$ is a column vector of state populations (i.e. chemical species), and $\mathbf{K}$ is a *rate matrix*.  The solution of this equation gives the time evolution of the populations $\mathbf{p}(t)$  in terms of the initial populations $\mathbf{p}(0)$, and some properties of the rate matrix $\mathbf{K}$.

## A two-state master equation

As a simple example, let's first consider the case when $n=2$. Here, there are two chemical species, $A$ and $B$, and a reaction $A \rightarrow B$ with forward rate $k_f$ (s<sup>-1</sup>) and backward rate $k_b$ (s<sup>-1</sup>).

<p align="center">
<img src="https://user-images.githubusercontent.com/123431/234586688-15d6fa62-7405-4015-93fa-3d58e065b001.png">
<br><em>Figure 1. A two-state kinetic model</em>
</p>


The population flux of the species is described by the differential equations


$$ \frac{d}{dt} p_A = -k_f p_A + k_b p_B $$

$$ \frac{d}{dt} p_B = +k_f p_A - k_b p_B $$

Or, more consisely,

$$ \frac{d}{dt} \begin{pmatrix}
	p_A \\
	p_B \end{pmatrix} = \begin{pmatrix}
	-k_f & k_b \\
	k_f  & -k_b \end{pmatrix} \begin{pmatrix}
	p_A \\
	p_B \end{pmatrix}  $$

This is now in the form of a master equation with $\mathbf{p} = (p_A, p_B)$ and

$$ \mathbf{K} = \begin{pmatrix}
	-k_f & k_b \\
	k_f  & -k_b \end{pmatrix} $$


$$ \frac{d}{dt} \mathbf{p} = \mathbf{K} \mathbf{p} $$

Note that the rate matrix $\mathbf{K}$ is *singular* (i.e. *degenerate*), meaning it's not invertible because one row of this matrix is a linear combination of the other.  This means that the determinant of this matrix will be zero, and there must be at least one eigenvalue of $K$ that is zero.

This fact has physical significance.  Consider the eigenvector $\psi$ whose corresponding eigenvalue is zero.  For this eigenvector, 

$$ \frac{d}{dt} \mathbf{p} = \mathbf{K} \psi = 0. $$

Thus, when the populations are $(p_A, p_B) = \psi$, the dynamics have reached a *steady-state* condition; in other words: $\psi$ are the steady-state populations.

Under the stronger condition where *detailed balance* is obeyed (i.e. $p_A k_f = p_B k_b$, as must be the case for all processes at *equilibrium*), then $\psi = \mathbf{p}$<sub>eq</sub> must be the *equilibrium* populations.

**Exercise 1.** Use the equilibrium constant $K_{eq} = k_f/k_b$ along with the constraint $p_A + p_B = 1$ to solve for the equilibrium populations $\mathbf{p}$<sub>eq</sub>.

**Exercise 2.** Use the master equation to show that $\mathbf{p}$<sub>eq</sub> is the dynamical steady-state. Show that $\mathbf{p}$<sub>eq</sub> obeys detailed balance, and therefore are also the equilibrium populations.

**Exercise 3.** Find the equilibrium populations $\mathbf{p}$<sub>eq</sub> a different way, this time by finding the eigenvalues and eigenvectors of $\mathbf{K}$ (Then $\mathbf{p}$<sub>eq</sub> will be the eigenvector whose corresponding eigenvector is zero).


## A many-state master equation
 
Now consider the case where we have $n$ states, whose populations change according to simple first-order kinetic rates.  We define $k_{ji}$ to be the rate at which species $i$ converts to species $j$.

> **_NOTE_**: This nomenclature ($k_{ji}$ used for $k_{i \rightarrow j}$) can be confusing; the reason for this is so  the elements of the rate matrix $K_{ij}$ correspond to row $i$ and column $j$.   Be aware that other authors define the rate matrix using the opposite convention, and then define the master equation in terms of $d\mathbf{p}/dt = \mathbf{pK}$ where $\mathbf{p}$ is a *row* vector.

The differential equations describing the population flux are:

$$ \frac{dp_1}{dt} = -(k_{21}+k_{31}+ ... +k_{n1})p_1 + k_{12} p_2 +k_{13} p_3 + ... +  k_{1n} p_n $$

$$ \frac{dp_2}{dt} = k_{21} p_1 + -(k_{12}+k_{32}+ ... +k_{n2})p_2 + k_{23} p_3 + ... +  k_{2n} p_n $$

$$ ... $$

$$ \frac{dp_n}{dt} = k_{n1} p_1 + k_{n2} p_2 + ...   -(k_{1n}+k_{2n}+ ... +k_{(n-1)n})p_n $$

This can be expressed succinctly as the master equation  $\frac{d}{dt} \mathbf{p} = \mathbf{K} \mathbf{p}$ where $\mathbf{K}$ is the rate matrix

$$ \mathbf{K} =
 \begin{pmatrix}
  -\sum_{i \neq 1} k_{i1} & k_{12} & \cdots & k_{1n} \\
  k_{21} & -\sum_{i \neq 2}k_{i2} & \cdots & k_{2n} \\
  \vdots  & \vdots  & \ddots & \vdots  \\
  k_{n1} & k_{n2} & \cdots & -\sum_{i \neq n}k_{in}
 \end{pmatrix} $$

### Solving the chemical master equation

Recall that that for a one-dimensional differential equation $dp/dt = \lambda p$, the solution is:

$$ p(t) = p_0 \exp(\lambda t) $$

where $p_0$ is the initial value of $p$ at time $t=0$.   The strategy for solving the multi-state master equation will be to transform to a new coordinate system in which the rate matrix is diagonal.  In this new (``primed'') coordinate system, the master equation will read

$$ \frac{d}{dt} \mathbf{p}' =  \begin{pmatrix}
  \lambda_1 & 0 & \cdots & 0 \\
 0 & \lambda_2 & \cdots & 0 \\
  \vdots  & \vdots  & \ddots & \vdots  \\
  0 & 0 & \cdots & \lambda_n
 \end{pmatrix} \mathbf{p}' $$

This equation describes $n$ independent first-order equations whose solutions are

$$ p_i'(t) = p_i'(0) \exp (\lambda_i t) $$

where $i = 1, ... n$.
 
To perform this coordinate transformation, we must find the eigenbasis of $\mathbf{K}$.  Let $\mathbf{V}$ be the matrix whose columns are (right) eigenvectors of $\mathbf{K}$. Then,


$$ \mathbf{K} \mathbf{V} = \mathbf{V} \mathbf{\Lambda} $$

where $\mathbf{\Lambda}$ is the diagonal matrix containing the eigenvalues of $\mathbf{K}$.  Let $\mathbf{p}'(t)$ be the populations in the new coordinate system, such that

$$ \mathbf{V}\mathbf{p}' = \mathbf{p} $$

so that the master equation reads:

$$ \frac{d}{dt} \mathbf{V}\mathbf{p}' = \mathbf{K} \mathbf{V}\mathbf{p}' $$


Applying $\mathbf{V}$<sup>-1</sup> yields

$$ \mathbf{V}^{-1} \frac{d}{dt} \mathbf{V}\mathbf{p}' = \mathbf{V}^{-1} \mathbf{K} \mathbf{V}\mathbf{p}' $$

$$ \frac{d}{dt} \mathbf{p}'=  \mathbf{\Lambda} \mathbf{p}' $$

We now have $n$ independent first-order equations whose solutions are

$$ p_i'(t) = p_i'(0) \exp (\lambda_i t) $$

Transforming back to the original coordinate system (see the [Appendix](#Appendix) for how this works), we get:

$$ \mathbf{p}(t) = \sum_{i=1}^n [\psi^L_i \cdot  \mathbf{p}(0)] \psi^R_i \exp (\lambda_i t) $$

where $\psi_i^R$ and $\psi_i^L$ are the right and left eigenvectors (respectively) of $\mathbf{K}$ .  


## The time-evolution of state populations is a superposition of relaxation eigenmodes

In the previous section (and [Appendix](#Appendix)), we find that the complete solution is the sum

$$ \boxed{ \mathbf{p}(t) = \sum_{i=1}^n [\psi^L_i \cdot  \mathbf{p}(0)] \psi^R_i \exp (\lambda_i t) } $$

The interpretation of this solution is a **superposition of relaxation eigenmodes**. The right eigenvectors of $\mathbf{K}$ give the shape of each eigenmode; the projection of the initial populations onto each *left* eigenvector, $[\psi^L_i \cdot  \mathbf{p}(0)]$, give the **amplitude** of each relaxation; and the eigenvalues $\lambda_i$ give the **rate** of each relaxation.

We have already seen in two-state example that one of the eigenvalues of $\mathbf{K}$ is $\lambda_1 = 0$.  It can be proven (not here) that the remaining eigenvalues of  $\mathbf{K}$ are all \textit{less} that zero, and can be ordered 

$$ \lambda_1 > \lambda_2 > ... > \lambda_n. $$

This means that in the limit of $t \rightarrow \infty$, all the relaxation eigenmodes decay to zero, except for the first eigenmode:

$$ \lim_{t \rightarrow \infty} \mathbf{p}(t) =  [\psi^L_1 \cdot  \mathbf{p}(0)] \psi^R_1 $$

The first eigenmode $\psi_1^R$ thus proportional to the equilibrium populations, $\mathbf{p}_{eq}$.  In fact, it is typical to define $\psi^R_1 = \mathbf{p}_{eq}$, in which case we also need to define $\psi^L_1 = (1,1,...,1)$ to maintain the orthogonality of $\psi^L_1$ and $\psi^R_1$. 

What do the other eigenmodes look like?  Let's consider a specific three-state example:

<p align="center">
<img src="https://user-images.githubusercontent.com/123431/234594327-a79f96ea-e0de-4b46-9f2c-387651d4c448.png">
<br><em>Figure 2. A simple three-state kinetic model</em>
</p>


This model is represented by the following non-zero rates: $k_{21}$ = 100 s<sup>-1</sup>, $k_{12}$ = 200 s<sup>-1</sup>, $k_{32}$ = 10 s<sup>-1</sup>, $k_{23}$ = 1 s<sup>-1</sup>, and a resulting rate matrix of 

$$ \mathbf{K} =
 \begin{pmatrix}
  -\sum_{i \neq 1} k_{i1} & k_{12} & k_{13} \\
  k_{21} & -\sum_{i \neq 2}k_{i2} & k_{23} \\
  k_{31} & k_{32} & -\sum_{i \neq 3}k_{3i}
 \end{pmatrix} =    \begin{pmatrix}
  -100 & 200 & 0 \\
 100 & -210 & 1 \\
  0 & 10 & -1
 \end{pmatrix}  $$

Using a numerical eigensolver, we find that the eigenvalues and eigenvectors of this model are $\lambda_1$ = 0 s<sup>-1</sup>,  $\lambda_2$ = -4.238 s<sup>-1</sup>,  $\lambda_3$ = -306.8 s<sup>-1</sup>.
 
There is one *stationary* eigenmode (the equilibrium state), and two *relaxation* eigenmodes which relax on timescales of $\tau_2 = -1/\lambda_2$ = 0.236 s and $\tau_3 = -1/\lambda_3$ = 3.26 ms.

The eigenmodes can be characterized their shape, $\psi_i^R$ and their amplitude $[\psi^L_i \cdot  \mathbf{p}(0)]$.   The eigensolver gives the right eigenvectors as:


$$ \psi_1^R  = \begin{pmatrix} 0.19518  \\ 0.09759 \\ 0.97590 \end{pmatrix}, 
   \psi_2^R  = \begin{pmatrix} -0.54104  \\ -0.25906 \\ 0.80010 \end{pmatrix}, 
   \psi_3^R  = \begin{pmatrix} -0.69506  \\ 0.71856 \\ -0.02350 \end{pmatrix}, $$

But we have some choice in normalizing the left and right eigenvalues so that $(\psi^L_i)^T\psi_j^R = \delta_{ij}$; in particular it's useful normalize the elements of $\psi_1^R$ so it's equal to the equilibrium populations $\mathbf{p}_{eq}$ (making $\psi_1^L = (1,1,1)$. We also have some choice to flip the *sign* of each pair of right and left eigenvalues, so that the amplitude $[\psi^L_i \cdot  \mathbf{p}(0)]$ will always be *positive*.   That way, we can think of each eigenmode $\psi^R_i$ as having an initial positive amplitude, and decaying away over time.  

Let's assume the initial populations at time $t=0$ is given by $\mathbf{p}(0) = (1,0,0)$, i.e. all the population is in state 1. In this case, we inspect the left eigenvectors given by the eigensolver, and flip the sign of both $\psi_i^L$ and $\psi_i^R$ if any of the amplitudes are negative.  We additionally scale the $\psi_i^L$ so that  $(\psi^L_i)^T\psi_j = \delta_{ij}$.

After performing these modifications, we get a new set of eigenmodes and amplitudes:


$$ \psi_1^R  = \begin{pmatrix} 0.1538  \\ 0.0769  \\ 0.7692  \end{pmatrix}, 
   \psi_2^R  = \begin{pmatrix} 0.54104  \\ 0.25906 \\ -0.80010 \end{pmatrix}, 
   \psi_3^R  = \begin{pmatrix} 0.69506  \\ -0.71856 \\ 0.02350 \end{pmatrix}, $$$


$$ [\psi^L_1 \cdot  \mathbf{p}(0)] = 1, 
[\psi^L_2 \cdot  \mathbf{p}(0)] = 0.9749, 
[\psi^L_3 \cdot  \mathbf{p}(0)] = 0.4585, $$

This information is visually represented in the plot below:

<p align="center">
<img src="https://user-images.githubusercontent.com/123431/234597136-adb19707-8523-4506-affa-6d46be92f4f9.png">
<br><em>Figure 3. Relaxation eigenmodes of the three-state kinetic model.</em>
<p>

With this choice of normalization for the left and right eigenvalues, the eigenmodes are more physically meaningful:
* The stationary eigenmode, $\psi_1^R  = (0.1538, 0.0769, 0.7692)$, gives the equilibrium populations.  At equilibrium, about 77\% of the population is in state 3.
* For the non-stationary modes, the *sign structure* of the eigenmode now shows the *direction* that population is flowing over time, and over what timescale.  For example, from an inspection of the kinetic model in Figure 3 above, one would predict that if all the population was in state 1 at $t=0$, , there would be a fast **pre-equilibration** between states 1 and 2.  Indeed, the fastest relaxation eigenmode ($\tau_3 \sim 3.26$ ms) is dominated by components 1 and 2. **The positive components (blue) show states for which population is leaving on this timescale, and the negative components show states where the population is entering.**

# Reconciling experimental and theoretical kinetic models

**Separation of timescales.** A feature evident from Figure 3 is the clear separation in timescales corresponding to each relaxation eigenmode.  An experiment with limited time-resolution may be able to detect the relaxation on timescale $\tau_2 \sim 0.236$ s, but not the fast relaxation at $\tau_3 \sim 3.26$ ms.   In that case, the experimentalist would conclude a two-state kinetic mechanism, when in reality the situation is more complicated.    This reasoning is often invoked when comparing protein folding experiments to molecular simulations of folding dynamics.  Whereas simulations may identify many microscopic intermediates, experiments may only detect two-state folding behavior.  Figure 4 shows the eigenmodes and relaxation time scales for a 200-state kinetic model of WW domain protein folding dynamics. 

<p align="center">
<img width="622" alt="ww-eigenmodes" src="https://user-images.githubusercontent.com/123431/234602279-04d9608e-0054-4780-acdb-60a640c9005d.png">
<br><em>Figure 4. A 200-state kinetic model of WW domain protein folding dynamics, constructed from 200 $\mu$s of trajectory data generated on the Anton supercomputer. In order to visualize the relaxation eigenmodes, states are projected to an RMSD-to-native reaction coordinate.  Folding kinetics experiments have shown that  WW domain a two-state folding mechanism, while the simulation-based kinetic model predicts additional fast relaxations (~500 ns) due to the solvent exposure/burial of a tryptophan residue. Figure taken from:  Lane, T. J., et al. (2011). Journal of the American Chemical Society, 133(45), 18413--18419. \url{http://doi.org/10.1021/ja207470h} </em>
</p>

**Experimental detection of eigenmode relaxations.** Depending on the situation, there may be problems in experimentally measuring molecular kinetics that give rise the each eigenmode relaxation.  Even if the amplitude $[\psi^L_i \cdot  \mathbf{p}(0)]$ of eigenmode $\psi_i^R$ is significant, it may be that a given spectroscopic observable is very insensitive to population changes captured by $\psi_i^R$.  Consider a vector $\chi$ of experimental observables (e.g. solvent-exposure of a fluorophore) whose elements capture the value of the observable for each of the $n$ kinetic states.  In order to measure relaxation of the $i^{th}$ eigenmode, $\chi \cdot \psi_i^R$ must be sufficiently large to be detected.   

Another case of experimentally "invisible" relaxation eigenmodes occurs when the amplitude $[\psi^L_i \cdot  \mathbf{p}(0)]$ of the relaxation is small.   The amplitude depends on the initial (out-of-equilibrium) populations, which can be very different to control exactly.   Protein folding kinetic experiments often use a temperature-jump to perturb the equilibrium populations, so that the relaxation back to equilibrium can be observed.  The initial $\mathbf{0}$ in this case is very similar to $\mathbf{p}_{eq}$, which may result in low amplitudes for some relaxations.  Figure 5 shows a calculation of these amplitudes for eigenmodes of a number of small "two-state" proteins.  While many eigenmodes may be present, only a few of them have significant amplitude to be detected experimentally.

<p align="center">
<img src="https://user-images.githubusercontent.com/123431/234600135-7ee28985-857c-43dc-ac3b-ab4920163d47.png" width="600">
<br><em>Figure 5. Amplitudes of eigenmodes for a kinetic models of a number of small mini-proteins, constructed from  trajectory data generated on the Anton supercomputer by D. E. Shaw Research.  Figure taken from:  Beauchamp, K. A. et al. (2012). Proceedings of the National Academy of Sciences of the United States of America, 109(44), 17807--17813. http://doi.org/10.1073/pnas.1201810109</em>
<p>


# Relation between Discrete-time Markov models and the master equation

## Discrete-time Markov models

A Markov model describes population changes in discrete time intervals, using a *transition matrix* $\mathbf{T}^{(\tau)}$, whose elements $T_{ji}$ are probability of transitioning from state $i$ to state $j$ in some time $\tau$.  The time evolution of $\mathbf{p}(t)$ can thus be obtained by iterated multiplication:

$$ \mathbf{p}(t+\tau) = \mathbf{T}^{(\tau)}\mathbf{p}(t) $$

From a practical standpoint, transition probabilities $T_{ji}$ are much more easily estimated from molecular simulations than rates. This is because with enough simulation trajectories that start from some state $i$, one can simply *count* how many trajectories have reached state $j$ after some time $\tau$.

<p align="center">
<img src="https://user-images.githubusercontent.com/123431/234601399-9237c320-a96b-43c6-8f09-1601437c0fe9.png" width="400">
<br><em>Figure 6. An example of a discrete-time Markov model </em>
<p>

## The relationship between the transition matrix and rate matrix ##

What is the relationship between $\mathbf{T}^{(\tau)}$ and $\mathbf{K}$?

Consider the time-evolution of populations according to the master equation $\frac{d}{dt}\mathbf{p}(t) = \mathbf{K} \mathbf{p}$. After some small time interval $\delta t << \tau$ has elapsed, the populations have changed by

$$ \delta \mathbf{p} = \mathbf{K}\mathbf{p}(t) \delta t $$

so that 

$$ \mathbf{p}(t+\delta t) = \mathbf{p}(t) + \delta \mathbf{p} = (\mathbf{1} + \mathbf{K} \delta t)\mathbf{p}(t) $$


<p align="center">
<img src="https://user-images.githubusercontent.com/123431/234604421-621aaf62-7cc8-4eed-9641-1aa300534b0f.png" width="400">
<br><em>Figure 6</em>
<p>


If the time window $\tau$ is divided up into $N$  small intervals (such that $N \delta t = \tau$), iteration of the above  yields

$$ \mathbf{p}(t+N\delta t) = (\mathbf{1} + \mathbf{K} \delta t)^N\mathbf{p}(t) $$

Taking the limit where $N \rightarrow \infty$ and $\delta t \rightarrow 0$, we get

$$ \mathbf{p}(t+\tau) = \lim_{N \rightarrow \infty} (\mathbf{1} + \mathbf{K} \frac{\tau}{N})^N\mathbf{p}(t) = \exp(\mathbf{K}\tau)\mathbf{p}(t) $$

Therefore,

$$ \mathbf{T}^{(\tau)} = \exp(\mathbf{K}\tau) $$


### $\mathbf{T}^{(\tau)}$ and $\mathbf{K}$ share eigenvectors

If we write the matrix exponential as an Euler series, we can easily see that $\mathbf{T}^{(\tau)}$ and $\mathbf{K}$ share eigenvectors.  

$$ \mathbf{T}^{(\tau)}\psi_i^R = \exp(\mathbf{K}\tau) \psi_i^R $$

$$ = [1 + \mathbf{K}\tau + \frac{1}{2!}\mathbf{K}^2\tau^2 + \frac{1}{3!}\mathbf{K}^3\tau^3 + ...] \psi_i^R $$

$$ = [1 + \lambda_n\tau + \frac{1}{2!}\lambda_i^2\tau^2 + \frac{1}{3!}\lambda_i^3\tau^3 + ...]  \psi_i^R $$

$$ \mathbf{T}^{(\tau)} \psi_i^R = \exp(\lambda_i \tau) \psi_i^R $$

Apparently, the eigenvalues of $ \mathbf{T}^{(\tau)}$, $\mu_i$, are $\exp(\lambda_i \tau)$.  **This means we can get information about the timescales of the continuous-time dynamics (i.e. $\lambda_i$) directly through the discrete-time transition matrix**:

$$ \lambda_i = \log(\mu_i)/\tau$$

Useful quantities to define are the so-called **implied timescales** of each eigenmode relaxation, $\tau_i = -1/\lambda_i$.  We can compute this directly from the discrete-time transition matrix, using

$$ \boxed{ \tau_i = \frac{\tau}{-\ln(\mu_i)}  } $$



# References

**A master-equation approach to protein folding kinetics using a toy lattice model**
> Ozkan, S. Banu, Ken A. Dill, and Ivet Bahar. “Computing the Transition State Populations in Simple Protein Models.” Biopolymers 68, no. 1 (January 2003): 35–46. https://doi.org/10.1002/bip.10280.

**Coarse-grain master-equation approaches to protein folding kinetics from simulations**

> Buchete, Nicolae-Viorel, and Gerhard Hummer. “Coarse Master Equations for Peptide Folding Dynamics †.” The Journal of Physical Chemistry B 112, no. 19 (May 2008): 6057–69. https://doi.org/10.1021/jp0761665.

> Swope, William C., Jed W. Pitera, and Frank Suits. “Describing Protein Folding Kinetics by Molecular Dynamics Simulations. 1. Theory †.” The Journal of Physical Chemistry B 108, no. 21 (May 2004): 6571–81. https://doi.org/10.1021/jp037421y.







# Appendix

## Left and Right Eigenvectors

The eigenvectors $\psi$ referred to in linear algebra are usually *right* eigenvectors:

$$ \mathbf{K} \psi^R = \lambda \psi^R $$

The *left* eigenvectors are defined by

$$ \psi_i^L \mathbf{K} = \lambda_i \psi_i^L $$

In the above expression they multiply the matrix as row vectors.   The left and the right eigenvectors are related through the transpose of $\mathbf{K}$, as you can verify in the exercise below:

> **Exercise.**  Show that the left eigenvectors are the right eigenvectors of $\mathbf{K}^T$ and vice versa.  *Hint:* Take the transpose of both sides of the equation $\mathbf{K} \psi^R = \lambda \psi^R$.  Recall that by the definition of matrix multiplication,  $(\mathbf{ABC})^T = \mathbf{C}^T\mathbf{B}^T\mathbf{A}^T.$ 


Now, consider $\mathbf{V}$ as the matrix whose columns are right eigenvectors $\psi^R_i$ of $\mathbf{K}$.  Since $\mathbf{V}^{-1}\mathbf{KV} = \mathbf{\Lambda}$ is a diagonal matrix, it must be equal to its own transpose:

$$ \mathbf{V}^{-1}\mathbf{KV} = (\mathbf{V}^{-1}\mathbf{KV})^T = \mathbf{V}^T\mathbf{K}^T (\mathbf{V}^{-1})^T $$

The last term implies that $(\mathbf{V}^{-1})^T$  has the *left* eigenvectors $\psi_i^L$ as its column vectors.  In other words, $\mathbf{V}^{-1}$ is a matrix whose *rows* are the left eigenvectors $\psi_i^L$.   

Since $\mathbf{V}^{-1} \mathbf{V} = \mathbf{1}$, this also means that left and right eigenvectors must obey $\psi_i^L \cdot \psi_j^R = \delta_{ij}$).  Each set of $\psi_i^L$ or $\psi_i^R$ are not in general orthonormal, but through normalization, the products of left and right eigenvector can always be made to equal 1 (when $i=j$) or 0 ($i \neq j$). In the case that the matrix $\mathbf{K}$ is symmetric (i.e. $\mathbf{K}^T = \mathbf{K}$), the left and right are equal to each other, and there is a single set of orthonormal eigenvectors.

## Using left and right eigenvectors in the master equation solution

Recall that in the eigenbasis coordinate system, the solution to the master equation is a column vector $\mathbf{p}'(t)$ whose elements are

$$ p_i'(t) = p_i'(0) \exp (\lambda_i t) $$

Using $\mathbf{Vp}' = \mathbf{p}$, we can transform back to the original coordinate system:

$$ \mathbf{p}(t) = \mathbf{Vp}'(t) = \sum_i \psi_i^R p_i'(0) \exp (\lambda_i t) $$

Next, using $\mathbf{p}' = \mathbf{V}^{-1}\mathbf{p}$, we can get $p_i'(0)$ in terms of the original coordinate system.   Since $\mathbf{V}^{-1}$ is a matrix whose rows are the left eigenvectors, $\psi^L_i$, the $i^{th}$ element of $\mathbf{V}^{-1}\mathbf{p}(0)$ is

$$ p_i'(0) = (\psi^L_i)^T\mathbf{p}(0) =  \psi^L_i \cdot \mathbf{p}(0) $$

Thus, the complete solution of the master equation is

$$ \mathbf{p}(t) = \sum_i [ \psi^L_i \cdot \mathbf{p}(0)  ] \psi_i^R \exp (\lambda_i t) $$

