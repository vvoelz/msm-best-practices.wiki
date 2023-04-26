Below are described some mathematical concepts behind MSMs, highlighting specific vocabulary that is useful to understanding how they work. 

Much of the theory behind MSM was developed in the applied math community (specifically by [Christof Schütte](https://www.zib.de/members/schuette) at the Zuse Institute in Berlin ([ZIB](https://www.zib.de/)), and the Frank Noé group at Freie Universität Berlin (http://www.mi.fu-berlin.de/en/math/groups/ai4s). For those of us without a math background, these papers can be hard to digest because of all the formal definitions and use of Theorems, Propositions, Proofs, Lemmas, etc.

This material is organized into three main sections:

* [[Discrete-time Markov processes]]
* [[The Continuous-time Master Equation]]
* [[The Variational Approach to Conformational Dynamics]]


# Discrete-time Markov processes

A Markov process is a dynamical process that is **[stochastic](https://en.wikipedia.org/wiki/Stochastic_process)**, which means it has some element of random chance.  A dynamical process that is **Markovian** is one where the future state of a system depends *only* on the current state of the system, and not on the past history of system.   Such processes are named after Russian mathematician [Andrey Markov](https://en.wikipedia.org/wiki/Andrey_Markov).  You might also hear the phrase "[Markov chain](https://en.wikipedia.org/wiki/Markov_chain)", or "Markov jump process" -- these are essentially interchangeable.

A good example of a Markov process is a board game, like Monopoly, where you roll the dice to determine which space on the board to travel next.  The "time" in the game is *discrete* -- it progresses in discrete steps with each roll of the dice.  

Let's consider a simple two-state Markov process:

![markov](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/math_background/markov_jump.png)   

This is a simple game, where we start at one of the states (either state 1 or state 2), and roll a die to determine where to go next.  The labels on the arrows tell you the probability of making each move.   If we want to implement this game, we could use a ten-sided die and follow these rules:

* In state 1: If we roll a 6 or less, we stay where we are; otherwise (7 or higher) we move to state 2.
* In state 2: If we roll a 1, we move to state 1; otherwise we stay where we are.

Even though this game is very simple, there are some interesting non-trivial questions about how the game will play out:
* On average, what proportion of time will we spend in state 1 versus state 2?
* On average, how many rolls will it take to reach state 1 from state 2, and vice versa?

We *could* answer these questions by considering the time-average of states visited, as time goes to infinity.  But perhaps a more useful approach would be to consider an *ensemble* of players, all playing this game at the same time.  If 100% of the players start in state 1, then in the next time step 60% will remain there, and 40% will move to state 2.

## Stochastic matrices

To describe the population flow over time, we can use a **transition matrix**, which we will call **T**:

<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\mathbf{T} = \begin{bmatrix}
	p_{11} & p_{21} \\
	p_{12} & p_{22} \end{bmatrix}
	= \begin{bmatrix}
	0.6 & 0.1 \\
	0.4 & 0.9 \end{bmatrix}
-->
<img src="https://render.githubusercontent.com/render/math?math=%5Cmathbf%7BT%7D%20%3D%20%5Cbegin%7Bbmatrix%7D%0A%09p_%7B11%7D%20%26%20p_%7B21%7D%20%5C%5C%0A%09p_%7B12%7D%20%26%20p_%7B22%7D%20%5Cend%7Bbmatrix%7D%0A%09%3D%20%5Cbegin%7Bbmatrix%7D%0A%090.6%20%26%200.1%20%5C%5C%0A%090.4%20%26%200.9%20%5Cend%7Bbmatrix%7D">

Here, *p<sub>ij</sub>* is the probability of transitioning from state *i* to state *j*.

Using the transition matrix, propagating the population flow in discrete time steps *t*= 0, 1, 2, ... can be accomplished by matrix multiplication.  Consider the state populations p<sub>1</sub>(*t*), p<sub>2</sub>(*t*)  at some (discrete) time *t*, stored in a column vector **p**(*t*) = (p<sub>1</sub>, p<sub>2</sub>)(*t*).   The populations at the next time step can be obtained by multiplying the population column vector **p**(*t*) by the matrix **T** to get **p**(*t*+1).

<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\mathbf{p}(t+1) = \mathbf{T} \mathbf{p}(t) = \begin{bmatrix}
	p_{11} & p_{21} \\
	p_{12} & p_{22} \end{bmatrix} \begin{pmatrix}
	p_1 \\
	p_2 \end{pmatrix}
-->
<img src="https://render.githubusercontent.com/render/math?math=%5Cmathbf%7Bp%7D(t%2B1)%20%3D%20%5Cmathbf%7BT%7D%20%5Cmathbf%7Bp%7D(t)%20%3D%20%5Cbegin%7Bbmatrix%7D%0A%09p_%7B11%7D%20%26%20p_%7B21%7D%20%5C%5C%0A%09p_%7B12%7D%20%26%20p_%7B22%7D%20%5Cend%7Bbmatrix%7D%20%5Cbegin%7Bpmatrix%7D%0A%09p_1%20%5C%5C%0A%09p_2%20%5Cend%7Bpmatrix%7D">

In our specific example above, if we start 100% of the population in state 1, then in the next step we will obtain a population vector like so:

<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\begin{bmatrix}
	0.6 & 0.1 \\
	0.4 & 0.9 \end{bmatrix} \begin{pmatrix}
	1 \\
	0 \end{pmatrix} = \begin{pmatrix}
	0.6(1) + 0.1(0) \\
	0.4(1) + 0.9(0) \end{pmatrix} = \begin{pmatrix}
	0.6 \\
	0.4 \end{pmatrix}
-->
<img src="https://render.githubusercontent.com/render/math?math=%5Cbegin%7Bbmatrix%7D%0A%090.6%20%26%200.1%20%5C%5C%0A%090.4%20%26%200.9%20%5Cend%7Bbmatrix%7D%20%5Cbegin%7Bpmatrix%7D%0A%091%20%5C%5C%0A%090%20%5Cend%7Bpmatrix%7D%20%3D%20%5Cbegin%7Bpmatrix%7D%0A%090.6(1)%20%2B%200.1(0)%20%5C%5C%0A%090.4(1)%20%2B%200.9(0)%20%5Cend%7Bpmatrix%7D%20%3D%20%5Cbegin%7Bpmatrix%7D%0A%090.6%20%5C%5C%0A%090.4%20%5Cend%7Bpmatrix%7D">

In general, if we have *N* states, the Markov process can be described by an *N* x *N* transition matrix.  Any such matrix is called a **[stochastic matrix](https://en.wikipedia.org/wiki/Stochastic_matrix)**.
Any transition matrix that describes a Markov


### IMPORTANT NOTE ABOUT NOMENCLATURE!

An annoying thing about standard matrix notation for stochastic matrices is that elements of matrices are denoted *T*<sub>*ij*</sub>, where *i* is the row index, and *j* is the column index.  This means that *T*<sub>*ij*</sub> is the probability of transitioning from state *j* to *i*, which is confusing.  When written in papers (including ours), you will often see something like "elements *T*<sub>*ji*</sub> are the probabilities of transitioning from state *i* to *j*".

In other papers, this issue is (perhaps even more annoyingly) addressed by using **left-multiplication** of the transition matrix, like so:

<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\mathbf{p}^{T}(t+1) = \mathbf{p}^{T}(t) \mathbf{T} 
-->
<img src="https://render.githubusercontent.com/render/math?math=%5Cmathbf%7Bp%7D%5E%7BT%7D(t%2B1)%20%3D%20%5Cmathbf%7Bp%7D%5E%7BT%7D(t)%20%5Cmathbf%7BT%7D%20">

In this scheme, **p**<sup>*T*</sup> is a (1 x *N*) *row* vector (i.e. the transpose of a standard *N* x 1 column vector), which is being left-multiplied by **T** to get a new row vector.   This way, elements *T*<sub>*ij*</sub> contain the probabilities of transitioning from state *i* to *j*.

This nomenclature issue may seem trivial, but it has real consequences when you are trying to deal with transition matrices in python packages like PyEMMA or MSMBuilder.  To avoid confusion, these packages store the transition matrix where `T[i][j]` is the probability of transitioning from state *i* to *j*.  If you are interested in knowing the left and right eigenvectors of **T** (see below), you need to know what convention the program is using!

### Properties of Stochastic Matrices

Stochastic matrices have some particular properties:

* Because entries are probabilities, all entries must be non-negative, and not greater than 1.   

* Because the probability of transitions must be conserved (i,e. the probability of transitioning from state *i* to any possible state *j* must be 1), all *columns* of **T** must sum to 1: <img src="https://render.githubusercontent.com/render/math?math=%5Csum_%7Bi%7D%20p_%7Bij%7D%20%3D%201">
<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\sum_{i} T_{ij} = 1
-->

Because stochastic matrices satisfy these properties, and also are subject to the **[Perron-Frobenius Theorem](https://en.wikipedia.org/wiki/Perron%E2%80%93Frobenius_theorem)**, it furthermore follows that they have a unique **spectrum** of eigenvalues:<sup>*</sup>
* **T** has a largest (dominant) eigenvalue λ<sub>1</sub> = 1.
* The remaining eigenvectors of **T**, λ<sub>*i*</sub> for *i* = 2, 3, ... *N* all have magnitudes |λ<sub>*i*</sub>| < 1.  (Note: at this point, these *could* be complex numbers, but these must be real if we impose detailed balance, see below)

<sup>*</sup>A matrix's **[spectrum](https://en.wikipedia.org/wiki/Spectrum_of_a_matrix)** is its distribution of eigenvalues.  Techniques that examine this spectrum are sometimes called "spectral methods" or "spectral analysis". 

For the time-being, let's assume that our transition matrix **T** does obey detailed balance, such that the non-dominant eigenvalues λ<sub>*i*</sub> for *i* = 2, 3, ... *N* are real, with a magnitude less than 1.  In this case, let's consider what happens to the population of states upon repeated multiplication of **T**:

<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\begin{eqnarray}
\mathbf{p}(t+1) &= \mathbf{T}\mathbf{p}(t) \\
\mathbf{p}(t+2) &= \mathbf{T}\mathbf{p}(t+1) = \mathbf{T}\mathbf{T}\mathbf{p}(t) = \mathbf{T}^2\mathbf{p}(t) \\
...\\
\mathbf{p}(t+n) &= \mathbf{T}^n\mathbf{p}(t) 
\end{eqnarray} -->
<img src="https://render.githubusercontent.com/render/math?math=%5Cbegin%7Beqnarray%7D%0A%5Cmathbf%7Bp%7D(t%2B1)%20%26%3D%20%5Cmathbf%7BT%7D%5Cmathbf%7Bp%7D(t)%20%5C%5C%0A%5Cmathbf%7Bp%7D(t%2B2)%20%26%3D%20%5Cmathbf%7BT%7D%5Cmathbf%7Bp%7D(t%2B1)%20%3D%20%5Cmathbf%7BT%7D%5Cmathbf%7BT%7D%5Cmathbf%7Bp%7D(t)%20%3D%20%5Cmathbf%7BT%7D%5E2%5Cmathbf%7Bp%7D(t)%20%5C%5C%0A...%5C%5C%0A%5Cmathbf%7Bp%7D(t%2Bn)%20%26%3D%20%5Cmathbf%7BT%7D%5En%5Cmathbf%7Bp%7D(t)%20%0A%5Cend%7Beqnarray%7D">

Does this process converge on some set of populations in the limit of *n* &#8594; &#8734;?  Indeed it does!  Assuming that **T** is of full rank and that its eigenvectors span the *N*-dimensional vector space, consider that any population vector **p** can be described as some linear combination of the (right) eigenvectors of **T**, ψ<sub>i</sub>:
<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\mathbf{p} = \sum_i c_i \psi_i -->
<img src="https://render.githubusercontent.com/render/math?math=%5Cmathbf%7Bp%7D%20%3D%20%5Csum_i%20c_i%20%5Cpsi_i">

where *c*<sub>*i*</sub> are linear coefficients.  Because **T** ψ<sub>i</sub> = λ<sub>i</sub> ψ<sub>i</sub>,  each multiplication of **T** scales the *i*<sup>th</sup> component by its corresponding eigenvalue:

<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\mathbf{T}^n\mathbf{p} = \sum_i c_i \lambda_i^n \psi_i -->
<img src="https://render.githubusercontent.com/render/math?math=%5Cmathbf%7BT%7D%5En%5Cmathbf%7Bp%7D%20%3D%20%5Csum_i%20c_i%20%5Clambda_i%5En%20%5Cpsi_i%20">

Since |λ<sub>*i*</sub>| < 1 for *i* = 2, 3, ... *N*, as *n* &#8594; &#8734; all these components shrink to zero, and the limit will converge to *c*<sub>1</sub> ψ<sub>1</sub>.  Thus, the dominant eigenvector represents the **equilibrium populations**.  We can choose to normalize this eigenvector anyway we wish, so let's normalize it such that its elements sum to 1, like a proper population vector, and give it a special name, **π**.  Each element π<sub>*i*</sub> is the equilibrium population of state *i*.  Another name for this vector is the **stationary state** (or stationary eigenvector), since

<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\mathbf{T}\mathbf{\pi} = \mathbf{\pi} -->
<img src="https://render.githubusercontent.com/render/math?math=%5Cmathbf%7BT%7D%5Cmathbf%7B%5Cpi%7D%20%3D%20%5Cmathbf%7B%5Cpi%7D">

### Detailed balance 

Finally, in order for a stochastic matrix to properly describe molecular kinetics, it must obey **detailed balance**.  Detailed balance is the consequence of **microscopic reversibility**.   In statistical mechanics, the the number of microscopic transitions from any state *i* to any state *j* must be the same in both directions at equilibrium.  In the context of the simple two-state Markov jump game described above, detailed balance says that the number of jumps from state 1 to state 2 must be the same as the number of jumps from state 2 to state 1.   This is obvious if we think about a single player, whose time-averaged behavior reflects the ensemble average -- the number of jumps has to be the same in both directions.  Similarly, statistical mechanics says that a protein molecule in solution, if given enough time, will visit all possible conformational states.   A protein in solution will continually fold and unfold stochastically, but the number of folding events must be equal to the number of unfolding events.

Consider a trajectory of *N* Markov jumps, where *N* is very large.  The number of jumps from state *i* to state *j* is expected to be the number of steps where we start from state *i*, *N*π<sub>*i*</sub>, times the probability of making a jump from state *i* to state *j*, *p<sub>ij</sub>*.   We should expect the same number in the reverse direction as well, *N*π<sub>*j*</sub> p<sub>ji</sub>*.  Equating these two expressions, and canceling a factor of *N* from each side, we obtain the detailed balance condition:

<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\pi_i p_{ij} = \pi_j p_{ji} -->
<img src="https://render.githubusercontent.com/render/math?math=%5Cpi_i%20p_%7Bij%7D%20%3D%20%5Cpi_j%20p_%7Bji%7D">

Rearranging this expression, the ratio of equilibrium populations for states *i* and *j* are equal to the ratio of the incoming and outgoing transition probabilities:

<!-- Encoded with https://jsfiddle.net/8ndx694g/ 
\frac{\pi_i}{\pi_j} = \frac{p_{ji}}{p_{ij}}  -->
<img src="https://render.githubusercontent.com/render/math?math=%5Cfrac%7B%5Cpi_i%7D%7B%5Cpi_j%7D%20%3D%20%5Cfrac%7Bp_%7Bji%7D%7D%7Bp_%7Bij%7D%7D%20">

In our example above, we can use detailed balance to compute the equilibrium populations from the ratio  π<sub>1</sub>/π<sub>2</sub> = p<sub>21</sub>/p<sub>12</sub> = 0.1/0.4 = 1/4.   Thus, state 2 has four times the equilibrium population of state 1, i.e. **π** = (0.2, 0.8).  You can verify this for yourself by calculating the stationary eigenvector of **T**.

It should be noted that for detailed balance to be enforced, the above expression *must* hold for *all* pairs of states *i* and *j*.  This is a significant constraint to place on a Markov process.  For instance, a random assignment probabilities *p_<sub>ij</sub>* to a collection of *N* > 2 states is very likely to *not* obey detailed balance.   

Here's simple example of system that does *not* obey detailed balance:

![markov_cycle](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/math_background/markov_jump_cycle.png)   

In this Markov jump process, the net flow of population proceeds in the counter-clockwise direction.  Because the clockwise and counter-clockwise transition probabilities are the same for all states, all states will be visited the same number of times, and thus have the same population on average. Therefore, detailed balance is violated: π<sub>i</sub> = π<sub>j</sub>, but *p<sub>i</sub>* does *not* equal *p<sub>j</sub>*.  Indeed, the system is never truly in "equilibrium", even though the average populations may stabilize over time.  Instead we say that the system converges to a **non-equilibrium** steady-state.

Non-equilibrium Markov processes are interesting entities in and of themselves, which arise when describing molecular systems which generate entropy (i.s. dissipate heat), say, when a molecule is a constant fluid flow. There has been some interesting work done on this recently by Knoch and Speck (see References).


## Graphs and Networks

[Graph Theory](https://en.wikipedia.org/wiki/Graph_theory) uses another set of mathematical concepts you should be aware of.  A **graph** is defined as a collection of **nodes** (sometimes called *vertices* or *points*), where pairs of nodes are connected by **edges** (or links).  There is a whole taxonomy of different kinds of graph structures that can exist, with MSMs being a small subset of these.

Some graph vocabulary you should know:

* **directed** vs. **undirected**  graphs.  An *undirected* graph is one where two nodes are connected by edge with no directionality.   An edge (*i*, *j*) is the same as an edge (*j*, *i*).   A *directed* graph is one where the edges have directionality, so that an an edge (*i*, *j*) is unique from an edge (*j*, *i*).  Visually, you can imagine that the edge is an *arrow*, rather than a line.

* **cyclic** vs. **acyclic** graphs.  A *cyclic* graph is one where it is possible to start at one node, and loop back to your starting 
 point by traveling to other nodes.  An *acyclic* graph is one that contains no loops.  The structure of such graphs are often branch-like or organized in layers.  

* **ergodic** vs. **non-ergodic** graphs.   *Ergodicity* is the ability to visit every state from every other state.  This is an important issue when constructing MSMs of molecular kinetics from trajectory data.  Often times, due to finite sampling issues, a transition is observed from *i* to *j*, but no transitions are observed from *j* to any other state.  Naively setting *p<sub>ji</sub>* = 0 would violate detailed balance, so often such states removed from the set of states in a procedure called **ergodic trimming**. (Cite Caflisch paper in trimming)

Using this vocabulary, we can classify MSMs as directed and ergodic graphs, for which every pair of nodes *must* have two directed edges, (*i*, *j*) and (*j*, *i*).  MSMs are most often cyclic (i.e. they allow cycles) but in some cases may happen to be acyclic.

There also a relatively recent field called [Network Theory](https://en.wikipedia.org/wiki/Network_theory) dedicated to the study of large collections of objects (the genome, protein signaling networks, internet sites, social connections) and how they are related by their graph structure.   



# The continuous-time master equation

See: [Notes_on_master_equation_kinetics.pdf](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/math_background/notes-on-chemical-master-eq/Notes_on_master_equation_kinetics.pdf)



# References

*** p.s. A good paper that discusses this is Deuflhard et al. Linear Algebra and its Applications 315 (2000) 39–59

Knoch, Fabian, and Thomas Speck. “Cycle Representatives for the Coarse-Graining of Systems Driven into a Non-Equilibrium Steady State.” New Journal of Physics 17, no. 11 (November 3, 2015): 115004. [https://doi.org/10.1088/1367-2630/17/11/115004](https://doi.org/10.1088/1367-2630/17/11/115004).

Knoch, Fabian, and Thomas Speck. “Non-Equilibrium Markov State Modeling of Periodically Driven Biomolecules.” The Journal of Chemical Physics 150, no. 5 (February 7, 2019): 054103. [https://doi.org/10.1063/1.5055818](https://doi.org/10.1063/1.5055818).



