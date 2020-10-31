Below are described some mathematical concepts behind MSMs, highlighting specific vocabulary that is useful to understanding how they work. 

Much of the theory behind MSM was developed in the applied math community (specifically by [Christof Schütte](https://www.zib.de/members/schuette) at the Zuse Institute in Berlin ([ZIB](https://www.zib.de/)). For those of us without a math background, these papers can be hard to digest because of all the formal definitions and use of Theorems, Propositions, Proofs, Lemmas, etc.

# Discrete-time Markov processes

A Markov process is a dynamical process that is **[stochastic](https://en.wikipedia.org/wiki/Stochastic_process)**, which means it has some element of random chance.  A dynamical process that is **Markovian** is one where the future state of a system depends *only* on the current state of the system, and not on the past history of system.   Such processes are named after Russian mathematician [Andrey Markov](https://en.wikipedia.org/wiki/Andrey_Markov).  You might also hear the phrase "[Markov chain](https://en.wikipedia.org/wiki/Markov_chain)", or "Markov jump process" -- these are essentially interchangeable.

A good example of a Markov process is a board game, like Monopoly, where you roll the dice to determine which space on the board to travel next.  The "time" in the game is *discrete* -- it progresses in discrete steps with each roll of the dice.  

Let's consider a simple two-state Markov process:

![steps](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/math_background/markov_jump.png)   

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
	p_{11} & p_{12} \\
	p_{21} & p_{22} \end{bmatrix}
	= \begin{bmatrix}
	0.6 & 0.1 \\
	0.4 & 0.9 \end{bmatrix}
-->
<img src="https://render.githubusercontent.com/render/math?math=%5Cmathbf%7BT%7D%20%3D%20%5Cbegin%7Bbmatrix%7D%0A%09p_%7B11%7D%20%26%20p_%7B12%7D%20%5C%5C%0A%09p_%7B21%7D%20%26%20p_%7B22%7D%20%5Cend%7Bbmatrix%7D%0A%09%3D%20%5Cbegin%7Bbmatrix%7D%0A%090.6%20%26%200.1%20%5C%5C%0A%090.4%20%26%200.9%20%5Cend%7Bbmatrix%7D">

Using the transition matrix, propagating the population flow in discrete time steps *t*= 0, 1, 2, ... can be accomplished by matrix multiplication.  Consider the state populations p<sub>1</sub>(*t*), p<sub>2</sub>(*t*)  at some (discrete) time *t*, stored in a column vector **p**(*t*) = (p<sub>1</sub>, p<sub>2</sub>)(*t*).   The populations at the next time step can be obtained by multiplying the population column vector **p**(*t*) by the matrix **T** to get **p**(*t*+1).

<!-- Encoded with https://jsfiddle.net/8ndx694g/ 

\mathbf{p}(t+1) = \mathbf{T} \mathbf{p}(t) = \begin{bmatrix}
	p_{11} & p_{12} \\
	p_{21} & p_{22} \end{bmatrix} \begin{pmatrix}
	p_1 \\
	p_2 \end{pmatrix}
-->
<img src="https://render.githubusercontent.com/render/math?math=%5Cmathbf%7Bp%7D(t%2B1)%20%3D%20%5Cmathbf%7BT%7D%20%5Cmathbf%7Bp%7D(t)%20%3D%20%5Cbegin%7Bbmatrix%7D%0A%09p_%7B11%7D%20%26%20p_%7B12%7D%20%5C%5C%0A%09p_%7B21%7D%20%26%20p_%7B22%7D%20%5Cend%7Bbmatrix%7D%20%5Cbegin%7Bpmatrix%7D%0A%09p_1%20%5C%5C%0A%09p_2%20%5Cend%7Bpmatrix%7D">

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
\sum_{i} p_{ij} = 1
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

Does this process converge on some set of populations in the limit of *n* 


### Detailed balance 

Finally, in order for a stochastic matrix to properly describe molecular kinetics, it must obey **detailed balance**.

p.s. A good paper that discusses this is Deuflhard et al. Linear Algebra and its Applications 315 (2000) 39–59





## Graphs and Networks

# Relation to continuous-time master equation

-- Notes on continuous- and discrete-time chemical master equation kinetics