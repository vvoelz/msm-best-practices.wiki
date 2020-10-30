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

To describe the population flow of our ensemble of players over time, we can use a **transition matrix**, **T**:



## Graphs and Networks

# Relation to continuous-time master equation

-- Notes on continuous- and discrete-time chemical master equation kinetics