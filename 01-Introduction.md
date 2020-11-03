# Introduction
## Markov State Models: what are they?
   * A model for dynamics of a system using probabilistic jumps between a set of conformational states, where each jump only depends on where you are now and not where you have been   
   
![msm network](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/intro/ntl9_network_voelz.png)   
*Kinetic network of NTL9 folding, Voelz et al. JACS. 2010.*

## Markov State Models: what are the benefits?
   * Allows you to combine large numbers of simulations into one model (large numbers of trajectories are a more efficient way to sample compared to a single trajectory)   
   * Gives you both thermodynamics and kinetics   
   * Kinetic network can show you pathways, barriers, and bottlenecks   
   * They are easy to interpret: eigenvectors show you the slowest motions ranked in order and the corresponding eigenvalues give the implied timescales of these motions   

## Typical Steps:
1. Featurize
2. Dimensionality reduction
3. Cluster
4. Form MSM
   * Count transitions between states
   * Form transition probability matrix
   * Determine eigenvalues and eigenvectors of transition matrix
5. Lumping
6. Observables, transition pathways, metastable sets

![steps](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/featurization/steps_traj_to_msm_husic.png)   
*Going from trajectories to observables, Husic and Pande. JACS. 2018*   

![funnel](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/featurization/steps_funnel.png)   
*Typical steps of determining a MSM state; which in general should help you funnel down to one state label, reducing the descriptors used to quantify the conformational change at each step, Harrigon et al. Biophysical Journal. 2017*

## Python basics and tricks to make things easier

### Loading folding@home trajectories into python
Concatenate trajectories, then align, using gromacs tools in a bash script   
```bash
#!/bin/bash
  
mkdir TRAJECTORIES
for i in {0..39}; do # RUNS
    for j in {0..199}; do # CLONES
        cd RUN$i/CLONE$j
        mkdir RUN${i}CLONE$j
        cp ~/server2/projects/Gromacs/p14137/index.ndx RUN${i}CLONE$j
        cp frame0.tpr RUN${i}CLONE$j
        count=0
        for k in results*; do
            cp results$count/traj_comp.xtc RUN${i}CLONE$j/traj_$count.xtc
            count=$(($count+1)); done
        cd RUN${i}CLONE$j
        for k in {0..9}; do mv traj_$k.xtc traj_0$k.xtc; done
        gmx trjcat -f *xtc -o traj.xtc
        echo -e "1\n24\n" | gmx trjconv -f traj.xtc -s frame0.tpr -n index.ndx -pbc mol -center -o RUN${i}CLONE$j.xtc
        mv RUN${i}CLONE$j.xtc ../../../TRAJECTORIES
        cd ../../..
        rm -rf RUN${i}/CLONE$j/RUN${i}CLONE$j; done; done
```

load all trajectories into python
```python
gro = 'RUN2/run2_nw.gro' #unbound gro
bound_gro = 'RUN21/run21_frame0_nw.gro'
b_gro = md.load('RUN21/run21_frame0_nw.gro')
trj_folder = '/media/tun37047/My Passport/PROJ14137/TRAJECTORIES/'
runs = range(40)

clones = [glob.glob(f'{trj_folder}RUN{x}CLONE*') for x in runs]
total = len(glob.glob(f'{trj_folder}RUN*CLONE*'))
clones_dict = {k:v for (k, v) in zip(range(total), np.concatenate(clones))}
exrmsd_trj = coor.load(list(clones_dict.values()), features=exrmsd_feat1, stride=10)
```
### Using dictionaries to label trajectories 
