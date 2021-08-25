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
in the echo line; I am passing index groups to trjconv.     
The first is for alignment; I pass 1 for protein     
The second is for which atoms to keep, I pass 24 for protein and ligand     
for protein only systems "1\n1\n" would align to protein, and keep only protein     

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
Labeling binding events using a dictionary can be useful for visualization and plotting

```python
runs_dict = {}    # count the number of clones in each run
runs_counter = [0] * (len(runs) + 1)
for i in range(len(runs)):
    runs_counter[i + 1] = len(clones[i]) + runs_counter[i]
    for j in range(runs_counter[i], runs_counter[i + 1]):
        runs_dict[j] = i  

start_unbound = list(range(20))  # first 20 runs all start unbound
bound_class = {}

# label trajectories that start unbound and have a binding event and repeat for other classes
for key, value in runs_dict.items():
    if value in start_unbound:
        if exrmsd_trj[key].min() < 0.45:
            bound_class.update({key: 'utb'})   # utb = unbound to bound

## use to plot separately
fig8, axes8 = plt.subplots(2,2, figsize=(12.8,9.6))
for ax, bs in zip(axes8.flat, ['btb', 'btu', 'utb', 'utu']):
    keys = []
    for k,v in bound_class.items():
        if v == bs:
            keys.append(vamp_4skip5_sep_400_output[k])
    cat = np.concatenate(keys)
    pyemma_plots.plot_free_energy(cat[:,0], cat[:,1], ax=ax)
    ax.set_title(bs, fontsize=16)
    ax.set_xlim(-2.2, 2.2)
    ax.set_ylim(-2.5,2.5)
axes8[0][0].set_ylabel('IC 2', fontsize=16)
axes8[1][0].set_ylabel('IC 2', fontsize=16)
axes8[1][0].set_xlabel('IC 1', fontsize=16)
axes8[1][1].set_xlabel('IC 1', fontsize=16)
fig8.tight_layout()
```

![four class](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/intro/seperate_vamp_space.png)

### Save as you go
many pyemma objects (eg. featurizer, tica, cluster, MSM object) have object.save() functions to save the object in its current state.   
they also have object.write_to_hdf5() functions to save the transformed trajectories to a hdf5 file (an increasingly popular binary file format)

here's an example on saving after tica, then reloading the data to cluster
```python
import pyemma.coordinates as coor
import pyemma

tica = coor.tica(data=data, lag=10, kinetic_map=False, commute_map=True, var_cutoff=0.9)

tica.save('tica_object.h5') # save the object if you want all functionality 

tica.write_to_hdf5('tica_trajectories.h5')

## in new script or at a later time

tica_data = coor.load('tica_trajectories.h5') # load this to plot or cluster

tica_object = pyemma.load('tica_object.h5') # load this if you need to maybe use tica_object.transform(new_data) to transform new trajectories (or a different system) into the same tica space to compare
```
Alternatively you can save the transformed trajectories as numpy arrays   
This allows loading one trajectory at a time
```python
import pyemma.coordinates as coor
import pyemma
import numpy as np

tica = coor.tica(data=data, lag=10, kinetic_map=False, commute_map=True, var_cutoff=0.9)
tica_output = tica.get_output()

for i in range(len(tica_output)):
    with open(f'tica_output_{i:03d}.npy','wb') as handle:            # {i:03d} turns i into a 3 digit number starting with 0s
        np.save(handle, tica_output[i])

## in a second script or at a later time

tica_data = [coor.load(f'tica_output_{i:03d}.npy') for i in range(100)]
## or   
tica_data = [np.load(open(f'tica_output_{i:03d}.npy',"rb")) for i in range(100)]
```
