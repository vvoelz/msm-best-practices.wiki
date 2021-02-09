# Featurization
   * Definition - Internal coordinates used to measure conformational change of interest
   * Why not use raw Cartesian coordinates?
      * Large errors can be caused by poor alignment of raw coordinates
      * It’s extremely difficult to capture both a global and local conformational change at the same time; you must align to one or the other
         * Especially true on larger conformational changes like folding

## Featurization: Common choices for folding or conformational change
   * Pairwise distances between alpha carbons
      * Downside - may miss sidechain conformational changes
   * Residue minimum heavy atom distance
      * more likely than alpha carbon distance to capture sidechain conformational change
      * fast sidechain conformational changes may add noise and make detecting slow backbone motions more difficult
      * the jumps occurring as the closest atom changes could cause artifacts
      * takes longer to calculate than alpha carbon distances
   * Pairwise distances between alpha and beta carbons
      * Including beta carbons captures parallel to antiparallel beta sheet transitions
      * Downside – pairwise distances gives an unusably large number of features on larger proteins

example of Pairwise distances between alpha and beta carbons
```python
import pyemma.coordinates as coor

pdb = 'my_starting_frame.pdb' # can also be .gro or anything else mdtraj will read
feat = coor.featurizer(pdb)
CA_CB = feat.select(f'name == CA or name == CB')
feat.add_distances(feat.pairs(CA_CB, excluded_neighbors=3))
dist_data = coor.source(files, features=feat)
```

   * Filtering out pairs of residues who never come close to each other or that never change can reduce the number of features
      * Filtering out pairs of residues where the distance never changes may reduces features from areas with no conformational changes
         * Small conformational changes that are functionally relevant have been reported (Ward et al. 2020, https://www.biorxiv.org/content/10.1101/2020.07.01.182725v2.full)

```python
dis_cutoff = 1.2 # 1.2 nm
std_cutoff = 0.03 # nm
outfile = 'outfile'

data_cat = np.concatenate(dist_data)

min_dist = traj_cat_pair.min(axis=0)
std_dist = traj_cat_pair.std(axis=0)

new_dists = np.where((min_dist < dis_cutoff) & (std_dist > std_cutoff))[0]
print('new distances size:', new_dists.shape)

out = np.zeros((len(new_dists), 2), dtype=np.int16)
label = feat.describe()
#Grab residue number from description to save
for i,j in enumerate(new_dists):
    tmp = label[j].split()
    out[i,0] = int(tmp[4])
    out[i,1] = int(tmp[10])

with open(outfile +'.npy','wb') as handle:
    np.save(handle, out)
    
dist_inds = np.load(open("outfile.npy","rb"))
feat1 = coor.featurizer(pdb)
feat1.add_distances(dist_inds)
```

More folding featurizations defined here [https://github.com/jgpattis/Desres-sars-cov-2-apo-mpro/blob/master/featurize_02.py
](https://github.com/jgpattis/Desres-sars-cov-2-apo-mpro/blob/master/featurize_02.py
)

## Featurization: Common choices for Binding
   * Distance between every 3rd ligand heavy atom and every 5th alpha carbons and pairwise every 5th alpha carbon distance
      * Captures global protein motions
      * Will capture off target binding

```python
ligand_res_name = 'CAR'
feat = coor.featurizer(bound_gro)
ligand_indices = [ a.index for a in feat.topology.atoms if a.element.symbol != 'H' and
                  a.residue.name == ligand_res_name]

feat = coor.featurizer(bound_gro)
ligand_indices3 = ligand_indices[::3]
ca_skip5 = feat.select_Ca()[::5]

feat_skip5 = coor.featurizer(bound_gro)
feat_skip5.add_distances(ca_skip5)
feat_skip5.add_distances(ca_skip5, indices2=ligand_indices3)
print(f'skip5 has {len(feat_skip5.describe())} distances')

skip5_trj = coor.source(files, features=feat_skip5, stride=2)
```

   * Distance between every 3rd ligand heavy atom and all alpha carbons within X nm of ligand bound pose
      * captures motions in binding site with higher resolution
      * may miss conformational changes far from binding site

```python
import mdtraj as md
cuttoff=1.0 # nm
bound_gro = 'RUN21/run21_frame0_nw.gro'
b_gro = md.load(bound_gro)

binding_site_neighbors = md.compute_neighbors(b_gro, cuttoff, ligand_indices,
                                              feat.select_Ca())[0]
feat_bs = coor.featurizer(bound_gro)
feat_bs.add_distances(binding_site_neighbors)
feat_bs.add_distances(binding_site_neighbors, indices2=ligand_indices3)
print('number of features is ', len(feat_bs.describe())
bs_trj = coor.source(files, features=feat_bs, stride=2)
```
![caro near binding site](https://github.com/vvoelz/msm-best-practices/blob/main/images_for_wiki/featurization/folD_near_binding_site.png)

   * Residue Minimum Distance
      * May capture sidechain contacts that don't capture a large change in alpha carbon
      * When the closest atom switches it may cause a jump in the trajectory

```python
feat = coor.featurizer(bound_gro)
min_dis = feat.add_residue_mindist(residue_pairs='all', scheme='closest-heavy', ignore_nonprotein=False)
min_dis_trj = coor.source(files, features=min_dis, stride=2)
```

### metrics for finding binding events
   * Aligning all frames to the protein backbone then taking the RMSD of the ligand heavy atoms compared to the bound state (what I’m calling external RMSD of the ligand)
      * Captures both rotational and translational movement where center of mass would only capture translational
      * Is a great quick and dirty way to count the number of binding/unbinding events
      * Is a great way to see if a tica component is correlated with binding/unbinding
      * Is a poor choice to make a MSM with, as it does not describe the unbound state well and make not be able to distinguish between multiple unbinding pathways

```python
def rmsd_try2(a,b):
    result = np.ndarray((a.shape[0],1), dtype='float32')
    N = b.shape[1]
    for i in range(a.shape[0]):
        result[i] = np.sqrt(np.sum((a[i] - b[0]) ** 2) / N)
    return result

def external_rmsd(traj, ref, ref_frame=0, atom_indices=None, alignment_indices=None):
    traj.superpose(ref, frame=ref_frame, atom_indices=alignment_indices, parallel=True)
    small_traj = traj.atom_slice(atom_indices)
    small_ref = ref.atom_slice(atom_indices)
    f = rmsd_try2(small_traj.xyz, small_ref.xyz)
    return f

exrmsd_feat1 = coor.featurizer(bound_gro)
exrmsd_feat1.add_custom_func(external_rmsd, 1, b_gro, atom_indices=ligand_indices,
                             alignment_indices=exrmsd_feat1.select_Backbone())
exrmsd_trj = coor.load(files, features=exrmsd_feat1, stride=10)
```