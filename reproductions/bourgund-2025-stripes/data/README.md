# Data

Distances are in sites, first along the chains and then across them, so `0,1` or `dx = 0, dy = 1` stands for neighbouring chains. Temperatures and energies are in units of the hopping $t_x$ along the chains. `beta` is the inverse temperature.

| Table | Content | Made by |
|---|---|---|
| `published_tables.csv` | measured hole correlations, and the published simulation, from Fig. 2 of the article | `code/src/workbook.py` |
| `published_figures.csv` | measured spin correlations, share of doubly occupied sites, imbalance between the chains, numbers of images, offsets, and more results of the published simulation, read from vector graphics | `code/src/figure_values.py` |
| `published_density.csv` | mean number of atoms on each of the 109 sites of the experiment, read from the colours of a map | `code/src/density_map.py` |
| `samples/` | samples of the tensor network, **preliminary** | see `code/src/README.md` |
| `tensor_network.csv` | correlations of the holes and spins in these samples, for 12 × 12 sites | `code/src/images.py` |
| `network_4x4.csv` | the same for 4 × 4 sites | `code/src/images.py` |
| `evaluation.csv` | changes of the correlations if the samples are evaluated in another way, numbers of atoms, densities of the two kinds of chains, and singlets | `code/src/images.py` |
| `other_states.csv` | changes of the correlations with another bond dimension or contraction, for 12 × 12 sites | `code/src/images.py` |
| `exact_4x4.csv` | exact correlations and energies on 4 × 4 sites for both models | `code/src/exact_lattice.py` |
| `network_energy.csv` | energy of the hopping in the states on 4 × 4 sites, **preliminary** | with the states, see `code/src/README.md` |
| `two_chain_hopping.csv` | strength of the hopping over two chains | `code/src/columns.py` |
| `complete_model.csv` | thermal states of the complete Hubbard model and of three Hamiltonians without doubly occupied sites | `code/src/complete_model.py` |
| `virtual_pairs.csv` | images in which the virtual hops across the chains are visible, on small lattices | `code/src/virtual_pairs.py` |
| `preparation.csv` | correlations during and after the simulated preparation, and in thermal equilibrium | `code/src/preparation.py`, `preparation_table.py` |
| `small_lattices.csv` | thermal states on small lattices, also for other values of $J_y$ | the same |
| `freezing.csv` | correlations before and after the freezing of the lattice | `code/src/freezing.py`, `preparation.py`, `preparation_table.py` |
| `comparison.csv` | one row for every measured hole correlation and calculation | `code/figure-reproduction/compare.py` |

## Columns that need explanation

- Hole correlations are $g(\mathbf d)-1$ without the offset, as in the report. `doping` is the share of the empty sites. In the tables of the calculations it is the density of the holes, except for `image` = `missing atoms`.
- `published_tables.csv`. `figure` is the panel, and `cell` the cell of the workbook. The map of Fig. 2a and the simulation of Fig. 2d have no errors.
- `published_figures.csv`. `quantity` is `spins`, `doubly occupied sites` (their number per site), `imbalance` (normalized difference between the numbers of atoms in the lower and the higher chains), `images` (number of images with this number of empty sites on 109 sites), `offset`, `holes` or `density` (mean number of holes at the position `dx` of the chain `dy`). The densities of Fig. S10 are heights of areas without a scale. Their lower edge is taken as zero, and the sum over every chain is normalized to one hole. The values of maps were read from colours, and their `error` is the resolution of the colour scale.
- The imbalance of the article. For its calibration the article divides the difference by the sum of the two numbers. The value of about 0.037 that it gives for the final system agrees with `published_density.csv` only if the difference is divided by the mean.
- `published_density.csv`. `x` is the position along the chains and `y` the chain, both counted from the middle of the cloud. `atoms` is the mean number of atoms, with a resolution of 0.008 from the colour scale. The map does not say which chains are the higher ones.
- `samples/`. One file for every state, named after the model, the lattice, the bond dimension $D$, the inverse temperature and the chemical potential `mu`. `occupation` contains four sites in every byte, two bits per site: 0 empty, 1 spin down, 2 spin up, 3 doubly occupied. Its axes are the round of the sampling, the Markov chain, and the packed sites, one chain of the lattice after the other. `about` contains the parameters. `code/src/images.py` shows how to read them.
- `tensor_network.csv`, `network_4x4.csv`, `exact_4x4.csv`. `D` is the bond dimension and `chi` the number of states per bond in the contraction. `model` is `exchange` (exchange only) or `hopping` (exchange and hopping over two chains). `image` is `perfect`, or `missing atoms` if 4.2% of the atoms and the empty sites of 2.3% doubly occupied sites are missing at random. `margin` is the number of sites left out at every edge. `offset` is the offset that is subtracted. `0,2 over low` belongs to two higher chains with a lower one in between, and `0,2 over high` to two lower chains. `far 0` to `far 6` are means over the distances of two to six chains, for holes that are displaced by 0 to 6 sites along the chains. Every column has a column with its standard error.
- Energies on 4 × 4 sites are given per site. In `exact_4x4.csv`, `energy along` is the part of `energy` from the terms along the chains. In `network_4x4.csv`, `energy across` is the exchange between the chains, for the exchange only, and `doubles` are doubly occupied sites. The energy along the chains in the network is `hopping energy` in `network_energy.csv` plus $U$ times `doubles`.
- `evaluation.csv`. `sorted` is the change if only images with three neighbouring numbers of empty sites are used, and `ratios` the change if the ratio is averaged over the pairs, as in the article. `atoms down` and `atoms up` are the mean numbers of atoms with each spin on all 144 sites, and `atoms spread` is the standard deviation of such a number. `holes higher` and `holes lower` are the densities of the holes in the two kinds of chains without the outermost sites. `singlets` is the share of singlets among an atom of a higher chain and the atom beside it in the lower chain, if the site behind it is a hole, so that the first atom can hop over two chains.
- `other_states.csv`. Change against the state with $D=16$ and 32 states in the contraction for the same `model`, `beta` and `mu`, in images without missing atoms. `same images` is the share of the images that are equal in both runs, because the runs used the same random numbers. The errors take this into account.
- `complete_model.csv`, `virtual_pairs.csv`. `high` is 0 if the first, third, … chain has the higher potential, and 1 for the others. `model` = `complete, virtual pairs visible` counts every empty site of the complete model, while `complete` leaves out those that belong to virtual hops. In `virtual_pairs.csv` the columns `change` are the difference to the image with random places at the same doping.
- `two_chain_hopping.csv`. `with direct hopping_Hz` adds the hopping of −7 Hz over two chains that the bands of the lattice contain.
- `preparation.csv`, `small_lattices.csv`, `freezing.csv`. `lattice` gives the sites along and across the chains. `start` is the temperature of the start in units of the $t_x$ of that time. `option` and `value` name a change of the ramp or of the Hamiltonian as in `code/src/preparation.py`. `time` is in ms after the end of the ramp, and the rows `thermal` are the thermal states with the same energy and the same conserved numbers. The correlations of two chains are divided by the correlation of their numbers of holes, except for the columns `undivided`. They have no offset, because the numbers of holes are not fixed. `doubles` are doubly occupied sites per site.
- `comparison.csv`. `total_error` contains the published error and the sampling error of the tensor network. `residual` is prediction minus measurement. `finding` says whether it is within this error, and `in_score` whether the point counts in Table S1 of `supplementary/details.md`.

## Origin of the measured and published values

The article is D. Bourgund et al., [Nature **637**, 57 (2025)](https://doi.org/10.1038/s41586-024-08270-7), © The Author(s), under the licence [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The hole correlations are its source data for Fig. 2. The workbook is linked at the end of the article, and PubMed Central distributes it with the open-access version ([PMC11693607](https://pmc.ncbi.nlm.nih.gov/articles/PMC11693607/)). The other values were read from the coordinates and colours of six vector graphics in the [source files of the preprint](https://arxiv.org/e-print/2312.14156v1). The mean density was read from the colours of Fig. 4.12b of the dissertation of D. Bourgund, *Charge correlations in quantum simulation of mixed-dimensional Hubbard systems* ([LMU München, 2024](https://doi.org/10.5282/edoc.33912)), where every site has exactly one colour. The article shows the same map as Extended Data Fig. 1b. Values read from that picture, which is compressed, agree to 0.004 (root mean square). All values are quoted as facts for comparison. The authors were not involved, and their figures are not reproduced here.

| File | Figure | SHA-256 |
|---|---|---|
| `41586_2024_8270_MOESM2_ESM.xlsx` | Fig. 2 of the article | `bb4ca6e4162f924eee85ab36cecf50255af81ee9956c87a1ca76fbc2f1377954` |
| `SI_6.pdf` | Fig. S2, spin correlations | `e95370aecf26338f07ff51564cc08a42ab3fa684789c78b9b0b60d3e3dc89f68` |
| `SI_2.pdf` | Fig. S4, doubly occupied sites and imbalance | `2dc9d899682b91ba6807ca6a07612fde52b43bd13f168102287c4d602096893a` |
| `SI_3.pdf` | Fig. S5a, numbers of images | `170e9e5005896f5f505cc183f46d1b89318e9cea1635f8b57417a592c0930d9c` |
| `SI_10.pdf` | Fig. S7b, offsets | `4d112a339fd163844c7be695221e4dd6306080ffed3ea4d2d034103f50a840b3` |
| `SI_Ly4_tau1.24_v0.pdf` | Fig. S10, simulated density for one hole per chain | `592ace99141ccd1d6c99be78371f6e73fa021c413595591c94a69366dd532cd3` |
| `SI_13.pdf` | Fig. S11, simulation | `245de4e1798fb4064b4d0db4d1bd8e03bf77eb99a3777a88528709adeb406403` |
| `Bourgund_Dominik.pdf` | Fig. 4.12b of the dissertation, mean density | `7a70e7874aa5f5141b0dafe2b66c6c65bf4f003406fd39187ee44b256745a8bd` |

The published simulation appears in Fig. 2d of the article and in Fig. S11 of the preprint. At $T=0.41t_x$ the values of the map in Fig. S11b, which has two holes per chain, agree with the workbook to 0.001, and those of the curves in Fig. S11c are up to 0.003 larger. We use the workbook where it has the value.
