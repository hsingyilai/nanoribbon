# Tight-binding models of graphene nanoribbons

MATLAB scripts for the electronic structure of graphene and graphene nanoribbons (GNRs), focused on the localized **end states** of 13-atom-wide armchair ribbons (13-AGNRs) and their connection to the Z₂ topological invariant.

Written by Hsing-Yi Lai during a summer 2019 research internship at the Institute of Atomic and Molecular Sciences (IAMS), Academia Sinica, advised by Dr. Mei-Yin Chou.

## Band structures

Nearest-neighbor p<sub>z</sub> tight-binding bands of four infinite ribbons, computed with the scripts in `ribbon_bands/`:

| Zigzag, N = 20 | Armchair, N = 20 | Cove-edged | 13-AGNR |
|:---:|:---:|:---:|:---:|
| <img src="figures/zigzag_bands.png" height="260" alt="Band structure of a zigzag ribbon with a flat band at zero energy"> | <img src="figures/armchair_bands.png" height="260" alt="Band structure of a gapless armchair ribbon"> | <img src="figures/cove_bands.png" height="260" alt="Band structure of a cove-edged ribbon with a gap around zero energy"> | <img src="figures/13agnr_bands.png" height="260" alt="Band structure of the 13-atom-wide armchair ribbon with its band gap marked"> |
| [`zigzageven.m`](ribbon_bands/zigzageven.m) | [`armchaireven.m`](ribbon_bands/armchaireven.m) | [`cove3ribbon.m`](ribbon_bands/cove3ribbon.m) | [`N13AGNRband.m`](ribbon_bands/N13AGNRband.m) |

- **Zigzag:** the flat band at zero energy comes from states localized on the two edges.
- **Armchair:** this width has no band gap in the model. The script is saved with `N=4`; set `N=20` to reproduce the plot.
- **Cove-edged:** the gap is about 0.55 eV. The plot stops at 2 eV, so the highest bands are not shown.
- **13-AGNR:** the gap is about 0.71 eV. This is the ribbon studied in `end_states/` and `topology/`.

The hopping energy is −3 eV for the first two plots and −2.7 eV for the others. Here a<sub>0</sub> is the carbon–carbon distance and d is the length of the unit cell.

## Getting started

Requires MATLAB R2016b or later. No toolboxes are needed.

```matlab
setup          % add the code folders to the path
endstate1      % energy levels and end state of a finite 13-AGNR
```

Each script runs on its own unless noted below. Parameters (hopping energies, ribbon length `N`) are set at the top of each file. Run `clear; close all` between scripts, because they share the base workspace.

## Contents

### `graphene/`: bulk bands and density of states

| File | Description |
|---|---|
| `Graphene1.m` | π bands, up to 2nd-nearest neighbors |
| `Graphene3.m` | π bands, up to 3rd-nearest neighbors |
| `Graphene2.m` | Bands along Γ–K–M–Γ with s, p<sub>x</sub>, p<sub>y</sub>, p<sub>z</sub> orbitals and overlap |
| `DOSGraphene.m` | Density of states by linear triangle interpolation in k-space (slow; uses `EABCD.m`) |
| `plotDOS.m` | Bands and density of states side by side. Run `DOSGraphene`, then `Graphene2`, then this, without clearing |
| `twoDsc.m` | Warm-up: 2D square lattice with s and p orbitals (uses `HamitoniantwoDsc.m`) |

### `ribbon_bands/`: bands of infinite ribbons

| File | Description |
|---|---|
| `zigzageven.m` | Zigzag ribbon, even width |
| `armchaireven.m` | Armchair ribbon, even width |
| `cove3ribbon.m` | Cove-edged ribbon |
| `N13AGNRband.m` | 13-AGNR |
| `samebandanimate.m` | 13-AGNR bands with a marker moving along the lowest band |

### `junctions/`: structures from Lin and Chou [2]

| File | Description |
|---|---|
| `figure1b.m` | Energy levels of the finite ribbon in Fig. 1(b). `figure1bcircles.m` draws a state on the lattice, but its call is commented out |
| `junction3a2.m` | Energy levels and a state at the junction in Fig. 3(a) (uses `junction3acircles.m`) |

### `end_states/`: finite ribbons with different ends

Nearest-neighbor p<sub>z</sub> model. Most scripts plot the energy levels and the probability density of a state near the Fermi level.

| File | Termination |
|---|---|
| `endstate1.m` | Reference 13-AGNR, modeled on the ribbon measured by Chen et al. [1] |
| `endstate2.m` | Right end flattened |
| `endstate3.m`, `endstate4.m` | One bond cut at the left end (a different bond in each) |
| `endstate5.m` | Both of those bonds cut |
| `endstate6.m`, `endstate7.m` | One middle bond cut (a different bond in each) |
| `endstate8.m`, `endstate10.m` | One atom removed (a different atom in each) |
| `endstate9.m` | First six atoms removed |
| `endstate11.m` | Three atoms removed |
| `NoEndState.m` | Termination without an end state |
| `zigzag2.m`, `zigzag3.m` | Finite zigzag ribbons of width 2 and 3 |
| `plotforcell.m` | Draws the lattice only |

### `hydrogen/`: hydrogen-terminated ribbons

| File | Description |
|---|---|
| `withHydrogen.m` | Carbon s, p<sub>x</sub>, p<sub>y</sub> and hydrogen s orbitals |
| `defectH.m` | One hydrogen removed |
| `noH.m` | All hydrogens removed |
| `unpure.m` | Hopping to one hydrogen changed, to imitate an impurity |
| `TiltH.m` | Hydrogens tilted out of plane so that they couple to p<sub>z</sub> |
| `OwithH.m`, `FindNeighbors.m`, `DOSwithH.m` | Functions for orbital positions, neighbor search and plotting |

### `topology/`: Z₂ invariant

| File | Description |
|---|---|
| `N13aGNR.m` | Product of the parities of the occupied bands at k = 0 and k ≈ π/d for the 13-AGNR. In the result, `Z2 = -1` means Z₂ = 1 (nontrivial) and `Z2 = 1` means Z₂ = 0 |
| `PlotState.m` | Animates the phase of the lowest-band state as k varies |
| `PlotState2.m`, `PlotState2knot0.m` | Wavefunction sign and weight on the unit cell at k = 0 and k ≈ π/d |
| `armchairevenzigzag.m` | Exploratory: follows an eigenvector component across the Brillouin zone |

### `helpers/`

Functions shared by several folders, for drawing lattices and placing atoms.

## Known issues

The code is kept as originally written in 2019, so these issues are documented here but not fixed. They only affect scripts in `hydrogen/`; `TiltH.m` and all other folders are not affected.

- **p<sub>x</sub>–p<sub>y</sub> hopping sign** (`withHydrogen.m`, `defectH.m`, `noH.m`, `unpure.m`). The code uses `tCppo*dr(1)*dr(2)-tCppp*n(1)*n(2)`. The second term should be added, not subtracted. As written, the hopping depends on the bond's orientation, so energies from these scripts are not reliable.
- **Hydrogen–hydrogen hopping** (`defectH.m`, `unpure.m`). These use the C–H value (−6.9 eV) for nearby hydrogen pairs, while `withHydrogen.m` uses −0.5 eV.

## References

1. Y.-C. Chen et al., "Tuning the Band Gap of Graphene Nanoribbons Synthesized from Molecular Precursors," *ACS Nano* **7**, 6123–6128 (2013).
2. K.-S. Lin and M.-Y. Chou, "Topological Properties of Gapped Graphene Nanoribbons with Spatial Symmetries," *Nano Lett.* **18**, 7254–7260 (2018).
3. Y. Wang and C. H. Mak, "Transferable Tight-Binding Potential for Hydrocarbons," arXiv:chem-ph/9410002 (1994).
